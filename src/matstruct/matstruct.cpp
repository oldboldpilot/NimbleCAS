// The implementation of nimblecas.matstruct.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matstruct;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.matrix;
import nimblecas.matdecomp;  // reuse is_symmetric et al. (no duplicated predicates)

namespace nimblecas {
namespace {

// Overflow-checked std::size_t addition (dimension bookkeeping for block assembly).
[[nodiscard]] auto checked_add(std::size_t a, std::size_t b) -> std::optional<std::size_t> {
    std::size_t s = 0;
    if (__builtin_add_overflow(a, b, &s)) {
        return std::nullopt;
    }
    return s;
}

// If v is a non-negative perfect square, return its integer square root; else nullopt.
// Overflow-safe: candidate squares are formed with a checked multiply.
[[nodiscard]] auto integer_sqrt(std::int64_t v) -> std::optional<std::int64_t> {
    if (v < 0) {
        return std::nullopt;
    }
    if (v == 0) {
        return std::int64_t{0};
    }
    const auto guess = static_cast<std::int64_t>(std::sqrt(static_cast<double>(v)));
    // The double sqrt is exact-or-adjacent for int64 perfect squares; scan a small window.
    for (std::int64_t c = guess - 1; c <= guess + 1; ++c) {
        if (c < 0) {
            continue;
        }
        std::int64_t sq = 0;
        if (!__builtin_mul_overflow(c, c, &sq) && sq == v) {
            return c;
        }
    }
    return std::nullopt;
}

// The exact rational square root of r, when it exists: r must be a non-negative perfect
// rational square. A reduced fraction num/den (gcd == 1, den > 0) is a perfect square iff
// both num and den are perfect squares, and then sqrt = sqrt(num)/sqrt(den). Returns nullopt
// for negative r or when the root is irrational.
[[nodiscard]] auto exact_rational_sqrt(const Rational& r) -> std::optional<Rational> {
    if (r.numerator() < 0) {
        return std::nullopt;
    }
    const auto sn = integer_sqrt(r.numerator());
    const auto sd = integer_sqrt(r.denominator());
    if (!sn || !sd) {
        return std::nullopt;
    }
    auto root = Rational::make(*sn, *sd);  // sd > 0, gcd(sn, sd) == 1: never fails here
    if (!root) {
        return std::nullopt;
    }
    return *root;
}

// Assemble a Matrix from a flat row-major buffer of exactly rows*cols Rationals.
[[nodiscard]] auto matrix_from_flat(const std::vector<Rational>& buf, std::size_t rows,
                                    std::size_t cols) -> Result<Matrix> {
    std::vector<std::vector<Rational>> out(rows, std::vector<Rational>(cols));
    for (std::size_t i = 0; i < rows; ++i) {
        for (std::size_t j = 0; j < cols; ++j) {
            out[i][j] = buf[i * cols + j];
        }
    }
    return Matrix::from_rows(std::move(out));
}

// Map each of n indices to the block it belongs to under the partition `sizes`. Returns
// nullopt if the partition does not sum to exactly n.
[[nodiscard]] auto block_of(const std::vector<std::size_t>& sizes, std::size_t n)
    -> std::optional<std::vector<std::size_t>> {
    std::vector<std::size_t> owner(n);
    std::size_t idx = 0;
    for (std::size_t b = 0; b < sizes.size(); ++b) {
        for (std::size_t t = 0; t < sizes[b]; ++t) {
            if (idx >= n) {
                return std::nullopt;  // partition overshoots n
            }
            owner[idx++] = b;
        }
    }
    if (idx != n) {
        return std::nullopt;  // partition undershoots n
    }
    return owner;
}

}  // namespace

// --- structured builders ----------------------------------------------------

auto diagonal(const std::vector<Rational>& entries) -> Result<Matrix> {
    const std::size_t n = entries.size();
    if (n > kMaxStructDim) {
        return make_error<Matrix>(MathError::not_implemented);
    }
    std::vector<Rational> buf(n * n);  // Rational{} default is 0/1
    for (std::size_t i = 0; i < n; ++i) {
        buf[i * n + i] = entries[i];
    }
    return matrix_from_flat(buf, n, n);
}

auto block_diagonal(const std::vector<Matrix>& blocks) -> Result<Matrix> {
    std::size_t total_rows = 0;
    std::size_t total_cols = 0;
    for (const auto& b : blocks) {
        auto tr = checked_add(total_rows, b.rows());
        auto tc = checked_add(total_cols, b.cols());
        if (!tr || !tc) {
            return make_error<Matrix>(MathError::overflow);
        }
        total_rows = *tr;
        total_cols = *tc;
    }
    if (total_rows > kMaxStructDim || total_cols > kMaxStructDim) {
        return make_error<Matrix>(MathError::not_implemented);
    }
    if (total_rows == 0 && total_cols == 0) {
        return Matrix{};  // 0x0
    }
    std::vector<std::vector<Rational>> out(total_rows, std::vector<Rational>(total_cols));
    std::size_t row_off = 0;
    std::size_t col_off = 0;
    for (const auto& b : blocks) {
        for (std::size_t i = 0; i < b.rows(); ++i) {
            for (std::size_t j = 0; j < b.cols(); ++j) {
                out[row_off + i][col_off + j] = b.at(i, j);
            }
        }
        row_off += b.rows();
        col_off += b.cols();
    }
    return Matrix::from_rows(std::move(out));
}

auto block_upper_triangular(const std::vector<std::vector<Matrix>>& block_rows) -> Result<Matrix> {
    const std::size_t k = block_rows.size();
    if (k == 0) {
        return Matrix{};  // 0x0
    }
    // Each block-row i must supply exactly (k - i) blocks: diagonal (i,i) then (i, i+1..k-1).
    for (std::size_t i = 0; i < k; ++i) {
        if (block_rows[i].size() != k - i) {
            return make_error<Matrix>(MathError::domain_error);
        }
    }
    // Diagonal blocks must be square; collect their sizes and the prefix offsets.
    std::vector<std::size_t> dim(k);
    std::size_t total = 0;
    for (std::size_t i = 0; i < k; ++i) {
        const Matrix& diag_block = block_rows[i][0];
        if (!diag_block.is_square()) {
            return make_error<Matrix>(MathError::domain_error);
        }
        dim[i] = diag_block.rows();
        auto t = checked_add(total, dim[i]);
        if (!t) {
            return make_error<Matrix>(MathError::overflow);
        }
        total = *t;
    }
    if (total > kMaxStructDim) {
        return make_error<Matrix>(MathError::not_implemented);
    }
    std::vector<std::size_t> offset(k);
    std::size_t acc = 0;
    for (std::size_t i = 0; i < k; ++i) {
        offset[i] = acc;
        acc += dim[i];
    }
    std::vector<std::vector<Rational>> out(total, std::vector<Rational>(total));
    for (std::size_t i = 0; i < k; ++i) {
        for (std::size_t t = 0; t < block_rows[i].size(); ++t) {
            const std::size_t j = i + t;  // column-block index
            const Matrix& blk = block_rows[i][t];
            // Off-diagonal (i,j) must be dim[i] x dim[j]; the diagonal block already is
            // dim[i] x dim[i] by the squareness check above.
            if (blk.rows() != dim[i] || blk.cols() != dim[j]) {
                return make_error<Matrix>(MathError::domain_error);
            }
            for (std::size_t r = 0; r < blk.rows(); ++r) {
                for (std::size_t c = 0; c < blk.cols(); ++c) {
                    out[offset[i] + r][offset[j] + c] = blk.at(r, c);
                }
            }
        }
    }
    return Matrix::from_rows(std::move(out));
}

// --- block-structure predicates ---------------------------------------------

auto is_block_diagonal(const Matrix& a, const std::vector<std::size_t>& block_sizes) -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    const auto owner = block_of(block_sizes, n);
    if (!owner) {
        return false;
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if ((*owner)[i] != (*owner)[j] && !a.at(i, j).is_zero()) {
                return false;  // off-block entry must be zero
            }
        }
    }
    return true;
}

auto is_block_upper_triangular(const Matrix& a, const std::vector<std::size_t>& block_sizes)
    -> bool {
    if (!a.is_square()) {
        return false;
    }
    const std::size_t n = a.rows();
    const auto owner = block_of(block_sizes, n);
    if (!owner) {
        return false;
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            // Strictly below the block-diagonal: row block index > column block index.
            if ((*owner)[i] > (*owner)[j] && !a.at(i, j).is_zero()) {
                return false;
            }
        }
    }
    return true;
}

auto is_symmetric_positive_definite(const Matrix& a) -> bool {
    if (!a.is_square() || !is_symmetric(a)) {
        return false;
    }
    // Elimination over big rationals: the pivots grow past 64 bits on small matrices, and an
    // overflow must not read as "not positive definite".
    const std::size_t n = a.rows();
    std::vector<std::vector<BigRational>> m(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const Rational& r = a.at(i, j);
            // A Rational's denominator is positive, so the quotient exists.
            const auto x = BigRational::make(BigInt::from_i64(r.numerator()),
                                             BigInt::from_i64(r.denominator()));
            if (!x) {
                return false;
            }
            m.at(i).push_back(*x);
        }
    }
    for (std::size_t k = 0; k < n; ++k) {
        if (m.at(k).at(k).sign() <= 0) {
            return false;
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            const auto factor = m.at(i).at(k).divide(m.at(k).at(k));
            if (!factor) {
                return false;
            }
            for (std::size_t j = k + 1; j < n; ++j) {
                m.at(i).at(j) = m.at(i).at(j).subtract(factor->multiply(m.at(k).at(j)));
            }
        }
    }
    return true;
}

auto ldlt_decompose(const Matrix& a) -> Result<LdltDecomposition> {
    if (!a.is_square()) {
        return make_error<LdltDecomposition>(MathError::domain_error);
    }
    if (!is_symmetric(a)) {  // from nimblecas.matdecomp
        return make_error<LdltDecomposition>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    const Rational one = Rational::from_int(1);

    // L stored full (row-major); D as a vector of pivots. L is built with a unit diagonal.
    std::vector<Rational> l(n * n);  // 0/1 default
    std::vector<Rational> d(n);

    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
        // D_jj = A_jj - sum_{k<j} L_jk^2 * D_k.
        Rational acc;  // 0/1
        return try_for_each(std::views::iota(0UZ, j), [&](std::size_t k) -> Result<void> {
            return l[j * n + k].multiply(l[j * n + k]).and_then([&](const auto& sq) { return sq.multiply(d[k]); }).and_then([&](const auto& term) { return acc.add(term); }).transform(assign_to(acc));
        }).and_then([&] { return a.at(j, j).subtract(acc); }).and_then([&](const auto& djj) -> Result<void> {
            if (djj.is_zero()) {
                // A zero pivot would force a symmetric interchange; the exact form declines.
                return make_error<void>(MathError::domain_error);
            }
            d[j] = djj;
            l[j * n + j] = one;

            // L_ij = (A_ij - sum_{k<j} L_ik * L_jk * D_k) / D_jj, for i > j.
            return try_for_each(std::views::iota(j + 1, std::max<std::size_t>(j + 1, n)), [&](std::size_t i) -> Result<void> {
                Rational acc2;  // 0/1
                return try_for_each(std::views::iota(0UZ, j), [&](std::size_t k) -> Result<void> {
                    return l[i * n + k].multiply(l[j * n + k]).and_then([&](const auto& p1) { return p1.multiply(d[k]); }).and_then([&](const auto& p2) { return acc2.add(p2); }).transform(assign_to(acc2));
                }).and_then([&] { return a.at(i, j).subtract(acc2); }).and_then([&](const auto& num) {
                    // djj != 0
                    return num.divide(djj);
                }).transform([&](const auto& lij) { l[i * n + j] = lij; });
            });
        });
    }).and_then([&] { return matrix_from_flat(l, n, n); }).and_then([&](auto lmat) -> Result<LdltDecomposition> {
        std::vector<Rational> dbuf(n * n);
        for (std::size_t i = 0; i < n; ++i) {
            dbuf[i * n + i] = d[i];
        }
        return matrix_from_flat(dbuf, n, n).and_then([&](auto dmat) -> Result<LdltDecomposition> { return LdltDecomposition{.l = std::move(lmat), .d = std::move(dmat)}; });
    });
}

// --- exact Cholesky (perfect-square pivots only) ----------------------------

auto cholesky_exact(const Matrix& a) -> Result<Matrix> {
    // domain_error if non-symmetric or zero pivot
    return ldlt_decompose(a).and_then([&](const auto& ldlt) -> Result<Matrix> {
        const std::size_t n = a.rows();

        // Each column j of G is column j of L scaled by s_j = sqrt(D_jj). This is exact only
        // when D_jj is a positive perfect rational square; otherwise the exact path refuses.
        std::vector<Rational> s(n);
        for (std::size_t j = 0; j < n; ++j) {
            const Rational djj = ldlt.d.at(j, j);
            if (djj.numerator() <= 0) {
                return make_error<Matrix>(MathError::domain_error);  // not positive definite
            }
            auto root = exact_rational_sqrt(djj);
            if (!root) {
                return make_error<Matrix>(MathError::domain_error);  // irrational sqrt: not exact
            }
            s[j] = *root;
        }

        std::vector<Rational> g(n * n);  // lower-triangular, 0/1 default fills the upper part
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t i) -> Result<void> {
            return try_for_each(std::views::iota(0UZ, i + 1), [&](std::size_t j) -> Result<void> {
                return ldlt.l.at(i, j).multiply(s[j]).transform([&](const auto& gij) { g[i * n + j] = gij; });
            });
        }).and_then([&]() -> Result<Matrix> { return matrix_from_flat(g, n, n); });
    });
}

// --- exact rational Hessenberg reduction (elementary similarity) ------------

auto hessenberg_form(const Matrix& a) -> Result<Matrix> {
    if (!a.is_square()) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const std::size_t n = a.rows();

    // Working copy, row-major.
    std::vector<Rational> m(n * n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            m[i * n + j] = a.at(i, j);
        }
    }

    // Reduce column k (below the subdiagonal, i.e. rows k+2..n-1) for each k with k+2 < n.
    return try_for_each(std::views::iota(0UZ) | std::views::take_while([&](std::size_t k) { return k + 2 < n; }), [&](std::size_t k) -> Result<void> {
        const std::size_t p = k + 1;  // subdiagonal pivot row for column k

        // Ensure a nonzero pivot at (p, k); if zero, a symmetric row/column interchange
        // (a similarity by a transposition) brings a nonzero entry up. If the whole column
        // below the subdiagonal is already zero, nothing to eliminate here.
        if (m[p * n + k].is_zero()) {
            std::size_t r = p + 1;
            while (r < n && m[r * n + k].is_zero()) {
                ++r;
            }
            if (r == n) {
                return {};  // column already reduced
            }
            for (std::size_t j = 0; j < n; ++j) {  // swap rows p and r
                std::swap(m[p * n + j], m[r * n + j]);
            }
            for (std::size_t i = 0; i < n; ++i) {  // swap columns p and r (completes P A P)
                std::swap(m[i * n + p], m[i * n + r]);
            }
        }

        const Rational pivot = m[p * n + k];

        // Multipliers factor[i] = A_ik / A_pk for i = k+2..n-1.
        std::vector<Rational> factor(n);  // 0/1 default; only k+2..n-1 are meaningful
        return try_for_each(std::views::iota(p + 1, std::max<std::size_t>(p + 1, n)), [&](std::size_t i) -> Result<void> {
            if (m[i * n + k].is_zero()) {
                return {};
            }
            return m[i * n + k].divide(pivot).transform(assign_to(factor[i]));
        }).and_then([&]() -> Result<void> {

            // Left transform N: row_i -= factor[i] * row_p (zeros column k below the subdiagonal).
            // Applied as a batch so every row reads the same, unmodified pivot row p.
            return try_for_each(std::views::iota(p + 1, std::max<std::size_t>(p + 1, n)), [&](std::size_t i) -> Result<void> {
                if (factor[i].is_zero()) {
                    return {};
                }
                return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
                    return factor[i].multiply(m[p * n + j]).and_then([&](const auto& prod) { return m[i * n + j].subtract(prod); }).transform([&](const auto& diff) { m[i * n + j] = diff; });
                });
            }).and_then([&]() -> Result<void> {

                // Right transform N^{-1}: col_p += factor[i] * col_i (restores similarity). Applied
                // after all row ops, so each col_i is read in its post-row-op state (correct for
                // (N A) N^{-1}); column ops touch only column p, leaving the col_i sources intact.
                return try_for_each(std::views::iota(p + 1, std::max<std::size_t>(p + 1, n)), [&](std::size_t i) -> Result<void> {
                    if (factor[i].is_zero()) {
                        return {};
                    }
                    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t r) -> Result<void> {
                        return factor[i].multiply(m[r * n + i]).and_then([&](const auto& prod) { return m[r * n + p].add(prod); }).transform([&](const auto& sum) { m[r * n + p] = sum; });
                    });
                });
            });
        });
    }).and_then([&]() -> Result<Matrix> { return matrix_from_flat(m, n, n); });
}

}  // namespace nimblecas
