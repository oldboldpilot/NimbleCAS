// Implementation of the big-rational run of nimblecas.bandsolve: elimination without row
// exchanges inside the band, on rows held as maps from column to value.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bandsolve;

import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.parallel;

namespace nimblecas::detail {
namespace {

using Row = std::map<std::size_t, BigRational>;
using Values = std::vector<Rational>;

[[nodiscard]] auto widen(const Rational& r) -> BigRational {
    return BigRationalPoly::from_ratpoly(RationalPoly::constant(r)).coefficient(0);
}

[[nodiscard]] auto narrow(const BigRational& v) -> Result<Rational> {
    return BigRationalPoly::constant(v).to_ratpoly().transform(
        [](const RationalPoly& c) { return c.coefficient(0); });
}

// From the decimal length, so at least the true count.
[[nodiscard]] auto too_long(const BigRational& v) -> bool {
    const std::size_t digits =
        v.numerator().to_string().size() + v.denominator().to_string().size();
    return digits * 10 / 3 > kMaxBandBits;
}

// Solves the rows against rhs. domain_error at a zero pivot.
[[nodiscard]] auto eliminate(std::vector<Row> rows, std::vector<BigRational> rhs,
                             std::size_t lower_bw) -> Result<Values> {
    const std::size_t n = rows.size();
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t k) -> Result<void> {
        const Row& top = rows.at(k);
        const auto pivot = top.find(k);
        if (pivot == top.end() || pivot->second.is_zero()) {
            return make_error<void>(MathError::domain_error);
        }
        if (too_long(pivot->second) || too_long(rhs.at(k))) {
            return make_error<void>(MathError::not_implemented);
        }
        return try_for_each(std::views::iota(k + 1, n) | std::views::take(lower_bw), [&](std::size_t i) -> Result<void> {
            Row& row = rows.at(i);
            const auto lead = row.find(k);
            if (lead == row.end()) {
                return {};
            }
            return lead->second.divide(pivot->second).transform([&](const BigRational& factor) {
                row.erase(lead);
                for (auto entry = std::next(pivot); entry != top.end(); ++entry) {
                    BigRational& target = row[entry->first];
                    target = target.subtract(factor.multiply(entry->second));
                }
                rhs.at(i) = rhs.at(i).subtract(factor.multiply(rhs.at(k)));
            });
        });
        return {};
    }).and_then([&]() -> Result<Values> {
        std::vector<BigRational> x(n);
        std::size_t i = n;
        return try_repeat([&] { return i-- > 0; }, [&]() -> Result<void> {
            const Row& row = rows.at(i);
            BigRational sum = rhs.at(i);
            BigRational pivot;
            for (const auto& [j, value] : row) {
                if (j == i) {
                    pivot = value;
                } else if (j > i) {
                    sum = sum.subtract(value.multiply(x.at(j)));
                }
            }
            return sum.divide(pivot).and_then([&](auto quotient) -> Result<void> {
                if (too_long(quotient)) {
                    return make_error<void>(MathError::not_implemented);
                }
                x.at(i) = std::move(quotient);
                return {};
            });
        }).and_then([&]() -> Result<Values> {
            return try_transform(x, [](const BigRational& value) { return narrow(value); });
        });
    });
}

[[nodiscard]] auto as_column(const std::vector<Values>& columns, std::size_t n)
    -> Result<Matrix> {
    std::vector<Values> rows(n);
    for (const Values& column : columns) {
        auto value = column.begin();
        for (Values& row : rows) {
            row.push_back(*value++);
        }
    }
    return Matrix::from_rows(std::move(rows));
}

}  // namespace

auto big_tridiagonal(std::span<const Rational> sub, std::span<const Rational> diag,
                     std::span<const Rational> super, std::span<const Rational> rhs)
    -> Result<Values> {
    std::vector<Row> rows(diag.size());
    std::vector<BigRational> values;
    std::size_t i = 0;
    for (const Rational& d : diag) {
        rows.at(i).emplace(i, widen(d));
        ++i;
    }
    i = 0;
    for (const Rational& s : super) {
        const std::size_t row = i++;
        rows.at(row).emplace(i, widen(s));
    }
    i = 0;
    for (const Rational& s : sub) {
        const std::size_t column = i++;
        rows.at(i).emplace(column, widen(s));
    }
    for (const Rational& r : rhs) {
        values.push_back(widen(r));
    }
    return eliminate(std::move(rows), std::move(values), 1);
}

auto big_banded(const Matrix& a, std::size_t lower_bw, std::size_t upper_bw, const Matrix& b)
    -> Result<Matrix> {
    const std::size_t n = a.rows();
    lower_bw = std::min(lower_bw, n);
    upper_bw = std::min(upper_bw, n);
    std::vector<Row> rows(n);
    std::vector<BigRational> values;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            if (i <= j ? j - i <= upper_bw : i - j <= lower_bw) {
                rows.at(i).emplace(j, widen(a.at(i, j)));
            }
        }
        values.push_back(widen(b.at(i, 0)));
    }
    return eliminate(std::move(rows), std::move(values), lower_bw)
        .and_then([n](Values x) { return as_column({std::move(x)}, n); });
}

auto big_batch(std::span<const Rational> sub, std::span<const Rational> diag,
               std::span<const Rational> super, const Matrix& rhs_columns) -> Result<Matrix> {
    std::vector<Values> columns;
    return try_for_each(std::views::iota(0UZ, rhs_columns.cols()), [&](std::size_t j) -> Result<void> {
        Values rhs;
        for (std::size_t i = 0; i < rhs_columns.rows(); ++i) {
            rhs.push_back(rhs_columns.at(i, j));
        }
        return big_tridiagonal(sub, diag, super, rhs).transform([&](auto x) { columns.push_back(std::move(x)); });
    }).and_then([&]() -> Result<Matrix> { return as_column(columns, diag.size()); });
}

}  // namespace nimblecas::detail

namespace nimblecas {
namespace {

// c - a*b, exactly, propagating any Rational-op error. The recurring shape in both the
// forward sweeps (pivot update, transformed RHS) and the back-substitutions.
[[nodiscard]] auto sub_prod(const Rational& c, const Rational& a, const Rational& b)
    -> Result<Rational> {
    return a.multiply(b).and_then([&](const auto& prod) -> Result<Rational> { return c.subtract(prod); });
}

// Forward factorisation of a tridiagonal operator, independent of any right-hand side.
// `pivot[i]` is the modified diagonal m_i produced by elimination (pivot[0] == diag[0]);
// `cprime[i]` is the eliminated superdiagonal c'_i = super[i] / pivot[i] for i in [0, n-1).
// `sub` is a copy of the subdiagonal, needed by the per-column RHS recurrence. Every pivot
// is guaranteed nonzero once this struct is built.
struct TridiagFactor {
    std::vector<Rational> pivot;   // n entries (m_0..m_{n-1})
    std::vector<Rational> cprime;  // n-1 entries (c'_0..c'_{n-2})
    std::vector<Rational> sub;     // n-1 entries (a_2..a_n)
};

// Eliminate the operator once. Fails with domain_error on a zero pivot (singular / needs
// pivoting), or propagates a Rational-op error. Sizes are assumed already validated.
[[nodiscard]] auto factor_tridiagonal(std::span<const Rational> sub, std::span<const Rational> diag,
                                      std::span<const Rational> super) -> Result<TridiagFactor> {
    // Leading pivot is the raw diagonal; a zero here means A(0,0) == 0 with no row to swap in.
    if (diag.front().is_zero()) {
        return make_error<TridiagFactor>(MathError::domain_error);
    }
    TridiagFactor f{.pivot = {diag.front()}, .cprime = {}, .sub = {sub.begin(), sub.end()}};
    f.pivot.reserve(diag.size());
    f.cprime.reserve(super.size());
    // Each step makes c'_{i-1} and then m_i = diag[i] - a_i * c'_{i-1}.
    return try_for_each(std::views::zip(diag | std::views::drop(1), sub, super), [&](const auto& row) {
        const auto& [d, a, above] = row;
        return above.divide(f.pivot.back()).and_then([&](const Rational& c) {
            f.cprime.push_back(c);
            return sub_prod(d, a, c);
        }).and_then([&](const Rational& m) -> Result<void> {
            if (m.is_zero()) {
                return make_error<void>(MathError::domain_error);  // singular / needs pivoting
            }
            f.pivot.push_back(m);
            return {};
        });
    }).transform([&] { return std::move(f); });
}

// Solve the factored operator against one right-hand side. Pure in (f, rhs): reads only the
// shared factorisation and its own rhs and returns a fresh vector, so it is safe to invoke
// concurrently for distinct columns. `rhs` must have an entry for each pivot (caller guarantees).
[[nodiscard]] auto solve_with_factor(const TridiagFactor& f, std::span<const Rational> rhs)
    -> Result<std::vector<Rational>> {
    std::vector<Rational> x;
    x.reserve(rhs.size());
    const auto keep = [&](const Rational& v) { x.push_back(v); };
    // Forward: transformed RHS d'_i. d'_0 = rhs[0]/m_0; d'_i = (rhs[i] - a_i*d'_{i-1})/m_i.
    return rhs.front().divide(f.pivot.front()).transform(keep).and_then([&] {
        return try_for_each(std::views::zip(rhs | std::views::drop(1), f.sub, f.pivot | std::views::drop(1)), [&](const auto& row) {
            const auto& [r, a, m] = row;
            return sub_prod(r, a, x.back()).and_then([&](const Rational& num) { return num.divide(m); }).transform(keep);
        });
    }).and_then([&] {
        // Back-substitution in place: x_{n-1} = d'_{n-1}; x_i = d'_i - c'_i * x_{i+1}.
        Rational next = x.back();
        return try_for_each(std::views::zip(x | std::views::reverse | std::views::drop(1), f.cprime | std::views::reverse), [&](auto row) {
            auto& [target, c] = row;
            return sub_prod(target, c, next).transform([&](const Rational& v) { target = next = v; });
        });
    }).transform([&] { return std::move(x); });
}

// Do the tridiagonal argument spans describe a consistent n x n system?
[[nodiscard]] auto tridiag_sizes_ok(std::span<const Rational> sub, std::span<const Rational> diag,
                                    std::span<const Rational> super, std::size_t rhs_rows) -> bool {
    const std::size_t n = diag.size();
    if (n == 0) {
        return false;
    }
    return sub.size() == n - 1 && super.size() == n - 1 && rhs_rows == n;
}

}  // namespace

// --- single-RHS tridiagonal (Thomas) ---------------------------------------

auto solve_tridiagonal(std::span<const Rational> sub, std::span<const Rational> diag,
                       std::span<const Rational> super, std::span<const Rational> rhs)
    -> Result<std::vector<Rational>> {
    if (!tridiag_sizes_ok(sub, diag, super, rhs.size())) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    auto factor = factor_tridiagonal(sub, diag, super);
    auto x = factor.and_then([&](const TridiagFactor& f) { return solve_with_factor(f, rhs); });
    if (x == std::unexpected(MathError::overflow)) {
        return detail::big_tridiagonal(sub, diag, super, rhs);
    }
    return x;
}

// --- banded LU (Doolittle, no pivoting, band-restricted) --------------------

namespace {

[[nodiscard]] auto solve_banded_narrow(const Matrix& a, std::size_t lower_bw, std::size_t upper_bw,
                                       const Matrix& b) -> Result<Matrix> {
    if (!a.is_square() || b.rows() != a.rows() || b.cols() != 1) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const std::size_t n = a.rows();
    // A band wider than the matrix means all of it; k + bw below must not wrap.
    lower_bw = std::min(lower_bw, n);
    upper_bw = std::min(upper_bw, n);

    // Working copy of the rows of A and of the right-hand side; both mutate during
    // elimination. Only band entries are ever read/written, so out-of-band entries of `a`
    // are treated as the zeros the band declares them to be.
    std::vector<std::vector<Rational>> m(n);
    std::vector<Rational> x;
    x.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        m[i].reserve(n);
        for (std::size_t j = 0; j < n; ++j) {
            m[i].push_back(a.at(i, j));
        }
        x.push_back(b.at(i, 0));
    }

    // Forward elimination. Row k eliminates rows k+1..k+lower_bw; within each such row only
    // columns k+1..k+upper_bw are touched (row k is nonzero only there), so no fill-in
    // leaves the band.
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t k) -> Result<void> {
        const std::vector<Rational>& top = m[k];
        const Rational pivot = top[k];
        if (pivot.is_zero()) {
            return make_error<void>(MathError::domain_error);  // singular / needs pivoting
        }
        const auto band = top | std::views::drop(k + 1) | std::views::take(upper_bw);
        return try_for_each(std::views::zip(m, x) | std::views::drop(k + 1) | std::views::take(lower_bw), [&](auto below) {
            auto& [row, value] = below;
            return row[k].divide(pivot).and_then([&](const Rational& factor) {
                return try_for_each(std::views::zip(row | std::views::drop(k + 1), band), [&](auto pair) {
                    auto& [target, from] = pair;
                    return sub_prod(target, factor, from).transform(assign_to(target));
                }).and_then([&] {
                    row[k] = Rational::from_int(0);  // eliminated below the pivot
                    return sub_prod(value, factor, x[k]).transform(assign_to(value));
                });
            });
        });
    }).and_then([&] {
        // Back-substitution over the upper band: x_i = (x_i - sum_{j>i} U(i,j) x_j) / U(i,i),
        // with j running only up to i + upper_bw (U keeps A's upper bandwidth).
        std::size_t i = n;
        return try_repeat([&] { return i-- > 0; }, [&] {
            const std::vector<Rational>& row = m[i];
            return try_fold(std::views::zip(row, x) | std::views::drop(i + 1) | std::views::take(upper_bw), Rational{x[i]}, [](const Rational& sum, const auto& term) {
                const auto& [u, known] = term;
                return sub_prod(sum, u, known);
            }).and_then([&](const Rational& sum) { return sum.divide(row[i]); }).transform(assign_to(x[i]));
        });
    }).and_then([&] {
        // An empty system has the solution without rows and columns.
        return Matrix::from_entries(n, n == 0 ? 0 : 1, std::move(x));
    });
}

}  // namespace

auto solve_banded(const Matrix& a, std::size_t lower_bw, std::size_t upper_bw, const Matrix& b)
    -> Result<Matrix> {
    auto x = solve_banded_narrow(a, lower_bw, upper_bw, b);
    if (x == std::unexpected(MathError::overflow)) {
        return detail::big_banded(a, lower_bw, upper_bw, b);
    }
    return x;
}

// --- batched multi-RHS tridiagonal (parallel over columns) ------------------

auto solve_tridiagonal_batch(std::span<const Rational> sub, std::span<const Rational> diag,
                             std::span<const Rational> super, const Matrix& rhs_columns)
    -> Result<Matrix> {
    if (!tridiag_sizes_ok(sub, diag, super, rhs_columns.rows())) {
        return make_error<Matrix>(MathError::domain_error);
    }
    const std::size_t n = diag.size();
    const std::size_t k = rhs_columns.cols();

    // Factor the shared operator once; every column reuses it read-only.
    auto factor = factor_tridiagonal(sub, diag, super);
    if (factor == std::unexpected(MathError::overflow)) {
        return detail::big_batch(sub, diag, super, rhs_columns);
    }
    return factor.and_then([&](const auto& factor) -> Result<Matrix> {

        // Solve the k columns independently and in parallel. Each task extracts its own column
        // and calls the pure solve_with_factor, so the vector of results depends only on the data
        // — not on how the column range was partitioned across threads (grain 1: one task per
        // column, the backend auto-chunks). transform_index preserves index order.
        auto column_results = parallel::transform_index(
            k,
            [&](std::size_t j) -> Result<std::vector<Rational>> {
                std::vector<Rational> rhs(n);
                for (std::size_t i = 0; i < n; ++i) {
                    rhs[i] = rhs_columns.at(i, j);
                }
                return solve_with_factor(factor, rhs);
            },
            std::size_t{1});

        if (std::ranges::any_of(column_results, [](const auto& col) {
                return col == std::unexpected(MathError::overflow);
            })) {
            return detail::big_batch(sub, diag, super, rhs_columns);
        }

        // Surface the first per-column failure on the railway.
        return try_for_each(column_results, [&](const auto& col) -> Result<void> {
            return col.transform([](const auto&) {});
        }).and_then([&]() -> Result<Matrix> {
            // Assemble the n x k solution: row i gathers entry i of every column solution.
            std::vector<std::vector<Rational>> rows(n, std::vector<Rational>(k));
            for (std::size_t j = 0; j < k; ++j) {
                const std::vector<Rational>& sol = *column_results[j];
                for (std::size_t i = 0; i < n; ++i) {
                    rows[i][j] = sol[i];
                }
            }
            return Matrix::from_rows(std::move(rows));
        });
    });
}

}  // namespace nimblecas
