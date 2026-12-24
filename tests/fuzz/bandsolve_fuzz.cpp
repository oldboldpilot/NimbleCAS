// Fuzz tests for nimblecas.bandsolve (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A solution is put back into the system and the residual computed here over the big
// rationals, on the matrix that the band declares.

import std;
import nimblecas.core;
import nimblecas.bandsolve;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.rational;
import nimblecas.matrix;
import nimblecas.ratpoly.rational;

using namespace nimblecas;

namespace {

using Vec = std::vector<Rational>;

auto big(const Rational& r) -> BigRational {
    return *BigRational::from_int(r.numerator())
                .divide(BigRational::from_int(r.denominator()));
}

auto at(const Vec& v, std::size_t i) -> Rational {
    return v.empty() ? Rational{} : *std::next(v.begin(), static_cast<std::ptrdiff_t>(i % v.size()));
}

// An n x n matrix whose entries come from the pool, zero outside the band.
auto banded(const Vec& pool, std::size_t n, std::size_t lower, std::size_t upper)
    -> Result<Matrix> {
    std::vector<Vec> rows;
    for (std::size_t i = 0; i < n; ++i) {
        Vec row;
        for (std::size_t j = 0; j < n; ++j) {
            const bool inside = i >= j ? i - j <= lower : j - i <= upper;
            row.push_back(inside ? at(pool, i * 7 + j) : Rational{});
        }
        rows.push_back(std::move(row));
    }
    return Matrix::from_rows(std::move(rows));
}

// Column `column` of x solves a x = that column of b.
auto solves(const Matrix& a, const Matrix& x, const Matrix& b) -> bool {
    if (x.rows() != a.cols() || x.cols() != b.cols()) {
        return false;
    }
    for (std::size_t c = 0; c < b.cols(); ++c) {
        for (std::size_t i = 0; i < a.rows(); ++i) {
            BigRational sum;
            for (std::size_t j = 0; j < a.cols(); ++j) {
                sum = sum.add(big(a.at(i, j)).multiply(big(x.at(j, c))));
            }
            if (!(sum == big(b.at(i, c)))) {
                return false;
            }
        }
    }
    return true;
}

auto column(const Vec& v) -> Result<Matrix> {
    std::vector<Vec> rows;
    for (const Rational& r : v) {
        rows.push_back({r});
    }
    return Matrix::from_rows(std::move(rows));
}

auto band(const Vec& pool, const Vec& rhs, std::size_t n, std::size_t lower, std::size_t upper)
    -> fuzz::Verdict {
    const auto a = banded(pool, n, lower, upper);
    Vec values;
    for (std::size_t i = 0; i < n; ++i) {
        values.push_back(at(rhs, i));
    }
    const auto b = column(values);
    if (!a || !b) {
        return fuzz::skip();
    }
    const auto x = solve_banded(*a, lower, upper, *b);
    if (!x) {
        return fuzz::skip();
    }
    return solves(*a, *x, *b) ? fuzz::pass() : fuzz::Verdict{"A x is not b"};
}

auto tridiagonal(const Vec& pool, const Vec& rhs, std::size_t n) -> fuzz::Verdict {
    const auto a = banded(pool, n, 1, 1);
    if (n == 0 || !a) {
        return fuzz::skip();
    }
    Vec sub;
    Vec diag;
    Vec super;
    Vec values;
    for (std::size_t i = 0; i < n; ++i) {
        diag.push_back(a->at(i, i));
        values.push_back(at(rhs, i));
        if (i + 1 < n) {
            sub.push_back(a->at(i + 1, i));
            super.push_back(a->at(i, i + 1));
        }
    }
    const auto b = column(values);
    const auto x = solve_tridiagonal(sub, diag, super, values);
    const auto batch = b ? solve_tridiagonal_batch(sub, diag, super, *b) : b;
    if (!x) {
        // The batch must fail with it.
        return batch ? fuzz::Verdict{"batch solves what one column does not"} : fuzz::skip();
    }
    const auto solution = column(*x);
    if (!solution || !solves(*a, *solution, *b)) {
        return "A x is not b";
    }
    return batch && *batch == *solution ? fuzz::pass() : fuzz::Verdict{"batch differs"};
}

}  // namespace

auto main() -> int {
    // The odd large entry drives the elimination past 64 bits.
    const auto entry = fuzz::mixed(fuzz::small_rationals(6), fuzz::rationals(), 0.15);
    const auto pool = fuzz::vectors_of(entry, 1, 40);
    const auto diagonal = fuzz::vectors_of(entry, 0, 6);
    const auto size = fuzz::mapped(fuzz::integers(1, 6),
                                   [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto width = fuzz::mixed(size, fuzz::Arbitrary<std::size_t>::make(), 0.3);
    const auto matrices = fuzz::matrices(1, 4, 1, 4, entry);
    // Mostly the lengths of a 3 x 3 system, sometimes any.
    const auto off = fuzz::mixed(fuzz::vectors_of(entry, 2, 2), diagonal, 0.15);
    const auto centre = fuzz::mixed(fuzz::vectors_of(entry, 3, 3), diagonal, 0.15);
    const auto columns = fuzz::mixed(fuzz::matrices(3, 3, 1, 3, entry), matrices, 0.15);
    return fuzz::Suite("fuzz: nimblecas.bandsolve", 200)
        .function("solve_tridiagonal",
                  [](const Vec& a, const Vec& b, const Vec& c, const Vec& d) {
                      return solve_tridiagonal(a, b, c, d);
                  },
                  off, centre, off, centre)
        .function("solve_banded", solve_banded, matrices, width, width, matrices)
        .function("solve_tridiagonal_batch",
                  [](const Vec& a, const Vec& b, const Vec& c, const Matrix& d) {
                      return solve_tridiagonal_batch(a, b, c, d);
                  },
                  off, centre, off, columns)
        .law("band", band, pool, pool, size, width, width)
        .law("tridiagonal", tridiagonal, pool, pool, size)
        .run();
}
