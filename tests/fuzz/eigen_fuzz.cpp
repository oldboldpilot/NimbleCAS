// Fuzz tests for nimblecas.eigen (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references: det(x I - A) by elimination at enough points, A v = lambda v, and
// triangular matrices of chosen diagonal hidden by a change of basis.

import std;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.core;
import nimblecas.eigen;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.matrix;
import nimblecas.ratpoly;

using namespace nimblecas;

namespace {

using Grid = std::vector<std::vector<BigRational>>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto integer(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto wide(const Rational& r) -> BigRational {
    return to_bigratpoly(RationalPoly::constant(r)).coefficient(0);
}

auto entries(const Matrix& m) -> Grid {
    Grid out(m.rows(), std::vector<BigRational>(m.cols()));
    for (std::size_t i = 0; i < m.rows(); ++i) {
        for (std::size_t j = 0; j < m.cols(); ++j) {
            out.at(i).at(j) = wide(m.at(i, j));
        }
    }
    return out;
}

auto multiply(const Grid& a, const Grid& b) -> Grid {
    Grid out;
    for (const auto& row : a) {
        std::vector<BigRational> next(b.empty() ? 0 : b.front().size());
        auto other = b.begin();
        for (const BigRational& x : row) {
            for (auto&& [sum, y] : std::views::zip(next, *other++)) {
                sum = sum.add(x.multiply(y));
            }
        }
        out.push_back(std::move(next));
    }
    return out;
}

auto identity(std::size_t n) -> Grid {
    Grid out(n, std::vector<BigRational>(n));
    std::size_t i = 0;
    for (auto& row : out) {
        row.at(i++) = integer(1);
    }
    return out;
}

// What a refusal may be for exact work with a budget and int64 results.
auto allowed(MathError e) -> bool {
    return e == MathError::overflow || e == MathError::not_implemented;
}

auto text(const Result<Matrix>& r) -> Result<std::string> {
    return r.transform([](const Matrix& m) { return m.to_string(); });
}

// det(x I - A) evaluated at x, by elimination here.
auto determinant_of(Grid m) -> BigRational {
    BigRational det = integer(1);
    for (std::size_t c = 0; c < m.size(); ++c) {
        const auto pivot = std::ranges::find_if(
            m | std::views::drop(c), [c](const auto& row) { return !row.at(c).is_zero(); });
        if (pivot == m.end()) {
            return BigRational{};
        }
        if (std::addressof(*pivot) != std::addressof(m.at(c))) {
            std::swap(m.at(c), *pivot);
            det = det.negate();
        }
        det = det.multiply(m.at(c).at(c));
        for (std::size_t r = c + 1; r < m.size(); ++r) {
            const auto factor = *m.at(r).at(c).divide(m.at(c).at(c));
            for (auto&& [to, from] : std::views::zip(m.at(r), m.at(c))) {
                to = to.subtract(factor.multiply(from));
            }
        }
    }
    return det;
}

auto shifted(Grid a, const BigRational& x) -> Grid {
    std::size_t i = 0;
    for (auto& row : a) {
        std::size_t j = 0;
        for (auto& v : row) {
            v = i == j ? x.subtract(v) : v.negate();
            ++j;
        }
        ++i;
    }
    return a;
}

// p is monic of degree n and equals det(x I - A) at n + 1 points.
auto is_characteristic(const BigRationalPoly& p, const Grid& a) -> bool {
    const auto n = static_cast<std::int64_t>(a.size());
    if (p.degree() != n || p.leading_coefficient() != integer(1)) {
        return false;
    }
    for (std::int64_t x = 0; x <= n; ++x) {
        BigRational value;
        for (const BigRational& c : p.coefficients() | std::views::reverse) {
            value = value.multiply(integer(x)).add(c);
        }
        if (value != determinant_of(shifted(a, integer(x)))) {
            return false;
        }
    }
    return true;
}

// An upper triangular matrix with the given diagonal, hidden by row t += row s and
// column s -= column t.
auto planted_matrix(const std::vector<std::int64_t>& diagonal,
                    const std::vector<std::int64_t>& above,
                    const std::vector<std::int64_t>& moves) -> std::vector<std::vector<std::int64_t>> {
    const std::size_t n = diagonal.size();
    std::vector<std::vector<std::int64_t>> a(n, std::vector<std::int64_t>(n));
    auto extra = above.begin();
    for (std::size_t i = 0; i < n; ++i) {
        a.at(i).at(i) = diagonal.at(i);
        for (std::size_t j = i + 1; j < n; ++j) {
            a.at(i).at(j) = extra == above.end() ? 0 : *extra++;
        }
    }
    const auto size = static_cast<std::int64_t>(n);
    for (const std::int64_t move : moves) {
        const auto s = static_cast<std::size_t>(move % size);
        const auto t = static_cast<std::size_t>((move / size) % size);
        if (s == t) {
            continue;
        }
        for (auto&& [to, from] : std::views::zip(a.at(t), a.at(s))) {
            to += from;
        }
        for (auto& row : a) {
            row.at(s) -= row.at(t);
        }
    }
    return a;
}

auto spectrum(std::vector<std::int64_t> diagonal)
    -> std::vector<std::pair<std::int64_t, std::int64_t>> {
    std::ranges::sort(diagonal);
    std::vector<std::pair<std::int64_t, std::int64_t>> out;
    for (const std::int64_t v : diagonal) {
        if (out.empty() || out.back().first != v) {
            out.emplace_back(v, 0);
        }
        ++out.back().second;
    }
    return out;
}

auto matrix_of(const std::vector<std::vector<std::int64_t>>& a) -> Matrix {
    std::vector<std::vector<Rational>> rows;
    for (const auto& row : a) {
        rows.emplace_back(std::from_range, row | std::views::transform(&Rational::from_int));
    }
    return *Matrix::from_rows(std::move(rows));
}

// Every returned vector is in the kernel, and their number is n - rank.
auto is_eigenspace(const Grid& a, const BigRational& value,
                   const std::vector<std::vector<Rational>>& basis) -> bool {
    Grid m = shifted(a, value);
    std::size_t rank = 0;
    for (std::size_t c = 0; c < a.size() && rank < a.size(); ++c) {
        const auto pivot = std::ranges::find_if(
            m | std::views::drop(rank), [c](const auto& row) { return !row.at(c).is_zero(); });
        if (pivot == m.end()) {
            continue;
        }
        std::swap(m.at(rank), *pivot);
        for (std::size_t r = rank + 1; r < a.size(); ++r) {
            const auto factor = *m.at(r).at(c).divide(m.at(rank).at(c));
            for (auto&& [to, from] : std::views::zip(m.at(r), m.at(rank))) {
                to = to.subtract(factor.multiply(from));
            }
        }
        ++rank;
    }
    if (basis.size() != a.size() - rank) {
        return false;
    }
    std::set<std::size_t> own;
    for (const auto& v : basis) {
        Grid column;
        for (const Rational& x : v) {
            column.push_back({wide(x)});
        }
        const auto image = multiply(a, column);
        for (std::size_t i = 0; i < a.size(); ++i) {
            if (image.at(i).front() != value.multiply(column.at(i).front())) {
                return false;
            }
        }
    }
    return true;
}

auto any_matrix(const Matrix& a, const Rational& guess) -> fuzz::Verdict {
    const auto p = characteristic_polynomial_int64(a);
    const auto values = rational_eigenvalues_int64(a);
    const auto space = eigenvectors_for(a, guess);
    if (!a.is_square()) {
        return holds(!p && !values && !space && p == std::unexpected(MathError::domain_error), "not square");
    }
    const Grid g = entries(a);
    if (p) {
        if (!is_characteristic(to_bigratpoly(*p), g)) {
            return "not the characteristic polynomial";
        }
    } else if (!allowed(p.error())) {
        return "unexpected error";
    }
    if (values) {
        for (const auto& [value, multiplicity] : *values) {
            const auto basis = eigenvectors_for(a, value);
            if (multiplicity < 1 || !determinant_of(shifted(g, wide(value))).is_zero()) {
                return "not an eigenvalue";
            }
            if (basis && (basis->empty() || !is_eigenspace(g, wide(value), *basis) ||
                          std::ssize(*basis) > multiplicity)) {
                return "wrong eigenspace";
            }
        }
    } else if (!allowed(values.error())) {
        return "unexpected error";
    }
    if (space) {
        return holds(is_eigenspace(g, wide(guess), *space), "wrong kernel");
    }
    return holds(allowed(space.error()), "unexpected error");
}

auto planted(const std::vector<std::int64_t>& diagonal, const std::vector<std::int64_t>& above,
             const std::vector<std::int64_t>& moves) -> fuzz::Verdict {
    const Matrix a = matrix_of(planted_matrix(diagonal, above, moves));
    const auto got = rational_eigenvalues_int64(a);
    if (!got) {
        return std::format("refused {}", a.to_string());
    }
    const auto want = spectrum(diagonal);
    return holds(std::ranges::equal(*got, want,
                                    [](const auto& x, const auto& y) {
                                        return x.first == Rational::from_int(y.first) &&
                                               x.second == y.second;
                                    }),
                 std::format("wrong eigenvalues of {}", a.to_string()));
}

}  // namespace

auto main() -> int {
    const auto square = fuzz::square_matrices(4, fuzz::small_rationals(5));
    const auto matrices = fuzz::mixed(square, fuzz::Arbitrary<Matrix>::make(), 0.3);
    const auto guesses = fuzz::mixed(fuzz::small_rationals(5), fuzz::rationals(), 0.2);
    return fuzz::Suite("fuzz: nimblecas.eigen", 100)
        .function("characteristic_polynomial_int64",
                  [](const Matrix& a) {
                      return characteristic_polynomial_int64(a).transform(
                          [](const RationalPoly& p) { return p.to_string(); });
                  },
                  matrices)
        .function("rational_eigenvalues_int64",
                  [](const Matrix& a) { return rational_eigenvalues_int64(a); }, matrices)
        .function("eigenvectors_for",
                  [](const Matrix& a, const Rational& v) { return eigenvectors_for(a, v); },
                  matrices, guesses)
        .law("any_matrix", any_matrix, matrices, guesses)
        .law("planted", planted, fuzz::vectors_of(fuzz::integers(-4, 4), 1, 6),
             fuzz::vectors_of(fuzz::integers(-5, 5), 0, 15),
             fuzz::vectors_of(fuzz::integers(0, 97), 0, 6))
        .run();
}
