// Fuzz tests for nimblecas.matdecomp (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references: P A = L U multiplied out over BigRational, and each predicate written
// here from its definition.

import std;
import nimblecas.bigrational;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.matrix;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.matdecomp;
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

auto every(const Matrix& a, const auto& entry) -> bool {
    for (std::size_t i = 0; i < a.rows(); ++i) {
        for (std::size_t j = 0; j < a.cols(); ++j) {
            if (!entry(i, j)) {
                return false;
            }
        }
    }
    return true;
}

auto predicates(const Matrix& a, std::size_t low, std::size_t high) -> fuzz::Verdict {
    const bool square = a.is_square();
    const Grid g = entries(a);
    const auto zero_where = [&](const auto& outside) {
        return every(a, [&](std::size_t i, std::size_t j) {
            return !outside(i, j) || g.at(i).at(j).is_zero();
        });
    };
    const auto band = [&](std::size_t below, std::size_t above) {
        return zero_where([below, above](std::size_t i, std::size_t j) {
            return (i > j && i - j > below) || (j > i && j - i > above);
        });
    };
    const std::size_t any = a.rows() + a.cols();
    const std::vector<std::pair<bool, bool>> checks{
        {is_symmetric(a), square && every(a, [&](std::size_t i, std::size_t j) {
             return g.at(i).at(j) == g.at(j).at(i);
         })},
        {is_skew_symmetric(a), square && every(a, [&](std::size_t i, std::size_t j) {
             return g.at(i).at(j) == g.at(j).at(i).negate();
         })},
        {is_diagonal(a), square && band(0, 0)},
        {is_upper_triangular(a), square && band(0, any)},
        {is_lower_triangular(a), square && band(any, 0)},
        {is_tridiagonal(a), square && band(1, 1)},
        {is_upper_hessenberg(a), square && band(1, any)},
        {is_lower_hessenberg(a), square && band(any, 1)},
        {is_banded(a, low, high), band(low, high)},
        {is_toeplitz(a), every(a, [&](std::size_t i, std::size_t j) {
             return i == 0 || j == 0 || g.at(i).at(j) == g.at(i - 1).at(j - 1);
         })},
        {is_identity(a), square && g == identity(a.rows())}};
    std::size_t which = 0;
    for (const auto& [got, want] : checks) {
        if (got != want) {
            return std::format("predicate {} of {}", which, a.to_string());
        }
        ++which;
    }
    return fuzz::pass();
}

auto factorises(const Matrix& a) -> fuzz::Verdict {
    const auto got = lu_decompose(a);
    if (!a.is_square()) {
        return holds(!got && got == std::unexpected(MathError::domain_error), "not square");
    }
    if (!got) {
        if (got == std::unexpected(MathError::domain_error)) {
            // Singular: some combination of rows vanishes.
            const auto det = a.determinant();
            return holds(!det || det->is_zero(), "a regular matrix called singular");
        }
        return holds(allowed(got.error()), "unexpected error");
    }
    const Grid l = entries(got->l);
    const Grid u = entries(got->u);
    const Grid g = entries(a);
    const std::size_t n = a.rows();
    Grid permuted;
    std::vector<std::size_t> order = got->permutation;
    for (const std::size_t i : order) {
        permuted.push_back(g.at(i));
    }
    if (multiply(l, u) != permuted) {
        return "P A differs from L U";
    }
    int sign = 1;
    for (std::size_t i = 0; i < n; ++i) {
        while (order.at(i) != i) {
            std::swap(order.at(i), order.at(order.at(i)));
            sign = -sign;
        }
        for (std::size_t j = 0; j < n; ++j) {
            if ((i == j && l.at(i).at(j) != integer(1)) || (j > i && !l.at(i).at(j).is_zero()) ||
                (i > j && !u.at(i).at(j).is_zero())) {
                return "not triangular";
            }
        }
        if (u.at(i).at(i).is_zero()) {
            return "a zero pivot";
        }
    }
    return holds(sign == got->sign, "wrong sign");
}

}  // namespace

auto main() -> int {
    const auto sparse = fuzz::matrices(1, 5, 1, 5, fuzz::one_of(std::vector<Rational>{
                                           Rational::from_int(0), Rational::from_int(0),
                                           Rational::from_int(0), Rational::from_int(1),
                                           Rational::from_int(-1),
                                           Rational::from_int(std::numeric_limits<std::int64_t>::min())}));
    const auto matrices = fuzz::mixed(
        fuzz::mixed(fuzz::square_matrices(4, fuzz::small_rationals(5)), sparse, 0.5),
        fuzz::Arbitrary<Matrix>::make(), 0.3);
    const auto widths = fuzz::mixed(
        fuzz::mapped(fuzz::integers(0, 5), [](std::int64_t v) { return static_cast<std::size_t>(v); }),
        fuzz::one_of(std::vector<std::size_t>{std::numeric_limits<std::size_t>::max()}), 0.1);
    return fuzz::Suite("fuzz: nimblecas.matdecomp", 100)
        .function("lu_decompose",
                  [](const Matrix& a) {
                      return lu_decompose(a).transform([](const LuDecomposition& d) {
                          return d.l.to_string() + d.u.to_string() +
                                 std::format("{}{}", d.permutation, d.sign);
                      });
                  },
                  matrices)
        .function("is_symmetric", [](const Matrix& a) { return is_symmetric(a); }, matrices)
        .function("is_skew_symmetric", [](const Matrix& a) { return is_skew_symmetric(a); }, matrices)
        .function("is_diagonal", [](const Matrix& a) { return is_diagonal(a); }, matrices)
        .function("is_upper_triangular", [](const Matrix& a) { return is_upper_triangular(a); }, matrices)
        .function("is_lower_triangular", [](const Matrix& a) { return is_lower_triangular(a); }, matrices)
        .function("is_tridiagonal", [](const Matrix& a) { return is_tridiagonal(a); }, matrices)
        .function("is_upper_hessenberg", [](const Matrix& a) { return is_upper_hessenberg(a); }, matrices)
        .function("is_lower_hessenberg", [](const Matrix& a) { return is_lower_hessenberg(a); }, matrices)
        .function("is_toeplitz", [](const Matrix& a) { return is_toeplitz(a); }, matrices)
        .function("is_identity", [](const Matrix& a) { return is_identity(a); }, matrices)
        .function("is_banded",
                  [](const Matrix& a, std::size_t l, std::size_t u) { return is_banded(a, l, u); },
                  matrices, widths, widths)
        .law("factorises", factorises, matrices)
        .law("predicates", predicates, matrices, widths, widths)
        .run();
}
