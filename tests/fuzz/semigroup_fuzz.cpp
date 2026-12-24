// Fuzz tests for nimblecas.semigroup (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Solutions are substituted back, a flow is compared with the flow in two steps, and the verdicts with the traces and
// determinants of 2 x 2 matrices.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.rational;
import nimblecas.matrix;
import nimblecas.rational_tools;
import nimblecas.ratpoly.rational;
import nimblecas.semigroup;

using namespace nimblecas;

namespace {

using i64 = std::int64_t;
using Values = std::vector<Rational>;

constexpr i64 kManyTerms = std::numeric_limits<i64>::max();

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto r(i64 v) -> Rational { return Rational::from_int(v); }

// The rows x cols matrix with the entries of v, which has at least 16.
auto matrix(const Values& v, i64 rows, i64 cols, std::size_t from = 0) -> Matrix {
    if (rows == 0) {  // a list of no rows has no width
        return Matrix::zero(0, static_cast<std::size_t>(cols));
    }
    return matrix_of(static_cast<std::size_t>(rows), static_cast<std::size_t>(cols), [&](std::size_t i, std::size_t j) { return v.at((from + i * 4 + j) % v.size()); }).value_or(Matrix::zero(0, 0));
}
auto nilpotent(const Values& v, i64 n) -> Matrix {
    const auto size = static_cast<std::size_t>(n);
    return matrix_of(size, size, [&](std::size_t i, std::size_t j) { return i < j ? v.at(i * 4 + j) : Rational{}; }).value_or(Matrix::zero(0, 0));
}
auto regular(const Result<Matrix>& a) -> bool { return a && std::cmp_equal(a->rank(), a->rows()); }

auto resolvent_inverts(const Values& v, i64 n, const Rational& lambda) -> fuzz::Verdict {
    const Matrix a = matrix(v, n, n);
    const auto shifted = Matrix::identity(a.rows()).scale(lambda) - a;
    const auto inverse = resolvent(a, lambda);
    if (!inverse) {
        return holds(inverse == std::unexpected(MathError::overflow) || !regular(shifted), "a regular matrix was refused");
    }
    const auto product = shifted * *inverse;
    return product ? holds(product->is_equal(Matrix::identity(a.rows())), "not the inverse") : fuzz::skip();
}
auto sylvester_back(const Values& v, i64 m, i64 n, const Values& right) -> fuzz::Verdict {
    const Matrix a = matrix(v, m, m);
    const Matrix b = matrix(v, n, n, 5);
    const Matrix c = matrix(right, m, n);
    const auto x = sylvester_solve(a, b, c);
    const auto left = x.and_then([&](const Matrix& s) { return a.multiply(s) + s.multiply(b); });
    const auto y = lyapunov_equation(a, matrix(right, m, m));
    const auto twice = y.and_then([&](const Matrix& s) { return a.multiply(s) + s * a.transpose(); });
    return holds((!left || left->is_equal(c)) && (!twice || twice->is_equal(matrix(right, m, m))), "the solution does not solve the equation");
}
auto norms(const Values& v, i64 m, i64 n) -> fuzz::Verdict {
    const Matrix a = matrix(v, m, n);
    const auto radius = spectral_radius(a);
    const auto most = operator_norm_inf(a);
    const bool square = m == n;
    const bool within = !radius || !most || !(most->subtract(radius->value).value_or(r(0)).numerator() < 0);
    const auto turned = adjoint(a).and_then([](const Matrix& t) { return operator_norm_1(t); });
    return holds(turned == most && within && (square || radius == std::unexpected(MathError::domain_error)), "a norm of the transpose differs, or a radius above the norm");
}
auto spectra(const Values& v, i64 n) -> fuzz::Verdict {
    const Matrix a = matrix(v, n, n);
    return spectrum(a).transform([&](const Spectrum& s) {
        const bool roots = std::ranges::all_of(s.rational_values, [&](const auto& value) { return !regular(Matrix::identity(a.rows()).scale(value.first) - a); });
        return holds(roots && s.dimension == n && s.rational_count <= n && s.fully_extracted == (s.rational_count == n), "a value that is no eigenvalue, or a wrong count");
    }).value_or(fuzz::skip());
}
// For a nilpotent generator the flow over s + t is the flow over t after that over s, with a constant force too.
auto flows(const Values& v, i64 n, const Rational& s, const Rational& t) -> fuzz::Verdict {
    const Matrix a = nilpotent(v, n);
    const Matrix start = matrix(v, n, 1, 3);
    const std::vector<Matrix> force{matrix(v, n, 1, 6)};
    const auto after = [&](const Matrix& u, const Rational& time) { return variation_of_constants(a, u, force, time, kManyTerms); };
    const auto at_once = s.add(t).and_then([&](const Rational& sum) { return after(start, sum); });
    const auto in_steps = after(start, s).and_then([&](const Matrix& u) { return after(u, t); });
    const auto free = variation_of_constants(a, start, {}, t, kManyTerms);
    const auto cauchy = pde_semigroup_solution(a, start, t, kManyTerms);
    const auto applied = semigroup(a, t, kManyTerms).and_then([&](const Matrix& flow) { return flow.multiply(start); });
    return holds((!at_once || !in_steps || at_once->is_equal(*in_steps)) && free == cauchy && cauchy == cauchy_solution(a, start, t, kManyTerms) && cauchy == applied &&
                     verify_semigroup_property(a, s, t, kManyTerms).value_or(true),
                 "the flow in two steps differs");
}
// The solution of u' = c s^j from 0 is c t^(j + 1) / (j + 1).
auto pure_forces(const Values& v, i64 n, i64 j, const Rational& t) -> fuzz::Verdict {
    const auto size = static_cast<std::size_t>(n);
    const Matrix none = Matrix::zero(size, 1);
    const Matrix c = matrix(v, n, 1);
    std::vector<Matrix> force(static_cast<std::size_t>(j) + 1, none);
    force.back() = c;
    const auto weight = rational_power(t, static_cast<std::size_t>(j) + 1) / r(j + 1);
    const auto want = weight.and_then([&](const Rational& w) { return c.scale(w); });
    const auto got = variation_of_constants(Matrix::zero(size, size), none, force, t, kManyTerms);
    return want && got ? holds(want->is_equal(*got), "not the integral of the force") : fuzz::skip();
}
auto verdicts(const Values& v, const Rational& x, const Rational& y) -> fuzz::Verdict {
    const Matrix a = matrix(v, 2, 2);
    const auto trace = a.trace();
    const auto det = a.determinant();
    const auto stable = is_hurwitz(a);
    const auto dissipative = is_dissipative(a);
    const Values point{x, y};
    const auto form = matrix_of(2, 1, [&](std::size_t i, std::size_t) { return rational_dot(row_of(a, i), point); }).and_then([&](const Matrix& ax) { return rational_dot(column_of(ax, 0), point); });
    const bool same = !stable || !trace || !det || *stable == (trace->numerator() < 0 && det->numerator() > 0);
    return holds(same && is_contraction_generator(a) == dissipative && !(dissipative.value_or(false) && form.value_or(r(0)).numerator() > 0), "a wrong verdict");
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::small_rationals(3);
    const auto entries = fuzz::vectors_of(fuzz::mixed(small, fuzz::rationals(), 0.02), 16, 16);
    const auto sizes = fuzz::integers(0, 4);
    return fuzz::Suite("fuzz: nimblecas.semigroup")
        .law("resolvent_inverts", resolvent_inverts, entries, sizes, small)
        .law("sylvester_back", sylvester_back, entries, fuzz::integers(0, 3), fuzz::integers(0, 3), entries)
        .law("norms", norms, entries, sizes, sizes)
        .law("spectra", spectra, entries, sizes)
        .law("flows", flows, entries, sizes, small, small)
        .law("pure_forces", pure_forces, entries, sizes, fuzz::integers(0, 6), small)
        .law("verdicts", verdicts, entries, small, small)
        .excluded("resolvent", "law resolvent_inverts")
        .excluded("spectrum", "law spectra")
        .excluded("spectral_radius", "law norms")
        .excluded("adjoint", "law norms")
        .excluded("operator_norm_1", "law norms")
        .excluded("operator_norm_inf", "law norms")
        .excluded("semigroup", "law flows")
        .excluded("cauchy_solution", "law flows")
        .excluded("verify_semigroup_property", "law flows")
        .excluded("pde_semigroup_solution", "law flows")
        .excluded("variation_of_constants", "laws flows and pure_forces")
        .excluded("is_dissipative", "law verdicts")
        .excluded("is_contraction_generator", "law verdicts")
        .excluded("is_hurwitz", "law verdicts")
        .excluded("sylvester_solve", "law sylvester_back")
        .excluded("lyapunov_equation", "law sylvester_back")
        .run();
}
