// Tests for nimblecas.decomposition_methods. The equations are those with a solution in closed form: Lane and Emden for n = 0, 1
// and 5, Bratu, the circular functions; the series are theirs, and the boundary values are checked with the solution.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.expand;
import nimblecas.decomposition_methods;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Method = DecompositionMethod;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto f(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }
auto at(std::size_t derivative, BigRational point, BigRational value) -> PointCondition { return {.terms = {{derivative, point}}, .value = value}; }
auto poly(std::vector<BigRational> c) -> BigRationalPoly { return BigRationalPoly::from_coeffs(std::move(c)); }
auto value(const Result<DecompositionSolution>& s, double x, std::size_t unknown = 0) -> double {
    return s.transform([&](const DecompositionSolution& solution) {
        double sum = 0.0;
        for (const BigRational& c : solution.sums.at(unknown).coefficients() | std::views::reverse) {
            sum = sum * x + c.to_double();
        }
        return sum;
    }).value_or(std::nan(""));
}
auto starts_with(const Result<DecompositionSolution>& s, const std::vector<BigRational>& want, std::size_t unknown = 0) -> bool {
    return s && std::ranges::all_of(std::views::zip(std::views::iota(0UZ), want), [&](const auto& item) { return s->sums.at(unknown).coefficient(std::get<0>(item)) == std::get<1>(item); });
}

auto same_terms(const DecompositionSolution& a, const DecompositionSolution& b) -> bool {
    return std::ranges::equal(a.components, b.components, [](const auto& u, const auto& v) { return std::ranges::equal(u, v, [](const auto& p, const auto& r) { return p.is_equal(r); }); });
}

auto initial_values(TestContext& t) -> void {
    const DecompositionProblem cosine{"x", {{.names = {"u"}, .order = 2, .rhs = f("-u"), .conditions = {at(0, q(0), q(1)), at(1, q(0), q(0))}}}};
    t.expect(starts_with(solve_by_decomposition(cosine, {.terms = 4}), {q(1), q(0), q(-1, 2), q(0), q(1, 24), q(0), q(-1, 720), q(0), q(0)}), "u'' = -u");
    const DecompositionProblem emden{"x", {{.names = {"u"}, .order = 2, .rhs = f("-(u^5)"), .conditions = {at(0, q(0), q(1))}, .singular = q(2)}}};
    // (1 + x^2/3)^(-1/2)
    t.expect(starts_with(solve_by_decomposition(emden, {.terms = 5}), {q(1), q(0), q(-1, 6), q(0), q(1, 24), q(0), q(-5, 432), q(0), q(35, 10368)}), "Lane and Emden, n = 5");
    const DecompositionProblem isothermal{"x", {{.names = {"u"}, .order = 2, .rhs = f("-exp(u)"), .conditions = {at(0, q(0), q(0))}, .singular = q(2)}}};
    t.expect(starts_with(solve_by_decomposition(isothermal, {.terms = 4}), {q(0), q(0), q(-1, 6), q(0), q(1, 120), q(0), q(-1, 1890)}), "an isothermal sphere");
    // u' = v, v' = -u with 0 and 1: sin and cos.
    const DecompositionProblem pair{"x", {{.names = {"u"}, .order = 1, .rhs = f("v"), .conditions = {at(0, q(0), q(0))}}, {.names = {"v"}, .order = 1, .rhs = f("-u"), .conditions = {at(0, q(0), q(1))}}}};
    const auto both = solve_by_decomposition(pair, {.terms = 6});
    t.expect(starts_with(both, {q(0), q(1), q(0), q(-1, 6), q(0), q(1, 120)}) && starts_with(both, {q(1), q(0), q(-1, 2), q(0), q(1, 24)}, 1), "a system");
    // u'' = 2 u u', u(0) = 0, u'(0) = 1 is tan.
    const DecompositionProblem tangent{"x", {{.names = {"u", "du"}, .order = 2, .rhs = f("2*u*du"), .conditions = {at(0, q(0), q(0)), at(1, q(0), q(1))}}}};
    t.expect(starts_with(solve_by_decomposition(tangent, {.terms = 4}), {q(0), q(1), q(0), q(1, 3), q(0), q(2, 15), q(0), q(17, 315)}), "tan, with the first derivative");
}

auto boundary_values(TestContext& t) -> void {
    // u'' + e^u = 0, u(0) = u(1) = 0: u(1/2) = 2 ln cosh(c), the smaller root of 4 c = sqrt(2) cosh(c).
    const DecompositionProblem bratu{"x", {{.names = {"u"}, .order = 2, .rhs = f("-exp(u)"), .conditions = {at(0, q(0), q(0)), at(0, q(1), q(0))}}}};
    const auto s = solve_by_decomposition(bratu, {.terms = 14});
    t.expect(s && std::abs(value(s, 0.5) - 0.140539214400472) < 1e-8 && s->sums.front().evaluate(q(1)) == q(0), "Bratu's equation");
    // u'''' = u with u = u'' = 0 at 0 and u = 0, u'' = 1 at 1.
    const DecompositionProblem beam{"x", {{.names = {"u"}, .order = 4, .rhs = f("u"), .conditions = {at(0, q(0), q(0)), at(2, q(0), q(0)), at(0, q(1), q(0)), at(2, q(1), q(1))}}}};
    const double exact = std::sinh(0.3) / (2 * std::sinh(1.0)) - std::sin(0.3) / (2 * std::sin(1.0));
    t.expect(std::abs(value(solve_by_decomposition(beam, {.terms = 7}), 0.3) - exact) < 1e-13, "a beam");
    // u'' = u, u(0) + u'(0) = 2, u(1) - u'(1) = 0: e^x.
    const DecompositionProblem robin{"x", {{.names = {"u"}, .order = 2, .rhs = f("u"), .conditions = {{.terms = {{0, q(0)}, {1, q(0)}}, .value = q(2)}, {.terms = {{0, q(1)}, {1, q(1), q(-1)}}, .value = q(0)}}}}};
    const auto divergent = solve_by_decomposition(robin, {.terms = 6});
    t.expect_that(divergent, [&](const auto& got) { return decomposition_residual(robin, got.sums, q(1, 2)).transform([&](const auto& value) { return std::abs(value.front()) > 1e-3; }).value_or(false); }, "conditions of the third kind, a series that does not converge");
    const DecompositionProblem free{"x", {{.names = {"u"}, .order = 2, .rhs = f("u"), .conditions = {at(1, q(0), q(0)), at(1, q(1), q(1))}}}};
    t.expect(solve_by_decomposition(free).transform([](const auto&) { return 0; }) == std::unexpected(MathError::domain_error), "conditions on the slope only");
}

auto homotopies(TestContext& t) -> void {
    // u' = 1 - u^2, u(0) = 0 is tanh.
    const DecompositionProblem tanh{"x", {{.names = {"u"}, .order = 1, .rhs = f("1 - u^2"), .conditions = {at(0, q(0), q(0))}}}};
    const auto adomian = solve_by_decomposition(tanh, {.terms = 5});
    const auto hpm = solve_by_decomposition(tanh, {.method = Method::homotopy_perturbation, .terms = 6});
    t.expect(adomian && adomian->components.front().front().is_equal(poly({q(0), q(1)})) && adomian->components.at(1).front().is_equal(poly({q(0), q(0), q(0), q(-1, 3)})), "ADM starts with the source");
    t.expect(hpm && hpm->components.front().front().is_zero() && hpm->components.at(1).front().is_equal(poly({q(0), q(1)})) && hpm->components.at(2).front().is_zero(), "HPM starts with the conditions");
    const auto ham = solve_by_decomposition(tanh, {.method = Method::homotopy_analysis, .terms = 6});
    t.expect(ham && hpm && same_terms(*ham, *hpm), "HAM with hbar = -1");
    // One deformation by hand for hbar = -1/2: u_1 = x/2, u_2 = u_1/2 = x/4.
    const auto half = solve_by_decomposition(tanh, {.method = Method::homotopy_analysis, .terms = 3, .hbar = q(-1, 2)});
    t.expect(half && half->components.at(1).front().is_equal(poly({q(0), q(1, 2)})) && half->components.at(2).front().is_equal(poly({q(0), q(1, 4)})), "hbar = -1/2");
    auto guessed = tanh;
    guessed.equations.front().guess = poly({q(0), q(1)});
    const auto g = solve_by_decomposition(guessed, {.method = Method::homotopy_perturbation, .terms = 5});
    t.expect(g && adomian && same_terms(*g, *adomian), "HPM with ADM's first term as the guess");
    guessed.equations.front().guess = poly({q(1)});
    t.expect(!solve_by_decomposition(guessed, {.method = Method::homotopy_perturbation}), "a guess that misses the condition");
    // At x = 2 the series of tanh diverges; a smaller hbar converges.
    const auto best = choose_hbar(tanh, 12, q(0), q(2));
    const auto plain = solve_by_decomposition(tanh, {.method = Method::homotopy_analysis, .terms = 12});
    const auto tuned = best.and_then([&](const HbarChoice& c) { return solve_by_decomposition(tanh, {.method = Method::homotopy_analysis, .terms = 12, .hbar = c.hbar}); });
    t.expect(best && best->hbar > q(-1) && std::abs(value(tuned, 2.0) - std::tanh(2.0)) < 0.05 && std::abs(value(plain, 2.0) - std::tanh(2.0)) > 1.0, "the choice of hbar");
}

auto polynomials(TestContext& t) -> void {
    const std::vector<std::string> u{"u"};
    const auto square = adomian_expressions(f("u^2"), u, 4);
    const auto same = [](const Expr& a, std::string_view b) { return expand(a) == expand(f(b)); };
    t.expect(square && same(square->at(0), "u0^2") && same(square->at(1), "2*u0*u1") && same(square->at(2), "2*u0*u2 + u1^2") && same(square->at(3), "2*u0*u3 + 2*u1*u2"), "u^2");
    const auto exponential = adomian_expressions(f("exp(u)"), u, 3);
    t.expect(exponential && same(exponential->at(2), "exp(u0)*u2 + exp(u0)*u1^2/2"), "exp(u)");
    const auto mixed = adomian_expressions(f("u*v"), std::vector<std::string>{"u", "v"}, 3);
    t.expect(mixed && same(mixed->at(2), "u0*v2 + u1*v1 + u2*v0"), "u v");
    t.expect(!adomian_expressions(f("u + u1"), u, 3) && !adomian_expressions(f("u"), u, 0) && !adomian_expressions(f("u"), {}, 2), "refused");
}

auto refusals(TestContext& t) -> void {
    const auto why = [](const DecompositionProblem& p, const DecompositionOptions& o = {}) { return solve_by_decomposition(p, o).transform([](const auto&) { return 0; }).error_or(MathError::undefined_value); };
    const auto one = [](std::string_view rhs, BigRational start) { return DecompositionProblem{"x", {{.names = {"u"}, .order = 1, .rhs = f(rhs), .conditions = {at(0, q(0), start)}}}}; };
    t.expect(why(one("u + y", q(1))) == MathError::domain_error && why(one("exp(u)", q(1))) == MathError::not_implemented && why(one("1/(1 + x)", q(1))) == MathError::not_implemented, "right sides");
    t.expect(why(one("u", q(1)), {.terms = 25}) == MathError::domain_error && why(one("u", q(1)), {.method = Method::homotopy_analysis, .hbar = q(0)}) == MathError::domain_error, "options");
    t.expect(why({"u", one("u", q(1)).equations}) == MathError::domain_error && why({"x", {}}) == MathError::domain_error, "names and sizes");
    t.expect(starts_with(solve_by_decomposition(one("sqrt(u)", q(1, 4)), {.terms = 4}), {q(1, 4), q(1, 2), q(1, 4), q(0)}), "u' = sqrt(u) from 1/4: (x + 1)^2 / 4");
    t.expect(starts_with(solve_by_decomposition(one("1/u", q(1)), {.terms = 4}), {q(1), q(1), q(-1, 2), q(1, 2)}), "u' = 1/u: sqrt(1 + 2 x)");
    t.expect(starts_with(solve_by_decomposition(one("-u*ln(u) + 1", q(1)), {.method = Method::homotopy_perturbation, .terms = 4}), {q(1), q(1), q(-1, 2)}), "a logarithm");
    t.expect(starts_with(solve_by_decomposition(one("cos(u)", q(0)), {.method = Method::homotopy_perturbation, .terms = 7}), {q(0), q(1), q(0), q(-1, 6), q(0), q(1, 24)}), "u' = cos(u): the Gudermannian function");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.decomposition_methods")
        .test("initial values", initial_values)
        .test("boundary values", boundary_values)
        .test("homotopies", homotopies)
        .test("polynomials", polynomials)
        .test("refusals", refusals)
        .run();
}
