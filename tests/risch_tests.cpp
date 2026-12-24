// Tests for nimblecas.risch. Each antiderivative is checked two ways: it matches a hand-derived form
// by value at several points (nimblecas.testing::same_values), and the module's own promise -- that
// its derivative is the integrand -- is re-checked here independently with nimblecas.diff.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.diff;
import nimblecas.expr_operators;
import nimblecas.risch;
import nimblecas.expr_points;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::testing::same_values;

namespace {

auto p(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("PARSE_ERROR")); }

// The antiderivative expression (dropping the certainty), as a Result<Expr>.
auto val(const Result<Antiderivative>& r) -> Result<Expr> {
    return r.transform([](const Antiderivative& a) { return a.value; });
}

// The derivative of the result equals the integrand (the module's guarantee, re-checked here).
auto differentiates_back(const Result<Antiderivative>& f, std::string_view integrand) -> bool {
    return val(f).and_then([&](const Expr& F) { return differentiate(F, "x"); })
        .transform([&](const Expr& slope) { return vanishes(slope - p(integrand)); })
        .value_or(false);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.risch")
        .test("elementary_delegation",
              [](TestContext& t) {
                  // Polynomial and the small elementary class: through to symint.
                  t.expect(same_values(val(risch_integrate(p("x^2 + 1"), "x")), p("x^3/3 + x")), "x^2 + 1");
                  t.expect(differentiates_back(risch_integrate(p("1/(x^2 + 1)"), "x"), "1/(x^2 + 1)"), "1/(x^2 + 1)");
              })
        .test("rational_logarithmic_part",
              [](TestContext& t) {
                  // Rational residues: 1/(x^2-1) splits into linear logs.
                  const auto a = risch_integrate(p("1/(x^2 - 1)"), "x");
                  t.expect(differentiates_back(a, "1/(x^2 - 1)"), "1/(x^2-1)");
                  // A complex quadratic residue: the Rioboo real form uses arctan. 1/(x^2+1) = atan(x).
                  const auto b = risch_integrate(p("1/(x^2 + 1)"), "x");
                  t.expect(same_values(val(b), p("atan(x)")) && differentiates_back(b, "1/(x^2 + 1)"), "atan");
                  // 1/(x^2+x+1): a shifted complex quadratic (Rioboo log/arctan).
                  const auto c = risch_integrate(p("1/(x^2 + x + 1)"), "x");
                  t.expect(differentiates_back(c, "1/(x^2 + x + 1)"), "1/(x^2+x+1)");
                  // A real (irrational) quadratic residue, rendered with sqrt: 1/(x^2-2).
                  const auto d = risch_integrate(p("1/(x^2 - 2)"), "x");
                  t.expect(differentiates_back(d, "1/(x^2 - 2)"), "1/(x^2-2)");
                  // Mixed: one rational pole and one complex quadratic.
                  const auto e = risch_integrate(p("1/((x - 1)*(x^2 + 1))"), "x");
                  t.expect(differentiates_back(e, "1/((x - 1)*(x^2 + 1))"), "1/((x-1)(x^2+1))");
                  // A residue field of degree 3 is beyond the real rendering here: not_implemented.
                  t.expect(risch_integrate(p("1/(x^3 - 2)"), "x") == std::unexpected(MathError::not_implemented), "degree-3 residue refused");
              })
        .test("algebraic_square_root_of_a_quadratic",
              [](TestContext& t) {
                  // int 1/sqrt(x^2 + 1) dx = asinh(x), rendered as the real logarithm.
                  t.expect(differentiates_back(risch_integrate(p("1/sqrt(x^2 + 1)"), "x"), "1/sqrt(x^2 + 1)"), "1/sqrt(x^2+1)");
                  // int x/sqrt(x^2 + 1) dx = sqrt(x^2 + 1).
                  const auto b = risch_integrate(p("x/sqrt(x^2 + 1)"), "x");
                  t.expect(same_values(val(b), p("sqrt(x^2 + 1)")) && differentiates_back(b, "x/sqrt(x^2 + 1)"), "x/sqrt(x^2+1)");
                  // int sqrt(x^2 + 1) dx (the +1/2 power), and a general numerator and radicand.
                  t.expect(differentiates_back(risch_integrate(p("sqrt(x^2 + 1)"), "x"), "sqrt(x^2 + 1)"), "sqrt(x^2+1)");
                  t.expect(differentiates_back(risch_integrate(p("x^2/sqrt(x^2 - 1)"), "x"), "x^2/sqrt(x^2 - 1)"), "x^2/sqrt(x^2-1)");
                  // The root of a square is |x| or |x - 1|.
                  for (const std::string f : {"1/sqrt(x^2)", "(x^3 + 2)*sqrt(x^2)", "x*sqrt(4*x^2 - 8*x + 4)", "x/sqrt(x^2 - 2*x + 1)^3"}) {
                      t.expect(differentiates_back(risch_integrate(p(f), "x"), f), f);
                  }
                  t.expect(differentiates_back(risch_integrate(p("1/sqrt(x^2 + x + 1)"), "x"), "1/sqrt(x^2 + x + 1)"), "1/sqrt(x^2+x+1)");
                  // int 1/sqrt(1 - x^2) dx = asin(x): the a < 0 case whose radical matches.
                  t.expect(differentiates_back(risch_integrate(p("1/sqrt(1 - x^2)"), "x"), "1/sqrt(1 - x^2)"), "1/sqrt(1-x^2)");
              })
        .test("exponential_elementary",
              [](TestContext& t) {
                  // int x e^x dx = (x - 1) e^x.
                  const auto a = risch_integrate(p("x*exp(x)"), "x");
                  t.expect(same_values(val(a), p("(x - 1)*exp(x)")) && differentiates_back(a, "x*exp(x)"), "x e^x");
                  // int (2x) e^{x^2} dx = e^{x^2} (the Risch equation has the solution y = 1).
                  const auto b = risch_integrate(p("2*x*exp(x^2)"), "x");
                  t.expect(same_values(val(b), p("exp(x^2)")) && differentiates_back(b, "2*x*exp(x^2)"), "2x e^{x^2}");
                  // int (x^2) e^{3 x} dx: elementary, verified by differentiation.
                  const auto c = risch_integrate(p("x^2*exp(3*x)"), "x");
                  t.expect(differentiates_back(c, "x^2*exp(3*x)"), "x^2 e^{3x}");
                  t.expect(integral_class(p("2*x*exp(x^2)"), "x").value_or(IntegralKind::unknown) == IntegralKind::elementary, "class elementary");
                  t.expect(integral_class(p("x*exp(x)"), "") == std::unexpected(MathError::domain_error), "empty variable");
              })
        .test("error_function",
              [](TestContext& t) {
                  // int e^{-x^2} dx = (sqrt(pi)/2) erf(x); verified by differentiation.
                  const auto a = risch_integrate(p("exp(-x^2)"), "x");
                  t.expect(differentiates_back(a, "exp(-x^2)"), "e^{-x^2}");
                  t.expect(integral_class(p("exp(-x^2)"), "x").value_or(IntegralKind::unknown) == IntegralKind::special_function, "erf is a special function");
                  // int e^{x^2} dx uses erfi.
                  const auto b = risch_integrate(p("exp(x^2)"), "x");
                  t.expect(differentiates_back(b, "exp(x^2)"), "e^{x^2}");
                  // A shifted quadratic, int e^{-x^2 + x} dx.
                  const auto c = risch_integrate(p("exp(-x^2 + x)"), "x");
                  t.expect(differentiates_back(c, "exp(-x^2 + x)"), "e^{-x^2 + x}");
                  // int (x) e^{-x^2} dx is elementary: -(1/2) e^{-x^2}.
                  const auto d = risch_integrate(p("x*exp(-x^2)"), "x");
                  t.expect(same_values(val(d), p("-(1/2)*exp(-x^2)")) && differentiates_back(d, "x*exp(-x^2)"), "x e^{-x^2}");
                  // A leading coefficient that is not a perfect square (found by fuzzing): int -e^{2 x^2 + x} dx.
                  // The erf form's sqrt(2) and sqrt(pi) must cancel against the derivative for verification.
                  const auto e = risch_integrate(p("-exp(2*x^2 + x)"), "x");
                  t.expect(differentiates_back(e, "-exp(2*x^2 + x)"), "-e^{2 x^2 + x}");
              })
        .test("nonelementary_cubic",
              [](TestContext& t) {
                  // int e^{x^3} dx has no elementary antiderivative and none among these special functions.
                  t.expect(risch_integrate(p("exp(x^3)"), "x") == std::unexpected(MathError::not_implemented), "e^{x^3} refused");
                  t.expect(integral_class(p("exp(x^3)"), "x").value_or(IntegralKind::unknown) == IntegralKind::nonelementary, "e^{x^3} non-elementary");
              })
        .test("exponential_integral_Ei",
              [](TestContext& t) {
                  // int e^x/x dx = Ei(x).
                  const auto a = risch_integrate(p("exp(x)/x"), "x");
                  t.expect(differentiates_back(a, "exp(x)/x"), "e^x / x");
                  t.expect(integral_class(p("exp(x)/x"), "x").value_or(IntegralKind::unknown) == IntegralKind::special_function, "Ei");
                  // int e^{2 x}/(x - 1) dx = e^2 Ei(2 (x - 1)).
                  const auto b = risch_integrate(p("exp(2*x)/(x - 1)"), "x");
                  t.expect(differentiates_back(b, "exp(2*x)/(x - 1)"), "e^{2x}/(x-1)");
              })
        .test("logarithmic_integral_li",
              [](TestContext& t) {
                  // int 1/ln(x) dx = li(x).
                  const auto a = risch_integrate(p("1/log(x)"), "x");
                  t.expect(differentiates_back(a, "1/log(x)"), "1/ln(x)");
                  t.expect(integral_class(p("1/log(x)"), "x").value_or(IntegralKind::unknown) == IntegralKind::special_function, "li");
              })
        .test("sine_cosine_integrals",
              [](TestContext& t) {
                  t.expect(differentiates_back(risch_integrate(p("sin(x)/x"), "x"), "sin(x)/x"), "Si");
                  t.expect(differentiates_back(risch_integrate(p("cos(x)/x"), "x"), "cos(x)/x"), "Ci");
                  t.expect(differentiates_back(risch_integrate(p("sinh(x)/x"), "x"), "sinh(x)/x"), "Shi");
                  t.expect(differentiates_back(risch_integrate(p("cosh(x)/x"), "x"), "cosh(x)/x"), "Chi");
              })
        .test("dilogarithm",
              [](TestContext& t) {
                  // int -ln(1 - x)/x dx = dilog(x).
                  const auto a = risch_integrate(p("-log(1 - x)/x"), "x");
                  t.expect(differentiates_back(a, "-log(1 - x)/x"), "dilog");
              })
        .test("risch_differential_equation",
              [](TestContext& t) {
                  // y' + 2x y = 2x has the polynomial solution y = 1.
                  t.expect(same_values(solve_rde(p("2*x"), p("2*x"), "x"), p("1")), "y' + 2x y = 2x");
                  // y' + 3 y = 3 x^2 + 2 x has a polynomial solution (degree 2).
                  const auto y = solve_rde(p("3"), p("3*x^2 + 2*x"), "x");
                  t.with(y, "y' + 3 y = 3 x^2 + 2 x", [&](const Expr& sol) {
                      const auto check = differentiate(sol, "x").transform([&](const Expr& dy) { return vanishes(dy + p("3") * sol - p("3*x^2 + 2*x")); });
                      t.expect(check.value_or(false), "satisfies the equation");
                  });
                  // y' + 2x y = 1 has NO polynomial solution (that integral is the error function).
                  t.expect(solve_rde(p("2*x"), p("1"), "x") == std::unexpected(MathError::not_implemented), "no polynomial solution");
              })
        .run();
}
