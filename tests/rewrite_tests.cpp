// Tests for nimblecas.rewrite. Expected forms are hand-derived; equality is checked by value at
// several points (nimblecas.testing::same_values) because a correct answer may be written many ways,
// and by structure where the shape itself is the point.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.simplify;
import nimblecas.expr_operators;
import nimblecas.rewrite;
import nimblecas.complex_expressions;
import nimblecas.expr_points;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::testing::same_values;

namespace {

auto p(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("PARSE_ERROR")); }
auto simp(std::string_view s) -> Expr { return simplify(p(s)).value_or(Expr::symbol("SIMPLIFY_ERROR")); }
// Whether the result equals the parsed expression by value at several points.
auto equals(const Result<Expr>& got, std::string_view want, double spread = 2.0) -> bool {
    return got && same_values(*got, p(want), spread);
}

}  // namespace

auto main() -> int {
    const std::vector<std::string> x_only{"x"};
    const std::vector<std::string> xy{"x", "y"};
    return TestSuite("nimblecas.rewrite")
        .test("together_and_cancel",
              [&](TestContext& t) {
                  // 1/x + 1/y = (x + y)/(x y).
                  const auto tg = together(p("1/x + 1/y"));
                  t.expect(equals(tg, "(x + y)/(x*y)"), "1/x + 1/y");
                  // (x^2 - 1)/(x - 1) = x + 1 after cancellation.
                  const auto cn = cancel(p("(x^2 - 1)/(x - 1)"));
                  t.expect(equals(cn, "x + 1") && cn && *cn == simp("x + 1"), "(x^2-1)/(x-1)");
                  // Functions are opaque atoms, so sin(x)/sin(x) cancels to 1.
                  const auto fn = cancel(p("sin(x)/sin(x)"));
                  t.expect(fn && *fn == Expr::integer(1), "sin(x)/sin(x)");
                  // sin(x) + cos(x) has no denominator and does not collapse.
                  const auto den = denominator(p("sin(x) + cos(x)"));
                  t.expect(den && *den == Expr::integer(1), "denominator 1");
                  const auto num = numerator(p("(x + 1)/(x^2 - 1)"));
                  t.expect(equals(num, "1") || equals(num, "x + 1"), "numerator after cancel");
              })
        .test("numerator_denominator_of_a_cancelled_fraction",
              [&](TestContext& t) {
                  // (x + 1)/(x^2 - 1) cancels to 1/(x - 1): numerator 1, denominator x - 1.
                  const auto num = numerator(p("(x + 1)/(x^2 - 1)"));
                  const auto den = denominator(p("(x + 1)/(x^2 - 1)"));
                  t.expect(num && *num == Expr::integer(1), "numerator 1");
                  t.expect(equals(den, "x - 1"), "denominator x - 1");
              })
        .test("apart",
              [&](TestContext& t) {
                  // Over the IRREDUCIBLE factors: 1/(x^2-1) splits (x^2-1 is reducible), 1/(x^2+1) does not.
                  const auto a = apart(p("1/(x^2 - 1)"), "x");
                  t.expect(equals(a, "(1/2)/(x - 1) - (1/2)/(x + 1)"), "1/(x^2-1) value");
                  // Form: two summands, neither still over the whole x^2-1.
                  t.expect(a.transform([](const Expr& e) { const auto s = get_ref<AddNode>(e.node().value); return s && s->get().terms.size() == 2; }).value_or(false),
                           "1/(x^2-1) splits into two terms");
                  // An irreducible quadratic is kept whole at the irreducible level.
                  const auto b = apart(p("1/((x^2 + 1)*(x - 1))"), "x");
                  t.expect(b && same_values(*b, p("1/((x^2 + 1)*(x - 1))")) &&
                               get_ref<AddNode>(b->node().value) && get_ref<AddNode>(b->node().value)->get().terms.size() == 2,
                           "1/((x^2+1)(x-1)) two terms, quadratic kept");
                  // A repeated factor: 1/(x^2 (x+1)) = 1/x^2 - 1/x + 1/(x+1).
                  const auto c = apart(p("1/(x^2*(x + 1))"), "x");
                  t.expect(c && same_values(*c, p("1/(x^2*(x + 1))")) && get_ref<AddNode>(c->node().value) &&
                               get_ref<AddNode>(c->node().value)->get().terms.size() == 3,
                           "1/(x^2(x+1)) three terms");
                  // A proper split with a polynomial part keeps the value.
                  const auto d = apart(p("x^3/(x^2 - 1)"), "x");
                  t.expect(equals(d, "x^3/(x^2 - 1)"), "x^3/(x^2-1) value");
                  // real: a real quadratic further into two real linear factors (with sqrt); value preserved.
                  const auto e = apart(p("1/(x^2 - 2)"), "x", ApartLevel::real);
                  t.expect(e && same_values(*e, p("1/(x^2 - 2)"), 3.0) && get_ref<AddNode>(e->node().value) &&
                               get_ref<AddNode>(e->node().value)->get().terms.size() == 2,
                           "1/(x^2-2) real split");
                  // real leaves a negative-discriminant quadratic alone (its roots are not real).
                  const auto f = apart(p("1/(x^2 + x + 1)"), "x", ApartLevel::real);
                  t.expect(f && !get_ref<AddNode>(f->node().value), "1/(x^2+x+1) real keeps the quadratic");
                  // complex: 1/(x^2+1) into i/2/(x+i) ... ; checked by value as a complex function of x.
                  const auto g = apart(p("1/(x^2 + 1)"), "x", ApartLevel::complex);
                  const auto at = [](const Expr& e, double xr) {
                      return eval_complex(e, ComplexBindings{{"x", {xr, 0.0}}, {"i", {0.0, 1.0}}});
                  };
                  bool complex_ok = g.has_value();
                  for (double xr : {0.4, 1.3, 2.2}) {
                      const auto want = at(p("1/(x^2 + 1)"), xr);
                      const auto have = g.and_then([&](const Expr& e) { return at(e, xr); });
                      complex_ok = complex_ok && want && have && std::abs(*want - *have) < 1e-9;
                  }
                  t.expect(complex_ok && get_ref<AddNode>(g->node().value) && get_ref<AddNode>(g->node().value)->get().terms.size() == 2,
                           "1/(x^2+1) complex split");
              })
        .test("collect",
              [&](TestContext& t) {
                  // a x + b x + c x^2 collected in x is (a + b) x + c x^2.
                  const auto c = collect(p("a*x + b*x + c*x^2"), x_only);
                  t.expect(equals(c, "(a + b)*x + c*x^2"), "collect in x");
                  // A function applied to the coefficients: here, simplify (idempotent) leaves them.
                  const auto d = collect(p("a*x + b*x"), x_only,
                                         [](const Expr& e) { return simplify(e); });
                  t.expect(equals(d, "(a + b)*x"), "collect with a function");
                  // Collect in two variables.
                  const auto e = collect(p("x*y + x + y*x^2"), xy);
                  t.expect(equals(e, "x*y + x + x^2*y"), "collect in x and y");
              })
        .test("coefficient_list_and_coefficient",
              [&](TestContext& t) {
                  const auto list = coefficient_list(p("3 + 2*x + 5*x^3"), "x");
                  t.expect(list && list->size() == 4, "degree 3 list");
                  t.expect(list && list->at(0) == Expr::integer(3) && list->at(1) == Expr::integer(2) &&
                               list->at(2) == Expr::integer(0) && list->at(3) == Expr::integer(5),
                           "coefficients 3, 2, 0, 5");
                  const auto c2 = coefficient(p("3 + 2*x + 5*x^3"), "x", 3);
                  t.expect(c2 && *c2 == Expr::integer(5), "coefficient of x^3");
                  const auto c0 = coefficient(p("a*x + b"), "x", 0);
                  t.expect(c0 && *c0 == simp("b"), "coefficient of x^0 is b");
              })
        .test("factor_polynomial",
              [&](TestContext& t) {
                  // x^2 - 1 = (x - 1)(x + 1).
                  const auto f = factor_polynomial(p("x^2 - 1"), "x");
                  t.expect(equals(f, "(x - 1)*(x + 1)"), "x^2 - 1");
                  // 2 x^2 - 2 = 2 (x - 1)(x + 1): the content is pulled out.
                  const auto g = factor_polynomial(p("2*x^2 - 2"), "x");
                  t.expect(equals(g, "2*(x - 1)*(x + 1)"), "2 x^2 - 2");
                  // An irreducible quadratic is returned whole.
                  const auto h = factor_polynomial(p("x^2 + 1"), "x");
                  t.expect(equals(h, "x^2 + 1"), "x^2 + 1");
              })
        .test("factor_terms",
              [&](TestContext& t) {
                  // 6 x y + 9 x = 3 x (2 y + 3).
                  const auto f = factor_terms(p("6*x*y + 9*x"));
                  t.expect(equals(f, "3*x*(2*y + 3)"), "common factor 3 x");
                  // A single term is unchanged.
                  const auto g = factor_terms(p("x*y"));
                  t.expect(g && same_values(*g, p("x*y")), "single term");
              })
        .test("complete_square",
              [&](TestContext& t) {
                  // x^2 + 6 x + 5 = (x + 3)^2 - 4.
                  const auto f = complete_square(p("x^2 + 6*x + 5"), "x");
                  t.expect(equals(f, "(x + 3)^2 - 4"), "x^2 + 6 x + 5");
                  // 2 x^2 + 4 x + 3 = 2 (x + 1)^2 + 1.
                  const auto g = complete_square(p("2*x^2 + 4*x + 3"), "x");
                  t.expect(equals(g, "2*(x + 1)^2 + 1"), "2 x^2 + 4 x + 3");
                  // Not a quadratic in x.
                  t.expect(complete_square(p("x^3 + 1"), "x") == std::unexpected(MathError::domain_error),
                           "degree 3 refused");
              })
        .test("expand_log_power_trig",
              [&](TestContext& t) {
                  // log(x y) = log x + log y, log(x^3) = 3 log x (positive arguments).
                  const auto l = expand_log(p("log(x*y)"));
                  t.expect(equals(l, "log(x) + log(y)", 0.6), "log(x y)");
                  const auto l2 = expand_log(p("log(x^3)"));
                  t.expect(equals(l2, "3*log(x)", 0.6), "log(x^3)");
                  // (x y)^3 = x^3 y^3, (x^2)^3 = x^6.
                  const auto pw = expand_power(p("(x*y)^3"));
                  t.expect(equals(pw, "x^3*y^3"), "(x y)^3");
                  const auto pw2 = expand_power(p("(x^2)^3"));
                  t.expect(equals(pw2, "x^6"), "(x^2)^3");
                  // sin(x + y) = sin x cos y + cos x sin y.
                  const auto s = expand_trig(p("sin(x + y)"));
                  t.expect(equals(s, "sin(x)*cos(y) + cos(x)*sin(y)"), "sin(x + y)");
                  // cos(2 x) = cos^2 x - sin^2 x.
                  const auto c = expand_trig(p("cos(2*x)"));
                  t.expect(equals(c, "cos(x)^2 - sin(x)^2"), "cos(2 x)");
              })
        .test("expand_trig_full_and_contract",
              [&](TestContext& t) {
                  // Forward: every multiple reduced to sin x, cos x. sin(3x) = 3 sin x - 4 sin^3 x.
                  const auto a = expand_trig(p("sin(3*x)"));
                  t.expect(a && same_values(*a, p("3*sin(x) - 4*sin(x)^3")), "sin(3x) fully expanded");
                  // A negative multiple and a hyperbolic one.
                  t.expect(same_values(expand_trig(p("cos(-2*x)")), p("cos(x)^2 - sin(x)^2")), "cos(-2x)");
                  t.expect(same_values(expand_trig(p("cosh(2*x)")), p("cosh(x)^2 + sinh(x)^2")), "cosh(2x)");
                  t.expect(same_values(expand_trig(p("sec(2*x)")), p("1/(cos(x)^2 - sin(x)^2)")), "sec(2x)");
                  // cos(5x) = c^5 - 10 c^3 s^2 + 5 c s^4, term by term.
                  t.expect(expand_trig(p("cos(5*x)")) == simplify(p("cos(x)^5 - 10*cos(x)^3*sin(x)^2 + 5*cos(x)*sin(x)^4")), "cos(5x), its form");
                  // The addition formula applied 64 times would have 2^64 terms.
                  t.expect_that(expand_trig(p("sin(64*x)")), [](const Expr& e) { return e.size() < 1000; }, "the size of sin(64x)");
                  t.expect_that(expand_trig(p("sin(65*x)")), [](const Expr& e) { return e == p("sin(65*x)"); }, "a multiple above the limit stays");
                  // The way back: sin(x)^2 = 1/2 - cos(2x)/2, sin x cos x = sin(2x)/2.
                  t.expect(same_values(contract_trig(p("sin(x)^2"), "x"), p("1/2 - cos(2*x)/2")), "contract sin^2");
                  t.expect(same_values(contract_trig(p("sin(x)*cos(x)"), "x"), p("sin(2*x)/2")), "contract sin cos");
                  const auto c = contract_trig(p("sin(x)^3"), "x");
                  t.expect(c && same_values(*c, p("(3/4)*sin(x) - (1/4)*sin(3*x)")), "contract sin^3");
                  // round trip: contract(expand(sin(3x))) is sin(3x) by value.
                  const auto round = expand_trig(p("sin(3*x)")).and_then([](const Expr& e) { return contract_trig(e, "x"); });
                  t.expect(round && same_values(*round, p("sin(3*x)")), "expand then contract");
                  // A hyperbolic contraction is out of scope.
                  t.expect(contract_trig(p("sinh(x)^2"), "x") == std::unexpected(MathError::not_implemented), "contract hyperbolic refused");
              })
        .test("expand_complex",
              [&](TestContext& t) {
                  // (x + i y)^2 = x^2 - y^2 + 2 i x y.
                  const auto f = expand_complex(p("(x + i*y)^2"));
                  t.expect(f && same_values(*f, p("x^2 - y^2 + 2*i*x*y")), "square of x + i y");
              })
        .test("simplify_assuming",
              [&](TestContext& t) {
                  // sqrt(x^2) = x for x > 0, and -x for x < 0.
                  const Assumption positive{.symbol = "x", .kind = AssumptionKind::positive};
                  const Assumption negative{.symbol = "x", .kind = AssumptionKind::negative};
                  const auto a = simplify_assuming(p("sqrt(x^2)"), std::array{positive});
                  t.expect(a && *a == simp("x"), "sqrt(x^2) with x > 0");
                  const auto b = simplify_assuming(p("abs(x)"), std::array{negative});
                  t.expect(b && *b == simp("-x"), "abs(x) with x < 0");
                  // An equality assumption substitutes.
                  const Assumption equal{.symbol = "y", .kind = AssumptionKind::equal, .value = Expr::integer(2)};
                  const auto c = simplify_assuming(p("x + y"), std::array{equal});
                  t.expect(c && *c == simp("x + 2"), "y = 2");
              })
        .test("size_comparison",
              [&](TestContext& t) {
                  const auto size = simplified_size(p("x + x"));
                  const std::size_t want = simp("2*x").size();
                  t.expect_that(size, [&](std::size_t n) { return n == want; }, "size of a simplified form");
                  // (x + 1)^2 simplifies larger than x^2 + 2 x + 1? both expand the same; pick the smaller input.
                  const auto smaller = smaller_form(p("x"), p("x + 0*y + 0*z"));
                  t.expect(smaller && *smaller == simp("x"), "the smaller of two equal values");
              })
        .run();
}
