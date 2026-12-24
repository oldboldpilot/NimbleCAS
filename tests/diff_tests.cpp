// Tests for nimblecas.diff: symbolic differentiation.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.diff;
import nimblecas.parallel;
import nimblecas.testing;

using nimblecas::differentiate;
using nimblecas::Expr;
using nimblecas::simplify;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

// d/dvar(u) should equal the simplified `expected`.
auto diffs_to(TestContext& t, const Expr& u, std::string_view var, const Expr& expected,
              std::string_view what) -> void {
    auto d = differentiate(u, var);
    auto e = simplify(expected);
    if (!d.has_value() || !e.has_value()) {
        t.expect(false, std::format("{}: unexpected error", what));
        return;
    }
    t.expect(d->is_equivalent_to(*e), std::format("{}: got {}", what, d->to_string()));
}

// A sum of `count` different terms, 12 nodes each.
auto wide_tree(std::int64_t count) -> Expr {
    std::vector<Expr> terms;
    for (std::int64_t i = 0; i < count; ++i) {
        const Expr angle = Expr::product({Expr::integer(i % 7 + 1), Expr::symbol("x")});
        const Expr power = Expr::power(Expr::symbol("y").add(Expr::integer(i)), Expr::integer(i % 5 + 2));
        terms.push_back(Expr::product({Expr::integer(i + 1), Expr::apply("sin", {angle}), power}));
    }
    return Expr::sum(std::move(terms));
}

// Every level is a sum that holds the level below: a loop at each of them would nest.
auto deep_tree(std::int64_t levels) -> Expr {
    Expr e = Expr::symbol("x");
    for (std::int64_t i = 0; i < levels; ++i) {
        e = Expr::sum({Expr::apply(i % 2 == 0 ? "cos" : "sin", {e}).mul(Expr::symbol("y")), Expr::integer(i + 1),
                       Expr::power(Expr::symbol("x"), Expr::integer(i % 6 + 2))});
    }
    return e;
}

auto fn(std::string name, const Expr& arg) -> Expr {
    return Expr::apply(std::move(name), {arg});
}

// small builders mirroring the derivative table, for expected values
auto sq(const Expr& a) -> Expr { return Expr::power(a, Expr::integer(2)); }
auto isqrt(const Expr& a) -> Expr { return Expr::power(a, Expr::rational(-1, 2).value_or(Expr::symbol("missing"))); }
auto rc(const Expr& a) -> Expr { return Expr::power(a, Expr::integer(-1)); }
auto ng(const Expr& a) -> Expr { return Expr::product({Expr::integer(-1), a}); }
auto omin(const Expr& a) -> Expr { return Expr::sum({Expr::integer(1), ng(a)}); }
auto opl(const Expr& a) -> Expr { return Expr::sum({Expr::integer(1), a}); }

}  // namespace

auto main() -> int {
    const auto x = Expr::symbol("x");
    const auto y = Expr::symbol("y");
    const auto two = Expr::integer(2);
    const auto three = Expr::integer(3);

    return TestSuite("nimblecas.diff")
        .test("leaf_rules",
              [&](TestContext& t) {
                  diffs_to(t, Expr::integer(5), "x", Expr::integer(0), "d/dx 5 = 0");
                  diffs_to(t, x, "x", Expr::integer(1), "d/dx x = 1");
                  diffs_to(t, y, "x", Expr::integer(0), "d/dx y = 0");
              })
        .test("power_rule",
              [&](TestContext& t) {
                  diffs_to(t, x.pow(two), "x", two.mul(x), "d/dx x^2 = 2x");
                  diffs_to(t, x.pow(three), "x", three.mul(x.pow(two)), "d/dx x^3 = 3x^2");
              })
        .test("sum_rule",
              [&](TestContext& t) {
                  // d/dx (x^2 + 3x) = 2x + 3
                  const auto u = x.pow(two).add(three.mul(x));
                  diffs_to(t, u, "x", two.mul(x).add(three), "d/dx (x^2 + 3x) = 2x + 3");
              })
        .test("product_rule",
              [&](TestContext& t) {
                  // d/dx (x * sin(x)) = sin(x) + x*cos(x)
                  const auto u = x.mul(fn("sin", x));
                  const auto expected = fn("sin", x).add(x.mul(fn("cos", x)));
                  diffs_to(t, u, "x", expected, "d/dx (x sin x) = sin x + x cos x");
              })
        .test("elementary_functions",
              [&](TestContext& t) {
                  diffs_to(t, fn("sin", x), "x", fn("cos", x), "d/dx sin x = cos x");
                  diffs_to(t, fn("exp", x), "x", fn("exp", x), "d/dx exp x = exp x");
                  diffs_to(t, fn("ln", x), "x", x.pow(Expr::integer(-1)), "d/dx ln x = 1/x");
              })
        .test("chain_rule",
              [&](TestContext& t) {
                  // d/dx sin(x^2) = 2x*cos(x^2)
                  auto u = fn("sin", x.pow(two));
                  const auto expected = Expr::product({two, x, fn("cos", x.pow(two))});
                  diffs_to(t, u, "x", expected, "d/dx sin(x^2) = 2x cos(x^2)");
              })
        .test("inverse_trig_and_hyperbolic",
              [&](TestContext& t) {
                  diffs_to(t, fn("asin", x), "x", isqrt(omin(sq(x))),
                           "d/dx asin x = (1-x^2)^(-1/2)");
                  diffs_to(t, fn("atan", x), "x", rc(opl(sq(x))), "d/dx atan x = 1/(1+x^2)");
                  diffs_to(t, fn("sinh", x), "x", fn("cosh", x), "d/dx sinh x = cosh x");
                  diffs_to(t, fn("cosh", x), "x", fn("sinh", x), "d/dx cosh x = sinh x");
                  diffs_to(t, fn("tanh", x), "x", omin(sq(fn("tanh", x))),
                           "d/dx tanh x = 1 - tanh^2 x");
              })
        .test("special_functions",
              [&](TestContext& t) {
                  // d/dx erf(x) = (2/sqrt(pi)) exp(-x^2)
                  const auto erf_d = Expr::product(
                      {Expr::integer(2), rc(fn("sqrt", Expr::symbol("pi"))), fn("exp", ng(sq(x)))});
                  diffs_to(t, fn("erf", x), "x", erf_d, "d/dx erf x = (2/sqrt(pi)) exp(-x^2)");
                  // d/dx gamma(x) = gamma(x) digamma(x)
                  diffs_to(t, fn("gamma", x), "x", Expr::product({fn("gamma", x), fn("digamma", x)}),
                           "d/dx gamma x = gamma(x) digamma(x)");
                  // d/dx W(x) = W(x) / (x (1 + W(x)))
                  auto w = fn("lambertW", x);
                  diffs_to(t, w, "x", Expr::product({w, rc(Expr::product({x, opl(w)}))}),
                           "d/dx lambertW x = W/(x(1+W))");
                  // chain rule through a special function: d/dx erf(x^2) = erf'(x^2) * 2x
                  const auto chained = Expr::product(
                      {Expr::integer(2), rc(fn("sqrt", Expr::symbol("pi"))),
                       fn("exp", ng(sq(sq(x)))), Expr::integer(2), x});
                  diffs_to(t, fn("erf", sq(x)), "x", chained, "d/dx erf(x^2) chain rule");
              })
        .test("large_sum_differentiates_correctly_via_parallel_path",
              [&](TestContext& t) {
                  // A sum of 400 terms (> the parallel grain cutoff) exercises the
                  // parallel sum rule; the result must equal the serial-correct answer.
                  // d/dx sum_{k=1..N} x^k = sum_{k=1..N} k * x^(k-1)
                  constexpr std::int64_t nterms = 400;
                  std::vector<Expr> terms;
                  std::vector<Expr> expected_terms;
                  for (std::int64_t k = 1; k <= nterms; ++k) {
                      terms.push_back(x.pow(Expr::integer(k)));
                      expected_terms.push_back(
                          Expr::integer(k).mul(x.pow(Expr::integer(k - 1))));
                  }
                  auto d = differentiate(Expr::sum(std::move(terms)), "x");
                  auto expected = simplify(Expr::sum(std::move(expected_terms)));
                  t.expect(d.has_value() && expected.has_value() &&
                               d->is_equivalent_to(*expected),
                           "d/dx sum x^k == sum k x^(k-1) over 400 terms");
              })
        .test("elementary_completions_as4",
              [&](TestContext& t) {
                  diffs_to(t, fn("log", x), "x", rc(x), "d/dx log x = 1/x");
                  diffs_to(t, fn("log10", x), "x", rc(x.mul(fn("ln", Expr::integer(10)))),
                           "d/dx log10 x = 1/(x ln 10)");
                  diffs_to(t, fn("log2", x), "x", rc(x.mul(fn("ln", two))),
                           "d/dx log2 x = 1/(x ln 2)");
                  diffs_to(t, fn("acot", x), "x", ng(rc(opl(sq(x)))),
                           "d/dx acot x = -1/(1+x^2)");
                  diffs_to(t, fn("asec", x), "x",
                           rc(fn("abs", x).mul(fn("sqrt", Expr::sum({sq(x), Expr::integer(-1)})))),
                           "d/dx asec x = 1/(|x| sqrt(x^2-1))");
                  diffs_to(t, fn("acsc", x), "x",
                           ng(rc(fn("abs", x).mul(
                               fn("sqrt", Expr::sum({sq(x), Expr::integer(-1)}))))),
                           "d/dx acsc x = -1/(|x| sqrt(x^2-1))");
                  diffs_to(t, fn("coth", x), "x", omin(sq(fn("coth", x))),
                           "d/dx coth x = 1 - coth^2 x");
                  diffs_to(t, fn("sech", x), "x", ng(fn("sech", x).mul(fn("tanh", x))),
                           "d/dx sech x = -sech x tanh x");
                  diffs_to(t, fn("csch", x), "x", ng(fn("csch", x).mul(fn("coth", x))),
                           "d/dx csch x = -csch x coth x");
                  diffs_to(t, fn("acoth", x), "x", rc(omin(sq(x))),
                           "d/dx acoth x = 1/(1-x^2)");
                  diffs_to(t, fn("asech", x), "x",
                           ng(rc(x.mul(fn("sqrt", omin(sq(x)))))),
                           "d/dx asech x = -1/(x sqrt(1-x^2))");
                  diffs_to(t, fn("acsch", x), "x",
                           ng(rc(fn("abs", x).mul(fn("sqrt", opl(sq(x)))))),
                           "d/dx acsch x = -1/(|x| sqrt(1+x^2))");
              })
        .test("special_functions_as_dlmf",
              [&](TestContext& t) {
                  diffs_to(t, fn("erfi", x), "x",
                           Expr::product({two, rc(fn("sqrt", Expr::symbol("pi"))),
                                          fn("exp", sq(x))}),
                           "d/dx erfi x");
                  diffs_to(t, fn("dawson", x), "x",
                           omin(Expr::product({two, x, fn("dawson", x)})),
                           "d/dx dawson x = 1 - 2x dawson(x)");
                  const auto half_pi_x2 =
                      Expr::product({expr_ratio(1, 2), Expr::symbol("pi"), sq(x)});
                  diffs_to(t, fn("fresnelC", x), "x", fn("cos", half_pi_x2), "d/dx fresnelC x");
                  diffs_to(t, fn("fresnelS", x), "x", fn("sin", half_pi_x2), "d/dx fresnelS x");
                  diffs_to(t, fn("lgamma", x), "x", fn("digamma", x), "d/dx lgamma x = digamma x");
                  diffs_to(t, fn("digamma", x), "x",
                           Expr::apply("polygamma", {Expr::integer(1), x}),
                           "d/dx digamma x = polygamma(1, x)");
                  diffs_to(t, fn("Ei", x), "x", fn("exp", x).mul(rc(x)), "d/dx Ei x = exp(x)/x");
                  diffs_to(t, fn("E1", x), "x", ng(fn("exp", ng(x)).mul(rc(x))),
                           "d/dx E1 x = -exp(-x)/x");
                  diffs_to(t, fn("li", x), "x", rc(fn("ln", x)), "d/dx li x = 1/ln(x)");
                  diffs_to(t, fn("Si", x), "x", fn("sin", x).mul(rc(x)), "d/dx Si x = sin(x)/x");
                  diffs_to(t, fn("Ci", x), "x", fn("cos", x).mul(rc(x)), "d/dx Ci x = cos(x)/x");
                  diffs_to(t, fn("Shi", x), "x", fn("sinh", x).mul(rc(x)),
                           "d/dx Shi x = sinh(x)/x");
                  diffs_to(t, fn("Chi", x), "x", fn("cosh", x).mul(rc(x)),
                           "d/dx Chi x = cosh(x)/x");
                  const auto w_omega = fn("wrightOmega", x);
                  diffs_to(t, w_omega, "x", w_omega.mul(rc(opl(w_omega))),
                           "d/dx wrightOmega x = omega/(1+omega)");
                  // 2-argument special functions with x-free parameter
                  const auto k = Expr::integer(-1);
                  const auto wk = Expr::apply("lambertW", {k, x});
                  diffs_to(t, wk, "x", wk.mul(rc(x.mul(opl(wk)))),
                           "d/dx lambertW(-1, x)");
                  diffs_to(t, Expr::apply("polygamma", {two, x}), "x",
                           Expr::apply("polygamma", {three, x}),
                           "d/dx polygamma(2, x) = polygamma(3, x)");
                  t.with(Expr::rational(1, 2), "rational gives a value", [&](const auto& value) {
                      diffs_to(t, Expr::apply("besselJ", {two, x}), "x",
                               value.mul(Expr::sum({
                                   Expr::apply("besselJ", {Expr::integer(1), x}),
                                   ng(Expr::apply("besselJ", {three, x})),
                               })),
                               "d/dx besselJ(2, x)");
                  });
                  t.with(Expr::rational(1, 2), "rational gives a value", [&](const auto& value) {
                      diffs_to(t, Expr::apply("besselK", {two, x}), "x",
                               ng(value.mul(Expr::sum({
                                   Expr::apply("besselK", {Expr::integer(1), x}),
                                   Expr::apply("besselK", {three, x}),
                               }))),
                               "d/dx besselK(2, x)");
                  });
                  // Parameter depending on var stays unevaluated
                  const auto dep_bessel = Expr::apply("besselJ", {x, x});
                  auto d_dep = differentiate(dep_bessel, "x");
                  t.expect(d_dep.has_value() &&
                               d_dep->is_equivalent_to(
                                   Expr::apply("Derivative", {dep_bessel, x})),
                           "d/dx besselJ(x, x) stays unevaluated");
              })
        .test("unknown_function_is_left_unevaluated",
              [&](TestContext& t) {
                  auto u = fn("f", x);  // unknown function
                  auto d = differentiate(u, "x");
                  const auto expected = Expr::apply("Derivative", {u, Expr::symbol("x")});
                  t.expect(d.has_value() && d->is_equivalent_to(expected),
                           "d/dx f(x) = Derivative(f(x), x)");
              })
        .test("a_constant_in_disguise_where_the_derivative_has_a_pole",
              [](TestContext& t) {
                  const Expr x = Expr::symbol("x");
                  const Expr one = Expr::product({Expr::power(x, Expr::integer(-1)), x});
                  t.expect(differentiate(Expr::apply("asin", {one}), "x") == Expr::integer(0), "asin(1) is a constant");
                  t.expect(differentiate(Expr::apply("acosh", {one}), "x") == Expr::integer(0), "acosh(1) is a constant");
                  t.expect(differentiate(Expr::apply("ln", {Expr::integer(0)}), "x") ==
                               std::unexpected(nimblecas::MathError::division_by_zero),
                           "ln(0) has no value");
              })
        .test("a_parallel_walk_gives_the_serial_result",
              [](TestContext& t) {
                  namespace np = nimblecas::parallel;
                  const Expr target = Expr::symbol("x");
                  const Expr replacement = Expr::symbol("z").add(Expr::integer(1));
                  // Inside a task the walk is serial, outside it forks.
                  const auto serial = [](const std::function<nimblecas::Result<Expr>()>& walk) {
                      return np::transform_index(2, [&walk](std::size_t) { return walk(); }, 1).front();
                  };
                  for (const Expr& u : {wide_tree(300), deep_tree(120)}) {
                      t.expect(u.size() >= np::parallel_cost_threshold, "large enough to fork");
                      const std::vector<std::function<nimblecas::Result<Expr>()>> walks{
                          [&] { return simplify(u); }, [&] { return differentiate(u, "x"); },
                          [&] -> nimblecas::Result<Expr> { return nimblecas::substitute(u, target, replacement); }};
                      for (const auto& walk : walks) {
                          const auto expected = serial(walk);
                          const auto found = walk();
                          t.expect(expected && found && *expected == *found &&
                                       expected->to_string() == found->to_string(),
                                   "identical trees");
                      }
                  }
              })
        .test("the_first_error_of_a_parallel_walk_is_reported",
              [](TestContext& t) {
                  const Expr zero = Expr::integer(0);
                  const Expr u = Expr::sum({wide_tree(100), Expr::power(zero, zero), wide_tree(80),
                                            Expr::power(zero, Expr::integer(-1))});
                  t.expect(simplify(u) == std::unexpected(nimblecas::MathError::undefined_value), "0^0 comes first");
              })
        .run();
}
