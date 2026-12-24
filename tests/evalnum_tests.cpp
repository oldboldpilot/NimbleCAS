// Tests for nimblecas.evalnum: numeric (IEEE-754 double) evaluation of a symbolic
// Expr, hand-verified against exact/analytic values.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.testing;

using nimblecas::eval_double;
using nimblecas::Expr;
using nimblecas::MathError;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// Convenience: an exact rational Expr (tests only use valid denominators).
[[nodiscard]] auto rat(std::int64_t p, std::int64_t q) -> Expr {
    return Expr::rational(p, q).value();
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.evalnum")
        .test("polynomial_single_var",
              [](TestContext& t) {
                  // x^2 + 1 at x = 3 -> 10.0 exactly.
                  const auto x = Expr::symbol("x");
                  const auto expr = Expr::sum({Expr::power(x, Expr::integer(2)), Expr::integer(1)});
                  auto result = eval_double(expr, "x", 3.0);
                  t.expect(result.has_value(), "x^2+1 at x=3 evaluates");
                  t.expect_eq(*result, 10.0, "x^2+1 at x=3 == 10.0 exactly");
              })
        .test("rational_leaf",
              [](TestContext& t) {
                  // A rational leaf 3/4 evaluates to 0.75 exactly-in-double.
                  auto result = eval_double(rat(3, 4), "x", 0.0);
                  t.expect(result.has_value(), "3/4 evaluates");
                  t.expect_eq(*result, 0.75, "3/4 == 0.75 exactly in double");
              })
        .test("trig_at_special_points",
              [](TestContext& t) {
                  // sin(0) == 0 exactly.
                  auto sin0 = eval_double(Expr::apply("sin", {Expr::integer(0)}), "x", 0.0);
                  t.expect(sin0.has_value(), "sin(0) evaluates");
                  t.expect_eq(*sin0, 0.0, "sin(0) == 0 exactly");
                  // sin(pi) via the "pi" symbol, within a few ULP of std::sin(pi).
                  auto sin_pi =
                      eval_double(Expr::apply("sin", {Expr::symbol("pi")}), "x", 0.0);
                  t.expect(sin_pi.has_value(), "sin(pi) evaluates");
                  const double expected = std::sin(std::numbers::pi);
                  t.expect(std::abs(*sin_pi - expected) <= 4.0 * std::numeric_limits<double>::epsilon(),
                           "sin(pi) within a few ULP of std::sin(pi)");
              })
        .test("unknown_symbol_and_function_are_honest_errors",
              [](TestContext& t) {
                  // "y" is unbound when only "x" is provided -> domain_error, never 0.
                  auto unknown_symbol = eval_double(Expr::symbol("y"), "x", 1.0);
                  t.expect(!unknown_symbol.has_value(), "unbound symbol y fails");
                  t.expect_eq(unknown_symbol, std::unexpected(MathError::domain_error),
                              "unbound symbol -> domain_error");
                  // An unrecognised function head -> domain_error.
                  auto unknown_fn =
                      eval_double(Expr::apply("lambertW", {Expr::integer(1)}), "x", 0.0);
                  t.expect(!unknown_fn.has_value(), "unknown function head fails");
                  t.expect_eq(unknown_fn, std::unexpected(MathError::domain_error),
                              "unknown function -> domain_error");
              })
        .test("map_overload_two_variables",
              [](TestContext& t) {
                  // x * y at {x: 2, y: 5} -> 10.0.
                  const auto expr = Expr::product({Expr::symbol("x"), Expr::symbol("y")});
                  const std::unordered_map<std::string, double> bindings{{"x", 2.0}, {"y", 5.0}};
                  auto result = eval_double(expr, bindings);
                  t.expect(result.has_value(), "x*y at {x:2,y:5} evaluates");
                  t.expect_eq(*result, 10.0, "x*y at {x:2,y:5} == 10.0");
              })
        .test("non_finite_intermediate_is_domain_error",
              [](TestContext& t) {
                  // log(-1) is non-finite (NaN) in real double arithmetic -> domain_error,
                  // never a silently-propagated NaN.
                  auto result =
                      eval_double(Expr::apply("log", {Expr::integer(-1)}), "x", 0.0);
                  t.expect(!result.has_value(), "log(-1) fails");
                  t.expect_eq(result, std::unexpected(MathError::domain_error),
                              "non-finite intermediate -> domain_error");
              })
        .test("elementary_and_special_completions",
              [](TestContext& t) {
                  constexpr double tol = 1e-12;
                  const auto close = [&](const Expr& e, double expected, std::string_view msg) {
                      auto r = eval_double(e, "x", 0.0);
                      t.expect(r.has_value(), std::format("{} succeeds", msg));
                      if (r) {
                          t.expect(std::abs(*r - expected) < tol,
                                   std::format("{} (got {}, expected {})", msg, *r, expected));
                      }
                  };
                  close(Expr::apply("ln", {Expr::symbol("e")}), 1.0, "ln(e) == 1");
                  close(Expr::apply("log10", {Expr::integer(1000)}), 3.0, "log10(1000) == 3");
                  close(Expr::apply("log2", {Expr::integer(16)}), 4.0, "log2(16) == 4");
                  close(Expr::apply("asin", {rat(1, 2)}), std::numbers::pi / 6.0, "asin(1/2)");
                  close(Expr::apply("acos", {rat(1, 2)}), std::numbers::pi / 3.0, "acos(1/2)");
                  close(Expr::apply("atan", {Expr::integer(1)}), std::numbers::pi / 4.0, "atan(1)");
                  close(Expr::apply("acot", {Expr::integer(0)}), std::numbers::pi / 2.0, "acot(0)");
                  close(Expr::apply("asec", {Expr::integer(2)}), std::numbers::pi / 3.0, "asec(2)");
                  close(Expr::apply("acsc", {Expr::integer(2)}), std::numbers::pi / 6.0, "acsc(2)");
                  close(Expr::apply("coth", {Expr::integer(1)}), std::cosh(1.0) / std::sinh(1.0),
                        "coth(1)");
                  close(Expr::apply("sech", {Expr::integer(0)}), 1.0, "sech(0) == 1");
                  close(Expr::apply("csch", {Expr::integer(1)}), 1.0 / std::sinh(1.0), "csch(1)");
                  close(Expr::apply("acoth", {Expr::integer(2)}), std::atanh(0.5), "acoth(2)");
                  close(Expr::apply("asech", {rat(1, 2)}), std::acosh(2.0), "asech(1/2)");
                  close(Expr::apply("acsch", {Expr::integer(1)}), std::asinh(1.0), "acsch(1)");
                  close(Expr::apply("erf", {Expr::integer(0)}), 0.0, "erf(0) == 0");
                  close(Expr::apply("erfc", {Expr::integer(0)}), 1.0, "erfc(0) == 1");
                  close(Expr::apply("gamma", {Expr::integer(5)}), 24.0, "gamma(5) == 4!");
                  close(Expr::apply("lgamma", {Expr::integer(5)}), std::log(24.0), "lgamma(5)");
                  close(Expr::apply("sign", {Expr::integer(-7)}), -1.0, "sign(-7) == -1");
                  close(Expr::apply("atan2", {Expr::integer(1), Expr::integer(-1)}),
                        3.0 * std::numbers::pi / 4.0, "atan2(1, -1) == 3pi/4");

                  // Domain errors on out-of-domain inverse trig/hyperbolic
                  t.expect(!eval_double(Expr::apply("asec", {rat(1, 2)}), "x", 0.0).has_value(),
                           "asec(1/2) -> domain_error");
                  t.expect(!eval_double(Expr::apply("acoth", {rat(1, 2)}), "x", 0.0).has_value(),
                           "acoth(1/2) -> domain_error");
                  t.expect(!eval_double(Expr::apply("csch", {Expr::integer(0)}), "x", 0.0).has_value(),
                           "csch(0) -> domain_error");
              })
        .test("a_function_for_many_points",
              [](TestContext& t) {
                  // x^y - y at (2, 3) is 5; log(0) has no value, and neither has log(0)^0.
                  const Expr x = Expr::symbol("x");
                  const Expr y = Expr::symbol("y");
                  const std::array<std::string_view, 2> names{"x", "y"};
                  t.with(compile_double(Expr::sum({Expr::power(x, y), Expr::product({Expr::integer(-1), y})}), names), "x^y - y", [&](const auto& f) {
                      t.expect(f(std::array{2.0, 3.0}) == 5.0, "8 - 3");
                      t.expect(std::isnan(f(std::array{2.0})), "one value for two variables");
                  });
                  t.with(compile_double(Expr::power(Expr::apply("log", {x}), y), names), "log(x)^y", [&](const auto& f) {
                      t.expect(std::isnan(f(std::array{0.0, 0.0})), "no value of a part, no value");
                  });
                  t.expect(!compile_double(Expr::symbol("z"), names), "z is no variable");
              })
        .run();
}
