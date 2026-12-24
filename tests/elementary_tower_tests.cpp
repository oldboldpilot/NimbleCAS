// Tests for nimblecas.elementary_tower. The dependences are examples of M. Bronstein, Symbolic Integration I, chapter 9, and others
// derived by hand from exp(a + b) = exp(a) exp(b).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.mvpoly;
import nimblecas.big_ball;
import nimblecas.ball_evaluation;
import nimblecas.elementary_tower;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto p(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("not read")); }
auto tower(std::initializer_list<std::string_view> all, const std::vector<bool>& signs = {}) -> Result<TowerReading> {
    return read_tower(all | std::views::transform(p) | std::ranges::to<std::vector>(), signs);
}
auto is_real_close(const Expr& e, double want) -> bool {
    return evaluate_ball(e, {}, 128).and_then(balls::to_bigfloat).transform([&](const balls::Bounded& b) { return std::abs(b.middle.to_double() - want) < 1e-13; }).value_or(false);
}
// How many generators of each kind: symbol, function, unit, root, exponential, logarithm, arctangent, step.
auto kinds(const Result<TowerReading>& r) -> std::string {
    return r.transform([](const TowerReading& t) {
        std::string out;
        for (std::uint8_t k = 0; k < 8; ++k) {
            out += std::to_string(std::ranges::count(t.generators, static_cast<GeneratorKind>(k), &TowerGenerator::kind));
        }
        return out;
    }).or_else([](MathError e) { return Result<std::string>{std::string{to_string_view(e)}}; }).value_or("");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.elementary_tower")
        .test("dependences",
              [](TestContext& t) {
                  const auto check = [&](std::initializer_list<std::string_view> all, std::string_view want) {
                      const std::string have = kinds(tower(all));
                      t.expect(have == want, std::format("{} ...: {} for {}", *all.begin(), have, want));
                  };
                  check({"exp(x)", "exp(2*x)", "exp(-x)"}, "10001000");
                  check({"exp(x)", "exp(x/2)", "exp(x/3)"}, "10001000");
                  check({"exp(x)", "exp(x^2)", "exp(x + x^2)"}, "10002000");
                  check({"log(x)", "log(x^2)", "log(1/x)"}, "10000100");
                  check({"log(x)", "log(x + 1)", "log(x^2 + x)"}, "10000200");
                  // Bronstein, example 9.3.1: log(x), exp(x), exp(exp(x)), log(x exp(exp(x) + x)): the last is log(x) + exp(x) + x.
                  check({"log(x)", "exp(x)", "exp(exp(x))", "log(x*exp(exp(x) + x))"}, "10002100");
                  check({"log(x)", "x^2", "exp(2*log(x))", "exp(log(x)/2)"}, "10000100");
                  // pi comes with every circular function; sin and cos of x, x/2 and 3 x are one exponential of i x/2.
                  check({"sin(x)", "cos(x/2)", "tan(3*x)"}, "20101000");
                  check({"sin(x)", "sin(x + pi/6)"}, "20111000");
                  check({"atan(x)", "sin(atan(x))"}, "20110010");
                  // x is the square, or the sixth power, of the one generator.
                  check({"sqrt(x)", "sqrt(4*x)", "x^(3/2)"}, "10000000");
                  check({"sqrt(x)", "sqrt(x + 1)", "sqrt(x^2 + x)"}, "10010000");
                  check({"sqrt(2)", "sqrt(3)", "sqrt(6)", "sqrt(5 + 2*sqrt(6))"}, "00020000");
                  check({"log(12)", "log(18)"}, "00000200");
                  check({"exp(1)", "exp(2)", "exp(1/2)"}, "00001000");
                  check({"f(x + 1)", "f(1 + x)", "f(x)"}, "12000000");
              })
        .test("equal elements",
              [](TestContext& t) {
                  t.with(tower({"exp(x/2)^2 + sin(x)", "exp(x) + 2*sin(x/2)*cos(x/2)", "exp(x)"}), "one form", [&](const TowerReading& r) {
                      t.expect(r.elements.at(0) == r.elements.at(1) && !(r.elements.at(0) == r.elements.at(2)) && r.independent && r.signs_asked == 0, "equal, and not");
                  });
                  t.with(tower({"1/(sqrt(x) - 1) - (sqrt(x) + 1)/(x - 1)"}), "a root in a denominator", [&](const TowerReading& r) { t.expect(r.elements.front().is_zero(), "rationalized"); });
              })
        .test("numbers",
              [](TestContext& t) {
                  // Two roots of unity share one; its field holds sqrt(5), but not sqrt(3). Degree: phi(20) = 8, phi(60) = 16.
                  t.with(tower({"sin(pi/5)", "cos(3*pi/10)", "sqrt(5)", "sqrt(3)"}), "angles", [&](const TowerReading& r) {
                      const auto roots = r.generators | std::views::filter([](const TowerGenerator& g) { return g.kind == GeneratorKind::root; }) | std::ranges::to<std::vector>();
                      t.expect(roots.size() == 2 && roots.front().circular && roots.front().degree == 8 && roots.back().degree == 2 && r.elements.front() == r.elements.at(1) && r.independent, "one root of unity of order 20");
                  });
                  t.expect_that(tower({"sin(pi/5) + cos(pi/6)"}), [](const TowerReading& r) { return r.generators.back().degree == 16; }, "order 60");
                  t.with(tower({"sqrt(-3)*log(-2)"}), "principal values", [&](const TowerReading& r) {
                      t.expect_that(tower_expression(r, r.elements.front()), [](const std::pair<Expr, Expr>& e) { return is_real_close(e.first, -5.44139809270265) && is_real_close(e.second, 1.2005661338529436); },
                                    tower_expression(r, r.elements.front()).transform([](const auto& e) { return std::format("{} and {}", e.first.to_string(), e.second.to_string()); }).value_or("no parts"));
                  });
                  t.expect_that(tower({"sin(pi/121)^2 + cos(pi/121)^2 - 1", "sin(pi/121)"}), [](const TowerReading& r) { return r.elements.front().is_zero() && !r.independent; }, "an order that is too high");
                  t.with(tower({"asin(2)", "asin(2) + 1"}), "a number that is not real", [&](const TowerReading& r) {
                      t.expect(!r.generators.back().real && !r.independent, "only its name");
                      t.expect_error(tower_expression(r, r.elements.front()), MathError::not_implemented, "no parts");
                  });
              })
        .test("signs",
              [](TestContext& t) {
                  // |x| = x first, then -x.
                  t.expect_that(tower({"sqrt(x^2) - x"}), [](const TowerReading& r) { return r.elements.front().is_zero() && r.signs_asked == 1; }, "x > 0");
                  t.expect_that(tower({"sqrt(x^2) - x"}, {true}), [](const TowerReading& r) { return !r.elements.front().is_zero() && r.signs_asked == 1; }, "x < 0");
                  // log(x^2 |x|/x) is the logarithm of -x^2 for x < 0.
                  t.expect_that(tower({"log(x^2*abs(x)/x)"}), [](const TowerReading& r) { return r.possible; }, "a logarithm for x > 0");
                  t.expect_that(tower({"log(x^2*abs(x)/x)"}, {true}), [](const TowerReading& r) { return !r.possible && r.elements.empty(); }, "and none for x < 0");
                  t.expect_that(tower({"abs(sin(x))", "log(sin(x))"}, {true}), [](const TowerReading& r) { return !r.possible; }, "no logarithm where sin(x) was taken as negative");
                  t.expect_that(tower({"abs(x*y) - abs(x)*abs(y)"}), [](const TowerReading& r) { return r.elements.front().is_zero() && r.signs_asked == 2; }, "one question for each factor");
                  t.expect_that(tower({"abs(x^2 + 1) - x^2 - 1", "abs(exp(x) + 2) - exp(x) - 2", "abs(1 - sqrt(2)) - sqrt(2) + 1", "abs(x^2 - x + 1) - x^2 + x - 1"}),
                                [](const TowerReading& r) { return r.signs_asked == 0 && std::ranges::all_of(r.elements, &TowerElement::is_zero); }, "known signs");
              })
        .test("what is not proved",
              [](TestContext& t) {
                  const auto independent = [&](std::initializer_list<std::string_view> all) { return tower(all).transform([](const TowerReading& r) { return r.independent; }).value_or(false); };
                  t.expect(independent({"pi"}) && independent({"exp(1)", "exp(sqrt(2))"}) && independent({"log(2)", "sqrt(2)"}), "Lindemann and Weierstrass");
                  t.expect(!independent({"pi", "exp(1)"}) && !independent({"log(2)", "log(3)"}) && !independent({"f(x)"}) && !independent({"log(1 + sqrt(2))"}), "open questions");
              })
        .test("back to an expression",
              [](TestContext& t) {
                  t.with(tower({"cos(x)^2"}), "cos(x)^2", [&](const TowerReading& r) {
                      t.with(tower_expression(r, r.elements.front()), "as an expression", [&](const std::pair<Expr, Expr>& e) {
                          t.expect(e.second == Expr::integer(0) && tower({"cos(x)^2", e.first.to_string()}).transform([](const TowerReading& s) { return s.elements.front() == s.elements.back(); }).value_or(false), e.first.to_string());
                      });
                      t.expect_error(tower_expression(r, {.num = MvPoly::variable("other")}), MathError::domain_error, "another field");
                  });
              })
        .test("errors",
              [](TestContext& t) {
                  t.expect_error(tower({"1/(x - x)"}), MathError::division_by_zero, "1/0");
                  t.expect_error(tower({"log(0)"}), MathError::domain_error, "log(0)");
                  t.expect_error(tower({"log(-1 - x^2)"}), MathError::domain_error, "a logarithm that is defined nowhere");
                  t.expect_error(read_tower(std::array{Expr::real(0.5)}), MathError::not_implemented, "a double");
              })
        .run();
}
