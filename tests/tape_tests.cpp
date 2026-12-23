// Tests for nimblecas.tape. Values come from closed forms, evalnum and diff.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.tape;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::testing;

namespace {

auto s(const std::string& name) -> Expr { return Expr::symbol(name); }
auto f(const std::string& name, const Expr& a) -> Expr { return Expr::apply(name, {a}); }

}  // namespace

auto main() -> int {
    TestSuite("nimblecas.tape")
        .test("values and sharing",
              [](auto& t) {
                  const std::vector<std::string> in{"x", "y"};
                  const auto u = f("sin", s("x").mul(s("y")));
                  const std::vector<Expr> out{u.add(Expr::integer(1)), u.mul(u), f("cot", s("x"))};
                  const auto tape = tape::Tape::compile(out, in);
                  t.expect(tape.has_value(), "compiles");
                  if (!tape) {
                      return;
                  }
                  std::vector<double> work;
                  std::array<double, 3> got{};
                  const std::array<double, 2> at{0.5, 3.0};
                  t.expect(tape->run(at, work, got).has_value(), "runs");
                  t.expect(std::abs(got[0] - (std::sin(1.5) + 1)) < 1e-15, "sum");
                  t.expect(std::abs(got[1] - std::sin(1.5) * std::sin(1.5)) < 1e-15, "square");
                  t.expect(std::abs(got[2] - std::cos(0.5) / std::sin(0.5)) < 1e-15, "cot");
                  // x, y, x y, its sine, 1, the sum, the square, cos x, sin x, the quotient
                  t.expect_eq(tape->instruction_count(), std::size_t{10}, "shared");
              })
        .test("derivatives",
              [](auto& t) {
                  const std::vector<std::string> in{"x"};
                  tape::Builder b(in);
                  // d/dx x^x = x^x (log x + 1); d/dx atan(x^2) = 2x / (1 + x^4)
                  const auto check = [&](const Expr& e, double want) {
                      const auto d = b.compile(e).and_then([&](tape::Node n) {
                          return b.derivative(n, *b.named("x"));
                      });
                      const std::array<double, 1> at{1.5};
                      const auto v = d.and_then(
                          [&](tape::Node n) { return b.evaluate(n, at); });
                      t.expect(v && std::abs(*v - want) < 1e-13 * (1 + std::abs(want)),
                               std::format("derivative {} {}", v ? *v : 0.0, want));
                  };
                  check(Expr::power(s("x"), s("x")), std::pow(1.5, 1.5) * (std::log(1.5) + 1));
                  check(f("atan", Expr::power(s("x"), Expr::integer(2))), 3.0 / (1 + 5.0625));
                  check(f("erf", s("x")), 2 * std::numbers::inv_sqrtpi * std::exp(-2.25));
                  check(f("log10", s("x")), 1 / (1.5 * std::log(10.0)));
                  const auto g = b.compile(f("gamma", s("x"))).and_then([&](tape::Node n) {
                      return b.derivative(n, *b.named("x"));
                  });
                  t.expect(!g && g == std::unexpected(MathError::not_implemented), "gamma");
              })
        .test("errors and C++",
              [](auto& t) {
                  const std::vector<std::string> in{"x"};
                  const std::vector<Expr> unknown{s("z")};
                  t.expect(!tape::Tape::compile(unknown, in).has_value(), "unknown symbol");
                  const std::vector<Expr> out{f("log", s("x")).mul(Expr::integer(2))};
                  const auto tape = tape::Tape::compile(out, in);
                  t.expect(tape.has_value(), "compiles");
                  if (!tape) {
                      return;
                  }
                  std::vector<double> work;
                  std::array<double, 1> got{};
                  const std::array<double, 1> bad{-1.0};
                  t.expect(!tape->run(bad, work, got).has_value(), "log of a negative");
                  t.expect(!tape->run(got, work, work).has_value(), "wrong size");
                  t.expect(!tape->to_cpp("2x").has_value(), "bad name");
                  const auto text = tape->to_cpp("step");
                  t.expect(text && text->contains("inline void step(") && text->contains("std::log"),
                           "C++");
              })
        .test("floor, least and greatest",
              [](TestContext& t) {
                  const auto x = Expr::symbol("x");
                  const std::vector<std::string> in{"x"};
                  tape::Builder b(in);
                  const auto by = b.named("x");
                  const auto two = Expr::integer(2);
                  // floor(x) + 10 min(x^2, 2) + 100 max(x, 2)
                  const auto f = b.compile(
                      Expr::apply("floor", {x})
                          .add(Expr::integer(10).mul(Expr::apply("min", {x.mul(x), two})))
                          .add(Expr::integer(100).mul(Expr::apply("max", {x, two}))));
                  t.expect(by && f, "compiles");
                  if (!by || !f) {
                      return;
                  }
                  const std::array<double, 1> low{-1.2};
                  t.expect(b.evaluate(*f, low) == Result<double>{-2.0 + 14.4 + 200.0}, "values");
                  const auto d = b.derivative(*f, *by);
                  t.expect(d.has_value(), "derivative");
                  if (!d) {
                      return;
                  }
                  // 20 x below the minimum's switch, 100 above the maximum's.
                  const std::array<double, 1> small{0.5};
                  const std::array<double, 1> large{3.0};
                  const auto a = b.evaluate(*d, small);
                  const auto c = b.evaluate(*d, large);
                  t.expect(a && c && std::abs(*a - 10.0) < 1e-12 && std::abs(*c - 100.0) < 1e-12,
                           "slopes");
              })
        .run();
}
