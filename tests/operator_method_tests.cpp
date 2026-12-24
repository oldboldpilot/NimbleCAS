// Known answers for nimblecas.operator_method: textbook inverse-operator examples, each derived
// by hand (the derivative can be checked at sight).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.evalnum;
import nimblecas.operator_method;
import nimblecas.symbolic;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321));
}

auto poly(std::initializer_list<std::int64_t> low_first) -> BigRationalPoly {
    std::vector<BigRational> c;
    for (const auto v : low_first) {
        c.push_back(q(v));
    }
    return BigRationalPoly::from_coeffs(std::move(c));
}

auto num(std::int64_t v) -> Expr { return Expr::integer(v); }
auto x() -> Expr { return Expr::symbol("x"); }
auto call(std::string name, const Expr& a) -> Expr { return Expr::apply(std::move(name), {a}); }

auto matches(TestContext& t, const Result<Expr>& e, std::function<double(double)> want,
             std::string_view what) -> void {
    for (const double at : {0.3, 1.1, 2.4}) {
        const auto v = e ? eval_double(*e, "x", at) : make_error<double>(e.error());
        t.expect(v && std::abs(*v - want(at)) <= 1e-10 * (1.0 + std::abs(want(at))),
                 std::format("{} at {}: {}", what, at,
                             e ? e->to_string() : std::string{to_string_view(e.error())}));
    }
}

auto particular(const BigRationalPoly& p, const Expr& f) -> Result<Expr> {
    const auto s = solve_linear_ode(p, f);
    return s ? Result<Expr>{s->particular} : make_error<Expr>(s.error());
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.operator_method")
        .test("polynomial_right_hand_side",
              [](TestContext& t) {
                  // y'' + y = x^2: x^2 - 2.
                  matches(t, particular(poly({1, 0, 1}), x().pow(num(2))),
                          [](double v) { return v * v - 2; }, "x^2 - 2");
                  // y'' - y' = 1: resonance with the constant, -x.
                  matches(t, particular(poly({0, -1, 1}), num(1)), [](double v) { return -v; },
                          "-x");
              })
        .test("exponential_shift_and_resonance",
              [](TestContext& t) {
                  // (D-1)^2 y = e^x: x^2 e^x / 2.
                  matches(t, particular(poly({1, -2, 1}), call("exp", x())),
                          [](double v) { return v * v * std::exp(v) / 2; }, "double resonance");
                  // (D - 2) y = x e^(3x): (x - 1) e^(3x).
                  matches(t,
                          particular(poly({-2, 1}), x().mul(call("exp", num(3).mul(x())))),
                          [](double v) { return (v - 1) * std::exp(3 * v); }, "shift");
                  // y'' + y = sin x: -x cos x / 2.
                  matches(t, particular(poly({1, 0, 1}), call("sin", x())),
                          [](double v) { return -v * std::cos(v) / 2; }, "sine resonance");
                  // y'' + 4y = cos x: cos x / 3.
                  matches(t, particular(poly({4, 0, 1}), call("cos", x())),
                          [](double v) { return std::cos(v) / 3; }, "cosine");
                  // y' - y = cosh x: (x e^x)/2 - e^(-x)/4.
                  matches(t, particular(poly({-1, 1}), call("cosh", x())),
                          [](double v) { return v * std::exp(v) / 2 - std::exp(-v) / 4; },
                          "cosh");
              })
        .test("complementary",
              [](TestContext& t) {
                  // (D^2 - D - 1)(D^2 + 2D + 5)(D - 3)^2.
                  const auto p = poly({-1, -1, 1})
                                     .multiply(poly({5, 2, 1}))
                                     .multiply(poly({9, -6, 1}));
                  const auto basis = complementary_basis(p);
                  t.expect(basis && basis->size() == 6, "order six");
                  const auto value = [&](std::string_view text) {
                      return basis && std::ranges::any_of(*basis, [&](const Expr& e) {
                                 return e.to_string() == text;
                             });
                  };
                  t.expect(value("exp((3 * x))"), "e^(3x)");
                  t.expect(value("(x * exp((3 * x)))"), "x e^(3x)");
                  t.expect(complementary_basis(poly({-1, -1, 0, 1})) ==
                               std::unexpected(MathError::not_implemented),
                           "cubic");
                  t.expect(complementary_basis(poly({})) == std::unexpected(MathError::domain_error),
                           "P = 0");
              })
        .test("size_limits",
              [](TestContext& t) {
                  const auto big = BigRationalPoly::from_coeffs(
                      {q(189, 10), q(129912647), q(11115724057, 123135), q(-5, 65040098)});
                  const auto f = to_exp_polynomial(
                      x().pow(num(8)).mul(call("sin", num(7919).mul(x()))));
                  t.expect(f && particular_solution(big, *f).has_value() == false,
                           "large numbers are refused");
              })
        .test("irrational_roots_of_large_coefficients",
              [](TestContext& t) {
                  const auto basis = complementary_basis(BigRationalPoly::from_coeffs(
                      {q(74209550107, 8835700), q(-13, 7), q(-11870)}));
                  // The radicand of these roots does not fit int64, so there is no Expr for them.
                  t.expect(basis == std::unexpected(MathError::overflow), "radicand beyond int64");
              })
        .test("annihilator",
              [](TestContext& t) {
                  // x e^(2x) + sin 3x: (D-2)^2 (D^2+9).
                  const auto f = to_exp_polynomial(Expr::sum(
                      {x().mul(call("exp", num(2).mul(x()))), call("sin", num(3).mul(x()))}));
                  t.with(f ? annihilator(*f) : make_error<BigRationalPoly>(f.error()), "A(D)", [&](const auto& a) {
                      t.expect(a.is_equal(poly({4, -4, 1}).multiply(poly({9, 0, 1}))), "A(D)");
                      t.expect_that(f, [&](const auto& got) { return apply_operator(a, got).transform([&](const auto& value) { return value.empty(); }).value_or(false); }, "A(D) f = 0");
                  });
                  // sin^2 x = 1/2 - cos(2x)/2.
                  const auto square = to_exp_polynomial(call("sin", x()).pow(num(2)));
                  t.expect(square && square->size() == 2 &&
                               square->front().cos_part.coefficient(0) == q(1, 2) &&
                               square->back().b == q(2) &&
                               square->back().cos_part.coefficient(0) == q(-1, 2),
                           "sin^2");
              })
        .test("outside_the_class",
              [](TestContext& t) {
                  for (const auto& f : {call("tan", x()), x().pow(num(-1)),
                                        call("sin", x().add(num(1))),
                                        call("exp", x().pow(num(2))), Expr::symbol("a"),
                                        Expr::real(0.5)}) {
                      t.expect(particular(poly({1, 1}), f) == std::unexpected(MathError::not_implemented),
                               f.to_string());
                  }
              })
        .test("cauchy_euler",
              [](TestContext& t) {
                  // x^2 y'' - 2x y' + 2y = x^3: y_p = x^3/2, basis x, x^2.
                  const std::vector<BigRational> c{q(2), q(-2), q(1)};
                  const auto s = solve_cauchy_euler(c, x().pow(num(3)));
                  t.expect(s && s->basis.size() == 2, "basis");
                  matches(t, s ? Result<Expr>{s->particular} : make_error<Expr>(s.error()),
                          [](double v) { return v * v * v / 2; }, "x^3/2");
                  // Resonance: the right side x^2 gives x^2 log x.
                  const auto r = solve_cauchy_euler(c, x().pow(num(2)));
                  matches(t, r ? Result<Expr>{r->particular} : make_error<Expr>(r.error()),
                          [](double v) { return v * v * std::log(v); }, "x^2 log x");
                  // x^3 y''' + x y' - y has the exponent 1 three times.
                  const auto triple =
                      solve_cauchy_euler(std::vector{q(-1), q(1), q(0), q(1)}, num(0));
                  t.expect(triple && triple->basis.size() == 3, "triple exponent");
                  // x^3 y''' - y gives an irreducible cubic in theta.
                  t.expect(solve_cauchy_euler(std::vector{q(-1), q(0), q(0), q(1)}, num(0))
                                    == std::unexpected(MathError::not_implemented),
                           "cubic exponent");
                  t.expect(solve_cauchy_euler(std::vector{q(1), q(0)}, num(1)) ==
                               std::unexpected(MathError::domain_error),
                           "zero leading coefficient");
              })
        .run();
}
