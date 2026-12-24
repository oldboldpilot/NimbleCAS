// Tests for nimblecas.integrate: the rational-function integration capstone.
// @author Olumuyiwa Oluwasanmi
//
// Golden check: differentiate the whole result back. If int A/B = g + sum c_i log(V_i),
// then d/dx(g) + sum c_i V_i'/V_i must equal A/B, verified exactly by cross-multiplication.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.polynomial;
import nimblecas.ratpoly;
import nimblecas.integrate;
import nimblecas.testing;

using nimblecas::integrate_rational;
using nimblecas::MathError;
using nimblecas::Polynomial;
using nimblecas::RationalIntegral;
using nimblecas::RationalPoly;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::Rational;
using nimblecas::unpacked;
using nimblecas::zip_results;

namespace {

[[nodiscard]] auto ipoly(std::vector<std::int64_t> c) -> RationalPoly {
    return RationalPoly::from_polynomial(Polynomial{std::move(c)});
}

// d/dx(g) + sum c_i V_i'/V_i == A/D, checked exactly (num*D == A*den).
[[nodiscard]] auto integrates_to(const RationalPoly& a, const RationalPoly& d,
                                 const RationalIntegral& ri) -> bool {
    // g' = (rn' * rd - rn * rd') / rd^2.
    RationalPoly num = ((ri.rational_num.derivative() * ri.rational_den) - (ri.rational_num * ri.rational_den.derivative()))
                           .value_or(RationalPoly::constant(Rational::from_int(-987654321)));
    RationalPoly den = ri.rational_den.multiply(ri.rational_den).value_or(RationalPoly::constant(Rational::from_int(-987654321)));
    // Add each c_i * V_i'/V_i.
    for (const auto& term : ri.log_terms) {
        const RationalPoly cn = term.argument.derivative().and_then([&](const auto& value) { return value.scale(term.coefficient); }).value_or(RationalPoly::constant(Rational::from_int(-987654321)));
        num = (num.multiply(term.argument) + cn.multiply(den)).value_or(RationalPoly::constant(Rational::from_int(-987654321)));
        den = den.multiply(term.argument).value_or(RationalPoly::constant(Rational::from_int(-987654321)));
    }
    return zip_results(num.multiply(d), a.multiply(den)).transform(unpacked([&](const auto& first, const auto& second) -> bool { return first.is_equal(second); })).value_or(false);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.integrate")
        .test("extended_algebraic_residue_1_over_x2_plus_1",
              [](TestContext& t) {
                  // int 1/(x^2+1) dx: the residues +-i/2 are irrational, so
                  // integrate_rational_extended routes them through log_part_extended as ONE
                  // conjugate-sum algebraic term over Q[t]/(t^2+1/4) — no rational logs, no
                  // rational part. (The term's exact content is verified in rothstein_tests;
                  // here we confirm the integrate wrapper carries it through.)
                  auto a = ipoly({1});
                  auto d = ipoly({1, 0, 1});  // x^2 + 1 (palindromic: coefficient order agnostic)
                  auto r = nimblecas::integrate_rational_extended(a, d);
                  t.expect(r.has_value(), "integrate_rational_extended(1/(x^2+1)) succeeds");
                  if (!r) return;
                  t.expect(r->log_terms.empty(), "no rational log terms");
                  t.expect(r->algebraic_log_terms.size() == 1,
                           "exactly one algebraic conjugate-sum term");
                  t.expect(r->rational_num.is_zero(), "purely logarithmic: no rational part");
              })
        .test("pure_rational",
              [](TestContext& t) {
                  // int 1/(x-1)^2 dx = -1/(x-1): rational part only, no logs.
                  auto a = ipoly({1});
                  auto d = ipoly({1, -2, 1});  // (x - 1)^2
                  t.with(integrate_rational(a, d), "integrate_rational gives a value", [&](const auto& ri) {
                      t.expect(ri.log_terms.empty(), "no logarithmic terms");
                      t.expect(!ri.rational_num.is_zero(), "a rational part is present");
                      t.expect(integrates_to(a, d, ri), "d/dx of the result == A/D");
                  });
              })
        .test("pure_logarithmic",
              [](TestContext& t) {
                  // int 1/(x^2 - 1) dx = (1/2)log(x-1) - (1/2)log(x+1): logs only.
                  auto a = ipoly({1});
                  auto d = ipoly({-1, 0, 1});
                  t.with(integrate_rational(a, d), "integrate_rational gives a value", [&](const auto& ri) {
                      t.expect(ri.rational_num.is_zero(), "no rational part");
                      t.expect(ri.log_terms.size() == 2, "two logarithmic terms");
                      t.expect(integrates_to(a, d, ri), "d/dx of the result == A/D");
                  });
              })
        .test("improper_rational_plus_log",
              [](TestContext& t) {
                  // int x^3/(x^2 - 1) dx = x^2/2 + (1/2)log(x^2 - 1): polynomial-driven
                  // rational part plus a single merged logarithm.
                  auto a = ipoly({0, 0, 0, 1});
                  auto d = ipoly({-1, 0, 1});
                  t.with(integrate_rational(a, d), "integrate_rational gives a value", [&](const auto& ri) {
                      t.expect(!ri.rational_num.is_zero(), "rational part present");
                      t.expect(ri.log_terms.size() == 1, "one merged logarithm");
                      t.expect(integrates_to(a, d, ri), "d/dx of the result == A/D");
                  });
              })
        .test("proper_rational_plus_logs",
              [](TestContext& t) {
                  // int 1/(x^2 (x-1)) dx = 1/x - log(x) + log(x-1): a double pole gives a
                  // rational part; the simple poles give two logs.
                  auto a = ipoly({1});
                  auto d = ipoly({0, 0, -1, 1});  // x^2 (x - 1)
                  t.with(integrate_rational(a, d), "integrate_rational gives a value", [&](const auto& ri) {
                      t.expect(!ri.rational_num.is_zero(), "rational part present");
                      t.expect(ri.log_terms.size() == 2, "two logarithmic terms");
                      t.expect(integrates_to(a, d, ri), "d/dx of the result == A/D");
                  });
              })
        .test("purely_polynomial",
              [](TestContext& t) {
                  // int (2x)/1 dx = x^2: constant denominator, no poles.
                  auto a = ipoly({0, 2});
                  auto d = ipoly({1});
                  t.with(integrate_rational(a, d), "integrate_rational gives a value", [&](const auto& ri) {
                      t.expect(ri.log_terms.empty(), "no logarithmic terms");
                      t.expect(ri.rational_num.is_equal(ipoly({0, 0, 1})), "antiderivative is x^2");
                      t.expect(integrates_to(a, d, ri), "d/dx of the result == A/D");
                  });
              })
        .test("not_implemented_and_errors",
              [](TestContext& t) {
                  // int 1/(x^2+1)^2 dx has rational part x/(2(x^2+1)) but a logarithmic part
                  // with complex residues, so the whole integral is not_implemented.
                  t.expect(integrate_rational(ipoly({1}), ipoly({1, 0, 2, 0, 1})) ==
                               std::unexpected(MathError::not_implemented),
                           "complex-residue log part propagates not_implemented");
                  // int 1/(x^2 - 2) dx: irrational residues.
                  t.expect(integrate_rational(ipoly({1}), ipoly({-2, 0, 1})) ==
                               std::unexpected(MathError::not_implemented),
                           "irrational-residue log part is not_implemented");
                  // Zero denominator.
                  t.expect(integrate_rational(ipoly({1}), RationalPoly{}) ==
                               std::unexpected(MathError::division_by_zero),
                           "zero denominator fails");
              })
        .run();
}
