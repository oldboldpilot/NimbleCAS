// Tests for nimblecas.zero_test. The zero/nonzero verdicts are proofs, checked here against hand
// identities; the undecided cases are ones genuinely outside the current tower (so the honest answer
// is undecided, not a false proof).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.zero_test;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto p(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("PARSE_ERROR")); }
auto verdict(std::string_view s) -> ZeroVerdict {
    return decide_zero(p(s)).transform([](const ZeroDecision& d) { return d.verdict; }).value_or(ZeroVerdict::undecided);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.zero_test")
        .test("proved_zero",
              [](TestContext& t) {
                  // Scaled radicals recombine: sqrt(8) = 2 sqrt(2).
                  t.expect(verdict("sqrt(8) - 2*sqrt(2)") == ZeroVerdict::zero, "sqrt(8) - 2 sqrt(2)");
                  t.expect(verdict("sqrt(2)*sqrt(3) - sqrt(6)") == ZeroVerdict::zero, "sqrt2 sqrt3 - sqrt6");
                  // A radicand proportional by a rational square: 1/sqrt(2) sqrt(2 - x^2) = sqrt((2 - x^2)/2).
                  t.expect(verdict("1/sqrt(2)*sqrt(2 - x^2) - sqrt((2 - x^2)/2)") == ZeroVerdict::zero, "proportional radicands");
                  // Pythagorean and a multiple angle (folded through expand_trig).
                  t.expect(verdict("sin(x)^2 + cos(x)^2 - 1") == ZeroVerdict::zero, "sin^2 + cos^2 - 1");
                  t.expect(verdict("cos(2*x) - (cos(x)^2 - sin(x)^2)") == ZeroVerdict::zero, "cos(2x)");
                  t.expect(verdict("sin(2*x) - 2*sin(x)*cos(x)") == ZeroVerdict::zero, "sin(2x)");
                  // Exponential law and a rational identity.
                  t.expect(verdict("exp(x + 1) - exp(x)*exp(1)") == ZeroVerdict::zero, "exp(x+1)");
                  t.expect(verdict("x*y - y*x") == ZeroVerdict::zero, "commutativity");
                  t.expect(is_zero_proved(p("(x + 1)^2 - x^2 - 2*x - 1")), "square identity");
              })
        .test("proved_nonzero",
              [](TestContext& t) {
                  t.expect(verdict("x + 1") == ZeroVerdict::nonzero, "x + 1");
                  t.expect(verdict("sqrt(8) - 3*sqrt(2)") == ZeroVerdict::nonzero, "sqrt(8) - 3 sqrt(2)");
                  t.expect(verdict("sin(x)^2 + cos(x)^2") == ZeroVerdict::nonzero, "sin^2 + cos^2");
                  t.expect(!is_zero_proved(p("x + 1")), "x+1 not proved zero");
              })
        .test("undecided_is_honest",
              [](TestContext& t) {
                  // A half-angle identity is genuinely zero but outside the current tower: honest undecided,
                  // never a false nonzero. The numerical evidence is near 0.
                  const auto d = decide_zero(p("sin(x/2)^2 - (1 - cos(x))/2"));
                  t.with(d, "half-angle identity", [&](const ZeroDecision& z) {
                      t.expect(z.verdict == ZeroVerdict::undecided, "undecided, not a false proof");
                      t.expect(!z.proved && std::abs(z.sample_value) <= z.sample_radius + 1e-9, "evidence near 0");
                  });
              })
        .test("canonical_radicals_keeps_value",
              [](TestContext& t) {
                  // The canonicalisation is an equal expression: sqrt(8) -> 2 sqrt(2) as a provable identity.
                  t.expect(is_zero_proved(Expr::sum({canonical_radicals(p("sqrt(8)")), Expr::product({Expr::integer(-1), p("2*sqrt(2)")})})),
                           "canonical_radicals(sqrt(8)) = 2 sqrt(2)");
              })
        .run();
}
