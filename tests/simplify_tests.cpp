// Tests for nimblecas.simplify: automatic simplification (Cohen ASAE).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.testing;

using nimblecas::Expr;
using nimblecas::simplify;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::zip_results;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

// Simplify u and assert it is structurally equal to `expected`.
auto simplifies_to(TestContext& t, const Expr& u, const Expr& expected, std::string_view what)
    -> void {
    auto s = simplify(u);
    if (!s.has_value()) {
        t.expect(false, std::format("{}: unexpected error", what));
        return;
    }
    t.expect(s->is_equivalent_to(expected),
             std::format("{}: got {}", what, s->to_string()));
}

}  // namespace

auto main() -> int {
    const auto x = Expr::symbol("x");
    const auto y = Expr::symbol("y");
    const auto zero = Expr::integer(0);
    const auto one = Expr::integer(1);

    return TestSuite("nimblecas.simplify")
        .test("additive_identity",
              [&](TestContext& t) {
                  simplifies_to(t, x.add(zero), x, "x + 0 -> x");
                  simplifies_to(t, zero.add(x), x, "0 + x -> x");
              })
        .test("multiplicative_identities",
              [&](TestContext& t) {
                  simplifies_to(t, x.mul(one), x, "x * 1 -> x");
                  simplifies_to(t, x.mul(zero), zero, "x * 0 -> 0");
              })
        .test("power_identities",
              [&](TestContext& t) {
                  simplifies_to(t, x.pow(one), x, "x^1 -> x");
                  simplifies_to(t, x.pow(zero), one, "x^0 -> 1");
                  simplifies_to(t, one.pow(x), one, "1^x -> 1");
              })
        .test("zero_to_the_zero_is_undefined",
              [&](TestContext& t) {
                  auto s = simplify(zero.pow(zero));
                  t.expect(!s.has_value(), "0^0 is undefined");
                  t.expect(s == std::unexpected(nimblecas::MathError::undefined_value),
                           "0^0 -> undefined_value");
              })
        .test("constant_folding",
              [&](TestContext& t) {
                  simplifies_to(t, Expr::integer(2).add(Expr::integer(3)), Expr::integer(5),
                                "2 + 3 -> 5");
                  simplifies_to(t, Expr::integer(2).mul(Expr::integer(3)), Expr::integer(6),
                                "2 * 3 -> 6");
                  simplifies_to(t, Expr::integer(2).pow(Expr::integer(10)), Expr::integer(1024),
                                "2^10 -> 1024");
                  // 1/2 + 1/2 -> 1 (exact rational folding)
                  t.with(Expr::rational(1, 2), "rational gives a value", [&](const auto& value) {
                      simplifies_to(t,
                                    value.add(expr_ratio(1, 2)),
                                    one, "1/2 + 1/2 -> 1");
                  });
              })
        .test("canonical_ordering",
              [&](TestContext& t) {
                  t.with(zip_results(simplify(x.add(y)), simplify(y.add(x))), "simplify gives a value", [&](const auto& made) {
                      const auto& [lhs, rhs] = made;
                      t.expect(lhs.is_equivalent_to(rhs), "x + y and y + x canonicalise equal");
                  });
              })
        .test("combine_like_terms",
              [&](TestContext& t) {
                  // x + x -> 2*x
                  simplifies_to(t, x.add(x), Expr::integer(2).mul(x), "x + x -> 2*x");
                  // 2*x + 3*x -> 5*x
                  const auto lhs = Expr::integer(2).mul(x).add(Expr::integer(3).mul(x));
                  simplifies_to(t, lhs, Expr::integer(5).mul(x), "2x + 3x -> 5x");
              })
        .test("combine_like_bases",
              [&](TestContext& t) {
                  // x * x -> x^2
                  simplifies_to(t, x.mul(x), x.pow(Expr::integer(2)), "x * x -> x^2");
                  // x^2 * x^3 -> x^5
                  const auto lhs = x.pow(Expr::integer(2)).mul(x.pow(Expr::integer(3)));
                  simplifies_to(t, lhs, x.pow(Expr::integer(5)), "x^2 * x^3 -> x^5");
              })
        .test("reconstructed_terms_stay_flat",
              [&](TestContext& t) {
                  // 2*x*y + 3*x*y -> 5*x*y  (must be a flat product, not Mul{Mul{x,y},5})
                  const auto lhs = Expr::product({Expr::integer(2), x, y})
                                 .add(Expr::product({Expr::integer(3), x, y}));
                  simplifies_to(t, lhs, Expr::product({Expr::integer(5), x, y}),
                                "2xy + 3xy -> 5xy (flat)");
              })
        .test("large_tree_simplifies_via_parallel_path",
              [&](TestContext& t) {
                  // 600 terms exceeds the parallel cost threshold, so simplify fans the
                  // per-term work across cores; the result must still be the canonical
                  // serial answer: x + x + ... (600 times) -> 600*x.
                  std::vector<Expr> terms(600, x);
                  auto s = simplify(Expr::sum(std::move(terms)));
                  t.expect(s.has_value() &&
                               s->is_equivalent_to(Expr::integer(600).mul(x)),
                           "sum of 600 x -> 600*x (parallel)");
              })
        .test("overflow_is_reported",
              [&](TestContext& t) {
                  // Sums and products that fit do not overflow on the way.
                  const Expr tiny = expr_ratio(1, 1'307'674'368'000);
                  t.expect_that(simplify(tiny.add(expr_ratio(-1, 1'307'674'368'000))), [&](const auto& value) { return value == Expr::integer(0); }, "1/15! - 1/15! = 0");
                  t.expect_that(zip_results(simplify(tiny.mul(expr_ratio(1'307'674'368'000, 7))), Expr::rational(1, 7)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first == second;
                  }, "15!/7 / 15! = 1/7");
                  // 2^63 overflows int64 exact folding
                  auto s = simplify(Expr::integer(2).pow(Expr::integer(63)));
                  t.expect(!s.has_value(), "2^63 overflows");
                  t.expect(s == std::unexpected(nimblecas::MathError::overflow), "2^63 -> overflow");
              })
        .test("no_grouping_collision_via_stringification",
              [&](TestContext& t) {
                  // A symbol literally named "f(x)" must NOT be fused with the call f(x):
                  // they are structurally distinct despite identical to_string().
                  const auto sym = Expr::symbol("f(x)");
                  const auto call = Expr::apply("f", {x});
                  auto s = simplify(sym.add(call));
                  t.expect_that(s, [&](const auto& value) {
                      return !value.is_equivalent_to(Expr::integer(2).mul(call));
                  }, "sym 'f(x)' + call f(x) is not fused into 2*f(x)");
              })
        .test("int64_min_exponent_no_ub",
              [&](TestContext& t) {
                  auto s = simplify(
                      Expr::integer(2).pow(Expr::integer(std::numeric_limits<std::int64_t>::min())));
                  t.expect(!s.has_value(), "2^INT64_MIN reported, not UB");
                  t.expect(s == std::unexpected(nimblecas::MathError::overflow), "-> overflow");
              })
        .test("huge_exponent_on_minus_one_terminates",
              [&](TestContext& t) {
                  // With O(log n) exponentiation this returns instantly; the linear
                  // loop would run ~10^9 iterations. (-1)^even == 1.
                  auto s = simplify(Expr::integer(-1).pow(Expr::integer(1'000'000'000)));
                  t.expect(s.has_value() && s->is_equivalent_to(Expr::integer(1)),
                           "(-1)^1e9 -> 1 (fast)");
              })
        .test("like_terms_combine_when_the_constant_is_not_the_first_factor",
              [&](TestContext& t) {
                  // Products are ordered by printed form, so in 2*(x+1)^(1/2) the power
                  // "((x + 1))^(1/2)" sorts before "2". The coefficient must still be found.
                  const Expr root = Expr::power(x.add(one), expr_ratio(1, 2));
                  const Expr u = Expr::sum({Expr::product({Expr::integer(2), root}),
                                            Expr::product({Expr::integer(3), root})});
                  auto s = simplify(u);
                  auto want = simplify(Expr::product({Expr::integer(5), root}));
                  t.expect(s.has_value() && want.has_value() && s->is_equivalent_to(*want),
                           std::format("2r + 3r -> 5r, got {}", s ? s->to_string() : "error"));
                  // and they cancel to zero
                  auto z = simplify(Expr::sum({Expr::product({Expr::integer(2), root}),
                                               Expr::product({Expr::integer(-2), root})}));
                  t.expect(z.has_value() && z->is_equivalent_to(zero), "2r - 2r -> 0");
              })
        .run();
}
