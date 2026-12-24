// Tests for nimblecas.expand: algebraic expansion (distribution + multinomial).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.testing;

using nimblecas::Expr;
using nimblecas::expand;
using nimblecas::expand_modulo;
using nimblecas::is_zero_modulo;
using nimblecas::MathError;
using nimblecas::SquareRelation;
using nimblecas::substitute_radical;
using nimblecas::simplify;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::zip_results;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

// expand(u) and simplify(expected) must be structurally equal. Both sides pass through
// simplify (expand ends with it), so the comparison is against the canonical form and
// is insensitive to operand ordering.
auto expands_to(TestContext& t, const Expr& u, const Expr& expected, std::string_view what)
    -> void {
    auto got = expand(u);
    auto want = simplify(expected);
    if (!got.has_value()) {
        t.expect(false, std::format("{}: unexpected expand error", what));
        return;
    }
    if (!want.has_value()) {
        t.expect(false, std::format("{}: expected side failed to simplify", what));
        return;
    }
    t.expect(got->is_equivalent_to(*want),
             std::format("{}: got {}", what, got->to_string()));
}

// Convenience monomials.
auto ipow(const Expr& b, std::int64_t e) -> Expr { return b.pow(Expr::integer(e)); }
auto scaled(std::int64_t c, std::vector<Expr> factors) -> Expr {
    factors.insert(factors.begin(), Expr::integer(c));
    return Expr::product(std::move(factors));
}

}  // namespace

auto main() -> int {
    const auto a = Expr::symbol("a");
    const auto b = Expr::symbol("b");
    const auto c = Expr::symbol("c");
    const auto x = Expr::symbol("x");
    const auto one = Expr::integer(1);

    return TestSuite("nimblecas.expand")
        .test("binomial_square",
              [&](TestContext& t) {
                  // (a + b)^2 -> a^2 + 2ab + b^2
                  const Expr u = ipow(a.add(b), 2);
                  const Expr expected =
                      Expr::sum({ipow(a, 2), scaled(2, {a, b}), ipow(b, 2)});
                  expands_to(t, u, expected, "(a+b)^2");
              })
        .test("difference_of_squares",
              [&](TestContext& t) {
                  // (x + 1)(x - 1) -> x^2 - 1
                  const Expr u = Expr::product(
                      {x.add(one), Expr::sum({x, Expr::integer(-1)})});
                  const Expr expected = Expr::sum({ipow(x, 2), Expr::integer(-1)});
                  expands_to(t, u, expected, "(x+1)(x-1)");
              })
        .test("binomial_cube",
              [&](TestContext& t) {
                  // (x + 1)^3 -> x^3 + 3x^2 + 3x + 1
                  const Expr u = ipow(x.add(one), 3);
                  const Expr expected = Expr::sum(
                      {ipow(x, 3), scaled(3, {ipow(x, 2)}), scaled(3, {x}), one});
                  expands_to(t, u, expected, "(x+1)^3");
              })
        .test("distribute_over_sum",
              [&](TestContext& t) {
                  // a*(b + c) -> a*b + a*c
                  const Expr u = Expr::product({a, b.add(c)});
                  const Expr expected =
                      Expr::sum({Expr::product({a, b}), Expr::product({a, c})});
                  expands_to(t, u, expected, "a*(b+c)");
              })
        .test("trinomial_square_multinomial",
              [&](TestContext& t) {
                  // (a + b + c)^2 -> a^2 + b^2 + c^2 + 2ab + 2ac + 2bc  (m > 2 path)
                  const Expr u = ipow(Expr::sum({a, b, c}), 2);
                  const Expr expected = Expr::sum({ipow(a, 2), ipow(b, 2), ipow(c, 2),
                                                   scaled(2, {a, b}), scaled(2, {a, c}),
                                                   scaled(2, {b, c})});
                  expands_to(t, u, expected, "(a+b+c)^2");
              })
        .test("nested_power_times_sum",
              [&](TestContext& t) {
                  // ((x + 1)^2)*(x + 2) -> x^3 + 4x^2 + 5x + 2
                  const Expr u = Expr::product(
                      {ipow(x.add(one), 2), Expr::sum({x, Expr::integer(2)})});
                  const Expr expected =
                      Expr::sum({ipow(x, 3), scaled(4, {ipow(x, 2)}), scaled(5, {x}),
                                 Expr::integer(2)});
                  expands_to(t, u, expected, "((x+1)^2)*(x+2)");
              })
        .test("symbolic_exponent_left_unexpanded",
              [&](TestContext& t) {
                  // (x + 1)^n with symbolic n: no distribution; still a PowerNode.
                  const Expr u = Expr::power(x.add(one), Expr::symbol("n"));
                  auto got = expand(u);
                  t.expect(got.has_value(), "(x+1)^n expands without error");
                  if (!got.has_value()) {
                      return;
                  }
                  t.expect(std::holds_alternative<nimblecas::PowerNode>(got->node().value),
                           std::format("(x+1)^n stays a power, got {}", got->to_string()));
                  auto want = simplify(u);
                  t.expect(want.has_value() && got->is_equivalent_to(*want),
                           "(x+1)^n == simplify((x+1)^n)");
              })
        .test("negative_exponent_left_unexpanded",
              [&](TestContext& t) {
                  // (x + 1)^(-2): negative integer exponent is left intact.
                  const Expr u = Expr::power(x.add(one), Expr::integer(-2));
                  auto got = expand(u);
                  t.expect(got.has_value(), "(x+1)^-2 expands without error");
                  if (got.has_value()) {
                      t.expect(
                          std::holds_alternative<nimblecas::PowerNode>(got->node().value),
                          std::format("(x+1)^-2 stays a power, got {}", got->to_string()));
                  }
              })
        .test("over_cap_exponent_left_unexpanded",
              [&](TestContext& t) {
                  // Exponent beyond max_expand_exponent (64): left as a power, not
                  // distributed. Must not hang and must not error.
                  const Expr u = ipow(x.add(one), 1000);
                  auto got = expand(u);
                  t.expect(got.has_value(), "(x+1)^1000 expands without error");
                  if (got.has_value()) {
                      t.expect(
                          std::holds_alternative<nimblecas::PowerNode>(got->node().value),
                          std::format("(x+1)^1000 stays a power, got {}", got->to_string()));
                  }
              })
        .test("idempotent_on_flat_expression",
              [&](TestContext& t) {
                  // Expanding an already-flat sum of monomials is a no-op (up to
                  // canonicalisation), and expanding twice equals expanding once.
                  const Expr flat =
                      Expr::sum({Expr::product({a, b}), Expr::product({a, c})});
                  auto once = expand(flat);
                  t.expect(once.has_value(), "flat expression expands");
                  if (!once.has_value()) {
                      return;
                  }
                  auto twice = expand(*once);
                  t.expect(twice.has_value() && twice->is_equivalent_to(*once),
                           "expand is idempotent on a flat expression");
                  auto simplified = simplify(flat);
                  t.expect(simplified.has_value() && once->is_equivalent_to(*simplified),
                           "expand of a flat expression equals simplify");
              })
        .test("nested_sum_distribution_collapses_zero",
              [&](TestContext& t) {
                  // Direct regression guard for the as_terms fixpoint fix: a scalar (here
                  // -1) multiplying a product-of-sums that only becomes a sum AFTER its own
                  // distribution must be fully distributed, so a genuinely-zero difference
                  // collapses to 0. Before the fix, expand_product left -1*(a*c+...) intact
                  // (simplify never distributes a scalar over a sum) and this stayed nonzero.
                  const Expr d = Expr::symbol("d");
                  const Expr e = Expr::symbol("e");
                  // ((a+b)*(c+d) + e) - (a*c + a*d + b*c + b*d + e)  ==  0
                  const Expr lhs = Expr::sum(
                      {Expr::product({a.add(b), c.add(d)}), e});
                  const Expr rhs = Expr::sum({Expr::product({a, c}), Expr::product({a, d}),
                                             Expr::product({b, c}), Expr::product({b, d}), e});
                  const Expr diff =
                      Expr::sum({lhs, Expr::product({Expr::integer(-1), rhs})});
                  auto got = expand(diff);
                  t.expect(got.has_value(), "nested-sum difference expands without error");
                  if (got.has_value()) {
                      t.expect(got->is_equivalent_to(Expr::integer(0)),
                               std::format("nested-sum difference expands to 0, got {}",
                                           got->to_string()));
                  }
              })
        .test("expand_modulo_reduces_a_square_root",
              [&](TestContext& t) {
                  // r^2 = x^2: (r + 1)^2 -> x^2 + 2r + 1, degree <= 1 in r.
                  const Expr r = Expr::symbol("r");
                  const std::vector<SquareRelation> rel{{"r", ipow(x, 2)}};
                  auto got = expand_modulo(ipow(r.add(one), 2), rel);
                  t.with(simplify(Expr::sum({ipow(x, 2), scaled(2, {r}), one})), "simplify gives a value", [&](const Expr& want) {
                      t.expect(got.has_value() && got->is_equivalent_to(want),
                               std::format("(r+1)^2 mod r^2=x^2, got {}",
                                           got ? got->to_string() : "error"));
                  });
                  // r^5 = r * (x^2)^2 = r x^4.
                  auto r5 = expand_modulo(ipow(r, 5), rel);
                  t.expect_that(simplify(Expr::product({r, ipow(x, 4)})), [&](const auto& value) {
                      return r5.has_value() && r5->is_equivalent_to(value);
                  }, "r^5 mod r^2 = x^2 is r x^4");
              })
        .test("is_zero_modulo_pythagorean_and_radical",
              [&](TestContext& t) {
                  const Expr s = Expr::symbol("s");
                  const Expr co = Expr::symbol("c");
                  const std::vector<SquareRelation> trig{
                      {"s", Expr::sum({one, scaled(-1, {ipow(co, 2)})})}};
                  // s^2 + c^2 - 1 == 0 when s^2 = 1 - c^2.
                  t.expect(is_zero_modulo(Expr::sum({ipow(s, 2), ipow(co, 2), Expr::integer(-1)}),
                                          trig) == nimblecas::Result<bool>{true},
                           "sin^2 + cos^2 - 1 vanishes");
                  // s - c is a nonzero ring element.
                  t.expect(is_zero_modulo(Expr::sum({s, scaled(-1, {co})}), trig) ==
                               nimblecas::Result<bool>{false},
                           "s - c does not vanish");
                  // Kepler-type identity with r^2 = x^2 + y^2 + z^2 and r in denominators:
                  // x (x^2 + y^2) / r^3 + x z^2 / r^3 - x / r == 0.
                  const Expr y = Expr::symbol("y");
                  const Expr z = Expr::symbol("z");
                  const Expr r = Expr::symbol("r");
                  const Expr S2 = Expr::sum({ipow(x, 2), ipow(y, 2), ipow(z, 2)});
                  const std::vector<SquareRelation> rad{{"r", S2}};
                  const Expr u = Expr::sum(
                      {Expr::product({x, Expr::sum({ipow(x, 2), ipow(y, 2)}), ipow(r, -3)}),
                       Expr::product({x, ipow(z, 2), ipow(r, -3)}),
                       scaled(-1, {x, ipow(r, -1)})});
                  t.expect(is_zero_modulo(u, rad) == nimblecas::Result<bool>{true},
                           "radical identity with r in the denominator vanishes");
              })
        .test("substitute_radical_half_integer_powers",
              [&](TestContext& t) {
                  const Expr y = Expr::symbol("y");
                  const Expr S2 = Expr::sum({ipow(x, 2), ipow(y, 2)});
                  const Expr u = Expr::product(
                      {x, Expr::power(S2, expr_ratio(-3, 2))});
                  const Expr got = substitute_radical(u, S2, "r");
                  const Expr want = Expr::product({x, ipow(Expr::symbol("r"), -3)});
                  t.expect_that(zip_results(simplify(got), simplify(want)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first.is_equivalent_to(second);
                  }, std::format("(x^2+y^2)^(-3/2) -> r^-3, got {}", got.to_string()));
              })
        .test("is_zero_modulo_honest_boundaries",
              [&](TestContext& t) {
                  const Expr s = Expr::symbol("s");
                  // A function application left in the residual: undecided, not a guess.
                  const std::vector<SquareRelation> rel{{"s", one.add(x)}};
                  t.expect(is_zero_modulo(Expr::apply("sin", {x}), rel) ==
                               std::unexpected(MathError::not_implemented),
                           "opaque function atom is not_implemented");
                  // A square that mentions a relation symbol has no unique normal form.
                  const std::vector<SquareRelation> bad{{"s", s.add(one)}};
                  t.expect(is_zero_modulo(s, bad) == std::unexpected(MathError::domain_error),
                           "self-referential relation is domain_error");
                  const std::vector<SquareRelation> dup{{"s", x}, {"s", one}};
                  t.expect(expand_modulo(s, dup) == std::unexpected(MathError::domain_error),
                           "a symbol named twice is domain_error");
              })
        .test("is_zero_modulo_clears_polynomial_denominators",
              [&](TestContext& t) {
                  // x/(1+x) + 1/(1+x) - 1 == 0 (the denominator 1+x is assumed nonzero).
                  const Expr den = Expr::power(one.add(x), Expr::integer(-1));
                  const Expr u = Expr::sum({Expr::product({x, den}), den, Expr::integer(-1)});
                  const std::vector<SquareRelation> none{};
                  t.expect(is_zero_modulo(u, none) == nimblecas::Result<bool>{true},
                           "polynomial denominator cleared");
              })
        .test("powers_of_products_collect",
              [&](TestContext& t) {
                  // (x y)^2 and x^2 y^2 are one monomial (by hand).
                  const auto y = Expr::symbol("y");
                  const Expr u = Expr::sum(
                      {ipow(Expr::product({x, y}), 2), scaled(-1, {ipow(x, 2), ipow(y, 2)})});
                  expands_to(t, u, Expr::integer(0), "(xy)^2 - x^2 y^2");
              })
        .test("what_simplification_brings_back_is_expanded",
              [&](TestContext& t) {
                  // (x+1)^(4-1) is a cube once the exponent is folded.
                  const Expr u = x.add(one).pow(Expr::sum({Expr::integer(4), Expr::integer(-1)}));
                  expands_to(t, u,
                             Expr::sum({ipow(x, 3), scaled(3, {ipow(x, 2)}), scaled(3, {x}), one}),
                             "(x+1)^(4-1)");
              })
        .test("a_coefficient_whose_power_does_not_fit_stays_under_it",
              [&](TestContext& t) {
                  // 3^40 has 64 bits.
                  const Expr power = ipow(scaled(3, {x}), 40);
                  expands_to(t, power, power, "(3x)^40");
                  const Expr third = ipow(Expr::product({expr_ratio(1, 3), x}), 50);
                  expands_to(t, third, third, "(x/3)^50");
                  const Expr large = scaled(10'000'000'000, {x});
                  expands_to(t, ipow(large.add(one), 2),
                             Expr::sum({ipow(large, 2), scaled(20'000'000'000, {x}), one}), "(10^10 x + 1)^2");
                  t.expect(expand(ipow(scaled(2, {x}).add(one), 64)).has_value(), "(2x + 1)^64");
                  t.expect(expand(large.add(Expr::integer(10'000'000'000)).pow(Expr::sum({Expr::integer(4), Expr::integer(-1)}))).has_value(),
                           "a later round that fails keeps the earlier result");
              })
        .run();
}
