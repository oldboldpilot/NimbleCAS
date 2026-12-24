// Tests for nimblecas.field_tower, through the modules that give it its types.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.algnum;
import nimblecas.algpoly;
import nimblecas.bigalgnum;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigsplitfield;
import nimblecas.field_tower;
import nimblecas.ratpoly;
import nimblecas.splitfield;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto poly(std::initializer_list<std::int64_t> c) -> RationalPoly {
    return RationalPoly::from_coeffs(c | std::views::transform([](std::int64_t v) { return Rational::from_int(v); }) | std::ranges::to<std::vector>());
}

auto degrees(TestContext& t) -> void {
    constexpr std::int64_t most = std::numeric_limits<std::int64_t>::max();
    t.expect(field_tower::degree_product(6, 7) == 42 && field_tower::degree_product(most, 1) == most && field_tower::degree_product(most, 0) == 0, "products that fit");
    t.expect(!field_tower::degree_product(most, 2) && !field_tower::degree_product(std::int64_t{1} << 32, std::int64_t{1} << 31), "products that do not");
    const auto first = std::views::iota(0, 5) | std::views::transform([](int k) { return field_tower::alternating(k); });
    t.expect(std::ranges::equal(first, std::array{0, 1, -1, 2, -2}), "0, 1, -1, 2, -2");
}
// Both kinds of numbers give the same field Q(sqrt 2, sqrt 3), of degree 4.
auto both_tiers(TestContext& t) -> void {
    const std::array small{poly({-2, 0, 1}), poly({-3, 0, 1})};
    const std::array large{BigRationalPoly::from_ratpoly(small.front()), BigRationalPoly::from_ratpoly(small.back())};
    t.with(splitting_field_int64(small, 12), "64 bits", [&](const SplittingField& a) {
        t.with(splitting_field(large, 12), "any size", [&](const BigSplittingField& b) {
            t.expect(BigRationalPoly::from_ratpoly(a.field.modulus()).is_equal(b.field.modulus()), "the same field");
            t.expect_eq(a.field.degree(), std::int64_t{4}, "its degree");
            t.expect(a.roots.size() == 2 && a.roots.back().second.size() == 2 && b.roots.back().second.size() == 2, "all roots");
        });
    });
}
auto one_field(TestContext& t) -> void {
    const std::array twice{poly({-2, 0, 1}), poly({-8, 0, 1}), poly({3, 1})};
    t.with(splitting_field_int64(twice, 2), "sqrt 8 is in Q(sqrt 2)", [&](const SplittingField& s) {
        t.expect_eq(s.field.degree(), std::int64_t{2}, "nothing is adjoined");
        t.expect(s.roots.back().second.front().is_equal(s.field.from_rational(Rational::from_int(-3))), "the root of x + 3");
    });
    t.expect_error(splitting_field_int64(std::array{poly({-2, 0, 1}), poly({-3, 0, 1})}, 3), MathError::not_implemented, "a degree above the limit");
}

}  // namespace

auto main() -> int { return TestSuite{"nimblecas.field_tower"}.test("degrees", degrees).test("both_tiers", both_tiers).test("one_field", one_field).run(); }
