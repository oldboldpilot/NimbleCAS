// Tests for nimblecas.malliavin. The expected values are worked by hand from the definitions; they are the first
// examples of Nualart, "The Malliavin Calculus and Related Topics", chapter 1.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.malliavin;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto q(std::string_view text) -> BigRational { return BigRational::from_string(text).value_or(BigRational::from_int(-987654321)); }
auto lengths(std::initializer_list<std::string_view> texts) -> std::vector<BigRational> {
    std::vector<BigRational> out;
    std::ranges::transform(texts, std::back_inserter(out), q);
    return out;
}
auto polynomial(std::initializer_list<std::string_view> d, const std::map<ChaosIndex, std::string_view>& terms) -> Result<WienerFunctional> {
    ChaosTerms monomials;
    std::ranges::for_each(terms, [&](const auto& t) { monomials.emplace(t.first, q(t.second)); });
    return WienerFunctional::from_monomials(lengths(d), monomials);
}
auto is(const ChaosTerms& got, const std::map<ChaosIndex, std::string_view>& want) -> bool {
    return std::ranges::equal(got, want, [](const auto& a, const auto& b) { return a.first == b.first && a.second == q(b.second); });
}

auto expansion(TestContext& t) -> void {
    t.with(polynomial({"2"}, {{{4}, "1"}}), "polynomial gives a value", [&](const auto& fourth) {
        t.expect(is(fourth.chaos(), {{{0}, "12"}, {{2}, "12"}, {{4}, "1"}}), "W^4 = H_4 + 6 T H_2 + 3 T^2 for T = 2");
        t.expect_that(fourth.monomials(), [&](const auto& value) { return is(value, {{{4}, "1"}}); }, "and back");
        t.with(polynomial({"2"}, {{{2}, "1"}}), "polynomial gives a value", [&](const auto& second) {
            t.expect(second.multiply(second) == fourth, "the product of W^2 with itself");
        });
        t.expect(fourth.mean() == q("12") && fourth.variance() == q("1536"), "E W^4 = 3 T^2, E W^8 = 105 T^4");
    });
    // The square of W(T) in two pieces is one integral over the square, with the kernel 1.
    t.with(WienerFunctional::wiener_integral(lengths({"1/3", "2"}), lengths({"1", "1"})), "wiener_integral gives a value", [&](const auto& w) {
        t.with(w.multiply(w), "multiply gives a value", [&](const auto& square) {
            t.with(chaos_kernel(square, 2), "chaos_kernel gives a value", [&](const auto& kernel) {
                t.expect(square.mean() == q("7/3") && kernel.values.size() == 4 &&
                             std::ranges::all_of(kernel.values, [](const auto& v) { return v.second == q("1"); }),
                         "W(T)^2 = T + I_2(1)");
            });
            t.expect(square.chaos_part(2) == w.wick_multiply(w), "the Wick square leaves the mean out");
        });
    });
}
auto operators(TestContext& t) -> void {
    const auto d = lengths({"1/2", "1/2"});
    t.with(WienerFunctional::wiener_integral(d, lengths({"1", "1"})), "wiener_integral gives a value", [&](const auto& w) {
        // The integral of W_1 dW over [0, 1], where the integrand anticipates: W_1^2 - 1.
        t.with(skorokhod_integral({w, w}), "skorokhod_integral gives a value", [&](const auto& s) {
            t.expect_that(s.monomials(), [&](const auto& value) { return is(value, {{{0, 0}, "-1"}, {{0, 2}, "1"}, {{1, 1}, "2"}, {{2, 0}, "1"}}); }, "Skorokhod");
        });
        // D W_1^2 = 2 W_1, and its square integrates to 4 W_1^2.
        t.with(w.multiply(w), "multiply gives a value", [&](const auto& square) {
            t.expect_that(malliavin_derivative(square), [&](const auto& value) { return value.front() == w.scale(q("2")); }, "the derivative of a square");
            t.expect(malliavin_bracket(square, square) == square.scale(q("4")), "its norm");
            t.expect(ornstein_uhlenbeck_operator(square).mean().is_zero() && ornstein_uhlenbeck_operator(square).chaos_part(2) == square.chaos_part(2).scale(q("-2")),
                     "the operator on chaos 2");
            // For F = W_1^2 - 1, <DF, -D L^-1 F> = 2 W_1^2, whose variance 8 is (E F^4 - 3 (Var F)^2) / 6 = (60 - 12) / 6.
            t.expect(stein_discrepancy(square.chaos_part(2)) == q("8"), "the distance to a normal law");
        });
        t.expect_that(stein_discrepancy(w), [&](const auto& value) { return value.is_zero(); }, "a normal functional");
    });
}
auto representation(TestContext& t) -> void {
    // W_T^3 = integral of (3 (W_t^2 - t) + 3 T) dW.
    t.with(polynomial({"5"}, {{{3}, "1"}}), "polynomial gives a value", [&](const auto& cube) {
        t.with(clark_ocone_integrand(cube), "clark_ocone_integrand gives a value", [&](const auto& u) {
            t.expect(u.size() == 1 && is(u.front().chaos(), {{{0}, "15"}, {{2}, "3"}}), "the integrand");
            t.expect(running_ito_integral(u) == cube, "and its integral");
        });
    });
    // W_1 (W_2 - W_1): the integrand is 0 before time 1 and W_1 after it.
    t.with(polynomial({"1", "1"}, {{{1, 1}, "1"}}), "polynomial gives a value", [&](const auto& pair) {
        t.with(clark_ocone_integrand(pair), "clark_ocone_integrand gives a value", [&](const auto& v) {
            t.expect(v.front().chaos().empty() && is(v.back().chaos(), {{{1, 0}, "1"}}), "two intervals");
            t.expect(running_ito_integral({v.back(), pair}) == std::unexpected(MathError::domain_error) || running_ito_integral({pair, pair}) == std::unexpected(MathError::domain_error),
                     "an integrand that anticipates");
        });
    });
}
auto noise(TestContext& t) -> void {
    const auto d = lengths({"1", "3"});
    const auto h = lengths({"1/2", "-1"});
    t.with(wick_exponential(d, h, 4), "wick_exponential gives a value", [&](const auto& e) {
        // S exp(W(g)) (h) = exp(<g, h>), here the sum to order 4 with <h, h> = 1/4 + 3.
        t.expect(s_transform(e, h) == q("1").add(q("13/4")).add(q("169/32")).add(q("2197/384")).add(q("28561/6144")), "S-transform");
    });
    // E (W_1^2 exp(h W_1 - h^2 / 2)) = 1 + h^2.
    t.expect(polynomial({"1"}, {{{2}, "1"}}).and_then([&](const auto& value) { return s_transform(value, lengths({"3"})); }) == q("10"), "a translated square");
}
auto refusals(TestContext& t) -> void {
    t.expect(!WienerFunctional::from_chaos({}, {}) && !WienerFunctional::from_chaos(lengths({"0"}), {}), "intervals");
    t.expect(WienerFunctional::from_chaos(lengths({"1"}), {{{41}, q("1")}}) == std::unexpected(MathError::not_implemented), "chaos 41");
    t.expect(WienerFunctional::from_chaos(lengths({"1", "1"}), {{{1}, q("1")}}) == std::unexpected(MathError::domain_error), "an index of the wrong size");
    t.with(zip_results(polynomial({"1"}, {{{1}, "1"}}), polynomial({"2"}, {{{1}, "1"}})), "polynomial gives a value", [&](const auto& made) {
        const auto& [a, b] = made;
        t.expect(!a.add(b) && !a.multiply(b) && !a.wick_multiply(b) && !a.inner_product(b) && !skorokhod_integral({a, a}), "other intervals");
        t.expect(!a.conditional_mean(2) && !multiple_wiener_integral(lengths({"1"}), {.order = 1, .values = {{{1}, q("1")}}}), "an interval that is not there");
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.malliavin")
        .test("expansion", expansion)
        .test("operators", operators)
        .test("representation", representation)
        .test("noise", noise)
        .test("refusals", refusals)
        .run();
}
