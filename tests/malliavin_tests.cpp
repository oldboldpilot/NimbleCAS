// Tests for nimblecas.malliavin. The expected values are worked by hand from the definitions; they are the first
// examples of Nualart, "The Malliavin Calculus and Related Topics", chapter 1.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.malliavin;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto q(std::string_view text) -> BigRational { return BigRational::from_string(text).value(); }
auto lengths(std::initializer_list<std::string_view> texts) -> std::vector<BigRational> {
    std::vector<BigRational> out;
    std::ranges::transform(texts, std::back_inserter(out), q);
    return out;
}
auto polynomial(std::initializer_list<std::string_view> d, const std::map<ChaosIndex, std::string_view>& terms) -> WienerFunctional {
    ChaosTerms monomials;
    std::ranges::for_each(terms, [&](const auto& t) { monomials.emplace(t.first, q(t.second)); });
    return WienerFunctional::from_monomials(lengths(d), monomials).value();
}
auto is(const ChaosTerms& got, const std::map<ChaosIndex, std::string_view>& want) -> bool {
    return std::ranges::equal(got, want, [](const auto& a, const auto& b) { return a.first == b.first && a.second == q(b.second); });
}

auto expansion(TestContext& t) -> void {
    const auto fourth = polynomial({"2"}, {{{4}, "1"}});
    t.expect(is(fourth.chaos(), {{{0}, "12"}, {{2}, "12"}, {{4}, "1"}}), "W^4 = H_4 + 6 T H_2 + 3 T^2 for T = 2");
    t.expect(is(fourth.monomials().value(), {{{4}, "1"}}), "and back");
    const auto second = polynomial({"2"}, {{{2}, "1"}});
    t.expect(second.multiply(second) == fourth, "the product of W^2 with itself");
    t.expect(fourth.mean() == q("12") && fourth.variance() == q("1536"), "E W^4 = 3 T^2, E W^8 = 105 T^4");
    // The square of W(T) in two pieces is one integral over the square, with the kernel 1.
    const auto w = WienerFunctional::wiener_integral(lengths({"1/3", "2"}), lengths({"1", "1"})).value();
    const auto square = w.multiply(w).value();
    const auto kernel = chaos_kernel(square, 2).value();
    t.expect(square.mean() == q("7/3") && kernel.values.size() == 4 &&
                 std::ranges::all_of(kernel.values, [](const auto& v) { return v.second == q("1"); }),
             "W(T)^2 = T + I_2(1)");
    t.expect(square.chaos_part(2) == w.wick_multiply(w).value(), "the Wick square leaves the mean out");
}
auto operators(TestContext& t) -> void {
    const auto d = lengths({"1/2", "1/2"});
    const auto w = WienerFunctional::wiener_integral(d, lengths({"1", "1"})).value();
    // The integral of W_1 dW over [0, 1], where the integrand anticipates: W_1^2 - 1.
    const auto s = skorokhod_integral({w, w}).value();
    t.expect(is(s.monomials().value(), {{{0, 0}, "-1"}, {{0, 2}, "1"}, {{1, 1}, "2"}, {{2, 0}, "1"}}), "Skorokhod");
    // D W_1^2 = 2 W_1, and its square integrates to 4 W_1^2.
    const auto square = w.multiply(w).value();
    t.expect(malliavin_derivative(square).value().front() == w.scale(q("2")), "the derivative of a square");
    t.expect(malliavin_bracket(square, square).value() == square.scale(q("4")), "its norm");
    t.expect(ornstein_uhlenbeck_operator(square).mean().is_zero() && ornstein_uhlenbeck_operator(square).chaos_part(2) == square.chaos_part(2).scale(q("-2")),
             "the operator on chaos 2");
    // For F = W_1^2 - 1, <DF, -D L^-1 F> = 2 W_1^2, whose variance 8 is (E F^4 - 3 (Var F)^2) / 6 = (60 - 12) / 6.
    t.expect(stein_discrepancy(square.chaos_part(2)).value() == q("8"), "the distance to a normal law");
    t.expect(stein_discrepancy(w).value().is_zero(), "a normal functional");
}
auto representation(TestContext& t) -> void {
    // W_T^3 = integral of (3 (W_t^2 - t) + 3 T) dW.
    const auto cube = polynomial({"5"}, {{{3}, "1"}});
    const auto u = clark_ocone_integrand(cube).value();
    t.expect(u.size() == 1 && is(u.front().chaos(), {{{0}, "15"}, {{2}, "3"}}), "the integrand");
    t.expect(running_ito_integral(u).value() == cube, "and its integral");
    // W_1 (W_2 - W_1): the integrand is 0 before time 1 and W_1 after it.
    const auto pair = polynomial({"1", "1"}, {{{1, 1}, "1"}});
    const auto v = clark_ocone_integrand(pair).value();
    t.expect(v.front().chaos().empty() && is(v.back().chaos(), {{{1, 0}, "1"}}), "two intervals");
    t.expect(running_ito_integral({v.back(), pair}) == std::unexpected(MathError::domain_error) || running_ito_integral({pair, pair}) == std::unexpected(MathError::domain_error),
             "an integrand that anticipates");
}
auto noise(TestContext& t) -> void {
    const auto d = lengths({"1", "3"});
    const auto h = lengths({"1/2", "-1"});
    const auto e = wick_exponential(d, h, 4).value();
    // S exp(W(g)) (h) = exp(<g, h>), here the sum to order 4 with <h, h> = 1/4 + 3.
    t.expect(s_transform(e, h).value() == q("1").add(q("13/4")).add(q("169/32")).add(q("2197/384")).add(q("28561/6144")), "S-transform");
    // E (W_1^2 exp(h W_1 - h^2 / 2)) = 1 + h^2.
    t.expect(s_transform(polynomial({"1"}, {{{2}, "1"}}), lengths({"3"})).value() == q("10"), "a translated square");
}
auto refusals(TestContext& t) -> void {
    t.expect(!WienerFunctional::from_chaos({}, {}) && !WienerFunctional::from_chaos(lengths({"0"}), {}), "intervals");
    t.expect(WienerFunctional::from_chaos(lengths({"1"}), {{{41}, q("1")}}) == std::unexpected(MathError::not_implemented), "chaos 41");
    t.expect(WienerFunctional::from_chaos(lengths({"1", "1"}), {{{1}, q("1")}}) == std::unexpected(MathError::domain_error), "an index of the wrong size");
    const auto a = polynomial({"1"}, {{{1}, "1"}});
    const auto b = polynomial({"2"}, {{{1}, "1"}});
    t.expect(!a.add(b) && !a.multiply(b) && !a.wick_multiply(b) && !a.inner_product(b) && !skorokhod_integral({a, a}), "other intervals");
    t.expect(!a.conditional_mean(2) && !multiple_wiener_integral(lengths({"1"}), {.order = 1, .values = {{{1}, q("1")}}}), "an interval that is not there");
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
