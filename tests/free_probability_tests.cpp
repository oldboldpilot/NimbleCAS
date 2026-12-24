// Tests for nimblecas.free_probability. Expected values: Nica and Speicher, "Lectures on the Combinatorics of Free
// Probability" (Catalan numbers for the semicircle, k_4 = m_4 - 4 m_3 m_1 - 2 m_2^2 + 10 m_2 m_1^2 - 5 m_1^4), the arcsine
// law as the free sum of two coins, and counts worked by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigpowerseries;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.free_probability;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto n(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto list(std::initializer_list<std::int64_t> values) -> MomentList {
    MomentList out;
    std::ranges::transform(values, std::back_inserter(out), n);
    return out;
}

auto partitions(TestContext& t) -> void {
    t.with(noncrossing_partitions(4), "noncrossing_partitions gives a value", [&](const auto& four) {
        t.expect(four.size() == 14 && std::ranges::find(four, SetPartition{{0, 2}, {1, 3}}) == four.end(), "14 of the 15 partitions of 4 points");
    });
    t.expect_that(zip_results(noncrossing_partitions(0), noncrossing_partitions(8)), [&](const auto& made) {
        const auto& [first, second] = made;
        return first.size() == 1 && second.size() == 1430;
    }, "Catalan");
    t.expect(kreweras_complement({{0, 1, 2}}) == SetPartition{{0}, {1}, {2}} && kreweras_complement({{0}, {1}, {2}}) == SetPartition{{0, 1, 2}}, "the extremes");
    t.expect(kreweras_complement({{0, 3}, {1, 2}}) == SetPartition{{0, 2}, {1}, {3}}, "a complement");
    t.expect(kreweras_complement({{0, 2}, {1, 3}}) == std::unexpected(MathError::domain_error) && !kreweras_complement({{0, 2}}) && !kreweras_complement({{1, 0}}), "no noncrossing partition");
}
auto cumulants(TestContext& t) -> void {
    t.expect(semicircle_moments(n(0), n(1), 10) == list({0, 1, 0, 2, 0, 5, 0, 14, 0, 42}), "the semicircle has the numbers of Catalan");
    t.expect(free_poisson_moments(n(1), n(1), 6) == list({1, 2, 5, 14, 42, 132}), "the free Poisson law of rate 1");
    t.with(free_cumulants(list({2, 7, 31, 160})), "free_cumulants gives a value", [&](const auto& k) {
        t.expect(k == list({2, 3, 5, 160 - 4 * 31 * 2 - 2 * 49 + 10 * 7 * 4 - 5 * 16}), "the first four cumulants");
    });
    t.expect(free_cumulants(list({0, 1, 0, 1, 0, 1})) == list({0, 1, 0, -1, 0, 2}), "the coin");
    t.expect_that(r_transform(list({0, 1, 0, 2})), [&](const auto& value) { return value.coefficients().size() == 4; }, "R");
}
auto convolutions(TestContext& t) -> void {
    const auto coin = list({0, 1, 0, 1, 0, 1, 0, 1});
    t.expect(free_additive_convolution(coin, coin) == list({0, 2, 0, 6, 0, 20, 0, 70}), "two free coins: the arcsine law, C(2 n, n)");
    t.expect(free_multiplicative_convolution(coin, coin) == list({0, 0, 0, 0, 0, 0, 0, 0}),
             "the product of two free coins is a unitary of Haar");
    // Projections of trace 1/2: p q p has the moments 1/4, 1/8 + ..: m_2 = t(a^2) t(b)^2 + t(a)^2 t(b^2) - t(a)^2 t(b)^2 = 3/16.
    t.with(n(1).divide(n(2)), "divide gives a value", [&](const auto& value) {
        const MomentList half(4, value);
        t.with(free_multiplicative_convolution(half, half), "free_multiplicative_convolution gives a value", [&](const auto& product) {
            t.expect(product.at(0) == n(1).divide(n(4)) && product.at(1) == n(3).divide(n(16)), "two projections");
        });
    });
    t.expect(free_convolution_power(coin, n(2)) == free_additive_convolution(coin, coin), "a power");
    t.expect(free_s_transform(coin) == std::unexpected(MathError::undefined_value), "S needs a mean");
    // S of the free Poisson law of rate 1 is 1 / (1 + z).
    t.expect(free_s_transform(list({1, 2, 5, 14})) == list({1, -1, 1, -1}), "S of the free Poisson law");
    t.expect(free_cumulants(MomentList{}) == std::unexpected(MathError::domain_error) && free_cumulants(MomentList(65, n(1))) == std::unexpected(MathError::not_implemented), "sizes");
}
auto ito(TestContext& t) -> void {
    // d(S^4) = .. dS .. + (3 S^2 + 2 t(S) S + t(S^2)) dt.
    t.with(free_ito_formula(BigRationalPoly::monomial(n(1), 4), list({0, 5})), "free_ito_formula gives a value", [&](const auto& f) {
        t.expect(f.drift.is_equal(BigRationalPoly::from_coeffs(list({5, 0, 3}))) && f.noise.size() == 4 && f.noise.at({1, 2}) == n(1), "the fourth power");
    });
    t.expect(free_ito_formula(BigRationalPoly::monomial(n(1), 4), list({0})) == std::unexpected(MathError::domain_error), "too few moments");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.free_probability").test("partitions", partitions).test("cumulants", cumulants).test("convolutions", convolutions).test("ito", ito).run();
}
