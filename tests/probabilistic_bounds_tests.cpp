// Tests for nimblecas.probabilistic_bounds. The values follow by hand from the formulas; the exact probabilities by counting.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.probabilistic_bounds;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto big(std::uint64_t n) -> BigInt { return BigInt::from_u64(n); }
// The value, not below it when it is an upper bound.
auto just_above(const Result<double>& r, double want) -> bool {
    return r.transform([&](double v) { return v >= want * (1.0 - 1e-15) && v <= want * (1.0 + 1e-12); }).value_or(false);
}
auto near(const Result<double>& r, double want, double tolerance = 1e-12) -> bool {
    return r.transform([&](double v) { return std::abs(v - want) <= tolerance * (1.0 + std::abs(want)); }).value_or(false);
}
auto refused(const auto& r, MathError why = MathError::domain_error) -> bool { return r == std::unexpected(why); }

auto alteration(TestContext& t) -> void {
    t.expect(ramsey_alteration({3, 3, 3, q(1, 2)}) == q(11, 4), "3 vertices less one triangle of each colour");
    const auto four = ramsey_alteration_bound({4, 4, 100});
    t.expect_that(four, [&](const auto& got) { return got.vertices >= 6 && got.vertices < 18 && ramsey_alteration(got.choice).value_or(BigRational::from_int(-987654321)) > q(static_cast<std::int64_t>(got.vertices) - 1); }, "R(4, 4) = 18");
    t.expect(refused(ramsey_alteration({1, 3, 3, q(1, 2)})) && refused(ramsey_alteration({3, 3, 3, q(3, 2)})) && refused(ramsey_alteration_bound({3, 3, 0})), "refused");
    t.expect(caro_wei_bound(std::vector<std::size_t>{2, 2, 2, 2, 2}) == q(5, 3) && caro_wei_bound(std::vector<std::size_t>{0, 1, 3}) == q(7, 4) && caro_wei_bound({}).is_zero(), "Caro and Wei");
    t.expect(near(hypergraph_independent_bound({10, 10, 2}), 2.5) && near(hypergraph_independent_bound({10, 2, 3}), 8.0) && refused(hypergraph_independent_bound({10, 2, 1})), "n^2 / (4 m) for a graph");
    t.expect(just_above(dominating_set_bound({10, 9}), 10.0 * (1.0 - 9.0 / std::pow(10.0, 10.0 / 9.0))) && dominating_set_bound({10, 0}) == 10.0, "dominating sets");
    // 2 E / n = (1 - 1/n)(1 - 2/n) n^2 p^3 / 3 for triangles; the independent sets add less than 1e-9.
    t.expect(near(girth_chromatic_failure({100'000, 3, 3, 5e-4}), 1.25 / 3.0 * (1 - 1e-5) * (1 - 2e-5), 1e-9), "no triangle and more than 3 colours");
    t.expect(girth_chromatic_failure({100, 3, 3, 0.1}) == 1.0 && refused(girth_chromatic_failure({100, 2, 3, 0.1})), "too few vertices");
}

auto avoidance(TestContext& t) -> void {
    const ProductEvents path{{q(1, 2), q(1, 2), q(1, 2)}, {{{0, 1}}, {{1, 2}}}};
    const auto s = event_sums(path);
    t.expect(s && s->mean == q(1, 2) && s->pairs == q(1, 8) && s->largest == q(1, 4) && s->neighbours == q(1, 4) && s->none_if_free == q(9, 16), "two events that share a variable");
    t.expect(exact_avoidance(path) == q(5, 8), "neither of them");
    const auto j = janson_bounds(path);
    t.expect(j && j->lower == q(9, 16) && just_above(j->upper, 9.0 / 16.0 * std::exp(1.0 / 6.0)), "Janson");
    t.expect(just_above(janson_tail({10.0, 5.0, 10.0}), std::exp(-5.0)) && near(janson_tail({10.0, 0.0, 5.0}), std::exp(-10.0 * (0.5 * std::log(0.5) + 0.5))) && refused(janson_tail({1.0, 0.0, 2.0})), "its tail");
    t.expect(just_above(suen_avoidance(path), std::exp(-0.5 + 0.125 * std::exp(0.5))) && just_above(suen_avoidance(DependencySums{12.0, 6.0, 1.0}), std::exp(-2.0)), "Suen, both forms");
    // x0 and not x1; x1 and not x2: they exclude each other.
    const ProductEvents mixed{{q(1, 2), q(1, 3), q(1, 4)}, {{{0}, {1}}, {{1}, {2}}}};
    t.expect_that(event_sums(mixed), [&](const auto& value) {
        return exact_avoidance(mixed) == q(1).subtract(q(1, 3)).subtract(q(1, 4)) && value.pairs.is_zero() && refused(janson_bounds(mixed));
    }, "absent variables");
    t.expect(refused(event_sums({{q(1, 2)}, {{{1}}}})) && refused(event_sums({{q(1, 2)}, {{{0}, {0}}}})) && refused(event_sums({{q(3, 2)}, {}})), "no such events");
    ProductEvents wide{std::vector(17, q(1, 2)), {{}}};
    for (std::size_t i = 0; i < 17; ++i) {
        wide.events.front().present.push_back(i);
    }
    t.expect(refused(exact_avoidance(wide), MathError::not_implemented), "too many variables");
    t.expect(exact_avoidance({{}, {}}) == q(1) && exact_avoidance({{}, {{}}}) == q(0), "no event, and one that always happens");
}

auto entropy(TestContext& t) -> void {
    const std::vector<std::vector<std::size_t>> faces{{0, 1}, {1, 2}, {0, 2}};
    const auto cube = shearer_bound({3, faces, {big(4), big(4), big(4)}});
    t.expect_that(shearer_bound({3, faces, {big(3), big(3), big(3)}}), [&](const auto& value) {
        return cube && cube->cover == 2 && cube->size == big(8) && value.size == big(5);
    }, "Shearer: 8, and 27^(1/2)");
    t.expect(refused(shearer_bound({4, faces, {big(4), big(4), big(4)}})) && refused(shearer_bound({3, faces, {big(4)}})), "an element that no set holds");
    t.expect(just_above(bregman_bound(std::vector<std::size_t>{3, 3, 3}), 6.0) && bregman_bound(std::vector<std::size_t>{3, 0}) == 0.0 && bregman_bound({}) == 1.0, "Bregman is sharp for the matrix of ones");
    t.expect(just_above(independent_sets_log2_bound({4, 2}), std::log2(7.0)) && refused(independent_sets_log2_bound({4, 0})), "the square has 7 independent sets");
    t.expect(just_above(small_subsets_log2_bound({4, 2}), 4.0) && small_subsets_log2_bound({9, 0}) == 0.0 && refused(small_subsets_log2_bound({4, 3})), "small subsets");
    t.expect(just_above(relative_entropy_tail({1, 0.5, 1.0}), 0.5) && just_above(relative_entropy_tail({3, 0.5, 0.0}), 0.125) && refused(relative_entropy_tail({3, 1.0, 0.5})), "relative entropy");
    const auto z = self_bounding_tails({1.0, 1.0});
    t.expect(z && just_above(z->upper, std::numbers::e / 4.0) && just_above(z->lower, std::exp(-1.0)), "a self-bounding function");
    t.expect(just_above(gaussian_lipschitz_tail({2.0, 4.0}), std::exp(-2.0)) && efron_stein_variance(std::vector{q(1), q(2)}) == q(5, 4) && refused(efron_stein_variance(std::vector{q(-1)})), "Gaussian tails and variances");
    const auto x = talagrand_tails({16.0, 1.0, 1.0, 16.0});
    t.expect(x && just_above(x->lower, 2.0 * std::exp(-4.0)) && just_above(x->upper, 2.0 * std::exp(-2.0)), "Talagrand");
}

auto martingales(TestContext& t) -> void {
    t.expect(just_above(freedman_bound({1.0, 1.0, 1.0}), std::numbers::e / 4.0) && near(freedman_bound({1.0, 1.0, 1e-9}), std::exp(-0.5), 1e-8), "Freedman, and its Gaussian limit");
    t.expect(doob_maximal_bound({q(2), q(2), 2}) == q(1, 2) && doob_maximal_bound({q(9), q(1), 1}) == q(1) && refused(doob_maximal_bound({q(1), q(0), 1})), "Doob");
    t.expect(just_above(chromatic_number_tail({9, 8.0}), 2.0 * std::exp(-4.0)) && refused(chromatic_number_tail({1, 1.0})), "the chromatic number");
    const auto tiny = [](double v) { return v > 0.0 && v < 1e-300; };
    t.expect_that(gaussian_lipschitz_tail({1.0, 1e9}), tiny, "never 0");
    t.expect_that(gaussian_lipschitz_tail({1e-200, 1.0}), tiny, "an exponent below the range of double");
    t.expect_that(freedman_bound({1e200, 1e-200, 1.0}), [](double v) { return v > 0.0; }, "Freedman, never 0");
    // Below 1e-308 a double has fewer digits, and the nearest one to this bound is too small.
    t.expect_that(gaussian_lipschitz_tail({2.2845720136377796, 87.01395544478814}), [](double v) { return v > 9.80355509668235e-316 && v < 9.8036e-316; }, "still an upper bound");
    t.expect(refused(freedman_bound({std::nan(""), 1.0, 1.0})), "no numbers");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.probabilistic_bounds").test("alteration", alteration).test("avoidance", avoidance).test("entropy", entropy).test("martingales", martingales).run();
}
