// Tests for nimblecas.extremal_combinatorics. Ramsey numbers after Greenwood and Gleason (1955).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.extremal_combinatorics;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.graph;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::extremal_combinatorics;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Sizes = std::vector<std::size_t>;
using Numbers = std::vector<std::uint64_t>;

auto big(std::int64_t x) -> BigInt { return BigInt::from_i64(x); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.extremal_combinatorics")
        .test("graphs",
              [](TestContext& t) {
                  t.expect_that(zip_results(turan_graph(5, 2), turan_graph(3, 1)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return turan_number(7, 2) == big(12) && turan_number(10, 3) == big(33) && turan_number(4, 9) == big(6) && first.edge_count() == 6 && second.edge_count() == 0 && !turan_graph(3, 0) && !turan_graph(3000, 2);
                  }, "Turan");
                  const auto r = [](Sizes s) { return ramsey_upper_bound(s).value_or(BigInt::from_i64(-987654321)); };
                  t.expect(r({3, 3}) == big(6) && r({3, 4}) == big(9) && r({5, 3}) == big(14) && r({4, 4}) == big(18) && r({3, 3, 3}) == big(17) && r({2, 7}) == big(7) && r({1, 9}) == big(1) && r({5}) == big(5) && r({3, 2, 3}) == big(6), "Ramsey");
                  t.expect(!ramsey_upper_bound({}) && !ramsey_upper_bound(Sizes{0, 3}) && !ramsey_upper_bound(Sizes{1000, 1000}), "refused");
              })
        .test("shadows",
              [](TestContext& t) {
                  // 28 = C(6, 3) + C(4, 2) + C(2, 1): C(6, 2) + C(4, 1) + 1.
                  t.expect_that(binomial_cascade(0, 3), [&](const auto& value) {
                      return binomial_cascade(28, 3) == Numbers{6, 4, 2} && least_shadow(28, 3) == big(20) && binomial_cascade(20, 3) == Numbers{6} && least_shadow(20, 3) == big(15) && value.empty();
                  }, "28 sets");
                  t.expect_that(shadow({{}}), [&](const auto& value) {
                      return compressed_family(5, 2) == Family{{0, 1}, {0, 2}, {1, 2}, {0, 3}, {1, 3}} && shadow({{2, 1}, {1, 3}}) == Family{{1}, {2}, {3}} && value.empty();
                  }, "first sets");
                  constexpr std::uint64_t kMost = std::numeric_limits<std::uint64_t>::max();
                  t.expect(binomial_cascade(kMost, 1) == Numbers{kMost} && binomial_cascade(kMost, 2) == Numbers{6074001000, 2746052115} && !binomial_cascade(1, 0) && !shadow({{1, 1}}) && !compressed_family(20001, 1), "limits");
              })
        .test("families",
              [](TestContext& t) {
                  const Family middle{{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
                  t.expect(is_antichain(middle) == true && lubell_sum(middle, 4) == BigRational::from_int(1) && is_antichain({{0}, {1, 0}}) == false && !lubell_sum({{4}}, 4), "antichain");
                  t.expect(is_intersecting({{0, 1}, {1, 2}, {0, 2}}) == true && is_intersecting(middle) == false && largest_intersecting(6, 3) == big(10) && largest_intersecting(5, 3) == big(10) && largest_intersecting(7, 3) == big(15) && !largest_intersecting(2, 3), "Erdos, Ko, Rado");
                  t.expect_that(zip_results(find_sunflower({{0, 1}, {0, 2}, {0, 3}}, 3), find_sunflower({{0, 1}, {1, 2}, {0, 2}}, 3)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first == Sunflower{.petals = {0, 1, 2}, .kernel = {0}} && second.has_value() == false && !find_sunflower({}, 1) && sunflower_bound(3, 3) == big(48);
                  }, "sunflowers");
              })
        .run();
}
