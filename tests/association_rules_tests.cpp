// Tests for nimblecas.association_rules, with the four baskets of Agrawal and Srikant, "Fast Algorithms for
// Mining Association Rules" (1994), and least count 2.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.association_rules;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::association;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto q(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }

}  // namespace

auto main() -> int {
    const std::vector<Items> baskets{{1, 3, 4}, {2, 3, 5}, {5, 1, 2, 3, 2}, {2, 5}};
    return TestSuite("nimblecas.association_rules")
        .test("sets",
              [&](TestContext& t) {
                  const std::vector<ItemSet> all{{{1}, 2}, {{2}, 3}, {{3}, 3}, {{5}, 3}, {{1, 3}, 2}, {{2, 3}, 2}, {{2, 5}, 3}, {{3, 5}, 2}, {{2, 3, 5}, 2}};
                  t.expect_that(zip_results(frequent_sets(baskets, 5), frequent_sets({}, 1)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return frequent_sets(baskets, 2) == all && first.empty() && !frequent_sets(baskets, 0) && second.empty();
                  }, "frequent");
                  t.expect(closed_sets(baskets, 2) == std::vector<ItemSet>{{{3}, 3}, {{1, 3}, 2}, {{2, 5}, 3}, {{2, 3, 5}, 2}} && maximal_sets(baskets, 2) == std::vector<ItemSet>{{{1, 3}, 2}, {{2, 3, 5}, 2}}, "closed and maximal");
                  Items long_one(18);
                  std::ranges::iota(long_one, std::uint64_t{1});
                  t.expect_that(frequent_sets(std::vector<Items>{long_one}, 1), [&](const auto& value) { return value.size() == (1U << 18) - 1; }, "all of 18");
                  long_one.push_back(0);
                  t.expect(frequent_sets(std::vector<Items>{long_one}, 1) == std::unexpected(MathError::overflow), "too many");
              })
        .test("rules",
              [&](TestContext& t) {
                  t.with(association_rules(baskets, 2, q(1, 1)), "association_rules gives a value", [&](const auto& sure) {
                      t.expect(sure.size() == 5 && sure[0] == Rule{.premise = {1}, .conclusion = {3}, .count = 2, .premise_count = 2, .conclusion_count = 3} && sure[1].premise == Items{2} && sure[2].premise == Items{5} && sure[3].premise == Items{2, 3} && sure[4].premise == Items{3, 5}, "always");
                      t.expect_that(association_rules(baskets, 2, q(2, 3)), [&](const auto& value) {
                          return sure[0].lift(4) == q(4, 3) && sure[0].confidence() == q(1, 1) && value.size() == 14 && !Rule{}.confidence() && !Rule{}.lift(3);
                      }, "measures");
                  });
              })
        .run();
}
