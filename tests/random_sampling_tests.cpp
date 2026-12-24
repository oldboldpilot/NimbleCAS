// Tests for nimblecas.random_sampling: every outcome of small cases is counted and compared with its
// exact chance. The seeds are fixed, so the counts are always the same.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.random_sampling;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::sampling;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// Whether each of `kinds` outcomes comes, equally often: the statistic of Pearson is near its mean.
auto even(std::size_t kinds, auto draw) -> bool {
    std::map<Indices, std::size_t> seen;
    const std::size_t rounds = 400 * kinds;
    for (std::size_t i = 0; i < rounds; ++i) {
        ++seen[draw()];
    }
    double statistic = 0;
    for (const auto& [outcome, count] : seen) {
        statistic += (static_cast<double>(count) - 400) * (static_cast<double>(count) - 400) / 400;
    }
    const auto degrees = static_cast<double>(kinds - 1);
    return seen.size() == kinds && std::abs(statistic - degrees) < 4 * std::sqrt(2 * degrees);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.random_sampling")
        .test("orders",
              [](TestContext& t) {
                  Rng rng = Rng::seeded(1);
                  t.expect(even(24, [&] { return random_permutation(rng, 4).value_or(Indices{}); }), "24 permutations");
                  t.expect(even(24, [&] { return random_cycle(rng, 5).value_or(Indices{}); }), "24 cycles of 5");
                  t.expect(even(44, [&] { return random_derangement(rng, 5).value_or(Indices{}); }), "44 derangements of 5");
                  t.expect(even(6, [&] {
                               std::vector<std::string> words{"a", "bb", "ccc"};
                               shuffle_in_place(words, rng);
                               return words | std::views::transform(&std::string::size) | std::ranges::to<Indices>();
                           }), "words");
                  t.expect(random_permutation(rng, 0) == Indices{} && random_derangement(rng, 0) == Indices{} && random_cycle(rng, 1) == Indices{0} && !random_derangement(rng, 1), "small ones");
              })
        .test("samples",
              [](TestContext& t) {
                  Rng rng = Rng::seeded(2);
                  t.expect(even(20, [&] { return selection_sample(rng, 6, 3).value_or(Indices{}); }) && even(20, [&] { return floyd_sample(rng, 6, 3).value_or(Indices{}); }), "20 sets");
                  std::uint64_t seed = 0;
                  t.expect(even(15, [&] {
                               return Reservoir<std::size_t>::make(2, Rng::seeded(++seed)).transform([](auto reservoir) {
                                   std::ranges::for_each(std::views::iota(std::size_t{0}, std::size_t{6}), [&](std::size_t i) { reservoir.offer(i); });
                                   auto pair = reservoir.sample();
                                   std::ranges::sort(pair);
                                   return pair;
                               }).value_or(Indices{});
                           }), "15 pairs");
                  t.expect_that(floyd_sample(rng, std::numeric_limits<std::size_t>::max(), 1000), [&](const auto& value) {
                      return value.size() == 1000;
                  }, "a thousand of 2^64 - 1");
              })
        .test("weights",
              [](TestContext& t) {
                  // Weights 1, 2, 3: first i with chance w/6, then j with w/(6 - w(i)).
                  std::map<Indices, double> counts;
                  for (std::uint64_t seed = 0; seed < 60000; ++seed) {
                      t.with(WeightedReservoir<std::size_t>::make(2, Rng::seeded(seed)), "make gives a value", [&](auto reservoir) {
                          for (std::size_t i = 0; i < 4; ++i) {
                              t.expect(reservoir.offer(i, static_cast<double>(i)).has_value(), "offer");
                          }
                          counts[reservoir.sample()] += 1.0 / 60000;
                      });
                  }
                  double worst = 0;
                  for (const auto& [pair, share] : counts) {
                      const auto i = static_cast<double>(pair.at(0));
                      const auto j = static_cast<double>(pair.at(1));
                      worst = std::max(worst, std::abs(share - i / 6 * j / (6 - i)));
                  }
                  t.expect(counts.size() == 6 && worst < 0.007, "pairs in their order");
                  t.with(AliasTable::make(std::vector<double>{1, 0, 2, 5}), "make gives a value", [&](const auto& table) {
                      Rng rng = Rng::seeded(3);
                      std::array<double, 4> drawn{};
                      for (int i = 0; i < 80000; ++i) {
                          drawn.at(table.draw(rng)) += 1.0 / 80000;
                      }
                      t.expect(std::abs(drawn[0] - 0.125) < 0.005 && drawn[1] == 0 && std::abs(drawn[2] - 0.25) < 0.006 && std::abs(drawn[3] - 0.625) < 0.007, "aliases");
                  });
              })
        .test("limits",
              [](TestContext& t) {
                  constexpr std::size_t kHuge = std::numeric_limits<std::size_t>::max();
                  const auto domain = std::unexpected(MathError::domain_error);
                  const auto over = std::unexpected(MathError::overflow);
                  Rng rng = Rng::seeded(4);
                  t.expect(uniform_below(rng, 0) == domain && uniform_below(rng, 1) == 0U, "bound");
                  t.expect(random_permutation(rng, kHuge) == over && random_cycle(rng, kHuge) == over && random_derangement(rng, kHuge) == over, "orders");
                  t.expect(selection_sample(rng, 2, 3) == domain && floyd_sample(rng, 2, 3) == domain && (sizeof(std::size_t) == 4 || selection_sample(rng, kHuge, 1) == over) && floyd_sample(rng, kHuge, kHuge) == over, "samples");
                  t.expect(!Reservoir<int>::make(0, rng) && !WeightedReservoir<int>::make(kHuge, rng), "reservoirs");
                  t.expect(!AliasTable::make({}) && !AliasTable::make(std::vector<double>{0}) && !AliasTable::make(std::vector<double>{1, -1, 3}) &&
                               !AliasTable::make(std::vector<double>{1e308, 1e308}), "weights");
              })
        .run();
}
