// Known answers for nimblecas.tableaux. Sources: OEIS A000085 (involutions) and A005118 (standard
// tableaux of staircase shape); Weyl's dimension formula for SU(3); the rest by hand from the
// definitions.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.tableaux;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::tableaux;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto is(const Result<BigInt>& got, std::string_view want) -> bool {
    return got && got->to_string() == want;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.tableaux")
        .test("hook lengths",
              [](TestContext& t) {
                  t.expect(hook_lengths({4, 2, 1}) ==
                               std::vector<std::vector<std::size_t>>{{6, 4, 2, 1}, {3, 1}, {1}}, "4 2 1");
                  t.expect(conjugate({4, 2, 1}) == Shape{3, 2, 1, 1}, "conjugate");
                  t.expect(is(count_standard({}), "1") && is(count_standard({2, 1}), "2") &&
                               is(count_standard({3, 2, 1}), "16") && is(count_standard({4, 3, 2, 1}), "768") &&
                               is(count_standard({5, 4, 3, 2, 1}), "292864") &&
                               is(count_standard({6, 5, 4, 3, 2, 1}), "1100742656"), "staircases");
                  t.expect(is(count_standard({10, 10}), "16796"), "two rows: a Catalan number");
                  t.expect(count_standard({1, 2}) == std::unexpected(MathError::domain_error) &&
                               count_standard({2, 0}) == std::unexpected(MathError::domain_error), "not a shape");
                  t.expect(count_standard({5001}) == std::unexpected(MathError::overflow), "limit");
              })
        .test("semistandard tableaux",
              [](TestContext& t) {
                  // Dimensions of representations of SU(3): 3, 6, 8, 10, 27.
                  t.expect(is(count_semistandard({1}, 3), "3") && is(count_semistandard({2}, 3), "6") &&
                               is(count_semistandard({2, 1}, 3), "8") && is(count_semistandard({3}, 3), "10") &&
                               is(count_semistandard({4, 2}, 3), "27"), "SU(3)");
                  t.expect(is(count_semistandard({1, 1, 1}, 2), "0"), "a column too long");
                  t.expect(is(kostka_number({4, 2}, {2, 2, 1, 1}), "4"), "K(42, 2211)");
                  t.expect(is(kostka_number({3, 2, 1}, {1, 1, 1, 1, 1, 1}), "16"), "K(321, 1^6)");
                  t.expect(is(kostka_number({2, 2}, {3, 1}), "0") && is(kostka_number({3, 1}, {0, 3, 1}), "1") &&
                               is(kostka_number({}, {}), "1"), "small ones");
                  t.expect(!kostka_number({2}, {1}) && !kostka_number({2}, {3}), "content of another size");
              })
        .test("involutions",
              [](TestContext& t) {
                  const std::vector<std::string> want{"1", "1", "2", "4", "10", "26", "76", "232", "764", "2620", "9496"};
                  for (std::size_t n = 0; n < want.size(); ++n) {
                      t.expect(is(count_involutions(n), want[n]), "A000085");
                  }
                  t.expect(!count_involutions(5001), "limit");
                  t.expect(involution_of({{1, 3}, {2}}) == std::vector<Entry>{2, 1, 3}, "(1 2)");
                  t.expect(!involution_of({{1, 1}}), "not standard");
              })
        .test("insertion",
              [](TestContext& t) {
                  const TableauPair pair = from_sequence({7, 2, 9, 5, 3});
                  t.expect(pair.insertion == Tableau{{2, 3}, {5, 9}, {7}}, "P");
                  t.expect(pair.recording == Tableau{{1, 3}, {2, 4}, {5}}, "Q");
                  t.expect(to_sequence(pair) == std::vector<Entry>{7, 2, 9, 5, 3}, "back");
                  t.with(insert({{1, 3, 5}, {2, 6}}, 4), "insert gives a value", [&](const auto& more) {
                      t.expect(more.tableau == Tableau{{1, 3, 4}, {2, 5}, {6}} && more.row == 2, "4 bumps 5 bumps 6");
                      t.with(extract(more.tableau, 2), "extract gives a value", [&](const auto& less) {
                          t.expect(less.tableau == Tableau{{1, 3, 5}, {2, 6}} && less.value == 4, "undone");
                      });
                  });
                  t.expect(!insert({{2, 1}}, 0) && !extract({{1, 2}, {3, 4}}, 0) && !extract({}, 0), "refused");
              })
        .test("two-line arrays",
              [](TestContext& t) {
                  // Lower line 2 3 1 2 under 1 1 2 3: 1 bumps 2, then 2 bumps 3.
                  const Biword columns{{1, 2}, {1, 3}, {2, 1}, {3, 2}};
                  t.with(correspondence(columns), "correspondence gives a value", [&](const auto& pair) {
                      t.expect(pair.insertion == Tableau{{1, 2}, {2, 3}} && pair.recording == Tableau{{1, 1}, {2, 3}}, "pair");
                      t.expect(inverse_correspondence(pair) == columns, "back");
                  });
                  t.expect(!correspondence({{2, 1}, {1, 1}}), "columns out of order");
                  t.expect(!inverse_correspondence({.insertion = {{1}}, .recording = {{1, 2}}}), "two shapes");
              })
        .test("jeu de taquin",
              [](TestContext& t) {
                  const SkewTableau skew{.inner = {1, 0}, .rows = {{2, 4}, {1, 3}}};
                  t.expect(slide(skew, 0) == SkewTableau{.inner = {0, 0}, .rows = {{1, 2, 4}, {3}}}, "one slide");
                  t.expect(rectify(skew) == Tableau{{1, 2, 4}, {3}}, "rectified");
                  t.expect(!slide(skew, 1) && !slide(skew, 2), "no inner cell there");
                  t.expect(!rectify({.inner = {1, 0}, .rows = {{3}, {1, 2}}}), "a column does not increase");
                  constexpr std::size_t kHuge = std::numeric_limits<std::size_t>::max();
                  const SkewTableau far{.inner = {kHuge, 0}, .rows = {{}, {7}}};
                  t.expect(is_semistandard_skew(far) && rectify(far) == std::unexpected(MathError::overflow), "too many inner cells");
                  t.expect(slide(far, 0) == SkewTableau{.inner = {kHuge - 1, 0}, .rows = {{}, {7}}}, "one of them");
                  t.expect(evacuation({{1, 3}, {2}}, 3) == Tableau{{1, 2}, {3}}, "evacuation");
                  t.expect(!evacuation({{1, 4}}, 3), "an entry too large");
                  constexpr Entry kTop = std::numeric_limits<Entry>::max();
                  t.expect(evacuation({{kTop}}, kTop) == Tableau{{1}}, "the largest entry there is");
              })
        .test("subsequences",
              [](TestContext& t) {
                  const std::vector<Entry> pi{3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5};
                  t.expect_eq(longest_increasing(pi).size(), 4U, "strictly");
                  t.expect_eq(longest_nondecreasing(pi).size(), 5U, "1 1 2 3 5");
                  t.expect(longest_increasing({}).empty(), "empty");
              })
        .test("lists and random tableaux",
              [](TestContext& t) {
                  t.expect(standard_tableaux({2, 2}) ==
                               std::vector<Tableau>{{{1, 2}, {3, 4}}, {{1, 3}, {2, 4}}}, "2 2");
                  t.expect(standard_tableaux({}) == std::vector<Tableau>{{}}, "the empty one");
                  t.expect(standard_tableaux({6, 5, 4, 3, 2, 1}) == std::unexpected(MathError::overflow), "too many");
                  // 8000 draws of the 16 tableaux of shape 3 2 1: each about 500 times, sigma 22.
                  std::map<Tableau, int> seen;
                  for (std::uint64_t seed = 0; seed < 8000; ++seed) {
                      t.with(random_standard({3, 2, 1}, seed), "random_standard gives a value", [&](const auto& value) {
                          ++seen[value];
                      });
                  }
                  t.expect(seen.size() == 16 && std::ranges::all_of(seen | std::views::values, [](int n) {
                               return std::abs(n - 500) < 110;
                           }), "uniform within five sigma");
              })
        .run();
}
