// Known answers for nimblecas.combinatorial_generation. Sources: OEIS A000041 (partitions), A000110
// (set partitions), A000108 (trees), A000081 (rooted trees), A000055 (free trees), A000031 and
// A001037 (binary necklaces and Lyndon words), A014552 (Langford pairings, up to reversal), and
// short lists written out by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.combinatorial_generation;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::generation;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Tuples = std::vector<Tuple>;

auto listed(const auto& sequence) {
    if constexpr (requires { sequence.has_value(); }) {
        using List = decltype(listed(*sequence));
        return sequence.transform([](const auto& objects) { return listed(objects); }).value_or(List{});
    } else {
        std::vector<std::ranges::range_value_t<decltype(sequence)>> all;
        for (const auto& object : sequence) {
            all.push_back(object);
        }
        return all;
    }
}
// The numbers of objects for n = first, first + 1, ...
auto counts(auto generate, std::size_t first, std::size_t terms) -> Tuple {
    Tuple out;
    for (std::size_t n = first; n < first + terms; ++n) {
        out.push_back(generate(n).transform([](const auto& objects) { return static_cast<std::size_t>(std::ranges::distance(objects)); }).value_or(std::numeric_limits<std::size_t>::max()));
    }
    return out;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.combinatorial_generation")
        .test("tuples",
              [](TestContext& t) {
                  t.expect(listed(tuples({2, 3})) == Tuples{{0, 0}, {0, 1}, {0, 2}, {1, 0}, {1, 1}, {1, 2}}, "lexicographic");
                  t.expect(listed(gray_tuples({2, 3})) == Tuples{{0, 0}, {0, 1}, {0, 2}, {1, 2}, {1, 1}, {1, 0}}, "reflected");
                  t.expect(listed(gray_tuples({1, 2, 1})) == Tuples{{0, 0, 0}, {0, 1, 0}}, "radix 1");
                  t.expect(listed(tuples({})) == Tuples{{}} && listed(tuples({2, 0})).empty(), "empty");
                  t.expect(gray_code(5) == 7 && gray_rank(7) == 5, "binary");
                  t.expect_that(balanced_gray_code(4), [&](const auto& value) { return !balanced_gray_code(0) && value.size() == 16; }, "balanced");
              })
        .test("works with views",
              [](TestContext& t) {
                  t.with(permutations_of(4), "permutations_of gives a value", [&](const auto& value) {
                      const auto even = value | std::views::filter([](const Tuple& p) { return p.front() == 3; }) |
                                        std::views::take(2) | std::ranges::to<Tuples>();
                      t.expect(even == Tuples{{3, 0, 1, 2}, {3, 0, 2, 1}}, "filter and take");
                  });
                  // Far too many to visit: the sequence is lazy.
                  t.expect((*tuples(Tuple(1000, 9)).begin()).size() == 1000, "lazy");
              })
        .test("de Bruijn",
              [](TestContext& t) {
                  t.expect(de_bruijn_sequence(2, 4) == Tuple{0, 0, 0, 0, 1, 0, 0, 1, 1, 0, 1, 0, 1, 1, 1, 1}, "16 bits");
                  t.expect(de_bruijn_sequence(2, 40) == std::unexpected(MathError::overflow) && !de_bruijn_sequence(0, 1), "refused");
              })
        .test("permutations",
              [](TestContext& t) {
                  t.expect(listed(plain_changes(3)) == Tuples{{0, 1, 2}, {0, 2, 1}, {2, 0, 1}, {2, 1, 0}, {1, 2, 0}, {1, 0, 2}}, "bells");
                  t.expect(listed(heap_permutations(3)) == Tuples{{0, 1, 2}, {1, 0, 2}, {2, 0, 1}, {0, 2, 1}, {1, 2, 0}, {2, 1, 0}}, "Heap");
                  t.expect(listed(multiset_permutations({2, 1, 1})) == Tuples{{1, 1, 2}, {1, 2, 1}, {2, 1, 1}}, "multiset");
                  t.expect(counts(plain_changes, 0, 7) == Tuple{1, 1, 2, 6, 24, 120, 720}, "n!");
                  t.expect(permutation_unrank({0, 1, 2, 3, 4, 5, 6, 7, 8, 9}, BigInt::from_i64(999999)) ==
                               Tuple{2, 7, 8, 3, 9, 1, 5, 4, 6, 0}, "Project Euler 24");
                  t.expect(!permutation_unrank({0, 1}, BigInt::from_i64(2)) && !permutation_unrank({}, BigInt::from_i64(-1)), "no such rank");
              })
        .test("combinations",
              [](TestContext& t) {
                  t.expect(listed(combinations_of(4, 2)) == Tuples{{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}, "lexicographic");
                  t.expect(listed(revolving_door(4, 2)) == Tuples{{0, 1}, {1, 2}, {0, 2}, {2, 3}, {1, 3}, {0, 3}}, "revolving door");
                  t.expect_that(combinations_of(2, 3), [&](const auto& value) { return !value.first() && listed(combinations_of(3, 0)) == Tuples{{}}; }, "none and one");
                  t.expect_that(combination_rank(4, {1, 3}), [&](const auto& value) {
                      return value == BigInt::from_i64(4) && !combination_rank(4, {3, 1}) && !combination_rank(4, {4});
                  }, "rank");
              })
        .test("sums",
              [](TestContext& t) {
                  t.expect(listed(compositions(3)) == Tuples{{1, 1, 1}, {1, 2}, {2, 1}, {3}}, "compositions");
                  t.expect(listed(compositions_into(5, 3)) == Tuples{{1, 1, 3}, {1, 2, 2}, {1, 3, 1}, {2, 1, 2}, {2, 2, 1}, {3, 1, 1}}, "three parts");
                  t.expect(listed(partitions(5)) == Tuples{{5}, {4, 1}, {3, 2}, {3, 1, 1}, {2, 2, 1}, {2, 1, 1, 1}, {1, 1, 1, 1, 1}}, "partitions");
                  t.expect(listed(partitions_into(9, 3)) == Tuples{{7, 1, 1}, {6, 2, 1}, {5, 3, 1}, {4, 4, 1}, {5, 2, 2}, {4, 3, 2}, {3, 3, 3}}, "three parts");
                  t.expect(counts(partitions, 0, 11) == Tuple{1, 1, 2, 3, 5, 7, 11, 15, 22, 30, 42}, "A000041");
              })
        .test("set partitions",
              [](TestContext& t) {
                  t.expect(listed(set_partitions(3)) == Tuples{{0, 0, 0}, {0, 0, 1}, {0, 1, 0}, {0, 1, 1}, {0, 1, 2}}, "strings");
                  t.expect(counts(set_partitions, 0, 9) == Tuple{1, 1, 2, 5, 15, 52, 203, 877, 4140}, "A000110");
                  t.expect(blocks_of({0, 1, 0}) == Tuples{{0, 2}, {1}} && !blocks_of({1}), "blocks");
              })
        .test("trees",
              [](TestContext& t) {
                  t.expect(listed(nested_parentheses(3)) == std::vector<std::string>{"((()))", "(()())", "(())()", "()(())", "()()()"}, "strings");
                  t.expect(counts(binary_trees, 0, 9) == Tuple{1, 1, 2, 5, 14, 42, 132, 429, 1430}, "A000108");
                  t.expect(tree_of_parentheses("(())()") == LinkedTree{.left = {1, {}, {}}, .right = {2, {}, {}}}, "tree");
                  t.expect(!tree_of_parentheses(")(") && !parentheses_of_tree({.left = {0}, .right = {{}}}) &&
                               !parentheses_rank("(") && !parentheses_unrank(3, BigInt::from_i64(5)), "refused");
                  t.expect(counts(rooted_trees, 0, 12) == Tuple{0, 1, 1, 2, 4, 9, 20, 48, 115, 286, 719, 1842}, "A000081");
                  t.expect(counts(free_trees, 1, 15) == Tuple{1, 1, 1, 2, 3, 6, 11, 23, 47, 106, 235, 551, 1301, 3159, 7741}, "A000055");
                  t.expect(listed(free_trees(5)) == Tuples{{0, 1, 2, 1, 2}, {0, 1, 2, 1, 1}, {0, 1, 1, 1, 1}}, "five nodes");
                  t.expect_that(parents_of({0, 1, 2, 1}), [&](const auto& value) {
                      return value == std::vector<std::optional<std::size_t>>{{}, 0, 1, 0} && !parents_of({0, 2});
                  }, "parents");
              })
        .test("necklaces",
              [](TestContext& t) {
                  t.expect(listed(necklaces(2, 4)) == Tuples{{0, 0, 0, 0}, {0, 0, 0, 1}, {0, 0, 1, 1}, {0, 1, 0, 1}, {0, 1, 1, 1}, {1, 1, 1, 1}}, "four beads");
                  t.expect(counts([](std::size_t n) { return necklaces(2, n); }, 0, 11) == Tuple{1, 2, 3, 4, 6, 8, 14, 20, 36, 60, 108}, "A000031");
                  t.expect(listed(lyndon_words(2, 3)) == Tuples{{0}, {0, 0, 1}, {0, 1}, {0, 1, 1}, {1}}, "Lyndon words");
                  t.expect_that(lyndon_words(2, 10), [&](const auto& value) { return std::ranges::distance(value) == 226; }, "2+1+2+3+6+9+18+30+56+99");
              })
        .test("Langford pairings",
              [](TestContext& t) {
                  t.expect(listed(langford_pairings(3)) == Tuples{{2, 3, 1, 2, 1, 3}, {3, 1, 2, 1, 3, 2}}, "three pairs");
                  t.expect(counts(langford_pairings, 0, 9) == Tuple{1, 0, 0, 2, 2, 0, 0, 52, 300}, "twice A014552");
              })
        .test("topological orders",
              [](TestContext& t) {
                  using Relations = std::vector<std::pair<std::size_t, std::size_t>>;
                  const auto count = [](std::size_t n, const Relations& r) { return topological_orders(n, r).transform([&](const auto& value) { return std::ranges::distance(value); }); };
                  t.expect(count(5, {}) == 120 && count(4, {{0, 1}, {1, 2}, {2, 3}}) == 1 && count(3, {{0, 1}, {1, 2}, {2, 0}}) == 0 && count(0, {}) == 1, "no relation, a chain, a cycle");
                  // Rows and columns of a 3 by 3 square ascend: the 42 standard tableaux.
                  Relations square;
                  for (std::size_t i = 0; i < 9; ++i) {
                      if (i % 3 < 2) {
                          square.emplace_back(i, i + 1);
                      }
                      if (i < 6) {
                          square.emplace_back(i, i + 3);
                      }
                  }
                  t.expect(count(9, square) == 42, "a square");
                  // Zigzag orders of 7 are counted by the tangent numbers.
                  t.expect(count(7, {{0, 1}, {2, 1}, {2, 3}, {4, 3}, {4, 5}, {6, 5}}) == 272, "up and down");
                  t.expect(!topological_orders(2, Relations{{0, 2}}), "an item outside");
                  t.expect(!topological_orders(kMostEntries + 1, {}), "too many");
              })
        .test("limits",
              [](TestContext& t) {
                  constexpr std::size_t kHuge = std::numeric_limits<std::size_t>::max();
                  const auto refused = [](const auto& r) { return !r && r.error_or(MathError::syntax_error) == MathError::overflow; };
                  t.expect(refused(permutations_of(kMostEntries + 1)) && refused(plain_changes(kHuge)) && refused(heap_permutations(kHuge)) &&
                               refused(compositions(kHuge)) && refused(partitions(kHuge)) && refused(set_partitions(kHuge)) &&
                               refused(nested_parentheses(kHuge)) && refused(binary_trees(kHuge)) && refused(rooted_trees(kHuge)) &&
                               refused(free_trees(kHuge)) && refused(lyndon_words(2, kHuge)) && refused(necklaces(2, kHuge)), "too long");
                  t.expect(refused(combinations_of(kHuge, kHuge)) && refused(revolving_door(kHuge, 1)) && refused(homogeneous_combinations(kHuge, 1)) &&
                               refused(compositions_into(kHuge, kHuge)) && refused(partitions_into(kHuge, kHuge)) && refused(langford_pairings(kHuge)), "two sizes");
                  // Few entries can come from a large set, or have a large sum.
                  t.expect_that(zip_results(combinations_of(kHuge, 2), compositions_into(kHuge, 2), partitions_into(kHuge, 2)), [&](const auto& made) {
                      const auto& [first, second, third] = made;
                      return *(first | std::views::drop(1)).begin() == Tuple{0, 2} && *second.begin() == Tuple{1, kHuge - 1} && *(third | std::views::drop(1)).begin() == Tuple{kHuge - 2, 2};
                  }, "short lists of large numbers");
                  t.expect(refused(combination_unrank(kHuge, 1, BigInt{})) && refused(combination_unrank(1U << 21, 1, BigInt{})) && refused(combination_unrank(1U << 20, 1U << 19, BigInt{})) &&
                               (sizeof(std::size_t) == 4 || refused(combination_rank(kHuge, {0}))) && refused(parentheses_unrank(kHuge, BigInt{})), "ranks");
              })
        .test("ranks of permutations",
              [](TestContext& t) {
                  const auto rank = [](Tuple p, std::int64_t want) { return permutation_rank(p) == BigInt::from_i64(want); };
                  t.expect(rank({}, 0) && rank({0, 1, 2}, 0) && rank({2, 0, 1}, 4) && rank({2, 1, 0}, 5), "of three");
                  t.expect(rank({2, 7, 8, 3, 9, 1, 5, 4, 6, 0}, 999999), "the millionth of ten digits");
                  // With I < M < P < S, among the 34650 words with the letters of MISSISSIPPI.
                  t.expect(rank({1, 0, 1, 2}, 3) && rank({1, 0, 3, 3, 0, 3, 3, 0, 2, 2, 0}, 13736), "equal items");
              })
        .run();
}
