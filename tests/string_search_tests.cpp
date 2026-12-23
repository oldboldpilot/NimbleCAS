// Known answers for nimblecas.string_search. Sources: the textbook example "banana" (suffix array
// 5 3 1 0 4 2), Knuth, Morris and Pratt's pattern "abcabcacab", the Aho-Corasick example {he, she, his, hers} on "ushers", and hand derivations.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.string_search;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::strings;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {
using Lengths = std::vector<std::size_t>;
using Texts = std::vector<std::string>;
}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.string_search")
        .test("borders and periods",
              [](TestContext& t) {
                  t.expect(border_lengths("abcabcacab") == Lengths{0, 0, 0, 1, 2, 3, 4, 0, 1, 2}, "the paper's pattern");
                  t.expect(z_function("aabcaabxaaz") == Lengths{11, 1, 0, 0, 3, 1, 0, 0, 2, 1, 0}, "Z");
                  t.expect(smallest_period("abaabaab") == 3 && smallest_period("abc") == 3 && smallest_period("") == 0, "period");
              })
        .test("one pattern",
              [](TestContext& t) {
                  const std::string_view text = "babcbabcabcaabcabcabcacabc";
                  const Positions want{15};
                  t.expect(knuth_morris_pratt(text, "abcabcacab") == want && z_search(text, "abcabcacab") == want &&
                               boyer_moore(text, "abcabcacab") == want && horspool(text, "abcabcacab") == want &&
                               rabin_karp(text, "abcabcacab") == want && shift_and(text, "abcabcacab") == want, "the paper's text");
                  const Positions overlapping{0, 1, 2, 3};
                  t.expect(knuth_morris_pratt("aaaaa", "aa") == overlapping && boyer_moore("aaaaa", "aa") == overlapping &&
                               horspool("aaaaa", "aa") == overlapping && rabin_karp("aaaaa", "aa", 99) == overlapping, "overlaps");
                  t.expect(boyer_moore("ab", "") == Positions{0, 1, 2} && boyer_moore("ab", "abc").empty(), "empty and too long");
                  t.expect(shift_and("a", std::string(65, 'a')) == std::unexpected(MathError::not_implemented), "65 bytes");
              })
        .test("many patterns",
              [](TestContext& t) {
                  const Texts words{"he", "she", "his", "hers"};
                  const PatternSet set(words);
                  t.expect_eq(set.state_count(), 10U, "the ten states of the paper");
                  t.expect(set.find_all("ushers") == std::vector<PatternMatch>{{.position = 1, .pattern = 1},
                                                                               {.position = 2, .pattern = 0},
                                                                               {.position = 2, .pattern = 3}}, "ushers");
              })
        .test("suffix structures",
              [](TestContext& t) {
                  const Positions order{5, 3, 1, 0, 4, 2};
                  t.expect(suffix_array("banana") == order, "suffix array");
                  t.expect(common_prefixes("banana", order).value() == Lengths{0, 1, 3, 0, 0, 2}, "common prefixes");
                  t.expect(!common_prefixes("banana", Positions{0, 1, 2, 3, 4, 5}) && !common_prefixes("ab", Positions{0, 0}), "refused");
                  t.expect(suffix_array_search("banana", order, "ana").value() == Positions{1, 3}, "search");
                  t.expect(longest_repeated("banana") == "ana" && longest_repeated("abc").empty(), "repeated");
                  t.expect(burrows_wheeler("banana") == Transformed{.last = "nnbaaa", .row = 3}, "transform");
                  t.expect(inverse_burrows_wheeler({.last = "nnbaaa", .row = 3}).value() == "banana", "inverse");
                  t.expect(!inverse_burrows_wheeler({.last = "ab", .row = 0}) && !inverse_burrows_wheeler({.last = "a", .row = 1}), "no transform");
                  const SuffixAutomaton banana("banana");
                  t.expect(banana.distinct_substrings() == 15 && banana.occurrences("an") == 2 && banana.occurrences("") == 7 &&
                               banana.occurrences("nab") == 0, "15 substrings");
                  t.expect(banana.longest_common("cabana") == "bana", "common substring");
              })
        .test("palindromes",
              [](TestContext& t) {
                  t.expect(palindromes("abaab") == PalindromeCounts{.odd = {1, 2, 1, 1, 1}, .even = {0, 0, 0, 2, 0}}, "counts");
                  t.expect(longest_palindrome("abaab") == "baab" && longest_palindrome("").empty(), "longest");
                  t.expect(longest_palindrome("forgeeksskeegfor") == "geeksskeeg", "even length");
              })
        .test("Lyndon words",
              [](TestContext& t) {
                  t.expect(lyndon_factors("banana") == Texts{"b", "an", "an", "a"}, "banana");
                  t.expect(least_rotation("banana") == 5 && least_rotation("abab") == 0 && least_rotation("") == 0, "abanan");
              })
        .test("approximate matching",
              [](TestContext& t) {
                  t.expect_eq(common_subsequence("human", "chimpanzee").size(), 4U, "hman");
                  // Sellers' example: the pattern survey in the text surgery has distance 2 at the end.
                  const auto found = approximate_search("surgery", "survey", 2);
                  t.expect(found == std::vector<ApproximateMatch>{{.end = 5, .distance = 2}, {.end = 6, .distance = 2},
                                                                  {.end = 7, .distance = 2}}, "surgery");
                  t.expect(mismatch_search("abcabd", "abd", 1) == Positions{0, 3}, "one mismatch");
              })
        .run();
}
