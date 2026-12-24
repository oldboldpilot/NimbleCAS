// Tests for nimblecas.automata. The champions of the busy beaver game are those of Rado and Brady
// (OEIS A028444, A060843); the ambiguous sums are counted by the Catalan numbers.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.automata;
import nimblecas.bigint;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::automata;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using States = std::vector<std::size_t>;

auto big(std::int64_t x) -> BigInt { return BigInt::from_i64(x); }
auto dfa_of(std::string_view expression, std::string_view alphabet = {}) -> Result<Dfa> { return regular_expression(expression, alphabet).and_then([&](const auto& value) { return value.determinize(alphabet); }); }
auto matches(std::string_view expression, std::string_view word) -> Result<bool> { return regular_expression(expression, "abc").transform([&](const auto& value) -> bool { return value.accepts(word); }); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.automata")
        .test("deterministic automata",
              [](TestContext& t) {
                  // Binary numbers that 3 divides, with a second copy of one state.
                  t.with(Dfa::make("10", {{1, 0}, {0, 2}, {2, 1}, {0, 2}}, 0, States{0}), "make gives a value", [&](const auto& three) {
                      t.expect(three.accepts("") && three.accepts("110") && !three.accepts("111") && !three.accepts("12") && three.alphabet() == "01" && three.step(1, '0') == 2U && !three.step(4, '0') && !three.step(0, 'x'), "words");
                      t.expect(three.minimal().size() == 3 && !three.is_finite() && !three.is_empty() && three.shortest_word() == "" && three.complement().shortest_word() == "1", "properties");
                      // The multiples of 3 among the words of n bits.
                      t.with(three.count_words(6), "count_words gives a value", [&](const auto& count) {
                          t.expect(count == std::vector<BigInt>{big(1), big(1), big(2), big(3), big(6), big(11), big(22)}, "how many");
                      });
                      t.expect(!Dfa::make("aa", {{0, 0}}, 0, {}) && !Dfa::make("a", {{1}}, 0, {}) && !Dfa::make("a", {}, 0, {}) && !Dfa::make("a", {{0, 0}}, 0, {}) && !Dfa::make("a", {{0}}, 0, States{1}) && !three.count_words(1U << 26), "refused");
                  });
              })
        .test("regular expressions",
              [](TestContext& t) {
                  t.expect(matches("a(b|c)*", "abcb") == true && matches("a(b|c)*", "bab") == false && matches("(ab)+", "abab") == true && matches("(ab)+", "") == false && matches("ab?c", "ac") == true && matches("", "") == true && matches("(|a)b", "b") == true && matches("a.c", "abc") == true && matches("a\\.c", "abc") == false && matches("a\\.c", "a.c") == true && matches("(a*)*b", "aab") == true, "matches");
                  for (const std::string_view wrong : {"*", "a|*", "(a", "a)", "(+a)", "a\\"}) {
                      t.expect(!regular_expression(wrong), wrong);
                  }
                  t.expect(!regular_expression("a.") && !regular_expression(std::string(20001, 'a')), "refused");
                  // The k-th symbol from the end needs 2^k states.
                  t.expect_that(dfa_of("(a|b)*a(a|b)(a|b)(a|b)"), [&](const auto& value) { return value.minimal().size() == 16; }, "a large automaton");
                  t.expect_that(zip_results(dfa_of("(a|b)*"), dfa_of("(a*b*)*"), dfa_of("a(ba)*"), dfa_of("(ab)*a"), dfa_of("a"), dfa_of("a|b")), [&](const auto& made) {
                      const auto& [first, second, third, fourth, fifth, sixth] = made;
                      return are_equivalent(first, second) == true && are_equivalent(third, fourth) == true && are_equivalent(fifth, sixth) == false;
                  }, "laws");
                  t.expect_that(zip_results(dfa_of("ab|abc|c"), dfa_of("ab*"), dfa_of("a*"), dfa_of("aa*"), dfa_of("a"), dfa_of("b")), [&](const auto& made) {
                      const auto& [first, second, third, fourth, fifth, sixth] = made;
                      return first.is_finite() && !second.is_finite() && combine(third, fourth, SetOperation::subtract)->shortest_word() == "" && combine(fifth, sixth, SetOperation::intersect)->is_empty();
                  }, "sets");
              })
        .test("back to expressions",
              [](TestContext& t) {
                  for (const std::string_view text : {"a", "", "(a|b)*abb", "a*b*c*", "(aa|bb)*", "\\*\\(a", "((a|b)(a|b))*"}) {
                      t.with(dfa_of(text), "dfa_of gives a value", [&](const auto& a) {
                          t.with(to_regular_expression(a), "to_regular_expression gives a value", [&](const auto& back) {
                              t.expect_that(back, [&](const auto& got) { return dfa_of(got).transform([&](const auto& value) { return are_equivalent(a, value) == true; }).value_or(false); }, text);
                          });
                      });
                  }
                  t.expect_that(zip_results(dfa_of("a"), dfa_of("b")).and_then(unpacked([&](const auto& first, const auto& second) { return combine(first, second, SetOperation::intersect); })).and_then([&](const auto& value) { return to_regular_expression(value); }), [&](const auto& got) {
                      return got == std::nullopt;
                  }, "no words");
              })
        .test("choices",
              [](TestContext& t) {
                  t.with(Nfa::make(3, {{0, 'a', 0}, {0, 'a', 1}, {1, 'b', 2}, {2, std::nullopt, 0}}, 0, States{2}), "make gives a value", [&](const auto& a) {
                      t.expect_that(a.determinize(), [&](const auto& value) {
                          return a.accepts("aab") && a.accepts("abaab") && !a.accepts("ba") && a.reversed().accepts("baa") && !a.reversed().accepts("ab") && Nfa::from_dfa(value).accepts("ab");
                      }, "words");
                  });
                  t.expect(!Nfa::make(1, {{0, 'a', 1}}, 0, {}) && !Nfa::make(0, {}, 0, {}) && !Nfa::make(70000, {}, 0, {}), "refused");
              })
        .test("grammars",
              [](TestContext& t) {
                  t.with(Grammar::make('S', {{'S', ""}, {'S', "(S)S"}}), "make gives a value", [&](const auto& brackets) {
                      t.expect(brackets.derives("(()())()") == true && brackets.derives("(()") == false && brackets.count_parses("(()())()") == big(1), "brackets");
                  });
                  t.with(Grammar::make('E', {{'E', "E+E"}, {'E', "x"}}), "make gives a value", [&](const auto& sums) {
                      t.expect(sums.count_parses("x+x+x+x+x") == big(14) && sums.count_parses("x+") == big(0) && !sums.is_empty(), "sums in any order");
                  });
                  // a^n b^n c^m or a^m b^n c^n: twice for equal numbers.
                  t.with(Grammar::make('S', {{'S', "XC"}, {'S', "AY"}, {'X', "aXb"}, {'X', ""}, {'C', "cC"}, {'C', ""}, {'A', "aA"}, {'A', ""}, {'Y', "bYc"}, {'Y', ""}}), "make gives a value", [&](const auto& twice) {
                      t.expect(twice.count_parses("aabbcc") == big(2) && twice.count_parses("aabbc") == big(1) && twice.count_parses("aabcc") == big(0) && twice.count_parses("") == big(2), "an ambiguous language");
                  });
                  t.with(Grammar::make('S', {{'S', "S"}, {'S', "a"}, {'S', "SS"}, {'T', "T"}}), "make gives a value", [&](const auto& circle) {
                      t.expect(circle.derives("aa") == true && circle.count_parses("aa") == std::unexpected(MathError::undefined_value) && circle.count_parses("b") == big(0), "circles");
                  });
                  t.expect_that(Grammar::make('S', {{'S', "ZB"}, {'Z', ""}, {'B', "C"}, {'C', ""}}), [&](const auto& value) {
                      return value.count_parses("") == big(1);
                  }, "two empty parts, one found late");
                  t.expect_that(Grammar::make('S', {{'S', "aS"}, {'S', "T"}, {'T', "bT"}}), [&](const auto& value) {
                      return value.is_empty() && !Grammar::make('S', {{'T', "a"}});
                  }, "nothing is derived");
              })
        .test("Turing machines",
              [](TestContext& t) {
                  // Two symbols, state 9 has no rules.
                  const auto beaver = [](std::vector<TuringRule> rules) { return TuringMachine::make(rules, '0')->run(""); };
                  t.with(beaver({{0, '0', '1', 1, 1}, {0, '1', '1', 1, 9}, {1, '0', '1', -1, 1}, {1, '1', '0', 1, 2}, {2, '0', '1', -1, 2}, {2, '1', '1', -1, 0}}), "beaver gives a value", [&](const auto& three) {
                      t.expect(three.halted && three.steps == 21 && std::ranges::count(three.tape, '1') == 5, std::format("three states: {} {}", three.steps, three.tape));
                  });
                  t.with(beaver({{0, '0', '1', 1, 1}, {0, '1', '1', -1, 1}, {1, '0', '1', -1, 0}, {1, '1', '0', -1, 2}, {2, '0', '1', 1, 9}, {2, '1', '1', -1, 3}, {3, '0', '1', 1, 3}, {3, '1', '0', 1, 0}}), "beaver gives a value", [&](const auto& four) {
                      t.expect(four.halted && four.steps == 107 && std::ranges::count(four.tape, '1') == 13, std::format("four states: {}", four.steps));
                  });
                  t.with(TuringMachine::make(std::vector<TuringRule>{{0, '0', '0', 1, 0}, {0, '1', '1', 1, 0}, {0, '_', '_', -1, 1}, {1, '1', '0', -1, 1}, {1, '0', '1', 0, 2}, {1, '_', '1', 0, 2}}), "make gives a value", [&](const auto& add_one) {
                      t.expect_that(add_one.run("1011"), [&](const auto& value) {
                          return value.tape == "1100" && add_one.run("111") == TuringResult{.halted = true, .state = 2, .steps = 8, .tape = "1000", .head = -1};
                      }, "add one");
                      t.expect_that(add_one.run("1011", 3), [&](const auto& value) {
                          return !value.halted && !add_one.run("1", std::uint64_t{1} << 30) && !TuringMachine::make(std::vector<TuringRule>{{0, 'a', 'a', 0, 0}, {0, 'a', 'b', 0, 0}}) && !TuringMachine::make(std::vector<TuringRule>{{0, 'a', 'a', 2, 0}});
                      }, "budget and refusals");
                  });
              })
        .run();
}
