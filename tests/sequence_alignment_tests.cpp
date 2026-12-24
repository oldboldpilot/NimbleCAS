// Tests for nimblecas.sequence_alignment. The examples of the articles "Needleman-Wunsch algorithm" (GCATGCG and
// GATTACA) and "Smith-Waterman algorithm" (TGTTACGG and GGTTGACTA) of Wikipedia, and figures by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.sequence_alignment;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::alignment;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

auto main() -> int {
    return TestSuite("nimblecas.sequence_alignment")
        .test("scores",
              [](TestContext& t) {
                  t.with(Scoring::simple(5, -4, 10, 1), "simple gives a value", [&](const auto& s) {
                      t.expect(s.pair('A', 'A') == 5 && s.pair('A', 'a') == -4 && !s.pair('-', 'A') && s.gap(0) == 0 && s.gap(3) == 13 && !s.gap(std::uint64_t{1} << 40) && s.knows("any text \xff") && !s.knows("a-b"), "simple");
                  });
                  t.with(Scoring::table("AG", {{2, 1}, {1, 3}}, 0, 1), "table gives a value", [&](const auto& m) {
                      t.expect(m.pair('G', 'A') == 1 && m.pair('G', 'G') == 3 && !m.pair('A', 'C') && !Scoring::table("AG", {{2, 1}, {0, 3}}, 0, 1) && !Scoring::table("AA", {{2, 1}, {1, 3}}, 0, 1) && !Scoring::table("AG", {{2, 1}}, 0, 1) && !Scoring::simple(1, 0, -1, 0), "table");
                  });
                  t.expect(!Scoring::simple(1 << 21, 0, 0, 0), "large");
              })
        .test("two texts",
              [](TestContext& t) {
                  t.with(Scoring::simple(1, -1, 0, 1), "simple gives a value", [&](const auto& unit) {
                      t.with(align("GCATGCG", "GATTACA", unit), "align gives a value", [&](const auto& whole) {
                          t.expect(whole.score == 0 && score_of_rows(whole.first, whole.second, unit) == 0 && score_of_rows("GCA-TGCG", "G-ATTACA", unit) == 0, "Needleman and Wunsch");
                      });
                  });
                  t.with(Scoring::simple(3, -3, 0, 2).and_then([&](const auto& value) { return align("TGTTACGG", "GGTTGACTA", value, Ends::local); }), "simple gives a value", [&](const auto& part) {
                      t.expect(part == Alignment{.score = 13, .first_begin = 1, .first_end = 6, .second_begin = 1, .second_end = 7, .first = "GTT-AC", .second = "GTTGAC"}, "Smith and Waterman");
                  });
                  // One gap of two places costs 5 + 2, two gaps would cost 12.
                  t.with(Scoring::simple(4, -9, 5, 1), "simple gives a value", [&](const auto& affine) {
                      t.expect(align("ACGT", "AT", affine) == Alignment{.score = 1, .first_begin = 0, .first_end = 4, .second_begin = 0, .second_end = 2, .first = "ACGT", .second = "A--T"} && alignment_score("AT", "ACGT", affine) == 1, "one gap");
                      t.with(align("TTACG", "ACGGG", affine, Ends::overlap), "align gives a value", [&](const auto& common) {
                          t.expect_that(zip_results(align("AA", "CC", affine, Ends::local), align("", "CC", affine)), [&](const auto& made) {
                              const auto& [first, second] = made;
                              return common.score == 12 && common.first == "ACG" && common.first_begin == 2 && common.second_end == 3 && first.score == 0 && second.score == -7;
                          }, "overlap");
                      });
                      t.expect(!align("A-", "A", affine) && !score_of_rows("A-", "A-", affine) && !score_of_rows("A", "", affine) && alignment_score("", "", affine) == 0 && align(std::string(6000, 'a'), std::string(6000, 'a'), affine) == std::unexpected(MathError::overflow), "refused");
                  });
              })
        .test("many texts",
              [](TestContext& t) {
                  t.with(Scoring::simple(1, -1, 0, 1), "simple gives a value", [&](const auto& unit) {
                      const std::vector<std::string> texts{"ACGT", "ACT", "AACGT"};
                      t.with(align_many(texts, unit), "align_many gives a value", [&](const auto& rows) {
                          t.expect(rows.size() == 3 && rows[2] == "AACGT" && std::ranges::all_of(rows, [](const std::string& r) { return r.size() == 5; }) && !align_many({}, unit), "rows");
                      });
                  });
                  t.expect(consensus(std::vector<std::string>{"A-CG", "A-T-", "CGT-"}) == "A-T-" && consensus(std::vector<std::string>{"-B", "AA"}) == "AA" && !consensus({}) && !consensus(std::vector<std::string>{"A", ""}), "consensus");
              })
        .run();
}
