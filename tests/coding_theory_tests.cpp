// Tests for nimblecas.coding_theory: parameters and weights that are in every textbook, such as
// MacWilliams and Sloane, The Theory of Error-Correcting Codes, and Lin and Costello, Error Control Coding.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.coding_theory;
import nimblecas.table_field;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::codes;
using nimblecas::gf::TableField;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto weights(const LinearCode& code) -> std::map<std::size_t, std::int64_t> {
    std::map<std::size_t, std::int64_t> out;
    return code.weight_distribution().transform([&](const auto& all) -> std::map<std::size_t, std::int64_t> {
        for (std::size_t i = 0; i < all.size(); ++i) {
            if (!all[i].is_zero()) {
                out[i] = std::stoll(all[i].to_string());
            }
        }
        return out;
    }).value_or(std::map<std::size_t, std::int64_t>{});
}
using Weights = std::map<std::size_t, std::int64_t>;
auto big(std::int64_t x) -> BigInt { return BigInt::from_i64(x); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.coding_theory")
        .test("linear codes",
              [](TestContext& t) {
                  t.with(TableField::make(2), "make gives a value", [&](const auto& two) {
                      t.with(LinearCode::make(two, 4, {{1, 1, 1, 0}, {0, 1, 0, 1}, {1, 0, 1, 1}}), "make gives a value", [&](const auto& code) {
                          t.expect(code.dimension() == 2 && code.generator() == std::vector<Word>{{1, 0, 1, 1}, {0, 1, 0, 1}} && code.dual().dual() == code && code.minimum_distance() == 2U, "the third word is a sum");
                          t.expect(code.encode(Word{1, 1}) == Word{1, 1, 1, 0} && code.message_of(Word{1, 1, 1, 0}) == Word{1, 1} && !code.message_of(Word{1, 0, 0, 0}) && code.contains(Word{1, 0, 0, 0}) == false && !code.contains(Word{2, 0, 0, 0}), "words");
                      });
                      t.expect_that(LinearCode::make(two, 3, {}), [&](const auto& value) {
                          return !LinearCode::make(two, 0, {}) && !LinearCode::make(two, 2, {{0, 2}}) && !LinearCode::make(two, 2, {{0}}) && !LinearCode::make(two, 5000, {}) && !value.minimum_distance();
                      }, "refused");
                  });
                  t.expect(hamming_distance(Word{1, 2, 3}, Word{1, 3, 2}) == 2U && !hamming_distance(Word{1}, Word{}), "distance");
              })
        .test("perfect codes",
              [](TestContext& t) {
                  t.with(hamming_code(2, 3), "hamming_code gives a value", [&](const auto& hamming) {
                      t.expect_that(hamming.extended(), [&](const auto& value) {
                          return hamming.length() == 7 && hamming.dimension() == 4 && weights(hamming) == Weights{{0, 1}, {3, 7}, {4, 7}, {7, 1}} && weights(value) == Weights{{0, 1}, {4, 14}, {8, 1}};
                      }, "[7, 4, 3]");
                      t.expect_that(SyndromeDecoder::make(hamming), [&](const auto& value) {
                          return weights(hamming.dual()) == Weights{{0, 1}, {4, 7}} && value.covering_radius() == 1;
                      }, "its dual");
                  });
                  t.with(hamming_code(4, 2), "hamming_code gives a value", [&](const auto& quaternary) {
                      t.expect(quaternary.length() == 5 && quaternary.dimension() == 3 && quaternary.minimum_distance() == 3U && quaternary.dual().minimum_distance() == 4U, "[5, 3, 3] over GF(4)");
                  });
                  t.with(golay_code_binary(), "golay_code_binary gives a value", [&](const auto& golay) {
                      t.expect(golay.dimension() == 12 && weights(golay) == Weights{{0, 1}, {7, 253}, {8, 506}, {11, 1288}, {12, 1288}, {15, 506}, {16, 253}, {23, 1}}, "[23, 12, 7]");
                      t.with(golay.extended(), "extended gives a value", [&](const auto& extended) {
                          t.expect_that(zip_results(extended.punctured(5), extended.shortened(0)), [&](const auto& made) {
                              const auto& [first, second] = made;
                              return weights(extended) == Weights{{0, 1}, {8, 759}, {12, 2576}, {16, 759}, {24, 1}} && extended.dual() == extended && first.minimum_distance() == 7U && second.dimension() == 11;
                          }, "[24, 12, 8]");
                      });
                      t.expect_that(SyndromeDecoder::make(golay), [&](const auto& value) {
                          return value.covering_radius() == 3 && hamming_bound(2, 23, 7) == big(4096);
                      }, "it is perfect");
                  });
                  t.with(golay_code_ternary(), "golay_code_ternary gives a value", [&](const auto& ternary) {
                      t.expect(ternary.dimension() == 6 && weights(ternary) == Weights{{0, 1}, {5, 132}, {6, 132}, {8, 330}, {9, 110}, {11, 24}} && hamming_bound(3, 11, 5) == big(729), "[11, 6, 5]");
                  });
                  t.expect(!hamming_code(2, 1) && !hamming_code(6, 2) && !hamming_code(2, 30), "refused");
              })
        .test("Reed and Muller",
              [](TestContext& t) {
                  t.expect_that(zip_results(reed_muller_code(1, 5), reed_muller_code(2, 5)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return weights(first) == Weights{{0, 1}, {16, 62}, {32, 1}} && second.dual() == reed_muller_code(2, 5) && second.minimum_distance() == 8U;
                  }, "m = 5");
                  t.expect_that(reed_muller_code(2, 4), [&](const auto& value) {
                      return weights(value) == Weights{{0, 1}, {4, 140}, {6, 448}, {8, 870}, {10, 448}, {12, 140}, {16, 1}};
                  }, "[16, 11, 4]");
                  t.expect_that(zip_results(reed_muller_code(1, 4), reed_muller_code(0, 3)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return SyndromeDecoder::make(first)->covering_radius() == 6 && second.dimension() == 1;
                  }, "bent functions");
                  t.expect(!reed_muller_code(3, 2) && !reed_muller_code(0, 0) && !reed_muller_code(1, 13) && !reed_muller_code(6, 12), "refused");
              })
        .test("cyclic codes",
              [](TestContext& t) {
                  t.expect(cyclotomic_cosets(2, 15) == std::vector<std::vector<std::size_t>>{{0}, {1, 2, 4, 8}, {3, 6, 12, 9}, {5, 10}, {7, 14, 13, 11}} && !cyclotomic_cosets(2, 6) && !cyclotomic_cosets(2, 0), "cosets");
                  t.with(BchCode::make(2, 15, 5), "make gives a value", [&](const auto& code) {
                      t.expect_that(code.linear_code(), [&](const auto& value) {
                          return code.dimension() == 7 && (code.generator() == Word{1, 0, 0, 0, 1, 0, 1, 1, 1} || code.generator() == Word{1, 1, 1, 0, 1, 0, 0, 0, 1}) && value.minimum_distance() == 5U;
                      }, "[15, 7, 5]");
                  });
                  // (n, d, k) from the table of primitive codes of Lin and Costello.
                  for (const auto& [n, d, k] : std::vector<std::array<std::size_t, 3>>{{31, 5, 21}, {31, 7, 16}, {31, 11, 11}, {31, 15, 6}, {63, 7, 45}, {63, 21, 18}, {255, 37, 131}}) {
                      t.expect_that(BchCode::make(2, n, d), [&](const auto& value) { return value.dimension() == k; }, std::format("{} {}", n, d));
                  }
                  t.expect(!BchCode::make(2, 14, 3) && !BchCode::make(2, 15, 1) && !BchCode::make(2, 15, 16) && !BchCode::make(2, 37, 3), "refused");
              })
        .test("Reed and Solomon",
              [](TestContext& t) {
                  t.with(reed_solomon_code(8, 3), "reed_solomon_code gives a value", [&](const auto& code) {
                      t.expect_that(code.linear_code(), [&](const auto& value) {
                          return code.length() == 7 && code.designed_distance() == 5 && weights(value) == Weights{{0, 1}, {5, 147}, {6, 147}, {7, 217}};
                      }, "all weights of a code with the greatest distance are known");
                      t.with(code.encode(Word{5, 0, 6}), "encode gives a value", [&](const Word& sent) {
                          t.expect(std::ranges::equal(sent | std::views::drop(4), Word{5, 0, 6}), "the message is seen");
                          Word got = sent;
                          got[1] ^= 3;
                          got[6] ^= 7;
                          t.expect(code.decode(got) == Decoded{.codeword = sent, .errors = {1, 6}}, "two errors");
                          got[0] ^= 1;
                          got[2] ^= 4;
                          t.expect(code.decode(got, std::vector<std::size_t>{0, 1, 2, 6}) == Decoded{.codeword = sent, .errors = {0, 1, 2, 6}} && !code.decode(got, std::vector<std::size_t>{0, 1, 2, 3, 6}), "four erased places");
                          t.expect(!code.decode(got, std::vector<std::size_t>{0, 0}) && !code.decode(got, std::vector<std::size_t>{7}) && !code.decode(Word{1}), "refused");
                      });
                  });
                  t.expect_that(reed_solomon_code(256, 223), [&](const auto& value) {
                      return value.designed_distance() == 33 && !reed_solomon_code(8, 7) && !reed_solomon_code(8, 0) && !reed_solomon_code(2, 1);
                  }, "[255, 223, 33]");
              })
        .test("weights and bounds",
              [](TestContext& t) {
                  t.expect(krawtchouk(2, 4, 2, 2) == big(-2) && krawtchouk(3, 5, 2, 0) == big(40) && krawtchouk(2, 5, 0, 3) == big(1) && !krawtchouk(2, 4, 5, 1), "polynomials");
                  t.expect_that(dual_weights(2, std::vector<BigInt>{big(1), big(0), big(0), big(7), big(7), big(0), big(0), big(1)}), [&](const auto& value) {
                      return value.at(4) == big(7) && !dual_weights(2, std::vector<BigInt>{big(1), big(1), big(1)}) && !dual_weights(2, std::vector<BigInt>{});
                  }, "duals");
                  t.expect(ball_size(2, 23, 3) == big(2048) && ball_size(3, 2, 9) == big(9) && singleton_bound(8, 7, 5) == big(512) && plotkin_bound(2, 15, 8) == big(16) && !plotkin_bound(2, 16, 8) && gilbert_bound(2, 5, 3) == big(2), "bounds");
                  t.expect(griesmer_bound(2, 12, 8) == 23U && griesmer_bound(2, 5, 16) == 31U && griesmer_bound(3, 6, 5) == 11U && !griesmer_bound(2, 0, 1) && griesmer_bound(2, std::numeric_limits<std::size_t>::max(), 1) == std::uint64_t{std::numeric_limits<std::size_t>::max()} && (sizeof(std::size_t) == 4 || !griesmer_bound(2, std::numeric_limits<std::size_t>::max(), 2)), "lengths");
                  t.expect(!ball_size(1, 3, 1) && !hamming_bound(2, 5, 0) && !singleton_bound(2, 5, 6) && !ball_size(2, 5000, 1), "refused");
              })
        .test("convolutional codes",
              [](TestContext& t) {
                  // The code with the generators 7 and 5 has the free distance 5; 171 and 133 (octal) have 10.
                  t.with(ConvolutionalCode::make({7, 5}), "make gives a value", [&](const auto& small) {
                      t.expect(small.memory() == 2 && small.encode(Word{1}) == Word{1, 1, 1, 0, 1, 1} && small.encode(Word{}) == Word{0, 0, 0, 0}, "one bit");
                      t.with(ConvolutionalCode::make({0171, 0133}), "make gives a value", [&](const auto& space) {
                          std::size_t least = 100;
                          for (std::uint32_t m = 1; m < 1024; ++m) {
                              const auto bits = std::views::iota(0, 10) | std::views::transform([&](int i) { return m >> i & 1; }) | std::ranges::to<Word>();
                              t.with(space.encode(bits), "encode gives a value", [&](const auto& value) {
                                  least = std::min(least, static_cast<std::size_t>(std::ranges::count(value, 1U)));
                              });
                          }
                          t.expect(least == 10, "free distance");
                      });
                      t.with(small.encode(Word{1, 0, 1, 1, 0, 0, 1}), "encode gives a value", [&](Word sent) {
                          sent[2] ^= 1;
                          sent[9] ^= 1;
                          t.expect(small.decode(sent) == Word{1, 0, 1, 1, 0, 0, 1} && !small.decode(Word{1, 0, 1}) && !small.decode(Word{1, 0}), "two errors");
                      });
                      t.expect(!ConvolutionalCode::make({}) && !ConvolutionalCode::make({1, 0}) && !ConvolutionalCode::make({1U << 17}) && !small.encode(Word{2}), "refused");
                  });
              })
        .run();
}
