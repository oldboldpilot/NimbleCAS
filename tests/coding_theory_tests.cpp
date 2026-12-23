// Tests for nimblecas.coding_theory: parameters and weights that are in every textbook, such as
// MacWilliams and Sloane, The Theory of Error-Correcting Codes, and Lin and Costello, Error Control Coding.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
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
    const auto all = code.weight_distribution().value();
    for (std::size_t i = 0; i < all.size(); ++i) {
        if (!all[i].is_zero()) {
            out[i] = std::stoll(all[i].to_string());
        }
    }
    return out;
}
using Weights = std::map<std::size_t, std::int64_t>;
auto big(std::int64_t x) -> BigInt { return BigInt::from_i64(x); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.coding_theory")
        .test("linear codes",
              [](TestContext& t) {
                  const auto two = TableField::make(2).value();
                  const auto code = LinearCode::make(two, 4, {{1, 1, 1, 0}, {0, 1, 0, 1}, {1, 0, 1, 1}}).value();
                  t.expect(code.dimension() == 2 && code.generator() == std::vector<Word>{{1, 0, 1, 1}, {0, 1, 0, 1}} && code.dual().dual() == code && code.minimum_distance() == 2U, "the third word is a sum");
                  t.expect(code.encode(Word{1, 1}) == Word{1, 1, 1, 0} && code.message_of(Word{1, 1, 1, 0}) == Word{1, 1} && !code.message_of(Word{1, 0, 0, 0}) && code.contains(Word{1, 0, 0, 0}) == false && !code.contains(Word{2, 0, 0, 0}), "words");
                  t.expect(!LinearCode::make(two, 0, {}) && !LinearCode::make(two, 2, {{0, 2}}) && !LinearCode::make(two, 2, {{0}}) && !LinearCode::make(two, 5000, {}) && !LinearCode::make(two, 3, {})->minimum_distance(), "refused");
                  t.expect(hamming_distance(Word{1, 2, 3}, Word{1, 3, 2}) == 2U && !hamming_distance(Word{1}, Word{}), "distance");
              })
        .test("perfect codes",
              [](TestContext& t) {
                  const auto hamming = hamming_code(2, 3).value();
                  t.expect(hamming.length() == 7 && hamming.dimension() == 4 && weights(hamming) == Weights{{0, 1}, {3, 7}, {4, 7}, {7, 1}} && weights(hamming.extended().value()) == Weights{{0, 1}, {4, 14}, {8, 1}}, "[7, 4, 3]");
                  t.expect(weights(hamming.dual()) == Weights{{0, 1}, {4, 7}} && SyndromeDecoder::make(hamming)->covering_radius() == 1, "its dual");
                  const auto quaternary = hamming_code(4, 2).value();
                  t.expect(quaternary.length() == 5 && quaternary.dimension() == 3 && quaternary.minimum_distance() == 3U && quaternary.dual().minimum_distance() == 4U, "[5, 3, 3] over GF(4)");
                  const auto golay = golay_code_binary().value();
                  t.expect(golay.dimension() == 12 && weights(golay) == Weights{{0, 1}, {7, 253}, {8, 506}, {11, 1288}, {12, 1288}, {15, 506}, {16, 253}, {23, 1}}, "[23, 12, 7]");
                  const auto extended = golay.extended().value();
                  t.expect(weights(extended) == Weights{{0, 1}, {8, 759}, {12, 2576}, {16, 759}, {24, 1}} && extended.dual() == extended && extended.punctured(5)->minimum_distance() == 7U && extended.shortened(0)->dimension() == 11, "[24, 12, 8]");
                  t.expect(SyndromeDecoder::make(golay)->covering_radius() == 3 && hamming_bound(2, 23, 7) == big(4096), "it is perfect");
                  const auto ternary = golay_code_ternary().value();
                  t.expect(ternary.dimension() == 6 && weights(ternary) == Weights{{0, 1}, {5, 132}, {6, 132}, {8, 330}, {9, 110}, {11, 24}} && hamming_bound(3, 11, 5) == big(729), "[11, 6, 5]");
                  t.expect(!hamming_code(2, 1) && !hamming_code(6, 2) && !hamming_code(2, 30), "refused");
              })
        .test("Reed and Muller",
              [](TestContext& t) {
                  t.expect(weights(reed_muller_code(1, 5).value()) == Weights{{0, 1}, {16, 62}, {32, 1}} && reed_muller_code(2, 5)->dual() == reed_muller_code(2, 5) && reed_muller_code(2, 5)->minimum_distance() == 8U, "m = 5");
                  t.expect(weights(reed_muller_code(2, 4).value()) == Weights{{0, 1}, {4, 140}, {6, 448}, {8, 870}, {10, 448}, {12, 140}, {16, 1}}, "[16, 11, 4]");
                  t.expect(SyndromeDecoder::make(reed_muller_code(1, 4).value())->covering_radius() == 6 && reed_muller_code(0, 3)->dimension() == 1, "bent functions");
                  t.expect(!reed_muller_code(3, 2) && !reed_muller_code(0, 0) && !reed_muller_code(1, 13) && !reed_muller_code(6, 12), "refused");
              })
        .test("cyclic codes",
              [](TestContext& t) {
                  t.expect(cyclotomic_cosets(2, 15).value() == std::vector<std::vector<std::size_t>>{{0}, {1, 2, 4, 8}, {3, 6, 12, 9}, {5, 10}, {7, 14, 13, 11}} && !cyclotomic_cosets(2, 6) && !cyclotomic_cosets(2, 0), "cosets");
                  const auto code = BchCode::make(2, 15, 5).value();
                  t.expect(code.dimension() == 7 && (code.generator() == Word{1, 0, 0, 0, 1, 0, 1, 1, 1} || code.generator() == Word{1, 1, 1, 0, 1, 0, 0, 0, 1}) && code.linear_code()->minimum_distance() == 5U, "[15, 7, 5]");
                  // (n, d, k) from the table of primitive codes of Lin and Costello.
                  for (const auto& [n, d, k] : std::vector<std::array<std::size_t, 3>>{{31, 5, 21}, {31, 7, 16}, {31, 11, 11}, {31, 15, 6}, {63, 7, 45}, {63, 21, 18}, {255, 37, 131}}) {
                      t.expect(BchCode::make(2, n, d)->dimension() == k, std::format("{} {}", n, d));
                  }
                  t.expect(!BchCode::make(2, 14, 3) && !BchCode::make(2, 15, 1) && !BchCode::make(2, 15, 16) && !BchCode::make(2, 37, 3), "refused");
              })
        .test("Reed and Solomon",
              [](TestContext& t) {
                  const auto code = reed_solomon_code(8, 3).value();
                  t.expect(code.length() == 7 && code.designed_distance() == 5 && weights(code.linear_code().value()) == Weights{{0, 1}, {5, 147}, {6, 147}, {7, 217}}, "all weights of a code with the greatest distance are known");
                  const Word sent = code.encode(Word{5, 0, 6}).value();
                  t.expect(std::ranges::equal(sent | std::views::drop(4), Word{5, 0, 6}), "the message is seen");
                  Word got = sent;
                  got[1] ^= 3;
                  got[6] ^= 7;
                  t.expect(code.decode(got) == Decoded{.codeword = sent, .errors = {1, 6}}, "two errors");
                  got[0] ^= 1;
                  got[2] ^= 4;
                  t.expect(code.decode(got, std::vector<std::size_t>{0, 1, 2, 6}) == Decoded{.codeword = sent, .errors = {0, 1, 2, 6}} && !code.decode(got, std::vector<std::size_t>{0, 1, 2, 3, 6}), "four erased places");
                  t.expect(!code.decode(got, std::vector<std::size_t>{0, 0}) && !code.decode(got, std::vector<std::size_t>{7}) && !code.decode(Word{1}), "refused");
                  t.expect(reed_solomon_code(256, 223)->designed_distance() == 33 && !reed_solomon_code(8, 7) && !reed_solomon_code(8, 0) && !reed_solomon_code(2, 1), "[255, 223, 33]");
              })
        .test("weights and bounds",
              [](TestContext& t) {
                  t.expect(krawtchouk(2, 4, 2, 2) == big(-2) && krawtchouk(3, 5, 2, 0) == big(40) && krawtchouk(2, 5, 0, 3) == big(1) && !krawtchouk(2, 4, 5, 1), "polynomials");
                  t.expect(dual_weights(2, std::vector<BigInt>{big(1), big(0), big(0), big(7), big(7), big(0), big(0), big(1)}).value().at(4) == big(7) && !dual_weights(2, std::vector<BigInt>{big(1), big(1), big(1)}) && !dual_weights(2, std::vector<BigInt>{}), "duals");
                  t.expect(ball_size(2, 23, 3) == big(2048) && ball_size(3, 2, 9) == big(9) && singleton_bound(8, 7, 5) == big(512) && plotkin_bound(2, 15, 8) == big(16) && !plotkin_bound(2, 16, 8) && gilbert_bound(2, 5, 3) == big(2), "bounds");
                  t.expect(griesmer_bound(2, 12, 8) == 23U && griesmer_bound(2, 5, 16) == 31U && griesmer_bound(3, 6, 5) == 11U && !griesmer_bound(2, 0, 1) && griesmer_bound(2, std::numeric_limits<std::size_t>::max(), 1) == std::uint64_t{std::numeric_limits<std::size_t>::max()} && (sizeof(std::size_t) == 4 || !griesmer_bound(2, std::numeric_limits<std::size_t>::max(), 2)), "lengths");
                  t.expect(!ball_size(1, 3, 1) && !hamming_bound(2, 5, 0) && !singleton_bound(2, 5, 6) && !ball_size(2, 5000, 1), "refused");
              })
        .test("convolutional codes",
              [](TestContext& t) {
                  // The code with the generators 7 and 5 has the free distance 5; 171 and 133 (octal) have 10.
                  const auto small = ConvolutionalCode::make({7, 5}).value();
                  t.expect(small.memory() == 2 && small.encode(Word{1}) == Word{1, 1, 1, 0, 1, 1} && small.encode(Word{}) == Word{0, 0, 0, 0}, "one bit");
                  const auto space = ConvolutionalCode::make({0171, 0133}).value();
                  std::size_t least = 100;
                  for (std::uint32_t m = 1; m < 1024; ++m) {
                      const auto bits = std::views::iota(0, 10) | std::views::transform([&](int i) { return m >> i & 1; }) | std::ranges::to<Word>();
                      least = std::min(least, static_cast<std::size_t>(std::ranges::count(space.encode(bits).value(), 1U)));
                  }
                  t.expect(least == 10, "free distance");
                  Word sent = small.encode(Word{1, 0, 1, 1, 0, 0, 1}).value();
                  sent[2] ^= 1;
                  sent[9] ^= 1;
                  t.expect(small.decode(sent) == Word{1, 0, 1, 1, 0, 0, 1} && !small.decode(Word{1, 0, 1}) && !small.decode(Word{1, 0}), "two errors");
                  t.expect(!ConvolutionalCode::make({}) && !ConvolutionalCode::make({1, 0}) && !ConvolutionalCode::make({1U << 17}) && !small.encode(Word{2}), "refused");
              })
        .run();
}
