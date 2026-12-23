// Tests for nimblecas.designs. Parameters and existence results are those of Beth, Jungnickel and Lenz,
// Design Theory; the Witt design on 24 points comes from the words of weight 8 of the Golay code.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.coding_theory;
import nimblecas.designs;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::designs;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Count = std::optional<std::uint64_t>;
using Set = std::vector<std::uint64_t>;

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.designs")
        .test("the plane of order 2",
              [](TestContext& t) {
                  const auto fano = projective_geometry(2, 2, 1).value();
                  t.expect(fano.points == 7 && fano.blocks.size() == 7 && block_size(fano) == 3U && balance(fano, 1).value() == Count{3} && balance(fano, 2).value() == Count{1} && balance(fano, 3).value() == Count{}, "2-(7, 3, 1)");
                  t.expect(balance(dual(fano).value(), 2).value() == Count{1} && balance(complement(fano).value(), 2).value() == Count{2} && derived(fano, 3)->blocks.size() == 3 && residual(fano, 3)->blocks.size() == 4, "other designs from it");
                  t.expect(develop(7, std::vector<Set>{{1, 2, 4}})->blocks.front() == Block{1, 2, 4} && balance(develop(7, std::vector<Set>{{1, 2, 4}}).value(), 2).value() == Count{1}, "from a difference set");
                  t.expect(!balance({.points = 2, .blocks = {{0, 2}}}, 1) && !balance({.points = 3, .blocks = {{1, 0}}}, 1) && !balance(fano, 8) && !derived(fano, 7) && !residual({.points = 0, .blocks = {}}, 0) && !block_size({.points = 2, .blocks = {{0}, {0, 1}}}), "refused");
              })
        .test("geometries",
              [](TestContext& t) {
                  const auto plane = projective_geometry(2, 4, 1).value();
                  t.expect(plane.points == 21 && block_size(plane) == 5U && balance(plane, 2).value() == Count{1}, "order 4");
                  const auto space = projective_geometry(3, 2, 1).value();
                  t.expect(space.points == 15 && space.blocks.size() == 35 && balance(space, 2).value() == Count{1} && balance(projective_geometry(3, 2, 2).value(), 2).value() == Count{3}, "lines and planes of a space");
                  const auto affine = affine_geometry(2, 3, 1).value();
                  t.expect(affine.points == 9 && affine.blocks.size() == 12 && balance(affine, 2).value() == Count{1} && affine.blocks.front() == Block{0, 1, 2}, "order 3");
                  t.expect(balance(affine_geometry(4, 2, 2).value(), 3).value() == Count{1} && affine_geometry(3, 2, 2)->blocks.size() == 14, "over two elements the planes are a 3-design");
                  t.expect(!projective_geometry(2, 6, 1) && !projective_geometry(2, 2, 3) && !affine_geometry(1, 2, 2) && !projective_geometry(3, 256, 1) && !affine_geometry(100, 2, 1), "refused");
              })
        .test("the design of Witt",
              [](TestContext& t) {
                  const auto code = codes::golay_code_binary()->extended().value();
                  Design witt{.points = 24, .blocks = {}};
                  for (std::uint32_t m = 0; m < 4096; ++m) {
                      const auto message = std::views::iota(0, 12) | std::views::transform([&](int i) { return m >> i & 1; }) | std::ranges::to<codes::Word>();
                      const auto word = code.encode(message).value();
                      if (std::ranges::count(word, 1U) == 8) {
                          witt.blocks.push_back(std::views::iota(std::size_t{0}, std::size_t{24}) | std::views::filter([&](std::size_t i) { return word.at(i) == 1; }) | std::ranges::to<Block>());
                      }
                  }
                  t.expect(witt.blocks.size() == 759 && balance(witt, 5).value() == Count{1} && balance(derived(witt, 0).value(), 4).value() == Count{1}, "5-(24, 8, 1)");
              })
        .test("which symmetric designs",
              [](TestContext& t) {
                  t.expect(symmetric_design_possible(7, 3, 1) == true && symmetric_design_possible(22, 7, 2) == false && symmetric_design_possible(29, 8, 2) == false && symmetric_design_possible(43, 7, 1) == false, "(22, 7, 2), (29, 8, 2) and the plane of order 6 do not exist");
                  t.expect(symmetric_design_possible(111, 11, 1) == true && symmetric_design_possible(211, 15, 1) == false && symmetric_design_possible(37, 9, 2) == true && symmetric_design_possible(16, 6, 2) == true && symmetric_design_possible(8, 3, 1) == false, "order 10 passes, order 14 does not");
                  t.expect(!symmetric_design_possible(3, 3, 1) && !symmetric_design_possible(7, 3, 0) && !symmetric_design_possible(std::uint64_t{1} << 40, 3, 1), "refused");
              })
        .test("difference sets",
              [](TestContext& t) {
                  t.expect(difference_count(13, Set{0, 1, 3, 9}).value() == Count{1} && difference_count(13, Set{0, 1, 3, 8}).value() == Count{} && !difference_count(5, Set{1, 1}) && !difference_count(5, Set{5}), "counts");
                  t.expect(find_difference_set(13, 4, 1).value() == Set{0, 1, 3, 9} && find_difference_set(21, 5, 1).value() == Set{0, 1, 4, 14, 16} && find_difference_set(43, 7, 1).value() == std::nullopt && find_difference_set(11, 5, 2).value() == Set{0, 1, 2, 4, 7}, "search");
                  t.expect(!find_difference_set(21, 5, 1, 3) && !find_difference_set(5, 0, 1) && !find_difference_set(5, 6, 1), "refused");
                  for (const auto& [n, q] : std::vector<std::pair<std::size_t, std::uint64_t>>{{2, 2}, {2, 3}, {2, 9}, {3, 3}, {4, 2}, {1, 5}}) {
                      const auto set = singer_difference_set(n, q).value();
                      const std::uint64_t v = projective_geometry(n, q, 0)->points;
                      t.expect(difference_count(v, set)->has_value() && set.size() * (set.size() - 1) == **difference_count(v, set) * (v - 1), std::format("Singer {} {}", n, q));
                  }
                  t.expect(paley_difference_set(11).value() == Set{1, 3, 4, 5, 9} && difference_count(11, Set{1, 3, 4, 5, 9}).value() == Count{2} && !paley_difference_set(13) && !paley_difference_set(15), "squares");
              })
        .test("triples",
              [](TestContext& t) {
                  for (const std::size_t v : {1U, 3U, 7U, 9U, 13U, 15U, 19U, 21U, 25U, 27U}) {
                      const auto s = steiner_triple_system(v).value();
                      t.expect(s.blocks.size() == v * (v - 1) / 6 && (v < 3 || balance(s, 2).value() == Count{1}), std::format("{}", v));
                  }
                  t.expect(!steiner_triple_system(5) && !steiner_triple_system(1501) && !steiner_triple_system(0), "refused");
              })
        .test("Hadamard matrices",
              [](TestContext& t) {
                  std::vector<std::size_t> missing;
                  for (std::size_t n = 4; n <= 200; n += 4) {
                      const auto h = hadamard_matrix(n);
                      if (!h) {
                          missing.push_back(n);
                      } else {
                          t.expect(is_hadamard(*h) && std::ranges::all_of(h->front(), [](int x) { return x == 1; }), std::format("{}", n));
                      }
                  }
                  t.expect(missing == std::vector<std::size_t>{92, 116, 156, 172, 184, 188}, "the orders that need other constructions");
                  t.expect(hadamard_matrix(1)->size() == 1 && hadamard_matrix(2).value() == SignMatrix{{1, 1}, {1, -1}} && !hadamard_matrix(6) && !hadamard_matrix(0) && !hadamard_matrix(4096) && !is_hadamard({{1, 1}, {1, 1}}) && !is_hadamard({}), "small ones");
                  const auto d = hadamard_design(hadamard_matrix(12).value()).value();
                  t.expect(d.points == 11 && block_size(d) == 5U && balance(d, 2).value() == Count{2} && !hadamard_design(hadamard_matrix(4).value()), "2-(11, 5, 2)");
              })
        .run();
}
