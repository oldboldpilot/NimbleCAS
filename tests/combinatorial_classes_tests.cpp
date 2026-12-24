// Tests for nimblecas.combinatorial_classes, with sequences of the On-Line Encyclopedia of Integer Sequences.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.combinatorial_classes;
import nimblecas.bigint;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::classes;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto is(const Result<std::vector<BigInt>>& got, std::initializer_list<std::int64_t> want) -> bool {
    return got && std::ranges::equal(*got, want, {}, {}, [](std::int64_t x) { return BigInt::from_i64(x); });
}
auto near(double a, double b) -> bool { return std::abs(a - b) <= 1e-13 * std::abs(b); }

}  // namespace

auto main() -> int {
    const auto z = Construction::atom();
    const auto t = Construction::name("T");
    return TestSuite("nimblecas.combinatorial_classes")
        .test("without labels",
              [&](TestContext& c) {
                  const auto partitions = z.sequence().sizes(1).multiset();
                  c.expect(is(count_objects(partitions, 9), {1, 1, 2, 3, 5, 7, 11, 15, 22, 30}), "A000041, partitions");
                  c.expect(is(count_objects(z.sequence().sizes(1).powerset(), 9), {1, 1, 1, 2, 2, 3, 4, 5, 6, 8}), "A000009, different parts");
                  c.expect(is(count_objects((z + z).cycle(), 8), {0, 2, 3, 4, 6, 8, 14, 20, 36}), "A000031, necklaces");
                  const std::vector<Equation> rooted{{.name = "T", .construction = z * t.multiset()}};
                  c.expect(is(count_objects(rooted, 8), {0, 1, 1, 2, 4, 9, 20, 48, 115}), "A000081, rooted trees");
                  const std::vector<Equation> identity{{.name = "T", .construction = z * t.powerset()}};
                  c.expect(is(count_objects(identity, 9), {0, 1, 1, 1, 2, 3, 6, 12, 25, 52}), "A004111, without symmetry");
                  const std::vector<Equation> binary{{.name = "T", .construction = Construction::empty() + z * t * t}};
                  c.expect(is(count_objects(binary, 6), {1, 1, 2, 5, 14, 42, 132}), "A000108, Catalan");
              })
        .test("with labels",
              [&](TestContext& c) {
                  c.expect(is(count_objects(z.multiset().sizes(1).multiset(), 6, Labels::with), {1, 1, 2, 5, 15, 52, 203}), "A000110, Bell");
                  c.expect(is(count_objects(z.cycle().sizes(2).powerset(), 6, Labels::with), {1, 0, 1, 2, 9, 44, 265}), "A000166, no fixed point");
                  c.expect(is(count_objects(z.multiset().sizes(1).sequence(), 5, Labels::with), {1, 1, 3, 13, 75, 541}), "A000670, weak orders");
                  c.expect(is(count_objects(std::vector<Equation>{{.name = "T", .construction = z * t.multiset()}}, 6, Labels::with), {0, 1, 2, 9, 64, 625, 7776}), "A000169, Cayley");
                  c.expect(is(count_objects(z.sizes(1, 1) * z, 3, Labels::with), {0, 0, 2, 0}), "pairs");
              })
        .test("refused",
              [&](TestContext& c) {
                  using Equations = std::vector<Equation>;
                  const auto e = Construction::empty();
                  c.expect(!count_objects(e.sequence(), 3) && !count_objects(t, 3) && !count_objects(Equations{}, 3) && !count_objects(Equations{{.name = "T", .construction = e + t}}, 0), "infinite");
                  c.expect(!count_objects(Equations{{.name = "T", .construction = e}, {.name = "T", .construction = e}}, 3) && !count_objects(Equations{{.name = "A", .construction = t}}, 3) && !count_objects(z, 257) && is(count_objects(Equations{{.name = "T", .construction = t}}, 1), {0, 0}), "names");
              })
        .test("growth",
              [&](TestContext& c) {
                  const double root = std::sqrt(5.0);
                  c.with(sequence_growth(std::vector{0.0, 1.0, 1.0}), "sequence_growth gives a value", [&](const auto& fibonacci) {
                      c.expect(near(fibonacci.base, (1 + root) / 2) && near(fibonacci.constant, (1 + root) / 2 / root) && fibonacci.exponent == 0.0, "Fibonacci");
                  });
                  c.with(tree_growth(std::vector{1.0, 2.0, 1.0}), "tree_growth gives a value", [&](const auto& catalan) {
                      c.expect(near(catalan.base, 4.0) && near(catalan.constant, 1.0 / std::sqrt(std::numbers::pi)) && catalan.exponent == -1.5, "Catalan");
                  });
                  // Motzkin numbers, A001006: 3^n sqrt(27 / (4 pi n^3)) with n + 1 nodes.
                  c.with(tree_growth(std::vector{1.0, 1.0, 1.0}), "tree_growth gives a value", [&](const auto& motzkin) {
                      c.expect(near(motzkin.base, 3.0) && near(motzkin.constant * 3.0, std::sqrt(27.0 / 4.0 / std::numbers::pi)), "Motzkin");
                  });
                  c.expect(!sequence_growth(std::vector{0.0, 0.0, 1.0}) && !sequence_growth(std::vector{1.0, 1.0}) && !tree_growth(std::vector{1.0, 0.0, 1.0}) && !tree_growth(std::vector{1.0, 1.0}) && !tree_growth(std::vector{0.0, 1.0, 1.0}), "refused");
              })
        .run();
}
