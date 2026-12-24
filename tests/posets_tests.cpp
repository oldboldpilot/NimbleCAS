// Tests for nimblecas.posets. The values are standard: Stanley, Enumerative Combinatorics, volume 1,
// chapter 3, for Moebius functions and zeta polynomials; the numbers of antichains of subsets are
// those of Dedekind (OEIS A000372), of linear extensions of subset lattices A046873.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.posets;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::posets;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto big(std::int64_t x) -> BigInt { return BigInt::from_i64(x); }
auto bigs(std::initializer_list<std::int64_t> x) -> std::vector<BigInt> { return x | std::views::transform(big) | std::ranges::to<std::vector<BigInt>>(); }
auto make(std::size_t n, std::vector<Pair> relations) -> Poset { return Poset::from_relations(n, relations).transform([&](const auto& value) -> Poset { return value; }).value_or(Poset{}); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.posets")
        .test("an order",
              [](TestContext& t) {
                  // 0 and 1 below 2, 2 below 3 and 4; one relation follows from others.
                  const auto p = make(5, {{0, 2}, {1, 2}, {2, 3}, {2, 4}, {0, 4}, {3, 3}});
                  t.expect(p.covers() == std::vector<Pair>{{0, 2}, {1, 2}, {2, 3}, {2, 4}} && p.at_most(0, 4) == true && p.at_most(4, 0) == false && p.comparable(3, 0) == true && p.comparable(3, 4) == false, "relation");
                  t.expect(p.up_set(2) == Elements{2, 3, 4} && p.down_set(3) == Elements{0, 1, 2, 3} && p.interval(0, 3) == Elements{0, 2, 3} && p.interval(3, 0) == Elements{} && p.minimal() == Elements{0, 1} && p.maximal() == Elements{3, 4}, "sets");
                  t.expect_that(p.restricted_to(Elements{4, 0}), [&](const auto& value) {
                      return p.dual().covers() == std::vector<Pair>{{2, 0}, {2, 1}, {3, 2}, {4, 2}} && value.covers() == std::vector<Pair>{{1, 0}};
                  }, "other orders");
                  t.expect(!Poset::from_relations(2, std::vector<Pair>{{0, 1}, {1, 0}}) && !Poset::from_relations(2, std::vector<Pair>{{0, 2}}) && !Poset::from_relations(5000, {}) && !p.at_most(0, 5) && !p.up_set(5) && !p.restricted_to(Elements{1, 1}), "refused");
              })
        .test("subsets",
              [](TestContext& t) {
                  t.with(subset_lattice(4), "subset_lattice gives a value", [&](const auto& cube) {
                      t.expect(cube.covers().size() == 32 && longest_chain(cube).size() == 5 && chain_decomposition(cube).antichain.size() == 6 && chain_decomposition(cube).chains.size() == 6, "the middle level is the widest");
                      t.expect(moebius(cube, 0, 15) == big(1) && moebius(cube, 1, 15) == big(-1) && moebius(cube, 15, 0) == big(0), "Moebius function");
                      t.expect_that(zeta_polynomial(cube), [&](const auto& value) {
                          return characteristic_polynomial(cube) == bigs({1, -4, 6, -4, 1}) && value.at(4) == BigRational::from_int(1) && value.at(3).is_zero();
                      }, "polynomials: (t - 1)^4 and m^4");
                      t.expect_that(subset_lattice(3), [&](const auto& value) {
                          return count_linear_extensions(value) == big(48) && count_linear_extensions(cube) == big(1680384);
                      }, "linear extensions");
                      t.expect_that(zip_results(subset_lattice(3).and_then([&](const auto& value) { return ideal_lattice(value); }), ideal_lattice(cube)), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return first.ideals.size() == 20 && second.ideals.size() == 168;
                      }, "antichains of subsets");
                      t.expect(examine_lattice(cube) == LatticeReport{.lattice = true, .distributive = true, .modular = true, .complemented = true} && join_irreducible(cube) == Elements{1, 2, 4, 8}, "a Boolean algebra");
                  });
                  t.expect_that(zip_results(subset_lattice(3).and_then([&](const auto& value) { return realizer(value); }), subset_lattice(3)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first.size() == 3 && chain_counts(second) == bigs({1, 8, 19, 18, 6});
                  }, "dimension and chains");
              })
        .test("divisors and partitions",
              [](TestContext& t) {
                  t.with(divisor_lattice(12), "divisor_lattice gives a value", [&](const auto& twelve) {  // 1, 2, 3, 4, 6, 12
                      t.expect_that(zip_results(join(twelve, 2, 3), meet(twelve, 3, 4)), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return moebius_from(twelve, 0) == bigs({1, -1, -1, 0, 1, 0}) && first == 5U && second == 1U;
                      }, "12");
                      t.expect(examine_lattice(twelve) == LatticeReport{.lattice = true, .distributive = true, .modular = true, .complemented = false} && !divisor_lattice(0), "4 has no complement");
                  });
                  t.with(partition_lattice(4), "partition_lattice gives a value", [&](const auto& bell) {
                      t.expect(bell.size() == 15 && characteristic_polynomial(bell) == bigs({-6, 11, -6, 1}) && bell.minimal() == Elements{14} && bell.maximal() == Elements{0}, "(t - 1)(t - 2)(t - 3)");
                      t.expect_that(partition_lattice(3).and_then([&](const auto& value) { return examine_lattice(value); }), [&](const auto& got) {
                          return examine_lattice(bell) == LatticeReport{.lattice = true, .distributive = false, .modular = false, .complemented = true} && got.modular;
                      }, "partitions of three things are modular");
                  });
              })
        .test("small lattices",
              [](TestContext& t) {
                  const auto pentagon = make(5, {{0, 1}, {1, 2}, {2, 4}, {0, 3}, {3, 4}});
                  t.expect(examine_lattice(pentagon) == LatticeReport{.lattice = true, .distributive = false, .modular = false, .complemented = true} && !rank_function(pentagon) && !characteristic_polynomial(pentagon), "the pentagon");
                  // Two below two: no joins.
                  const auto crown = make(4, {{0, 2}, {0, 3}, {1, 2}, {1, 3}});
                  t.expect_that(join(crown, 0, 1), [&](const auto& value) {
                      return examine_lattice(crown) == LatticeReport{} && value == std::nullopt && !join(crown, 0, 9);
                  }, "not a lattice");
                  t.expect_that(zip_results(chain(0), chain(1).and_then([&](const auto& value) { return examine_lattice(value); })), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return examine_lattice(first) == LatticeReport{} && second.distributive;
                  }, "nothing and one element");
              })
        .test("chains and dimension",
              [](TestContext& t) {
                  // 2 by n: the ballot sequences of Catalan.
                  t.expect_that(zip_results(zip_results(chain(2), chain(5)).and_then(unpacked([&](const auto& first, const auto& second) { return product(first, second); })), zip_results(chain(2), chain(5)).and_then(unpacked([&](const auto& first, const auto& second) { return product(first, second); })).and_then([&](const auto& value) { return realizer(value); })), [&](const auto& made) {
                      const auto& [first_value, second_value] = made;
                      return count_linear_extensions(first_value) == big(42) && second_value.size() == 2;
                  }, "a ladder");
                  // The standard example: a_i below b_j for i != j has dimension n.
                  std::vector<Pair> relations;
                  for (std::size_t i = 0; i < 4; ++i) {
                      for (std::size_t j = 0; j < 4; ++j) {
                          if (i != j) {
                              relations.emplace_back(i, 4 + j);
                          }
                      }
                  }
                  t.expect_that(realizer(make(8, relations)), [&](const auto& value) {
                      return value.size() == 4 && !realizer(make(8, relations), 5);
                  }, "the standard example");
                  t.expect_that(antichain(5).and_then([&](const auto& value) { return realizer(value); }), [&](const auto& got) {
                      return chain(6).and_then([&](const auto& value) { return realizer(value); }) == std::vector<Elements>{{0, 1, 2, 3, 4, 5}} && got.size() == 2;
                  }, "chain and antichain");
                  t.expect(levels(make(4, {{0, 1}, {1, 2}})) == std::vector<Elements>{{0, 3}, {1}, {2}} && rank_function(make(3, {{0, 1}})) == std::vector<std::size_t>{0, 1, 0}, "levels");
                  t.expect_that(zip_results(chain(3).and_then([&](const auto& value) { return zeta_polynomial(value); }), BigRational::make(big(1), big(2)), chain(0), chain(65)), [&](const auto& made) {
                      const auto& [first, second, third, fourth] = made;
                      return first == std::vector<BigRational>{BigRational::from_int(0), second, second} && !zeta_polynomial(third) && !zeta_polynomial(fourth);
                  }, "m (m + 1) / 2 multichains");
              })
        .test("sums and transforms",
              [](TestContext& t) {
                  t.with(antichain(2), "antichain gives a value", [&](const auto& two) {
                      t.expect_that(zip_results(ordinal_sum(two, two), chain(2).and_then([&](const auto& value) { return disjoint_sum(value, value); })), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return first.covers() == std::vector<Pair>{{0, 2}, {0, 3}, {1, 2}, {1, 3}} && second.covers() == std::vector<Pair>{{0, 1}, {2, 3}};
                      }, "sums");
                      t.expect_that(chain(3), [&](const auto& value) {
                          return zeta_transform(value, bigs({1, 2, 3})) == bigs({1, 3, 6}) && moebius_transform(value, bigs({1, 3, 6})) == bigs({1, 2, 3}) && !zeta_transform(two, bigs({1})) && !moebius_transform(two, {});
                      }, "sums along a chain and back");
                  });
                  t.expect_that(zip_results(chain(100), antichain(13), chain(513), chain(129), antichain(19)), [&](const auto& made) {
                      const auto& [first, second, third, fourth, fifth] = made;
                      return !chain(4097) && !subset_lattice(13) && !partition_lattice(8) && !product(first, first) && !ideal_lattice(second) && !examine_lattice(third) && !realizer(fourth) && !count_linear_extensions(fifth);
                  }, "too large");
              })
        .run();
}
