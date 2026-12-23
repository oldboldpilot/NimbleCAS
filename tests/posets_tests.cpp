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
auto make(std::size_t n, std::vector<Pair> relations) -> Poset { return Poset::from_relations(n, relations).value(); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.posets")
        .test("an order",
              [](TestContext& t) {
                  // 0 and 1 below 2, 2 below 3 and 4; one relation follows from others.
                  const auto p = make(5, {{0, 2}, {1, 2}, {2, 3}, {2, 4}, {0, 4}, {3, 3}});
                  t.expect(p.covers() == std::vector<Pair>{{0, 2}, {1, 2}, {2, 3}, {2, 4}} && p.at_most(0, 4) == true && p.at_most(4, 0) == false && p.comparable(3, 0) == true && p.comparable(3, 4) == false, "relation");
                  t.expect(p.up_set(2) == Elements{2, 3, 4} && p.down_set(3) == Elements{0, 1, 2, 3} && p.interval(0, 3) == Elements{0, 2, 3} && p.interval(3, 0) == Elements{} && p.minimal() == Elements{0, 1} && p.maximal() == Elements{3, 4}, "sets");
                  t.expect(p.dual().covers() == std::vector<Pair>{{2, 0}, {2, 1}, {3, 2}, {4, 2}} && p.restricted_to(Elements{4, 0})->covers() == std::vector<Pair>{{1, 0}}, "other orders");
                  t.expect(!Poset::from_relations(2, std::vector<Pair>{{0, 1}, {1, 0}}) && !Poset::from_relations(2, std::vector<Pair>{{0, 2}}) && !Poset::from_relations(5000, {}) && !p.at_most(0, 5) && !p.up_set(5) && !p.restricted_to(Elements{1, 1}), "refused");
              })
        .test("subsets",
              [](TestContext& t) {
                  const auto cube = subset_lattice(4).value();
                  t.expect(cube.covers().size() == 32 && longest_chain(cube).size() == 5 && chain_decomposition(cube).antichain.size() == 6 && chain_decomposition(cube).chains.size() == 6, "the middle level is the widest");
                  t.expect(moebius(cube, 0, 15) == big(1) && moebius(cube, 1, 15) == big(-1) && moebius(cube, 15, 0) == big(0), "Moebius function");
                  t.expect(characteristic_polynomial(cube) == bigs({1, -4, 6, -4, 1}) && zeta_polynomial(cube).value().at(4) == BigRational::from_int(1) && zeta_polynomial(cube).value().at(3).is_zero(), "polynomials: (t - 1)^4 and m^4");
                  t.expect(count_linear_extensions(subset_lattice(3).value()) == big(48) && count_linear_extensions(cube) == big(1680384), "linear extensions");
                  t.expect(ideal_lattice(subset_lattice(3).value())->ideals.size() == 20 && ideal_lattice(cube)->ideals.size() == 168, "antichains of subsets");
                  t.expect(examine_lattice(cube) == LatticeReport{.lattice = true, .distributive = true, .modular = true, .complemented = true} && join_irreducible(cube) == Elements{1, 2, 4, 8}, "a Boolean algebra");
                  t.expect(realizer(subset_lattice(3).value())->size() == 3 && chain_counts(subset_lattice(3).value()) == bigs({1, 8, 19, 18, 6}), "dimension and chains");
              })
        .test("divisors and partitions",
              [](TestContext& t) {
                  const auto twelve = divisor_lattice(12).value();  // 1, 2, 3, 4, 6, 12
                  t.expect(moebius_from(twelve, 0) == bigs({1, -1, -1, 0, 1, 0}) && join(twelve, 2, 3).value() == 5U && meet(twelve, 3, 4).value() == 1U, "12");
                  t.expect(examine_lattice(twelve) == LatticeReport{.lattice = true, .distributive = true, .modular = true, .complemented = false} && !divisor_lattice(0), "4 has no complement");
                  const auto bell = partition_lattice(4).value();
                  t.expect(bell.size() == 15 && characteristic_polynomial(bell) == bigs({-6, 11, -6, 1}) && bell.minimal() == Elements{14} && bell.maximal() == Elements{0}, "(t - 1)(t - 2)(t - 3)");
                  t.expect(examine_lattice(bell) == LatticeReport{.lattice = true, .distributive = false, .modular = false, .complemented = true} && examine_lattice(partition_lattice(3).value())->modular, "partitions of three things are modular");
              })
        .test("small lattices",
              [](TestContext& t) {
                  const auto pentagon = make(5, {{0, 1}, {1, 2}, {2, 4}, {0, 3}, {3, 4}});
                  t.expect(examine_lattice(pentagon) == LatticeReport{.lattice = true, .distributive = false, .modular = false, .complemented = true} && !rank_function(pentagon) && !characteristic_polynomial(pentagon), "the pentagon");
                  // Two below two: no joins.
                  const auto crown = make(4, {{0, 2}, {0, 3}, {1, 2}, {1, 3}});
                  t.expect(examine_lattice(crown) == LatticeReport{} && join(crown, 0, 1).value() == std::nullopt && !join(crown, 0, 9), "not a lattice");
                  t.expect(examine_lattice(chain(0).value()) == LatticeReport{} && examine_lattice(chain(1).value())->distributive, "nothing and one element");
              })
        .test("chains and dimension",
              [](TestContext& t) {
                  // 2 by n: the ballot sequences of Catalan.
                  t.expect(count_linear_extensions(product(chain(2).value(), chain(5).value()).value()) == big(42) && realizer(product(chain(2).value(), chain(5).value()).value())->size() == 2, "a ladder");
                  // The standard example: a_i below b_j for i != j has dimension n.
                  std::vector<Pair> relations;
                  for (std::size_t i = 0; i < 4; ++i) {
                      for (std::size_t j = 0; j < 4; ++j) {
                          if (i != j) {
                              relations.emplace_back(i, 4 + j);
                          }
                      }
                  }
                  t.expect(realizer(make(8, relations))->size() == 4 && !realizer(make(8, relations), 5), "the standard example");
                  t.expect(realizer(chain(6).value()).value() == std::vector<Elements>{{0, 1, 2, 3, 4, 5}} && realizer(antichain(5).value())->size() == 2, "chain and antichain");
                  t.expect(levels(make(4, {{0, 1}, {1, 2}})) == std::vector<Elements>{{0, 3}, {1}, {2}} && rank_function(make(3, {{0, 1}})) == std::vector<std::size_t>{0, 1, 0}, "levels");
                  t.expect(zeta_polynomial(chain(3).value()).value() == std::vector<BigRational>{BigRational::from_int(0), BigRational::make(big(1), big(2)).value(), BigRational::make(big(1), big(2)).value()} && !zeta_polynomial(chain(0).value()) && !zeta_polynomial(chain(65).value()), "m (m + 1) / 2 multichains");
              })
        .test("sums and transforms",
              [](TestContext& t) {
                  const auto two = antichain(2).value();
                  t.expect(ordinal_sum(two, two)->covers() == std::vector<Pair>{{0, 2}, {0, 3}, {1, 2}, {1, 3}} && disjoint_sum(chain(2).value(), chain(2).value())->covers() == std::vector<Pair>{{0, 1}, {2, 3}}, "sums");
                  t.expect(zeta_transform(chain(3).value(), bigs({1, 2, 3})) == bigs({1, 3, 6}) && moebius_transform(chain(3).value(), bigs({1, 3, 6})) == bigs({1, 2, 3}) && !zeta_transform(two, bigs({1})) && !moebius_transform(two, {}), "sums along a chain and back");
                  t.expect(!chain(4097) && !subset_lattice(13) && !partition_lattice(8) && !product(chain(100).value(), chain(100).value()) && !ideal_lattice(antichain(13).value()) && !examine_lattice(chain(513).value()) && !realizer(chain(129).value()) && !count_linear_extensions(antichain(19).value()), "too large");
              })
        .run();
}
