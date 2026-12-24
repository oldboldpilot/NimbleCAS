// Known answers for nimblecas.boolean_functions. Sources: OEIS A000372 (monotone functions), A000609
// (threshold functions), A102896 doubled (Horn functions), A109457 (Krom functions); the numbers of
// functions of three variables by circuit size from an independent exhaustive search in Python;
// Bryant's example of a good and a bad order; Lucas numbers for independent sets of a cycle.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.boolean_functions;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::boolean;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// The value in a result that may also be "none", which is an error here.
auto present(const auto& result) {
    return result.and_then([](const auto& found) {
        using Found = std::remove_cvref_t<decltype(*found)>;
        return found ? Result<Found>{*found} : make_error<Found>(MathError::undefined_value);
    });
}

using Counts = std::vector<std::size_t>;

auto function(std::size_t variables, std::size_t number) -> Result<TruthTable> {
    return TruthTable::make(variables).and_then([&](auto f) -> Result<TruthTable> {
        for (std::size_t x = 0; x < f.points(); ++x) {
            f.set(x, (number >> x & 1) != 0);
        }
        return f;
    });
}
// How many functions of 0, 1, 2, ... variables have the property.
auto census(auto property, std::size_t most) -> Counts {
    Counts out;
    for (std::size_t n = 0; n <= most; ++n) {
        std::size_t count = 0;
        for (std::size_t number = 0; number < std::size_t{1} << (std::size_t{1} << n); ++number) {
            count += function(n, number).transform([&](const TruthTable& f) { return property(f); }).value_or(false) ? 1 : 0;
        }
        out.push_back(count);
    }
    return out;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.boolean_functions")
        .test("truth tables",
              [](TestContext& t) {
                  t.with(TruthTable::parse("00010111"), "parse gives a value", [&](const auto& median) {
                      t.expect_that(TruthTable::symmetric(3, Counts{2, 3}), [&](const auto& value) { return value == median && median.count() == 4; }, "median");
                      t.expect(algebraic_normal_form(median).to_string() == "00010110", "xy + xz + yz");
                      t.expect_that(TruthTable::parse("0111"), [&](const auto& value) { return is_self_dual(median) && dual(value).to_string() == "0001"; }, "dual");
                  });
                  t.expect(!TruthTable::parse("001") && !TruthTable::parse("0x") && !TruthTable::parse(""), "parse");
                  t.expect(TruthTable::make(21) == std::unexpected(MathError::overflow) && !TruthTable::variable(2, 2), "refused");
              })
        .test("classes",
              [](TestContext& t) {
                  t.expect(census(is_monotone, 4) == Counts{2, 3, 6, 20, 168}, "A000372");
                  t.expect(census(is_horn, 4) == Counts{2, 4, 14, 122, 4960}, "twice A102896");
                  t.expect(census(is_krom, 4) == Counts{2, 4, 16, 166, 4170}, "A109457");
                  t.expect(census(is_self_dual, 4) == Counts{0, 2, 4, 16, 256}, "self-dual");
                  t.expect(census(is_symmetric, 4) == Counts{2, 4, 8, 16, 32}, "symmetric");
                  t.expect(census(is_affine, 4) == Counts{2, 4, 8, 16, 32}, "affine");
                  t.expect(census([](const TruthTable& f) { return threshold_form(f).transform([](const auto& form) { return form.has_value(); }).value_or(false); }, 3) == Counts{2, 4, 14, 104}, "A000609");
              })
        .test("threshold and Horn clauses",
              [](TestContext& t) {
                  t.with(TruthTable::parse("00010111").and_then([&](const auto& value) { return threshold_form(value); }), "parse gives a value", [&](const auto& form) {
                      t.expect(form == Threshold{.weights = {1, 1, 1}, .threshold = 2}, "median");
                  });
                  const std::vector<HornClause> clauses{{{}, 0}, {{0}, 2}, {{0, 1}, 3}, {{3}, std::nullopt}};
                  t.expect_that(least_model(4, clauses), [&](const auto& value) { return value == std::vector<bool>{true, false, true, false}; }, "chain of conclusions");
                  t.expect_that(least_model(1, std::vector<HornClause>{{{}, 0}, {{0}, std::nullopt}}), [&](const auto& value) { return !value; }, "contradiction");
                  t.expect(!least_model(1, std::vector<HornClause>{{{}, 1}}), "out of range");
              })
        .test("covers",
              [](TestContext& t) {
                  // The cyclic example: six primes, no essential one, three suffice.
                  t.with(TruthTable::make(3), "make gives a value", [&](auto f) {
                      for (const std::size_t x : {0U, 1U, 2U, 5U, 6U, 7U}) {
                          f.set(x, true);
                      }
                      t.expect_that(zip_results(prime_implicants(f), minimal_cover(f)), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return first.size() == 6 && second.size() == 3;
                      }, "cyclic");
                      t.expect(minimal_cover(f).and_then([&](const auto& value) { return table_of(3, value); }) == f, "covers");
                      t.expect(zip_results(function(2, 0b1000), function(2, 0b0110)).and_then(unpacked([](const TruthTable& on, const TruthTable& free) { return minimal_cover(on, free); })) ==
                                   std::vector<Cube>{{.care = 1, .value = 1}}, "free points");
                      t.expect_that(function(2, 0).and_then([&](const auto& value) { return minimal_cover(value); }), [&](const auto& got) {
                          return function(2, 0b1111).and_then([&](const auto& value) { return minimal_cover(value); }) == std::vector<Cube>{{}} && got.empty();
                      }, "constants");
                      t.expect(minimal_cover(f, 2) == std::unexpected(MathError::not_converged), "budget");
                  });
              })
        .test("optimum chains",
              [](TestContext& t) {
                  Counts by_size(5);
                  for (std::size_t number = 0; number < 256; ++number) {
                      t.with(function(3, number).and_then([&](const auto& value) { return optimum_chain(value); }), "function gives a value", [&](const auto& chain) {
                          ++by_size.at(chain.steps.size());
                          t.expect_that(function(3, number), [&](const TruthTable& f) { return evaluate(chain) == f; }, "computes the function");
                      });
                  }
                  t.expect(by_size == Counts{8, 30, 114, 80, 24}, "all functions of three variables");
                  t.with(TruthTable::parse("00010111").and_then([&](const auto& value) { return optimum_chain(value); }), "parse gives a value", [&](const auto& got) {
                      t.expect_eq(got.steps.size(), 4U, "median");
                  });
                  t.expect_that(TruthTable::symmetric(4, Counts{2}), [&](const auto& value) {
                      return optimum_chain(value, 10) == std::unexpected(MathError::not_converged);
                  }, "budget");
              })
        .test("decision diagrams",
              [](TestContext& t) {
                  t.with(TruthTable::parse("00010111"), "parse gives a value", [&](const auto& value) {
                      const auto f = Bdd::from_table(value);
                      t.expect(f.size() == 4 && f.count_solutions() == BigInt::from_i64(4), "median");
                  });
                  // x0 x1 | x2 x3 | x4 x5
                  t.with(Bdd::constant(6, false), "constant gives a value", [&](auto sum) {
                      for (const std::size_t i : {0U, 2U, 4U}) {
                          t.with(zip_results(Bdd::variable(6, i), Bdd::variable(6, i + 1)).and_then(unpacked([&](const auto& first, const auto& second) { return Bdd::apply(Operation::both, first, second); })), "zip_results gives a value", [&](const auto& pair) {
                              t.with(Bdd::apply(Operation::either, sum, pair), "apply gives a value", [&](const auto& value) {
                                  sum = value;
                              });
                          });
                      }
                      t.expect_eq(sum.size(), 6U, "good order");
                      t.with(sum.reordered(Counts{0, 2, 4, 1, 3, 5}), "reordered gives a value", [&](const auto& bad) {
                          t.expect_eq(bad.size(), 14U, "bad order");
                          t.expect_eq(bad.sifted().size(), 6U, "sifting finds a good one");
                          t.expect(!Bdd::apply(Operation::both, sum, bad) && !sum.reordered(Counts{0, 1}), "orders differ");
                      });
                  });
                  // No two neighbours on a cycle of 12.
                  t.with(Bdd::constant(12, true), "constant gives a value", [&](auto free) {
                      for (std::size_t i = 0; i < 12; ++i) {
                          t.with(zip_results(Bdd::variable(12, i), Bdd::variable(12, (i + 1) % 12)).and_then(unpacked([&](const auto& first, const auto& second) { return Bdd::apply(Operation::nand, first, second); })).and_then([&](const auto& value) { return Bdd::apply(Operation::both, free, value); }), "zip_results gives a value", [&](const auto& got) {
                              free = got;
                          });
                      }
                      t.expect(free.count_solutions() == BigInt::from_i64(322), "Lucas number 12");
                      t.with(present(free.best_solution(std::vector<std::int64_t>{5, 10, 5, 1, 1, 1, 1, 1, 1, 1, 1, 1})), "best_solution gives a value", [&](const auto& best) {
                          t.expect(best.at(1) && std::ranges::count(best, true) == 6, "10 and five ones");
                      });
                  });
                  t.expect_that(Bdd::constant(100, true), [&](const auto& value) { return value.count_solutions() == BigInt::from_i64(2).pow(100); }, "2^100");
              })
        .test("families of sets",
              [](TestContext& t) {
                  t.with(Family::from_sets(3, std::vector<ElementSet>{{0, 1}, {1, 2}, {0, 2}}), "from_sets gives a value", [&](const auto& edges) {
                      t.expect(edges.hitting_sets() == edges, "vertex covers of a triangle");
                      t.expect(Family::all_subsets(3).and_then([&](const auto& value) { return value.without(edges); }).and_then([&](const auto& got) { return got.maximal()->sets(); }) == std::vector<ElementSet>{{0, 1, 2}}, "maximal");
                      t.expect_that(edges.joined(edges), [&](const auto& value) {
                          return value.sets() == std::vector<ElementSet>{{0, 1}, {0, 1, 2}, {0, 2}, {1, 2}};
                      }, "join");
                      t.expect(Family::from_sets(3, std::vector<ElementSet>{{0}}).and_then([&](const auto& value) { return edges.divided(value); }).and_then([&](const auto& got) { return got.sets(); }) ==
                                   std::vector<ElementSet>{{1}, {2}}, "quotient");
                      t.expect_that(Family::all_subsets(70), [&](const auto& value) {
                          return value.count() == BigInt::from_i64(2).pow(70) && value.sets() == std::unexpected(MathError::overflow);
                      }, "2^70");
                      t.expect_that(zip_results(Family::none(3), Family::none(4)), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return !edges.divided(first) && !edges.united(second) && !Family::from_sets(1, std::vector<ElementSet>{{1}});
                      }, "refused");
                  });
              })
        .test("limits",
              [](TestContext& t) {
                  t.with(TruthTable::make(2), "make gives a value", [&](auto f) {
                      t.expect(!f.at(4) && !f.set(4, true) && f.set(3, true) && f.at(3) && f.count() == 1, "a point outside");
                  });
                  constexpr std::size_t kMost = Bdd::kMostVariables;
                  const auto refused = std::unexpected(MathError::overflow);
                  t.expect(Bdd::constant(kMost + 1, true) == refused && Bdd::variable(kMost + 1, 0) == refused && Family::none(kMost + 1) == refused &&
                               Family::all_subsets(kMost + 1) == refused && Family::from_sets(kMost + 1, {}) == refused &&
                               least_model((std::size_t{1} << 22) + 1, {}) == refused, "too many variables");
                  // The recursion goes through every level.
                  t.with(Bdd::constant(kMost, true), "constant gives a value", [&](const auto& value) {
                      std::array<Bdd, 2> half{value, value};
                      for (std::size_t i = kMost; i-- > 0;) {
                          t.with(Bdd::variable(kMost, i).and_then([&](const auto& value) { return Bdd::apply(Operation::both, value, half.at(i % 2)); }), "variable gives a value", [&](const auto& got) {
                              half.at(i % 2) = got;
                          });
                      }
                      t.with(Bdd::apply(Operation::both, half.front(), half.back()), "apply gives a value", [&](const auto& all) {
                          t.expect(all.size() == kMost && all.count_solutions() == BigInt::from_i64(1), "deep");
                      });
                  });
                  t.with(Family::all_subsets(kMost), "all_subsets gives a value", [&](const auto& subsets) {
                      t.expect_that(zip_results(subsets.minimal(), subsets.maximal()), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return subsets.met(subsets) == subsets && first.size() == 0 && second.size() == kMost;
                      }, "deep families");
                  });
                  // A set that meets {i, i + 40} for each i has a choice for each: 2^40 in this order.
                  std::vector<ElementSet> pairs;
                  for (std::size_t i = 0; i < 40; ++i) {
                      pairs.push_back({i, i + 40});
                  }
                  t.expect_that(Family::from_sets(80, pairs), [&](const auto& value) { return value.hitting_sets() == refused; }, "too many nodes");
              })
        .test("words",
              [](TestContext& t) {
                  t.expect(magic_mask(5) == 0xFFFFFFFFULL && magic_mask(6) == ~0ULL && magic_mask(7) == ~0ULL, "masks");
                  t.expect(delta_swap(5, ~0ULL, 64) == 5 && delta_swap(5, ~0ULL, -1) == 5, "no such pair");
                  t.expect(ruler(96) == 5 && ruler(0) == 64 && sideways_sum(255) == 8 && reversed_bits(1) == 1ULL << 63, "basic");
                  t.expect(gathered(0b101100, 0b110101) == 0b1010 && scattered(0b1010, 0b110101) == 0b100100, "gather");
                  t.expect(zipped(0x00000001'00000001) == 3 && unzipped(3) == 0x00000001'00000001, "zip");
                  t.expect(next_same_weight(0b0110) == 0b1001 && !next_same_weight(0) && !next_same_weight(1ULL << 63), "Gosper");
                  t.expect(select_one(0b10110, 2) == 4 && !select_one(0b10110, 3), "select");
                  t.expect(zero_bytes(0xFFFFFFFFFF0001FF) == 0x0000000000800000, "zero bytes");
                  t.expect(!PermutationNetwork::make(Counts(64, 0)), "no permutation");
              })
        .test("bytes and bit permutations",
              [](TestContext& t) {
                  t.expect(transposed_8x8(0xFF) == 0x0101010101010101 && transposed_8x8(0x8040201008040201) == 0x8040201008040201 && transposed_8x8(1ULL << 8) == 2, "transposition");
                  t.expect(less_bytes(0x00FF0102807F0505, 0x0100020180800506) == 0x8000800000800080, "bytes without a sign");
                  // The initial permutation of DES, whose tables count bits from 1 on the left, with the worked example of J. O. Grabbe.
                  Counts source(64);
                  for (std::size_t out = 0; std::size_t& from : std::views::reverse(source)) {
                      constexpr std::array<std::size_t, 8> kRows{58, 60, 62, 64, 57, 59, 61, 63};
                      const std::size_t row = out / 8;
                      from = 64 - (kRows[row] - 8 * (out % 8));
                      ++out;
                  }
                  t.with(PermutationNetwork::make(source), "DES", [&](const PermutationNetwork& p) {
                      t.expect(p.permuted(0x0123456789ABCDEF) == 0xCC00CCFFF0AAF0AA && p.inverse(0xCC00CCFFF0AAF0AA) == 0x0123456789ABCDEF, "there and back");
                  });
              })
        .test("operations on diagrams",
              [](TestContext& t) {
                  // Point m has the variable i true if bit i of m is set. The multiplexer: x1 if x0, else x2.
                  const auto x = [](std::size_t i) { return Bdd::variable(3, i); };
                  const auto mux = zip_results(x(0), x(1), x(2)).and_then(unpacked([](const Bdd& a, const Bdd& b, const Bdd& c) { return Bdd::if_then_else(a, b, c); }));
                  const auto text = [](const Result<Bdd>& f) { return f.and_then([](const Bdd& g) { return g.to_table(); }).transform([](const TruthTable& g) { return g.to_string(); }); };
                  t.expect(text(mux) == "00011011", "multiplexer");
                  const auto each = [&](std::vector<std::size_t> v) { return text(mux.and_then([&](const Bdd& f) { return f.for_all(v); })); };
                  t.expect(each({1}) == "00001010" && each({1, 2}) == "00000000" && each({}) == "00011011" && each({3}) == std::unexpected(MathError::domain_error), "for all");
                  const auto put = [&](std::size_t v, std::size_t by) { return text(zip_results(mux, x(by)).and_then(unpacked([&](const Bdd& f, const Bdd& g) { return f.composed(v, g); }))); };
                  t.expect(put(2, 1) == "00110011" && put(0, 1) == "00111111" && put(3, 1) == std::unexpected(MathError::domain_error), "one variable for another");
                  t.expect(Bdd::constant(21, true).and_then([](const Bdd& f) { return f.to_table(); }) == std::unexpected(MathError::overflow), "too large for a table");
                  t.expect(TruthTable::parse("00110011").transform([](const TruthTable& f) { return depends_on(f, 1) && !depends_on(f, 0) && !depends_on(f, 2) && !depends_on(f, 3); }) == true, "depends on x1 only");
              })
        .test("families without parts of others",
              [](TestContext& t) {
                  const auto family = [](std::vector<ElementSet> sets) { return Family::from_sets(3, sets); };
                  const auto all = family({{0, 1}, {1, 2}, {2}, {0}, {}});
                  const auto left = [&](std::vector<ElementSet> others, bool above) {
                      return zip_results(all, family(others)).and_then(unpacked([&](const Family& f, const Family& g) { return above ? f.not_containing(g) : f.not_within(g); })).and_then([](const Family& f) { return f.sets(); });
                  };
                  using Sets = std::vector<ElementSet>;
                  t.expect(left({{1}}, true) == Sets{{}, {0}, {2}} && left({{0}, {1, 2}}, true) == Sets{{}, {2}} && left({{}}, true) == Sets{} && left({}, true) == all.and_then([](const Family& f) { return f.sets(); }), "containing none");
                  t.expect(left({{0, 1}}, false) == Sets{{1, 2}, {2}} && left({{0, 1, 2}}, false) == Sets{} && left({{}}, false) == Sets{{0}, {0, 1}, {1, 2}, {2}}, "contained in none");
              })
        .run();
}
