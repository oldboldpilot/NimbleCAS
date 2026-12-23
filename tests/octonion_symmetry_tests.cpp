// Tests for nimblecas.octonion_symmetry with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: Baez, The Octonions (e1 e2 = e4 with cycling and doubling of the indices; basic triples; the
// dimension 14 = 6 + 5 + 3 of G2); the articles "Octonion" (480 tables) and "Fano plane" (30 labellings, 168
// collineations) of Wikipedia; Moreno, arXiv:q-alg/9710013 (zero divisors of the sedenions).

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.cayley_dickson_laws;
import nimblecas.octonion_symmetry;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using E = CayleyDickson<BigRational>;
using Terms = std::map<std::size_t, std::int64_t>;

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto element(std::size_t steps, const Terms& terms) -> E {
    const auto a = CayleyDicksonAlgebra::standard(steps).value_or(CayleyDicksonAlgebra{});
    std::vector<BigRational> c(a.dimension());
    for (const auto& [i, v] : terms) {
        if (i < c.size()) {
            c[i] = r(v);
        }
    }
    return E::make(a, std::move(c)).value_or(E{});
}
auto oct(const Terms& terms) -> E { return element(3, terms); }
auto sed(const Terms& terms) -> E { return element(4, terms); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.octonion_symmetry")
        .test("tables",
              [](TestContext& t) {
                  const OctonionTable plain;
                  t.expect_eq(plain.product(1, 2), SignedUnit{1, 3}, "e1 e2 = e3");
                  t.expect_eq(plain.product(6, 5), SignedUnit{1, 3}, "e6 e5 = e3");
                  t.expect_eq(plain.product(5, 5), SignedUnit{-1, 0}, "e5^2 = -1");
                  t.expect_eq(plain.product(0, 5), SignedUnit{1, 5}, "1 e5");
                  t.expect_error(plain.product(8, 1), MathError::domain_error, "index 8");
                  const OctonionTable baez = OctonionTable::cyclic();
                  t.expect_eq(baez.product(1, 2), SignedUnit{1, 4}, "Baez: e1 e2 = e4");
                  for (std::size_t i = 1; i < 8; ++i) {
                      for (std::size_t j = 1; j < 8; ++j) {
                          // Index cycling and doubling, modulo 7 with 7 for 0.
                          const auto next = [](std::size_t k) { return k % 7 + 1; };
                          const auto twice = [](std::size_t k) { return (2 * k - 1) % 7 + 1; };
                          t.with(baez.product(i, j), "a product", [&](const SignedUnit& p) {
                              t.expect(i == j || (baez.product(next(i), next(j)) == SignedUnit{p.sign, next(p.index)} &&
                                                  baez.product(twice(i), twice(j)) == SignedUnit{p.sign, twice(p.index)}),
                                       "Baez: cycling and doubling");
                          });
                      }
                  }
                  t.expect_eq(OctonionTable::make({{{2, 3, 1}, {4, 5, 1}, {7, 6, 1}, {4, 6, 2}, {5, 7, 2}, {4, 7, 3}, {6, 5, 3}}}), plain, "another way to write it");
                  // One line turned round: not alternative.
                  t.expect_error(OctonionTable::make({{{2, 1, 3}, {1, 4, 5}, {1, 7, 6}, {2, 4, 6}, {2, 5, 7}, {3, 4, 7}, {3, 6, 5}}}), MathError::domain_error, "one line turned");
                  t.expect_error(OctonionTable::make({{{1, 2, 3}, {1, 2, 5}, {1, 7, 6}, {2, 4, 6}, {2, 5, 7}, {3, 4, 7}, {3, 6, 5}}}), MathError::domain_error, "a pair on two lines");
                  t.expect_error(OctonionTable::make({{{1, 2, 9}, {1, 4, 5}, {1, 7, 6}, {2, 4, 6}, {2, 5, 7}, {3, 4, 7}, {3, 6, 5}}}), MathError::domain_error, "index 9");
              })
        .test("all_tables",
              [](TestContext& t) {
                  t.expect_eq(fano_planes().size(), 30UZ, "30 planes");
                  const auto tables = octonion_tables();
                  t.expect_eq(tables.size(), 480UZ, "480 tables");
                  t.expect(std::ranges::is_sorted(tables) && std::ranges::contains(tables, OctonionTable{}) && std::ranges::contains(tables, OctonionTable::cyclic()),
                           "in order, with the two named ones");
              })
        .test("conversions",
              [](TestContext& t) {
                  const OctonionTable plain;
                  t.expect_eq(table_conversions(plain, plain).size(), 1344UZ, "1344 = 8 * 168");
                  const UnitMap same = table_conversion(plain, plain);
                  t.expect_eq(convert_units({r(1), r(2), r(3), r(4), r(5), r(6), r(7), r(8)}, same),
                              std::array{r(1), r(2), r(3), r(4), r(5), r(6), r(7), r(8)}, "the identity is the first");
                  std::set<std::array<std::size_t, 8>> collineations;
                  for (const UnitMap& m : table_conversions(plain, plain)) {
                      std::array<std::size_t, 8> to{};
                      std::ranges::transform(m, to.begin(), &SignedUnit::index);
                      collineations.insert(to);
                  }
                  t.expect_eq(collineations.size(), 168UZ, "168 collineations");
                  UnitMap broken = same;
                  broken[1] = broken[2];
                  t.expect_error(convert_units({}, broken), MathError::domain_error, "two units to one");
              })
        .test("automorphisms",
              [](TestContext& t) {
                  const OctonionTriple standard{oct({{1, 1}}), oct({{2, 1}}), oct({{4, 1}})};
                  t.expect_eq(is_basic_triple(standard), true, "e1, e2, e4");
                  t.expect_eq(is_basic_triple({oct({{1, 1}}), oct({{2, 1}}), oct({{3, 1}})}), false, "e3 = e1 e2");
                  t.expect_eq(is_basic_triple({oct({{1, 2}}), oct({{2, 1}}), oct({{4, 1}})}), false, "2 e1");
                  t.expect_eq(is_basic_triple({oct({{1, 1}}), oct({{2, 2}}), oct({{4, 1}})}), false, "2 e2");
                  t.expect_eq(is_basic_triple({oct({{1, 1}}), oct({{2, 1}}), oct({{4, 2}})}), false, "2 e4");
                  t.expect_eq(automorphism_from_triple(standard), BigMatrix::identity(8), "the identity");
                  t.expect_that(automorphism_from_triple({oct({{4, 1}}), oct({{1, -1}}), oct({{7, 1}})}), [](const BigMatrix& m) {
                      const auto o = CayleyDicksonAlgebra::standard(3).value_or(CayleyDicksonAlgebra{});
                      return is_automorphism(o, m) == true && map_element(m, oct({{3, 1}})) == oct({{5, 1}});
                  }, "e3 = e1 e2 -> e4 (-e1) = e5");
                  // u = 1 + e1 + e2 + e4 has u^3 = -8.
                  const E u = oct({{0, 1}, {1, 1}, {2, 1}, {4, 1}});
                  t.expect_eq(u.pow(3), oct({{0, -8}}), "u^3 = -8");
                  t.with(conjugation_automorphism(u), "x -> u x u^-1", [&](const BigMatrix& m) {
                      const auto o = CayleyDicksonAlgebra::standard(3).value_or(CayleyDicksonAlgebra{});
                      t.expect_eq(is_automorphism(o, m), true, "an automorphism");
                      t.expect_eq(m.multiply(m).and_then([&](const BigMatrix& s) { return s.multiply(m); }), BigMatrix::identity(8), "of order 3");
                      t.expect_eq(triple_of_automorphism(m).and_then(automorphism_from_triple), m, "back from its triple");
                  });
                  t.expect_error(conjugation_automorphism(oct({{1, 1}})), MathError::domain_error, "conjugation by e1 is none");
                  t.expect_error(conjugation_automorphism(oct({})), MathError::domain_error, "conjugation by 0");
                  t.expect_error(triple_of_automorphism(BigMatrix::zero(8, 8)), MathError::domain_error, "0");
                  t.expect_error(is_basic_triple({sed({}), sed({}), sed({})}), MathError::domain_error, "sedenions");
              })
        .test("cross_product",
              [](TestContext& t) {
                  t.expect_eq(octonion_cross_product(oct({{1, 1}}), oct({{4, 1}})), oct({{5, 1}}), "e1 x e4 = e5");
                  t.expect_eq(octonion_cross_product(oct({{1, 1}, {2, 1}}), oct({{1, 1}})), oct({{3, -1}}), "(e1 + e2) x e1 = -e3");
                  t.expect_eq(associative_form(oct({{1, 1}}), oct({{2, 1}}), oct({{3, 1}})), r(1), "phi(e1, e2, e3)");
                  t.expect_eq(associative_form(oct({{1, 1}}), oct({{2, 1}}), oct({{4, 1}})), r(0), "phi(e1, e2, e4)");
                  t.expect_error(octonion_cross_product(oct({{0, 1}}), oct({{1, 1}})), MathError::domain_error, "with e0");
              })
        .test("zero_divisors_of_the_sedenions",
              [](TestContext& t) {
                  // x = (e1, e2) = e1 + e10, y = (e4, d), d = (e2 e4) e1^-1 = -e6 e1 = -e7: y = e4 - e15.
                  t.with(zero_product_from_triple({oct({{1, 1}}), oct({{2, 1}}), oct({{4, 1}})}), "e1, e2, e4", [&](const ZeroProduct& p) {
                      t.expect_eq(p.x, sed({{1, 1}, {10, 1}}), "x");
                      t.expect_eq(p.y, sed({{4, 1}, {15, -1}}), "y, as Moreno has it up to the sign");
                      t.expect_eq(p.x.multiply(p.y), sed({}), "x y = 0");
                      t.expect_that(triple_of_zero_product(p), [](const OctonionTriple& back) { return back.c == oct({{4, 1}}); }, "back");
                  });
                  t.expect_error(zero_product_from_triple({oct({{1, 2}}), oct({{2, 1}}), oct({{4, 1}})}), MathError::domain_error, "norms 4 and 1");
                  t.expect_error(zero_product_from_triple({oct({{1, 1}}), oct({{2, 1}}), oct({})}), MathError::domain_error, "c = 0");
                  t.expect_error(triple_of_zero_product({sed({{1, 1}}), sed({{2, 1}})}), MathError::domain_error, "e1 e2 is not 0");
              })
        .run();
}
