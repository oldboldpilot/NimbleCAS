// Tests for nimblecas.cayley_dickson_laws with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: the table of properties in the article "Cayley-Dickson construction" of Wikipedia; Baez, The
// Octonions (dimension 14 of G2); Moreno, arXiv:q-alg/9710013 (annihilators of a multiple of 4
// dimensions, zero divisors of the form e_a + e_b); the numbers of zero products from an independent count
// over all index pairs in Python; the Hilbert symbols of the quaternion algebras by hand.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.cayley_dickson_laws;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Algebra = CayleyDicksonAlgebra;
using E = CayleyDickson<BigRational>;
using enum AlgebraLaw;

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto standard(std::size_t steps) -> Algebra { return Algebra::standard(steps).value_or(Algebra{}); }
auto split(std::size_t steps) -> Algebra { return Algebra::split(steps).value_or(Algebra{}); }
auto with_gammas(std::vector<BigRational> g) -> Algebra { return Algebra::make(std::move(g)).value_or(Algebra{}); }
auto ex(const Algebra& a, const std::map<std::size_t, std::int64_t>& terms) -> E {
    std::vector<BigRational> c(a.dimension());
    for (const auto& [i, v] : terms) {
        if (i < c.size()) {
            c[i] = r(v);
        }
    }
    return E::make(a, std::move(c)).value_or(E{});
}

auto holds(const Algebra& a, AlgebraLaw law, CoefficientField field = CoefficientField::rational) -> Result<bool> {
    return algebra_law(a, law, field).transform([](const LawReport& l) { return l.holds; });
}
// Whether the report has elements that break the law.
auto broken(const Algebra& a, AlgebraLaw law, CoefficientField field = CoefficientField::rational) -> bool {
    return algebra_law(a, law, field)
        .transform([](const LawReport& l) { return !l.holds && !l.counterexample.empty() && !l.reason.empty(); })
        .value_or(false);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.cayley_dickson_laws")
        .test("the_laws_that_are_lost",
              [](TestContext& t) {
                  // The number of steps from which each law fails.
                  const std::map<AlgebraLaw, std::size_t> lost{{ordered, 1},     {commutative, 2}, {associative, 3}, {alternative, 4},
                                                               {moufang, 4},     {composition, 4}, {division, 4},    {flexible, 99},
                                                               {power_associative, 99}};
                  for (const auto& [law, first] : lost) {
                      for (const std::size_t n : {0UZ, 1UZ, 2UZ, 3UZ, 4UZ, 5UZ, 6UZ, 8UZ}) {
                          t.expect_eq(holds(standard(n), law), n < first, std::format("law {} with {} steps", static_cast<int>(law), n));
                          t.expect(n < first || broken(standard(n), law), "elements that break it");
                      }
                  }
                  t.expect_that(algebra_laws(standard(3)), [](const auto& all) { return all.size() == 9 && all.back().law == division && all.back().holds; },
                                "all laws");
              })
        .test("counterexamples",
              [](TestContext& t) {
                  t.expect_that(algebra_law(standard(2), commutative), [](const LawReport& l) {
                      return l.counterexample == std::vector{ex(standard(2), {{1, 1}}), ex(standard(2), {{2, 1}})};
                  }, "i j != j i");
                  t.expect_that(algebra_law(standard(3), associative), [](const LawReport& l) {
                      return l.counterexample == std::vector{ex(standard(3), {{1, 1}}), ex(standard(3), {{2, 1}}), ex(standard(3), {{4, 1}})};
                  }, "(e1 e2) e4 != e1 (e2 e4)");
                  t.expect_that(algebra_law(standard(5), division), [](const LawReport& l) {
                      return l.counterexample.size() == 2 && l.counterexample.front().multiply(l.counterexample.back()) == ex(standard(5), {});
                  }, "zero divisors");
              })
        .test("split_and_general_algebras",
              [](TestContext& t) {
                  t.expect_eq(holds(split(1), division), false, "split-complex numbers");
                  t.expect_eq(holds(split(3), alternative), true, "split-octonions are alternative");
                  t.expect_eq(holds(split(3), composition), true, "and have a multiplicative norm");
                  // Q(sqrt 2) is an ordered field, but R[x]/(x^2 - 2) is not a field.
                  const Algebra root2 = with_gammas({r(2)});
                  t.expect_eq(holds(root2, division), true, "Q(sqrt 2)");
                  t.expect_eq(holds(root2, ordered), true, "Q(sqrt 2) in the real numbers");
                  t.expect_eq(holds(root2, division, CoefficientField::real), false, "R[x]/(x^2 - 2)");
                  t.expect_eq(holds(root2, ordered, CoefficientField::real), false, "has no order");
                  t.expect_that(algebra_law(root2, division, CoefficientField::real), [](const LawReport& l) { return l.counterexample.empty(); },
                                "its zero divisors are irrational");
                  // (2, -1) over Q is split: 1 - 2 + 1 = 0. (2, 5) is a division algebra, as 2 is no square mod 5.
                  t.expect(broken(with_gammas({r(2), r(-1)}), division), "the quaternion algebra (2, -1)");
                  t.expect_eq(holds(with_gammas({r(2), r(5)}), division), true, "the quaternion algebra (2, 5) over Q");
                  t.expect_eq(holds(with_gammas({r(2), r(5)}), division, CoefficientField::real), false, "the same over R");
                  t.expect_eq(holds(with_gammas({r(-2), r(-3), r(-5), r(-7)}), division), false, "dimension 16 with other gammas");
              })
        .test("zero_products",
              [](TestContext& t) {
                  t.expect_that(basis_zero_products(standard(3)), [](const auto& p) { return p.empty(); }, "octonions");
                  t.with(basis_zero_products(standard(4)), "sedenions", [&](const std::vector<ZeroProduct>& p) {
                      t.expect_eq(p.size(), 336UZ, "336 products");
                      t.expect(std::ranges::all_of(p, [](const ZeroProduct& z) { return z.x.multiply(z.y) == ex(standard(4), {}); }), "each is 0");
                      std::set<std::string> left;
                      std::ranges::transform(p, std::inserter(left, left.end()), [](const ZeroProduct& z) { return z.x.to_string(); });
                      t.expect_eq(left.size(), 84UZ, "84 elements");
                      t.expect(left.contains("e1 + e10") && left.contains("e3 + e10"), "the ones of the literature");
                  });
                  t.expect_that(basis_zero_products(standard(5)), [](const auto& p) { return p.size() == 5040; }, "dimension 32");
                  t.expect_that(basis_zero_products(split(3)), [](const auto& p) { return p.size() == 128; }, "split-octonions");
                  t.expect_error(basis_zero_products(standard(6)), MathError::not_implemented, "dimension 64");
                  // 4 is a square: (2 + e1)(2 - e1) = 0.
                  t.expect_that(basis_zero_products(with_gammas({r(4)})), [](const auto& p) {
                      return p.size() == 2 && p.front().x.to_string() == "1 + 1/2 e1" && p.front().y.to_string() == "1 - 1/2 e1";
                  }, "gamma 4");
              })
        .test("annihilators",
              [](TestContext& t) {
                  const E x = ex(standard(4), {{1, 1}, {10, 1}});
                  t.with(left_annihilator(x), "e1 + e10", [&](const std::vector<E>& basis) {
                      t.expect_eq(basis.size(), 4UZ, "4 dimensions");
                      t.expect(std::ranges::all_of(basis, [&](const E& y) { return x.multiply(y) == ex(standard(4), {}); }), "x y = 0");
                  });
                  t.expect_that(right_annihilator(x), [](const auto& basis) { return basis.size() == 4; }, "on the right");
                  t.expect_that(left_annihilator(ex(standard(4), {{1, 1}, {2, 1}})), [](const auto& basis) { return basis.empty(); }, "e1 + e2");
                  t.expect_that(left_annihilator(ex(split(1), {{0, 1}, {1, 1}})), [](const auto& basis) {
                      return basis.size() == 1 && basis.front().multiply(ex(split(1), {{0, 1}, {1, 1}})) == ex(split(1), {});
                  }, "1 + j");
                  t.expect_error(left_annihilator(ex(standard(7), {{1, 1}})), MathError::not_implemented, "dimension 128");
              })
        .test("centre_and_nucleus",
              [](TestContext& t) {
                  using V = std::vector<std::size_t>;
                  t.expect_eq(nucleus_units(standard(2)), V{0, 1, 2, 3}, "quaternions associate");
                  t.expect_eq(centre_units(standard(2)), V{0}, "centre of the quaternions");
                  t.expect_eq(centre_units(standard(1)), V{0, 1}, "complex numbers");
                  t.expect_eq(nucleus_units(standard(3)), V{0}, "nucleus of the octonions");
                  t.expect_eq(nucleus_units(split(5)), V{0}, "dimension 32");
                  t.expect_error(centre_units(standard(7)), MathError::not_implemented, "dimension 128");
              })
        .test("derivations",
              [](TestContext& t) {
                  const std::vector<std::pair<Algebra, std::size_t>> expected{{standard(0), 0}, {standard(1), 0},  {standard(2), 3},
                                                                              {standard(3), 14}, {split(3), 14},   {standard(4), 14},
                                                                              {with_gammas({r(2), r(-3), r(5, 7)}), 14}};
                  for (const auto& [algebra, dimension] : expected) {
                      t.with(derivations(algebra), algebra.name(), [&](const std::vector<BigMatrix>& basis) {
                          t.expect_eq(basis.size(), dimension, "dimension for " + algebra.name());
                          t.expect(std::ranges::all_of(basis, [&](const BigMatrix& d) { return is_derivation(algebra, d) == true; }), "each is a derivation");
                      });
                  }
                  t.expect_that(derivations(standard(5)), [](const auto& basis) { return basis.size() == 14; }, "dimension 32");
                  t.expect_eq(is_derivation(standard(1), BigMatrix::identity(2)), false, "the identity");
                  t.expect_error(is_derivation(standard(2), BigMatrix::identity(3)), MathError::domain_error, "a matrix of another size");
              })
        .test("automorphisms",
              [](TestContext& t) {
                  // Conjugation is an automorphism of the complex numbers; it reverses the products of quaternions.
                  const auto conjugation = [](std::size_t n) {
                      std::vector<std::vector<BigRational>> rows(n, std::vector<BigRational>(n));
                      for (std::size_t i = 0; i < n; ++i) {
                          rows[i][i] = r(i == 0 ? 1 : -1);
                      }
                      return BigMatrix::from_rows(std::move(rows)).value_or(BigMatrix{});
                  };
                  t.expect_eq(is_automorphism(standard(1), conjugation(2)), true, "complex conjugation");
                  t.expect_eq(is_automorphism(standard(2), conjugation(4)), false, "quaternion conjugation");
                  t.expect_eq(is_automorphism(standard(3), BigMatrix::identity(8)), true, "identity");
                  t.expect_eq(is_automorphism(standard(1), BigMatrix::zero(2, 2)), false, "0 is not invertible");
              })
        .run();
}
