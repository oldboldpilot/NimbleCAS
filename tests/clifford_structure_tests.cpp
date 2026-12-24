// Tests for nimblecas.clifford_structure with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: the tables of the article "Classification of Clifford algebras" of Wikipedia (v^2 = Q(v), p - q modulo 8);
// table 2 of Baez, The Octonions, for Cl(0, n); the numbers of Radon and Hurwitz; the rest worked by hand.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_structure;
import nimblecas.hypercomplex;
import nimblecas.hypercomplex.signature;
import nimblecas.quaternion;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using E = CliffordElement<BigRational>;
using Q = Quaternion<BigRational>;
using M = QuaternionMatrix<BigRational>;

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto name(std::size_t p, std::size_t q, std::size_t z = 0) -> std::string {
    return clifford_type({p, q, z}).transform([](const MatrixAlgebraType& t) { return t.to_string(); }).value_or("none");
}
auto q(std::int64_t w, std::int64_t x = 0, std::int64_t y = 0, std::int64_t z = 0) -> Q { return Q::make(r(w), r(x), r(y), r(z)).value_or(Q{}); }
auto matrix(std::vector<std::vector<Q>> rows) -> M { return M::from_rows(std::move(rows)).value_or(M{}); }
auto element(Signature s, const std::map<std::uint32_t, std::int64_t>& terms) -> E {
    std::map<std::uint32_t, BigRational> exact;
    for (const auto& [m, v] : terms) {
        exact.emplace(m, r(v));
    }
    return CliffordAlgebra::make(s).and_then([&](const CliffordAlgebra& a) { return E::from_terms(a, exact); }).value_or(E{});
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.clifford_structure")
        .test("classification",
              [](TestContext& t) {
                  // Baez, table 2, and the period 8.
                  const std::vector<std::string> negative{"M(1, R)", "M(1, C)", "M(1, H)", "M(1, H) + M(1, H)", "M(2, H)",
                                                          "M(4, C)", "M(8, R)", "M(8, R) + M(8, R)", "M(16, R)"};
                  for (std::size_t n = 0; n < negative.size(); ++n) {
                      t.expect_eq(name(0, n), negative[n], std::format("Cl(0, {})", n));
                  }
                  const std::vector<std::string> positive{"M(1, R)", "M(1, R) + M(1, R)", "M(2, R)", "M(2, C)", "M(2, H)",
                                                          "M(2, H) + M(2, H)", "M(4, H)", "M(8, C)", "M(16, R)"};
                  for (std::size_t n = 0; n < positive.size(); ++n) {
                      t.expect_eq(name(n, 0), positive[n], std::format("Cl({}, 0)", n));
                  }
                  t.expect_eq(name(1, 3), "M(2, H)", "Cl(1, 3)");
                  t.expect_eq(name(3, 1), "M(4, R)", "Cl(3, 1)");
                  t.expect_eq(name(4, 1), "M(4, C)", "Cl(4, 1), the conformal algebra");
                  t.expect_eq(name(3, 0, 1), "M(2, C)", "Cl(3, 0, 1) without its nilpotent ideal");
                  t.expect_error(clifford_type({61, 0, 0}), MathError::domain_error, "61 generators");
                  t.expect_error(clifford_type({std::numeric_limits<std::size_t>::max(), 1, 0}), MathError::domain_error, "too many");
                  t.expect_that(complex_clifford_type(4), [](const auto& c) { return c.to_string() == "M(4, C)"; }, "complex, 4 generators");
                  t.expect_that(complex_clifford_type(5), [](const auto& c) { return c.to_string() == "M(4, C) + M(4, C)"; }, "complex, 5 generators");
                  t.expect_error(complex_clifford_type(61), MathError::domain_error, "complex, 61 generators");
                  // The even part of Cl(3, 0) is the quaternions, that of Cl(1, 3) M(2, C), that of Cl(3, 0) as of Cl(0, 3).
                  t.expect_that(even_clifford_type({3, 0, 0}), [](const auto& c) { return c.to_string() == "M(1, H)"; }, "even part of Cl(3, 0)");
                  t.expect_that(even_clifford_type({1, 3, 0}), [](const auto& c) { return c.to_string() == "M(2, C)"; }, "even part of Cl(1, 3)");
                  t.expect_error(even_clifford_type({0, 0, 2}), MathError::domain_error, "even part of a Grassmann algebra");
              })
        .test("spinor_modules",
              [](TestContext& t) {
                  t.with(spinor_module({3, 1, 0}), "Cl(3, 1)", [&](const SpinorModule& s) {
                      // k = q - r(q - p) = 1 - r(-2) = 1 - (r(6) - 4) = 2.
                      t.expect_eq(s.commuting.size(), 2UZ, "two commuting blades");
                      t.expect_eq(s.idempotent.multiply(s.idempotent), s.idempotent, "f f = f");
                      t.expect_eq(s.idempotent.coefficients().front(), r(1, 4), "1/4 + ...");
                      t.expect(s.ring == DivisionRing::real && s.ring_units.size() == 1 && s.basis.size() == 4, "4 dimensions over R");
                  });
                  t.with(spinor_module({1, 3, 0}), "Cl(1, 3)", [&](const SpinorModule& s) {
                      t.expect(s.ring == DivisionRing::quaternion && s.ring_units.size() == 4 && s.basis.size() == 2, "2 dimensions over H");
                      t.expect_eq(s.ring_units[1].multiply(s.ring_units[2]), s.ring_units[3], "i j = k");
                  });
                  t.with(primitive_idempotents({3, 0, 0}), "Cl(3, 0)", [&](const std::vector<E>& f) {
                      t.expect_eq(f.size(), 2UZ, "two idempotents");
                      t.expect_eq(f.front().add(f.back()), element({3, 0, 0}, {{0, 1}}), "with the sum 1");
                      t.expect_eq(f.front().multiply(f.back()), element({3, 0, 0}, {}), "and the product 0");
                  });
                  t.expect_error(spinor_module({1, 0, 1}), MathError::domain_error, "a null generator");
              })
        .test("quaternions_as_a_clifford_algebra",
              [](TestContext& t) {
                  t.with(CliffordRepresentation::make({0, 2, 0}), "Cl(0, 2)", [&](const CliffordRepresentation& c) {
                      t.expect_eq(c.type(), MatrixAlgebraType{DivisionRing::quaternion, 1, 1}, "is H");
                      t.expect_eq(c.to_matrices(element({0, 2, 0}, {{0, 1}, {1, 2}, {2, 3}, {3, 4}})), std::vector{matrix({{q(1, 2, 3, 4)}})}, "e1 = i, e2 = j, e12 = k");
                      t.expect_eq(c.from_matrices(std::vector{matrix({{q(5, 0, 0, 1)}})}), element({0, 2, 0}, {{0, 5}, {3, 1}}), "back");
                      t.expect_error(c.to_matrices(element({2, 0, 0}, {})), MathError::domain_error, "another algebra");
                      t.expect_error(c.from_matrices(std::vector{matrix({{q(1), q(1)}})}), MathError::domain_error, "another size");
                  });
                  t.with(CliffordRepresentation::make({1, 0, 0}), "Cl(1, 0)", [&](const CliffordRepresentation& c) {
                      // Two copies of R: a + b e1 -> a + b and a - b.
                      t.expect_eq(c.to_matrices(element({1, 0, 0}, {{0, 5}, {1, 3}})), std::vector{matrix({{q(8)}}), matrix({{q(2)}})}, "5 + 3 e1 -> 8, 2");
                      t.expect_error(c.from_matrices(std::vector{matrix({{q(1)}})}), MathError::domain_error, "one matrix");
                      t.expect_error(c.from_matrices(std::vector{matrix({{q(1)}}), matrix({{q(0, 1)}})}), MathError::domain_error, "i is not in R");
                  });
              })
        .test("matrices",
              [](TestContext& t) {
                  const M a = matrix({{q(1), q(0, 1)}, {q(0, 0, 1), q(2)}});
                  t.expect_eq(a.multiply(a), matrix({{q(1, 0, 0, 1), q(0, 3)}, {q(0, 0, 3), q(4, 0, 0, -1)}}), "a product by hand");
                  t.expect_eq(a.conjugate_transpose(), matrix({{q(1), q(0, 0, -1)}, {q(0, -1), q(2)}}), "the conjugate transpose");
                  t.expect(!a.is_over(DivisionRing::complex) && a.is_over(DivisionRing::quaternion), "over H");
                  t.expect_eq(a.entry(0, 1), q(0, 1), "an entry");
                  t.expect_error(a.entry(2, 0), MathError::domain_error, "row 2");
                  t.expect_error(M::from_rows({{q(1)}, {}}), MathError::domain_error, "rows of different lengths");
                  t.expect_error(a.add(matrix({{q(1)}})), MathError::domain_error, "different sizes");
              })
        .test("all_small_signatures",
              [](TestContext& t) {
                  for (std::size_t n = 0; n <= 6; ++n) {
                      for (std::size_t p = 0; p <= n; ++p) {
                          const Signature s{p, n - p, 0};
                          t.with(zip_results(CliffordRepresentation::make(s), clifford_type(s), spinor_module(s)), "a representation", [&](const auto& parts) {
                              const auto& [c, type, module] = parts;
                              t.expect(c.type() == type && module.ring == type.ring && module.basis.size() == type.size && type.dimension() == std::size_t{1} << n,
                                       std::format("the ideal of Cl({}, {}) has the size of the table", p, n - p));
                          });
                      }
                  }
              })
        .test("isomorphisms",
              [](TestContext& t) {
                  t.with(even_subalgebra({3, 0, 0}), "the even part of Cl(3, 0)", [&](const CliffordEmbedding& e) {
                      t.expect_eq(e.source, Signature{0, 2, 0}, "is Cl(0, 2)");
                      t.expect_eq(e.images, std::vector{element({3, 0, 0}, {{5, 1}}), element({3, 0, 0}, {{6, 1}})}, "e1 -> e13, e2 -> e23");
                      t.expect_eq(embed_element(e, element({0, 2, 0}, {{0, 1}, {3, 2}})), element({3, 0, 0}, {{0, 1}, {3, -2}}), "e12 -> e13 e23 = -e12");
                  });
                  t.with(nondegenerate_extension({2, 0, 1}), "the plane with a null vector", [&](const CliffordEmbedding& e) {
                      t.expect_eq(e.target, Signature{3, 1, 0}, "inside of Cl(3, 1)");
                      t.expect_eq(e.images.back().multiply(e.images.back()), element({3, 1, 0}, {}), "e3^2 = 0");
                  });
                  t.with(bott_factors({1, 1, 0}), "Cl(9, 1)", [&](const auto& f) {
                      t.expect(f.first.target == Signature{9, 1, 0} && f.second.images.size() == 8, "two factors");
                      t.expect_eq(f.first.images.back().multiply(f.first.images.back()), element({9, 1, 0}, {{0, -1}}), "e2^2 = -1");
                      t.expect_eq(f.first.images.back().multiply(f.second.images.front()), f.second.images.front().multiply(f.first.images.back()), "they commute");
                  });
                  t.expect_error(bott_factors({3, 2, 0}), MathError::domain_error, "13 generators");
                  t.expect_error(even_subalgebra({0, 0, 1}), MathError::domain_error, "no square other than 0");
                  t.expect_error(nondegenerate_extension({6, 0, 4}), MathError::domain_error, "14 generators");
              })
        .run();
}
