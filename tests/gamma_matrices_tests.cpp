// Tests for nimblecas.gamma_matrices with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: A. Van Proeyen, Tools for supersymmetry (arXiv:hep-th/9910030): table 1 for the signs of the charge conjugation,
// table 2 for the spinors of each dimension and signature; J. F. Nieves and P. B. Pal, Generalized Fierz identities
// (arXiv:hep-ph/0306087), equations (1.8), (1.10) and (2.12); the traces of 2 and 4 gamma matrices of every textbook.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_algebra.symbolic;
import nimblecas.cmatrix;
import nimblecas.complex;
import nimblecas.gamma_matrices;
import nimblecas.hypercomplex;
import nimblecas.hypercomplex.signature;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using E = CliffordElement<BigRational>;
using Indices = std::vector<std::size_t>;

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto z(std::int64_t re, std::int64_t im = 0) -> Complex { return Complex::make(Rational::from_int(re), Rational::from_int(im)); }
auto matrix(std::vector<std::vector<Complex>> rows) -> ComplexMatrix { return ComplexMatrix::from_rows(std::move(rows)).value_or(ComplexMatrix{}); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.gamma_matrices")
        .test("low_dimensions",
              [](TestContext& t) {
                  t.with(GammaMatrices::make({3, 0, 0}), "three dimensions", [&](const GammaMatrices& g) {
                      t.expect_eq(g.gamma(1), matrix({{z(0), z(1)}, {z(1), z(0)}}), "Pauli 1");
                      t.expect_eq(g.gamma(2), matrix({{z(0), z(0, -1)}, {z(0, 1), z(0)}}), "Pauli 2");
                      t.expect_eq(g.gamma(3), matrix({{z(1), z(0)}, {z(0), z(-1)}}), "Pauli 3");
                      t.expect_eq(g.product(Indices{1, 2}), matrix({{z(0, 1), z(0)}, {z(0), z(0, -1)}}), "s1 s2 = i s3");
                      t.expect_error(g.gamma(4), MathError::domain_error, "no fourth one");
                      t.expect_error(g.gamma(0), MathError::domain_error, "no gamma 0");
                      t.expect_error(g.chirality(), MathError::domain_error, "no chirality in odd dimensions");
                  });
                  t.expect_error(GammaMatrices::make({0, 0, 0}), MathError::domain_error, "dimension 0");
                  t.expect_error(GammaMatrices::make({7, 6, 0}), MathError::domain_error, "dimension 13");
                  t.expect_error(GammaMatrices::make({2, 1, 1}), MathError::domain_error, "a null direction");
              })
        .test("space_time",
              [](TestContext& t) {
                  // The matrices of the article "Gamma matrices" of Wikipedia.
                  const auto o = z(0);
                  const auto i = z(0, 1);
                  const auto j = z(0, -1);
                  const auto e = z(1);
                  const auto m = z(-1);
                  t.with(space_time_gammas(SpinorBasis::dirac), "Dirac", [&](const auto& g) {
                      t.expect_eq(g[0], matrix({{e, o, o, o}, {o, e, o, o}, {o, o, m, o}, {o, o, o, m}}), "gamma^0");
                      t.expect_eq(g[2], matrix({{o, o, o, j}, {o, o, i, o}, {o, i, o, o}, {j, o, o, o}}), "gamma^2");
                      t.expect_eq(g[4], matrix({{o, o, e, o}, {o, o, o, e}, {e, o, o, o}, {o, e, o, o}}), "gamma^5");
                  });
                  t.with(space_time_gammas(SpinorBasis::weyl), "Weyl", [&](const auto& g) {
                      t.expect_eq(g[0], matrix({{o, o, e, o}, {o, o, o, e}, {e, o, o, o}, {o, e, o, o}}), "gamma^0");
                      t.expect_eq(g[3], matrix({{o, o, e, o}, {o, o, o, m}, {m, o, o, o}, {o, e, o, o}}), "gamma^3");
                      t.expect_eq(g[4], matrix({{m, o, o, o}, {o, m, o, o}, {o, o, e, o}, {o, o, o, e}}), "gamma^5");
                  });
                  t.with(space_time_gammas(SpinorBasis::majorana), "Majorana", [&](const auto& g) {
                      t.expect_eq(g[0], matrix({{o, o, o, j}, {o, o, i, o}, {o, j, o, o}, {i, o, o, o}}), "gamma^0");
                      t.expect_eq(g[1], matrix({{i, o, o, o}, {o, j, o, o}, {o, o, i, o}, {o, o, o, j}}), "gamma^1");
                      t.expect_eq(g[2], matrix({{o, o, o, i}, {o, o, j, o}, {o, j, o, o}, {i, o, o, o}}), "gamma^2");
                      t.expect_eq(g[3], matrix({{o, j, o, o}, {j, o, o, o}, {o, o, o, j}, {o, o, j, o}}), "gamma^3");
                      t.expect_eq(g[4], matrix({{o, j, o, o}, {i, o, o, o}, {o, o, o, i}, {o, o, j, o}}), "gamma^5");
                  });
                  t.expect_error(space_time_gammas(static_cast<SpinorBasis>(9)), MathError::domain_error, "no basis");
              })
        .test("charge_conjugation",
              [](TestContext& t) {
                  // Table 1: the pairs (epsilon, eta) for the dimension modulo 8.
                  using Signs = std::set<std::pair<int, int>>;
                  const std::array<Signs, 8> table{Signs{{-1, 1}, {-1, -1}}, Signs{{-1, -1}}, Signs{{-1, -1}, {1, 1}}, Signs{{1, 1}},
                                                   Signs{{1, 1}, {1, -1}},   Signs{{1, -1}},  Signs{{1, -1}, {-1, 1}}, Signs{{-1, 1}}};
                  for (std::size_t n = 1; n <= 12; ++n) {
                      Signs found;
                      for (const int eta : {1, -1}) {
                          std::ignore = GammaMatrices::make({n, 0, 0}).and_then([&](const GammaMatrices& g) { return g.charge_conjugation(eta); }).transform([&](const ChargeConjugation& c) {
                              found.emplace(c.epsilon, c.eta);
                              return true;
                          });
                      }
                      const std::size_t period = n % 8;
                      t.expect(found == table[period], std::format("table 1 for dimension {}", n));
                  }
                  t.expect_error(GammaMatrices::make({4, 0, 0}).and_then([](const GammaMatrices& g) { return g.charge_conjugation(2); }), MathError::domain_error, "eta = 2");
              })
        .test("spinors",
              [](TestContext& t) {
                  // Table 2: rows d = 1 .. 12, columns t = 0 .. 3; "" for no condition but Weyl's.
                  struct Entry {
                      std::string_view kind;
                      std::size_t dimension;
                  };
                  const std::vector<std::vector<Entry>> table{{{"M", 1}, {"M", 1}},
                                                              {{"M-", 2}, {"MW", 1}, {"M+", 2}},
                                                              {{"", 4}, {"M", 2}, {"M", 2}, {"", 4}},
                                                              {{"SMW", 4}, {"M+", 4}, {"MW", 2}, {"M-", 4}},
                                                              {{"", 8}, {"", 8}, {"M", 4}, {"M", 4}},
                                                              {{"M+", 8}, {"SMW", 8}, {"M-", 8}, {"MW", 4}},
                                                              {{"M", 8}, {"", 16}, {"", 16}, {"M", 8}},
                                                              {{"MW", 8}, {"M-", 16}, {"SMW", 16}, {"M+", 16}},
                                                              {{"M", 16}, {"M", 16}, {"", 32}, {"", 32}},
                                                              {{"M-", 32}, {"MW", 16}, {"M+", 32}, {"SMW", 32}},
                                                              {{"", 64}, {"M", 32}, {"M", 32}, {"", 64}},
                                                              {{"SMW", 64}, {"M+", 64}, {"MW", 32}, {"M-", 64}}};
                  for (const auto& [index, row] : table | std::views::enumerate) {
                      const std::size_t d = static_cast<std::size_t>(index) + 1;
                      for (std::size_t time = 0; time < row.size(); ++time) {
                          const Entry& entry = row[time];
                          const std::string where = std::format("table 2, d = {}, t = {}", d, time);
                          t.with(spinor_kinds({d - time, time, 0}), where, [&](const SpinorKinds& k) {
                              std::string kind;
                              if (k.majorana_weyl) {
                                  kind = "MW";
                              } else if (k.symplectic_majorana_weyl) {
                                  kind = "SMW";
                              } else if (!k.majorana.empty()) {
                                  kind = d % 2 == 1 ? "M" : (k.majorana.front() == 1 ? "M+" : "M-");
                              }
                              t.expect_eq(kind, std::string{entry.kind}, where);
                              t.expect_eq(k.real_dimension, entry.dimension, where + ", the real dimension");
                              t.expect(k.weyl == (d % 2 == 0) && k.symplectic_majorana == k.majorana.empty(), where + ", Weyl");
                          });
                      }
                  }
                  t.expect_error(spinor_kinds({0, 0, 0}), MathError::domain_error, "dimension 0");
              })
        .test("traces",
              [](TestContext& t) {
                  const Signature s{1, 3, 0};
                  t.expect_eq(gamma_trace(s, Indices{}), z(4), "tr 1 = 4");
                  t.expect_eq(gamma_trace(s, Indices{1, 1}), z(4), "tr g0 g0 = 4");
                  t.expect_eq(gamma_trace(s, Indices{2, 2}), z(-4), "tr g1 g1 = -4");
                  t.expect_eq(gamma_trace(s, Indices{1, 2, 1, 2}), z(4), "tr g0 g1 g0 g1 = -4 g00 g11 = 4");
                  t.expect_eq(gamma_trace(s, Indices{1, 2, 3}), z(0), "an odd number");
                  t.expect_eq(chiral_gamma_trace(s, Indices{1, 2, 3, 4}), z(0, 4), "tr g* g0 g1 g2 g3 with g* = -i g0 g1 g2 g3");
                  t.expect_eq(chiral_gamma_trace(s, Indices{1, 2}), z(0), "tr g* g0 g1");
                  t.expect_eq(gamma_trace({3, 0, 0}, Indices{1, 2, 3}), z(0, 2), "tr s1 s2 s3 = 2 i");
                  t.expect_error(gamma_trace(s, Indices{5}), MathError::domain_error, "index 5");
                  t.expect_error(chiral_gamma_trace({3, 0, 0}, Indices{1}), MathError::domain_error, "odd dimension");
                  t.with(signed_pairings(2), "four factors", [&](const std::vector<SignedPairing>& p) {
                      // tr g_a g_b g_c g_d = 4 (g_ab g_cd - g_ac g_bd + g_ad g_bc)
                      t.expect_eq(p, std::vector<SignedPairing>{{1, {{0, 1}, {2, 3}}}, {-1, {{0, 2}, {1, 3}}}, {1, {{0, 3}, {1, 2}}}}, "three pairings");
                  });
                  t.expect_that(signed_pairings(6), [](const auto& p) { return p.size() == 10395; }, "1 3 5 7 9 11");
                  t.expect_error(signed_pairings(7), MathError::not_implemented, "14 factors");
              })
        .test("slashed_vectors",
              [](TestContext& t) {
                  t.with(CliffordAlgebra::make({1, 3, 0}), "space-time", [&](const CliffordAlgebra& a) {
                      const auto v = [&](std::int64_t e, std::int64_t x, std::int64_t y, std::int64_t w) { return E::vector(a, {r(e), r(x), r(y), r(w)}).value_or(E{}); };
                      const E p = v(3, 1, 0, 2);
                      const E q = v(2, 0, 1, -1);
                      // p.q = 6 + 2 = 8, p.p = 9 - 5 = 4, q.q = 4 - 2 = 2.
                      t.expect_eq(slashed_trace<BigRational>({p, q}), r(32), "tr p q = 4 p.q");
                      t.expect_eq(slashed_trace<BigRational>({p, q, p, q}), r(4 * (2 * 64 - 4 * 2)), "tr p q p q = 4 (2 (p.q)^2 - p^2 q^2)");
                      t.expect_error(slashed_trace<BigRational>({}), MathError::domain_error, "no factors");
                      // In symbols: tr p p = 4 (e^2 - x^2).
                      const auto e = Expr::symbol("e");
                      const auto x = Expr::symbol("x");
                      const auto zero = Expr::integer(0);
                      const auto square = [](const Expr& s) { return s.pow(Expr::integer(2)); };
                      const auto symbolic = CliffordElement<Expr>::vector(a, {e, x, zero, zero}).and_then([](const auto& w) { return slashed_trace<Expr>({w, w}); });
                      const auto expected = CliffordElement<Expr>::scalar(a, Expr::integer(4).mul(square(e)).add(Expr::integer(-4).mul(square(x)))).and_then([](const auto& w) { return w.coefficient(0); });
                      t.expect(symbolic.has_value() && symbolic == expected, "tr p p = 4 e^2 - 4 x^2");
                  });
              })
        .test("fierz",
              [](TestContext& t) {
                  // Nieves and Pal (1.10), for the classes S, V, T, A, P.
                  const std::vector<std::vector<std::int64_t>> f{{1, 1, 1, 1, 1}, {4, -2, 0, 2, -4}, {6, 0, -2, 0, 6}, {4, 2, 0, -2, -4}, {1, -1, 1, -1, 1}};
                  for (std::size_t i = 0; i < 5; ++i) {
                      for (std::size_t j = 0; j < 5; ++j) {
                          t.expect_eq(contraction_number(4, i, j), f[i][j], "their f");
                          t.expect_that(fierz_matrix(4), [&](const auto& m) { return m.size() == 5 && m[i][j] == r(f[i][j], 4); }, "their C = f / 4");
                      }
                  }
                  // Two dimensions of Pauli matrices: 1 (x) 1 -> (1 (x) 1 + s (x) s) / 2, s (x) s -> (3 - s (x) s) / 2.
                  t.expect_eq(fierz_matrix(3), std::vector<std::vector<BigRational>>{{r(1, 2), r(1, 2)}, {r(3, 2), r(-1, 2)}}, "Pauli matrices");
                  t.expect_error(contraction_number(4, 5, 0), MathError::domain_error, "class 5 of 4 dimensions");
                  t.expect_error(fierz_matrix(0), MathError::domain_error, "dimension 0");
                  t.expect_eq(contraction_number(10, 3, 5), 0, "ten dimensions: 3 against 5");
              })
        .test("matrices_of_elements",
              [](TestContext& t) {
                  t.with(zip_results(GammaMatrices::make({2, 0, 0}), CliffordAlgebra::make({2, 0, 0})), "the plane", [&](const auto& parts) {
                      const auto& [g, a] = parts;
                      const auto x = E::from_terms(a, {{0, r(1)}, {1, r(2)}, {3, r(3)}});
                      t.expect_eq(x.and_then([&](const E& e) { return g.to_matrix(e); }), matrix({{z(1, 3), z(2)}, {z(2), z(1, -3)}}), "1 + 2 e1 + 3 e12");
                      t.with(g.from_matrix(matrix({{z(1), z(0)}, {z(0), z(0)}})), "a projector", [&](const auto& e) {
                          t.expect_eq(e.first, E::from_terms(a, {{0, r(1, 2)}}), "1/2 ...");
                          t.expect_eq(e.second, E::from_terms(a, {{3, r(-1, 2)}}), "... - i e12 / 2");
                      });
                      t.expect_error(g.from_matrix(ComplexMatrix::identity(3)), MathError::domain_error, "another size");
                  });
              })
        .run();
}
