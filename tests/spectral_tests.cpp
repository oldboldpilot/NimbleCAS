// Tests for nimblecas.spectral: spectral-Galerkin (exact over Q), Chebyshev
// collocation & Fourier spectral (numerical), and the spectral-element / DG analogues.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.spectral;
import nimblecas.testing;
import nimblecas.roots;

using nimblecas::MathError;
using nimblecas::Rational;
using nimblecas::RationalPoly;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::zip_results;

namespace {

[[nodiscard]] auto rat(std::int64_t n, std::int64_t d) -> Rational {
    return Rational::make(n, d).value_or(Rational::from_int(-987654321));
}

// Build a RationalPoly from rational coefficients (low degree first).
[[nodiscard]] auto rpoly(std::vector<Rational> c) -> RationalPoly {
    return RationalPoly::from_coeffs(std::move(c));
}

[[nodiscard]] auto approx(double a, double b, double tol) -> bool {
    return std::abs(a - b) <= tol;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.spectral")
        // --- EXACT spectral-Galerkin over Q -------------------------------
        .test("legendre_coefficients_exact",
              [](TestContext& t) {
                  // x^2 = (1/3) P_0 + (2/3) P_2.
                  t.with(nimblecas::legendre_coefficients(rpoly({rat(0, 1), rat(0, 1),
                                                                         rat(1, 1)})), "legendre_coefficients gives a value", [&](const auto& c) {
                      const std::vector<Rational> expect = {rat(1, 3), rat(0, 1), rat(2, 3)};
                      t.expect(c == expect, "legendre coeffs of x^2 = [1/3, 0, 2/3]");
                  });
              })
        .test("legendre_forward_inverse_roundtrip",
              [](TestContext& t) {
                  // f = 3 - x + 2 x^2; inverse(forward(f)) == f exactly.
                  const RationalPoly f = rpoly({rat(3, 1), rat(-1, 1), rat(2, 1)});
                  t.with(nimblecas::legendre_coefficients(f), "legendre_coefficients gives a value", [&](const auto& c) {
                      t.with(nimblecas::legendre_from_coefficients(c), "legendre_from_coefficients gives a value", [&](const auto& g) {
                          t.expect(g.is_equal(f), "legendre inverse(forward(f)) == f");
                      });
                  });
              })
        .test("chebyshev_coefficients_exact",
              [](TestContext& t) {
                  // x^3 = (3/4) T_1 + (1/4) T_3.
                  t.with(nimblecas::chebyshev_coefficients(rpoly({rat(0, 1), rat(0, 1),
                                                                          rat(0, 1), rat(1, 1)})), "chebyshev_coefficients gives a value", [&](const auto& c) {
                      const std::vector<Rational> expect = {rat(0, 1), rat(3, 4), rat(0, 1),
                                                            rat(1, 4)};
                      t.expect(c == expect, "chebyshev coeffs of x^3 = [0, 3/4, 0, 1/4]");
                  });
              })
        .test("chebyshev_forward_inverse_roundtrip",
              [](TestContext& t) {
                  const RationalPoly f = rpoly({rat(1, 1), rat(0, 1), rat(-2, 1), rat(1, 1)});
                  t.with(nimblecas::chebyshev_coefficients(f), "chebyshev_coefficients gives a value", [&](const auto& c) {
                      t.with(nimblecas::chebyshev_from_coefficients(c), "chebyshev_from_coefficients gives a value", [&](const auto& g) {
                          t.expect(g.is_equal(f), "chebyshev inverse(forward(f)) == f");
                      });
                  });
              })
        .test("spectral_differentiation_coefficient_space",
              [](TestContext& t) {
                  // d/dx (x^3) = 3 x^2, via Legendre coefficient-space differentiation.
                  const RationalPoly f = rpoly({rat(0, 1), rat(0, 1), rat(0, 1), rat(1, 1)});
                  const RationalPoly dfx = rpoly({rat(0, 1), rat(0, 1), rat(3, 1)});
                  t.with(nimblecas::legendre_coefficients(f), "legendre_coefficients gives a value", [&](const auto& lc) {
                      t.with(nimblecas::legendre_differentiate_coefficients(lc), "legendre_differentiate_coefficients gives a value", [&](const auto& ldc) {
                          t.with(nimblecas::legendre_from_coefficients(ldc), "legendre_from_coefficients gives a value", [&](const auto& lg) {
                              t.expect(lg.is_equal(dfx), "legendre coeff-space d/dx (x^3) = 3x^2");
                          });
                      });
                  });

                  // Same via Chebyshev coefficient-space differentiation.
                  t.with(nimblecas::chebyshev_coefficients(f), "chebyshev_coefficients gives a value", [&](const auto& cc) {
                      t.with(nimblecas::chebyshev_differentiate_coefficients(cc), "chebyshev_differentiate_coefficients gives a value", [&](const auto& cdc) {
                          t.with(nimblecas::chebyshev_from_coefficients(cdc), "chebyshev_from_coefficients gives a value", [&](const auto& cg) {
                              t.expect(cg.is_equal(dfx), "chebyshev coeff-space d/dx (x^3) = 3x^2");
                          });
                      });
                  });
              })
        .test("galerkin_poisson_exact",
              [](TestContext& t) {
                  // -u'' = 2, u(±1)=0  ->  u = 1 - x^2.
                  t.with(nimblecas::galerkin_poisson(
                                     RationalPoly::constant(Rational::from_int(2))), "galerkin_poisson gives a value", [&](const auto& u) {
                      t.expect(u.is_equal(rpoly({rat(1, 1), rat(0, 1), rat(-1, 1)})),
                               "galerkin -u''=2 -> 1 - x^2");
                  });

                  // -u'' = x^2, u(±1)=0  ->  u = (1 - x^4)/12.
                  t.with(nimblecas::galerkin_poisson(
                                      rpoly({rat(0, 1), rat(0, 1), rat(1, 1)})), "galerkin_poisson gives a value", [&](const auto& u2) {
                      t.expect(u2.is_equal(rpoly({rat(1, 12), rat(0, 1), rat(0, 1), rat(0, 1),
                                                  rat(-1, 12)})),
                               "galerkin -u''=x^2 -> (1 - x^4)/12");
                  });
              })
        // --- NUMERICAL Chebyshev collocation ------------------------------
        .test("chebyshev_collocation_differentiation",
              [](TestContext& t) {
                  // D applied to samples of x^3 reproduces 3 x^2 at the nodes (to tolerance).
                  const std::size_t n = 8;
                  t.with(zip_results(nimblecas::chebyshev_gauss_lobatto_nodes(n), nimblecas::chebyshev_differentiation_matrix(n)), "chebyshev_gauss_lobatto_nodes and chebyshev_differentiation_matrix give values", [&](const auto& made) {
                      const auto& [nodes, d] = made;
                      std::vector<double> v(n + 1);
                      for (std::size_t j = 0; j <= n; ++j) {
                          v[j] = nodes[j] * nodes[j] * nodes[j];
                      }
                      t.with(nimblecas::apply_dense_matrix(d, v), "apply_dense_matrix gives a value", [&](const auto& dv) {
                          bool ok = true;
                          for (std::size_t j = 0; j <= n; ++j) {
                              ok = ok && approx(dv[j], 3.0 * nodes[j] * nodes[j], 1e-8);
                          }
                          t.expect(ok, "cheb collocation D reproduces d/dx(x^3) = 3x^2");
                      });
                  });
              })
        .test("chebyshev_collocation_poisson",
              [](TestContext& t) {
                  // -u'' = 2, u(±1)=0 -> u = 1 - x^2, at the collocation nodes numerically.
                  const std::size_t n = 8;
                  t.with(zip_results(nimblecas::chebyshev_gauss_lobatto_nodes(n), nimblecas::chebyshev_collocation_poisson(
                                     [](double) { return 2.0; }, n)), "chebyshev_gauss_lobatto_nodes and chebyshev_collocation_poisson give values", [&](const auto& made) {
                      const auto& [nodes, u] = made;
                      bool ok = true;
                      for (std::size_t j = 0; j <= n; ++j) {
                          ok = ok && approx(u[j], 1.0 - nodes[j] * nodes[j], 1e-8);
                      }
                      t.expect(ok, "cheb collocation -u''=2 -> 1 - x^2 at nodes");
                  });
              })
        // --- NUMERICAL Fourier spectral -----------------------------------
        .test("fourier_spectral_derivative_sin",
              [](TestContext& t) {
                  // d/dx sin(x) = cos(x) on the periodic grid.
                  const std::size_t n = 16;
                  t.with(nimblecas::fourier_grid(n), "fourier_grid gives a value", [&](const auto& grid) {
                      std::vector<double> u(n);
                      for (std::size_t j = 0; j < n; ++j) {
                          u[j] = std::sin(grid[j]);
                      }
                      t.with(nimblecas::fourier_spectral_derivative(u), "fourier_spectral_derivative gives a value", [&](const auto& du) {
                          bool ok = true;
                          for (std::size_t j = 0; j < n; ++j) {
                              ok = ok && approx(du[j], std::cos(grid[j]), 1e-9);
                          }
                          t.expect(ok, "fourier d/dx sin(x) = cos(x)");
                      });
                  });
              })
        .test("fourier_differentiation_matrix_sin",
              [](TestContext& t) {
                  const std::size_t n = 16;
                  t.with(zip_results(nimblecas::fourier_grid(n), nimblecas::fourier_differentiation_matrix(n)), "fourier_grid and fourier_differentiation_matrix give values", [&](const auto& made) {
                      const auto& [grid, d] = made;
                      std::vector<double> u(n);
                      for (std::size_t j = 0; j < n; ++j) {
                          u[j] = std::sin(grid[j]);
                      }
                      t.with(nimblecas::apply_dense_matrix(d, u), "apply_dense_matrix gives a value", [&](const auto& du) {
                          bool ok = true;
                          for (std::size_t j = 0; j < n; ++j) {
                              ok = ok && approx(du[j], std::cos(grid[j]), 1e-8);
                          }
                          t.expect(ok, "fourier diff matrix: sin(x) -> cos(x)");
                      });
                  });
              })
        .test("fourier_periodic_solve",
              [](TestContext& t) {
                  // u - u'' = 2 sin(x)  ->  u = sin(x) (since sin - (-sin) = 2 sin).
                  const std::size_t n = 16;
                  t.with(nimblecas::fourier_grid(n), "fourier_grid gives a value", [&](const auto& grid) {
                      std::vector<double> f(n);
                      for (std::size_t j = 0; j < n; ++j) {
                          f[j] = 2.0 * std::sin(grid[j]);
                      }
                      t.with(nimblecas::fourier_periodic_solve(f), "fourier_periodic_solve gives a value", [&](const auto& u) {
                          bool ok = true;
                          for (std::size_t j = 0; j < n; ++j) {
                              ok = ok && approx(u[j], std::sin(grid[j]), 1e-9);
                          }
                          t.expect(ok, "fourier periodic (I - d^2)u = 2 sin -> sin");
                      });
                  });
              })
        // --- ANALOGUES: spectral element (C^0) ----------------------------
        .test("spectral_element_consistency",
              [](TestContext& t) {
                  // A global polynomial projected onto a 2-element rational mesh and
                  // reconstructed reproduces itself exactly on each element (exact, C^0).
                  const RationalPoly f = rpoly({rat(0, 1), rat(-2, 1), rat(0, 1), rat(1, 1)});
                  const std::vector<Rational> mesh = {rat(-1, 1), rat(0, 1), rat(1, 1)};
                  t.with(nimblecas::spectral_element_legendre(f, mesh), "spectral_element_legendre gives a value", [&](const auto& coeffs) {
                      t.expect(coeffs.size() == 2, "two elements");
                      t.with(nimblecas::spectral_element_reconstruct(coeffs, mesh), "spectral_element_reconstruct gives a value", [&](const auto& recon) {
                          t.expect(recon.size() == 2, "two reconstructed element polynomials");
                          t.expect(recon[0].is_equal(f), "element 0 reconstructs f exactly");
                          t.expect(recon[1].is_equal(f), "element 1 reconstructs f exactly");
                          // C^0 at the shared interior node x = 0.
                          t.with(zip_results(nimblecas::evaluate(recon[0], rat(0, 1)), nimblecas::evaluate(recon[1], rat(0, 1))), "evaluate gives a value", [&](const auto& made) {
                              const auto& [v0, v1] = made;
                              t.expect(v0 == v1, "C^0 continuity at interior node");
                          });
                      });
                  });
              })
        // --- ANALOGUES: discontinuous Galerkin ----------------------------
        .test("dg_advection_constant_field",
              [](TestContext& t) {
                  // A constant field is stationary under advection: du/dt = 0 exactly.
                  const std::vector<std::vector<Rational>> state = {{rat(5, 1)}, {rat(5, 1)}};
                  const std::vector<Rational> mesh = {rat(0, 1), rat(1, 1), rat(2, 1)};
                  t.with(nimblecas::dg_advection_rhs(state, mesh, Rational::from_int(1),
                                                              Rational::from_int(5)), "dg_advection_rhs gives a value", [&](const auto& rhs) {
                      t.expect(rhs[0][0] == rat(0, 1) && rhs[1][0] == rat(0, 1),
                               "constant field: du/dt = 0 exactly");
                  });
              })
        .test("dg_advection_linear_field_exact",
              [](TestContext& t) {
                  // u(x)=x, a=1, inflow=0: du/dt = -a u_x = -1 (constant) on every element.
                  // Reference Legendre coeffs of x on [0,1]: [1/2,1/2]; on [1,2]: [3/2,1/2].
                  const std::vector<std::vector<Rational>> state = {{rat(1, 2), rat(1, 2)},
                                                                    {rat(3, 2), rat(1, 2)}};
                  const std::vector<Rational> mesh = {rat(0, 1), rat(1, 1), rat(2, 1)};
                  t.with(nimblecas::dg_advection_rhs(state, mesh, Rational::from_int(1),
                                                              Rational::from_int(0)), "dg_advection_rhs gives a value", [&](const auto& rhs) {
                      const bool ok = rhs[0][0] == rat(-1, 1) && rhs[0][1] == rat(0, 1) &&
                                      rhs[1][0] == rat(-1, 1) && rhs[1][1] == rat(0, 1);
                      t.expect(ok, "linear field: DG operator = exact -a u_x = -1 per element");
                  });
              })
        .test("dg_advection_step_runs",
              [](TestContext& t) {
                  // One exact rational Euler step of a constant field leaves it unchanged.
                  const std::vector<std::vector<Rational>> state = {{rat(5, 1)}, {rat(5, 1)}};
                  const std::vector<Rational> mesh = {rat(0, 1), rat(1, 1), rat(2, 1)};
                  t.with(nimblecas::dg_advection_step(state, mesh,
                                                                Rational::from_int(1),
                                                                Rational::from_int(5),
                                                                rat(1, 10)), "dg_advection_step gives a value", [&](const auto& next) {
                      t.expect(next[0][0] == rat(5, 1) && next[1][0] == rat(5, 1),
                               "constant field unchanged after one exact Euler step");
                  });
              })
        // --- domain errors ------------------------------------------------
        .test("domain_errors",
              [](TestContext& t) {
                  t.expect(nimblecas::chebyshev_gauss_lobatto_nodes(0) ==
                               std::unexpected(MathError::domain_error),
                           "cheb nodes n=0 is domain_error");
                  t.expect(nimblecas::chebyshev_collocation_poisson([](double) { return 0.0; }, 1)
                                    == std::unexpected(MathError::domain_error),
                           "cheb collocation n<2 is domain_error");
                  t.expect(nimblecas::fourier_differentiation_matrix(3) ==
                               std::unexpected(MathError::domain_error),
                           "fourier diff matrix odd n is domain_error");
                  {
                      std::array<double, 1> one{{1.0}};
                      t.expect(nimblecas::fourier_spectral_derivative(one) ==
                                   std::unexpected(MathError::domain_error),
                               "fourier derivative n<2 is domain_error");
                  }
                  {
                      const std::vector<Rational> single = {rat(0, 1)};
                      t.expect(nimblecas::spectral_element_legendre(
                                   RationalPoly::constant(Rational::from_int(1)), single)
                                        == std::unexpected(MathError::domain_error),
                               "spectral element needs >= 2 mesh nodes");
                  }
                  {
                      const std::vector<std::vector<Rational>> empty_state;
                      const std::vector<Rational> mesh = {rat(0, 1)};
                      t.expect(nimblecas::dg_advection_rhs(empty_state, mesh,
                                                           Rational::from_int(1),
                                                           Rational::from_int(0))
                                        == std::unexpected(MathError::domain_error),
                               "dg with no elements is domain_error");
                  }
              })
        .run();
}
