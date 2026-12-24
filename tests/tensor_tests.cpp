// Tests for nimblecas.tensor: metric determinant/inverse, Christoffel symbols, Riemann/Ricci
// curvature, scalar curvature, Einstein tensor, and the curvilinear Laplace-Beltrami operator.
// @author Olumuyiwa Oluwasanmi
//
// Every expected value is hand-verified in the comments. The two hallmark checks are the
// flat metric (all curvature vanishes) and the round 2-sphere (scalar curvature R = 2/a^2).

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;
import nimblecas.tensor;
import nimblecas.testing;

using nimblecas::christoffel;
using nimblecas::covariant_derivative_vector;
using nimblecas::differentiate;
using nimblecas::einstein_tensor;
using nimblecas::expr_determinant;
using nimblecas::Expr;
using nimblecas::ExprMatrix;
using nimblecas::inverse_metric;
using nimblecas::laplace_beltrami;
using nimblecas::make_metric;
using nimblecas::MathError;
using nimblecas::metric_determinant;
using nimblecas::metric_gradient;
using nimblecas::ricci_tensor;
using nimblecas::riemann_tensor;
using nimblecas::scalar_curvature;
using nimblecas::simplify;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

[[nodiscard]] auto sym(std::string n) -> Expr { return Expr::symbol(std::move(n)); }
[[nodiscard]] auto I(std::int64_t n) -> Expr { return Expr::integer(n); }

// Canonicalise to the same fixed point the module drives its results to, so structural
// comparison (is_equivalent_to via operator==) is meaningful.
[[nodiscard]] auto S(const Expr& e) -> Expr {
    Expr current = e;
    for (int pass = 0; pass < 8; ++pass) {
        Expr next = simplify(current).value_or(Expr::symbol("missing"));
        if (next == current) {
            return next;
        }
        current = next;
    }
    return current;
}

[[nodiscard]] auto fn(std::string name, const Expr& a) -> Expr {
    return Expr::apply(std::move(name), {a});
}

// An n x n Kronecker-delta (identity) component matrix.
[[nodiscard]] auto identity_components(std::size_t n) -> ExprMatrix {
    ExprMatrix g(n, std::vector<Expr>(n, I(0)));
    for (std::size_t i = 0; i < n; ++i) {
        g[i][i] = I(1);
    }
    return g;
}

}  // namespace

auto main() -> int {
    const Expr a = sym("a");
    const Expr r = sym("r");
    const Expr theta = sym("theta");
    const Expr sin_t = fn("sin", theta);
    const Expr cos_t = fn("cos", theta);

    return TestSuite("nimblecas.tensor")
        .test("flat_metric_is_curvature_free",
              [&](TestContext& t) {
                  // Euclidean 3-space in Cartesian coordinates: g = I_3.
                  t.with(make_metric({"x", "y", "z"}, identity_components(3)), "make_metric gives a value", [&](const auto& m) {
                      t.expect(metric_determinant(m) == I(1), "det(I) = 1");

                      // All Christoffel symbols vanish (metric components are constant).
                      t.with(christoffel(m), "christoffel gives a value", [&](const auto& gamma) {
                          bool gamma_zero = true;
                          for (const auto& gk : gamma)
                              for (const auto& gki : gk)
                                  for (const auto& e : gki) gamma_zero = gamma_zero && (e == I(0));
                          t.expect(gamma_zero, "all Gamma^k_{ij} = 0 for flat space");
                      });

                      // Riemann, Ricci, scalar curvature all vanish.
                      t.with(riemann_tensor(m), "riemann_tensor gives a value", [&](const auto& riem) {
                          bool riem_zero = true;
                          for (const auto& r0 : riem)
                              for (const auto& r1 : r0)
                                  for (const auto& r2 : r1)
                                      for (const auto& e : r2) riem_zero = riem_zero && (e == I(0));
                          t.expect(riem_zero, "Riemann tensor is identically zero");
                      });

                      t.with(ricci_tensor(m), "ricci_tensor gives a value", [&](const auto& ric) {
                          bool ricci_zero = true;
                          for (const auto& row : ric)
                              for (const auto& e : row) ricci_zero = ricci_zero && (e == I(0));
                          t.expect(ricci_zero, "Ricci tensor is identically zero");
                      });

                      t.expect(scalar_curvature(m) == I(0), "scalar curvature is zero");
                  });
              })
        .test("non_diagonal_flat_metric_is_exactly_flat",
              [&](TestContext& t) {
                  // The plane pulled back along (x + y^2, y + x^2): det = (1 - 4xy)^2, a sum.
                  const Expr x = Expr::symbol("x");
                  const Expr y = Expr::symbol("y");
                  const Expr p = Expr::product({I(2), y});
                  const Expr q = Expr::product({I(2), x});
                  const Expr cross = Expr::sum({p, q});
                  t.with(make_metric({"x", "y"},
                                             {{Expr::sum({I(1), Expr::product({q, q})}), cross},
                                              {cross, Expr::sum({I(1), Expr::product({p, p})})}}), "make_metric gives a value", [&](const auto& m) {
                      t.with(riemann_tensor(m), "riemann_tensor gives a value", [&](const auto& riemann) {
                          t.expect(riemann[0][1][0][1] == I(0), "R^x_{yxy} is zero");
                      });
                      t.expect(scalar_curvature(m) == I(0), "scalar curvature is zero");
                  });
              })
        .test("sphere_christoffel_symbols",
              [&](TestContext& t) {
                  // Round 2-sphere of radius a: coords (theta, phi),
                  // g = diag(a^2, a^2 sin(theta)^2).
                  ExprMatrix g = {{Expr::power(a, I(2)), I(0)},
                                  {I(0), Expr::product({Expr::power(a, I(2)),
                                                        Expr::power(sin_t, I(2))})}};
                  t.with(make_metric({"theta", "phi"}, g), "make_metric gives a value", [&](const auto& m) {
                      t.with(christoffel(m), "christoffel gives a value", [&](auto gamma) {  // gamma[k][i][j]
                          // Gamma^theta_{phi phi} = -sin(theta) cos(theta).
                          t.expect(gamma[0][1][1] == S(Expr::product({I(-1), sin_t, cos_t})),
                                   "Gamma^theta_{phi phi} = -sin(theta)cos(theta)");

                          // Gamma^phi_{theta phi} = cot(theta) = cos(theta)/sin(theta).
                          const Expr cot = Expr::product({cos_t, Expr::power(sin_t, I(-1))});
                          t.expect(gamma[1][0][1] == S(cot),
                                   "Gamma^phi_{theta phi} = cos(theta)/sin(theta)");
                          t.expect(gamma[1][1][0] == S(cot), "Christoffel symmetric in lower indices");

                          // Gamma^theta_{theta theta} = 0 (theta-theta block is a-only).
                          t.expect(gamma[0][0][0] == I(0), "Gamma^theta_{theta theta} = 0");
                      });
                  });
              })
        .test("sphere_curvature_two_over_a_squared",
              [&](TestContext& t) {
                  ExprMatrix g = {{Expr::power(a, I(2)), I(0)},
                                  {I(0), Expr::product({Expr::power(a, I(2)),
                                                        Expr::power(sin_t, I(2))})}};
                  t.with(make_metric({"theta", "phi"}, g), "make_metric gives a value", [&](const auto& m) {
                      // det(g) = a^4 sin(theta)^2.
                      t.expect(metric_determinant(m) ==
                                   S(Expr::product({Expr::power(a, I(4)), Expr::power(sin_t, I(2))})),
                               "det(g) = a^4 sin(theta)^2");

                      // Inverse metric g^{phi phi} = a^{-2} sin(theta)^{-2}.
                      t.with(inverse_metric(m), "inverse_metric gives a value", [&](auto ginv) {
                          t.expect(ginv[1][1] ==
                                       S(Expr::product({Expr::power(a, I(-2)), Expr::power(sin_t, I(-2))})),
                                   "g^{phi phi} = 1/(a^2 sin^2)");
                      });

                      // Ricci tensor R_{theta theta} = 1 for the 2-sphere.
                      t.with(ricci_tensor(m), "ricci_tensor gives a value", [&](auto ric) {
                          t.expect(ric[0][0] == I(1), "R_{theta theta} = 1");
                          // R_{phi phi} = sin(theta)^2.
                          t.expect(ric[1][1] == S(Expr::power(sin_t, I(2))), "R_{phi phi} = sin(theta)^2");
                      });

                      // Scalar curvature R = 2/a^2 (the hallmark result).
                      const Expr expected_R = Expr::product({I(2), Expr::power(a, I(-2))});
                      t.expect_that(scalar_curvature(m), [&](const auto& value) { return value.is_equivalent_to(S(expected_R)); }, "scalar curvature R = 2/a^2");

                      // In two dimensions the Einstein tensor vanishes identically.
                      t.with(einstein_tensor(m), "einstein_tensor gives a value", [&](const auto& ein) {
                          bool einstein_zero = true;
                          for (const auto& row : ein)
                              for (const auto& e : row) einstein_zero = einstein_zero && (e == I(0));
                          t.expect(einstein_zero, "Einstein tensor G_{mu nu} = 0 in 2D");
                      });
                  });
              })
        .test("polar_laplace_beltrami_reproduces_polar_laplacian",
              [&](TestContext& t) {
                  // Flat plane in polar coordinates (r, theta): g = diag(1, r^2).
                  ExprMatrix g = {{I(1), I(0)}, {I(0), Expr::power(r, I(2))}};
                  t.with(make_metric({"r", "theta"}, g), "make_metric gives a value", [&](const auto& m) {
                      // Test function f = r^2 cos(theta).
                      const Expr f = Expr::product({Expr::power(r, I(2)), cos_t});

                      // Hand computation of the polar Laplacian f_rr + (1/r) f_r + (1/r^2) f_thetatheta:
                      //   f_r = 2r cos,  f_rr = 2 cos,  f_theta = -r^2 sin,  f_thetatheta = -r^2 cos
                      //   => 2cos + (1/r)(2r cos) + (1/r^2)(-r^2 cos) = 2cos + 2cos - cos = 3 cos(theta).
                      const Expr expected = Expr::product({I(3), cos_t});
                      t.expect(laplace_beltrami(m, f) == S(expected),
                               "Laplace-Beltrami of r^2 cos(theta) is 3 cos(theta)");

                      // Cross-check against the polar Laplacian assembled directly from partials.
                      const auto d = [](const Expr& e, std::string_view v) {
                          return differentiate(e, v).value_or(Expr::symbol("missing"));
                      };
                      const Expr f_r = d(f, "r");
                      const Expr f_rr = d(f_r, "r");
                      const Expr f_tt = d(d(f, "theta"), "theta");
                      const Expr polar = S(Expr::sum(
                          {f_rr, Expr::product({Expr::power(r, I(-1)), f_r}),
                           Expr::product({Expr::power(r, I(-2)), f_tt})}));
                      t.expect_that(laplace_beltrami(m, f), [&](const auto& value) { return value == polar; }, "matches f_rr + (1/r) f_r + (1/r^2) f_thetatheta");

                      // Sanity: raised gradient grad^theta f = (1/r^2) d_theta f = -sin(theta).
                      t.with(metric_gradient(m, f), "metric_gradient gives a value", [&](auto grad) {
                          t.expect(grad[1] == S(Expr::product({I(-1), sin_t})),
                                   "grad^theta f = -sin(theta)");
                      });
                  });
              })
        .test("error_and_boundary_cases",
              [&](TestContext& t) {
                  // Non-square component matrix is a domain error.
                  t.expect(make_metric({"x", "y"}, {{I(1), I(0)}}) ==
                               std::unexpected(MathError::domain_error),
                           "non-square metric rejected");

                  // Singular metric (det = 0) has no inverse.
                  t.with(make_metric({"u", "v"}, {{I(1), I(1)}, {I(1), I(1)}}), "make_metric gives a value", [&](const auto& singular) {
                      t.expect(inverse_metric(singular) == std::unexpected(MathError::domain_error),
                               "singular metric -> domain_error");
                      t.expect(scalar_curvature(singular) == std::unexpected(MathError::domain_error),
                               "curvature of singular metric fails on the railway");
                  });

                  // Dimension beyond the cofactor cap (n > 5) is not implemented.
                  t.with(make_metric({"a", "b", "c", "d", "e", "f"},
                                         identity_components(6)), "make_metric gives a value", [&](const auto& big) {
                      t.expect(inverse_metric(big) == std::unexpected(MathError::not_implemented),
                               "n > 5 -> not_implemented");
                      t.expect(metric_determinant(big) == std::unexpected(MathError::not_implemented),
                               "det for n > 5 -> not_implemented");
                  });

                  // Vector-length mismatch in the covariant derivative is a domain error.
                  t.with(make_metric({"x", "y"}, identity_components(2)), "make_metric gives a value", [&](const auto& flat2) {
                      t.expect(covariant_derivative_vector(flat2, {I(1)}) ==
                                   std::unexpected(MathError::domain_error),
                               "covariant derivative rejects wrong-length field");
                  });
              })
        .test("expr_determinant_general_square",
              [&](TestContext& t) {
                  const Expr a = Expr::symbol("a");
                  const Expr b = Expr::symbol("b");
                  const Expr c = Expr::symbol("c");
                  const Expr d = Expr::symbol("d");
                  auto det = expr_determinant(ExprMatrix{{a, b}, {c, d}});
                  t.with(simplify(Expr::sum(
                      {Expr::product({a, d}),
                       Expr::product({Expr::integer(-1), b, c})})), "simplify gives a value", [&](const Expr& want) {
                      t.expect(det.has_value() && det->is_equivalent_to(want), "det [[a,b],[c,d]] = ad - bc");
                  });
                  t.expect(expr_determinant(ExprMatrix{{a, b}}) == std::unexpected(MathError::domain_error),
                           "non-square is a domain error");
                  ExprMatrix big(6, std::vector<Expr>(6, a));
                  t.expect(expr_determinant(big) == std::unexpected(MathError::not_implemented),
                           "beyond the cofactor cap is not_implemented");
              })
        .run();
}
