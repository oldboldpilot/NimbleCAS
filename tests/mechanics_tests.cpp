// Tests for nimblecas.mechanics: Legendre transform, Hamilton's canonical equations,
// Poisson brackets, conserved quantities, phase space, and the 1-DOF action integrand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.expand;
import nimblecas.mechanics;
import nimblecas.testing;

using nimblecas::action_integral;
using nimblecas::Coordinates;
using nimblecas::cyclic_coordinates;
using nimblecas::Expr;
using nimblecas::hamilton_equations;
using nimblecas::is_constant_of_motion;
using nimblecas::legendre_transform;
using nimblecas::MathError;
using nimblecas::phase_curve;
using nimblecas::phase_portrait_field;
using nimblecas::poisson_bracket;
using nimblecas::simplify;
using nimblecas::angle_variable;
using nimblecas::kepler_algebra;
using nimblecas::kepler_symmetry;
using nimblecas::kepler_system;
using nimblecas::KeplerSymmetry;
using nimblecas::poisson_bracket_equals;
using nimblecas::SquareRelation;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

[[nodiscard]] auto sym(std::string n) -> Expr { return Expr::symbol(std::move(n)); }
[[nodiscard]] auto I(std::int64_t n) -> Expr { return Expr::integer(n); }
[[nodiscard]] auto S(const Expr& e) -> Expr { return simplify(e).value_or(Expr::symbol("missing")); }  // canonical form
[[nodiscard]] auto half() -> Expr { return Expr::rational(1, 2).value_or(Expr::symbol("missing")); }
[[nodiscard]] auto neg(const Expr& a) -> Expr { return Expr::product({I(-1), a}); }
[[nodiscard]] auto sqr(const Expr& a) -> Expr { return Expr::power(a, I(2)); }
[[nodiscard]] auto recip(const Expr& a) -> Expr { return Expr::power(a, I(-1)); }

}  // namespace

auto main() -> int {
    const Expr q = sym("q");
    const Expr qd = sym("qd");
    const Expr p = sym("p");
    const Expr w = sym("w");   // angular frequency omega
    const Expr m = sym("m");   // mass
    const Expr E = sym("E");   // energy

    // One-DOF canonical coordinate system (q, q̇ = qd, p).
    const Coordinates one{.q = {"q"}, .qdot = {"qd"}, .p = {"p"}, .time = "t"};

    return TestSuite("nimblecas.mechanics")
        .test("legendre_harmonic_oscillator",
              [&](TestContext& t) {
                  // L = 1/2 q̇^2 − 1/2 ω^2 q^2.
                  const Expr L = Expr::sum(
                      {Expr::product({half(), sqr(qd)}),
                       neg(Expr::product({half(), sqr(w), sqr(q)}))});
                  t.with(legendre_transform(L, one), "legendre_transform gives a value", [&](auto ham) {
                      // p = ∂L/∂q̇ = q̇.
                      t.expect(ham.momenta[0] == qd, "conjugate momentum p = q̇");
                      // Inverted momentum map q̇(p) = p.
                      t.expect(ham.velocities[0] == p, "velocity q̇ = p");
                      // H = 1/2 p^2 + 1/2 ω^2 q^2.
                      const Expr H_expected = Expr::sum(
                          {Expr::product({half(), sqr(p)}),
                           Expr::product({half(), sqr(w), sqr(q)})});
                      t.expect(ham.H == S(H_expected), "H = 1/2 p^2 + 1/2 ω^2 q^2");
                  });
              })
        .test("legendre_free_particle",
              [&](TestContext& t) {
                  // L = 1/2 m q̇^2  ->  p = m q̇,  H = p^2 / (2m).
                  const Expr L = Expr::product({half(), m, sqr(qd)});
                  t.with(legendre_transform(L, one), "legendre_transform gives a value", [&](auto ham) {
                      t.expect(ham.momenta[0] == S(Expr::product({m, qd})), "p = m q̇");
                      t.expect(ham.velocities[0] == S(Expr::product({p, recip(m)})), "q̇ = p/m");
                      const Expr H_expected = Expr::product({half(), sqr(p), recip(m)});
                      t.expect(ham.H == S(H_expected), "H = p^2/(2m)");
                  });
              })
        .test("legendre_non_quadratic_not_implemented",
              [&](TestContext& t) {
                  // L = q̇^3 is cubic in the velocity: the momentum map is not linearly
                  // invertible here.
                  const Expr L = Expr::power(qd, I(3));
                  t.expect(legendre_transform(L, one) == std::unexpected(MathError::not_implemented),
                           "cubic-in-q̇ Lagrangian is not_implemented");
              })
        .test("hamilton_equations_sho",
              [&](TestContext& t) {
                  // H = 1/2 p^2 + 1/2 ω^2 q^2  ->  q̇ = p,  ṗ = −ω^2 q.
                  const Expr H = Expr::sum(
                      {Expr::product({half(), sqr(p)}),
                       Expr::product({half(), sqr(w), sqr(q)})});
                  t.with(hamilton_equations(H, one), "hamilton_equations gives a value", [&](auto sys) {
                      t.expect(sys.qdot[0] == p, "q̇ = ∂H/∂p = p");
                      t.expect(sys.pdot[0] == S(neg(Expr::product({sqr(w), q}))),
                               "ṗ = −∂H/∂q = −ω^2 q");
                  });
              })
        .test("poisson_brackets_and_energy_conservation",
              [&](TestContext& t) {
                  const Expr H = Expr::sum(
                      {Expr::product({half(), sqr(p)}),
                       Expr::product({half(), sqr(w), sqr(q)})});
                  // Canonical relations {q,p}=1, {q,q}=0, {p,p}=0.
                  t.expect(poisson_bracket(q, p, one) == I(1), "{q,p} = 1");
                  t.expect(poisson_bracket(q, q, one) == I(0), "{q,q} = 0");
                  t.expect(poisson_bracket(p, p, one) == I(0), "{p,p} = 0");
                  // {H,H} = 0 and energy is conserved (df/dt = {H,H} + ∂H/∂t = 0).
                  t.expect(poisson_bracket(H, H, one) == I(0), "{H,H} = 0");
                  t.expect(is_constant_of_motion(H, H, one) == true, "energy is conserved");
              })
        .test("cyclic_coordinate_conserved_momentum",
              [&](TestContext& t) {
                  // Free rotor H = 1/2 p_θ^2: θ is cyclic, so p_θ is conserved.
                  const Coordinates rot{
                      .q = {"theta"}, .qdot = {"thetadot"}, .p = {"ptheta"}, .time = "t"};
                  const Expr H = Expr::product({half(), sqr(sym("ptheta"))});
                  t.with(cyclic_coordinates(H, rot), "cyclic_coordinates gives a value", [&](auto cyc) {
                      t.expect(cyc.size() == 1 && cyc[0] == 0, "theta is cyclic");
                  });
                  t.expect(is_constant_of_motion(sym("ptheta"), H, rot) == true,
                           "p_θ is a constant of motion");
                  // The coordinate itself is NOT conserved: {θ,H} = p_θ != 0.
                  t.expect(is_constant_of_motion(sym("theta"), H, rot) == false,
                           "theta itself is not conserved");
              })
        .test("phase_curve_and_field",
              [&](TestContext& t) {
                  const Expr H = Expr::sum(
                      {Expr::product({half(), sqr(p)}),
                       Expr::product({half(), sqr(w), sqr(q)})});
                  // Level set H − E defines the closed phase curve at energy E.
                  t.expect(phase_curve(H, E) == S(Expr::sum({H, neg(E)})),
                           "phase curve is H − E");
                  // Vector field (q̇,ṗ) = (p, −ω^2 q).
                  t.with(phase_portrait_field(H, one), "phase_portrait_field gives a value", [&](auto field) {
                      t.expect(field.qdot[0] == p, "field q̇ = p");
                      t.expect(field.pdot[0] == S(neg(Expr::product({sqr(w), q}))),
                               "field ṗ = −ω^2 q");
                  });
              })
        .test("action_integrand_sho",
              [&](TestContext& t) {
                  // H = 1/2 p^2 + 1/2 ω^2 q^2.  Solving H = E gives p = sqrt(2E − ω^2 q^2),
                  // the ∮ p dq integrand whose closed loop integral is J = E/ω (non-elementary
                  // here, so the closed form is left absent).
                  const Expr H = Expr::sum(
                      {Expr::product({half(), sqr(p)}),
                       Expr::product({half(), sqr(w), sqr(q)})});
                  t.with(action_integral(H, one, E), "action_integral gives a value", [&](const auto& act) {
                      const Expr integrand_expected =
                          Expr::apply("sqrt", {Expr::sum({Expr::product({I(2), E}),
                                                          neg(Expr::product({sqr(w), sqr(q)}))})});
                      t.expect(act.integrand == S(integrand_expected),
                               "action integrand p = sqrt(2E − ω^2 q^2)");
                      t.expect(act.coordinate == "q", "integration variable is q");
                      t.expect(!act.closed_form.has_value(),
                               "closed-form action is non-elementary here (honest not_implemented)");
                  });
                  // The angle variable follows from a closed-form action; not available here.
                  t.expect(angle_variable(H, one, E) == std::unexpected(MathError::not_implemented),
                           "angle variable is not_implemented without a closed-form action");
              })
        .test("dimension_mismatch_is_domain_error",
              [&](TestContext& t) {
                  // Inconsistent coordinate lists are a domain error.
                  const Coordinates bad{.q = {"q"}, .qdot = {"qd", "qd2"}, .p = {"p"}};
                  t.expect(hamilton_equations(sym("q"), bad) == std::unexpected(MathError::domain_error),
                           "mismatched coordinate sizes fail");
                  // Action-angle requires exactly one degree of freedom.
                  const Coordinates two{.q = {"x", "y"},
                                        .qdot = {"xd", "yd"},
                                        .p = {"px", "py"}};
                  t.expect(action_integral(sym("px"), two, E) == std::unexpected(MathError::domain_error),
                           "action integral requires 1-DOF");
              })
        .test("kepler_lrl_conservation_and_so4",
              [&](TestContext& t) {
                  const Coordinates cart{.q = {"x", "y", "z"},
                                         .qdot = {"xd", "yd", "zd"},
                                         .p = {"px", "py", "pz"},
                                         .time = "t"};
                  const Expr mu = sym("mu");
                  auto k = kepler_system(cart, mu);
                  t.expect(k.has_value(), "Kepler system builds");
                  if (!k) {
                      return;
                  }
                  // H = (px^2 + py^2 + pz^2)/2 − μ (x^2 + y^2 + z^2)^(-1/2).
                  const Expr r2 = Expr::sum({sqr(sym("x")), sqr(sym("y")), sqr(sym("z"))});
                  const Expr H_expected = Expr::sum(
                      {Expr::product({half(), Expr::sum({sqr(sym("px")), sqr(sym("py")),
                                                         sqr(sym("pz"))})}),
                       neg(Expr::product({mu, Expr::power(r2, expr_ratio(-1, 2))}))});
                  t.expect(k->H == S(H_expected), "Kepler H = |p|^2/2 − μ/|q|");
                  // L_z = x py − y px.
                  t.expect(k->L[2] == S(Expr::sum({Expr::product({sym("x"), sym("py")}),
                                                   neg(Expr::product({sym("y"), sym("px")}))})),
                           "L_z = x p_y − y p_x");
                  // The plain simplifier alone cannot see {A_x, H} = 0 (it needs |q|^2 = q·q):
                  const auto plain = is_constant_of_motion(k->A[0], k->H, cart);
                  t.expect(plain.has_value() && !*plain,
                           "single-pass simplify does not close {A_x, H} on its own");
                  const auto alg = kepler_algebra(*k);
                  t.expect(alg.has_value(), "Kepler algebra decided without error");
                  if (!alg) {
                      return;
                  }
                  t.expect(alg->angular_momentum_conserved, "{L_i, H} = 0");
                  t.expect(alg->lrl_conserved, "{A_i, H} = 0 (Laplace–Runge–Lenz conserved)");
                  t.expect(alg->l_l_closes, "{L_i, L_j} = ε_ijk L_k");
                  t.expect(alg->l_a_closes, "{L_i, A_j} = ε_ijk A_k");
                  t.expect(alg->a_a_closes, "{A_i, A_j} = −2H ε_ijk L_k");
                  t.expect(alg->l_perp_a, "L·A = 0");
                  // A wrong closure is refuted, not waved through: {A_x, A_y} != +2H L_z.
                  const std::vector<SquareRelation> rad{{"r", k->radicand}};
                  const auto wrong = poisson_bracket_equals(
                      k->A[0], k->A[1], Expr::product({I(2), k->H, k->L[2]}), cart, rad);
                  t.expect(wrong.has_value() && !*wrong, "{A_x, A_y} = +2H L_z is refuted");
                  t.expect(kepler_symmetry(-1) == KeplerSymmetry::so4, "E < 0: so(4)");
                  t.expect(kepler_symmetry(1) == KeplerSymmetry::so3_1, "E > 0: so(3,1)");
                  t.expect(kepler_symmetry(0) == KeplerSymmetry::e3, "E = 0: e(3)");
                  t.expect(kepler_system(one, mu) == std::unexpected(MathError::domain_error),
                           "Kepler needs 3 degrees of freedom");
              })
        .run();
}
