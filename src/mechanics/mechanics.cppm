// NimbleCAS Hamiltonian mechanics: Legendre transform, canonical equations, Poisson
// brackets, conserved quantities, phase space, and action-angle variables.
// @author Olumuyiwa Oluwasanmi
//
// These operators are exact, symbolic compositions over the differentiation engine
// (nimblecas.diff) and Cohen automatic simplification (nimblecas.simplify). Nothing here
// is numeric: a canonical coordinate system carries the symbol names of the generalized
// coordinates q_i, their velocities q̇_i, and their conjugate momenta p_i, and every
// operator is a partial-derivative composition in which the other symbols are held fixed
// (q and p are treated as independent phase-space coordinates, exactly as Hamilton's
// formalism requires).
//
// The Legendre transform L(q,q̇,t) -> H(q,p,t) inverts the momentum map p_i = ∂L/∂q̇_i to
// recover q̇_i(q,p,t). That inversion is only linear (hence exactly solvable here) when L
// is affine/quadratic in the velocities: the Hessian M_ij = ∂²L/∂q̇_i∂q̇_j must be free of
// the velocities, and it must be non-singular. When M depends on the velocities (L is
// cubic or higher in q̇) or when det M simplifies to zero, the inversion is reported as
// MathError::not_implemented — the honest boundary of this module.
//
// The one-degree-of-freedom action J = (1/2π)∮ p dq is returned as its integrand
// p(q,E) obtained by solving H(q,p)=E for p (elementary only when H is quadratic in p).
// The closed-form ∮ is generally non-elementary (p(q,E) is an irrational function such as
// sqrt(2E - ω²q²), outside the rational domain of nimblecas.integrate), so the closed form
// is left absent and the angle variable θ = ∂W/∂J is reported as not_implemented rather
// than fabricated. Dimension mismatches are MathError::domain_error; any differentiation
// or simplification failure propagates (Result / MathError, Rule 32).

export module nimblecas.mechanics;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.expand;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// A canonical coordinate system.
//
// q[i], qdot[i], p[i] are the symbol names of the i-th generalized coordinate, its
// velocity q̇_i, and its conjugate momentum p_i; they must all have the same length
// (the number of degrees of freedom). time is the name of the evolution parameter.
// ---------------------------------------------------------------------------
struct Coordinates {
    std::vector<std::string> q;      // generalized coordinates q_i
    std::vector<std::string> qdot;   // velocities q̇_i (same size as q)
    std::vector<std::string> p;      // conjugate momenta p_i (same size as q)
    std::string time{"t"};           // evolution-parameter symbol
};

// The result of a Legendre transform L(q,q̇,t) -> H(q,p,t).
struct Hamiltonian {
    Expr H;                        // H(q,p,t) = Σ p_i q̇_i − L, in phase-space variables
    std::vector<Expr> momenta;     // p_i = ∂L/∂q̇_i, in (q,q̇,t) — the momentum definition
    std::vector<Expr> velocities;  // q̇_i(q,p,t), the inverted momentum map
};

// Hamilton's canonical first-order system (also the phase-space velocity field).
struct HamiltonSystem {
    std::vector<Expr> qdot;  // q̇_i = ∂H/∂p_i
    std::vector<Expr> pdot;  // ṗ_i = −∂H/∂q_i
};

// The 1-DOF action integrand p(q,E) for J = (1/2π)∮ p dq.
struct ActionIntegral {
    Expr integrand;                   // p(q,E): the ∮ p dq integrand at energy E
    std::string coordinate;           // the q variable of integration
    std::optional<Expr> closed_form;  // the elementary ∮ p dq, if one was found (else absent)
};

// Legendre transform L(q,q̇,t) -> H(q,p,t). Defines p_i = ∂L/∂q̇_i, inverts the (linear)
// momentum map to obtain q̇_i(q,p,t), and forms H = Σ p_i q̇_i − L in phase-space
// variables. Fails with domain_error (inconsistent coordinate sizes) or not_implemented
// (L not quadratic in the velocities, or a singular mass matrix).
[[nodiscard]] auto legendre_transform(const Expr& lagrangian, const Coordinates& coords)
    -> Result<Hamiltonian>;

// Hamilton's canonical equations q̇_i = ∂H/∂p_i, ṗ_i = −∂H/∂q_i as a 2n first-order system.
[[nodiscard]] auto hamilton_equations(const Expr& H, const Coordinates& coords)
    -> Result<HamiltonSystem>;

// Poisson bracket {f,g} = Σ_i (∂f/∂q_i ∂g/∂p_i − ∂f/∂p_i ∂g/∂q_i).
[[nodiscard]] auto poisson_bracket(const Expr& f, const Expr& g, const Coordinates& coords)
    -> Result<Expr>;

// Total time derivative along the Hamiltonian flow: df/dt = {f,H} + ∂f/∂t.
[[nodiscard]] auto total_time_derivative(const Expr& f, const Expr& H,
                                         const Coordinates& coords) -> Result<Expr>;

// Whether f is a constant of motion, i.e. df/dt = {f,H} + ∂f/∂t simplifies to 0.
[[nodiscard]] auto is_constant_of_motion(const Expr& f, const Expr& H,
                                         const Coordinates& coords) -> Result<bool>;

// Indices i of cyclic (ignorable) coordinates: H is free of q_i, hence p_i is conserved.
[[nodiscard]] auto cyclic_coordinates(const Expr& H, const Coordinates& coords)
    -> Result<std::vector<std::size_t>>;

// Implicit phase curve of a level set H(q,p)=E: returns the relation H − E (which is 0 on
// the curve).
[[nodiscard]] auto phase_curve(const Expr& H, const Expr& energy) -> Result<Expr>;

// Phase-space vector field (q̇,ṗ) for sampling/plotting — Hamilton's equations by another
// name.
[[nodiscard]] auto phase_portrait_field(const Expr& H, const Coordinates& coords)
    -> Result<HamiltonSystem>;

// 1-DOF action integrand: solve H(q,p)=E for p(q,E), the ∮ p dq integrand. Requires a
// single degree of freedom (domain_error otherwise) and H at most quadratic in p
// (not_implemented otherwise). The closed form is filled in only if it is elementary here.
[[nodiscard]] auto action_integral(const Expr& H, const Coordinates& coords,
                                   const Expr& energy) -> Result<ActionIntegral>;

// Angle variable θ = ∂W/∂J, where W = ∫ p dq is Hamilton's characteristic function.
// Elementary only when the action's closed form exists; otherwise not_implemented (honest:
// the module does not fabricate a closed form for a non-elementary action).
[[nodiscard]] auto angle_variable(const Expr& H, const Coordinates& coords,
                                  const Expr& energy) -> Result<Expr>;

// ---------------------------------------------------------------------------
// Brackets and conservation modulo adjoined square roots.
//
// Central-force Hamiltonians carry |q| = sqrt(q·q), and after differentiation the identities
// that make a bracket vanish (e.g. x^2 + y^2 + z^2 = r^2) are invisible to single-pass Cohen
// simplification. Each SquareRelation{symbol, radicand} below names such a root: every
// power radicand^(k/2) in the bracket is rewritten as symbol^k and the result is decided by
// is_zero_modulo (nimblecas.expand) in the ring with symbol^2 = radicand. A `true` is a
// proof that the identity holds on every branch of the root; `false` says the bracket
// differs from `expected` as a ring element; an expression the normal form cannot decide
// (a leftover transcendental function, a negative power of a sum) is not_implemented.
// ---------------------------------------------------------------------------

// Whether {f, g} == expected, decided exactly modulo the given radical relations.
[[nodiscard]] auto poisson_bracket_equals(const Expr& f, const Expr& g, const Expr& expected,
                                          const Coordinates& coords,
                                          std::span<const SquareRelation> radicals)
    -> Result<bool>;

// Whether f is a constant of motion of H ({f,H} + ∂f/∂t == 0) modulo the radical relations.
[[nodiscard]] auto is_constant_of_motion_modulo(const Expr& f, const Expr& H,
                                                const Coordinates& coords,
                                                std::span<const SquareRelation> radicals)
    -> Result<bool>;

// ---------------------------------------------------------------------------
// The Kepler problem in Cartesian canonical coordinates (unit mass, 3 degrees of freedom):
//   H = |p|^2/2 − μ/|q|,   L = q × p,   A = p × L − μ q/|q|  (Laplace–Runge–Lenz).
// |q| is the radical (q·q)^(1/2). Everything is exact and symbolic; μ is any Expr.
// ---------------------------------------------------------------------------
struct KeplerSystem {
    Coordinates coords;     // the 3-DOF canonical system the quantities are written in
    Expr mu;                // gravitational parameter μ
    Expr radicand;          // q·q = q_1^2 + q_2^2 + q_3^2, with |q| = radicand^(1/2)
    Expr H;                 // the Hamiltonian
    std::vector<Expr> L;    // angular momentum components (size 3)
    std::vector<Expr> A;    // Laplace–Runge–Lenz components (size 3)
};

// Build the Kepler Hamiltonian and its L and A vectors. Requires exactly 3 degrees of
// freedom (domain_error otherwise).
[[nodiscard]] auto kepler_system(const Coordinates& coords, const Expr& mu)
    -> Result<KeplerSystem>;

// The Lie algebra spanned by L and the scaled A/sqrt(∓2E) on an energy shell H = E:
// so(4) for E < 0 (bound orbits), so(3,1) for E > 0 (scattering), and the Euclidean e(3)
// for E = 0, where {A_i, A_j} = 0.
enum class KeplerSymmetry : std::uint8_t { so4, so3_1, e3 };

// The exact bracket relations of the Kepler problem, each decided by poisson_bracket_equals
// modulo |q|^2 = q·q (a `true` is a symbolic proof):
//   {L_i, H} = 0, {A_i, H} = 0, {L_i, L_j} = ε_ijk L_k, {L_i, A_j} = ε_ijk A_k,
//   {A_i, A_j} = −2H ε_ijk L_k, and L·A = 0.
struct KeplerAlgebra {
    bool angular_momentum_conserved{};  // {L_i, H} = 0 for i = 1..3
    bool lrl_conserved{};               // {A_i, H} = 0 for i = 1..3
    bool l_l_closes{};                  // {L_i, L_j} = ε_ijk L_k
    bool l_a_closes{};                  // {L_i, A_j} = ε_ijk A_k
    bool a_a_closes{};                  // {A_i, A_j} = −2H ε_ijk L_k
    bool l_perp_a{};                    // L·A = 0
};
[[nodiscard]] auto kepler_algebra(const KeplerSystem& k) -> Result<KeplerAlgebra>;

// The symmetry algebra on the shell H = E, from the sign of E (−1, 0, +1): so(4), e(3), so(3,1).
[[nodiscard]] auto kepler_symmetry(int energy_sign) -> KeplerSymmetry;
[[nodiscard]] auto to_string(KeplerSymmetry s) -> std::string_view;

}  // namespace nimblecas
