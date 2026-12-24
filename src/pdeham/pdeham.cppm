// NimbleCAS Homotopy Analysis Method (HAM) for nonlinear evolution PDEs, with the
// convergence-control parameter ħ, over the exact symbolic ring (Q[x])[[t]]/(t^N).
// @author Olumuyiwa Oluwasanmi
//
// This module implements the Homotopy Analysis Method — Liao's ħ-deformation — for the
// semilinear evolution PDE
//
//     u_t = F[u],   u(x, 0) = u_0(x),   F[u] = ν u_xx + c · u u_x + Σ_p a_p u^p,
//
// i.e. a diffusion term (ν u_xx), an optional Burgers/advection convection term
// (c · u u_x), and a polynomial reaction term f(u) = Σ_p a_p u^p. This is EXACTLY the
// class handled; an operator outside it (a different linear part, a non-polynomial
// nonlinearity, mixed higher derivatives) is a `MathError::not_implemented`.
//
// WHY THIS IS DISTINCT FROM ADM/HPM. The forward solvers in `nimblecas.pde`
// (solve_nonlinear_evolution_pde / _hpm, burgers, reaction_diffusion_quadratic, kdv)
// build the single Cauchy-Kovalevskaya / Adomian time series — the Taylor polynomial of
// the solution in t. HAM instead embeds the problem in a one-parameter homotopy carrying
// the convergence-control parameter ħ. The zeroth-order deformation is
//
//     (1 − q) L[φ(x,t;q) − u_0] = q ħ H(x,t) 𝒩[φ],   𝒩[φ] = φ_t − F[φ],
//
// with L = ∂_t the auxiliary linear operator, q ∈ [0,1] the embedding parameter and
// H ≡ 1 the auxiliary function. Expanding φ = u_0 + Σ_{m≥1} u_m q^m and matching powers
// of q gives the m-th order deformation equation
//
//     L[u_m − χ_m u_{m−1}] = ħ R_m,   R_m = (u_{m−1})_t − A_{m−1},   χ_m = [m ≥ 2],
//
// where A_{m−1} = [q^{m−1}] F[φ] is the (m−1)-th Adomian/q-graded polynomial of F. With
// L = ∂_t its exact right inverse is L^{-1} = ∫_0^t (·) dτ (zero datum, since every
// u_j for j ≥ 1 vanishes at t = 0), so each order is solved by one exact integration in t
//
//     u_m = χ_m u_{m−1} + ħ ∫_0^t R_m dτ,     u ≈ Σ_{m=0}^{order} u_m,
//
// and ħ is an extra degree of freedom the ADM/HPM Taylor series do not have.
//
// THE TWO GRADINGS (q vs t). This is the generalisation `nimblecas.pde` left open in its
// header ("does NOT (yet) offer a HAM variant … generalising the ħ-parameterised
// deformation from a single Q[[x]] series to the two-index (Q[x])[[t]] ring needs care").
// Here each component u_m(x,t) is a full truncated time series (a vector of x-polynomials,
// one per power of t), so φ is a series in BOTH q and t. A_{m−1} = [q^{m−1}] F[φ] is
// obtained by an exact q-convolution of the components u_0..u_{m−1} (each a t-series),
// x-derivatives taken by `nimblecas.diff`, and t-products by the truncated Cauchy product
// in the (Q[x])[[t]] ring. Because F only differentiates in x (q-degree preserving) and
// forms products (q-degree raising), [q^{m−1}] F depends solely on u_0..u_{m−1}: the
// recurrence is causal and exact.
//
// ħ = −1 REDUCTION. At ħ = −1 the deformation collapses to u_m = ∫_0^t A_{m−1} dτ (the
// (u_{m−1})_t term integrates back to χ_m u_{m−1} and cancels it, since u_{m−1}(x,0) = 0
// for m ≥ 2), which is exactly the ADM recursion — and hence the Cauchy-Kovalevskaya
// Taylor series that `nimblecas.pde` computes. At ħ = −1 every component is homogeneous of
// t-degree m, so Σ_{m=0}^{order} u_m reproduces the forward series c_0..c_order term for
// term. The `pdeham_tests` reduction test asserts this equality on a shared example.
//
// HONESTY (Rule 32). The result is an EXACT symbolic truncated series in t: a polynomial
// Σ_{k=0}^{order} c_k(x) t^k with c_k exact over Q, NOT a closed-form solution. It is exact
// term-by-term to the stated order under the HAM deformation; the truncation error is
// O(t^{order+1}) and no claim is made about the radius of convergence. Two honesty points
// specific to HAM: (1) only ħ = −1 yields the Taylor polynomial whose PDE residual is
// O(t^{order}); a general ħ selects a different (still exactly rational) member of the
// deformation family whose lower-order t-coefficients keep changing with the HAM order —
// that is the intended convergence-control freedom, not the Taylor series. (2) Because
// higher HAM orders correct lower t-coefficients, truncating at HAM order m and at t-order
// m are different truncations for ħ ≠ −1. Every symbolic `Result` error is propagated;
// order 0 or an operator outside the handled class is a `MathError` (domain_error /
// not_implemented).

export module nimblecas.pdeham;

import std;
import nimblecas.core;
import nimblecas.ratpoly;   // Rational (exact ħ and PDE coefficients)
import nimblecas.symbolic;  // Expr
import nimblecas.simplify;  // simplify (canonical folding of sums/scalings)
import nimblecas.diff;      // differentiate (exact spatial x-derivatives)
import nimblecas.expand;    // expand (exact distribution of polynomial products in x)

export namespace nimblecas {

// The exact class of nonlinear evolution PDEs handled: u_t = F[u] with
//
//     F[u] = diffusivity · u_xx  +  convection · u u_x  +  Σ_p reaction_coeffs[p] · u^p .
//
// `reaction_coeffs[p]` is the coefficient of u^p in the polynomial reaction f(u); an empty
// vector means f ≡ 0. `convection = −1` is the Burgers convective term (u u_x moved to the
// RHS as −u u_x); `convection = 0` drops it. `diffusivity = 0` drops the diffusion term.
// Any PDE expressible in this form is handled exactly; anything else is not_implemented.
struct HamPde {
    Rational diffusivity;                 // ν, coefficient of u_xx
    Rational convection;                  // c, coefficient of the convective term u u_x
    std::vector<Rational> reaction_coeffs; // f(u) = Σ_p reaction_coeffs[p] u^p
};

// Solve u_t = F[u], u(x,0) = u0, by the Homotopy Analysis Method with convergence-control
// parameter ħ = `hbar`, returning the truncated HAM approximation u ≈ Σ_{m=0}^{order} u_m
// as an Expr polynomial in the symbols `xvar` (space) and `tvar` (time), truncated at
// t^{order}. `u0` is the initial datum, an Expr in `xvar` (a polynomial in x for an exact
// terminating spatial degree; any Expr is accepted and handled exactly symbolically).
// `hbar = −1` recovers the ADM/HPM/Cauchy-Kovalevskaya forward series of `nimblecas.pde`.
//
// Errors: order == 0, or `xvar == tvar`, is domain_error. A HamPde outside the handled
// class cannot be constructed (the struct IS the class), so the only not_implemented path
// The work grows steeply with both, so an order above 16 or a reaction with more than 9
// coefficients (a degree above 8) is not_implemented too.
// is a degenerate/empty description with no diffusion, convection, or reaction (nothing to
// solve). Any symbolic Result error (overflow while folding a coefficient, an undefined
// form) is propagated verbatim.
[[nodiscard]] auto ham_pde_solve(const HamPde& pde, const Expr& u0, Rational hbar,
                                 std::size_t order, std::string_view tvar,
                                 std::string_view xvar) -> Result<Expr>;

// Convenience: reaction-diffusion u_t = diffusivity · u_xx + Σ_p reaction_coeffs[p] u^p.
[[nodiscard]] auto ham_reaction_diffusion(Rational diffusivity,
                                          std::vector<Rational> reaction_coeffs, const Expr& u0,
                                          Rational hbar, std::size_t order, std::string_view tvar,
                                          std::string_view xvar) -> Result<Expr>;

// Convenience: Burgers' equation u_t + u u_x = viscosity · u_xx, i.e. u_t = ν u_xx − u u_x.
[[nodiscard]] auto ham_burgers(Rational viscosity, const Expr& u0, Rational hbar,
                               std::size_t order, std::string_view tvar, std::string_view xvar)
    -> Result<Expr>;

}  // namespace nimblecas
