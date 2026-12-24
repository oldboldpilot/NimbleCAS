// NimbleCAS integral equations: Fredholm / Volterra solvers, exact over Q where possible.
// @author Olumuyiwa Oluwasanmi
//
// This module solves linear and nonlinear INTEGRAL EQUATIONS. The exact-over-Q engine
// works on polynomials in Q[x] (nimblecas.ratpoly): the unknown phi, the free term f, and
// the SEPARABLE (degenerate) kernel K(x,t) = Σ_i g_i(x) h_i(t) are all RationalPoly, and
// every kernel action reduces to elementary polynomial integrals evaluated through
// nimblecas.integrate (integrate_rational) at rational limits. Under those hypotheses the
// results below are the EXACT rational solution (the linear-algebra reduction) or the EXACT
// truncated Neumann/Picard/Adomian series — no floating point, no fabricated closed form.
//
//   * FREDHOLM 2nd kind  phi(x) = f(x) + lambda ∫_a^b K(x,t) phi(t) dt
//       - SEPARABLE kernel  -> a finite linear system (I − lambda M) c = d over Q, solved
//         exactly with nimblecas.matrix; phi = f + lambda Σ_i c_i g_i is EXACT.
//       - NEUMANN series    -> Σ_{n} (lambda 𝒦)^n f, truncated (exact per term; converges
//         when |lambda|·‖𝒦‖ < 1).
//   * FREDHOLM 1st kind  f(x) = ∫_a^b K(x,t) phi(t) dt  — ILL-POSED. For a separable kernel
//     only the moments c_i = ∫ h_i phi are recoverable (phi is NON-UNIQUE, needs
//     regularization). We return those moments when f ∈ span{g_i}; otherwise not_implemented
//     / domain_error. No phi is ever fabricated.
//   * VOLTERRA 2nd kind  phi(x) = f(x) + lambda ∫_a^x K(x,t) phi(t) dt
//       - PICARD successive approximation (always converges): the linear iterate equals the
//         truncated Neumann sum and is EXACT for polynomial data.
//       - CONVOLUTION kernel K(x,t) = k(x−t): the LAPLACE method Φ(s) = F(s)/(1 − lambda·k̂(s))
//         via nimblecas.laplace; returns the TRANSFORM-DOMAIN solution (no general inverse).
//   * NONLINEAR (HAMMERSTEIN / nonlinear VOLTERRA)  N(phi) a polynomial nonlinearity in phi:
//     solved by PICARD, and by the decomposition/homotopy family below.
//   * DECOMPOSITION / HOMOTOPY series (the analogues of Neumann/Picard for the nonlinear case):
//       - ADM  Adomian Decomposition: phi = Σ phi_n, phi_0 = f, phi_{n+1} = lambda 𝒦 A_n with
//         A_n the Adomian polynomials of N (graded projection). For N = identity A_n = phi_n,
//         so ADM reduces exactly to the Neumann/Picard series (a built-in cross-check).
//       - HPM  Homotopy Perturbation: the same graded recursion as ADM (ADM == HPM).
//       - HAM  Homotopy Analysis: convergence-control parameter ħ; HAM(ħ = −1) recovers ADM.
//
// HONESTY BOUNDARY. EXACT over Q for separable/polynomial kernels with elementary integrals
// and rational limits (the linear-algebra reduction and the truncated Neumann / Picard /
// Adomian / homotopy series). Truncated series are LOCAL, finite-order approximations of the
// true solution unless they terminate. A non-polynomial antiderivative (a logarithmic part or
// a genuine rational-function remainder) or a Laplace pair off the table returns
// MathError::not_implemented — never a fabricated closed form. Fredholm 1st kind is ill-posed.
// Every operation is total and railway-oriented (Rule 32): no exceptions, Result<T> throughout.

export module nimblecas.inteq;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.symbolic;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Nonlinearity — an autonomous polynomial nonlinearity N(phi) = Σ_j coeffs[j] phi^j.
// ---------------------------------------------------------------------------
// N = identity (coeffs {0,1}) models the LINEAR equation; N = phi^p models the classic
// Hammerstein / nonlinear-Volterra case. A t-dependent Hammerstein weight a(t) folds into
// the kernel factor h_i (since ∫ K a(t) M(phi) = ∫ [K a] M(phi)), so this autonomous form
// covers the separable nonlinear equations exactly over Q.
class Nonlinearity {
public:
    // N(phi) = Σ_j coeffs[j] phi^j (coeffs ascending in the power of phi).
    [[nodiscard]] static auto polynomial(std::vector<Rational> coeffs) -> Nonlinearity {
        return Nonlinearity{std::move(coeffs)};
    }
    // N(phi) = phi.
    [[nodiscard]] static auto identity() -> Nonlinearity {
        return Nonlinearity{std::vector<Rational>{Rational::from_int(0), Rational::from_int(1)}};
    }
    // N(phi) = phi^p (p == 0 gives the constant 1). Above kMaxPower it is not valid.
    static constexpr std::size_t kMaxPower = 1'000'000;
    [[nodiscard]] static auto power(std::size_t p) -> Nonlinearity;
    // Every function that is given one that is not valid reports a domain_error.
    [[nodiscard]] auto is_valid() const noexcept -> bool { return valid_; }

    [[nodiscard]] auto coefficients() const noexcept -> std::span<const Rational> {
        return coeffs_;
    }
    // True iff N is exactly the identity {0,1}: the case in which the decomposition series
    // reduce to the Neumann/Picard series (A_n == phi_n).
    [[nodiscard]] auto is_linear() const noexcept -> bool {
        return coeffs_.size() == 2 && coeffs_[0].is_zero() &&
               coeffs_[1] == Rational::from_int(1);
    }

    // Pointwise N(phi) as a polynomial (Horner over Q[x]). Exact for any polynomial phi.
    [[nodiscard]] auto apply(const RationalPoly& phi) const -> Result<RationalPoly>;

private:
    explicit Nonlinearity(std::vector<Rational> coeffs) : coeffs_(std::move(coeffs)) {}
    std::vector<Rational> coeffs_;  // ascending in the power of phi
    bool valid_ = true;
};

// ---------------------------------------------------------------------------
// SeparableKernel — the degenerate kernel K(x,t) = Σ_i g[i](x) h[i](t).
// ---------------------------------------------------------------------------
struct SeparableKernel {
    std::vector<RationalPoly> g;  // g_i(x)
    std::vector<RationalPoly> h;  // h_i(t)

    [[nodiscard]] auto rank() const noexcept -> std::size_t { return g.size(); }
    [[nodiscard]] auto is_valid() const noexcept -> bool { return g.size() == h.size(); }
};

// ---------------------------------------------------------------------------
// IntegralOperator — the linear action u -> lambda ∫ K(x,t) u(t) dt over a separable K.
// ---------------------------------------------------------------------------
// Fredholm: ∫_a^b (definite) -> lambda Σ_i g_i(x) [∫_a^b h_i u]. Volterra: ∫_a^x (variable
// upper limit) -> lambda Σ_i g_i(x) [∫_a^x h_i(t) u(t) dt], a polynomial in x. apply() FOLDS
// lambda in, so the whole action is lambda·𝒦 (the object appearing in every recursion here).
class IntegralOperator {
public:
    [[nodiscard]] static auto fredholm(SeparableKernel kernel, Rational lambda, Rational a,
                                       Rational b) -> Result<IntegralOperator>;
    [[nodiscard]] static auto volterra(SeparableKernel kernel, Rational lambda, Rational a)
        -> Result<IntegralOperator>;

    // (lambda 𝒦 u)(x). Fails with not_implemented when an integrand has no polynomial
    // antiderivative (non-elementary over Q for this representation), else propagates overflow.
    [[nodiscard]] auto apply(const RationalPoly& u) const -> Result<RationalPoly>;

    [[nodiscard]] auto lambda() const noexcept -> Rational { return lambda_; }
    [[nodiscard]] auto is_volterra() const noexcept -> bool { return volterra_; }
    [[nodiscard]] auto kernel() const noexcept -> const SeparableKernel& { return kernel_; }

private:
    IntegralOperator(SeparableKernel kernel, Rational lambda, Rational a, Rational b,
                     bool volterra)
        : kernel_(std::move(kernel)), lambda_(lambda), a_(a), b_(b), volterra_(volterra) {}

    SeparableKernel kernel_;
    Rational lambda_;
    Rational a_;
    Rational b_;      // ignored for a Volterra operator
    bool volterra_;
};

// ---------------------------------------------------------------------------
// Solution payloads.
// ---------------------------------------------------------------------------

// The exact separable Fredholm-2 solution phi(x) = f(x) + lambda Σ_i coefficients[i] g_i(x),
// with coefficients[i] = c_i = ∫_a^b h_i(t) phi(t) dt the solved moment constants.
struct FredholmSolution {
    RationalPoly phi;                    // the exact rational solution
    std::vector<Rational> coefficients;  // c_i (the separable moments)
};

// The recoverable information from an (ill-posed) Fredholm-1 separable equation: the moments
// c_i = ∫_a^b h_i(t) phi(t) dt determined by f ∈ span{g_i}. phi ITSELF IS NON-UNIQUE.
struct FirstKindSolution {
    std::vector<Rational> moments;  // c_i ; phi is NOT determined (regularization required)
};

// ===========================================================================
// FREDHOLM 2nd kind.
// ===========================================================================

// Exact separable solution. Builds M_ij = ∫_a^b h_i g_j and d_i = ∫_a^b h_i f, solves the
// r×r system (I − lambda M) c = d over Q with nimblecas.matrix, and returns
// phi = f + lambda Σ c_i g_i. domain_error if the kernel is ragged, if a moment integral is
// non-polynomial (not_implemented), or if (I − lambda M) is singular (lambda an eigenvalue).
[[nodiscard]] auto fredholm2_separable(const RationalPoly& f, const SeparableKernel& kernel,
                                       const Rational& lambda, const Rational& a,
                                       const Rational& b) -> Result<FredholmSolution>;

// Truncated Neumann (resolvent) series Σ_{n=0}^{order} (lambda 𝒦)^n f. Exact term by term;
// a local finite-order approximation of the true solution (it terminates only for a nilpotent
// operator). Convergence to the true phi requires |lambda|·‖𝒦‖ < 1.
[[nodiscard]] auto fredholm2_neumann(const RationalPoly& f, const SeparableKernel& kernel,
                                     const Rational& lambda, const Rational& a,
                                     const Rational& b, std::size_t order)
    -> Result<RationalPoly>;

// ===========================================================================
// FREDHOLM 1st kind (ill-posed).
// ===========================================================================

// Separable-kernel case: recover the moments c_i from f = Σ_i c_i g_i (exact over Q). phi is
// NOT reconstructed — the equation is ill-posed and admits infinitely many solutions; only the
// moments are determined. domain_error when f ∉ span{g_i} (no solution); not_implemented when
// the g_i are linearly dependent (the recoverable moments are themselves non-unique).
[[nodiscard]] auto fredholm1_separable(const RationalPoly& f, const SeparableKernel& kernel,
                                       const Rational& a, const Rational& b)
    -> Result<FirstKindSolution>;

// ===========================================================================
// VOLTERRA 2nd kind.
// ===========================================================================

// Linear Picard successive approximation to `order`. For the linear equation the Picard
// iterate equals the truncated Neumann sum Σ_{n=0}^{order} (lambda 𝒦)^n f, computed exactly
// over Q (𝒦 here is the Volterra operator ∫_a^x). Always convergent for Volterra.
[[nodiscard]] auto volterra2_picard(const RationalPoly& f, const SeparableKernel& kernel,
                                    const Rational& lambda, const Rational& a, std::size_t order)
    -> Result<RationalPoly>;

// Convolution-kernel Volterra via the Laplace transform: Φ(s) = F(s)/(1 − lambda·k̂(s)), where
// F = L{f} and k̂ = L{kernel} (the kernel k(x−t) supplied as k in the variable `var`). Returns
// the TRANSFORM-DOMAIN solution Φ(s) simplified; a general inverse transform is not provided,
// so this is honest about staying in the s-domain. not_implemented if f or the kernel is off
// the Laplace table.
[[nodiscard]] auto volterra_convolution_laplace(const Expr& f, const Expr& kernel,
                                                const Rational& lambda, std::string_view var,
                                                std::string_view s) -> Result<Expr>;

// ===========================================================================
// NONLINEAR (Hammerstein / nonlinear Volterra) — Picard.
// ===========================================================================

// Nonlinear Volterra Picard iterate after `iterations` steps: psi_0 = f,
// psi_{k+1} = f + lambda ∫_a^x K(x,t) N(psi_k(t)) dt. Exact over Q while N keeps the iterate
// polynomial (any polynomial N does). Returns the truncated iterate (a local approximation).
[[nodiscard]] auto volterra_nonlinear_picard(const RationalPoly& f, const SeparableKernel& kernel,
                                             const Rational& lambda, const Rational& a,
                                             const Nonlinearity& n, std::size_t iterations)
    -> Result<RationalPoly>;

// Hammerstein (nonlinear Fredholm) Picard iterate: psi_{k+1} = f + lambda ∫_a^b K N(psi_k).
// Exact over Q for polynomial data; returns the truncated iterate. Note that for a definite
// (Fredholm) integral Picard need not converge — this is a finite-order iterate, honestly.
[[nodiscard]] auto hammerstein_picard(const RationalPoly& f, const SeparableKernel& kernel,
                                      const Rational& lambda, const Rational& a, const Rational& b,
                                      const Nonlinearity& n, std::size_t iterations)
    -> Result<RationalPoly>;

// ===========================================================================
// DECOMPOSITION / HOMOTOPY series (ADM / HPM / HAM).
// ===========================================================================

// Adomian polynomials A_0..A_k of the nonlinearity N for the components phi_0..phi_k
// (k = components.size() − 1). A_m is the grade-m projection [p^m] N(Σ_i p^i phi_i), computed
// exactly over Q by truncated arithmetic in the formal parameter p. For N = identity, A_m
// reduces to phi_m. domain_error on an empty component list; overflow propagated.
[[nodiscard]] auto adomian_polynomials(const Nonlinearity& n,
                                       const std::vector<RationalPoly>& components)
    -> Result<std::vector<RationalPoly>>;

// ADM solution to `order`: phi_0 = f, phi_{n+1} = lambda 𝒦 A_n, result Σ_{n=0}^{order} phi_n.
// `op` is the linear integral operator (Fredholm or Volterra). Exact over Q; truncated series.
// For a linear N this is identically the Neumann/Picard series (cross-check).
[[nodiscard]] auto adm_solve(const IntegralOperator& op, const RationalPoly& f,
                             const Nonlinearity& n, std::size_t order) -> Result<RationalPoly>;

// HPM solution. The homotopy (1−p)(phi − f) + p(phi − f − lambda 𝒦 N(phi)) = 0 collapses to the
// SAME graded recursion as ADM, so this returns the identical series (ADM == HPM).
[[nodiscard]] auto hpm_solve(const IntegralOperator& op, const RationalPoly& f,
                             const Nonlinearity& n, std::size_t order) -> Result<RationalPoly>;

// HAM solution with convergence-control parameter ħ. The m-th order deformation is
// phi_m = χ_m phi_{m−1} + ħ (phi_{m−1} − δ_{m,1} f − lambda 𝒦 A_{m−1}), χ_m = 0 (m=1) else 1;
// result Σ_{m=0}^{order} phi_m. ħ = −1 recovers ADM/HPM exactly (asserted in tests). ħ is the
// extra freedom HAM adds; other ħ give a different, still-exactly-rational family member.
[[nodiscard]] auto ham_solve(const IntegralOperator& op, const RationalPoly& f,
                             const Nonlinearity& n, const Rational& hbar, std::size_t order)
    -> Result<RationalPoly>;

// Exact Volterra Integro-Differential Equation (IDE) via Picard iteration over Q:
//   u'(x) = f(x) + alpha(x) u(x) + lambda * integral_a^x K(x, t) u(t) dt,  u(a) = u0.
// Exact per term; truncated at `iterations` Picard sweeps.
[[nodiscard]] auto volterra_ide_picard(const RationalPoly& f,
                                       const RationalPoly& alpha,
                                       const SeparableKernel& kernel,
                                       const Rational& lambda,
                                       const Rational& a,
                                       const Rational& u0,
                                       std::size_t iterations) -> Result<RationalPoly>;

// Exact Fredholm Integro-Differential Equation (IDE) with separable kernel over Q:
//   u'(x) = f(x) + lambda * integral_a^b K(x, t) u(t) dt,  u(x0) = u0.
// Exact and complete over Q (reduces to r x r rational linear system (I - lambda M) c = d).
[[nodiscard]] auto fredholm_ide_separable(const RationalPoly& f,
                                          const SeparableKernel& kernel,
                                          const Rational& lambda,
                                          const Rational& a,
                                          const Rational& b,
                                          const Rational& x0,
                                          const Rational& u0) -> Result<RationalPoly>;

}  // namespace nimblecas
