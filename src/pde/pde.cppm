// NimbleCAS exact linear evolution PDEs via power series in time.
// @author Olumuyiwa Oluwasanmi
//
// A linear evolution PDE is
//
//     u_t = L[u],    u(x, 0) = phi(x),
//
// where L is a spatial differential operator with rational-polynomial coefficients
// acting on functions of x, and the initial datum phi is a polynomial in x. Its exact
// solution is the classical time power series (the Cauchy-Kovalevskaya construction)
//
//     u(x, t) = sum_{n>=0} (L^n[phi](x) / n!) t^n,
//
// so the coefficient of t^n is c_n(x) = L^n[phi] / n!, itself a polynomial in x. We build
// the c_n iteratively without ever forming a factorial: c_0 = phi and
//
//     c_n = L[c_{n-1}] * (1/n),
//
// which telescopes to L^n[phi] / n! exactly. The spatial polynomials are RationalPoly
// over Q[x]; L is supplied as a SpatialOperator (phi -> L[phi]) so the caller chooses the
// physics. Convenience builders assemble the common constant-coefficient operators from
// RationalPoly::derivative and scale: heat (L = a * d^2/dx^2), transport (L = c * d/dx),
// and advection-diffusion (L = c * d/dx + a * d^2/dx^2).
//
// HONESTY. This is EXACT over Q for polynomial initial data phi under a
// polynomial-coefficient L: every c_n is an exact RationalPoly and, because a
// constant-coefficient L strictly lowers the degree of a polynomial, the series
// TERMINATES (L^n[phi] = 0 once n exceeds the degree budget) — the truncated result is the
// closed-form solution. It is the whole-line / formal power-series construction: NO
// boundary conditions are imposed, and it is neither a boundary-value nor a Fourier
// solver. For non-polynomial phi (or an L that does not preserve polynomials) the same
// recurrence yields the exact Taylor coefficients up to the requested order, i.e. a
// truncated approximation whose error is bounded by the truncation order.
//
// Rule 32 railway: every RationalPoly / Rational Result error is propagated; order 0 and
// missing operators are MathError::domain_error.

export module nimblecas.pde;

import std;
import nimblecas.core;
import nimblecas.ratpoly;

export namespace nimblecas {

// The spatial operator L of the evolution PDE u_t = L[u]: it consumes a spatial
// polynomial p(x) and returns L[p](x) on the railway. L = phi -> phi'' models the heat
// equation, L = phi -> phi' the transport equation, and so on.
using SpatialOperator = std::function<Result<RationalPoly>(const RationalPoly&)>;

// Solve u_t = L[u], u(x,0) = phi, returning the time-series coefficients c_0..c_order,
// where c_n(x) is the coefficient of t^n. c_0 = phi and c_n = L[c_{n-1}] * (1/n), so the
// returned vector holds order+1 RationalPolys and equals L^n[phi]/n! term by term without
// forming any factorial. For polynomial phi under a polynomial-preserving L the trailing
// c_n are the zero polynomial (the series terminates). order == 0 or an empty operator is
// a domain_error; any error raised by L is propagated.
[[nodiscard]] auto solve_evolution_pde(const SpatialOperator& l, const RationalPoly& phi,
                                       std::size_t order) -> Result<std::vector<RationalPoly>>;

// Evaluate the truncated solution sum_n c_n(x) t^n exactly at the rational point (x, t),
// using Horner in t and exact polynomial evaluation of each c_n at x. The coefficient list
// must be non-empty (else domain_error); Rational overflow is propagated.
[[nodiscard]] auto evaluate(const std::vector<RationalPoly>& coeffs, const Rational& x,
                            const Rational& t) -> Result<Rational>;

// --- Convenience operator builders ------------------------------------------
// Heat / diffusion operator L[phi] = diffusivity * phi'' (u_t = a u_xx).
[[nodiscard]] auto heat_operator(Rational diffusivity) -> SpatialOperator;
// Transport / advection operator L[phi] = speed * phi' (u_t = c u_x).
[[nodiscard]] auto transport_operator(Rational speed) -> SpatialOperator;
// Combined advection-diffusion operator L[phi] = speed * phi' + diffusivity * phi''.
[[nodiscard]] auto advection_diffusion(Rational speed, Rational diffusivity) -> SpatialOperator;

// ===========================================================================
// Nonlinear evolution PDEs (Cauchy-Kovalevskaya / Adomian time series) and a
// 1-D boundary-value (Poisson) solver. ADDITIVE to the linear API above.
// @author Olumuyiwa Oluwasanmi
//
// NONLINEAR EVOLUTION. For u_t = L[u] + N[u], u(x,0) = phi, with L a linear
// polynomial-coefficient spatial operator and N a (possibly nonlinear) spatial term,
// expand u(x,t) = sum_n c_n(x) t^n. Matching [t^k] on both sides (u_t shifts the index
// by one) gives the exact Cauchy-Kovalevskaya recurrence
//
//     (k+1) c_{k+1} = L[c_k] + A_k,      A_k = [t^k] N( sum_{i<=k} c_i(x) t^i ),
//
// where A_k is the k-th ADOMIAN polynomial of N: the time-grade-k projection of N
// applied to the partial sum. This is exactly the graded-projection Adomian
// construction of nimblecas.perturbation (see that module's header for why the graded
// projection of N of the whole partial sum, not a naive difference of partial sums, is
// the correct A_k), transported from Q[[x]] to the ring (Q[x])[[t]]: each series
// coefficient c_n(x) is a full spatial RationalPoly rather than a Rational, so the
// projection is performed natively over RationalPoly and NO link dependency on
// nimblecas.perturbation is added. Because [t^k] N depends only on c_0..c_k (products
// cannot lower the t-degree and the spatial derivative preserves it), the recurrence is
// causal and well defined.
//
// HONESTY (nonlinear). The result is the EXACT truncated Taylor series in t: the
// returned c_0..c_order are exact rationals-in-x and the discrete law
// (k+1) c_{k+1} = L[c_k] + A_k holds exactly on every retained term. For a genuine
// nonlinearity the series does NOT in general terminate; it is a LOCAL-in-t solution,
// valid only inside the time radius of convergence, and is NOT a global closed form
// (e.g. inviscid Burgers u(x,0) = x yields x - x t + x t^2 - ... = x/(1+t), singular at
// t = -1; reaction u_t = u^2 with u(x,0) = 1 yields 1 + t + t^2 + ... = 1/(1-t)). No
// boundary conditions are imposed (whole-line / formal construction), matching the
// linear solver above. Rule 32 railway: every RationalPoly / Rational error propagates.

// A spatial term acting on a TRUNCATED TIME SERIES. Given the coefficients c_0..c_M of
// u(x,t) = sum_n c_n(x) t^n (a vector of M+1 RationalPolys), it returns the time series
// of N[u](x,t) as a vector of the SAME length. For Burgers N[u] = -(u * u_x); for the
// quadratic reaction N[u] = u^2. Built from the series_* primitives below.
using TimeSeriesOperator =
    std::function<Result<std::vector<RationalPoly>>(const std::vector<RationalPoly>&)>;

// --- Time-series primitives (Cauchy product in t / spatial derivative) -------
// Scale every time coefficient by the rational s.
[[nodiscard]] auto series_scale(const std::vector<RationalPoly>& a, const Rational& s)
    -> Result<std::vector<RationalPoly>>;
// Spatial x-derivative applied coefficient-wise (d/dx of each c_n(x)); the length is
// preserved, so the series of u_x is returned to the same time-truncation order.
[[nodiscard]] auto series_dx(const std::vector<RationalPoly>& a)
    -> Result<std::vector<RationalPoly>>;
// Truncated Cauchy product in t: result_k = sum_{i+j=k} a_i(x) b_j(x), 0 <= k < len.
// Both operands must have equal length (else domain_error).
[[nodiscard]] auto series_product(const std::vector<RationalPoly>& a,
                                  const std::vector<RationalPoly>& b)
    -> Result<std::vector<RationalPoly>>;

// Solve u_t = L[u] + N[u], u(x,0) = phi, returning the time coefficients c_0..c_order
// (order+1 RationalPolys, c_n = coefficient of t^n) via the Adomian / Cauchy-Kovalevskaya
// recurrence above. `linear` may be empty (treated as L = 0, i.e. a pure-nonlinear PDE);
// `nonlinear` MUST be non-empty. order == 0, a null nonlinear term, or a nonlinear term
// that does not return the truncation length is a domain_error; any error raised by L or
// N is propagated. EXACT truncated series (see HONESTY above): local in t, not global.
[[nodiscard]] auto solve_nonlinear_evolution_pde(const SpatialOperator& linear,
                                                 const TimeSeriesOperator& nonlinear,
                                                 const RationalPoly& phi, std::size_t order)
    -> Result<std::vector<RationalPoly>>;

// HPM solution of the same nonlinear evolution PDE u_t = L[u] + N[u], u(x,0) = phi. The
// homotopy (1-p)(u_t - phi_t) + p(u_t - L[u] - N[u]) = 0 (phi_t = 0: the datum does not
// depend on t) collapses, order by order in p, to the identical Cauchy-Kovalevskaya
// recurrence (k+1) c_{k+1} = L[c_k] + A_k that solve_nonlinear_evolution_pde already
// implements — the same ADM == HPM equivalence nimblecas.perturbation and nimblecas.inteq
// establish for the ODE and integral-equation cases, transported here to the (Q[x])[[t]]
// series ring. Returns the IDENTICAL series (same preconditions/errors as
// solve_nonlinear_evolution_pde).
//
// HONEST GAP: unlike nimblecas.perturbation and nimblecas.inteq, this module does NOT (yet)
// offer a HAM variant (the ħ convergence-control deformation) for genuine PDEs. Generalising
// the ħ-parameterised deformation from a single Q[[x]] series to the two-index (Q[x])[[t]]
// ring used here needs care that has not been done and verified; rather than guess at it,
// this gap is left open and documented, matching Rule 32's honesty discipline.
[[nodiscard]] auto solve_nonlinear_evolution_pde_hpm(const SpatialOperator& linear,
                                                     const TimeSeriesOperator& nonlinear,
                                                     const RationalPoly& phi, std::size_t order)
    -> Result<std::vector<RationalPoly>>;

// --- Concrete nonlinear builders --------------------------------------------
// Burgers' equation u_t + u u_x = viscosity * u_xx, i.e. u_t = viscosity u_xx - u u_x.
// L = heat_operator(viscosity), N[u] = -(u * u_x). viscosity == 0 gives the inviscid
// equation. Returns c_0..c_order (EXACT truncated time series; local in t).
[[nodiscard]] auto burgers(Rational viscosity, const RationalPoly& phi, std::size_t order)
    -> Result<std::vector<RationalPoly>>;
// Quadratic reaction-diffusion u_t = diffusivity * u_xx + u^2 (Fisher-type source).
// L = heat_operator(diffusivity), N[u] = u^2. Returns c_0..c_order (EXACT truncated; local).
[[nodiscard]] auto reaction_diffusion_quadratic(Rational diffusivity, const RationalPoly& phi,
                                                std::size_t order)
    -> Result<std::vector<RationalPoly>>;

// --- Boundary-value / steady-state: 1-D Poisson -----------------------------
// Solve the Dirichlet BVP u''(x) = f(x) on [a, b] with u(a) = alpha, u(b) = beta, for a
// polynomial source f. EXACT over Q: a particular p with p'' = f is obtained by
// integrating f twice, then u = p + C1 x + C0 with (C1, C0) fixed by the exact 2x2
// rational solve of the two boundary equations. Unlike the evolution series this is a
// genuine closed-form polynomial (no truncation). a == b is a degenerate interval and a
// domain_error; Rational overflow is propagated.
[[nodiscard]] auto solve_poisson_bvp_1d(const RationalPoly& f, const Rational& a,
                                        const Rational& alpha, const Rational& b,
                                        const Rational& beta) -> Result<RationalPoly>;

// ===========================================================================
// Additional equation families (ADDITIVE; all built on the machinery above).
// @author Olumuyiwa Oluwasanmi
// ===========================================================================

// --- Wave equation / second-order-in-time linear evolution ------------------
// For a SECOND-order-in-time linear PDE u_tt = L[u] the Cauchy-Kovalevskaya data are
// BOTH u(x,0) = phi and u_t(x,0) = psi (one datum no longer determines the solution).
// Expanding u(x,t) = sum_n c_n(x) t^n and matching [t^n] (u_tt shifts the index down by
// two) gives the exact two-step recurrence
//
//     (n+2)(n+1) c_{n+2} = L[c_n],      c_0 = phi,  c_1 = psi,
//
// so the even coefficients descend from phi and the odd ones from psi. Returns the exact
// truncated time series c_0..c_order (order+1 RationalPolys). order == 0 (which cannot
// carry the second datum psi) or an empty operator is a domain_error; any error raised by
// L propagates. For polynomial phi, psi under a constant-coefficient L the series
// TERMINATES and the truncation is the closed form; otherwise it is the exact truncated
// Taylor series in t (local in t, no boundary conditions imposed).
[[nodiscard]] auto solve_wave_pde(const SpatialOperator& l, const RationalPoly& phi,
                                  const RationalPoly& psi, std::size_t order)
    -> Result<std::vector<RationalPoly>>;

// Classical wave equation u_tt = speed^2 * u_xx with u(x,0) = phi, u_t(x,0) = psi. Wires
// L = heat_operator(speed^2) (i.e. speed^2 * d^2/dx^2) into solve_wave_pde; hence
// c_2 = (speed^2 / 2) * phi''. speed may be any rational (including 0). Returns the exact
// truncated time series c_0..c_order (see solve_wave_pde for semantics).
[[nodiscard]] auto wave_equation(Rational speed, const RationalPoly& phi,
                                 const RationalPoly& psi, std::size_t order)
    -> Result<std::vector<RationalPoly>>;

// --- KdV: nonlinear dispersive evolution ------------------------------------
// Korteweg-de Vries u_t + u u_x + u_xxx = 0, i.e. u_t = -u_xxx - u u_x. The dispersive
// third-derivative term is LINEAR, so it is carried as L[u] = -u_xxx; the convective term
// N[u] = -(u * u_x) is the same nonlinearity shape as inviscid Burgers and reuses the
// Adomian / Cauchy-Kovalevskaya machinery of solve_nonlinear_evolution_pde. Returns the
// exact truncated time series c_0..c_order. For a genuine (non-linear-datum) phi the
// series does NOT terminate: it is a LOCAL-in-t exact Taylor solution, NOT a global closed
// form and NOT a travelling-wave soliton in closed form. order == 0 is a domain_error;
// any RationalPoly error propagates.
[[nodiscard]] auto kdv(const RationalPoly& phi, std::size_t order)
    -> Result<std::vector<RationalPoly>>;

// --- Schrodinger equation (exact Gaussian-rational time series) -------------
// A time coefficient of the Schrodinger series is intrinsically COMPLEX (the recurrence
// carries the exact factor i), so it cannot live in the real RationalPoly ring. ComplexPoly
// is a Gaussian-rational polynomial: re + i*im with re, im exact RationalPolys over Q[x].
// This keeps the whole construction EXACT (coefficients in (Q + iQ)[x]) using only the
// existing RationalPoly substrate, so NO new module dependency is pulled in.
struct ComplexPoly {
    RationalPoly re;  // real part (polynomial in x over Q)
    RationalPoly im;  // imaginary part (polynomial in x over Q)

    [[nodiscard]] static auto make(RationalPoly real_part, RationalPoly imag_part) -> ComplexPoly {
        return ComplexPoly{std::move(real_part), std::move(imag_part)};
    }
    [[nodiscard]] auto is_zero() const noexcept -> bool { return re.is_zero() && im.is_zero(); }
    [[nodiscard]] auto is_equal(const ComplexPoly& o) const noexcept -> bool {
        return re.is_equal(o.re) && im.is_equal(o.im);
    }
};

// Solve the time-dependent Schrodinger equation  i u_t = -u_xx + V(x) u,  u(x,0) = phi,
// for a real polynomial potential V and real polynomial initial datum phi. Rearranged to
// first-order-in-time form u_t = M[u] with the EXACT complex operator
//
//     M[u] = i * ( u_xx - V*u ),
//
// the Cauchy-Kovalevskaya recurrence is c_0 = phi (as re=phi, im=0) and
// c_n = M[c_{n-1}] / n, evaluated natively over ComplexPoly. Returns the exact truncated
// series c_0..c_order (order+1 ComplexPolys).
//
// HONESTY. Coefficients are EXACT Gaussian-rational polynomials; the discrete law
// n*c_n = M[c_{n-1}] holds exactly on every retained term. For the FREE particle (V = 0)
// and polynomial phi the operator strictly lowers spatial degree, so the series
// TERMINATES and the truncation is the closed form. For a non-zero polynomial potential V
// multiplication by V raises degree and the series need NOT terminate: it is then the
// EXACT truncated Taylor series in t, LOCAL in t, with NO boundary conditions imposed.
// order == 0 is a domain_error; any RationalPoly error propagates.
[[nodiscard]] auto solve_schrodinger(const RationalPoly& potential, const RationalPoly& phi,
                                     std::size_t order) -> Result<std::vector<ComplexPoly>>;

// Free-particle special case  i u_t = -u_xx  (V = 0). For polynomial phi the exact series
// TERMINATES (closed form). Thin wrapper over solve_schrodinger with a zero potential.
[[nodiscard]] auto schrodinger_free_particle(const RationalPoly& phi, std::size_t order)
    -> Result<std::vector<ComplexPoly>>;

// --- Robin / mixed 1-D Poisson BVP and additional nonlinear PDEs -------------
// Solve u''(x) = f(x) on [a, b] with general Robin/Neumann/Dirichlet boundary conditions:
//     a0 u(a) + a1 u'(a) = alpha,     b0 u(b) + b1 u'(b) = beta
// Exact over Q. Rejects a == b or singular boundary matrix (e.g. pure Neumann a0 = b0 = 0)
// with MathError::domain_error.
[[nodiscard]] auto solve_poisson_robin_1d(const RationalPoly& f, const Rational& a,
                                          const Rational& a0, const Rational& a1,
                                          const Rational& alpha, const Rational& b,
                                          const Rational& b0, const Rational& b1,
                                          const Rational& beta) -> Result<RationalPoly>;

// Fisher-KPP reaction-diffusion: u_t = diffusivity * u_xx + rate * u * (1 - u).
// Exact truncated Taylor series c_0..c_order over Q.
[[nodiscard]] auto fisher_kpp(Rational diffusivity, Rational rate, const RationalPoly& phi,
                              std::size_t order) -> Result<std::vector<RationalPoly>>;

// Nonlinear cubic Klein-Gordon equation: u_tt = speed^2 * u_xx - mass2 * u - coupling * u^3
// with u(x,0) = phi and u_t(x,0) = psi. Exact truncated Taylor series c_0..c_order over Q.
[[nodiscard]] auto klein_gordon_cubic(Rational speed, Rational mass2, Rational coupling,
                                      const RationalPoly& phi, const RationalPoly& psi,
                                      std::size_t order) -> Result<std::vector<RationalPoly>>;

}  // namespace nimblecas

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas {

namespace {

// Exact evaluation of a RationalPoly at a rational point via Horner from the top degree
// down: acc <- acc * x + coeff_i. The zero polynomial (degree -1) yields 0.
[[nodiscard]] auto eval_poly(const RationalPoly& p, const Rational& x) -> Result<Rational> {
    return try_fold(p.coefficients() | std::views::reverse, Rational{},
                    [&](const Rational& acc, const Rational& c) { return acc.multiply(x) + c; });
}

// p / n for n >= 1.
[[nodiscard]] auto divided_by(const RationalPoly& p, std::size_t n) -> Result<RationalPoly> {
    return Rational::make(1, static_cast<std::int64_t>(n)).and_then([&](const Rational& inverse) { return p.scale(inverse); });
}

[[nodiscard]] auto second_derivative(const RationalPoly& p) -> Result<RationalPoly> {
    return p.derivative().and_then([](const RationalPoly& d1) { return d1.derivative(); });
}

}  // namespace

auto solve_evolution_pde(const SpatialOperator& l, const RationalPoly& phi, std::size_t order)
    -> Result<std::vector<RationalPoly>> {
    using Coeffs = std::vector<RationalPoly>;
    if (order == 0 || !l) {
        return make_error<Coeffs>(MathError::domain_error);
    }
    // The step index n is cast to int64 for Rational::make below; guard the physically
    // unreachable case of an order beyond INT64_MAX so the cast can never wrap.
    if (order > static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max())) {
        return make_error<Coeffs>(MathError::overflow);
    }
    Coeffs coeffs;
    coeffs.reserve(order + 1);
    coeffs.push_back(phi);  // c_0 = phi
    return try_for_each(std::views::iota(1UZ, order + 1), [&](std::size_t n) {
        // c_n = L[c_{n-1}] / n
        return l(coeffs.back())
            .and_then([n](const RationalPoly& applied) { return divided_by(applied, n); })
            .transform([&](RationalPoly c_n) { coeffs.push_back(std::move(c_n)); });
    }).transform([&] { return std::move(coeffs); });
}

auto evaluate(const std::vector<RationalPoly>& coeffs, const Rational& x, const Rational& t)
    -> Result<Rational> {
    if (coeffs.empty()) {
        return make_error<Rational>(MathError::domain_error);
    }
    // Horner in t: acc <- acc * t + c_n(x), sweeping n from the top coefficient down.
    return try_fold(coeffs | std::views::reverse, Rational{}, [&](const Rational& acc, const RationalPoly& c) {
        return eval_poly(c, x).and_then([&](const Rational& cn_x) { return acc.multiply(t) + cn_x; });
    });
}

auto heat_operator(Rational diffusivity) -> SpatialOperator {
    return [diffusivity](const RationalPoly& phi) {
        return second_derivative(phi).and_then([&](const RationalPoly& d2) { return d2.scale(diffusivity); });
    };
}

auto transport_operator(Rational speed) -> SpatialOperator {
    return [speed](const RationalPoly& phi) {
        return phi.derivative().and_then([&](const RationalPoly& d1) { return d1.scale(speed); });
    };
}

auto advection_diffusion(Rational speed, Rational diffusivity) -> SpatialOperator {
    return [speed, diffusivity](const RationalPoly& phi) {
        return phi.derivative().and_then([&](const RationalPoly& d1) {
            // speed * phi' + diffusivity * phi''
            return d1.scale(speed) + d1.derivative().and_then([&](const RationalPoly& d2) { return d2.scale(diffusivity); });
        });
    };
}

// ===========================================================================
// Nonlinear evolution PDEs and the 1-D Poisson BVP.
// ===========================================================================

namespace {

// Exact indefinite integral of a RationalPoly with zero constant of integration:
// integral of sum a_i x^i dx = sum a_i/(i+1) x^{i+1}. The zero polynomial integrates to
// zero. (RationalPoly exposes derivative() but not integrate(), so we supply it here.)
[[nodiscard]] auto integrate_poly(const RationalPoly& p) -> Result<RationalPoly> {
    if (p.is_zero()) {
        return RationalPoly{};
    }
    const auto coeffs = p.coefficients();
    std::vector<Rational> out(coeffs.size() + 1);  // out[0] = 0 (constant of integration)
    return try_for_each(std::views::iota(1UZ, out.size()), [&](std::size_t n) {
        return coeffs[n - 1].divide(Rational::from_int(static_cast<std::int64_t>(n))).transform(assign_to(out[n]));  // n >= 1, never zero
    }).transform([&] { return RationalPoly::from_coeffs(std::move(out)); });
}

}  // namespace

auto series_scale(const std::vector<RationalPoly>& a, const Rational& s)
    -> Result<std::vector<RationalPoly>> {
    return try_transform(a, [&](const RationalPoly& c) { return c.scale(s); });
}

auto series_dx(const std::vector<RationalPoly>& a) -> Result<std::vector<RationalPoly>> {
    return try_transform(a, [](const RationalPoly& c) { return c.derivative(); });
}

auto series_product(const std::vector<RationalPoly>& a, const std::vector<RationalPoly>& b)
    -> Result<std::vector<RationalPoly>> {
    if (a.size() != b.size()) {
        return make_error<std::vector<RationalPoly>>(MathError::domain_error);
    }
    return try_transform(std::views::iota(0UZ, a.size()), [&](std::size_t k) {
        return try_fold(std::views::iota(0UZ, k + 1), RationalPoly{},
                        [&](const RationalPoly& acc, std::size_t i) { return acc + a[i].multiply(b[k - i]); });
    });
}

auto solve_nonlinear_evolution_pde(const SpatialOperator& linear,
                                   const TimeSeriesOperator& nonlinear, const RationalPoly& phi,
                                   std::size_t order)
    -> Result<std::vector<RationalPoly>> {
    using Coeffs = std::vector<RationalPoly>;
    if (order == 0 || !nonlinear) {
        return make_error<Coeffs>(MathError::domain_error);
    }
    // The step index k+1 is cast to int64 for Rational::make; guard the physically
    // unreachable overflow of an order beyond INT64_MAX so the cast can never wrap.
    if (order > static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max())) {
        return make_error<Coeffs>(MathError::overflow);
    }
    const std::size_t len = order + 1;

    // The running partial sum P = sum_{i<=k} c_i(x) t^i, held as a length-`len` time
    // series with the not-yet-known coefficients left zero. Since [t^k] N(P) depends only
    // on c_0..c_k, those trailing zeros never affect the projection A_k we extract.
    Coeffs partial(len);  // all zero polynomials
    partial[0] = phi;     // c_0 = phi

    // A_k = [t^k] N(P): one nonlinear evaluation on the sum so far. (Re-evaluating N
    // per step is the clear O(order) x O(product) route; an incremental single-pass
    // scheme as in nimblecas.perturbation is possible but not needed for correctness.)
    const auto projection = [&](std::size_t k) {
        return nonlinear(partial).and_then([&](Coeffs image) {
            // N must preserve the length.
            return image.size() == len ? Result<RationalPoly>{std::move(image[k])} : make_error<RationalPoly>(MathError::domain_error);
        });
    };
    return try_for_each(std::views::iota(0UZ, order), [&](std::size_t k) {
        // c_{k+1} = (L[c_k] + A_k) / (k+1), without L when no linear operator is supplied.
        return projection(k)
            .and_then([&](RationalPoly a_k) { return linear ? a_k + linear(partial[k]) : Result<RationalPoly>{std::move(a_k)}; })
            .and_then([&](const RationalPoly& rhs) { return divided_by(rhs, k + 1); })
            .transform(assign_to(partial[k + 1]));
    }).transform([&] { return std::move(partial); });
}

namespace {

// N[u] = -(u * u_x): differentiate the series in x, Cauchy-multiply by u, negate.
[[nodiscard]] auto convective(const std::vector<RationalPoly>& u) -> Result<std::vector<RationalPoly>> {
    return series_dx(u)
        .and_then([&](const std::vector<RationalPoly>& ux) { return series_product(u, ux); })
        .and_then([](const std::vector<RationalPoly>& product) { return series_scale(product, Rational::from_int(-1)); });
}

}  // namespace

auto solve_nonlinear_evolution_pde_hpm(const SpatialOperator& linear,
                                       const TimeSeriesOperator& nonlinear, const RationalPoly& phi,
                                       std::size_t order)
    -> Result<std::vector<RationalPoly>> {
    return solve_nonlinear_evolution_pde(linear, nonlinear, phi, order);
}

auto burgers(Rational viscosity, const RationalPoly& phi, std::size_t order)
    -> Result<std::vector<RationalPoly>> {
    return solve_nonlinear_evolution_pde(heat_operator(viscosity), convective, phi, order);
}

auto reaction_diffusion_quadratic(Rational diffusivity, const RationalPoly& phi,
                                  std::size_t order) -> Result<std::vector<RationalPoly>> {
    // N[u] = u^2: the truncated Cauchy square of the series.
    const TimeSeriesOperator square = [](const std::vector<RationalPoly>& u)
        -> Result<std::vector<RationalPoly>> { return series_product(u, u); };
    return solve_nonlinear_evolution_pde(heat_operator(diffusivity),
                                         square, phi, order);
}

auto solve_poisson_bvp_1d(const RationalPoly& f, const Rational& a, const Rational& alpha,
                          const Rational& b, const Rational& beta) -> Result<RationalPoly> {
    // Degenerate interval: the two Dirichlet conditions collapse onto one point.
    if (a == b) {
        return make_error<RationalPoly>(MathError::domain_error);
    }
    // u = p + C1 x + C0 with  p(a)+C1 a+C0 = alpha,  p(b)+C1 b+C0 = beta. Subtracting,
    // C1 = ( (alpha - beta) - (p(a) - p(b)) ) / (a - b), then C0 = alpha - p(a) - C1 a.
    const auto fitted = [&](const RationalPoly& p, const Rational& pa, const Rational& pb) {
        return a.subtract(b)  // != 0 (checked above)
            .and_then([&](const Rational& a_minus_b) { return (alpha.subtract(beta) - pa.subtract(pb)) / a_minus_b; })
            .and_then([&](const Rational& c1) {
                return (alpha.subtract(pa) - c1.multiply(a)).and_then([&](const Rational& c0) {
                    return p.add(RationalPoly::monomial(c1, 1)) + RationalPoly::constant(c0);
                });
            });
    };
    // Particular solution p with p'' = f: integrate f twice (zero constants).
    return integrate_poly(f).and_then(integrate_poly).and_then([&](const RationalPoly& p) {
        return zip_results(eval_poly(p, a), eval_poly(p, b)).and_then(unpacked([&](const Rational& pa, const Rational& pb) {
            return fitted(p, pa, pb);
        }));
    });
}

// ===========================================================================
// Wave equation, KdV, and Schrodinger.
// ===========================================================================

auto solve_wave_pde(const SpatialOperator& l, const RationalPoly& phi, const RationalPoly& psi,
                    std::size_t order) -> Result<std::vector<RationalPoly>> {
    using Coeffs = std::vector<RationalPoly>;
    if (order == 0 || !l) {
        return make_error<Coeffs>(MathError::domain_error);
    }
    // n+2 is cast to int64 for the exact 1/(n+2) and 1/(n+1) scalings; guard the physically
    // unreachable case of an order beyond INT64_MAX so the casts can never wrap.
    if (order > static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max())) {
        return make_error<Coeffs>(MathError::overflow);
    }
    Coeffs coeffs(order + 1);  // all zero polynomials
    coeffs[0] = phi;           // c_0 = phi
    coeffs[1] = psi;           // c_1 = psi = u_t(x,0)
    // (n+2)(n+1) c_{n+2} = L[c_n]; the two divisions by (n+1) and (n+2) are done
    // separately so their product can never overflow int64 for large order.
    return try_for_each(std::views::iota(0UZ, order - 1), [&](std::size_t n) {
        return l(coeffs[n])
            .and_then([n](const RationalPoly& applied) { return divided_by(applied, n + 1); })
            .and_then([n](const RationalPoly& step) { return divided_by(step, n + 2); })
            .transform(assign_to(coeffs[n + 2]));
    }).transform([&] { return std::move(coeffs); });
}

auto wave_equation(Rational speed, const RationalPoly& phi, const RationalPoly& psi,
                   std::size_t order) -> Result<std::vector<RationalPoly>> {
    // u_tt = speed^2 u_xx: L = (speed^2) * d^2/dx^2 = heat_operator(speed^2).
    return speed.multiply(speed).and_then([&](const Rational& c2) { return solve_wave_pde(heat_operator(c2), phi, psi, order); });
}

auto kdv(const RationalPoly& phi, std::size_t order) -> Result<std::vector<RationalPoly>> {
    // Dispersion carried as the LINEAR operator L[u] = -u_xxx.
    const SpatialOperator dispersion = [](const RationalPoly& p) {
        return second_derivative(p)
            .and_then([](const RationalPoly& d2) { return d2.derivative(); })
            .and_then([](const RationalPoly& d3) { return d3.scale(Rational::from_int(-1)); });
    };
    // The convective nonlinearity is identical in shape to inviscid Burgers.
    return solve_nonlinear_evolution_pde(dispersion, convective, phi, order);
}

namespace {

// --- ComplexPoly arithmetic (Gaussian-rational polynomial ring) --------------
// Multiply by i: i*(re + i*im) = -im + i*re.  (Exact; negation via scale by -1.)
[[nodiscard]] auto cpoly_times_i(const ComplexPoly& z) -> Result<ComplexPoly> {
    return z.im.scale(Rational::from_int(-1)).transform([&](RationalPoly neg_im) { return ComplexPoly::make(std::move(neg_im), z.re); });
}

// f applied to the real and the imaginary part.
template <typename F>
[[nodiscard]] auto by_parts(const ComplexPoly& z, const F& f) -> Result<ComplexPoly> {
    return zip_results(f(z.re), f(z.im)).transform(unpacked(ComplexPoly::make));
}

// Second spatial derivative applied to both parts: (re + i*im)_xx.
[[nodiscard]] auto cpoly_dxx(const ComplexPoly& z) -> Result<ComplexPoly> { return by_parts(z, second_derivative); }

// Multiply by a real polynomial V: V*(re + i*im) = (V*re) + i*(V*im).
[[nodiscard]] auto cpoly_mul_real(const ComplexPoly& z, const RationalPoly& v)
    -> Result<ComplexPoly> {
    return by_parts(z, [&](const RationalPoly& part) { return part.multiply(v); });
}

// Component-wise subtraction a - b.
[[nodiscard]] auto cpoly_sub(const ComplexPoly& a, const ComplexPoly& b) -> Result<ComplexPoly> {
    return zip_results(a.re.subtract(b.re), a.im.subtract(b.im)).transform(unpacked(ComplexPoly::make));
}

// Scale both parts by a rational s.
[[nodiscard]] auto cpoly_scale(const ComplexPoly& z, const Rational& s) -> Result<ComplexPoly> {
    return by_parts(z, [&](const RationalPoly& part) { return part.scale(s); });
}

// Apply the Schrodinger operator M[z] = i * ( z_xx - V*z ) to a ComplexPoly.
[[nodiscard]] auto schrodinger_apply(const ComplexPoly& z, const RationalPoly& potential,
                                     bool free_particle) -> Result<ComplexPoly> {
    return cpoly_dxx(z)
        .and_then([&](ComplexPoly zxx) {
            return free_particle ? Result<ComplexPoly>{std::move(zxx)}
                                 : cpoly_mul_real(z, potential).and_then([&](const ComplexPoly& vz) { return cpoly_sub(zxx, vz); });
        })
        .and_then(cpoly_times_i);  // i * ( z_xx - V*z )
}

}  // namespace

auto solve_schrodinger(const RationalPoly& potential, const RationalPoly& phi, std::size_t order)
    -> Result<std::vector<ComplexPoly>> {
    using Coeffs = std::vector<ComplexPoly>;
    if (order == 0) {
        return make_error<Coeffs>(MathError::domain_error);
    }
    // The step index n is cast to int64 for Rational::make; guard the physically
    // unreachable case of an order beyond INT64_MAX so the cast can never wrap.
    if (order > static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max())) {
        return make_error<Coeffs>(MathError::overflow);
    }
    const bool free_particle = potential.is_zero();
    Coeffs coeffs;
    coeffs.reserve(order + 1);
    coeffs.push_back(ComplexPoly::make(phi, RationalPoly{}));  // c_0 = phi + i*0
    return try_for_each(std::views::iota(1UZ, order + 1), [&](std::size_t n) {
        // c_n = M[c_{n-1}] / n
        return schrodinger_apply(coeffs.back(), potential, free_particle)
            .and_then([n](const ComplexPoly& applied) {
                return Rational::make(1, static_cast<std::int64_t>(n)).and_then([&](const Rational& inverse) { return cpoly_scale(applied, inverse); });
            })
            .transform([&](ComplexPoly c_n) { coeffs.push_back(std::move(c_n)); });
    }).transform([&] { return std::move(coeffs); });
}

auto schrodinger_free_particle(const RationalPoly& phi, std::size_t order)
    -> Result<std::vector<ComplexPoly>> {
    return solve_schrodinger(RationalPoly{}, phi, order);  // V = 0
}

auto solve_poisson_robin_1d(const RationalPoly& f, const Rational& a, const Rational& a0,
                            const Rational& a1, const Rational& alpha, const Rational& b,
                            const Rational& b0, const Rational& b1, const Rational& beta)
    -> Result<RationalPoly> {
    if (a == b) {
        return make_error<RationalPoly>(MathError::domain_error);
    }
    // C1 and C0 of u = p + C1 x + C0 from the values of p and p' at the ends:
    // (a0*a + a1)*C1 + a0*C0 = alpha - a0*p(a) - a1*p'(a)
    // (b0*b + b1)*C1 + b0*C0 = beta  - b0*p(b) - b1*p'(b)
    const auto constants = [&](const Rational& pa, const Rational& pb, const Rational& dpa, const Rational& dpb) {
        const auto m00 = a0.multiply(a) + a1;
        const auto m10 = b0.multiply(b) + b1;
        const auto r0 = alpha - a0.multiply(pa) - a1.multiply(dpa);
        const auto r1 = beta - b0.multiply(pb) - b1.multiply(dpb);
        return (m00 * b0 - m10 * a0).and_then([&](const Rational& det) {
            // Cramer's rule: C1 = (r0*b0 - r1*a0)/det, C0 = (m00*r1 - m10*r0)/det.
            return det.is_zero() ? make_error<std::tuple<Rational, Rational>>(MathError::domain_error)
                                 : zip_results((r0 * b0 - r1 * a0) / det, (m00 * r1 - m10 * r0) / det);
        });
    };
    return integrate_poly(f).and_then([&](const RationalPoly& slope) {              // p'
        return integrate_poly(slope).and_then([&](const RationalPoly& particular) {  // p with p'' = f
            return zip_results(eval_poly(particular, a), eval_poly(particular, b), eval_poly(slope, a), eval_poly(slope, b))
                .transform_error([](MathError) { return MathError::domain_error; })
                .and_then(unpacked(constants))
                .and_then(unpacked([&](const Rational& c1, const Rational& c0) {
                    return particular.add(RationalPoly::monomial(c1, 1)) + RationalPoly::constant(c0);
                }));
        });
    });
}

auto fisher_kpp(Rational diffusivity, Rational rate, const RationalPoly& phi, std::size_t order)
    -> Result<std::vector<RationalPoly>> {
    const SpatialOperator lin = [diffuse = heat_operator(diffusivity), rate](const RationalPoly& u) { return diffuse(u) + u.scale(rate); };
    const TimeSeriesOperator nonlin = [rate](const std::vector<RationalPoly>& u) {
        return series_product(u, u).and_then([&](const std::vector<RationalPoly>& square) {
            return rate.negate().and_then([&](const Rational& neg_rate) { return series_scale(square, neg_rate); });
        });
    };
    return solve_nonlinear_evolution_pde(lin, nonlin, phi, order);
}

auto klein_gordon_cubic(Rational speed, Rational mass2, Rational coupling, const RationalPoly& phi,
                        const RationalPoly& psi, std::size_t order)
    -> Result<std::vector<RationalPoly>> {
    if (order == 0) {
        return make_error<std::vector<RationalPoly>>(MathError::domain_error);
    }
    std::vector<RationalPoly> coeffs;
    coeffs.reserve(order + 1);
    coeffs.push_back(phi);
    coeffs.push_back(psi);

    // (n+2)(n+1) c_{n+2} = L[c_n] - mass2 c_n - coupling (u^3)_n
    const auto next = [&](const SpatialOperator& wave_op, std::size_t n) {
        // Compute (u^3)_n using prefix c_0..c_n.
        const std::vector<RationalPoly> prefix(coeffs.begin(), coeffs.begin() + static_cast<std::ptrdiff_t>(n + 1));
        return series_product(prefix, prefix)
            .and_then([&](const std::vector<RationalPoly>& u2) { return series_product(u2, prefix); })
            .and_then([&](const std::vector<RationalPoly>& u3) { return wave_op(coeffs[n]) - coeffs[n].scale(mass2) - u3[n].scale(coupling); })
            .and_then([n](const RationalPoly& rhs) { return divided_by(rhs, (n + 2) * (n + 1)); })
            .transform([&](RationalPoly c) { coeffs.push_back(std::move(c)); });
    };
    return speed.multiply(speed)
        .and_then([&](const Rational& speed2) {
            const SpatialOperator wave_op = heat_operator(speed2);
            return try_for_each(std::views::iota(0UZ, order - 1), [&](std::size_t n) { return next(wave_op, n); });
        })
        .transform([&] { return std::move(coeffs); });
}

}  // namespace nimblecas
