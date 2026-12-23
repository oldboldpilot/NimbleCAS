// Malliavin calculus and Wiener chaos for polynomials in the increments of a Brownian motion, exact over Q.
// @author Olumuyiwa Oluwasanmi
//
// The time axis is cut into intervals of rational lengths d_1 .. d_n, and W_i is the increment of W over
// interval i. A functional is a polynomial in W_1 .. W_n. These are the smooth functionals that see W only on the
// grid; every definition of the calculus reduces to algebra on them, and no approximation is made.
//
// With H_k(x, d) = d^(k/2) He_k(x / sqrt d), the products H_p = prod_i H_(p_i)(W_i, d_i) with |p| = n span the
// functionals of chaos n, are orthogonal, E H_p^2 = prod_i p_i! d_i^(p_i), and H_p is the multiple integral of Ito of
// the indicator of the product of the intervals. A functional is stored by its coefficients in this basis.
//
// A process that is constant in time on each interval is a vector with one functional for each interval.
//
// not_implemented: more than 64 intervals, a chaos above 40, or more than 20000 terms. domain_error: operands with
// different intervals, or an index out of range.

export module nimblecas.malliavin;

import std;
import nimblecas.core;
import nimblecas.bigrational;

export namespace nimblecas {

using ChaosIndex = std::vector<std::size_t>;               // one entry for each interval
using ChaosTerms = std::map<ChaosIndex, BigRational>;      // without zero coefficients

class WienerFunctional {
public:
    // domain_error for no interval, a length that is not positive, or an index of the wrong size.
    [[nodiscard]] static auto from_chaos(std::vector<BigRational> lengths, const ChaosTerms& terms) -> Result<WienerFunctional>;
    // From the coefficients of the monomials prod W_i^p_i: the chaos expansion of the polynomial.
    [[nodiscard]] static auto from_monomials(std::vector<BigRational> lengths, const ChaosTerms& monomials) -> Result<WienerFunctional>;
    // The integral of h dW for h constant on each interval.
    [[nodiscard]] static auto wiener_integral(std::vector<BigRational> lengths, std::span<const BigRational> h) -> Result<WienerFunctional>;

    [[nodiscard]] auto lengths() const noexcept -> const std::vector<BigRational>& { return lengths_; }
    [[nodiscard]] auto chaos() const noexcept -> const ChaosTerms& { return terms_; }
    // The coefficients of the monomials.
    [[nodiscard]] auto monomials() const -> Result<ChaosTerms>;
    [[nodiscard]] auto degree() const -> std::size_t;  // the highest chaos; 0 for a constant
    // The part in chaos n.
    [[nodiscard]] auto chaos_part(std::size_t n) const -> WienerFunctional;

    [[nodiscard]] auto add(const WienerFunctional& other) const -> Result<WienerFunctional>;
    [[nodiscard]] auto subtract(const WienerFunctional& other) const -> Result<WienerFunctional>;
    [[nodiscard]] auto scale(const BigRational& factor) const -> WienerFunctional;
    [[nodiscard]] auto multiply(const WienerFunctional& other) const -> Result<WienerFunctional>;
    // The Wick product: H_p times H_q is H_(p + q).
    [[nodiscard]] auto wick_multiply(const WienerFunctional& other) const -> Result<WienerFunctional>;

    [[nodiscard]] auto mean() const -> BigRational;
    // E[F G], from the orthogonality.
    [[nodiscard]] auto inner_product(const WienerFunctional& other) const -> Result<BigRational>;
    [[nodiscard]] auto variance() const -> BigRational;
    // E[F | the path up to the end of interval k], k = 0 .. n.
    [[nodiscard]] auto conditional_mean(std::size_t k) const -> Result<WienerFunctional>;

    [[nodiscard]] auto operator==(const WienerFunctional&) const -> bool = default;

private:
    WienerFunctional(std::vector<BigRational> lengths, ChaosTerms terms) : lengths_(std::move(lengths)), terms_(std::move(terms)) {}
    std::vector<BigRational> lengths_;
    ChaosTerms terms_;
};
using StepProcess = std::vector<WienerFunctional>;  // the value on each interval

// --- Multiple integrals ------------------------------------------------------------------------

// A function on the n-th power of the time axis that is constant on products of intervals: the numbers of the n
// intervals, from 0, to the value. What is missing is 0. It need not be symmetric.
struct ChaosKernel {
    std::size_t order = 0;
    std::map<std::vector<std::size_t>, BigRational> values;
};
// The multiple integral of Ito, I_n(f). It depends only on the symmetric part of f.
[[nodiscard]] auto multiple_wiener_integral(std::vector<BigRational> lengths, const ChaosKernel& f) -> Result<WienerFunctional>;
// The symmetric f_n with F = sum of I_n(f_n).
[[nodiscard]] auto chaos_kernel(const WienerFunctional& f, std::size_t n) -> Result<ChaosKernel>;
// The contraction of the last r variables of f with the last r of g. By the product formula,
// I_n(f) I_m(g) = sum over r of r! C(n, r) C(m, r) I_(n + m - 2 r)(contraction) for symmetric f and g.
[[nodiscard]] auto contract_kernels(std::span<const BigRational> lengths, const ChaosKernel& f, const ChaosKernel& g, std::size_t r)
    -> Result<ChaosKernel>;

// --- The operators -----------------------------------------------------------------------------

// D_t F, the derivative of Malliavin.
[[nodiscard]] auto malliavin_derivative(const WienerFunctional& f) -> Result<StepProcess>;
// The Skorokhod integral of u, the adjoint of D: E[F delta(u)] = E[integral of D_t F u_t dt]. For a u whose value on
// each interval depends on the earlier intervals only, it is the integral of Ito. It equals the integral of u_t
// Wick-times white noise. domain_error unless there is one value for each interval.
[[nodiscard]] auto skorokhod_integral(const StepProcess& u) -> Result<WienerFunctional>;
// The integral of D_t F D_t G dt.
[[nodiscard]] auto malliavin_bracket(const WienerFunctional& f, const WienerFunctional& g) -> Result<WienerFunctional>;
// The Ornstein-Uhlenbeck operator L = -delta D, which is -n on chaos n; its inverse on F - E F; and its semigroup
// exp(t L) with r = exp(-t), which is r^n on chaos n, for any rational r.
[[nodiscard]] auto ornstein_uhlenbeck_operator(const WienerFunctional& f) -> WienerFunctional;
[[nodiscard]] auto ornstein_uhlenbeck_inverse(const WienerFunctional& f) -> WienerFunctional;
[[nodiscard]] auto ornstein_uhlenbeck_semigroup(const WienerFunctional& f, const BigRational& r) -> WienerFunctional;
// Var of <DF, -D L^-1 F>. By Nourdin and Peccati, for E F = 0 and Var F = 1 the distance of the law of F to the
// normal law in total variation is at most twice its square root.
[[nodiscard]] auto stein_discrepancy(const WienerFunctional& f) -> Result<BigRational>;

// The integrand of the formula of Clark and Ocone, F = E F + integral of E[D_t F | F_t] dW_t. Its value at t inside
// interval i is the functional returned, in which W_i and d_i stand for the increment and the time since the start of
// the interval, W_t - W_s and t - s, in every H_k(W_i, d_i).
[[nodiscard]] auto clark_ocone_integrand(const WienerFunctional& f) -> Result<StepProcess>;
// The integral of Ito of such an integrand. domain_error when the value on an interval depends on a later one.
[[nodiscard]] auto running_ito_integral(const StepProcess& u) -> Result<WienerFunctional>;

// --- White noise -------------------------------------------------------------------------------

// The S-transform (S F)(h) = E[F exp(integral of h dW - 1/2 integral of h^2 dt)]. It turns the Wick product into the
// product, and that of the white noise at time t is h(t).
[[nodiscard]] auto s_transform(const WienerFunctional& f, std::span<const BigRational> h) -> Result<BigRational>;
// The Wick exponential exp(integral of h dW - 1/2 integral of h^2 dt) up to chaos `order`.
[[nodiscard]] auto wick_exponential(std::vector<BigRational> lengths, std::span<const BigRational> h, std::size_t order)
    -> Result<WienerFunctional>;

}  // namespace nimblecas
