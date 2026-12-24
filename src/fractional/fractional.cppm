// NimbleCAS fractional calculus: Mittag-Leffler function, exact power rule, discretised
// fractional operators and fractional initial value problems.
// @author Olumuyiwa Oluwasanmi
//
// The lower terminal of every operator is 0. Exact results are over Rational (int64); values are
// double. A function returns the value within the accuracy it documents, or a MathError.

export module nimblecas.fractional;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;

export namespace nimblecas {

// --- Mittag-Leffler function -------------------------------------------------

// E_{alpha,beta}(x) = sum_k x^k / Gamma(alpha k + beta).
struct MittagLefflerOrder {
    double alpha{1.0};
    double beta{1.0};
};

// A value and an estimate of its absolute error.
struct MittagLefflerValue {
    double value{};
    double error{};
};

// Real x, alpha > 0, real beta with |beta| <= 150. The value is returned only if its estimated
// error is at most 1e-10 |value|; otherwise not_converged. So a zero of the function, and values
// below 1e-290, are refused. domain_error: alpha <= 0 or a non-finite argument. overflow: the
// value exceeds the range of double. not_implemented: |beta| > 150.
[[nodiscard]] auto mittag_leffler_estimate(MittagLefflerOrder order, double x)
    -> Result<MittagLefflerValue>;
// The value of mittag_leffler_estimate.
[[nodiscard]] auto mittag_leffler(MittagLefflerOrder order, double x) -> Result<double>;

// --- Exact power rule --------------------------------------------------------

// coefficient * x^exponent.
struct PowerTerm {
    Rational coefficient;
    Rational exponent;
};

// Gamma(numerator) / Gamma(denominator). PowerSum brings both arguments into (0, 1] through
// Gamma(a+1) = a Gamma(a), and leaves an argument as it arose when that does not fit in int64.
struct GammaRatio {
    Rational numerator;
    Rational denominator;

    [[nodiscard]] auto operator==(const GammaRatio&) const -> bool = default;
};

// coefficient * gamma * x^exponent; an absent gamma is 1.
struct FractionalTerm {
    Rational coefficient;
    std::optional<GammaRatio> gamma;
    Rational exponent;

    [[nodiscard]] auto operator==(const FractionalTerm&) const -> bool = default;
};

// A finite sum of powers with exact coefficients, closed under fractional integration and
// differentiation. Like terms are collected, so sums built by different routes compare equal
// while every ratio could be reduced; unreduced sums have the same value but may not.
//
// Every operator needs an order >= 0 (else domain_error) and exponents > -1 (else domain_error:
// the integral from 0 diverges). int64 overflow of an exponent or coefficient gives overflow.
class PowerSum {
public:
    PowerSum() = default;  // the zero sum
    [[nodiscard]] static auto make(std::span<const PowerTerm> terms) -> Result<PowerSum>;

    [[nodiscard]] auto terms() const noexcept -> std::span<const FractionalTerm> { return terms_; }
    [[nodiscard]] auto is_zero() const noexcept -> bool { return terms_.empty(); }

    [[nodiscard]] auto add(const PowerSum& other) const -> Result<PowerSum>;
    [[nodiscard]] auto scale(const Rational& factor) const -> Result<PowerSum>;

    // Riemann-Liouville integral I^order: x^p -> Gamma(p+1)/Gamma(p+order+1) x^(p+order).
    [[nodiscard]] auto integral(const Rational& order) const -> Result<PowerSum>;
    // Riemann-Liouville derivative D^order: x^p -> Gamma(p+1)/Gamma(p-order+1) x^(p-order), zero
    // where the denominator has a pole.
    [[nodiscard]] auto derivative(const Rational& order) const -> Result<PowerSum>;
    // Caputo derivative, n = ceil(order): zero on x^p for integers 0 <= p < n, the
    // Riemann-Liouville rule for p > n-1, and domain_error for any other p.
    [[nodiscard]] auto caputo(const Rational& order) const -> Result<PowerSum>;

    // The value at x >= 0, within 1e-12 relative. domain_error: x < 0, or x = 0 with a negative
    // exponent. not_converged: the terms cancel too far. overflow: out of the range of double.
    [[nodiscard]] auto evaluate(double x) const -> Result<double>;
    [[nodiscard]] auto to_string() const -> std::string;

    [[nodiscard]] auto operator==(const PowerSum&) const -> bool = default;

private:
    enum class Rule : std::uint8_t { integral, derivative, caputo };
    [[nodiscard]] auto apply(Rule rule, const Rational& order) const -> Result<PowerSum>;
    // Collects like terms and drops zeros.
    [[nodiscard]] static auto collect(std::vector<FractionalTerm> terms) -> Result<PowerSum>;

    std::vector<FractionalTerm> terms_;
};

// --- Discretised operators ---------------------------------------------------

// f(0), f(step), ..., f(n step).
struct UniformSamples {
    std::span<const double> values;
    double step{};
};

// [0, end] in `steps` equal steps.
struct Interval {
    double end{};
    std::size_t steps{};
};

// Each operator returns its approximation at the last node. These are discretisations: the error
// falls at the stated rate for smooth f and is not estimated.
// domain_error: an order outside the stated range, too few samples, a step or end that is not
// positive, more than 10^6 steps, or a non-finite sample. overflow: a non-finite result.
// not_converged: in grunwald_letnikov and caputo_l2, the step is so small for the order that
// rounding error would exceed 1e-3 of the result and samples.

// Grunwald-Letnikov derivative, 0 <= alpha <= 20, at least 2 samples. First order.
[[nodiscard]] auto grunwald_letnikov(UniformSamples f, double alpha) -> Result<double>;
[[nodiscard]] auto grunwald_letnikov(const std::function<double(double)>& f, double alpha,
                                     Interval interval) -> Result<double>;
// Riemann-Liouville integral by product integration of the piecewise linear interpolant,
// 0 < alpha <= 20, at least 2 samples. Second order.
[[nodiscard]] auto product_integral(UniformSamples f, double alpha) -> Result<double>;
[[nodiscard]] auto product_integral(const std::function<double(double)>& f, double alpha,
                                    Interval interval) -> Result<double>;
// Caputo derivative, L1 scheme, 0 < alpha < 1, at least 2 samples. Order 2 - alpha.
[[nodiscard]] auto caputo_l1(UniformSamples f, double alpha) -> Result<double>;
[[nodiscard]] auto caputo_l1(const std::function<double(double)>& f, double alpha,
                             Interval interval) -> Result<double>;
// Caputo derivative for 1 < alpha < 2, at least 4 samples: I^(2-alpha) by product integration of
// the second differences (one-sided at both ends). Second order.
[[nodiscard]] auto caputo_l2(UniformSamples f, double alpha) -> Result<double>;
[[nodiscard]] auto caputo_l2(const std::function<double(double)>& f, double alpha,
                             Interval interval) -> Result<double>;

// --- Initial value problems --------------------------------------------------

// Caputo D^alpha y = rhs(t, y) on [0, t_end], 0 < alpha <= 2, with initial = {y(0)} for
// alpha <= 1 and {y(0), y'(0)} for alpha > 1.
struct FractionalIvp {
    double alpha{1.0};
    std::vector<double> initial;
    double t_end{1.0};
    std::size_t steps{100};  // even, 2 .. 20000
    double tolerance{0.1};
};

struct FractionalSolution {
    std::vector<double> times;
    std::vector<double> values;
    // The largest difference from the solution with half as many steps.
    double error_estimate{};
};

// Adams-Bashforth-Moulton predictor-corrector (Diethelm, Ford, Freed), order min(2, 1 + alpha)
// where D^alpha y is smooth. not_converged if error_estimate > tolerance (1 + max |y|), which
// catches an unstable step. domain_error: a bad problem. undefined_value: rhs returned a
// non-finite value. overflow: the solution left the range of double.
[[nodiscard]] auto solve_fractional_ivp(const std::function<double(double, double)>& rhs,
                                        const FractionalIvp& problem)
    -> Result<FractionalSolution>;

// Caputo D^alpha y = lambda y + forcing, y(0) = y0, y'(0) = y1, with 0 < alpha <= 2. y1 must be
// zero for alpha <= 1.
struct LinearFractionalIvp {
    Rational alpha;
    Rational lambda;
    Rational forcing;
    Rational y0;
    Rational y1;
};

// The first `terms` powers of each of the three series of the solution (those of y0, y1 and the
// forcing), 1 <= terms <= 200. overflow if a coefficient does not fit in int64.
[[nodiscard]] auto linear_series(const LinearFractionalIvp& problem, std::size_t terms)
    -> Result<PowerSum>;
// The solution at t >= 0 through the Mittag-Leffler function:
// y0 E_{a,1}(z) + y1 t E_{a,2}(z) + forcing t^a E_{a,a+1}(z), z = lambda t^a.
[[nodiscard]] auto linear_solution(const LinearFractionalIvp& problem, double t) -> Result<double>;

}  // namespace nimblecas
