// Calculations with random variables: expected values, events, conditioning, joint laws, functions
// and combinations of variables, characteristic functions and large deviations.
// @author Olumuyiwa Oluwasanmi
//
// Two levels. Finite variables with rational probabilities are exact (ExactVariable, ExactJoint).
// Everything else works on the numeric distributions of nimblecas.distributions.

export module nimblecas.random_variables;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.bigrational;
export import nimblecas.distributions;

export namespace nimblecas {

// --- Exact finite variables -------------------------------------------------------------------

using RationalMap = std::function<BigRational(const BigRational&)>;
using RationalMap2 = std::function<BigRational(const BigRational&, const BigRational&)>;
using RationalEvent = std::function<bool(const BigRational&)>;
using RationalEvent2 = std::function<bool(const BigRational&, const BigRational&)>;

// Finitely many rational values with rational probabilities. Values are distinct and increasing, and
// every probability is positive.
class ExactVariable {
public:
    // Repeated values are joined and values with probability 0 dropped. domain_error for sizes that
    // differ, a negative probability, or probabilities that do not add to exactly 1.
    [[nodiscard]] static auto make(std::vector<BigRational> values, std::vector<BigRational> probabilities)
        -> Result<ExactVariable>;
    // Every entry equally likely; a value that is repeated counts as often. domain_error for none.
    [[nodiscard]] static auto uniform(std::vector<BigRational> values) -> Result<ExactVariable>;

    [[nodiscard]] auto values() const -> const std::vector<BigRational>&;
    [[nodiscard]] auto probabilities() const -> const std::vector<BigRational>&;

    [[nodiscard]] auto expectation(const RationalMap& g) const -> BigRational;
    [[nodiscard]] auto mean() const -> BigRational;
    [[nodiscard]] auto variance() const -> BigRational;
    [[nodiscard]] auto raw_moment(std::size_t n) const -> BigRational;
    [[nodiscard]] auto central_moment(std::size_t n) const -> BigRational;
    [[nodiscard]] auto probability(const RationalEvent& event) const -> BigRational;
    [[nodiscard]] auto cdf(const BigRational& x) const -> BigRational;
    // The variable given the event; domain_error if the event has probability 0.
    [[nodiscard]] auto given(const RationalEvent& event) const -> Result<ExactVariable>;
    // The variable g(X).
    [[nodiscard]] auto image(const RationalMap& g) const -> ExactVariable;
    // The same with doubles, for tails, quantiles and variates.
    [[nodiscard]] auto to_distribution() const -> Result<Distribution>;

private:
    friend class ExactJoint;
    ExactVariable() = default;
    [[nodiscard]] static auto joined(std::map<BigRational, BigRational> table) -> ExactVariable;
    std::vector<BigRational> values_;
    std::vector<BigRational> probabilities_;
};

// g(X, Y) for independent X and Y.
[[nodiscard]] auto combine_independent(const ExactVariable& x, const ExactVariable& y, const RationalMap2& g)
    -> ExactVariable;
// The sum of `count` independent copies. domain_error for 0 copies, not_implemented above 10000.
[[nodiscard]] auto sum_of_copies(const ExactVariable& x, std::size_t count) -> Result<ExactVariable>;

// Two variables with a finite table of joint probabilities.
class ExactJoint {
public:
    // table[i][j] = P(X = xs[i], Y = ys[j]). domain_error for a shape that does not fit, a repeated
    // value, a negative entry, or entries that do not add to exactly 1.
    [[nodiscard]] static auto make(std::vector<BigRational> xs, std::vector<BigRational> ys,
                                   std::vector<std::vector<BigRational>> table) -> Result<ExactJoint>;
    [[nodiscard]] static auto independent(const ExactVariable& x, const ExactVariable& y) -> ExactJoint;

    [[nodiscard]] auto marginal_x() const -> ExactVariable;
    [[nodiscard]] auto marginal_y() const -> ExactVariable;
    // Y given X = x, and X given Y = y; domain_error if the condition has probability 0.
    [[nodiscard]] auto y_given_x(const BigRational& x) const -> Result<ExactVariable>;
    [[nodiscard]] auto x_given_y(const BigRational& y) const -> Result<ExactVariable>;
    [[nodiscard]] auto expectation(const RationalMap2& g) const -> BigRational;
    [[nodiscard]] auto probability(const RationalEvent2& event) const -> BigRational;
    [[nodiscard]] auto image(const RationalMap2& g) const -> ExactVariable;

    [[nodiscard]] auto covariance() const -> BigRational;
    // The square of the correlation is rational. domain_error if a variance is 0.
    [[nodiscard]] auto squared_correlation() const -> Result<BigRational>;
    [[nodiscard]] auto correlation() const -> Result<double>;
    [[nodiscard]] auto is_independent() const -> bool;
    // In nats; 0 exactly when the variables are independent.
    [[nodiscard]] auto mutual_information() const -> double;

    // The two parts of Var(Y): Var(E[Y | X]) and E[Var(Y | X)].
    [[nodiscard]] auto explained_variance_y() const -> BigRational;
    [[nodiscard]] auto residual_variance_y() const -> BigRational;

private:
    ExactJoint() = default;
    [[nodiscard]] auto rows() const;  // each x with its row of the table
    std::vector<BigRational> xs_;
    std::vector<BigRational> ys_;
    std::vector<std::vector<BigRational>> table_;
};

// --- Expected values of polynomials with symbolic parameters ----------------------------------

// The families of nimblecas.probdist, with the parameters in the order used there. The moments of the
// last three exist only for large enough parameters, as noted there.
enum class MomentFamily {
    bernoulli, binomial, poisson, geometric, exponential, normal, gamma, discrete_uniform, negative_binomial,
    hypergeometric, continuous_uniform, chi_squared, beta, weibull, lognormal, student_t, pareto
};
// E[X^n] as an expression in the parameters. domain_error for a wrong number of parameters,
// not_implemented for n above 20.
[[nodiscard]] auto symbolic_moment(MomentFamily family, std::span<const Expr> parameters, std::size_t n)
    -> Result<Expr>;
// E[p(X)] for a polynomial p in `variable` whose coefficients are any expressions without it.
// domain_error if p is not such a polynomial.
[[nodiscard]] auto symbolic_expectation(const Expr& polynomial, const Expr& variable, MomentFamily family,
                                        std::span<const Expr> parameters) -> Result<Expr>;

// --- Events and conditioning ------------------------------------------------------------------

// The closed interval [lower, upper]; the ends may be infinite.
struct ProbabilityInterval {
    double lower;
    double upper;
};
// An event is a union of intervals, which may overlap. domain_error for a NaN or lower > upper.
[[nodiscard]] auto event_probability(const Distribution& x, std::span<const ProbabilityInterval> event)
    -> Result<double>;
// P(event | condition); domain_error if the condition has probability 0. A condition with a probability below the
// smallest double works too, as long as the distribution knows the logarithm of it.
[[nodiscard]] auto conditional_probability(const Distribution& x, std::span<const ProbabilityInterval> event,
                                           std::span<const ProbabilityInterval> condition) -> Result<double>;
// E[g(X) | condition].
[[nodiscard]] auto conditional_expectation(const Distribution& x, const RealFunction& g,
                                           std::span<const ProbabilityInterval> condition) -> Result<double>;

struct MeanAndVariance {
    double mean;
    double variance;
};
// The mean and variance of X from those of X given Y = y, by the laws of total expectation and variance.
[[nodiscard]] auto total_mean_and_variance(const Distribution& y, const RealFunction& conditional_mean,
                                           const RealFunction& conditional_variance) -> Result<MeanAndVariance>;

// --- A joint density --------------------------------------------------------------------------

struct DensityRange {
    double lower;  // may be infinite, like upper
    double upper;
    // Points where the density is not smooth, or near a peak that is far from the finite limit or
    // from 0. The quadrature does not find such a peak by itself.
    std::vector<double> breakpoints = {};
};

// Two continuous variables with a joint density on a rectangle, by repeated adaptive quadrature.
// Errors of every member: domain_error for a density value that is not finite, and not_converged. An
// expected value is accurate to about 1e-10 sqrt(E[g^2]), and a density, a probability or a value
// under a condition to about a relative 1e-10, however improbable the condition is.
class JointDensity {
public:
    // domain_error for a bad range, or if the density does not integrate to 1 within 1e-8.
    [[nodiscard]] static auto make(std::function<double(double, double)> density, DensityRange x, DensityRange y)
        -> Result<JointDensity>;
    [[nodiscard]] auto expectation(const std::function<double(double, double)>& g) const -> Result<double>;
    // P(X in x, Y in y).
    [[nodiscard]] auto probability(ProbabilityInterval x, ProbabilityInterval y) const -> Result<double>;
    [[nodiscard]] auto marginal_x(double x) const -> Result<double>;
    [[nodiscard]] auto marginal_y(double y) const -> Result<double>;
    // The density of Y at y given X = x, and E[g(Y) | X = x]. domain_error if X has density 0 at x.
    [[nodiscard]] auto conditional_y(double y, double x) const -> Result<double>;
    [[nodiscard]] auto conditional_expectation_y(const RealFunction& g, double x) const -> Result<double>;
    [[nodiscard]] auto covariance() const -> Result<double>;
    [[nodiscard]] auto correlation() const -> Result<double>;
    [[nodiscard]] auto mutual_information() const -> Result<double>;  // in nats

private:
    JointDensity() = default;
    struct Centre {
        double mean;       // accurate relative to the deviation
        double deviation;  // to 2 digits
    };
    [[nodiscard]] auto centre(const std::function<double(double, double)>& g) const -> Result<Centre>;
    // The square root of E[g^2] to 3 digits, or 1 if there is none; and E[g] to an absolute 1e-11 size.
    [[nodiscard]] auto size_of(const std::function<double(double, double)>& g) const -> double;
    [[nodiscard]] auto scaled_expectation(const std::function<double(double, double)>& g, double size) const
        -> Result<double>;
    std::function<double(double, double)> density_;
    DensityRange x_;
    DensityRange y_;
    double peak_{};  // about the largest value of marginal_x
};

// --- Functions and combinations of variables --------------------------------------------------

// A strictly monotone function on the support of a variable, with its inverse and the derivative of
// the inverse. The caller answers for the three to belong together.
struct MonotoneMap {
    RealFunction forward;
    RealFunction inverse;
    RealFunction inverse_derivative;
};
// The law of Y = forward(X) for a continuous X; not_implemented for a discrete one. A value of the
// inverse that is NaN is domain_error.
[[nodiscard]] auto image_density(const Distribution& x, const MonotoneMap& map, double y) -> Result<double>;
[[nodiscard]] auto image_cdf(const Distribution& x, const MonotoneMap& map, double y) -> Result<double>;
[[nodiscard]] auto image_quantile(const Distribution& x, const MonotoneMap& map, double p) -> Result<double>;

enum class Combination { sum, difference, product, ratio, maximum, minimum };

// The distribution of X op Y for independent X and Y, where a family closes: for example a sum of
// gamma variables of one scale, or a ratio of centred normal ones. not_implemented otherwise.
[[nodiscard]] auto closed_combination(Combination op, const Distribution& x, const Distribution& y)
    -> Result<Distribution>;
// The CDF, survival function and density of X op Y for independent X and Y, by quadrature or
// summation over one of them. For two discrete variables the density is the probability of z; it is
// not_implemented for a product or ratio with an atom at 0 times a continuous variable, and for a sum
// where both densities have a pole. A ratio by a variable with an atom at 0 is domain_error.
// The error is about 1e-10 relative to 1 for the CDF, and to the largest value for the density.
[[nodiscard]] auto combination_cdf(Combination op, const Distribution& x, const Distribution& y, double z)
    -> Result<double>;
[[nodiscard]] auto combination_survival(Combination op, const Distribution& x, const Distribution& y, double z)
    -> Result<double>;
[[nodiscard]] auto combination_density(Combination op, const Distribution& x, const Distribution& y, double z)
    -> Result<double>;

// --- Characteristic functions -----------------------------------------------------------------

using CharacteristicFunction = std::function<std::complex<double>(double)>;

// E[exp(i t X)], in closed form for the families that have an elementary one, else by quadrature,
// which is not_converged where the oscillation is too fast.
[[nodiscard]] auto characteristic_value(const Distribution& x, double t) -> Result<std::complex<double>>;
// The density and the CDF at x of the continuous variable with this characteristic function (Fourier
// inversion, and the formula of Gil-Pelaez). It must fall below 1e-17 in size before |t| = 1e9; a
// slower decay is not_converged. The error is about 1e-11 absolute, for the density in units of its peak.
[[nodiscard]] auto density_from_characteristic(const CharacteristicFunction& phi, double x) -> Result<double>;
[[nodiscard]] auto cdf_from_characteristic(const CharacteristicFunction& phi, double x) -> Result<double>;
// P(X = k) for a variable on the integers.
[[nodiscard]] auto mass_from_characteristic(const CharacteristicFunction& phi, std::int64_t k) -> Result<double>;

// --- Limit theorems ---------------------------------------------------------------------------

struct BoundedApproximation {
    double value;
    double error_bound;  // |value - truth| is at most this
};
// P(S <= s) for the sum S of `count` independent copies of X, by the central limit theorem, with the
// Berry-Esseen bound for the constant 0.4748 (I. Shevtsova, 2011). undefined_value if the third
// absolute moment is infinite or the variance 0.
[[nodiscard]] auto central_limit_cdf(const Distribution& x, std::int64_t count, double s)
    -> Result<BoundedApproximation>;

// log E[exp(theta X)], in closed form or by quadrature for a bounded variable. undefined_value where
// it is infinite; not_implemented for an unbounded family without a closed form here.
[[nodiscard]] auto cumulant_generating(const Distribution& x, double theta) -> Result<double>;
// The rate function sup over theta of theta a - log E[exp(theta X)]: P(mean of n copies >= a) is about
// exp(-n rate) for a above the mean. The error is about 1e-12 absolute. undefined_value where the rate
// is infinite, as outside the support.
[[nodiscard]] auto cramer_rate(const Distribution& x, double a) -> Result<double>;
// exp(-count rate(a)), a bound for P(mean >= a) if a is above the mean, else for P(mean <= a).
[[nodiscard]] auto chernoff_mean_bound(const Distribution& x, std::int64_t count, double a) -> Result<double>;

}  // namespace nimblecas
