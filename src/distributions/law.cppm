// Internal partition of nimblecas.distributions: the interface of a family, and shared numerics.
// @author Olumuyiwa Oluwasanmi
//
// Nothing here is exported.

module nimblecas.distributions:law;

import std;
import nimblecas.core;
import nimblecas.rng;

namespace nimblecas {

inline constexpr double kInf = std::numeric_limits<double>::infinity();
inline constexpr double kLogRoot2Pi = 0.918938533204672741780329736406;

// P(X <= x) and P(X > x) with their logarithms. Each family knows one of the four numbers best; the
// makers derive the others from it without losing the small tail.
struct Tails {
    double lower{};
    double upper{};
    double log_lower{};
    double log_upper{};
};
[[nodiscard]] auto from_log_lower(double log_p) -> Tails;
[[nodiscard]] auto from_log_upper(double log_q) -> Tails;
[[nodiscard]] auto from_lower(double p) -> Tails;
[[nodiscard]] auto from_upper(double q) -> Tails;
// P(X > x) = exp(-h). The logarithm serves where h is tiny; for a large h it has too few digits.
[[nodiscard]] auto from_hazard(double h, double log_h) -> Tails;
[[nodiscard]] auto from_log_hazard(double log_h) -> Tails;
[[nodiscard]] auto swapped(const Tails& t) -> Tails;

[[nodiscard]] auto log1m_exp(double u) -> double;               // log(1 - e^u), u <= 0
[[nodiscard]] auto log_add(double u, double v) -> double;       // log(e^u + e^v)
[[nodiscard]] auto log_subtract(double u, double v) -> double;  // log(e^u - e^v), u >= v

// A compensated sum (Neumaier).
class Accumulator {
public:
    auto add(double v) -> void;
    [[nodiscard]] auto total() const -> double { return sum_ + rest_; }

private:
    double sum_{};
    double rest_{};
};

// --- Special functions on the logarithmic scale ---

[[nodiscard]] auto log_beta(double a, double b) -> double;
[[nodiscard]] auto log_gamma_ratio(double a, double n) -> double;  // log(gamma(a + n) / gamma(a))
// log of x^a e^-x / gamma(a + 1) and of x^a y^b gamma(a+b+1) / (gamma(a+1) gamma(b+1)), x + y = 1,
// without the cancellation of the plain formulas for large arguments (C. Loader's method).
[[nodiscard]] auto log_poisson_term(double a, double x, double log_x) -> double;
struct UnitPoint {  // a point of (0, 1) known from both ends
    double x;
    double y;
    double log_x;
    double log_y;
};
[[nodiscard]] auto log_binomial_term(double a, double b, const UnitPoint& at) -> double;
// The regularized incomplete gamma function P(a, x), Q(a, x), x > 0.
[[nodiscard]] auto gamma_tails(double a, double x, double log_x) -> Result<Tails>;
// The regularized incomplete beta function I_x(a, b); b = 0 is allowed in beta_fraction only.
[[nodiscard]] auto beta_tails(double a, double b, const UnitPoint& at) -> Result<Tails>;
// F in B_x(a, b) = x^a y^b F / a.
[[nodiscard]] auto beta_fraction(double a, double b, double x) -> Result<double>;
[[nodiscard]] auto normal_tails(double z) -> Tails;
[[nodiscard]] auto log_normal_tail(double z) -> double;  // log P(Z > z)

// log of the sum of exp(f(j)) over the integers in [lo, hi], and of the integral of exp(f(u)) over the
// real line, for a function that rises and then falls, with a maximum near `guess`.
using LogTerm = std::function<double(double)>;
[[nodiscard]] auto log_peak_sum(const LogTerm& f, double lo, double hi, double guess) -> Result<double>;
[[nodiscard]] auto log_peak_integral(const LogTerm& f, double guess) -> Result<double>;

// Halfway between two doubles, counted in doubles.
[[nodiscard]] auto middle(double a, double b) -> double;

// A zero of f, which has different signs at lo and hi (Chandrupatla's method), as close as doubles allow.
// It returns the end of the final bracket that has the sign of f(hi).
[[nodiscard]] auto bracketed_root(const std::function<Result<double>(double)>& f, double lo, double hi)
    -> Result<double>;

// --- A family ---

struct Range {
    double lower;
    double upper;
};

// What a quantile is asked for: the least x with P(X <= x) >= p, or with P(X > x) <= p for the upper
// side. The strict form asks for > and <, which a reflected discrete distribution needs.
struct Level {
    double p;
    bool upper = false;
    bool strict = false;

    [[nodiscard]] auto log_lower() const -> double { return upper ? std::log1p(-p) : std::log(p); }
    [[nodiscard]] auto log_upper() const -> double { return upper ? std::log(p) : std::log1p(-p); }
};

using Moment = std::optional<Result<double>>;  // empty: the family has no closed form for it

class Law {
public:
    Law() = default;
    Law(const Law&) = delete;
    auto operator=(const Law&) -> Law& = delete;
    virtual ~Law() = default;

    [[nodiscard]] virtual auto describe() const -> std::string = 0;
    [[nodiscard]] virtual auto parameters() const -> std::vector<double> { return {}; }
    [[nodiscard]] virtual auto range() const -> Range = 0;
    [[nodiscard]] virtual auto discrete() const -> bool { return false; }
    // Discrete with all its points integers.
    [[nodiscard]] virtual auto lattice() const -> bool { return false; }

    // Called through log_density_at and tails_at below, for x inside the range, and at an integer if
    // the law is a lattice. -infinity where the density is 0, infinity at a pole.
    [[nodiscard]] virtual auto log_density(double x) const -> Result<double> = 0;
    // Strictly below the upper end of the range.
    [[nodiscard]] virtual auto tails(double x) const -> Result<Tails> = 0;
    // P(X < x) and P(X >= x).
    [[nodiscard]] virtual auto left_tails(double x) const -> Result<Tails>;

    // 0 < level.p < 1. Empty: solve with the tails.
    [[nodiscard]] virtual auto closed_quantile(const Level&) const -> std::optional<Result<double>> {
        return std::nullopt;
    }
    // Moments of order n < moment_limit() exist.
    [[nodiscard]] virtual auto moment_limit() const -> double { return kInf; }
    [[nodiscard]] virtual auto cumulant(std::size_t) const -> Moment { return std::nullopt; }
    [[nodiscard]] virtual auto raw(std::size_t) const -> Moment { return std::nullopt; }
    [[nodiscard]] virtual auto central(std::size_t) const -> Moment { return std::nullopt; }
    [[nodiscard]] virtual auto center() const -> std::optional<double> { return std::nullopt; }  // of symmetry
    [[nodiscard]] virtual auto mode() const -> Result<double> = 0;
    // Whether the density falls on both sides of the mode, which makes a truncated mode easy.
    [[nodiscard]] virtual auto one_peak() const -> bool { return true; }
    [[nodiscard]] virtual auto closed_entropy() const -> std::optional<double> { return std::nullopt; }
    // Whether a quantile costs far more than a density, and the density has no pole. Then an expected
    // value is an integral over x and not over probabilities.
    [[nodiscard]] virtual auto costly_tails() const -> bool { return false; }
    // Probabilities at which the quantile function is not smooth, besides 1/2.
    [[nodiscard]] virtual auto kinks() const -> std::vector<double> { return {}; }
    [[nodiscard]] virtual auto expectation(const std::function<double(double)>& g) const -> Result<double>;
    [[nodiscard]] virtual auto draw(Rng& rng) const -> Result<double>;
    // The moment about `center`, by `expectation`. Asked for again, it is remembered: the variance, the
    // skewness and the kurtosis all need the same ones.
    [[nodiscard]] auto integrated_moment(std::size_t n, double center) const -> Result<double>;
    // The law whose image a X + b this one is, `mirrored` if a < 0. Its skewness and kurtosis are the same
    // up to a sign, and its moments are in the range of a double at any scale of this one.
    struct Standard {
        std::shared_ptr<const Law> law;
        bool mirrored;
    };
    [[nodiscard]] virtual auto standard() const -> std::optional<Standard> { return std::nullopt; }
    // The law of a X + b where the structure allows more than the general affine law.
    [[nodiscard]] virtual auto affine(double, double) const -> std::optional<Result<std::shared_ptr<const Law>>> {
        return std::nullopt;
    }
    [[nodiscard]] virtual auto truncated(double, double) const
        -> std::optional<Result<std::shared_ptr<const Law>>> {
        return std::nullopt;
    }
    // Order statistic k of n.
    [[nodiscard]] virtual auto ordered(double, double) const
        -> std::optional<Result<std::shared_ptr<const Law>>> {
        return std::nullopt;
    }

private:
    mutable std::mutex memory_lock_;
    mutable std::map<std::pair<std::size_t, double>, Result<double>> memory_;
};
using LawPtr = std::shared_ptr<const Law>;

// The same questions for any x, infinite ones included.
[[nodiscard]] auto log_density_at(const Law& law, double x) -> Result<double>;
[[nodiscard]] auto tails_at(const Law& law, double x) -> Result<Tails>;
[[nodiscard]] auto left_tails_at(const Law& law, double x) -> Result<Tails>;
[[nodiscard]] auto quantile_at(const Law& law, const Level& level) -> Result<double>;  // 0 < p < 1
[[nodiscard]] auto raw_moment_of(const Law& law, std::size_t n) -> Result<double>;
[[nodiscard]] auto central_moment_of(const Law& law, std::size_t n) -> Result<double>;
[[nodiscard]] auto skewness_of(const Law& law) -> Result<double>;
[[nodiscard]] auto excess_kurtosis_of(const Law& law) -> Result<double>;
// The integral of g(quantile(p)) over (from, to), within [0, 1/2], of the lower or the upper probabilities.
[[nodiscard]] auto partial_expectation(const Law& law, const std::function<double(double)>& g, bool upper,
                                       double from, double to) -> Result<double>;
// E[g(X)] of a continuous law as an integral over x.
[[nodiscard]] auto density_expectation(const Law& law, const std::function<double(double)>& g) -> Result<double>;
[[nodiscard]] auto entropy_of(const Law& law) -> Result<double>;
// log P(lower <= X <= upper), -infinity if it is 0.
[[nodiscard]] auto log_interval(const Law& law, double lower, double upper) -> Result<double>;

// Whether a point with these tails satisfies a discrete quantile request, with a tolerance for the
// rounding of the tails.
[[nodiscard]] auto reached(const Tails& t, const Level& level) -> bool;
// The sum of `terms`, or nothing if rounding may have spoilt it: `size` is a lower bound for the
// absolute moment that the error is measured against.
[[nodiscard]] auto well_conditioned(std::span<const double> terms, double size) -> std::optional<double>;
// `candidate`, or its left neighbour if that is as probable.
[[nodiscard]] auto least_mode(const Law& law, double candidate) -> double;

// The law of location + scale * X (scale may be negative), under a name of its own.
[[nodiscard]] auto located(std::string text, std::vector<double> parameters, LawPtr base, double location,
                           double scale) -> LawPtr;

// --- Variates ---

[[nodiscard]] auto draw_level(Rng& rng) -> Level;  // one of 2^53 levels, symmetric around 1/2
[[nodiscard]] auto draw_normal(Rng& rng) -> double;
[[nodiscard]] auto draw_log_gamma(Rng& rng, double a) -> double;  // the logarithm of a gamma(a, 1) variate

// A family with a name and parameters.
class NamedLaw : public Law {
public:
    NamedLaw(std::string_view name, std::vector<double> parameters)
        : name_(name), parameters_(std::move(parameters)) {}
    [[nodiscard]] auto describe() const -> std::string override;
    [[nodiscard]] auto parameters() const -> std::vector<double> override { return parameters_; }

private:
    std::string name_;
    std::vector<double> parameters_;
};
[[nodiscard]] auto beta_law(double a, double b) -> LawPtr;
[[nodiscard]] auto poisson_law(double mean) -> LawPtr;
[[nodiscard]] auto noncentral_chi_squared_tails(double degrees, double noncentrality, double x) -> Result<Tails>;
// Central moments 2, 3 and 4 from the usual shape numbers.
[[nodiscard]] auto from_shape_numbers(std::size_t n, double variance, double skewness, double excess) -> Moment;

// --- Parameters ---

inline constexpr double kMinShape = 1e-3;
inline constexpr double kMaxShape = 1e9;
[[nodiscard]] auto finite_value(double v) -> Result<double>;
[[nodiscard]] auto positive(double v) -> Result<double>;
[[nodiscard]] auto shape(double v, double lowest = kMinShape, double highest = kMaxShape) -> Result<double>;
[[nodiscard]] auto finite_result(double v) -> Result<double>;  // overflow unless finite
[[nodiscard]] auto call_text(std::string_view name, std::span<const double> parameters) -> std::string;

}  // namespace nimblecas
