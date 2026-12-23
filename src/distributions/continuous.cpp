// The continuous families, each in its standard position: factories add location and scale.
// @author Olumuyiwa Oluwasanmi

module nimblecas.distributions;

import std;
import nimblecas.core;
import nimblecas.quadrature;
import nimblecas.special;
import nimblecas.rng;
import :law;

namespace nimblecas {

namespace {

using std::numbers::egamma;
using std::numbers::ln2;
using std::numbers::pi;


auto undefined() -> Result<double> { return make_error<double>(MathError::undefined_value); }
auto order(std::size_t n) -> double { return static_cast<double>(n); }
auto factorial(std::size_t n) -> double { return std::tgamma(order(n) + 1.0); }
auto psi(double x) -> double { return digamma(x).value_or(std::numeric_limits<double>::quiet_NaN()); }
// log x - psi(x), which the closed entropies need for large x without the cancellation.
auto log_minus_psi(double x) -> double {
    if (x < 15.0) {
        return std::log(x) - psi(x);
    }
    const double r = 1.0 / (x * x);
    return 0.5 / x + r * (1.0 / 12.0 - r * (1.0 / 120.0 - r * (1.0 / 252.0 - r * (1.0 / 240.0 - r / 132.0))));
}
// An entropy computed with a function that may have failed is left to the quadrature.
auto if_finite(double v) -> std::optional<double> { return std::isfinite(v) ? std::optional{v} : std::nullopt; }

// log density at an end where it behaves like c x^(a - 1).
auto at_power_end(double a, double log_c) -> double { return a < 1.0 ? kInf : (a == 1.0 ? log_c : -kInf); }

auto unit_point(double x) -> UnitPoint { return {x, 1.0 - x, std::log(x), std::log1p(-x)}; }
// r / (1 + r) from log r.
auto odds_point(double log_r) -> UnitPoint {
    const double up = -std::log1p(std::exp(-log_r));
    const double down = -std::log1p(std::exp(log_r));
    const double log_x = log_r < 0.0 ? log_r + down : up;
    const double log_y = log_r < 0.0 ? down : up - log_r;
    return {std::exp(log_x), std::exp(log_y), log_x, log_y};
}

// The standard normal quantile, by the smaller tail; empty where the closed form underflows.
auto normal_at(const Level& level) -> std::optional<Result<double>> {
    const bool upper = level.upper || level.p > 0.5;
    const double tail = level.upper || level.p <= 0.5 ? level.p : 1.0 - level.p;
    if (tail < 1e-290) {
        return std::nullopt;
    }
    return normal_quantile(tail).transform([=](double z) { return upper ? -z : z; });
}

class NormalLaw final : public NamedLaw {
public:
    using NamedLaw::NamedLaw;
    [[nodiscard]] auto range() const -> Range override { return {-kInf, kInf}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override { return -0.5 * x * x - kLogRoot2Pi; }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override { return normal_tails(x); }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        return normal_at(level);
    }
    [[nodiscard]] auto cumulant(std::size_t n) const -> Moment override { return n == 2 ? 1.0 : 0.0; }
    [[nodiscard]] auto center() const -> std::optional<double> override { return 0.0; }
    [[nodiscard]] auto mode() const -> Result<double> override { return 0.0; }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override { return kLogRoot2Pi + 0.5; }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override { return draw_normal(rng); }
};

class LognormalLaw final : public NamedLaw {
public:
    LognormalLaw(double m, double s) : NamedLaw("lognormal", {m, s}), m_(m), s_(s) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        const double z = (std::log(x) - m_) / s_;
        return x == 0.0 ? -kInf : -0.5 * z * z - kLogRoot2Pi - std::log(s_) - std::log(x);
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        return normal_tails((std::log(x) - m_) / s_);
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        return normal_at(level).transform([this](const Result<double>& z) {
            return z.transform([this](double v) { return std::exp(m_ + s_ * v); });
        });
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        return finite_result(std::exp(order(n) * m_ + 0.5 * order(n * n) * s_ * s_));
    }
    [[nodiscard]] auto central(std::size_t n) const -> Moment override {
        const double w = std::exp(s_ * s_);
        const double v = std::expm1(s_ * s_);
        // The excess w^4 + 2 w^3 + 3 w^2 - 6, written with w - 1.
        const double excess = v * (16.0 + v * (15.0 + v * (6.0 + v)));
        return n > 4 ? std::nullopt
                     : from_shape_numbers(n, v * w * std::exp(2.0 * m_), (w + 2.0) * std::sqrt(v), excess);
    }
    [[nodiscard]] auto mode() const -> Result<double> override { return std::exp(m_ - s_ * s_); }
    [[nodiscard]] auto standard() const -> std::optional<Standard> override {
        return m_ == 0.0 ? std::nullopt : std::optional{Standard{std::make_shared<LognormalLaw>(0.0, s_), false}};
    }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        return m_ + 0.5 + kLogRoot2Pi + std::log(s_);
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override {
        return std::exp(m_ + s_ * draw_normal(rng));
    }

private:
    double m_;
    double s_;
};

class UniformLaw final : public NamedLaw {
public:
    using NamedLaw::NamedLaw;
    [[nodiscard]] auto range() const -> Range override { return {0.0, 1.0}; }
    [[nodiscard]] auto log_density(double) const -> Result<double> override { return 0.0; }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override { return from_lower(x); }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        return level.upper ? 1.0 - level.p : level.p;
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override { return 1.0 / (order(n) + 1.0); }
    [[nodiscard]] auto central(std::size_t n) const -> Moment override {
        return std::pow(0.5, order(n)) / (order(n) + 1.0);
    }
    [[nodiscard]] auto center() const -> std::optional<double> override { return 0.5; }
    [[nodiscard]] auto mode() const -> Result<double> override { return undefined(); }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override { return 0.0; }
    [[nodiscard]] auto ordered(double k, double n) const -> std::optional<Result<LawPtr>> override {
        return beta_law(k, n - k + 1.0);
    }
};

class ExponentialLaw final : public NamedLaw {
public:
    using NamedLaw::NamedLaw;
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override { return -x; }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override { return from_hazard(x, std::log(x)); }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        return -level.log_upper();
    }
    [[nodiscard]] auto cumulant(std::size_t n) const -> Moment override { return factorial(n - 1); }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override { return factorial(n); }
    [[nodiscard]] auto mode() const -> Result<double> override { return 0.0; }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override { return 1.0; }
};

class GammaLaw final : public NamedLaw {
public:
    explicit GammaLaw(double a) : NamedLaw("gamma", {a, 1.0}), a_(a) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        const double log_x = std::log(x);
        return x == 0.0 ? at_power_end(a_, 0.0) : log_poisson_term(a_, x, log_x) + std::log(a_) - log_x;
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override { return gamma_tails(a_, x, std::log(x)); }
    [[nodiscard]] auto cumulant(std::size_t n) const -> Moment override {
        return finite_result(a_ * factorial(n - 1));
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        return finite_result(std::exp(log_gamma_ratio(a_, order(n))));
    }
    [[nodiscard]] auto mode() const -> Result<double> override { return std::max(a_ - 1.0, 0.0); }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        return if_finite(0.5 * std::log(a_) + kLogRoot2Pi + log_gamma_correction(a_) + (a_ - 1.0) * log_minus_psi(a_));
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override { return std::exp(draw_log_gamma(rng, a_)); }

private:
    double a_;
};

class InverseGammaLaw final : public NamedLaw {
public:
    explicit InverseGammaLaw(double a) : NamedLaw("inverse_gamma", {a, 1.0}), a_(a) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        const double log_x = std::log(x);
        return x < kTiny ? -kInf : log_poisson_term(a_, 1.0 / x, -log_x) + std::log(a_) - log_x;
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        return x < kTiny ? from_lower(0.0) : gamma_tails(a_, 1.0 / x, -std::log(x)).transform(swapped);
    }
    [[nodiscard]] auto moment_limit() const -> double override { return a_; }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        double product = 1.0;
        for (std::size_t i = 1; i <= n; ++i) {
            product /= a_ - order(i);
        }
        return finite_result(product);
    }
    [[nodiscard]] auto central(std::size_t n) const -> Moment override {
        return from_shape_numbers(n, 1.0 / ((a_ - 1.0) * (a_ - 1.0) * (a_ - 2.0)),
                                  4.0 * std::sqrt(a_ - 2.0) / (a_ - 3.0),
                                  6.0 * (5.0 * a_ - 11.0) / ((a_ - 3.0) * (a_ - 4.0)));
    }
    [[nodiscard]] auto mode() const -> Result<double> override { return 1.0 / (a_ + 1.0); }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        return if_finite(-1.5 * std::log(a_) + kLogRoot2Pi + log_gamma_correction(a_) + (a_ + 1.0) * log_minus_psi(a_));
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override { return std::exp(-draw_log_gamma(rng, a_)); }

private:
    static constexpr double kTiny = 1e-300;  // below it 1 / x overflows, and exp(-1 / x) is 0
    double a_;
};

class BetaLaw final : public NamedLaw {
public:
    BetaLaw(double a, double b) : NamedLaw("beta", {a, b}), a_(a), b_(b) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, 1.0}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        if (x == 0.0 || x == 1.0) {
            return x == 0.0 ? at_power_end(a_, std::log(b_)) : at_power_end(b_, std::log(a_));
        }
        const UnitPoint at = unit_point(x);
        return log_binomial_term(a_, b_, at) - std::log(1.0 / a_ + 1.0 / b_) - at.log_x - at.log_y;
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override { return beta_tails(a_, b_, unit_point(x)); }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        double product = 1.0;
        for (std::size_t i = 0; i < n; ++i) {
            product *= (a_ + order(i)) / (a_ + b_ + order(i));
        }
        return product;
    }
    [[nodiscard]] auto central(std::size_t n) const -> Moment override {
        const double s = a_ + b_;
        const double ab = a_ * b_;
        return from_shape_numbers(n, a_ / s * (b_ / s) / (s + 1.0),
                                  2.0 * (b_ - a_) * std::sqrt(s + 1.0) / ((s + 2.0) * std::sqrt(ab)),
                                  6.0 * ((a_ - b_) * (a_ - b_) * (s + 1.0) - ab * (s + 2.0)) /
                                      (ab * (s + 2.0) * (s + 3.0)));
    }
    [[nodiscard]] auto center() const -> std::optional<double> override {
        return a_ == b_ ? std::optional{0.5} : std::nullopt;
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        if (a_ > 1.0 && b_ > 1.0) {
            return (a_ - 1.0) / (a_ + b_ - 2.0);
        }
        if ((a_ < 1.0 && b_ < 1.0) || a_ == b_) {
            return undefined();
        }
        return a_ < b_ ? 0.0 : 1.0;
    }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        const double s = a_ + b_;
        return if_finite(0.5 * (std::log(a_ / s) + std::log(b_ / s) - std::log(s)) + kLogRoot2Pi +
                         log_gamma_correction(a_) + log_gamma_correction(b_) - log_gamma_correction(s) +
                         (a_ - 1.0) * log_minus_psi(a_) + (b_ - 1.0) * log_minus_psi(b_) - (s - 2.0) * log_minus_psi(s));
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override {
        const double x = draw_log_gamma(rng, a_);
        const double y = draw_log_gamma(rng, b_);
        return 1.0 / (1.0 + std::exp(y - x));
    }

private:
    double a_;
    double b_;
};

class NoncentralChiSquaredLaw final : public NamedLaw {
public:
    NoncentralChiSquaredLaw(double k, double l) : NamedLaw("noncentral_chi_squared", {k, l}), k_(k), l_(l) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto costly_tails() const -> bool override { return k_ >= 2.0; }  // a pole below 2
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        return x == 0.0 ? at_power_end(0.5 * k_, -0.5 * l_ - ln2) : with_degrees(k_, x);
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        return noncentral_chi_squared_tails(k_, l_, x);
    }
    [[nodiscard]] auto one_peak() const -> bool override { return k_ >= 2.0; }  // else a pole at 0 too
    [[nodiscard]] auto cumulant(std::size_t n) const -> Moment override {
        return finite_result(std::pow(2.0, order(n) - 1.0) * factorial(n - 1) * (k_ + order(n) * l_));
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        if (k_ < 2.0 || (k_ == 2.0 && l_ <= 2.0)) {
            return 0.0;
        }
        // The derivative of the density is half the difference to the density with k - 2 degrees.
        return bracketed_root(
            [this](double x) {
                return with_degrees(k_, x).and_then([&](double here) {
                    return with_degrees(k_ - 2.0, x).transform([=](double less) { return here - less; });
                });
            },
            0.0, k_ + l_);
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override {
        return poisson_law(0.5 * l_)->draw(rng).transform([&](double j) {
            return 2.0 * std::exp(draw_log_gamma(rng, 0.5 * k_ + j));
        });
    }

    // The log density for k degrees and this noncentrality. For k = 0 it is the part without the atom at 0.
    [[nodiscard]] auto with_degrees(double k, double x) const -> Result<double> {
        const double h = 0.5 * l_;
        const double log_h = std::log(h);
        const double y = 0.5 * x;
        const double log_y = std::log(y);
        const auto term = [&](double j) {
            const double a = 0.5 * k + j;
            return log_poisson_term(j, h, log_h) + log_poisson_term(a, y, log_y) + std::log(a);
        };
        const double near = 0.5 * std::sqrt(l_ * x);
        return log_peak_sum(term, k == 0.0 ? 1.0 : 0.0, 1e9, near).transform([=](double v) { return v - log_y - ln2; });
    }

private:
    double k_;
    double l_;
};

class ChiLaw final : public NamedLaw {
public:
    explicit ChiLaw(double k) : NamedLaw("chi", {k}), a_(0.5 * k) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        if (x == 0.0) {
            return at_power_end(2.0 * a_, 0.5 * std::log(2.0 / pi));
        }
        return x > kHuge ? -kInf : log_poisson_term(a_, 0.5 * x * x, log_half_square(x)) + std::log(2.0 * a_ / x);
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        return x > kHuge ? from_upper(0.0) : gamma_tails(a_, 0.5 * x * x, log_half_square(x));
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        return finite_result(std::exp(0.5 * order(n) * ln2 + log_gamma_ratio(a_, 0.5 * order(n))));
    }
    [[nodiscard]] auto mode() const -> Result<double> override { return std::sqrt(std::max(2.0 * a_ - 1.0, 0.0)); }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        return if_finite(kLogRoot2Pi - 0.5 * ln2 + log_gamma_correction(a_) + (a_ - 0.5) * log_minus_psi(a_));
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override {
        return std::exp(0.5 * (draw_log_gamma(rng, a_) + ln2));
    }

private:
    static constexpr double kHuge = 1e150;
    [[nodiscard]] static auto log_half_square(double x) -> double { return 2.0 * std::log(x) - ln2; }
    double a_;
};

// The length of a plane normal vector with unit deviations around a point at distance d > 0.
class RiceLaw final : public NamedLaw {
public:
    explicit RiceLaw(double d) : NamedLaw("rice", {d, 1.0}), d_(d), square_(2.0, d * d) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto costly_tails() const -> bool override { return true; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        if (x * x == 0.0 || x > 1e150) {
            return x == 0.0 || x > 1.0 ? -kInf : std::log(x) - 0.5 * d_ * d_;
        }
        return square_.with_degrees(2.0, x * x).transform([x](double v) { return v + std::log(2.0 * x); });
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        if (x * x == 0.0 || x > 1e150) {
            return x > 1.0 ? from_upper(0.0) : from_log_lower(2.0 * std::log(x) - ln2 - 0.5 * d_ * d_);
        }
        return square_.tails(x * x);
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        const double h = 0.5 * d_ * d_;
        const double half = 0.5 * order(n);
        return log_peak_sum(
                   [&](double j) { return log_poisson_term(j, h, std::log(h)) + log_gamma_ratio(1.0 + j, half); },
                   0.0, 1e9, h)
            .and_then([=](double v) { return finite_result(std::exp(v + half * ln2)); });
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        // The derivative of the log density is 1 / x - x + d I1(d x) / I0(d x), and the ratio of the
        // Bessel functions is d / x times that of the densities for 4 and 2 degrees.
        return bracketed_root(
            [this](double x) {
                return square_.with_degrees(4.0, x * x).and_then([&](double four) {
                    return square_.with_degrees(2.0, x * x).transform([&](double two) {
                        return x - (1.0 + d_ * d_ * std::exp(four - two)) / x;
                    });
                });
            },
            0.5, d_ + 2.0);
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override {
        const double x = d_ + draw_normal(rng);
        return std::hypot(x, draw_normal(rng));
    }

private:
    double d_;
    NoncentralChiSquaredLaw square_;
};

class StudentLaw final : public NamedLaw {
public:
    explicit StudentLaw(double v) : NamedLaw("student_t", {v}), v_(v) {}
    [[nodiscard]] auto range() const -> Range override { return {-kInf, kInf}; }
    [[nodiscard]] auto log_density(double t) const -> Result<double> override {
        const double z = std::abs(t) / std::sqrt(v_);
        const double log_square = z < 1e100 ? std::log1p(z * z) : 2.0 * std::log(z);
        return log_gamma_ratio(0.5 * v_, 0.5) - 0.5 * std::log(v_ * pi) - 0.5 * (v_ + 1.0) * log_square;
    }
    [[nodiscard]] auto tails(double t) const -> Result<Tails> override {
        if (t == 0.0) {
            return from_lower(0.5);
        }
        const UnitPoint at = odds_point(std::log(v_) - 2.0 * std::log(std::abs(t)));
        return beta_tails(0.5 * v_, 0.5, at).transform([t](const Tails& both) {
            const Tails one = from_log_upper(both.log_lower - ln2);
            return t > 0.0 ? one : swapped(one);
        });
    }
    [[nodiscard]] auto moment_limit() const -> double override { return v_; }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        double product = n % 2 == 0 ? 1.0 : 0.0;
        for (std::size_t i = 2; i <= n; i += 2) {
            product *= (order(i) - 1.0) * v_ / (v_ - order(i));
        }
        return finite_result(product);
    }
    [[nodiscard]] auto center() const -> std::optional<double> override { return 0.0; }
    [[nodiscard]] auto mode() const -> Result<double> override { return 0.0; }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        const double a = 0.5 * v_;
        const double b = a + 0.5;
        return if_finite(0.5 * std::log1p(0.5 / a) + kLogRoot2Pi + 0.5 + b * (log_minus_psi(a) - log_minus_psi(b)) +
                         log_gamma_correction(a) - log_gamma_correction(b));
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override {
        const double z = draw_normal(rng);
        return z * std::exp(0.5 * (std::log(0.5 * v_) - draw_log_gamma(rng, 0.5 * v_)));
    }

private:
    double v_;
};

class NoncentralTLaw final : public NamedLaw {
public:
    NoncentralTLaw(double v, double d) : NamedLaw("noncentral_t", {v, d}), a_(0.5 * v), d_(d) {}
    [[nodiscard]] auto range() const -> Range override { return {-kInf, kInf}; }
    // T = (Z + d) / S. Given S = e^u everything is normal, and the integrals over u have positive
    // integrands, so both tails keep their relative accuracy.
    [[nodiscard]] auto log_density(double t) const -> Result<double> override {
        return over_scale(t, [this, t](double u) {
            const double z = t * std::exp(u) - d_;
            return u - 0.5 * z * z - kLogRoot2Pi;
        });
    }
    [[nodiscard]] auto tails(double t) const -> Result<Tails> override {
        const auto one = [this, t](bool upper) {
            return over_scale(t, [this, t, upper](double u) {
                const double z = t * std::exp(u) - d_;
                return log_normal_tail(upper ? z : -z);
            });
        };
        const bool upper = t > d_;
        return one(upper).transform(
            [upper](double v) { return upper ? from_log_upper(v) : from_log_lower(v); });
    }
    [[nodiscard]] auto costly_tails() const -> bool override { return true; }
    [[nodiscard]] auto moment_limit() const -> double override { return 2.0 * a_; }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        double normal = 1.0;  // E[(Z + d)^n] by its recurrence
        double before = 0.0;
        for (std::size_t i = 1; i <= n; ++i) {
            before = std::exchange(normal, d_ * normal + (order(i) - 1.0) * before);
        }
        const double half = 0.5 * order(n);
        return finite_result(normal * std::exp(half * std::log(a_) + log_gamma_ratio(a_, -half)));
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        return make_error<double>(MathError::not_implemented);
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override {
        const double z = draw_normal(rng) + d_;
        return z * std::exp(0.5 * (std::log(a_) - draw_log_gamma(rng, a_)));
    }

private:
    [[nodiscard]] auto over_scale(double t, const LogTerm& rest) const -> Result<double> {
        const double log_a = std::log(a_);
        // The peak of the integrand solves s^2 (2 a + t^2) - d t s - 2 a = 0, up to the tail function.
        double guess = 0.0;
        if (std::abs(t) > 1.0) {
            const double shift = d_ / t;
            const double r = 2.0 * a_ / t / t;
            const double root = std::hypot(shift, 2.0 * std::sqrt(2.0 * a_) / std::abs(t) * std::sqrt(1.0 + r));
            const double s = shift > 0.0 ? 0.5 * (shift + root) / (1.0 + r) : 2.0 * r / (root - shift);
            guess = s > 0.0 ? std::log(s) : 0.5 * std::log(2.0 * a_) - std::log(std::abs(t));
        }
        // The density of log S: a gamma term, taken relative to its value at S = 1.
        const double at_one = ln2 + log_a + log_poisson_term(a_, a_, log_a);
        return log_peak_integral(
            [&](double u) { return at_one + a_ * (2.0 * u - std::expm1(2.0 * u)) + rest(u); },
            guess);
    }
    double a_;
    double d_;
};

class FLaw final : public NamedLaw {
public:
    FLaw(double m, double n) : NamedLaw("f", {m, n}), m_(m), n_(n) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        if (x == 0.0) {
            return at_power_end(0.5 * m_, 0.0);
        }
        return log_binomial_term(0.5 * m_, 0.5 * n_, at(x)) - std::log(2.0 / m_ + 2.0 / n_) - std::log(x);
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        return beta_tails(0.5 * m_, 0.5 * n_, at(x));
    }
    [[nodiscard]] auto moment_limit() const -> double override { return 0.5 * n_; }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        double product = 1.0;
        for (std::size_t i = 0; i < n; ++i) {
            product *= (1.0 + 2.0 * order(i) / m_) * (n_ / (n_ - 2.0 * order(i + 1)));
        }
        return finite_result(product);
    }
    [[nodiscard]] auto central(std::size_t n) const -> Moment override {
        const double s = m_ + n_ - 2.0;
        const double r = n_ / (n_ - 2.0);
        return from_shape_numbers(
            n, 2.0 * r * r * s / (m_ * (n_ - 4.0)),
            (2.0 * m_ + n_ - 2.0) * std::sqrt(8.0 * (n_ - 4.0)) / ((n_ - 6.0) * std::sqrt(m_ * s)),
            12.0 * (m_ * (5.0 * n_ - 22.0) * s + (n_ - 4.0) * (n_ - 2.0) * (n_ - 2.0)) /
                (m_ * (n_ - 6.0) * (n_ - 8.0) * s));
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        return m_ > 2.0 ? (m_ - 2.0) / m_ * (n_ / (n_ + 2.0)) : 0.0;
    }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        const double a = 0.5 * m_;
        const double b = 0.5 * n_;
        const double s = a + b;
        return if_finite(0.5 * std::log(1.0 / a + 1.0 / b) + kLogRoot2Pi + log_gamma_correction(a) + log_gamma_correction(b) -
                         log_gamma_correction(s) + (a - 1.0) * log_minus_psi(a) + (b + 1.0) * log_minus_psi(b) -
                         s * log_minus_psi(s));
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override {
        const double x = draw_log_gamma(rng, 0.5 * m_);
        const double y = draw_log_gamma(rng, 0.5 * n_);
        return std::exp(x - y) * (n_ / m_);
    }

private:
    [[nodiscard]] auto at(double x) const -> UnitPoint {
        return odds_point(std::log(x) + std::log(m_) - std::log(n_));
    }
    double m_;
    double n_;
};

class WeibullLaw final : public NamedLaw {
public:
    explicit WeibullLaw(double k) : NamedLaw("weibull", {k, 1.0}), k_(k) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        const double log_x = std::log(x);
        return x == 0.0 ? at_power_end(k_, 0.0) : std::log(k_) + (k_ - 1.0) * log_x - std::exp(k_ * log_x);
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override { return from_hazard(std::pow(x, k_), k_ * std::log(x)); }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        return std::exp(std::log(-level.log_upper()) / k_);
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        return finite_result(std::exp(std::lgamma(1.0 + order(n) / k_)));
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        return k_ > 1.0 ? std::exp(std::log1p(-1.0 / k_) / k_) : 0.0;
    }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        return egamma * (1.0 - 1.0 / k_) - std::log(k_) + 1.0;
    }

private:
    double k_;
};

class GumbelLaw final : public NamedLaw {
public:
    using NamedLaw::NamedLaw;
    [[nodiscard]] auto range() const -> Range override { return {-kInf, kInf}; }
    [[nodiscard]] auto log_density(double z) const -> Result<double> override {
        return z < -800.0 ? -kInf : -z - std::exp(-z);
    }
    [[nodiscard]] auto tails(double z) const -> Result<Tails> override { return swapped(from_log_hazard(-z)); }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        return -std::log(-level.log_lower());
    }
    [[nodiscard]] auto cumulant(std::size_t n) const -> Moment override {
        return n == 1 ? Result<double>{egamma}
                      : riemann_zeta(order(n)).transform([n](double z) { return factorial(n - 1) * z; });
    }
    [[nodiscard]] auto mode() const -> Result<double> override { return 0.0; }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override { return 1.0 + egamma; }
};

class FrechetLaw final : public NamedLaw {
public:
    explicit FrechetLaw(double a) : NamedLaw("frechet", {a, 1.0, 0.0}), a_(a) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        const double log_t = -a_ * std::log(x);
        return x == 0.0 || log_t > 700.0 ? -kInf : std::log(a_) + log_t - std::log(x) - std::exp(log_t);
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        return swapped(from_hazard(std::pow(x, -a_), -a_ * std::log(x)));
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        return std::exp(-std::log(-level.log_lower()) / a_);
    }
    [[nodiscard]] auto moment_limit() const -> double override { return a_; }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        return finite_result(std::tgamma(1.0 - order(n) / a_));
    }
    [[nodiscard]] auto mode() const -> Result<double> override { return std::exp(-std::log1p(1.0 / a_) / a_); }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        return 1.0 + egamma / a_ + egamma - std::log(a_);
    }

private:
    double a_;
};

// Shape s != 0; with t = (1 + s z)^(-1/s) the CDF is exp(-t).
class ExtremeValueLaw final : public NamedLaw {
public:
    explicit ExtremeValueLaw(double s) : NamedLaw("generalized_extreme_value", {0.0, 1.0, s}), s_(s) {}
    [[nodiscard]] auto range() const -> Range override {
        return s_ > 0.0 ? Range{-1.0 / s_, kInf} : Range{-kInf, -1.0 / s_};
    }
    [[nodiscard]] auto log_density(double z) const -> Result<double> override {
        if (z == -1.0 / s_) {
            return s_ > 0.0 ? -kInf : at_power_end(-1.0 / s_, 0.0);
        }
        const double log_t = log_rate(z);
        return log_t > 700.0 ? -kInf : (1.0 + s_) * log_t - std::exp(log_t);
    }
    [[nodiscard]] auto tails(double z) const -> Result<Tails> override {
        return swapped(from_log_hazard(log_rate(z)));
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        return std::expm1(-s_ * std::log(-level.log_lower())) / s_;
    }
    [[nodiscard]] auto moment_limit() const -> double override { return s_ > 0.0 ? 1.0 / s_ : kInf; }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        // ((T^-s - 1) / s)^n for T exponential, expanded; the quadrature takes over when it cancels.
        std::vector<double> terms;
        double choose = 1.0;
        for (std::size_t k = 0; k <= n; ++k) {
            const double sign = (n - k) % 2 == 0 ? 1.0 : -1.0;
            terms.push_back(sign * choose * std::tgamma(1.0 - order(k) * s_) * std::pow(s_, -order(n)));
            choose = std::round(choose * order(n - k) / order(k + 1));
        }
        const auto sum = well_conditioned(terms, 0.0);
        return sum && std::isfinite(*sum) ? Moment{*sum} : std::nullopt;
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        return s_ <= -1.0 ? -1.0 / s_ : std::expm1(-s_ * std::log1p(s_)) / s_;
    }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override { return 1.0 + egamma * (1.0 + s_); }

private:
    [[nodiscard]] auto log_rate(double z) const -> double { return -std::log1p(s_ * z) / s_; }
    double s_;
};

// Shape s != 0.
class GeneralizedParetoLaw final : public NamedLaw {
public:
    explicit GeneralizedParetoLaw(double s) : NamedLaw("generalized_pareto", {0.0, 1.0, s}), s_(s) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, s_ > 0.0 ? kInf : -1.0 / s_}; }
    [[nodiscard]] auto log_density(double z) const -> Result<double> override {
        return s_ < 0.0 && z == -1.0 / s_ ? at_power_end(-1.0 / s_, 0.0) : -(1.0 + 1.0 / s_) * std::log1p(s_ * z);
    }
    [[nodiscard]] auto tails(double z) const -> Result<Tails> override {
        // log(1 + s z) / s is z when s z is too small to matter, or to be a double.
        const double hazard = std::abs(s_ * z) < 1e-17 ? z : std::log1p(s_ * z) / s_;
        return from_hazard(hazard, std::log(hazard));
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        return std::expm1(-s_ * level.log_upper()) / s_;
    }
    [[nodiscard]] auto moment_limit() const -> double override { return s_ > 0.0 ? 1.0 / s_ : kInf; }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        double product = 1.0;
        for (std::size_t i = 1; i <= n; ++i) {
            product *= order(i) / (1.0 - order(i) * s_);
        }
        return finite_result(product);
    }
    [[nodiscard]] auto central(std::size_t n) const -> Moment override {
        const double c = 1.0 - 2.0 * s_;
        return from_shape_numbers(
            n, 1.0 / ((1.0 - s_) * (1.0 - s_) * c), 2.0 * (1.0 + s_) * std::sqrt(c) / (1.0 - 3.0 * s_),
            3.0 * c * (2.0 * s_ * s_ + s_ + 3.0) / ((1.0 - 3.0 * s_) * (1.0 - 4.0 * s_)) - 3.0);
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        return s_ == -1.0 ? undefined() : (s_ > -1.0 ? 0.0 : -1.0 / s_);
    }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override { return 1.0 + s_; }

private:
    double s_;
};

class ParetoLaw final : public NamedLaw {
public:
    explicit ParetoLaw(double a) : NamedLaw("pareto", {1.0, a}), a_(a) {}
    [[nodiscard]] auto range() const -> Range override { return {1.0, kInf}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        return std::log(a_) - (a_ + 1.0) * std::log(x);
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        return from_hazard(a_ * std::log(x), std::log(a_) + std::log(std::log(x)));
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        return std::exp(-level.log_upper() / a_);
    }
    [[nodiscard]] auto moment_limit() const -> double override { return a_; }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override { return a_ / (a_ - order(n)); }
    [[nodiscard]] auto central(std::size_t n) const -> Moment override {
        const double a = a_;
        return from_shape_numbers(n, a / ((a - 1.0) * (a - 1.0) * (a - 2.0)),
                                  2.0 * (1.0 + a) / (a - 3.0) * std::sqrt((a - 2.0) / a),
                                  6.0 * (a * a * a + a * a - 6.0 * a - 2.0) / (a * (a - 3.0) * (a - 4.0)));
    }
    [[nodiscard]] auto mode() const -> Result<double> override { return 1.0; }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        return 1.0 + 1.0 / a_ - std::log(a_);
    }

private:
    double a_;
};

class CauchyLaw final : public NamedLaw {
public:
    using NamedLaw::NamedLaw;
    [[nodiscard]] auto range() const -> Range override { return {-kInf, kInf}; }
    [[nodiscard]] auto log_density(double z) const -> Result<double> override {
        const double r = std::abs(z);
        return -std::log(pi) - (r < 1e100 ? std::log1p(r * r) : 2.0 * std::log(r));
    }
    [[nodiscard]] auto tails(double z) const -> Result<Tails> override {
        const Tails far = from_upper(std::atan2(1.0, std::abs(z)) / pi);
        return z < 0.0 ? swapped(far) : far;
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        const double z = level.p < 0.25 ? -1.0 / std::tan(pi * level.p) : std::tan(pi * (level.p - 0.5));
        return level.upper ? -z : z;
    }
    [[nodiscard]] auto moment_limit() const -> double override { return 1.0; }
    [[nodiscard]] auto center() const -> std::optional<double> override { return 0.0; }
    [[nodiscard]] auto mode() const -> Result<double> override { return 0.0; }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override { return std::log(4.0 * pi); }
};

class LaplaceLaw final : public NamedLaw {
public:
    using NamedLaw::NamedLaw;
    [[nodiscard]] auto range() const -> Range override { return {-kInf, kInf}; }
    [[nodiscard]] auto log_density(double z) const -> Result<double> override { return -std::abs(z) - ln2; }
    [[nodiscard]] auto tails(double z) const -> Result<Tails> override {
        const Tails far = from_log_upper(-std::abs(z) - ln2);
        return z < 0.0 ? swapped(far) : far;
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        const double z = level.p <= 0.5 ? std::log(level.p) + ln2 : -std::log1p(-level.p) - ln2;
        return level.upper ? -z : z;
    }
    [[nodiscard]] auto cumulant(std::size_t n) const -> Moment override {
        return n % 2 == 0 ? 2.0 * factorial(n - 1) : 0.0;
    }
    [[nodiscard]] auto center() const -> std::optional<double> override { return 0.0; }
    [[nodiscard]] auto mode() const -> Result<double> override { return 0.0; }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override { return 1.0 + ln2; }
};

class LogisticLaw final : public NamedLaw {
public:
    using NamedLaw::NamedLaw;
    [[nodiscard]] auto range() const -> Range override { return {-kInf, kInf}; }
    [[nodiscard]] auto log_density(double z) const -> Result<double> override {
        const double r = std::abs(z);
        return -r - 2.0 * std::log1p(std::exp(-r));
    }
    [[nodiscard]] auto tails(double z) const -> Result<Tails> override {
        const double r = std::abs(z);
        const Tails far = from_log_upper(-r - std::log1p(std::exp(-r)));
        return z < 0.0 ? swapped(far) : far;
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        return level.log_lower() - level.log_upper();
    }
    [[nodiscard]] auto cumulant(std::size_t n) const -> Moment override {
        return n % 2 == 1 ? Result<double>{0.0}
                          : riemann_zeta(order(n)).transform([n](double z) { return 2.0 * factorial(n - 1) * z; });
    }
    [[nodiscard]] auto center() const -> std::optional<double> override { return 0.0; }
    [[nodiscard]] auto mode() const -> Result<double> override { return 0.0; }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override { return 2.0; }
};

// On [0, 1] with the peak at c.
class TriangularLaw final : public NamedLaw {
public:
    explicit TriangularLaw(double c) : NamedLaw("triangular", {0.0, c, 1.0}), c_(c) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, 1.0}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        return x == c_ ? ln2 : ln2 + (x < c_ ? std::log(x / c_) : std::log((1.0 - x) / (1.0 - c_)));
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        return x < c_ ? from_log_lower(2.0 * std::log(x) - std::log(c_))
                      : from_log_upper(2.0 * std::log1p(-x) - std::log1p(-c_));
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        const double p = level.upper ? 1.0 - level.p : level.p;
        const double q = level.upper ? level.p : 1.0 - level.p;
        return p < c_ ? std::sqrt(p * c_) : 1.0 - std::sqrt(q * (1.0 - c_));
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        double sum = 1.0;
        for (std::size_t i = 0; i < n; ++i) {
            sum = 1.0 + c_ * sum;
        }
        return 2.0 * sum / ((order(n) + 1.0) * (order(n) + 2.0));
    }
    [[nodiscard]] auto center() const -> std::optional<double> override {
        return c_ == 0.5 ? std::optional{0.5} : std::nullopt;
    }
    [[nodiscard]] auto kinks() const -> std::vector<double> override { return {c_}; }
    [[nodiscard]] auto mode() const -> Result<double> override { return c_; }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override { return 0.5 - ln2; }

private:
    double c_;
};

class ArcsineLaw final : public NamedLaw {
public:
    using NamedLaw::NamedLaw;
    [[nodiscard]] auto range() const -> Range override { return {0.0, 1.0}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        return x == 0.0 || x == 1.0 ? kInf : -std::log(pi) - 0.5 * (std::log(x) + std::log1p(-x));
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        return x < 0.5 ? from_lower(2.0 / pi * std::asin(std::sqrt(x)))
                       : from_upper(2.0 / pi * std::asin(std::sqrt(1.0 - x)));
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        const double s = std::sin(0.5 * pi * level.p);
        return level.upper ? 1.0 - s * s : s * s;
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        double product = 1.0;
        for (std::size_t i = 0; i < n; ++i) {
            product *= (order(i) + 0.5) / (order(i) + 1.0);
        }
        return product;
    }
    [[nodiscard]] auto center() const -> std::optional<double> override { return 0.5; }
    [[nodiscard]] auto mode() const -> Result<double> override { return undefined(); }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override { return std::log(0.25 * pi); }
};

// Mean direction 0, concentration k > 0.
class VonMisesLaw final : public NamedLaw {
public:
    explicit VonMisesLaw(double k) : NamedLaw("von_mises", {0.0, k}), k_(k) {
        // The trapezoidal rule for a period converges exponentially.
        const int points = 40 + static_cast<int>(12.0 * std::sqrt(k));
        Accumulator total;
        Accumulator deviation;  // of 1 - cos
        for (int i = 0; i < points; ++i) {
            const double s = std::sin(pi * i / points);
            const double weight = std::exp(-2.0 * k * s * s);
            total.add(weight);
            deviation.add(2.0 * s * s * weight);
        }
        log_norm_ = std::log(2.0 * pi * total.total() / points);
        spread_ = deviation.total() / total.total();
        if (k <= kSeriesLimit) {
            // I_j(k) / I_(j - 1)(k) by the backward recurrence, then I_j(k) / (I_0(k) pi j).
            ratios_.resize(12 + static_cast<std::size_t>(9.0 * std::sqrt(k)));
            double next = 0.0;
            auto j = static_cast<double>(ratios_.size());
            for (double& r : ratios_ | std::views::reverse) {
                next = 1.0 / (2.0 * j / k + next);
                r = next;
                j -= 1.0;
            }
            double product = 1.0 / pi;
            for (double& r : ratios_) {
                j += 1.0;
                product *= r;
                r = product / j;
            }
        }
    }
    [[nodiscard]] auto range() const -> Range override { return {-pi, pi}; }
    [[nodiscard]] auto costly_tails() const -> bool override { return true; }
    [[nodiscard]] auto log_density(double z) const -> Result<double> override {
        const double s = std::sin(0.5 * z);
        return -2.0 * k_ * s * s - log_norm_;
    }
    [[nodiscard]] auto tails(double z) const -> Result<Tails> override {
        const double from = std::abs(z);
        if (!ratios_.empty()) {
            // P(X > from) by its Fourier series, summed by Clenshaw's recurrence.
            const double c = 2.0 * std::cos(from);
            double b = 0.0;
            double before = 0.0;
            for (const double a : ratios_ | std::views::reverse) {
                before = std::exchange(b, a + c * b - before);
            }
            const double beyond = 0.5 - from / (2.0 * pi) - b * std::sin(from);
            if (beyond > 0.01) {
                return z < 0.0 ? from_lower(beyond) : from_upper(beyond);
            }
        }
        const auto relative = [&](double u) {
            return std::exp(-2.0 * k_ * std::sin(0.5 * (u - from)) * std::sin(0.5 * (u + from)));
        };
        return integrate_adaptive(relative, from, pi, options(from, 1.0 / (k_ * std::sin(from) + std::sqrt(k_))))
            .and_then([&](const QuadratureResult& r) {
                return log_density(from).transform([&](double at) {
                    const Tails far = from_log_upper(at + std::log(r.value));
                    return z < 0.0 ? swapped(far) : far;
                });
            });
    }
    [[nodiscard]] auto center() const -> std::optional<double> override { return 0.0; }
    [[nodiscard]] auto mode() const -> Result<double> override { return 0.0; }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override { return log_norm_ + k_ * spread_; }

private:
    // Breakpoints at the scale of the decay, so that a narrow peak at `from` is seen.
    [[nodiscard]] static auto options(double from, double width) -> QuadratureOptions {
        QuadratureOptions o{.absolute = 1e-300, .relative = 1e-13};
        for (const double step : {1.0, 6.0, 40.0}) {
            if (from + step * width < pi) {
                o.breakpoints.push_back(from + step * width);
            }
        }
        return o;
    }
    static constexpr double kSeriesLimit = 200.0;
    double k_;
    double log_norm_{};
    double spread_{};
    std::vector<double> ratios_;  // coefficients of sin(j z) in the CDF, empty for a large k
};

class KumaraswamyLaw final : public NamedLaw {
public:
    KumaraswamyLaw(double a, double b) : NamedLaw("kumaraswamy", {a, b}), a_(a), b_(b) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, 1.0}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        if (x == 0.0 || x == 1.0) {
            return x == 0.0 ? at_power_end(a_, std::log(b_)) : at_power_end(b_, std::log(a_));
        }
        const double u = a_ * std::log(x);
        return std::log(a_) + std::log(b_) + u - std::log(x) + (b_ - 1.0) * log1m_exp(u);
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        const double u = a_ * std::log(x);
        // -log(1 - x^a) is x^a when that is tiny.
        const double one = u < -40.0 ? std::exp(u) : -log1m_exp(u);
        return from_hazard(b_ * one, std::log(b_) + (u < -40.0 ? u : std::log(one)));
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        return std::exp(log1m_exp(level.log_upper() / b_) / a_);
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        return std::exp(std::log(b_) + log_beta(1.0 + order(n) / a_, b_));
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        if ((a_ < 1.0 && b_ < 1.0) || (a_ == 1.0 && b_ == 1.0)) {
            return undefined();
        }
        if (a_ < 1.0 || b_ < 1.0) {
            return a_ < 1.0 ? 0.0 : 1.0;
        }
        return std::pow((a_ - 1.0) / (a_ * b_ - 1.0), 1.0 / a_);
    }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        return if_finite(1.0 - 1.0 / b_ + (1.0 - 1.0 / a_) * (psi(b_ + 1.0) + egamma) - std::log(a_) - std::log(b_));
    }

private:
    double a_;
    double b_;
};

// Mean 1 and shape f.
class InverseGaussianLaw final : public NamedLaw {
public:
    explicit InverseGaussianLaw(double f) : NamedLaw("inverse_gaussian", {1.0, f}), f_(f) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto costly_tails() const -> bool override { return true; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        const double z = near(x);
        return x == 0.0 || std::isinf(z * z) ? -kInf
                                             : 0.5 * std::log(f_) - kLogRoot2Pi - 1.5 * std::log(x) - 0.5 * z * z;
    }
    // F(x) = Phi(z) + e^(2 f) Phi(-w) with z = sqrt(f / x) (x - 1) and w = sqrt(f / x) (x + 1). Since
    // w^2 - z^2 = 4 f, both terms are e^(-z^2 / 2) / 2 times a scaled complementary error function.
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        const double z = near(x);
        const double half_square = 0.5 * z * z;
        if (std::isinf(half_square)) {
            return x < 1.0 ? from_lower(0.0) : from_upper(0.0);
        }
        const double p = std::abs(z) / std::numbers::sqrt2;
        const double q = std::sqrt(0.5 * f_ / x) * (x + 1.0);
        const auto combined = [&](double sign) {
            return erfcx(p).and_then([&](double a) {
                return erfcx(q).transform([&](double b) { return a + sign * b; });
            });
        };
        if (x <= 1.0) {
            return combined(1.0).transform(
                [&](double sum) { return from_log_lower(std::log(0.5 * sum) - half_square); });
        }
        // q - p, which the rounding of p and q would drown for a large x.
        const double width = std::sqrt(2.0 * f_ / x);
        const auto log_gap = width < 0.5
                                 ? mean_decrease(p, width).transform([&](double v) { return std::log(v) + std::log(width); })
                                 : combined(-1.0).transform([](double v) { return std::log(v); });
        return log_gap.transform([&](double v) { return from_log_upper(v - ln2 - half_square); });
    }
    [[nodiscard]] auto cumulant(std::size_t n) const -> Moment override {
        double c = 1.0;
        for (std::size_t i = 2; i <= n; ++i) {
            c *= (2.0 * order(i) - 3.0) / f_;
        }
        return finite_result(c);
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        const double c = 1.5 / f_;
        return 1.0 / (std::hypot(1.0, c) + c);
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override {
        // J. R. Michael, W. R. Schucany and R. W. Haas, 1976; the smaller root without cancellation.
        const double z = draw_normal(rng);
        const double w = 0.5 * z * z / f_;
        const double x = 1.0 / (1.0 + w + std::sqrt(w * (w + 2.0)));
        return draw_level(rng).p * 2.0 <= 1.0 / (1.0 + x) ? x : 1.0 / x;
    }

private:
    [[nodiscard]] auto near(double x) const -> double { return std::sqrt(f_ / x) * (x - 1.0); }
    // (erfcx(p) - erfcx(p + width)) / width for a small width: the mean of -erfcx' = 2 / sqrt(pi) - 2 t erfcx(t).
    [[nodiscard]] static auto mean_decrease(double p, double width) -> Result<double> {
        const auto slope = [](double t) {
            const double c = 2.0 / std::sqrt(pi);
            if (t > 30.0) {
                const double r = 0.5 / (t * t);
                return c * r * (1.0 - r * (3.0 - r * (15.0 - r * (105.0 - r * 945.0))));
            }
            return c - 2.0 * t * erfcx(t).value_or(std::numeric_limits<double>::quiet_NaN());
        };
        return gauss_legendre(12).and_then([&](const GaussRule& rule) {
            Accumulator sum;
            for (const auto& [node, weight] : std::views::zip(rule.nodes, rule.weights)) {
                sum.add(0.5 * weight * slope(p + 0.5 * width * (1.0 + node)));
            }
            return finite_result(sum.total());
        });
    }
    double f_;
};

class LevyLaw final : public NamedLaw {
public:
    using NamedLaw::NamedLaw;
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto log_density(double x) const -> Result<double> override {
        return x < 1e-300 ? -kInf : -kLogRoot2Pi - 1.5 * std::log(x) - 0.5 / x;
    }
    [[nodiscard]] auto tails(double x) const -> Result<Tails> override {
        const double z = 1.0 / std::sqrt(x);
        return z < 1.0 ? from_upper(std::erf(z / std::numbers::sqrt2)) : from_log_lower(ln2 + log_normal_tail(z));
    }
    [[nodiscard]] auto closed_quantile(const Level& level) const -> std::optional<Result<double>> override {
        // By the normal tail p / 2; the far upper end is solved with the error function.
        if (level.upper || level.p > 0.5) {
            return std::nullopt;
        }
        return normal_at({.p = 0.5 * level.p}).transform([](const Result<double>& z) {
            return z.transform([](double v) { return 1.0 / (v * v); });
        });
    }
    [[nodiscard]] auto moment_limit() const -> double override { return 0.5; }
    [[nodiscard]] auto mode() const -> Result<double> override { return 1.0 / 3.0; }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        return 0.5 * (1.0 + 3.0 * egamma + std::log(16.0 * pi));
    }
};

// --- Building ---

// The law `base`, moved and scaled, under the name that the user gave it.
auto placed(std::string_view name, std::vector<double> parameters, LawPtr base, double location, double scale)
    -> Result<Distribution> {
    if (!std::isfinite(scale) || scale <= 0.0) {
        return make_error<Distribution>(MathError::overflow);
    }
    std::string text = call_text(name, parameters);
    return DistributionAccess::make(
        located(std::move(text), std::move(parameters), std::move(base), location, scale));
}

// Checks a location and a scale, then places the law.
auto located_family(std::string_view name, double location, double scale, const std::function<LawPtr()>& base)
    -> Result<Distribution> {
    return finite_value(location).and_then([&](double) { return positive(scale); }).and_then([&](double) {
        return placed(name, {location, scale}, base(), location, scale);
    });
}
auto scaled_family(std::string_view name, double s, double scale, const std::function<LawPtr()>& base)
    -> Result<Distribution> {
    return positive(scale).and_then([&](double) { return shape(s); }).and_then([&](double) {
        return placed(name, {s, scale}, base(), 0.0, scale);
    });
}

template <class Family>
auto plain(std::string_view name) -> std::function<LawPtr()> {
    return [name] { return std::make_shared<Family>(name, std::vector<double>{0.0, 1.0}); };
}

auto two_shapes(double a, double b) -> Result<double> {
    // A number that cannot be a parameter is reported before one that is only not supported.
    return positive(a).and_then([&](double) { return positive(b); }).and_then([&](double) {
        return shape(a);
    }).and_then([&](double) { return shape(b); });
}

auto extreme_shape(double location, double scale, double s) -> Result<double> {
    return finite_value(location)
        .and_then([&](double) { return positive(scale); })
        .and_then([&](double) { return finite_value(s); })
        .and_then([](double v) {
            return std::abs(v) <= 100.0 ? Result<double>{v} : make_error<double>(MathError::not_implemented);
        });
}

}  // namespace

auto beta_law(double a, double b) -> LawPtr { return std::make_shared<BetaLaw>(a, b); }

auto normal_distribution(double mean, double standard_deviation) -> Result<Distribution> {
    return located_family("normal", mean, standard_deviation, plain<NormalLaw>("normal"));
}
auto lognormal_distribution(double log_mean, double log_deviation) -> Result<Distribution> {
    return finite_value(log_mean).and_then([&](double) { return shape(log_deviation); }).transform([&](double) {
        return DistributionAccess::make(std::make_shared<LognormalLaw>(log_mean, log_deviation));
    });
}
auto uniform_distribution(double lower, double upper) -> Result<Distribution> {
    if (!std::isfinite(lower) || !std::isfinite(upper) || !(lower < upper)) {
        return make_error<Distribution>(MathError::domain_error);
    }
    return placed("uniform", {lower, upper}, plain<UniformLaw>("uniform")(), lower, upper - lower);
}
auto exponential_distribution(double rate) -> Result<Distribution> {
    return positive(rate).and_then([](double r) {
        return placed("exponential", {r}, plain<ExponentialLaw>("exponential")(), 0.0, 1.0 / r);
    });
}
auto gamma_distribution(double shape, double scale) -> Result<Distribution> {
    return scaled_family("gamma", shape, scale, [=] { return std::make_shared<GammaLaw>(shape); });
}
auto inverse_gamma_distribution(double shape, double scale) -> Result<Distribution> {
    return scaled_family("inverse_gamma", shape, scale, [=] { return std::make_shared<InverseGammaLaw>(shape); });
}
auto beta_distribution(double a, double b) -> Result<Distribution> {
    return two_shapes(a, b).transform([&](double) { return DistributionAccess::make(beta_law(a, b)); });
}
auto chi_squared_distribution(double degrees) -> Result<Distribution> {
    return shape(degrees).and_then([](double k) {
        return placed("chi_squared", {k}, std::make_shared<GammaLaw>(0.5 * k), 0.0, 2.0);
    });
}
auto noncentral_chi_squared_distribution(double degrees, double noncentrality) -> Result<Distribution> {
    if (!std::isfinite(noncentrality) || noncentrality < 0.0) {
        return make_error<Distribution>(MathError::domain_error);
    }
    return shape(degrees).and_then([&](double k) -> Result<Distribution> {
        if (noncentrality > 1e4) {
            return make_error<Distribution>(MathError::not_implemented);
        }
        if (noncentrality < 1e-18) {  // no digit of any result depends on it
            return placed("noncentral_chi_squared", {k, noncentrality}, std::make_shared<GammaLaw>(0.5 * k), 0.0, 2.0);
        }
        return DistributionAccess::make(std::make_shared<NoncentralChiSquaredLaw>(k, noncentrality));
    });
}
auto chi_distribution(double degrees) -> Result<Distribution> {
    return shape(degrees).transform([](double k) { return DistributionAccess::make(std::make_shared<ChiLaw>(k)); });
}
auto student_t_distribution(double degrees) -> Result<Distribution> {
    return shape(degrees).transform([](double v) { return DistributionAccess::make(std::make_shared<StudentLaw>(v)); });
}
auto noncentral_t_distribution(double degrees, double noncentrality) -> Result<Distribution> {
    return finite_value(noncentrality).and_then([&](double) { return shape(degrees, 0.5, 1e6); }).and_then([&](double v) {
        return std::abs(noncentrality) <= 100.0
                   ? Result<Distribution>{DistributionAccess::make(std::make_shared<NoncentralTLaw>(v, noncentrality))}
                   : make_error<Distribution>(MathError::not_implemented);
    });
}
auto f_distribution(double degrees1, double degrees2) -> Result<Distribution> {
    return two_shapes(degrees1, degrees2).transform([&](double) {
        return DistributionAccess::make(std::make_shared<FLaw>(degrees1, degrees2));
    });
}
auto weibull_distribution(double shape, double scale) -> Result<Distribution> {
    return scaled_family("weibull", shape, scale, [=] { return std::make_shared<WeibullLaw>(shape); });
}
auto gumbel_distribution(double location, double scale) -> Result<Distribution> {
    return located_family("gumbel", location, scale, plain<GumbelLaw>("gumbel"));
}
auto frechet_distribution(double shape_value, double scale, double location) -> Result<Distribution> {
    return finite_value(location)
        .and_then([&](double) { return positive(scale); })
        .and_then([&](double) { return shape(shape_value); })
        .and_then([&](double a) {
            return placed("frechet", {a, scale, location}, std::make_shared<FrechetLaw>(a), location, scale);
        });
}
auto generalized_extreme_value_distribution(double location, double scale, double shape) -> Result<Distribution> {
    return extreme_shape(location, scale, shape).and_then([&](double s) {
        const LawPtr base = std::abs(s) < 1e-300 ? plain<GumbelLaw>("gumbel")() : std::make_shared<ExtremeValueLaw>(s);
        return placed("generalized_extreme_value", {location, scale, s}, base, location, scale);
    });
}
auto generalized_pareto_distribution(double location, double scale, double shape) -> Result<Distribution> {
    return extreme_shape(location, scale, shape).and_then([&](double s) {
        const LawPtr base = std::abs(s) < 1e-300 ? plain<ExponentialLaw>("exponential")()
                                                 : std::make_shared<GeneralizedParetoLaw>(s);
        return placed("generalized_pareto", {location, scale, s}, base, location, scale);
    });
}
auto pareto_distribution(double minimum, double shape_value) -> Result<Distribution> {
    return positive(minimum).and_then([&](double) { return shape(shape_value); }).and_then([&](double a) {
        return placed("pareto", {minimum, a}, std::make_shared<ParetoLaw>(a), 0.0, minimum);
    });
}
auto cauchy_distribution(double location, double scale) -> Result<Distribution> {
    return located_family("cauchy", location, scale, plain<CauchyLaw>("cauchy"));
}
auto laplace_distribution(double location, double scale) -> Result<Distribution> {
    return located_family("laplace", location, scale, plain<LaplaceLaw>("laplace"));
}
auto logistic_distribution(double location, double scale) -> Result<Distribution> {
    return located_family("logistic", location, scale, plain<LogisticLaw>("logistic"));
}
auto rayleigh_distribution(double scale) -> Result<Distribution> {
    return positive(scale).and_then([](double s) {
        return placed("rayleigh", {s}, std::make_shared<WeibullLaw>(2.0), 0.0, s * std::numbers::sqrt2);
    });
}
auto maxwell_distribution(double scale) -> Result<Distribution> {
    return positive(scale).and_then([](double s) {
        return placed("maxwell", {s}, std::make_shared<ChiLaw>(3.0), 0.0, s);
    });
}
auto rice_distribution(double distance, double scale) -> Result<Distribution> {
    if (!std::isfinite(distance) || distance < 0.0) {
        return make_error<Distribution>(MathError::domain_error);
    }
    return positive(scale).and_then([&](double s) {
        const double d = distance / s;
        if (!(d <= 100.0)) {
            return make_error<Distribution>(MathError::not_implemented);
        }
        const LawPtr base = d < 1e-9 ? LawPtr{std::make_shared<ChiLaw>(2.0)} : std::make_shared<RiceLaw>(d);
        return placed("rice", {distance, s}, base, 0.0, s);
    });
}
auto triangular_distribution(double lower, double peak, double upper) -> Result<Distribution> {
    if (!std::isfinite(lower) || !std::isfinite(upper) || !(lower <= peak && peak <= upper && lower < upper)) {
        return make_error<Distribution>(MathError::domain_error);
    }
    const double width = upper - lower;
    return placed("triangular", {lower, peak, upper}, std::make_shared<TriangularLaw>((peak - lower) / width), lower,
                  width);
}
auto arcsine_distribution(double lower, double upper) -> Result<Distribution> {
    if (!std::isfinite(lower) || !std::isfinite(upper) || !(lower < upper)) {
        return make_error<Distribution>(MathError::domain_error);
    }
    return placed("arcsine", {lower, upper}, plain<ArcsineLaw>("arcsine")(), lower, upper - lower);
}
auto von_mises_distribution(double mean, double concentration) -> Result<Distribution> {
    if (!std::isfinite(mean) || !std::isfinite(concentration) || concentration < 0.0) {
        return make_error<Distribution>(MathError::domain_error);
    }
    if (concentration > 1e6) {
        return make_error<Distribution>(MathError::not_implemented);
    }
    if (concentration == 0.0) {
        return placed("von_mises", {mean, 0.0}, plain<UniformLaw>("uniform")(), mean - pi, 2.0 * pi);
    }
    return placed("von_mises", {mean, concentration}, std::make_shared<VonMisesLaw>(concentration), mean, 1.0);
}
auto kumaraswamy_distribution(double a, double b) -> Result<Distribution> {
    return two_shapes(a, b).transform([&](double) {
        return DistributionAccess::make(std::make_shared<KumaraswamyLaw>(a, b));
    });
}
auto inverse_gaussian_distribution(double mean, double shape_value) -> Result<Distribution> {
    return positive(mean)
        .and_then([&](double) { return positive(shape_value); })
        .and_then([&](double) { return shape(shape_value / mean, 1e-3, 1e6); })
        .and_then([&](double f) {
            return placed("inverse_gaussian", {mean, shape_value}, std::make_shared<InverseGaussianLaw>(f), 0.0, mean);
        });
}
auto levy_distribution(double location, double scale) -> Result<Distribution> {
    return located_family("levy", location, scale, plain<LevyLaw>("levy"));
}

}  // namespace nimblecas
