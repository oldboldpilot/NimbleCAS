// The discrete families, all on the integers.
// @author Olumuyiwa Oluwasanmi

module nimblecas.distributions;

import std;
import nimblecas.core;
import nimblecas.rng;
import :law;

namespace nimblecas {

namespace {

constexpr std::int64_t kMaxCount = 1'000'000'000;

auto order(std::size_t n) -> double { return static_cast<double>(n); }

class LatticeLaw : public NamedLaw {
public:
    using NamedLaw::NamedLaw;
    [[nodiscard]] auto discrete() const -> bool final { return true; }
    [[nodiscard]] auto lattice() const -> bool final { return true; }
};

// log of the binomial coefficient n over k.
auto log_choose(double n, double k) -> double { return -std::log1p(n) - log_beta(k + 1.0, n - k + 1.0); }

class BinomialLaw final : public LatticeLaw {
public:
    BinomialLaw(std::string_view name, std::vector<double> parameters, double n, double p)
        : LatticeLaw(name, std::move(parameters)), n_(n), p_(p),
          success_{p, 1.0 - p, std::log(p), std::log1p(-p)} {}
    [[nodiscard]] auto range() const -> Range override { return {p_ == 1.0 ? n_ : 0.0, p_ == 0.0 ? 0.0 : n_}; }
    [[nodiscard]] auto log_density(double k) const -> Result<double> override {
        return log_binomial_term(k, n_ - k, success_);
    }
    [[nodiscard]] auto tails(double k) const -> Result<Tails> override {
        return beta_tails(k + 1.0, n_ - k, success_).transform(swapped);
    }
    [[nodiscard]] auto cumulant(std::size_t n) const -> Moment override {
        const double q = 1.0 - p_;
        const double v = n_ * p_ * q;
        switch (n) {
            case 1: return n_ * p_;
            case 2: return v;
            case 3: return v * (q - p_);
            case 4: return v * (1.0 - 6.0 * p_ * q);
            default: return std::nullopt;
        }
    }
    [[nodiscard]] auto center() const -> std::optional<double> override {
        return p_ == 0.5 ? std::optional{0.5 * n_} : std::nullopt;
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        return least_mode(*this, std::min(std::floor((n_ + 1.0) * p_), n_));
    }

private:
    double n_;
    double p_;
    UnitPoint success_;
};

class PoissonLaw final : public LatticeLaw {
public:
    explicit PoissonLaw(double m) : LatticeLaw("poisson", {m}), m_(m), log_m_(std::log(m)) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto log_density(double k) const -> Result<double> override {
        return log_poisson_term(k, m_, log_m_);
    }
    [[nodiscard]] auto tails(double k) const -> Result<Tails> override {
        return gamma_tails(k + 1.0, m_, log_m_).transform(swapped);
    }
    [[nodiscard]] auto cumulant(std::size_t) const -> Moment override { return m_; }
    [[nodiscard]] auto mode() const -> Result<double> override { return least_mode(*this, std::floor(m_)); }

private:
    double m_;
    double log_m_;
};

class GeometricLaw final : public LatticeLaw {
public:
    explicit GeometricLaw(double p) : LatticeLaw("geometric", {p}), p_(p), log_q_(std::log1p(-p)) {}
    [[nodiscard]] auto range() const -> Range override { return {1.0, p_ == 1.0 ? 1.0 : kInf}; }
    [[nodiscard]] auto log_density(double k) const -> Result<double> override {
        return std::log(p_) + (k == 1.0 ? 0.0 : (k - 1.0) * log_q_);
    }
    [[nodiscard]] auto tails(double k) const -> Result<Tails> override { return from_log_upper(k * log_q_); }
    [[nodiscard]] auto cumulant(std::size_t n) const -> Moment override {
        const double q = 1.0 - p_;
        switch (n) {
            case 1: return 1.0 / p_;
            case 2: return q / p_ / p_;
            case 3: return q * (1.0 + q) / (p_ * p_ * p_);
            case 4: return q * (1.0 + q * (4.0 + q)) / (p_ * p_ * p_ * p_);
            default: return std::nullopt;
        }
    }
    [[nodiscard]] auto mode() const -> Result<double> override { return 1.0; }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override {
        return p_ == 1.0 ? 0.0 : -std::log(p_) - (1.0 - p_) / p_ * log_q_;
    }

private:
    double p_;
    double log_q_;
};

class NegativeBinomialLaw final : public LatticeLaw {
public:
    NegativeBinomialLaw(double r, double p)
        : LatticeLaw("negative_binomial", {r, p}), r_(r), p_(p), success_{p, 1.0 - p, std::log(p), std::log1p(-p)} {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, kInf}; }
    [[nodiscard]] auto log_density(double k) const -> Result<double> override {
        return log_binomial_term(r_, k, success_) - std::log1p(k / r_);
    }
    [[nodiscard]] auto tails(double k) const -> Result<Tails> override { return beta_tails(r_, k + 1.0, success_); }
    [[nodiscard]] auto cumulant(std::size_t n) const -> Moment override {
        const double q = 1.0 - p_;
        switch (n) {
            case 1: return finite_result(r_ * q / p_);
            case 2: return finite_result(r_ * q / p_ / p_);
            case 3: return finite_result(r_ * q * (1.0 + q) / (p_ * p_ * p_));
            case 4: return finite_result(r_ * q * (1.0 + q * (4.0 + q)) / (p_ * p_ * p_ * p_));
            default: return std::nullopt;
        }
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        return r_ > 1.0 ? least_mode(*this, std::floor((r_ - 1.0) * (1.0 - p_) / p_)) : 0.0;
    }

private:
    double r_;
    double p_;
    UnitPoint success_;
};

// Tails by adding the masses of the smaller side, for families whose masses have a simple ratio.
class RatioLaw : public LatticeLaw {
public:
    using LatticeLaw::LatticeLaw;
    [[nodiscard]] auto tails(double k) const -> Result<Tails> final {
        const auto [lowest, highest] = range();
        const bool lower = k < middle_of();
        const double first = lower ? k : k + 1.0;
        double term = 1.0;
        double sum = 1.0;
        for (double j = first; lower ? j > lowest : j < highest; j += lower ? -1.0 : 1.0) {
            const double ratio = lower ? 1.0 / ratio_after(j - 1.0) : ratio_after(j);
            term *= ratio;
            sum += term;
            if (one_peak() && ratio < 1.0 && term * ratio <= 1e-18 * sum * (1.0 - ratio)) {
                break;
            }
        }
        return log_density(first).transform([&](double v) {
            return lower ? from_log_lower(v + std::log(sum)) : from_log_upper(v + std::log(sum));
        });
    }

protected:
    [[nodiscard]] virtual auto ratio_after(double k) const -> double = 0;  // P(k + 1) / P(k)
    [[nodiscard]] virtual auto middle_of() const -> double = 0;
};

class HypergeometricLaw final : public RatioLaw {
public:
    HypergeometricLaw(double items, double marked, double draws)
        : RatioLaw("hypergeometric", {items, marked, draws}), items_(items), marked_(marked), draws_(draws) {}
    [[nodiscard]] auto range() const -> Range override {
        return {std::max(0.0, draws_ - (items_ - marked_)), std::min(draws_, marked_)};
    }
    [[nodiscard]] auto log_density(double k) const -> Result<double> override {
        if (draws_ == 0.0 || draws_ == items_) {
            return 0.0;
        }
        const double p = draws_ / items_;
        const UnitPoint at{p, 1.0 - p, std::log(p), std::log1p(-p)};
        return log_binomial_term(k, marked_ - k, at) +
               log_binomial_term(draws_ - k, items_ - marked_ - draws_ + k, at) -
               log_binomial_term(draws_, items_ - draws_, at);
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        return n == 1 ? Moment{middle_of()} : std::nullopt;
    }
    [[nodiscard]] auto central(std::size_t n) const -> Moment override {
        const double f = middle_of() / std::max(draws_, 1.0);
        return n == 2 ? Moment{items_ <= 1.0 ? 0.0 : draws_ * f * (1.0 - f) * (items_ - draws_) / (items_ - 1.0)}
                      : std::nullopt;
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        const auto [lowest, highest] = range();
        return least_mode(*this, std::clamp(std::floor((draws_ + 1.0) * (marked_ + 1.0) / (items_ + 2.0)), lowest,
                                            highest));
    }

protected:
    [[nodiscard]] auto ratio_after(double k) const -> double override {
        return (marked_ - k) / (k + 1.0) * ((draws_ - k) / (items_ - marked_ - draws_ + k + 1.0));
    }
    [[nodiscard]] auto middle_of() const -> double override {
        return items_ == 0.0 ? 0.0 : draws_ * marked_ / items_;
    }

private:
    double items_;
    double marked_;
    double draws_;
};

class BetaBinomialLaw final : public RatioLaw {
public:
    BetaBinomialLaw(double n, double a, double b) : RatioLaw("beta_binomial", {n, a, b}), n_(n), a_(a), b_(b) {}
    [[nodiscard]] auto range() const -> Range override { return {0.0, n_}; }
    [[nodiscard]] auto log_density(double k) const -> Result<double> override {
        return log_choose(n_, k) + log_beta(k + a_, n_ - k + b_) - log_beta(a_, b_);
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        return n == 1 ? Moment{middle_of()} : std::nullopt;
    }
    [[nodiscard]] auto central(std::size_t n) const -> Moment override {
        const double s = a_ + b_;
        return n == 2 ? Moment{n_ * (a_ / s) * (b_ / s) * ((s + n_) / (s + 1.0))} : std::nullopt;
    }
    [[nodiscard]] auto center() const -> std::optional<double> override {
        return a_ == b_ ? std::optional{0.5 * n_} : std::nullopt;
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        if (n_ == 0.0) {
            return 0.0;
        }
        if (a_ > 1.0 && b_ > 1.0) {
            // P(k) >= P(k - 1) up to this point.
            return least_mode(*this, std::clamp(std::floor((n_ + 1.0) * (a_ - 1.0) / (a_ + b_ - 2.0)), 0.0, n_));
        }
        if ((a_ < 1.0 && b_ < 1.0) || a_ == b_) {
            return make_error<double>(MathError::undefined_value);
        }
        return a_ < b_ ? 0.0 : n_;
    }

protected:
    [[nodiscard]] auto ratio_after(double k) const -> double override {
        return (n_ - k) / (k + 1.0) * ((k + a_) / (n_ - k - 1.0 + b_));
    }
    [[nodiscard]] auto middle_of() const -> double override { return n_ * (a_ / (a_ + b_)); }
    [[nodiscard]] auto one_peak() const -> bool override { return a_ >= 1.0 && b_ >= 1.0; }

private:
    double n_;
    double a_;
    double b_;
};

class DiscreteUniformLaw final : public LatticeLaw {
public:
    DiscreteUniformLaw(double lower, double upper)
        : LatticeLaw("discrete_uniform", {lower, upper}), lower_(lower), upper_(upper), count_(upper - lower + 1.0) {}
    [[nodiscard]] auto range() const -> Range override { return {lower_, upper_}; }
    [[nodiscard]] auto log_density(double) const -> Result<double> override { return -std::log(count_); }
    [[nodiscard]] auto tails(double k) const -> Result<Tails> override {
        const double below = k - lower_ + 1.0;
        return 2.0 * below <= count_ ? from_lower(below / count_) : from_upper((count_ - below) / count_);
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        const double m = *center();
        switch (n) {
            case 1: return m;
            case 2: return m * m + spread();
            case 3: return m * (m * m + 3.0 * spread());
            case 4: return m * m * (m * m + 6.0 * spread()) + fourth();
            default: return std::nullopt;
        }
    }
    [[nodiscard]] auto central(std::size_t n) const -> Moment override {
        return n == 2 ? Moment{spread()} : (n == 4 ? Moment{fourth()} : std::nullopt);
    }
    [[nodiscard]] auto center() const -> std::optional<double> override { return 0.5 * (lower_ + upper_); }
    [[nodiscard]] auto mode() const -> Result<double> override {
        return count_ == 1.0 ? Result<double>{lower_} : make_error<double>(MathError::undefined_value);
    }
    [[nodiscard]] auto closed_entropy() const -> std::optional<double> override { return std::log(count_); }

private:
    [[nodiscard]] auto spread() const -> double { return (count_ - 1.0) * (count_ + 1.0) / 12.0; }
    [[nodiscard]] auto fourth() const -> double { return spread() * (3.0 * count_ * count_ - 7.0) / 20.0; }
    double lower_;
    double upper_;
    double count_;
};

class LogarithmicLaw final : public LatticeLaw {
public:
    explicit LogarithmicLaw(double p) : LatticeLaw("logarithmic", {p}), p_(p), norm_(-std::log1p(-p)) {}
    [[nodiscard]] auto range() const -> Range override { return {1.0, kInf}; }
    [[nodiscard]] auto log_density(double k) const -> Result<double> override {
        return k * std::log(p_) - std::log(k) - std::log(norm_);
    }
    [[nodiscard]] auto tails(double k) const -> Result<Tails> override {
        // The sum of p^j / j for j > k is the incomplete beta function B_p(k + 1, 0).
        const double a = k + 1.0;
        return beta_fraction(a, 0.0, p_).transform([&](double f) {
            return from_log_upper(a * std::log(p_) + std::log(f / a) - std::log(norm_));
        });
    }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        // The sum of k^(n - 1) p^k is p A(p) / (1 - p)^n with an Eulerian polynomial A, whose
        // coefficients are positive.
        const std::size_t m = n - 1;
        std::vector<double> eulerian{1.0};
        for (std::size_t i = 2; i <= m; ++i) {
            std::vector<double> next(i, 0.0);
            for (const auto& [j, c] : std::views::enumerate(eulerian)) {
                const auto low = static_cast<std::size_t>(j);
                const std::size_t high = low + 1;
                next.at(low) += order(low + 1) * c;
                next.at(high) += order(i - high) * c;
            }
            eulerian = std::move(next);
        }
        const double a = std::ranges::fold_right(eulerian, 0.0, [this](double c, double v) { return c + p_ * v; });
        return finite_result(p_ * a / norm_ * std::pow(1.0 - p_, -order(n)));
    }
    [[nodiscard]] auto mode() const -> Result<double> override { return 1.0; }

private:
    double p_;
    double norm_;
};

// log of the sum of (a + j)^-s over j >= 0, s > 1, a >= 1.
auto log_hurwitz(double s, double a) -> double {
    // The first terms divided by a^-s, then the Euler-Maclaurin formula.
    const double far = std::max(40.0, 4.0 * (s + 8.0));
    Accumulator sum;
    double x = a;
    for (; x < far; x += 1.0) {
        const double term = std::pow(a / x, s);
        sum.add(term);
        if (term * x < 1e-20) {
            break;
        }
    }
    const double r = 1.0 / (x * x);
    const double b2 = s / (12.0 * x);
    const double b4 = s * (s + 1.0) * (s + 2.0) * r / (720.0 * x);
    const double b6 = b4 * (s + 3.0) * (s + 4.0) * r / 42.0;
    const double b8 = b6 * (s + 5.0) * (s + 6.0) * r / 40.0;
    sum.add(std::pow(a / x, s) * (x / (s - 1.0) + 0.5 + b2 - b4 + b6 - b8));
    return std::log(sum.total()) - s * std::log(a);
}

class ZetaLaw final : public LatticeLaw {
public:
    explicit ZetaLaw(double s) : LatticeLaw("zeta", {s}), s_(s), log_norm_(log_hurwitz(s, 1.0)) {}
    [[nodiscard]] auto range() const -> Range override { return {1.0, kInf}; }
    [[nodiscard]] auto log_density(double k) const -> Result<double> override { return -s_ * std::log(k) - log_norm_; }
    [[nodiscard]] auto tails(double k) const -> Result<Tails> override {
        return from_log_upper(log_hurwitz(s_, k + 1.0) - log_norm_);
    }
    [[nodiscard]] auto moment_limit() const -> double override { return s_ - 1.0; }
    [[nodiscard]] auto raw(std::size_t n) const -> Moment override {
        return finite_result(std::exp(log_hurwitz(s_ - order(n), 1.0) - log_norm_));
    }
    [[nodiscard]] auto mode() const -> Result<double> override { return 1.0; }

private:
    double s_;
    double log_norm_;
};

class SkellamLaw final : public LatticeLaw {
public:
    SkellamLaw(double a, double b) : LatticeLaw("skellam", {a, b}), a_(a), b_(b) {}
    [[nodiscard]] auto range() const -> Range override { return {-kInf, kInf}; }
    [[nodiscard]] auto log_density(double k) const -> Result<double> override {
        // The sum over the smaller of the two counts.
        const double shift = std::abs(k);
        const double more = k >= 0.0 ? a_ : b_;
        const double less = k >= 0.0 ? b_ : a_;
        const auto term = [&](double j) {
            return log_poisson_term(j + shift, more, std::log(more)) + log_poisson_term(j, less, std::log(less));
        };
        const double near = 2.0 * a_ * b_ / (shift + std::sqrt(shift * shift + 4.0 * a_ * b_));
        return log_peak_sum(term, 0.0, 1e9, near);
    }
    [[nodiscard]] auto tails(double k) const -> Result<Tails> override {
        return k < 0.0 ? noncentral_chi_squared_tails(-2.0 * k, 2.0 * a_, 2.0 * b_)
                       : noncentral_chi_squared_tails(2.0 * (k + 1.0), 2.0 * b_, 2.0 * a_).transform(swapped);
    }
    [[nodiscard]] auto cumulant(std::size_t n) const -> Moment override { return n % 2 == 0 ? a_ + b_ : a_ - b_; }
    [[nodiscard]] auto center() const -> std::optional<double> override {
        return a_ == b_ ? std::optional{0.0} : std::nullopt;
    }
    [[nodiscard]] auto mode() const -> Result<double> override {
        // The masses have one peak, within a few steps of the mean.
        double k = std::floor(a_ - b_);
        const auto at = [this](double j) { return log_density(j).value_or(-kInf); };
        while (at(k + 1.0) > at(k)) {
            k += 1.0;
        }
        while (at(k - 1.0) > at(k)) {
            k -= 1.0;
        }
        return least_mode(*this, k);
    }
    [[nodiscard]] auto draw(Rng& rng) const -> Result<double> override {
        return poisson_law(a_)->draw(rng).and_then([&](double x) {
            return poisson_law(b_)->draw(rng).transform([x](double y) { return x - y; });
        });
    }

private:
    double a_;
    double b_;
};

template <class Family, class... Args>
auto built(Args... args) -> Result<Distribution> {
    return DistributionAccess::make(std::make_shared<Family>(args...));
}

auto count(std::int64_t n, std::int64_t highest) -> Result<double> {
    if (n < 0) {
        return make_error<double>(MathError::domain_error);
    }
    return n <= highest ? Result<double>{static_cast<double>(n)} : make_error<double>(MathError::not_implemented);
}
auto probability(double p) -> Result<double> {
    return p >= 0.0 && p <= 1.0 ? Result<double>{p} : make_error<double>(MathError::domain_error);
}
auto within(double v, double lowest, double highest) -> Result<double> {
    return v >= lowest && v <= highest ? Result<double>{v} : make_error<double>(MathError::not_implemented);
}

}  // namespace

auto poisson_law(double mean) -> LawPtr { return std::make_shared<PoissonLaw>(mean); }

auto bernoulli_distribution(double p) -> Result<Distribution> {
    return probability(p).and_then([](double v) {
        return built<BinomialLaw>("bernoulli", std::vector<double>{v}, 1.0, v);
    });
}
auto binomial_distribution(std::int64_t trials, double p) -> Result<Distribution> {
    return probability(p).and_then([&](double) { return count(trials, kMaxCount); }).and_then([&](double n) {
        return built<BinomialLaw>("binomial", std::vector<double>{n, p}, n, p);
    });
}
auto poisson_distribution(double mean) -> Result<Distribution> {
    return positive(mean).and_then([](double m) { return within(m, 0.0, 1e9); }).and_then(built<PoissonLaw, double>);
}
auto geometric_distribution(double p) -> Result<Distribution> {
    return positive(p).and_then(probability).and_then([](double v) { return within(v, 1e-9, 1.0); })
        .and_then(built<GeometricLaw, double>);
}
auto negative_binomial_distribution(double successes, double p) -> Result<Distribution> {
    if (!(p > 0.0 && p < 1.0)) {
        return make_error<Distribution>(MathError::domain_error);
    }
    return shape(successes).and_then([&](double) { return within(p, 1e-9, 1.0); }).and_then([&](double) {
        return built<NegativeBinomialLaw>(successes, p);
    });
}
auto hypergeometric_distribution(std::int64_t items, std::int64_t marked, std::int64_t draws)
    -> Result<Distribution> {
    if (marked < 0 || draws < 0 || marked > items || draws > items) {
        return make_error<Distribution>(MathError::domain_error);
    }
    return count(items, 1'000'000).and_then([&](double n) {
        return built<HypergeometricLaw>(n, static_cast<double>(marked), static_cast<double>(draws));
    });
}
auto discrete_uniform_distribution(std::int64_t lower, std::int64_t upper) -> Result<Distribution> {
    if (lower > upper) {
        return make_error<Distribution>(MathError::domain_error);
    }
    if (lower < -kMaxCount || upper > kMaxCount) {
        return make_error<Distribution>(MathError::not_implemented);
    }
    return built<DiscreteUniformLaw>(static_cast<double>(lower), static_cast<double>(upper));
}
auto logarithmic_distribution(double p) -> Result<Distribution> {
    if (!(p > 0.0 && p < 1.0)) {
        return make_error<Distribution>(MathError::domain_error);
    }
    return within(p, 1e-9, 1.0 - 1e-9).and_then(built<LogarithmicLaw, double>);
}
auto zeta_distribution(double s) -> Result<Distribution> {
    if (!std::isfinite(s) || s <= 1.0) {
        return make_error<Distribution>(MathError::domain_error);
    }
    return within(s, 1.001, 1000.0).and_then(built<ZetaLaw, double>);
}
auto beta_binomial_distribution(std::int64_t trials, double a, double b) -> Result<Distribution> {
    return positive(a).and_then([&](double) { return positive(b); })
        .and_then([&](double) { return count(trials, 100'000); })
        .and_then([&](double n) {
            return shape(a).and_then([&](double) { return shape(b); }).and_then([&](double) {
                return built<BetaBinomialLaw>(n, a, b);
            });
        });
}
auto skellam_distribution(double mean1, double mean2) -> Result<Distribution> {
    return positive(mean1).and_then([&](double) { return positive(mean2); }).and_then([&](double) {
        return within(std::max(mean1, mean2), 0.0, 5000.0);
    }).and_then([&](double) { return built<SkellamLaw>(mean1, mean2); });
}

}  // namespace nimblecas
