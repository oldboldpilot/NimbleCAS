// Characteristic functions, the central limit theorem and large deviations.
// @author Olumuyiwa Oluwasanmi

module nimblecas.random_variables;

import std;
import nimblecas.core;
import nimblecas.distributions;
import nimblecas.quadrature;
import :numeric;

namespace nimblecas {

namespace {

using Complex = std::complex<double>;
constexpr Complex kI{0.0, 1.0};

auto expm1_of(Complex w) -> Complex {
    // exp(w) - 1 without a loss for small w.
    const double s = std::sin(0.5 * w.imag());
    const double grown = std::expm1(w.real());
    return {grown * std::cos(w.imag()) - 2.0 * s * s, (grown + 1.0) * std::sin(w.imag())};
}
// (1 - w)^-a.
auto inverse_power(Complex w, double a) -> Complex { return std::exp(-a * std::log(1.0 - w)); }
// sin(u) / u.
auto sinc(double u) -> double { return std::abs(u) < 1e-4 ? 1.0 - u * u / 6.0 : std::sin(u) / u; }

auto closed_characteristic(const FamilyName& f, double t) -> std::optional<Complex> {
    if (f.p.empty()) {
        return std::nullopt;
    }
    const double a = f.p.front();
    const double b = f.p.back();
    const Complex step = expm1_of(kI * t);  // e^(i t) - 1
    if (f.is("normal")) {
        return std::exp(Complex{-0.5 * b * b * t * t, a * t});
    }
    if (f.is("uniform")) {
        return std::exp(kI * (t * std::midpoint(a, b))) * sinc(0.5 * t * (b - a));
    }
    if (f.is("exponential")) {
        return inverse_power(kI * (t / a), 1.0);
    }
    if (f.is("gamma")) {
        return inverse_power(kI * (t * b), a);
    }
    if (f.is("chi_squared")) {
        return inverse_power(2.0 * kI * t, 0.5 * a);
    }
    if (f.is("noncentral_chi_squared")) {
        return std::exp(kI * (b * t) / (1.0 - 2.0 * kI * t)) * inverse_power(2.0 * kI * t, 0.5 * a);
    }
    if (f.is("cauchy")) {
        return std::exp(Complex{-b * std::abs(t), a * t});
    }
    if (f.is("laplace")) {
        return std::exp(kI * (a * t)) / (1.0 + b * b * t * t);
    }
    if (f.is("logistic")) {
        const double u = kPi * b * t;
        return std::exp(kI * (a * t)) * (u == 0.0 ? 1.0 : u / std::sinh(u));
    }
    if (f.is("levy")) {
        return std::exp(kI * (a * t) - std::sqrt(-2.0 * kI * b * t));
    }
    if (f.is("inverse_gaussian")) {
        // b / a (1 - sqrt(1 - w)) with w = 2 i a^2 t / b.
        const Complex w = 2.0 * kI * (a * a * t / b);
        return std::exp(b / a * w / (1.0 + std::sqrt(1.0 - w)));
    }
    if (f.is("bernoulli")) {
        return 1.0 + a * step;
    }
    if (f.is("binomial")) {
        return std::pow(1.0 + b * step, a);
    }
    if (f.is("poisson")) {
        return std::exp(a * step);
    }
    if (f.is("skellam")) {
        return std::exp(a * step + b * std::conj(step));
    }
    if (f.is("geometric")) {
        return a * (step + 1.0) / (a - (1.0 - a) * step);
    }
    if (f.is("negative_binomial")) {
        return std::exp(-a * std::log(1.0 - (1.0 - b) / b * step));
    }
    return std::nullopt;
}

}  // namespace

auto characteristic_value(const Distribution& x, double t) -> Result<std::complex<double>> {
    if (!std::isfinite(t)) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (t == 0.0) {
        return Complex{1.0};
    }
    if (const auto closed = closed_characteristic(family_of(x), t)) {
        return std::isfinite(std::abs(*closed)) ? Result<Complex>{*closed} : make_error<Complex>(MathError::overflow);
    }
    return x.expectation([t](double v) { return std::cos(t * v); }).and_then([&](double re) {
        return x.expectation([t](double v) { return std::sin(t * v); }).transform([re](double im) { return Complex{re, im}; });
    });
}

namespace {

// The least power of two from which the function stays negligible.
auto cutoff(const CharacteristicFunction& phi) -> Result<double> {
    const auto gone = [&](double t) {
        return std::ranges::all_of(std::array{1.0, 1.23, 1.57, 1.91, 2.7}, [&](double s) { return std::abs(phi(s * t)) < 1e-17; });
    };
    double t = 1.0;
    while (!gone(t)) {
        t *= 2.0;
        if (!(t < 1e9)) {
            return make_error<double>(MathError::not_converged);
        }
    }
    while (t > 1e-300 && gone(0.5 * t)) {
        t *= 0.5;
    }
    return t;
}

// The integral of f from 0 to the cutoff.
auto inverted(const RealFunction& f, double end, double absolute, double relative) -> Result<double> {
    QuadratureOptions options{.absolute = absolute, .relative = relative, .max_evaluations = 300'000};
    for (double b = std::ldexp(end, -40); b < end; b *= 2.0) {
        options.breakpoints.push_back(b);
    }
    return integrate_adaptive(f, 0.0, end, options).transform([](const QuadratureResult& r) { return r.value; });
}

// The cutoff, if the oscillation up to there can be followed.
auto usable_cutoff(const CharacteristicFunction& phi, double x) -> Result<double> {
    return finite_or(x, MathError::domain_error).and_then([&](double) { return cutoff(phi); }).and_then([x](double end) {
        // A slowly decaying function is small long before the cutoff, so only its size there matters.
        return std::abs(x) * end < 1e9 ? Result<double>{end} : make_error<double>(MathError::not_converged);
    });
}

}  // namespace

auto density_from_characteristic(const CharacteristicFunction& phi, double x) -> Result<double> {
    return usable_cutoff(phi, x).and_then([&](double end) {
        // The peak of the density is at most the integral of |phi| over pi.
        return inverted([&](double t) { return std::abs(phi(t)); }, end, 0.0, 1e-3).and_then([&](double size) {
            return inverted([&](double t) { return (std::exp(-kI * (t * x)) * phi(t)).real(); }, end, 1e-12 * size, 0.0)
                .transform([](double v) { return v / kPi; });
        });
    });
}
auto cdf_from_characteristic(const CharacteristicFunction& phi, double x) -> Result<double> {
    return usable_cutoff(phi, x).and_then([&](double end) {
        return inverted([&](double t) { return (std::exp(-kI * (t * x)) * phi(t)).imag() / t; }, end, 1e-12, 0.0)
            .transform([](double v) { return std::clamp(0.5 - v / kPi, 0.0, 1.0); });
    });
}

auto mass_from_characteristic(const CharacteristicFunction& phi, std::int64_t k) -> Result<double> {
    // The trapezoidal rule over a period with n points gives P(X = k) plus the probabilities at
    // k + n, k - n, ..., so double n until nothing changes.
    const auto at = static_cast<double>(k);
    const auto average = [&](int n, double shift) {
        double sum = 0.0;
        for (int i = 0; i < n; ++i) {
            const double t = 2.0 * kPi * (i + shift) / n - kPi;
            sum += (std::exp(-kI * (t * at)) * phi(t)).real();
        }
        return sum / n;
    };
    double value = average(64, 0.0);
    if (!std::isfinite(value)) {
        return make_error<double>(MathError::domain_error);
    }
    int settled = 0;
    for (int n = 64; n <= (1 << 18); n *= 2) {
        const double finer = 0.5 * (value + average(n, 0.5));
        settled = std::abs(finer - value) <= 1e-14 ? settled + 1 : 0;
        value = finer;
        if (settled == 3) {
            return std::clamp(value, 0.0, 1.0);
        }
    }
    return make_error<double>(MathError::not_converged);
}

// --- Limit theorems ---

auto central_limit_cdf(const Distribution& x, std::int64_t count, double s) -> Result<BoundedApproximation> {
    if (count < 1 || std::isnan(s)) {
        return make_error<BoundedApproximation>(MathError::domain_error);
    }
    const auto n = static_cast<double>(count);
    return x.mean().and_then([&](double mean) {
        return x.standard_deviation().and_then([&](double sd) -> Result<BoundedApproximation> {
            if (!(sd > 0.0)) {
                return make_error<BoundedApproximation>(MathError::undefined_value);
            }
            // The third moment must exist; its size with absolute values needs a cut at the mean.
            return x.central_moment(3)
                .and_then([&](double) {
                    return piecewise_expectation(x, [=](double v) { return std::pow(std::abs((v - mean) / sd), 3); }, {mean});
                })
                .and_then([&](double third) {
                    return normal_distribution(0.0, 1.0)
                        .and_then([&](const Distribution& z) { return z.cdf((s - n * mean) / (sd * std::sqrt(n))); })
                        .transform([&](double value) {
                            return BoundedApproximation{value, std::min(1.0, 0.4748 * third / std::sqrt(n))};
                        });
                });
        });
    });
}

namespace {

// log of (e^(b s) - e^(a s)) / (s (b - a)), the generating function of a uniform variable.
auto log_uniform_generating(double a, double b, double s) -> double {
    const double u = std::abs(s) * (b - a);
    const double end = s > 0.0 ? b : a;
    return s * end + (u < 1e-9 ? -0.5 * u : std::log(-std::expm1(-u) / u));
}

// log E[exp(-u X)] of a beta variable for large u, by the expansion of the confluent function
// (Abramowitz and Stegun 13.5.1). Empty where its terms do not become negligible.
auto log_beta_generating(double a, double b, double u) -> std::optional<double> {
    double sum = 1.0;
    double term = 1.0;
    for (double n = 0.0; n < 60.0; n += 1.0) {
        const double next = term * (a + n) * (1.0 - b + n) / ((n + 1.0) * u);
        if (!(std::abs(next) <= 0.5 * std::abs(term))) {
            return std::nullopt;
        }
        term = next;
        sum += term;
        if (std::abs(term) < 1e-17 * std::abs(sum)) {
            return std::lgamma(a + b) - std::lgamma(b) - a * std::log(u) + std::log(sum);
        }
    }
    return std::nullopt;
}

// Empty for a family without a closed form here.
auto closed_cumulant(const FamilyName& f, double s) -> std::optional<Result<double>> {
    if (f.p.empty()) {
        return std::nullopt;
    }
    const double a = f.p.front();
    const double b = f.p.back();
    const auto when = [](bool finite, double v) {
        return finite ? finite_or(v, MathError::overflow) : make_error<double>(MathError::undefined_value);
    };
    if (f.is("normal")) {
        return when(true, a * s + 0.5 * b * b * s * s);
    }
    if (f.is("uniform")) {
        return when(true, log_uniform_generating(a, b, s));
    }
    if (f.is("exponential")) {
        return when(s < a, -std::log1p(-s / a));
    }
    if (f.is("gamma")) {
        return when(b * s < 1.0, -a * std::log1p(-b * s));
    }
    if (f.is("chi_squared")) {
        return when(2.0 * s < 1.0, -0.5 * a * std::log1p(-2.0 * s));
    }
    if (f.is("noncentral_chi_squared")) {
        return when(2.0 * s < 1.0, b * s / (1.0 - 2.0 * s) - 0.5 * a * std::log1p(-2.0 * s));
    }
    if (f.is("inverse_gaussian")) {
        const double w = 2.0 * a * a * s / b;
        return when(w <= 1.0, b / a * w / (1.0 + std::sqrt(1.0 - w)));
    }
    if (f.is("laplace")) {
        return when(std::abs(b * s) < 1.0, a * s - std::log1p(-b * b * s * s));
    }
    if (f.is("beta") && std::abs(s) > 50.0) {
        // 1 - X is beta with the parameters exchanged.
        return (s < 0.0 ? log_beta_generating(a, b, -s) : log_beta_generating(b, a, s)).transform([&](double v) {
            return when(true, s < 0.0 ? v : s + v);
        });
    }
    if (f.is("logistic")) {
        const double u = kPi * b * s;
        return when(std::abs(b * s) < 1.0, a * s - (u == 0.0 ? 0.0 : std::log(std::sin(u) / u)));
    }
    if (f.is("gumbel")) {
        return when(b * s < 1.0, a * s + std::lgamma(1.0 - b * s));
    }
    if (f.is("poisson")) {
        return when(true, a * std::expm1(s));
    }
    if (f.is("skellam")) {
        return when(true, a * std::expm1(s) + b * std::expm1(-s));
    }
    if (f.is("bernoulli") || f.is("binomial")) {
        const double n = f.is("binomial") ? a : 1.0;
        // For large s the term p e^s is taken out of the logarithm.
        return when(true, s < 30.0 ? n * std::log1p(b * std::expm1(s)) : n * (s + std::log(b + (1.0 - b) * std::exp(-s))));
    }
    if (f.is("geometric")) {
        return when(s < -std::log1p(-a), s + std::log(a) - std::log1p(-(1.0 - a) * std::exp(s)));
    }
    if (f.is("negative_binomial")) {
        return when(s < -std::log1p(-b), a * (std::log(b) - std::log1p(-(1.0 - b) * std::exp(s))));
    }
    return std::nullopt;
}

}  // namespace

auto cumulant_generating(const Distribution& x, double theta) -> Result<double> {
    if (!std::isfinite(theta)) {
        return make_error<double>(MathError::domain_error);
    }
    if (const auto closed = closed_cumulant(family_of(x), theta)) {
        return *closed;
    }
    const auto [low, high] = x.support();
    if (!low || !high) {
        return make_error<double>(MathError::not_implemented);
    }
    // Written relative to the end where the exponential is largest, so that it stays below 1.
    const double end = theta > 0.0 ? *high : *low;
    return x.expectation([=](double v) { return std::exp(theta * (v - end)); }).and_then([=](double m) {
        return finite_or(theta * end + std::log(m), MathError::not_converged);
    });
}

auto cramer_rate(const Distribution& x, double a) -> Result<double> {
    if (std::isnan(a)) {
        return make_error<double>(MathError::domain_error);
    }
    const auto [low, high] = x.support();
    if (a < low.value_or(-kInf) || a > high.value_or(kInf) || std::isinf(a)) {
        return make_error<double>(MathError::undefined_value);
    }
    if (a == low || a == high) {
        // Only the atom at the end can keep the mean there.
        return x.is_discrete() ? x.log_density(a).transform([](double v) { return -v; })
                               : make_error<double>(MathError::undefined_value);
    }
    return x.mean().and_then([&](double mean) {
        return x.standard_deviation().and_then([&](double sd) -> Result<double> {
            if (a == mean) {
                return cumulant_generating(x, 0.0);
            }
            // The gain is concave in s with the value 0 at 0, and rises towards a.
            const double direction = a > mean ? 1.0 : -1.0;
            std::optional<MathError> failure;
            const auto gain = [&](double s) {
                const auto k = cumulant_generating(x, direction * s);
                if (!k && k.error() != MathError::undefined_value && k.error() != MathError::overflow) {
                    failure = k.error();
                }
                return k ? direction * s * a - *k : -kInf;
            };
            double inner = 0.0;
            // Near an end of the support the best s is about 1 / (distance to it).
            const double room = a > mean ? high.value_or(kInf) - a : a - low.value_or(-kInf);
            double middle = std::max(1.0 / room, 1e-6 * std::min(1.0, std::abs(a - mean) / sd) / sd);
            double outer = 2.0 * middle;
            double best = gain(middle);
            for (double next = gain(0.5 * middle); next > best && middle > 1e-300; next = gain(0.5 * middle)) {
                outer = middle;
                middle *= 0.5;
                best = next;
            }
            inner = 0.5 * middle;
            for (double next = gain(outer); next > best; next = gain(outer)) {
                inner = middle;
                middle = outer;
                outer *= 2.0;
                best = next;
                if (!(outer < 1e300)) {
                    return make_error<double>(MathError::not_converged);
                }
            }
            // Golden section search. An error e of the place costs only e^2 in the value.
            constexpr double kShare = 0.38196601125010515;
            for (int i = 0; i < 200 && outer - inner > 1e-9 * outer; ++i) {
                const bool right = outer - middle > middle - inner;
                const double s = right ? middle + kShare * (outer - middle) : middle - kShare * (middle - inner);
                const double v = gain(s);
                if (v > best) {
                    (right ? inner : outer) = middle;
                    middle = s;
                    best = v;
                } else {
                    (right ? outer : inner) = s;
                }
            }
            return failure ? make_error<double>(*failure) : finite_or(std::max(best, 0.0), MathError::overflow);
        });
    });
}

auto chernoff_mean_bound(const Distribution& x, std::int64_t count, double a) -> Result<double> {
    if (count < 1) {
        return make_error<double>(MathError::domain_error);
    }
    return cramer_rate(x, a).transform([&](double rate) { return std::exp(-static_cast<double>(count) * rate); });
}

}  // namespace nimblecas
