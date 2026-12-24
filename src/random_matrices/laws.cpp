// Laws in closed form for nimblecas.random_matrices.
// @author Olumuyiwa Oluwasanmi

module nimblecas.random_matrices;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.statbase;

namespace nimblecas {
namespace {

constexpr double kPi = std::numbers::pi;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> { return make_error<T>(e); }
auto finite(double v) -> Result<double> { return std::isfinite(v) ? Result<double>{v} : fail<double>(MathError::overflow); }
auto positive(double v) -> bool { return std::isfinite(v) && v > 0.0; }

// The angle t in [0, pi] with increasing(t) = goal, by bisection down to neighbouring doubles.
template <class F>
auto angle_of(double goal, F increasing) -> double {
    double low = 0.0;
    double high = kPi;
    for (double mid = 0.5 * kPi; low < mid && mid < high; mid = 0.5 * (low + high)) {
        (increasing(mid) < goal ? low : high) = mid;
    }
    return high;
}

// The part of the semicircle that ends at the angle t from its edge: (t - sin(t) cos(t)) / pi.
auto cap(double t) -> double {
    if (t > 0.5) {
        return (t - std::sin(t) * std::cos(t)) / kPi;
    }
    // t - sin(2t) / 2 = sum of (-1)^(k+1) (2t)^(2k+1) / (2 (2k+1)!) from k = 1.
    const double x = 4.0 * t * t;
    double term = 2.0 * t;
    double sum = 0.0;
    for (double k = 1.0; k < 12.0; ++k) {
        term *= -x / (2.0 * k * (2.0 * k + 1.0));
        sum -= 0.5 * term;
    }
    return sum / kPi;
}

// Marchenko and Pastur with a ratio c <= 1 and x = 1 + c - 2 q cos(t), q = sqrt(c): the integral of the density is
// (2 / pi) (t / 2 + (q sin(t) - (1 - c) psi) / (2 c)) with psi = atan2(q sin(t), 1 - q cos(t)) = sum q^k sin(k t) / k.
auto bulk(double t, double q) -> double {
    const double c = q * q;
    double inner = 0.0;
    if (q < 0.25) {
        double power = 1.0;           // q^(k - 2)
        double psi = q * std::sin(t);
        for (double k = 2.0; k < 32.0; ++k) {
            const double term = power * std::sin(k * t) / k;
            inner -= 0.5 * term;
            psi += c * term;
            power *= q;
        }
        inner += 0.5 * psi;
    } else {
        inner = (q * std::sin(t) - (1.0 - c) * std::atan2(q * std::sin(t), 1.0 - q * std::cos(t))) / (2.0 * c);
    }
    return std::clamp(2.0 / kPi * (0.5 * t + inner), 0.0, 1.0);
}

}  // namespace

auto semicircle_law(double x, double variance) -> Result<SpectralLaw> {
    if (!std::isfinite(x) || !positive(variance)) {
        return fail<SpectralLaw>();
    }
    const double radius = 2.0 * std::sqrt(variance);
    const double u = x / radius;
    if (std::abs(u) >= 1.0) {
        return SpectralLaw{.density = 0.0, .cdf = u < 0.0 ? 0.0 : 1.0};
    }
    const double height = std::sqrt((1.0 - u) * (1.0 + u));
    const double below = cap(std::atan2(height, std::abs(u)));
    return finite(2.0 * height / kPi / radius).transform([&](double density) { return SpectralLaw{.density = density, .cdf = u < 0.0 ? below : 1.0 - below}; });
}
auto semicircle_quantile(double p, double variance) -> Result<double> {
    if (!(p >= 0.0 && p <= 1.0) || !positive(variance)) {
        return fail<double>();
    }
    const double tail = std::min(p, 1.0 - p);
    const double u = tail == 0.5 ? 0.0 : std::cos(angle_of(tail, cap));
    return 2.0 * std::sqrt(variance) * (p < 0.5 ? -u : u);
}

auto marchenko_pastur_law(double x, double ratio, double variance) -> Result<SpectralLaw> {
    if (!std::isfinite(x) || !positive(ratio) || !positive(variance)) {
        return fail<SpectralLaw>();
    }
    // For a ratio above 1 the part away from 0 is, over the ratio, the law of the ratio 1 / c, and has the probability 1 / c.
    const bool wide = ratio > 1.0;
    const double share = wide ? 1.0 / ratio : 1.0;
    const double c = wide ? share : ratio;
    const double unit = wide ? variance * ratio : variance;
    if (!positive(c) || !positive(unit)) {
        return fail<SpectralLaw>(MathError::overflow);
    }
    const double at_zero = x >= 0.0 ? 1.0 - share : 0.0;
    const double q = std::sqrt(c);
    const double y = x / unit;
    const double low = (1.0 - q) * (1.0 - q);
    const double high = (1.0 + q) * (1.0 + q);
    if (y <= low || y >= high) {
        return SpectralLaw{.density = 0.0, .cdf = y <= low ? at_zero : 1.0};
    }
    const double root = std::sqrt((high - y) * (y - low));
    const double t = 2.0 * std::atan2(std::sqrt(y - low), std::sqrt(high - y));
    return finite(share * root / (2.0 * kPi * c * y) / unit).transform([&](double density) { return SpectralLaw{.density = density, .cdf = at_zero + share * bulk(t, q)}; });
}
auto marchenko_pastur_quantile(double p, double ratio, double variance) -> Result<double> {
    if (!(p >= 0.0 && p <= 1.0) || !positive(ratio) || !positive(variance)) {
        return fail<double>();
    }
    const bool wide = ratio > 1.0;
    const double share = wide ? 1.0 / ratio : 1.0;
    const double q = std::sqrt(wide ? share : ratio);
    if (wide && p <= 1.0 - share) {
        return 0.0;
    }
    const double goal = 1.0 - (1.0 - p) / share;
    const double t = p == 1.0 ? kPi : angle_of(goal, [&](double angle) { return bulk(angle, q); });
    const double s = std::sin(0.5 * t);
    return finite(variance * (wide ? ratio : 1.0) * ((1.0 - q) * (1.0 - q) + 4.0 * q * s * s));
}

auto gaussian_unitary_density(std::size_t n, double x) -> Result<double> {
    if (n == 0 || !std::isfinite(x)) {
        return fail<double>();
    }
    if (n > 100'000) {
        return fail<double>(MathError::not_implemented);
    }
    if (std::abs(x) > 1e4) {
        return 0.0;  // far beyond the edge at 2 sqrt(n) <= 633
    }
    // The sum of the squares of the first n normalized Hermite functions, whose common factor is kept as a logarithm.
    double before = 0.0;
    double now = 1.0;
    double sum = 0.0;
    double log_factor = -0.25 * x * x - 0.25 * std::log(2.0 * kPi);
    for (std::size_t k = 0; k < n; ++k) {
        sum += now * now;
        const double next = (x * now - std::sqrt(static_cast<double>(k)) * before) / std::sqrt(static_cast<double>(k + 1));
        before = now;
        now = next;
        const double size = std::max(std::abs(now), std::abs(before));
        if (size > 1e100) {
            before /= size;
            now /= size;
            sum = sum / size / size;
            log_factor += std::log(size);
        }
    }
    return std::exp(2.0 * log_factor + std::log(sum));
}

auto edge_variable(int beta, std::size_t n, double largest) -> Result<double> {
    if ((beta != 1 && beta != 2 && beta != 4) || n == 0 || !std::isfinite(largest)) {
        return fail<double>();
    }
    const double size = static_cast<double>(n);
    return finite((beta == 4 ? std::pow(2.0, 1.0 / 6.0) : 1.0) * std::pow(size, 1.0 / 6.0) * (largest - 2.0 * std::sqrt(size)));
}

auto largest_eigenvalue_test(double largest, std::size_t rows, std::size_t columns, double variance) -> Result<LargestEigenvalueTest> {
    if (!(largest >= 0.0) || !std::isfinite(largest) || rows < 2 || columns == 0 || !positive(variance)) {
        return fail<LargestEigenvalueTest>();
    }
    const double a = std::sqrt(static_cast<double>(rows - 1));
    const double b = std::sqrt(static_cast<double>(columns));
    const double center = (a + b) * (a + b);
    const double spread = (a + b) * std::cbrt(1.0 / a + 1.0 / b);
    return finite((largest / variance - center) / spread).and_then([](double s) {
        return tracy_widom_law(1, s).transform([&](const EdgeLaw& law) { return LargestEigenvalueTest{.statistic = s, .p_value = law.survival}; });
    });
}

auto wigner_surmise(double beta, double s) -> Result<double> {
    if (!(beta > 0.0 && beta <= 1e6) || !(s >= 0.0) || !std::isfinite(s)) {
        return fail<double>();
    }
    if (s == 0.0) {
        return 0.0;
    }
    // With h = (beta + 1) / 2, g = Gamma(h + 1/2) / Gamma(h) and u = (g s)^2 the density is 2 / s times u^h exp(-u) / Gamma(h).
    const double h = 0.5 * (beta + 1.0);
    const double log_g = h * std::log1p(0.5 / h) - 0.5 + 0.5 * std::log(h) + log_gamma_correction(h + 0.5) - log_gamma_correction(h);
    const double root = std::exp(log_g) * s / std::sqrt(h);  // sqrt(u / h)
    const double excess = (root - 1.0) * (root + 1.0);
    return finite(2.0 / s * std::sqrt(h / (2.0 * kPi)) * std::exp(h * (2.0 * std::log(root) - excess) - log_gamma_correction(h)));
}

auto mean_spacing_ratio(std::span<const double> levels) -> Result<double> {
    if (levels.size() < 3 || !std::ranges::all_of(levels, [](double v) { return std::isfinite(v); })) {
        return fail<double>();
    }
    std::vector<double> x(levels.begin(), levels.end());
    std::ranges::sort(x);
    if (!std::isfinite(x.back() - x.front())) {
        return fail<double>(MathError::overflow);
    }
    const auto ratio = [&](std::size_t i) {
        const std::size_t middle = i - 1;
        const std::size_t first = i - 2;
        const double a = x[middle] - x[first];
        const double b = x[i] - x[middle];
        return std::max(a, b) > 0.0 ? Result<double>{std::min(a, b) / std::max(a, b)} : fail<double>(MathError::undefined_value);
    };
    return try_transform(std::views::iota(std::size_t{2}, x.size()), ratio).and_then([](const std::vector<double>& ratios) { return real_mean(ratios); });
}

}  // namespace nimblecas
