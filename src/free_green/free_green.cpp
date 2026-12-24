// NimbleCAS Green functions in all of space.
// @author Olumuyiwa Oluwasanmi

module nimblecas.free_green;

import std;
import nimblecas.core;
import nimblecas.bessel_complex_order;
import nimblecas.hypergeometric_functions;
import nimblecas.linear_systems;
import nimblecas.quadrature;
import nimblecas.railway;
import nimblecas.special;
import nimblecas.widefloat;

namespace nimblecas::green {
namespace {

using Z = std::complex<double>;
constexpr double kPi = std::numbers::pi;

auto require(bool condition, MathError error = MathError::domain_error) -> Result<void> { return condition ? Result<void>{} : std::unexpected(error); }
auto good(int n, double r) -> bool { return n >= 1 && n <= 100 && r >= 0.0 && std::isfinite(r); }
auto finite(double v) -> Result<double> { return require(std::isfinite(v), MathError::overflow).transform([&] { return v; }); }
auto finite(Z v) -> Result<Z> { return require(std::isfinite(v.real()) && std::isfinite(v.imag()), MathError::overflow).transform([&] { return v; }); }
// Of a positive number that is known by its logarithm.
auto exp_of(double log) -> Result<double> { return finite(std::exp(log)); }

// (2 pi)^(-n/2) (k / r)^m K_m(k r) with m = n/2 - power, by numbers with a wide range.
auto wide_kernel(int n, double order, Z sigma, double r) -> WideBall {
    WideComplex kappa = wide_sqrt(WideComplex{sigma});
    if (sigma.imag() == 0.0 && sigma.real() < 0.0) {
        kappa = kappa.conj();  // outgoing
    }
    const WideComplex m{WideReal{order}};
    const WideReal two_pi = wide_pi() * WideReal{2.0};
    const WideComplex half{WideReal{-0.5 * n}};
    return ball_pow(WideComplex{two_pi}, half) * ball_pow(kappa / WideComplex{WideReal{r}}, m) * ball_bessel_k(m, kappa * WideComplex{WideReal{r}});
}

auto good_medium(int n, const WaveMedium& m, double t, double r) -> bool {
    return good(n, r) && n <= 3 && m.speed > 0.0 && std::isfinite(m.speed) && m.damping >= 0.0 && std::isfinite(m.damping) && std::isfinite(m.mass) && std::isfinite(t) && (n == 1 || r > 0.0);
}
// The part of the kernel inside of the cone, for the root xi of c^2 t^2 - r^2 > 0.
auto inside_of_cone(int n, const WaveMedium& medium, double t, double xi) -> Result<double> {
    const double c = medium.speed;
    // exp(-rate t) takes out the damping, and leaves the square m of a wave number.
    const double decay = std::exp(-medium.damping * c * c / 2.0 * t);
    const double half = medium.damping * c / 2.0;
    const double m = medium.mass - half * half;
    const double z = std::sqrt(std::abs(m)) * xi;
    const auto bessel = [&](double order) { return m < 0.0 ? bessel_i(order, z) : bessel_j(order, z); };
    const auto kernel = [&]() -> Result<double> {
        if (n == 1) {
            return bessel(0.0).transform([&](double b) { return c / 2.0 * b * decay; });
        }
        if (n == 2) {
            return xi == 0.0 ? 0.0 : c / (2.0 * kPi * xi) * (m < 0.0 ? std::cosh(z) : std::cos(z)) * decay;
        }
        if (z < 1e-8) {  // the limit of J_1(z) / z
            return -c * m / (8.0 * kPi) * decay;
        }
        return bessel(1.0).transform([&](double b) { return (m < 0.0 ? 1.0 : -1.0) * c * std::sqrt(std::abs(m)) / (4.0 * kPi * xi) * b * decay; });
    };
    return kernel().and_then([](double v) { return finite(v); });
}

}  // namespace

auto laplace_free(int n, double r) -> Result<double> {
    return require(good(n, r) && (n == 1 || r > 0.0)).and_then([&]() -> Result<double> {
        if (n == 1) {
            return -r / 2.0;
        }
        if (n == 2) {
            return -std::log(r) / (2.0 * kPi);
        }
        // Gamma(n/2 - 1) / (4 pi^(n/2) r^(n-2))
        return exp_of(std::lgamma(n / 2.0 - 1.0) - std::log(4.0) - n / 2.0 * std::log(kPi) - (n - 2.0) * std::log(r));
    });
}

auto helmholtz_free(int n, Z sigma, double r) -> Result<Z> {
    if (sigma == 0.0) {
        return laplace_free(n, r).transform([](double v) { return Z{v}; });
    }
    return require(good(n, r) && (n == 1 || r > 0.0) && std::isfinite(sigma.real()) && std::isfinite(sigma.imag())).and_then([&]() -> Result<Z> {
        const bool wave = sigma.imag() == 0.0 && sigma.real() < 0.0;
        const Z kappa = wave ? Z{0.0, -std::sqrt(-sigma.real())} : std::sqrt(sigma);
        if (n == 1) {
            return finite(std::exp(-kappa * r) / (2.0 * kappa));
        }
        if (n == 3) {
            return finite(std::exp(-kappa * r) / (4.0 * kPi * r));
        }
        if (n == 2 && wave) {  // i/4 H_0(k r)
            return hankel_1(0.0, -kappa.imag() * r).transform([](Z h) { return Z{0.0, 0.25} * h; });
        }
        if (n == 2 && sigma.imag() == 0.0 && kappa.real() * r < 600.0) {
            return bessel_k(0.0, kappa.real() * r).transform([](double k) { return Z{k / (2.0 * kPi)}; });
        }
        if (n == 2 && kappa.real() * r < 600.0) {
            return complex_bessel_k(0.0, kappa * r).transform([](Z k) { return k / (2.0 * kPi); });
        }
        return wide_kernel(n, n / 2.0 - 1.0, sigma, r).rounded();
    });
}

auto resolvent_power_free(int n, double power, double sigma, double r) -> Result<double> {
    return require(good(n, r) && power > 0.0 && sigma > 0.0 && power <= 1000.0 && std::isfinite(sigma) && (r > 0.0 || 2.0 * power > n)).and_then([&]() -> Result<double> {
        const double half = n / 2.0;
        if (r == 0.0) {  // Gamma(p - n/2) / ((4 pi)^(n/2) Gamma(p)) sigma^(n/2 - p)
            return exp_of(std::lgamma(power - half) - std::lgamma(power) - half * std::log(4.0 * kPi) + (half - power) * std::log(sigma));
        }
        // (2 pi)^(-n/2) 2^(1-p) / Gamma(p) (k / r)^(n/2 - p) K_(n/2 - p)(k r)
        const WideComplex p{WideReal{power}};
        return (wide_kernel(n, half - power, sigma, r) * ball_pow(WideComplex{WideReal{2.0}}, WideComplex{WideReal{1.0}} - p) * ball_reciprocal_gamma(p)).rounded_real();
    });
}

auto riesz_free(int n, double alpha, double r) -> Result<double> {
    return require(good(n, r) && r > 0.0 && alpha > 0.0 && alpha < n).and_then([&] {
        return exp_of(std::lgamma((n - alpha) / 2.0) - std::lgamma(alpha / 2.0) - alpha * std::numbers::ln2 - n / 2.0 * std::log(kPi) + (alpha - n) * std::log(r));
    });
}

auto biharmonic_free(int n, double r) -> Result<double> {
    return require(good(n, r) && (n <= 3 || r > 0.0)).and_then([&]() -> Result<double> {
        switch (n) {
            case 1: return finite(r * r * r / 12.0);
            case 2: return r == 0.0 ? Result<double>{0.0} : finite(r * r * std::log(r) / (8.0 * kPi));
            case 3: return -r / (8.0 * kPi);
            case 4: return -std::log(r) / (8.0 * kPi * kPi);
            // The Laplacian of r^(4-n) is 2 (4 - n) r^(2-n).
            default: return exp_of(std::lgamma(n / 2.0 - 1.0) - std::log(4.0) - n / 2.0 * std::log(kPi) - std::log(2.0 * (n - 4.0)) - (n - 4.0) * std::log(r));
        }
    });
}

auto heat_free(int n, double diffusivity, double t, double r) -> Result<double> {
    return require(good(n, r) && diffusivity > 0.0 && std::isfinite(diffusivity) && std::isfinite(t) && (t != 0.0 || r > 0.0)).and_then([&]() -> Result<double> {
        const double spread = 4.0 * diffusivity * t;
        return t <= 0.0 ? Result<double>{0.0} : exp_of(-r * r / spread - n / 2.0 * std::log(kPi * spread));
    });
}

auto schroedinger_free(int n, double a, double t, double r) -> Result<Z> {
    return require(good(n, r) && a > 0.0 && std::isfinite(a) && t != 0.0 && std::isfinite(t)).and_then([&] {
        // (4 pi i a t)^(-n/2) exp(i r^2 / (4 a t))
        const double spread = 4.0 * a * std::abs(t);
        const double phase = r * r / spread - n * kPi / 4.0;
        return finite(std::pow(kPi * spread, -n / 2.0) * Z{std::cos(phase), t > 0.0 ? std::sin(phase) : -std::sin(phase)});
    });
}

auto wave_free(int n, const WaveMedium& medium, double t, double r) -> Result<RetardedValue> {
    const double c = medium.speed;
    return require(good_medium(n, medium, t, r)).and_then([&]() -> Result<RetardedValue> {
        const double shell = n == 3 ? std::exp(-medium.damping * c * r / 2.0) / (4.0 * kPi * r) : 0.0;
        const double front = c * t;
        if (!(r < front) || t <= 0.0) {
            return RetardedValue{.shell = shell, .inside = 0.0};
        }
        return inside_of_cone(n, medium, t, std::sqrt((front - r) * (front + r))).transform([&](double inside) { return RetardedValue{.shell = shell, .inside = inside}; });
    });
}

auto wave_of_source(int n, const WaveMedium& medium, const std::function<double(double)>& q, double t, double r) -> Result<double> {
    return require(q && good_medium(n, medium, t, r)).and_then([&]() -> Result<double> {
        const double delay = r / medium.speed;
        if (t <= delay) {
            return 0.0;
        }
        // The age of a signal is delay cosh(u), so that the square root of the cone is r sinh(u) without a difference. At the source it is t u.
        const double most = delay > 0.0 ? std::acosh(std::max(1.0, t / delay)) : 1.0;
        std::optional<MathError> failed;
        const auto integrand = [&](double u) {
            const double age = delay > 0.0 ? delay * std::cosh(u) : t * u;
            const double xi = delay > 0.0 ? r * std::sinh(u) : medium.speed * age;
            const double measure = delay > 0.0 ? delay * std::sinh(u) : t;
            const auto g = inside_of_cone(n, medium, age, xi);
            std::ignore = g.or_else([&](MathError e) -> Result<double> {
                failed = e;
                return std::unexpected(e);
            });
            return g.value_or(0.0) * q(t - age) * measure;
        };
        const auto inside = integrate_adaptive(integrand, 0.0, most, {.absolute = 1e-13, .relative = 1e-11});
        return failed ? Result<double>{std::unexpected(*failed)} : zip_results(wave_free(n, medium, t, r), inside).and_then(unpacked([&](const RetardedValue& g, const QuadratureResult& v) { return finite((g.shell > 0.0 ? g.shell * q(t - delay) : 0.0) + v.value); }));
    });
}

auto advection_free(double diffusivity, std::span<const double> velocity, double sigma, std::span<const double> x) -> Result<double> {
    return require(diffusivity > 0.0 && std::isfinite(diffusivity) && velocity.size() == x.size() && !x.empty() && x.size() <= 100 && std::isfinite(sigma)).and_then([&] {
        const double along = std::inner_product(x.begin(), x.end(), velocity.begin(), 0.0) / (2.0 * diffusivity);
        const double speed = std::sqrt(std::inner_product(velocity.begin(), velocity.end(), velocity.begin(), 0.0));
        const double r = std::sqrt(std::inner_product(x.begin(), x.end(), x.begin(), 0.0));
        const double shifted = sigma / diffusivity + (speed / (2.0 * diffusivity)) * (speed / (2.0 * diffusivity));
        return require(std::isfinite(along) && std::isfinite(shifted) && shifted >= 0.0).and_then([&]() -> Result<double> {
            const int n = static_cast<int>(x.size());
            // Downstream the exponentials nearly cancel, so they are joined before they are taken.
            const double k = std::sqrt(shifted);
            if (n == 3) {
                return require(r > 0.0).and_then([&] { return finite(std::exp(along - k * r) / (4.0 * kPi * r * diffusivity)); });
            }
            if (n == 1 && shifted > 0.0) {
                return finite(std::exp(along - k * r) / (2.0 * k * diffusivity));
            }
            if (shifted == 0.0) {
                return laplace_free(n, r).and_then([&](double g) { return finite(g * std::exp(along) / diffusivity); });
            }
            return require(r > 0.0).and_then([&] { return (wide_kernel(n, n / 2.0 - 1.0, shifted, r) * ball_exp(WideComplex{WideReal{along}})).rounded_real(); }).and_then([&](double g) { return finite(g / diffusivity); });
        });
    });
}

auto anisotropic_free(const lti::RealMatrix& a, Z sigma, std::span<const double> x) -> Result<Z> {
    const std::size_t n = x.size();
    return require(n >= 1 && n <= 100 && a.rows == n && a.cols == n && a.values.size() == n * n).and_then([&] {
        const auto entry = [&](std::size_t i, std::size_t j) {
            const std::size_t at = i * n + j;
            return a.values[at];
        };
        // A = l l^T, and y = l^-1 x has the length that replaces r.
        std::vector<std::vector<double>> l;
        std::vector<double> y;
        double log_determinant = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            std::vector<double> row;
            for (std::size_t j = 0; j < i; ++j) {
                const std::vector<double>& other = l[j];
                const double sum = std::inner_product(row.begin(), row.end(), other.begin(), 0.0);
                if (std::abs(entry(i, j) - entry(j, i)) > 1e-12 * (std::abs(entry(i, j)) + std::abs(entry(j, i)))) {
                    return Result<Z>{std::unexpected(MathError::domain_error)};
                }
                row.push_back((entry(i, j) - sum) / other.back());
            }
            const double rest = entry(i, i) - std::inner_product(row.begin(), row.end(), row.begin(), 0.0);
            if (!(rest > 0.0) || !std::isfinite(rest)) {
                return Result<Z>{std::unexpected(MathError::domain_error)};
            }
            const double root = std::sqrt(rest);
            y.push_back((x[i] - std::inner_product(row.begin(), row.end(), y.begin(), 0.0)) / root);
            row.push_back(root);
            l.push_back(std::move(row));
            log_determinant += std::log(rest);
        }
        const double r = std::sqrt(std::inner_product(y.begin(), y.end(), y.begin(), 0.0));
        return helmholtz_free(static_cast<int>(n), sigma, r).and_then([&](Z g) { return finite(g * std::exp(-log_determinant / 2.0)); });
    });
}

}  // namespace nimblecas::green
