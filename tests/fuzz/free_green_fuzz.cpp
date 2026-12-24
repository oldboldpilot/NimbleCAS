// Fuzz tests for nimblecas.free_green (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The kernels of n and n + 2 dimensions are bound by a derivative, static ones are integrals of the heat kernel over the time, and the
// answer to a growing source is that of the static equation with the wave number of its growth.

import std;
import nimblecas.core;
import nimblecas.free_green;
import nimblecas.fuzz;
import nimblecas.linear_systems;
import nimblecas.quadrature;
import nimblecas.railway;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;
constexpr double kPi = std::numbers::pi;

auto verdict(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto close(const Result<Z>& a, const Result<Z>& b, double error, std::string_view what) -> fuzz::Verdict {
    return zip_results(a, b).transform(unpacked([&](Z x, Z y) { return verdict(std::abs(x - y) <= error * (std::abs(x) + std::abs(y)), std::format("{}: {} and {}", what, x.real(), y.real())); })).value_or(fuzz::Verdict{"an error where a value was due"});
}
auto as_complex(const Result<double>& v) -> Result<Z> { return v.transform([](double x) { return Z{x}; }); }
// The derivative by differences of the eighth order.
auto slope(const std::function<Result<Z>(double)>& f, double r) -> Result<Z> {
    const double h = 0.003 * r;
    return try_fold(std::views::enumerate(std::array{4.0 / 5, -1.0 / 5, 4.0 / 105, -1.0 / 280}), Z{}, [&](Z sum, const auto& entry) {
        const auto& [k, w] = entry;
        const double step = h * static_cast<double>(k + 1);
        return zip_results(f(r + step), f(r - step)).transform(unpacked([&](Z a, Z b) { return sum + w * (a - b) / h; }));
    });
}

auto two_more_dimensions(std::int64_t n, double r, double size, double angle) -> fuzz::Verdict {
    const int m = static_cast<int>(n);
    const Z sigma = std::polar(size, angle);
    const auto step = [&](const auto& f, std::string_view what, double error = 1e-10) { return close(slope([&](double x) { return f(m, x); }, r), f(m + 2, r).transform([&](Z v) { return -2 * kPi * r * v; }), error, what); };
    for (const auto& v : {step([](int k, double x) { return as_complex(laplace_free(k, x)); }, "Laplace"), step([&](int k, double x) { return helmholtz_free(k, sigma, x); }, "Helmholtz"), step([&](int k, double x) { return helmholtz_free(k, -size, x); }, "waves"),
                          step([&](int k, double x) { return as_complex(heat_free(k, 0.7, size + 2, x)); }, "heat", 1e-8), step([&](int k, double x) { return schroedinger_free(k, 0.7, size + 2, x); }, "Schroedinger", 1e-7), step([](int k, double x) { return as_complex(resolvent_power_free(k, 1.75, 0.8, x)); }, "powers")}) {
        if (v) {
            return v;
        }
    }
    // The biharmonic kernels, where the plane and four dimensions have constants of their own; and that of Riesz.
    if (m != 2) {
        if (const auto v = step([](int k, double x) { return as_complex(biharmonic_free(k, x)); }, "biharmonic")) {
            return v;
        }
    }
    return step([](int k, double x) { return as_complex(riesz_free(k, 0.9, x)); }, "Riesz");
}

auto over_the_time(std::int64_t n, double r, double sigma, double power) -> fuzz::Verdict {
    const int m = static_cast<int>(n);
    // With t = exp(u); each integrand falls faster than an exponential at both ends.
    const auto integral = [&](double p, double s) {
        return integrate_adaptive([&](double u) {
            const double t = std::exp(u);
            return heat_free(m, 1.0, t, r).value_or(0.0) * std::pow(t, p) * std::exp(-s * t);
        }, -40.0, 40.0 / (s > 0.0 ? 1.0 : std::min(1.0, m / 2.0 - p)), {.absolute = 0.0, .relative = 1e-11, .breakpoints = {-10.0, -3.0, 0.0, 3.0, 10.0}}).transform([&](const QuadratureResult& v) { return Z{v.value / std::tgamma(p)}; });
    };
    if (const auto v = close(integral(1.0, sigma), helmholtz_free(m, sigma, r), 1e-10, "the resolvent")) {
        return v;
    }
    if (const auto v = close(integral(power, sigma), as_complex(resolvent_power_free(m, power, sigma, r)), 1e-10, "a power of it")) {
        return v;
    }
    const double alpha = m * 0.45;
    return close(integral(alpha / 2, 0.0), as_complex(riesz_free(m, alpha, r)), 1e-7, "Riesz");
}

// Only the growing part is left: u = exp(s t) G with -Delta + s^2 / c^2 + damping s + mass.
auto growing_source(std::int64_t n, double r, double c, double damping, double mass) -> fuzz::Verdict {
    const int m = static_cast<int>(n);
    const double s = 2 * c * (1 + std::sqrt(std::abs(mass)));
    const double t = r / c + 40 / s;
    const auto field = wave_of_source(m, {.speed = c, .damping = damping, .mass = mass}, [&](double u) { return std::exp(s * (u - t)); }, t, r);
    return close(as_complex(field), helmholtz_free(m, s * s / (c * c) + damping * s + mass, r), 1e-8, "a growing source");
}

// A turned and stretched space: G(x) = |det M| G_0(M x) with A^-1 = M^T M.
auto turned(double r, double angle, double stretch, double sigma) -> fuzz::Verdict {
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    const double k = stretch * stretch;
    // A = R diag(k, 1) R^T, and x = R (r, 0).
    const lti::RealMatrix a{2, 2, {k * c * c + s * s, (k - 1) * c * s, (k - 1) * c * s, k * s * s + c * c}};
    if (const auto v = close(anisotropic_free(a, sigma, std::array{r * c, r * s}), helmholtz_free(2, sigma, r / stretch).transform([&](Z g) { return g / stretch; }), 1e-12, "a stretched plane")) {
        return v;
    }
    // A stream along x: against it the factor is exp(-v r / D) of that along it.
    const auto along = advection_free(stretch, std::array{1.5}, sigma, std::array{r});
    const auto against = advection_free(stretch, std::array{1.5}, sigma, std::array{-r});
    return close(as_complex(along.transform([&](double g) { return g * std::exp(-1.5 * r / stretch); })), as_complex(against), 1e-12, "a stream");
}

}  // namespace

auto main() -> int {
    const auto dimensions = fuzz::integers(1, 6);
    const auto any_dimension = fuzz::integers(0, 101);
    const auto length = fuzz::magnitudes(-1, 0.7, false);
    const auto number = fuzz::mixed(fuzz::magnitudes(-3, 2, false), fuzz::any_real(), 0.3);
    return fuzz::Suite("nimblecas.free_green", 80)
        .function("laplace_free", [](std::int64_t n, double r) { return laplace_free(static_cast<int>(n), r); }, any_dimension, number)
        .function("helmholtz_free", [](std::int64_t n, double a, double b, double r) { return helmholtz_free(static_cast<int>(n), {a, b}, r); }, any_dimension, number, number, number)
        .function("resolvent_power_free", [](std::int64_t n, double p, double s, double r) { return resolvent_power_free(static_cast<int>(n), p, s, r); }, any_dimension, number, number, number)
        .function("riesz_free", [](std::int64_t n, double a, double r) { return riesz_free(static_cast<int>(n), a, r); }, any_dimension, number, number)
        .function("biharmonic_free", [](std::int64_t n, double r) { return biharmonic_free(static_cast<int>(n), r); }, any_dimension, number)
        .function("heat_free", [](std::int64_t n, double d, double t, double r) { return heat_free(static_cast<int>(n), d, t, r); }, any_dimension, number, number, number)
        .function("schroedinger_free", [](std::int64_t n, double a, double t, double r) { return schroedinger_free(static_cast<int>(n), a, t, r); }, any_dimension, number, number, number)
        .function("wave_free", [](std::int64_t n, double c, double g, double m, double t, double r) { return wave_free(static_cast<int>(n), {c, g, m}, t, r).transform([](const RetardedValue& v) { return v.inside; }); }, fuzz::integers(1, 4), number, number, number, number, number)
        .function("wave_of_source", [](std::int64_t n, double c, double t, double r) { return wave_of_source(static_cast<int>(n), {.speed = c}, [](double u) { return u; }, t, r); }, fuzz::integers(1, 4), number, number, number)
        .function("advection_free", [](double d, double v, double s, double x) { return advection_free(d, std::array{v, 0.0}, s, std::array{x, 0.5}); }, number, number, number, number)
        .function("anisotropic_free", [](double a, double b, double s, double x) { return anisotropic_free({2, 2, {a, b, b, 1.0}}, s, std::array{x, 0.5}); }, number, number, number, number)
        .law("two_more_dimensions", two_more_dimensions, dimensions, length, fuzz::magnitudes(-1, 0.7, false), fuzz::reals(-3.1, 3.1))
        .law("over_the_time", over_the_time, dimensions, length, length, fuzz::reals(0.3, 4.0))
        .law("growing_source", growing_source, fuzz::integers(1, 3), length, length, fuzz::reals(0.0, 3.0), fuzz::reals(-2.0, 3.0))
        .law("turned", turned, length, fuzz::reals(-3.0, 3.0), fuzz::reals(0.3, 3.0), length)
        .run();
}
