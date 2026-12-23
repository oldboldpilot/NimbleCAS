// Fuzz tests for nimblecas.heun_functions (Code Policy Rule 76).
// The laws are Heun's equation by differences, the transformation of the factor (1 - z)^(1 - delta), and
// the functions Hf and Hp as cases of Hl.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.heun_functions;
import nimblecas.fuzz;

using namespace nimblecas;
using Complex = std::complex<double>;

namespace {

[[maybe_unused]] constexpr Complex kI{0.0, 1.0};
[[maybe_unused]] constexpr double kPi = std::numbers::pi;
auto value(const Result<Complex>& v) -> Complex { return v.value_or(Complex{std::nan("")}); }
// The terms add up to 0, relative to the largest; without a value of one of them there is nothing to compare.
auto cancels(std::initializer_list<Complex> terms, double tolerance, std::string_view what) -> fuzz::Verdict {
    const Complex sum = std::ranges::fold_left(terms, Complex{}, std::plus{});
    const double scale = std::ranges::fold_left(terms, 0.0, [](double m, Complex v) { return std::max(m, std::abs(v)); });
    if (!std::isfinite(std::abs(sum)) || scale > 1e290 || scale < 1e-280) {
        return fuzz::skip();
    }
    return std::abs(sum) <= tolerance * scale ? fuzz::pass() : fuzz::Verdict{std::format("{}: {} for terms of {}", what, std::abs(sum), scale)};
}
// The first of two verdicts that is a failure; one that passes counts before one that had nothing to compare.
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}
[[maybe_unused]] auto reciprocal_gamma(Complex z) -> Complex { return value(ball_reciprocal_gamma(WideComplex{z}).rounded()); }
// z^a with the values from above on the cut.
[[maybe_unused]] auto power(Complex z, Complex a) -> Complex { return value(ball_pow(WideComplex{z}, WideComplex{a}).rounded()); }

// First and second derivative by central differences of order 8 and 9 points, with an error of about
// 1e-14 (step rate)^-2 + (step rate)^8 of the size of f, for a function that changes with the given rate.
template <class F>
auto differences(F f, Complex x, Complex step) -> std::array<Complex, 3> {
    constexpr std::array first{4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0};
    constexpr std::array second{8.0 / 5.0, -1.0 / 5.0, 8.0 / 315.0, -1.0 / 560.0};
    const Complex here = f(x);
    std::array<Complex, 3> out{here, 0.0, -205.0 / 72.0 * here};
    auto& [value, slope, curve] = out;
    for (const auto& [k, a, b] : std::views::zip(std::array{1.0, 2.0, 3.0, 4.0}, first, second)) {
        const Complex up = f(x + k * step);
        const Complex down = f(x - k * step);
        slope += a * (up - down);
        curve += b * (up + down);
    }
    slope /= step;
    curve /= step * step;
    return out;
}
auto real(const Result<double>& r) -> double { return r.value_or(std::nan("")); }
auto near(Complex a, Complex b, double tolerance, std::string_view what) -> fuzz::Verdict {
    if (!std::isfinite(std::abs(a)) || !std::isfinite(std::abs(b))) {
        return fuzz::skip();
    }
    return std::abs(a - b) <= tolerance ? fuzz::pass() : fuzz::Verdict{std::format("{}: ({}, {}) and ({}, {})", what, a.real(), a.imag(), b.real(), b.imag())};
}
// 31.2.1 with the second derivative as a difference of the first.
auto equation(Complex a, Complex q, Complex alpha, Complex beta, Complex gamma, Complex delta, Complex z) -> fuzz::Verdict {
    const HeunParameters p{a, q, alpha, beta, gamma, delta};
    const Complex epsilon = alpha + beta + 1.0 - gamma - delta;
    const double distance = std::min({std::abs(z), std::abs(z - 1.0), std::abs(z - a)});
    // A step across the cut from 1 or a is not possible along the direction of z.
    const double rate = (2.0 + std::abs(alpha) + std::abs(beta) + std::abs(gamma) + std::abs(delta) + std::abs(epsilon)) / distance + std::sqrt(std::abs(q) / (distance * std::abs(z - 1.0)));
    if (!(rate < 1e3)) {
        return fuzz::skip();
    }
    const Complex step = z / std::abs(z) * 0.05 / rate;
    const auto [w, slope, unused] = differences([&](Complex x) { return value(heun_l(p, x)); }, z, step);
    const Complex w1 = value(heun_l_derivative(p, z));
    const auto [w1_again, curve, unused_too] = differences([&](Complex x) { return value(heun_l_derivative(p, x)); }, z, step);
    const double size = std::abs(w) * rate + std::abs(w1);
    const auto first = near(slope, w1, 1e-10 * size, "the derivative");
    const Complex rest = (gamma / z + delta / (z - 1.0) + epsilon / (z - a)) * w1 + (alpha * beta * z - q) / (z * (z - 1.0) * (z - a)) * w;
    return both(first, near(curve, -rest, 1e-10 * size * rate, "the equation"));
}
// Hl(a, q; alpha, beta, gamma, delta; z) = (1 - z)^(1 - delta) Hl(a, q - (delta - 1) gamma a; alpha - delta + 1,
// beta - delta + 1, gamma, 2 - delta; z), the form with a and z divided by a, and that with z / (z - 1).
auto transformed(Complex a, Complex q, Complex alpha, Complex beta, Complex gamma, Complex delta, Complex z) -> fuzz::Verdict {
    const Complex epsilon = alpha + beta + 1.0 - gamma - delta;
    const Complex w = value(heun_l({a, q, alpha, beta, gamma, delta}, z));
    const double loss = 1e-12 * (std::abs(w) + 1.0) * (1.0 + std::abs(q) / std::min(1.0, std::abs(a)) + std::abs(alpha * beta)) * (1.0 + std::abs(a));
    const auto shifted = near(w, power(1.0 - z, 1.0 - delta) * value(heun_l({a, q - (delta - 1.0) * gamma * a, alpha - delta + 1.0, beta - delta + 1.0, gamma, 2.0 - delta}, z)), loss * (1.0 + std::abs(gamma * a)), "the factor (1 - z)^(1 - delta)");
    const auto divided = near(w, value(heun_l({1.0 / a, q / a, alpha, beta, gamma, epsilon}, z / a)), loss, "z / a");
    const auto turned = std::abs(a - 1.0) < 0.1 ? fuzz::skip()
                                                : near(w, power(1.0 - z, -alpha) * value(heun_l({a / (a - 1.0), (a * alpha * gamma - q) / (a - 1.0), alpha, alpha + 1.0 - delta, gamma, alpha - beta + 1.0}, z / (z - 1.0))), 10.0 * loss, "z / (z - 1)");
    return both(shifted, both(divided, turned));
}
auto analytic(std::int64_t m, double a, double alpha, double beta, double gamma, double delta) -> fuzz::Verdict {
    const int n = static_cast<int>(m);
    const HeunRealParameters p{a, alpha, beta, gamma, delta};
    const double q = real(heun_f_eigenvalue(n, p));
    if (std::isnan(q)) {
        return fuzz::skip();
    }
    if (!(real(heun_f_eigenvalue(n + 1, p)) < q) || heun_f_eigenvalue(n, {a, beta, alpha, gamma, delta}) != q) {
        return "the order or the symmetry of the eigenvalues";
    }
    // m zeros in (0, 1): 31.4. They lie about as those of a Jacobi polynomial in 1 - 2 x.
    const int points = 4 * n + 4;
    int changes = 0;
    double before = 1.0;
    for (int i = 1; i <= points + 1; ++i) {
        // For a small delta one of them is close to 1.
        const double x = i > points ? 1.0 - 1e-9 : std::pow(std::sin(0.5 * kPi * (i - 0.5) / points), 2.0);
        const double w = value(heun_f(n, p, x)).real();
        if (std::isnan(w)) {
            return fuzz::skip();
        }
        changes += std::signbit(w) != std::signbit(before) ? 1 : 0;
        before = w;
    }
    return changes == n ? fuzz::pass() : fuzz::Verdict{std::format("{} zeros", changes)};
}
auto analytic_value(std::int64_t m, double a, double alpha, double beta, double gamma, double delta, Complex z) -> fuzz::Verdict {
    const int n = static_cast<int>(m);
    const HeunRealParameters p{a, alpha, beta, gamma, delta};
    const double q = real(heun_f_eigenvalue(n, p));
    z *= 0.5;
    const Complex w = value(heun_l({a, q, alpha, beta, gamma, delta}, z));
    const Complex shifted = value(heun_l({a, q * (1.0 + 1e-6) + 1e-6, alpha, beta, gamma, delta}, z));
    return near(value(heun_f(n, p, z)), w, 1e-15 * std::abs(w) + 2e-9 * std::abs(w - shifted), "Hl at the eigenvalue");
}
auto polynomial(std::int64_t degree, std::int64_t index, double a, double beta, double gamma, double delta, Complex z) -> fuzz::Verdict {
    const int n = static_cast<int>(degree);
    const int m = static_cast<int>(std::min(index, degree));
    const HeunRealParameters p{a, 0.0, beta, gamma, delta};
    const double epsilon = -n + beta + 1.0 - gamma - delta;
    double sum = 0.0;
    double size = 1.0;
    double before = -std::numeric_limits<double>::infinity();
    for (int k = 0; k <= n; ++k) {
        const double q = real(heun_p_eigenvalue(n, k, p));
        if (std::isnan(q)) {
            return fuzz::skip();
        }
        if (!(q > before)) {
            return "the order of the eigenvalues";
        }
        const double diagonal = k * ((k - 1.0 + gamma) * (1.0 + a) + a * delta + epsilon);
        sum += q + diagonal;
        size += std::abs(q) + std::abs(diagonal);
        before = q;
    }
    const auto trace = near(sum, 0.0, 1e-14 * size, "the trace");
    const double q = real(heun_p_eigenvalue(n, m, p));
    const Complex x = z * (0.5 * std::min(1.0, std::abs(a)));
    const Complex w = value(heun_l({a, q, -static_cast<double>(n), beta, gamma, delta}, x));
    const Complex shifted = value(heun_l({a, q * (1.0 + 1e-6) + 1e-6, -static_cast<double>(n), beta, gamma, delta}, x));
    return both(trace, near(value(heun_p(n, m, p, x)), w, 1e-15 * std::abs(w) + 2e-9 * std::abs(w - shifted) + 1e-15, "Hl at the eigenvalue"));
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto parameter = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(200), zero), fuzz::complex_of(grid(200), grid(100)), 0.4), whole, 0.3);
    const auto a = fuzz::mixed(fuzz::complex_of(grid(200), grid(200)), whole, 0.4);
    const auto z = fuzz::complex_of(grid(150), grid(150));
    const auto inner = fuzz::complex_of(grid(20), grid(20));
    const auto positive = fuzz::mapped(fuzz::integers(1, 256), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    const auto far = fuzz::mapped(fuzz::integers(100, 640), [](std::int64_t n) { return static_cast<double>(n) / 64.0; });
    const auto unit = fuzz::complex_of(grid(44), grid(44));
    const auto wild = fuzz::mixed(z, any, 0.15);
    const auto parameters = fuzz::mapped(fuzz::vectors_of(wild, 6, 6), [](const std::vector<Complex>& v) { return HeunParameters{v.front(), v.at(1), v.at(2), v.at(3), v.at(4), v.back()}; });
    const auto loose = fuzz::mixed(positive, fuzz::any_real(), 0.1);
    const auto reals = fuzz::mapped(fuzz::vectors_of(loose, 5, 5), [](const std::vector<double>& v) { return HeunRealParameters{v.front(), v.at(1), v.at(2), v.at(3), v.back()}; });
    const auto index = fuzz::mixed(fuzz::integers(-2, 12), fuzz::integers(-2, 400), 0.2);
    return fuzz::Suite("fuzz: nimblecas.heun_functions", 12)
        .function("heun_l", equation, a, parameter, parameter, parameter, parameter, parameter, z)
        .function("heun_l_derivative", equation, a, parameter, parameter, parameter, parameter, parameter, z)
        .function("heun_l", transformed, a, parameter, parameter, parameter, parameter, parameter, inner)
        .function("heun_f_eigenvalue", analytic, fuzz::integers(0, 3), far, positive, positive, positive, positive)
        .function("heun_f", analytic_value, fuzz::integers(0, 7), far, positive, positive, positive, positive, unit)
        .function("heun_p_eigenvalue", polynomial, fuzz::integers(0, 9), fuzz::integers(0, 9), grid(200), positive, positive, positive, unit)
        .function("heun_p", polynomial, fuzz::integers(0, 9), fuzz::integers(0, 9), grid(200), positive, positive, positive, unit)
        .function("heun_l", heun_l, parameters, wild)
        .function("heun_l_derivative", heun_l_derivative, parameters, wild)
        .function("heun_f_eigenvalue", heun_f_eigenvalue, index, reals)
        .function("heun_f", heun_f, index, reals, wild)
        .function("heun_p_eigenvalue", heun_p_eigenvalue, index, index, reals)
        .function("heun_p", heun_p, index, index, reals, wild)
        .run();
}
