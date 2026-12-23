// Fuzz tests for nimblecas.diffraction_integrals (Code Policy Rule 76).
// The laws are the differential equations of DLMF 36.10, the symmetries of 36.2(iv) and the scaling with k
// of 36.2(i).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.diffraction_integrals;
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

auto near(Complex a, Complex b, double tolerance, std::string_view what) -> fuzz::Verdict {
    if (!std::isfinite(std::abs(a)) || !std::isfinite(std::abs(b)) || !std::isfinite(tolerance)) {
        return fuzz::skip();
    }
    return std::abs(a - b) <= tolerance ? fuzz::pass() : fuzz::Verdict{std::format("{}: ({}, {}) and ({}, {})", what, a.real(), a.imag(), b.real(), b.imag())};
}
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
auto real_step(Complex t) -> double { return t.real(); }
auto cuspoid(const std::vector<double>& x, std::int64_t scale) -> fuzz::Verdict {
    const Complex here = value(cuspoid_integral(x));
    // t -> -t: 36.2.15 and 36.2.16. The odd K also conjugate.
    std::vector<double> turned = x;
    const bool even = x.size() % 2 == 0;
    for (auto&& [m, v] : turned | std::views::enumerate) {
        v = (m % 2 == 0) == even ? -v : v;
    }
    const Complex other = value(cuspoid_integral(turned));
    const auto symmetric = near(even ? other : std::conj(other), here, 5e-16 * std::abs(here), "t -> -t");
    // 36.2.12 for k = 2^(j (K + 2)), where the scales are powers of 2: k^(1/2 - 1/(K+2)) and x_m k^(1 - m/(K+2)).
    const auto degree = static_cast<double>(x.size() + 2);
    const auto j = static_cast<double>(scale);
    std::vector<double> scaled = x;
    for (auto&& [m, v] : scaled | std::views::enumerate) {
        v *= std::exp2(-j * (degree - static_cast<double>(m) - 1.0));
    }
    const Complex rescaled = value(cuspoid_integral(scaled, std::exp2(j * degree)));
    const auto scales = near(rescaled, std::exp2(j * (0.5 * degree - 1.0)) * here, 2e-15 * std::abs(rescaled), "36.2.12");
    if (x.size() < 2) {
        // Airy's equation: 3 Psi_1'' = x Psi_1.
        if (x.empty()) {
            return scales;
        }
        const double rate = 1.0 + std::sqrt(std::abs(x.front()));
        const auto w = differences([](Complex t) { return value(cuspoid_integral(std::array{real_step(t)})); }, x.front(), 0.05 / rate);
        return both(both(symmetric, scales), near(3.0 * w.back(), x.front() * here, 1e-10 * rate * rate * (std::abs(here) + std::abs(w.at(1)) / rate), "Airy's equation"));
    }
    // d^2 / dx_1^2 = i d / dx_2.
    const double rate = 2.0 + std::ranges::fold_left(x, 0.0, [](double s, double v) { return s + std::abs(v); });
    const auto along = [&](std::size_t m) {
        return differences(
            [&](Complex t) {
                std::vector<double> at = x;
                at.at(m) = real_step(t);
                return value(cuspoid_integral(at));
            },
            x.at(m), 0.04 / rate);
    };
    const auto a = along(0);
    const auto b = along(1);
    const double size = std::abs(here) + std::abs(a.at(1)) + std::abs(b.at(1)) + 1.0;
    return both(both(symmetric, scales), near(a.back(), kI * b.at(1), 1e-10 * rate * rate * size, "the heat equation"));
}
auto pearcey(double x, double y) -> fuzz::Verdict {
    const Complex here = value(pearcey_integral(x, y));
    return both(near(value(pearcey_integral(x, -y)), here, 0.0, "y -> -y"), near(value(cuspoid_integral(std::array{y, x})), here, 0.0, "Psi_2"));
}
auto umbilic(double x, double y, double z, std::int64_t scale) -> fuzz::Verdict {
    const auto e = [](double p, double q, double r) { return value(umbilic_integral(Umbilic::elliptic, p, q, r)); };
    const auto h = [](double p, double q, double r) { return value(umbilic_integral(Umbilic::hyperbolic, p, q, r)); };
    const Complex ellipse = e(x, y, z);
    const Complex saddle = h(x, y, z);
    // 36.2.22 to 36.2.24, and (s, t) -> (-s, -t).
    const auto even = near(e(x, -y, z), ellipse, 5e-16 * std::abs(ellipse), "y -> -y");
    const auto swapped = near(h(y, x, z), saddle, 5e-16 * std::abs(saddle), "x and y");
    const auto turned = both(near(std::conj(e(x, y, -z)), ellipse, 5e-16 * std::abs(ellipse), "conj Psi^(E)"), near(std::conj(h(x, y, -z)), saddle, 5e-16 * std::abs(saddle), "conj Psi^(H)"));
    const double factor = std::exp2(static_cast<double>(scale));
    const Complex rescaled = value(umbilic_integral(Umbilic::hyperbolic, x / (factor * factor), y / (factor * factor), z / factor, factor * factor * factor));
    const auto scales = near(rescaled, factor * saddle, 2e-15 * std::abs(rescaled), "36.2.13");
    // (d^2/dx^2 + d^2/dy^2) Psi^(E) = i dPsi^(E)/dz and d^2 Psi^(H) / dx dy = i d Psi^(H) / dz, the latter with 4 d^2/dx dy =
    // d^2/du^2 - d^2/dv^2 for x = u + v and y = u - v.
    const double rate = 2.0 + std::abs(x) + std::abs(y) + z * z;
    const double step = 0.05 / rate;
    const auto xx = differences([&](Complex t) { return e(t.real(), y, z); }, x, step);
    const auto yy = differences([&](Complex t) { return e(x, t.real(), z); }, y, step);
    const auto zz = differences([&](Complex t) { return e(x, y, t.real()); }, z, step);
    const auto elliptic = near(xx.back() + yy.back(), kI * zz.at(1), 1e-10 * rate * rate * (std::abs(ellipse) + std::abs(xx.at(1)) + std::abs(yy.at(1)) + std::abs(zz.at(1)) + 1.0), "the equation of Psi^(E)");
    const auto uu = differences([&](Complex t) { return h(x + t.real(), y + t.real(), z); }, 0.0, step);
    const auto vv = differences([&](Complex t) { return h(x + t.real(), y - t.real(), z); }, 0.0, step);
    const auto ww = differences([&](Complex t) { return h(x, y, t.real()); }, z, step);
    const auto hyperbolic = near(0.25 * (uu.back() - vv.back()), kI * ww.at(1), 1e-10 * rate * rate * (std::abs(saddle) + std::abs(uu.at(1)) + std::abs(vv.at(1)) + std::abs(ww.at(1)) + 1.0), "the equation of Psi^(H)");
    return both(both(both(even, swapped), both(turned, scales)), both(elliptic, hyperbolic));
}

}  // namespace

auto main() -> int {
    // Multiples of 1/64, so that a + 1 is exact.
    const auto grid = [](std::int64_t n) { return fuzz::mapped(fuzz::integers(-n, n), [](std::int64_t k) { return static_cast<double>(k) / 64.0; }); };
    const auto zero = fuzz::reals(0.0, 0.0);
    const auto whole = fuzz::complex_of(fuzz::mapped(fuzz::integers(-9, 9), [](std::int64_t n) { return 0.5 * static_cast<double>(n); }), zero);
    const auto order = fuzz::mixed(fuzz::mixed(fuzz::complex_of(grid(500), zero), fuzz::complex_of(grid(500), grid(300)), 0.5), whole, 0.3);
    const auto any = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto small = grid(200);
    const auto wild = fuzz::mixed(grid(1000), fuzz::any_real(), 0.1);
    const auto kind = fuzz::mapped(fuzz::integers(0, 1), [](std::int64_t n) { return static_cast<Umbilic>(n); });
    return fuzz::Suite("fuzz: nimblecas.diffraction_integrals", 20)
        .function("cuspoid_integral", cuspoid, fuzz::vectors_of(small, 0, 5), fuzz::integers(-2, 2))
        .function("pearcey_integral", pearcey, grid(900), grid(900))
        .function("umbilic_integral", umbilic, fuzz::mixed(small, zero, 0.2), fuzz::mixed(small, zero, 0.2), fuzz::mixed(small, zero, 0.2), fuzz::integers(-2, 2))
        .function("cuspoid_integral", [](const std::vector<double>& x, double k) { return cuspoid_integral(x, k); }, fuzz::vectors_of(wild, 0, 6), wild)
        .function("pearcey_integral", pearcey_integral, wild, wild)
        .function("umbilic_integral", [](Umbilic u, double x, double y, double z, double k) { return umbilic_integral(u, x, y, z, k); }, kind, wild, wild, wild, wild)
        .run();
}
