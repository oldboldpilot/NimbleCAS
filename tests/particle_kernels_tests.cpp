// Tests for nimblecas.particle_kernels. References: mpmath 1.3 with 40 digits, by the sum over 220 states of the oscillator, and by the sum over
// 70 partial waves with the functions of Whittaker; the wave functions of hydrogen; the kernels of a free particle.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.particle_kernels;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = std::complex<double>;
using Point = std::array<double, 3>;
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr double kPi = std::numbers::pi;
constexpr double kInfinity = std::numeric_limits<double>::infinity();

auto near(const Result<Z>& got, Z want, double error = 1e-14) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::abs(want); }) == true; }
auto line(double m, double w, Z tau, double x, double y) -> Result<Z> { return mehler_kernel(m, w, tau, std::array{x}, std::array{y}); }

auto oscillator(TestContext& t) -> void {
    t.expect(near(line(1.5, 0.75, {0.5, 0.25}, 0.5, -1.25), {0.00026979894287963206104, 0.015104516376926979654}), "a complex time");
    t.expect(near(line(1.5, 0.75, {0.75, 10}, 0.5, -1.25), {-0.19790833071465527084, -0.040065532174588615484}), "after two caustics");
    t.expect(near(mehler_kernel(1, 2, {0.25, -4}, std::array{0.5, -1.0}, std::array{0.75, 0.25}), {-0.056382030300800476174, 0.10156391108815125113}), "the plane, backwards");
    // A quarter of a period: the Fourier transform. Half a period later the phase has fallen by pi / 2.
    const double quarter = kPi / 2;
    const Z phase = std::polar(1.0, -kPi / 4);
    t.expect(near(line(1, 1, {0, quarter}, 0.5, 3), phase / std::sqrt(2 * kPi) * std::polar(1.0, -1.5)), "a quarter of a period");
    t.expect(near(line(1, 1, {0, 3 * quarter}, 0.5, 3), phase * Z{0, -1} / std::sqrt(2 * kPi) * std::polar(1.0, 1.5)), "three quarters");
    // Free: (m / (2 pi i t))^(1/2) exp(i m (x - y)^2 / (2 t)), also the limit of low frequencies.
    const Z free = phase * std::sqrt(2 / (2 * kPi * 3)) * std::polar(1.0, 2 * 6.25 / 6);
    t.expect(near(line(2, 0, {0, 3}, 0.5, 3), free) && near(line(2, 1e-9, {0, 3}, 0.5, 3), free) && near(line(2, 0, {0, -3}, 0.5, 3), std::conj(free)), "free");
    t.expect(near(line(1, 1, 800, 0, 0), std::exp(-400.0) / std::sqrt(kPi), 1e-13), "the ground state is left");
    t.expect(line(1, 1, 0, 1, 2) == kDomain && line(1, 1, {-1, 2}, 1, 2) == kDomain && line(0, 1, 1, 1, 2) == kDomain && line(1, -1, 1, 1, 2) == kDomain && line(1, 1, 1, kInfinity, 2) == kDomain && mehler_kernel(1, 1, 1, std::array{1.0}, std::array{1.0, 2.0}) == kDomain && mehler_kernel(1, 1, 1, {}, {}) == kDomain, "refused");
}

auto coulomb(TestContext& t) -> void {
    const Point x{1, 0, 0};
    t.expect(near(coulomb_green(1, 1, -0.25, x, {0, 3, 0}), 0.054800074266772243563), "between two levels");
    t.expect(near(coulomb_green(1, 1, 0.5, x, {0, 3, 1}), {-0.023702551116219392537, 0.037149121622607191446}), "outgoing");
    t.expect(near(coulomb_green(-2, 0.5, {1, -0.5}, {0.5, 0.25, 0}, {-1, 2, 1}), {-0.0012865205926597457739, 0.0037832378035302041059}), "repulsive");
    t.expect(near(coulomb_green(1, 1, -0.25, x, {-3, 0, 0}), 0.089657715421407001282) && near(coulomb_green(1, 1, -0.25, {-3, 0, 0}, x), 0.089657715421407001282), "the center between");
    // Without a charge: -m exp(i k r) / (2 pi r), k = 2.
    t.expect(near(coulomb_green(0, 2, 1, x, {1, 0, 4}), -std::polar(2 / (8 * kPi), 8.0)) && near(coulomb_green(0, 2, 0, x, {1, 0, 4}), -2 / (8 * kPi)), "free");
    // Near the level -1/2 of hydrogen: psi(x) psi(y) / (E - E_1) with psi = exp(-r) / sqrt(pi).
    t.expect(near(coulomb_green(1, 1, -0.5 + 1e-9, x, {0, 0, 2}), 1e9 * std::exp(-3.0) / kPi, 1e-7) && coulomb_green(1, 1, -0.5, x, {0, 0, 2}) == kDomain && coulomb_green(3, 1, -0.5, x, {0, 0, 2}) == kDomain, "levels");
    // kappa and n kappa are exact numbers here, but the quotients by the way are not.
    t.expect(std::ranges::all_of(std::views::iota(1, 41), [&](int n) {
        const double kappa = (2 * n + 1) / 32.0;
        const double mass = 1 + 2.0 * (n % 5);
        return coulomb_green(n * kappa, mass, -mass * kappa * kappa / 2, x, {0, 0, 2}) == kDomain;
    }), "many levels");
    t.expect(coulomb_green(1, 1, 0.5, x, x) == kDomain && coulomb_green(1, 0, 0.5, x, {}) == kDomain && coulomb_green(1, 1, kInfinity, x, {}) == kDomain, "refused");
}

auto thresholds(TestContext& t) -> void {
    // At E = 0 the attractive potential has a wave, the repulsive one none, and both are limits of E > 0.
    const Point x{0.5, 0, 0};
    const Point y{0, 2, 1};
    for (const double charge : {1.0, -1.0}) {
        t.with(coulomb_green(charge, 1, 0, x, y), "at the threshold", [&](Z g) { t.expect(near(coulomb_green(charge, 1, 1e-4, x, y), g, 1e-3) && (charge > 0) == (g.imag() != 0), "near the threshold"); });
        t.with(coulomb_radial_green(charge, 1, 2, 0, 1, 3), "a part at the threshold", [&](Z g) { t.expect(near(coulomb_radial_green(charge, 1, 2, 1e-4, 1, 3), g, 1e-3), "a part near it"); });
    }
    t.expect(near(coulomb_green(1, 1, 0, x, {}), coulomb_green(1, 1, 0, {}, x).value_or(0.0)), "from the center");
}

auto radial(TestContext& t) -> void {
    t.expect(near(coulomb_radial_green(1, 1, 0, -0.25, 1, 2), 1.97847124791430211) && near(coulomb_radial_green(1, 1, 1, 0.5, 2, 0.5), {0.1540291251517208042, -0.37059910441071432554}) && near(coulomb_radial_green(-2, 0.5, 2, {-1, 0.5}, 1, 3), {-0.0038235058862151988088, -0.0012812516996589226327}), "Whittaker");
    // Without a charge: -(2 m / k) sin(k r<) exp(i k r>), and -2 m r<^(l+1) r>^(-l) / (2 l + 1).
    t.expect(near(coulomb_radial_green(0, 1, 0, 2, 0.5, 1.5), -std::sin(1.0) * std::polar(1.0, 3.0)) && near(coulomb_radial_green(0, 1, 2, 0, 1, 2), -0.1), "free");
    t.expect(coulomb_radial_green(1, 1, 1, -0.125, 1, 2) == kDomain && coulomb_radial_green(1, 1, 2, -0.125, 1, 2).has_value() && coulomb_radial_green(1, 1, -1, 1, 1, 2) == kDomain && coulomb_radial_green(1, 1, 0, 1, 0, 2) == kDomain, "the level n = 2 has l = 0 and 1");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.particle_kernels").test("oscillator", oscillator).test("coulomb", coulomb).test("thresholds", thresholds).test("radial", radial).run();
}
