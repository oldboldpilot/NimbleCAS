// Tests for nimblecas.spectral_green. References: mpmath 1.3 with 25 digits for the sums over frequencies, by their definition, and in imaginary time by the integral around the
// poles; closed forms for the semicircle, the chain and the line of Lorentz; Mahan, Many-Particle Physics, chapter 3, for the components.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.spectral_green;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = std::complex<double>;
using enum Statistics;
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr double kPi = std::numbers::pi;
constexpr double kInfinity = std::numeric_limits<double>::infinity();
constexpr Z kI{0.0, 1.0};

auto near(const Result<Z>& got, Z want, double error = 1e-14) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::abs(want); }) == true; }
auto near(const Result<double>& got, double want, double error = 1e-14) -> bool { return got.transform([&](double v) { return std::abs(v - want) <= error * std::abs(want); }) == true; }

auto numbers(TestContext& t) -> void {
    t.expect(near(occupation(fermi, std::log(3.0), 1), 0.25) && near(occupation(bose, 2 * std::log(3.0), 2), 0.5) && near(occupation(bose, -std::log(3.0), 1), -1.5) && near(occupation(fermi, -1000, 1), 1) && occupation(fermi, 1000, 1).has_value(), "occupations");
    t.expect(occupation(fermi, -2, 0) == 1.0 && occupation(fermi, 0, 0) == 0.5 && occupation(bose, 2, 0) == 0.0 && occupation(bose, -2, 0) == -1.0 && occupation(bose, 0, 1) == kDomain && occupation(fermi, 1, -1) == kDomain, "at rest");
    t.expect(near(matsubara_frequency(fermi, -1, 2), -2 * kPi) && near(matsubara_frequency(bose, 3, 0.5), 3 * kPi) && matsubara_frequency(bose, 0, 1) == 0.0 && matsubara_frequency(bose, 0, 0) == kDomain, "frequencies");
}

auto sums(TestContext& t) -> void {
    const std::array poles{GreenPole{.energy = {0.5, 0.25}, .weight = 2.0, .order = 2}, GreenPole{.energy = -1.25, .weight = kI, .order = 3}};
    t.expect(near(matsubara_sum(poles, fermi, 0.75), {-0.609301373493815298, -0.0149362118030816051}, 1e-13) && near(matsubara_sum(poles, bose, 0.75), {2.66151714884547241, -3.4611692294205775}, 1e-13), "double and triple poles");
    t.expect(near(matsubara_time(poles, fermi, 0.75, 0.4), {-0.0527674188447776657, 0.0721245178566436324}, 1e-13) && near(matsubara_time(poles, bose, 0.75, 0.4), {2.96129695359904632, -3.43498479107115606}, 1e-13), "in imaginary time");
    // T sum 1 / (w_n^2 + E^2) = coth(E / 2 T) / (2 E) for bosons, tanh for fermions: poles at +-E with the weights -+1 / (2 E).
    const std::array pair{GreenPole{.energy = 2, .weight = -0.25}, GreenPole{.energy = -2, .weight = 0.25}};
    t.expect(near(matsubara_sum(pair, bose, 0.5), 0.25 / std::tanh(2.0)) && near(matsubara_sum(pair, fermi, 0.5), 0.25 * std::tanh(2.0)), "coth and tanh");
    // One pole: the occupation, and exp(-e tau) times the rest.
    const std::array one{GreenPole{.energy = 1}};
    t.expect(near(matsubara_sum(one, fermi, 1), 1 / (std::exp(1.0) + 1)) && near(matsubara_sum(one, bose, 1), -1 / std::expm1(1.0)) && near(matsubara_time(one, fermi, 1, 0.25), -std::exp(-0.25) / (1 + std::exp(-1.0))), "one level");
    const std::array far{GreenPole{.energy = -1e5}};
    t.expect(near(matsubara_time(far, fermi, 1, 0.999), -std::exp(-100.0), 1e-9) && near(matsubara_sum(far, fermi, 1), 1), "deep below");
    const std::array hit{GreenPole{.energy = {0, kPi}}};
    t.expect(matsubara_sum(hit, fermi, 1) == kDomain && matsubara_sum(hit, bose, 1).has_value() && matsubara_time(one, fermi, 1, 1) == kDomain && matsubara_sum(one, fermi, 0) == kDomain && matsubara_sum(std::array{GreenPole{.order = 0}}, fermi, 1) == kDomain, "refused");
    t.expect(near(pole_green(poles, 1), 2.0 / (Z{0.5, -0.25} * Z{0.5, -0.25}) + kI / (2.25 * 2.25 * 2.25)) && pole_green(poles, -1.25) == kDomain, "the function");
}

auto densities(TestContext& t) -> void {
    const Spectrum semicircle{.density = [](double e) { return 2 / kPi * std::sqrt((1 - e) * (1 + e)); }, .from = -1, .to = 1};
    // 2 (z - sqrt(z^2 - 1)), and for real z inside 2 z - 2 i sqrt(1 - z^2).
    for (const double x : {0.0, 0.3, -0.75, 0.999}) {
        t.expect(near(green_of_spectrum(semicircle, x), Z{2 * x, -2 * std::sqrt(1 - x * x)}, 1e-9), std::format("semicircle at {}", x));
        for (const double y : {1e-12, 1e-4, 0.2, 3.0}) {
            const Z z{x, y};
            t.expect(near(green_of_spectrum(semicircle, z), 2.0 * (z - std::sqrt(z - 1.0) * std::sqrt(z + 1.0)), 1e-8) && near(green_of_spectrum(semicircle, std::conj(z)), std::conj(2.0 * (z - std::sqrt(z - 1.0) * std::sqrt(z + 1.0))), 1e-8), std::format("semicircle at {} + {} i", x, y));
        }
    }
    t.expect(near(green_of_spectrum(semicircle, 2), 2 * (2 - std::sqrt(3.0)), 1e-9) && green_of_spectrum(semicircle, 1) == kDomain, "outside");
    // The chain, with infinite ends: 1 / sqrt(z^2 - 1).
    const Spectrum chain{.density = [](double e) { return 1 / (kPi * std::sqrt((1 - e) * (1 + e))); }, .from = -1, .to = 1};
    t.expect(near(green_of_spectrum(chain, 0.5), -kI / std::sqrt(0.75), 1e-7) && near(green_of_spectrum(chain, -1.25), -1 / 0.75, 1e-7), "chain");
    // Without ends: the line of Lorentz gives 1 / (z - e + i width) above the axis.
    const Spectrum line{.density = [](double e) { return 0.5 / kPi / ((e - 1) * (e - 1) + 0.25); }, .from = -kInfinity, .to = kInfinity, .breakpoints = {1}};
    t.expect(near(green_of_spectrum(line, 2), 1.0 / Z{1, 0.5}, 1e-9) && near(green_of_spectrum(line, {1, 0.25}), 1.0 / Z{0, 0.75}, 1e-9), "Lorentz");
    // Half filled, at tau = 1 / (2 T): -integral of A / (2 cosh(e / 2 T)); a flat band of the width 2 gives -T gd(1 / (2 T)).
    const Spectrum flat{.density = [](double) { return 0.5; }};
    t.expect(near(time_of_spectrum(flat, fermi, 0.5, 1), -0.5 * 2 * std::atan(std::tanh(0.5)), 1e-9), "imaginary time");
    const Spectrum odd{.density = [](double e) { return e / 2; }};
    // For bosons at tau = 1 / (2 T) = 1: minus the integral of e / (4 sinh e) from -1 to 1, by mpmath.
    t.expect(near(time_of_spectrum(odd, bose, 0.5, 1), -0.47403099180734324, 1e-9), "phonons");
    t.expect(green_of_spectrum({.density = {}}, 1) == kDomain && green_of_spectrum({.density = [](double) { return 1.0; }, .from = 1, .to = 0}, 3) == kDomain && time_of_spectrum(flat, fermi, 0.5, 2) == kDomain, "refused");
}

auto free_particles(TestContext& t) -> void {
    // m / (2 pi^2) sqrt(2 m E), m / (2 pi), and sqrt(m / (2 E)) / pi.
    t.expect(near(free_density_of_states(3, 2, 0.5), 2 * std::sqrt(2.0) / (2 * kPi * kPi)) && near(free_density_of_states(2, 3, 7), 3 / (2 * kPi)) && near(free_density_of_states(1, 2, 4), 0.5 / kPi), "dimensions");
    t.expect(free_density_of_states(3, 1, -1) == 0.0 && free_density_of_states(3, 1, 0) == 0.0 && free_density_of_states(1, 1, 0) == kDomain && free_density_of_states(0, 1, 1) == kDomain, "the bottom");
}

auto components(TestContext& t) -> void {
    // retarded = 1 - 2 i, w = log 3, T = 1: f = 1 / 4, b = 1 / 2.
    const Z g{1, -2};
    t.with(equilibrium_components(fermi, g, std::log(3.0), 1), "fermions", [&](const EquilibriumComponents& c) {
        t.expect(near(Result<Z>{c.lesser}, kI) && near(Result<Z>{c.greater}, -3.0 * kI) && near(Result<Z>{c.keldysh}, -2.0 * kI) && near(Result<Z>{c.feynman}, 1.0 - kI) && near(Result<Z>{c.dyson}, -1.0 - kI) && c.advanced == std::conj(g), "a quarter filled");
    });
    t.with(equilibrium_components(bose, g, std::log(3.0), 1), "bosons", [&](const EquilibriumComponents& c) { t.expect(near(Result<Z>{c.lesser}, -2.0 * kI) && near(Result<Z>{c.greater}, -6.0 * kI) && near(Result<Z>{c.keldysh}, -8.0 * kI), "half a quantum"); });
    t.expect(equilibrium_components(bose, g, 0, 1) == kDomain && equilibrium_components(fermi, g, 1, -1) == kDomain, "refused");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.spectral_green").test("numbers", numbers).test("sums", sums).test("densities", densities).test("free particles", free_particles).test("components", components).run(); }
