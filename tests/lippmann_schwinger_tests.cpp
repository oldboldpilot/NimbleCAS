// Tests for nimblecas.lippmann_schwinger. References: the separable potential of Yamaguchi in closed form (Phys. Rev. 95 (1954) 1628), its integral checked with mpmath 1.3;
// mpmath for the phase shifts of a potential of Gauss by the equation in space;
// nimblecas.wave_mechanics for the equation in space, whose amplitudes were checked against mpmath.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.lippmann_schwinger;
import nimblecas.special;
import nimblecas.testing;
import nimblecas.wave_mechanics;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = std::complex<double>;
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr double kPi = std::numbers::pi;

auto close(Z got, Z want, double error) -> bool { return std::abs(got - want) <= error * std::abs(want); }
auto near(const Result<double>& got, double want, double error = 1e-11) -> bool { return got.transform([&](double v) { return std::abs(v - want) <= error * std::abs(want); }) == true; }
auto is(const Result<MomentumValue>& got, Z want, double error = 1e-11) -> bool { return got.transform([&](const MomentumValue& v) { return close(v.value, want, error) && v.error < 100 * error; }) == true; }

// -4 / ((p^2 + b^2) (q^2 + b^2)), b = 1.5
auto yamaguchi(double p, double q) -> double { return -4.0 / ((p * p + 2.25) * (q * q + 2.25)); }
// V_0 for exp(-r^2)
auto gauss(double p, double q) -> double {
    if (p == 0.0 || q == 0.0) {
        const double k = std::max(p, q);
        return std::sqrt(kPi) / 4 * std::exp(-k * k / 4);
    }
    return std::sqrt(kPi) / 4 / (p * q) * std::exp(-(p - q) * (p - q) / 4) * -std::expm1(-p * q);
}

auto separable(TestContext& t) -> void {
    t.expect(is(partial_wave_t(yamaguchi, 0.75, 0.5, 0.3, 1.1), {-0.423468631561117088, -0.366734592637760105}), "outgoing");
    t.expect(is(partial_wave_t(yamaguchi, 0.75, {0.4, 0.3}, 0.3, 1.1), {-0.547494769525539736, -0.330350028961738416}, 1e-8) && is(partial_wave_t(yamaguchi, 0.75, {0.4, -0.3}, 0.3, 1.1), {-0.547494769525539736, 0.330350028961738416}, 1e-8), "complex energies");
    t.expect(is(partial_wave_t(yamaguchi, 0.75, -0.75, 0, 2), -0.40928344407894487), "below 0");
    t.expect(partial_wave_phase(yamaguchi, 0.75, 0.9).transform([](const PhaseShift& d) { return std::abs(d.value - 0.694465141712071774) < 1e-11 && d.error < 1e-9; }) == true, "a phase shift");
    // Another scale puts the points elsewhere and gives the same.
    t.expect(partial_wave_phase(yamaguchi, 0.75, 0.9, {.points = 64, .scale = 0.9}).transform([](const PhaseShift& d) { return std::abs(d.value - 0.694465141712071774) < 1e-11; }) == true, "another mesh");
    t.expect(partial_wave_t(yamaguchi, 0.75, 0, 1, 1) == kDomain && partial_wave_t(yamaguchi, 0.75, 1, -1, 1) == kDomain && partial_wave_t(yamaguchi, 0.75, 1, 1, 1, {.points = 9}) == kDomain && partial_wave_t({}, 0.75, 1, 1, 1) == kDomain && partial_wave_phase(yamaguchi, 1, 0) == kDomain, "refused");
}

auto local(TestContext& t) -> void {
    const auto v = [](double r) { return std::exp(-r * r); };
    t.expect(near(central_element(v, 0, 0.7, 1.9, 7), gauss(0.7, 1.9)) && near(central_element(v, 0, 0, 1.9, 7), gauss(0, 1.9)), "elements for a potential of Gauss");
    // A well with a sharp edge at 1: j_0 with itself for p = 0 and q: (sin q - q cos q) / q^3.
    t.expect(near(central_element([](double r) { return r < 1 ? 1.0 : 0.0; }, 0, 0, 2, 3, {1}), (std::sin(2.0) - 2 * std::cos(2.0)) / 8), "a sharp edge");
    const auto well = [](double p, double q) { return -1.5 * gauss(p, q); };
    t.expect(partial_wave_phase(well, 1, 0.8).transform([](const PhaseShift& d) { return std::abs(d.value - 1.1586380842929) < 1e-10; }) == true, "l = 0");
    // For any l it is sqrt(pi) / 4 exp(-(p^2 + q^2) / 4) i_l(p q / 2) with the spherical function of Bessel (the second integral of Weber).
    const auto higher = [&](double p, double q) { return -1.5 * std::sqrt(kPi) / 4 * std::exp(-(p * p + q * q) / 4) * sph_bessel_i(2, std::min(p * q / 2, 600.0)).value_or(0.0); };
    t.expect(near(central_element(v, 2, 0.7, 1.9, 7), 0.0048371062545282583) && std::abs(higher(0.7, 1.9) + 1.5 * 0.0048371062545282583) < 1e-15, "elements for l = 2");
    t.expect(partial_wave_phase(higher, 1, 0.8).transform([](const PhaseShift& d) { return std::abs(d.value - 0.0057556644649206) < 1e-11; }) == true, "l = 2");
    // The equation in space, of another module.
    t.with(phase_shift([](double r) { return -1.5 * std::exp(-r * r); }, 0, 1.7, 7), "in space", [&](double d) { t.expect(partial_wave_phase(well, 1, 1.7).transform([&](const PhaseShift& p) { return std::abs(p.value - d) < 1e-7; }) == true, "two ways"); });
}

auto series(TestContext& t) -> void {
    const auto weak = [](double p, double q) { return 0.05 * yamaguchi(p, q); };
    const auto terms = partial_wave_born(weak, 0.75, 0.9, 30);
    t.expect(terms.transform([&](const std::vector<Z>& all) { return all.size() == 30 && close(all.front(), weak(0.9, 0.9), 1e-15) && is(partial_wave_t(weak, 0.75, 0.81 / 1.5, 0.9, 0.9), std::ranges::fold_left(all, Z{}, std::plus{}), 1e-10); }) == true, "a weak potential");
    // Yukawa, exp(-u r) / r: f = -2 m / (q^2 + u^2).
    const auto yukawa = [](double r) { return std::exp(-1.5 * r) / r; };
    t.expect(near(born_amplitude(yukawa, 2, 0.8, 40), -4 / (0.64 + 2.25), 1e-10) && near(born_amplitude(yukawa, 2, 0, 40), -4 / 2.25, 1e-10), "Yukawa");
    t.expect(born_amplitude(yukawa, 1e308, 0, 40) == std::unexpected(MathError::overflow), "a mass beyond all bounds");
    // Two partial waves by hand.
    const std::array d{0.5, -0.25};
    t.expect(wave_amplitude(d, 2, 0.3).transform([](Z f) { return close(f, (std::sin(0.5) * std::polar(1.0, 0.5) + 0.9 * std::sin(-0.25) * std::polar(1.0, -0.25)) / 2.0, 1e-14); }) == true && wave_amplitude(d, 2, 1.5) == kDomain && wave_amplitude({}, 2, 0.5) == Z{}, "amplitudes");
}

auto line_series(TestContext& t) -> void {
    const auto weak = [](double x) { return 0.1 * (1 + x); };
    const auto terms = line_born_terms(weak, 0, 1, 1, 1.5, 25);
    t.with(scatter_amplitudes([&](double x) { return x > 0 && x < 1 ? weak(x) : 0.0; }, -1, 2, 1.125, {.breakpoints = {0, 1}}), "exact", [&](const ScatteringAmplitudes& w) {
        t.expect(terms.transform([&](const std::vector<LineWaves>& all) {
            LineWaves sum;
            for (const LineWaves& a : all) {
                sum = {sum.transmitted + a.transmitted, sum.reflected_left + a.reflected_left, sum.reflected_right + a.reflected_right};
            }
            return all.size() == 26 && close(sum.transmitted, w.transmitted, 1e-10) && close(sum.reflected_left, w.reflected_left, 1e-9) && close(sum.reflected_right, w.reflected_right, 1e-9);
        }) == true, "the sum of the terms");
    });
    // The first order of a constant v: transmitted -i m v L / k, reflected -m v (exp(2 i k L) - 1) / (2 k^2).
    t.expect(line_born_terms([](double) { return 0.3; }, 0, 2, 1, 1.5, 1).transform([](const std::vector<LineWaves>& all) { return all.size() == 2 && all[0].transmitted == 1.0 && close(all[1].transmitted, {0, -0.4}, 1e-13) && close(all[1].reflected_left, -0.3 * (std::polar(1.0, 6.0) - 1.0) / 4.5, 1e-13); }) == true, "the first order");
    t.expect(line_born_terms(weak, 0, 1, 1, 1.5, 101) == kDomain && line_born_terms(weak, 0, 1e6, 1, 1.5, 1) == std::unexpected(MathError::not_converged), "refused");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.lippmann_schwinger").test("separable", separable).test("local", local).test("series", series).test("line series", line_series).run(); }
