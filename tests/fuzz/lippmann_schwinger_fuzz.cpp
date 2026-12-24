// Fuzz tests for nimblecas.lippmann_schwinger (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// T of a separable potential against its closed form, S without loss, series that add up to the whole, on the line too, and the theorem for
// the total cross section.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.lippmann_schwinger;
import nimblecas.railway;
import nimblecas.wave_mechanics;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;
constexpr double kPi = std::numbers::pi;
constexpr Z kI{0.0, 1.0};

auto verdict(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }
auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }
auto between(fuzz::Source& s, double low, double high) -> double { return low + (high - low) * unit(s); }

// strength / ((p^2 + b^2) (q^2 + b^2)): 1 / T = 1 / V - the integral, which is -pi / (4 b (b - i z)^2) for E = z^2 / (2 m).
auto separable(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const double b = between(s, 0.7, 2.0);
    const double strength = between(s, -6.0, 6.0);
    const double mass = between(s, 0.4, 2.0);
    const double k = between(s, 0.2, 3.0);
    const Z z = s.below(3) == 0 ? Z{k} : Z{k, between(s, 0.5, 2.0)};
    const double p = between(s, 0.0, 3.0);
    const double q = between(s, 0.0, 3.0);
    const auto form = [&](double u) { return 1 / (u * u + b * b); };
    const Z bottom = 1.0 + strength * mass / (b * (b - kI * z) * (b - kI * z));
    const Z want = strength * form(p) * form(q) / bottom;
    return partial_wave_t([&](double u, double v) { return strength * form(u) * form(v); }, mass, z * z / (2 * mass), p, q)
        .transform([&](const MomentumValue& t) { return verdict(std::abs(t.value - want) <= 1e-6 * (std::abs(want) + std::abs(strength) * form(p) * form(q)) / std::min(1.0, std::abs(bottom)), std::format("{} {} and not {} {}", t.value.real(), t.value.imag(), want.real(), want.imag())); })
        .value_or(fuzz::Verdict{"no value"});
}

auto unitary(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const double strength = between(s, -4.0, 4.0);
    const double other = between(s, -2.0, 2.0);
    const double mass = between(s, 0.4, 1.5);
    const double k = between(s, 0.2, 2.5);
    // Two bumps of Gauss in the momenta, which is not local.
    const auto v = [&](double p, double q) { return strength * std::exp(-(p - q) * (p - q) / 2 - (p + q) * (p + q) / 8) + other * std::exp(-p * p - q * q); };
    return zip_results(partial_wave_t(v, mass, k * k / (2 * mass), k, k), partial_wave_phase(v, mass, k), partial_wave_t(v, mass, k * k / (2 * mass), 0.3, k), partial_wave_t(v, mass, k * k / (2 * mass), k, 0.3))
        .transform(unpacked([&](const MomentumValue& t, const PhaseShift& d, const MomentumValue& a, const MomentumValue& b) {
            const Z scatter = 1.0 - 4.0 * kI * mass * k * t.value;
            return verdict(std::abs(std::abs(scatter) - 1) <= 1e-10 && std::abs(scatter - std::polar(1.0, 2 * d.value)) <= 1e-10 && std::abs(a.value - b.value) <= 1e-9 * (1 + std::abs(a.value)), std::format("|S| = {}, {} and {}", std::abs(scatter), std::abs(a.value), std::abs(b.value)));
        }))
        .value_or(fuzz::Verdict{"no value"});
}

auto momentum_series(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const double strength = between(s, -0.15, 0.15);
    const double k = between(s, 0.3, 2.0);
    const auto v = [&](double p, double q) { return strength * std::exp(-(p - q) * (p - q) / 2 - (p + q) * (p + q) / 8); };
    return zip_results(partial_wave_born(v, 1, k, 60), partial_wave_t(v, 1, k * k / 2, k, k))
        .transform(unpacked([&](const std::vector<Z>& terms, const MomentumValue& t) { return verdict(std::abs(std::ranges::fold_left(terms, Z{}, std::plus{}) - t.value) <= 1e-8 * std::abs(t.value) + 2 * t.error, "the series does not give T"); }))
        .value_or(fuzz::Verdict{"no value"});
}

// The integral of |f|^2 over all directions is 4 pi / k Im f(forward), and f' = the sum of the elements for a potential of Yukawa.
auto cross_section(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    std::vector<double> d;
    const std::uint64_t waves = 1 + s.below(6);
    for ([[maybe_unused]] const std::uint64_t l : std::views::iota(std::uint64_t{0}, waves)) {
        d.push_back(between(s, -1.5, 1.5));
    }
    const double k = between(s, 0.3, 3.0);
    // Simpson with 400 pieces in the cosine.
    constexpr int kPieces = 400;
    const auto all = try_fold(std::views::iota(0, kPieces + 1), 0.0, [&](double sum, int i) {
        const double weight = (i == 0 || i == kPieces ? 1.0 : i % 2 == 1 ? 4.0 : 2.0) * 2 / (3.0 * kPieces);
        return wave_amplitude(d, k, std::min(1.0, -1 + 2.0 * i / kPieces)).transform([&](Z f) { return sum + weight * 2 * kPi * std::norm(f); });
    });
    const double range = between(s, 0.8, 2.0);
    const double q = between(s, 0.0, 3.0);
    return zip_results(all, wave_amplitude(d, k, 1), born_amplitude([&](double r) { return std::exp(-range * r) / r; }, 0.5, q, 60 / range))
        .transform(unpacked([&](double sum, Z forward, double born) { return verdict(std::abs(sum - 4 * kPi / k * forward.imag()) <= 1e-5 * (1 + sum) && std::abs(born * (q * q + range * range) + 1) <= 1e-9, std::format("{} and {}", sum, forward.imag())); }))
        .value_or(fuzz::Verdict{"no value"});
}

struct Bumps {
    double height;
    double slope;
    auto operator()(double x) const -> double { return height * (1 + slope * std::sin(3 * x)); }
};

auto line_series(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Bumps v{between(s, -0.15, 0.15), between(s, -1.0, 1.0)};
    const double k = between(s, 0.8, 3.0);
    const double end = between(s, 0.5, 2.0);
    return zip_results(line_born_terms(v, 0, end, 1, k, 60), scatter_amplitudes([&](double x) { return x > 0 && x < end ? v(x) : 0.0; }, -1, end + 1, k * k / 2, {.breakpoints = {0, end}}))
        .transform(unpacked([](const std::vector<LineWaves>& terms, const ScatteringAmplitudes& w) {
            LineWaves sum;
            for (const LineWaves& t : terms) {
                sum = {sum.transmitted + t.transmitted, sum.reflected_left + t.reflected_left, sum.reflected_right + t.reflected_right};
            }
            const double error = std::abs(sum.transmitted - w.transmitted) + std::abs(sum.reflected_left - w.reflected_left) + std::abs(sum.reflected_right - w.reflected_right);
            return verdict(error <= 1e-9, std::format("error {}", error));
        }))
        .value_or(fuzz::Verdict{"no value"});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto number = fuzz::mixed(fuzz::magnitudes(-3, 2, true), fuzz::any_real(), 0.2);
    const auto length = fuzz::mixed(fuzz::magnitudes(-2, 1, false), fuzz::any_real(), 0.1);
    const auto well = [](double g) { return [g](double p, double q) { return g / ((1 + p * p) * (1 + q * q)); }; };
    const auto wall = [](double g) { return [g](double x) { return g * std::exp(-x * x); }; };
    const auto orders = fuzz::integers(-1, 101);
    return fuzz::Suite("nimblecas.lippmann_schwinger", 30)
        .function("central_element", [=](double g, std::int64_t l, double p, double q, double reach) { return central_element(wall(g), static_cast<int>(l), p, q, reach); }, number, fuzz::integers(-1, 20), length, length, length)
        .function("partial_wave_t", [=](double g, double re, double im, double p, double scale) { return partial_wave_t(well(g), 1, {re, im}, p, 0.5, {.points = 16, .scale = scale}); }, number, number, number, length, length)
        .function("partial_wave_phase", [=](double g, double m, double k) { return partial_wave_phase(well(g), m, k, {.points = 16}); }, number, length, length)
        .function("partial_wave_born", [=](double g, double k, std::int64_t order) { return partial_wave_born(well(g), 1, k, static_cast<int>(order), {.points = 16}); }, number, length, orders)
        .function("born_amplitude", [=](double g, double m, double q, double reach) { return born_amplitude(wall(g), m, q, reach); }, number, length, length, length)
        .function("wave_amplitude", [](double a, double b, double k, double c) { return wave_amplitude(std::array{a, b}, k, c); }, number, number, length, number)
        .function("line_born_terms", [=](double g, double a, double b, double k, std::int64_t order) { return line_born_terms(wall(g), a, b, 1, k, static_cast<int>(order)).transform([](const std::vector<LineWaves>& all) { return all.back().transmitted; }); }, number, fuzz::magnitudes(-2, 1, true), fuzz::magnitudes(-2, 1, true), fuzz::magnitudes(-1, 1, false), fuzz::integers(-1, 5))
        .law("separable", separable, seeds)
        .law("unitary", unitary, seeds)
        .law("momentum_series", momentum_series, seeds)
        .law("cross_section", cross_section, seeds)
        .law("line_series", line_series, seeds)
        .run();
}
