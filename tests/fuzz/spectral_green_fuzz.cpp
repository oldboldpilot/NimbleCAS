// Fuzz tests for nimblecas.spectral_green (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Sums over frequencies against partial sums of their definition, the condition of periodicity and the jump in imaginary time, spectra against the sum over their parts, and
// the relations between the components.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.railway;
import nimblecas.spectral_green;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;
using enum Statistics;
constexpr double kPi = std::numbers::pi;

auto verdict(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }
auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }
auto between(fuzz::Source& s, double low, double high) -> double { return low + (high - low) * unit(s); }

auto some_poles(fuzz::Source& s, int least_order) -> std::vector<GreenPole> {
    std::vector<GreenPole> poles;
    const std::uint64_t count = 1 + s.below(3);
    for ([[maybe_unused]] const std::uint64_t i : std::views::iota(std::uint64_t{0}, count)) {
        const double re = between(s, 0.2, 2.0) * (s.below(2) == 0 ? -1 : 1);
        const double im = between(s, -0.4, 0.4);
        const double weight = between(s, -2.0, 2.0);
        poles.push_back({.energy = {re, im}, .weight = {weight, between(s, -1.0, 1.0)}, .order = least_order + static_cast<int>(s.below(4))});
    }
    return poles;
}

// With all orders above 2 the partial sums converge fast, and the rest is an integral.
auto by_definition(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const auto poles = some_poles(s, 3);
    const Statistics kind = s.below(2) == 0 ? fermi : bose;
    const double temperature = between(s, 0.4, 2.0);
    const double tau = between(s, 0.05, 0.95) / temperature;
    constexpr std::int64_t kTerms = 20000;
    struct Sums {
        Z plain;
        Z turned;
    };
    return zip_results(matsubara_sum(poles, kind, temperature), matsubara_time(poles, kind, temperature, tau), try_fold(std::views::iota(-kTerms, kTerms), Sums{}, [&](Sums sums, std::int64_t n) {
               return matsubara_frequency(kind, n, temperature).and_then([&](double w) {
                   return pole_green(poles, Z{0.0, w}).transform([&](Z g) { return Sums{sums.plain + temperature * g, sums.turned + temperature * std::polar(1.0, -w * tau) * g}; });
               });
           }))
        .transform(unpacked([&](Z sum, Z time, const Sums& direct) {
            const double size = 1 + std::abs(direct.plain) + std::abs(direct.turned);
            return verdict(std::abs(sum - direct.plain) <= 1e-8 * size && std::abs(time - direct.turned) <= 1e-8 * size, std::format("{} and {} from the definition", std::abs(sum - direct.plain), std::abs(time - direct.turned)));
        }))
        .value_or(fuzz::Verdict{"no sum"});
}

// G(+0) - G(-0) = -1 times the weights of the simple poles, G(-0) = -+G(1 / T), and -dG/dtau = e G for a simple pole.
auto in_time(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    auto poles = some_poles(s, 1);
    const Statistics kind = s.below(2) == 0 ? fermi : bose;
    const double temperature = between(s, 0.4, 2.0);
    const double end = 1 / temperature;
    Z weights;
    for (const GreenPole& p : poles) {
        weights += p.order == 1 ? p.weight : Z{};
    }
    const double tiny = 1e-9 * end;
    return zip_results(matsubara_sum(poles, kind, temperature), matsubara_time(poles, kind, temperature, tiny), matsubara_time(poles, kind, temperature, end - tiny))
        .transform(unpacked([&](Z before, Z after, Z last) {
            const double size = 1 + std::abs(before) + std::abs(after);
            const double sign = kind == fermi ? -1 : 1;
            return verdict(std::abs(after - before + weights) <= 1e-7 * size && std::abs(before - sign * last) <= 1e-7 * size, std::format("jump {}, ends {}", std::abs(after - before + weights), std::abs(before - sign * last)));
        }))
        .value_or(fuzz::Verdict{"no value"});
}

// A band of straight pieces against its closed form: the integral of (c + d e) / (z - e) is (c + d z) log((z - a) / (z - b)) - d (b - a).
auto bands(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const double a = between(s, -2.0, -0.5);
    const double b = between(s, 0.5, 2.0);
    const double middle = between(s, -0.3, 0.3);
    const std::array height{between(s, 0.0, 1.0), between(s, 0.0, 1.0), between(s, 0.0, 1.0)};
    const auto density = [&](double e) { return e < middle ? height[0] + (height[1] - height[0]) * (e - a) / (middle - a) : height[1] + (height[2] - height[1]) * (e - middle) / (b - middle); };
    const double x = between(s, -2.5, 2.5);
    const std::uint64_t kind = s.below(3);
    const double y = kind == 0 ? 0.0 : kind == 1 ? std::pow(10.0, between(s, -12.0, 0.0)) : between(s, 0.0, 2.0);
    if (std::min({std::abs(x - a), std::abs(x - b), std::abs(x - middle)}) < 1e-3) {
        return fuzz::pass();
    }
    const Z z{x, y};
    const auto piece = [&](double from, double to, double at_from, double at_to) {
        const double d = (at_to - at_from) / (to - from);
        // For real z between the ends the logarithm has the imaginary part -pi.
        const Z log = std::log(Z{std::hypot(x - from, y) / std::hypot(x - to, y)}) + Z{0.0, std::atan2(y, x - from) - std::atan2(y, x - to)};
        return (at_from + d * (z - from)) * log - d * (to - from);
    };
    const Z want = piece(a, middle, height[0], height[1]) + piece(middle, b, height[1], height[2]);
    return green_of_spectrum({.density = density, .from = a, .to = b, .breakpoints = {middle}}, z)
        .transform([&](Z g) { return verdict(std::abs(g - want) <= 1e-8 * (std::abs(want) + 0.1), std::format("{} {} for {} {}", g.real(), g.imag(), want.real(), want.imag())); })
        .value_or(fuzz::Verdict{"no value"});
}

// A narrow box is a level.
auto levels(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const double e = between(s, 0.3, 2.0) * (s.below(2) == 0 ? -1 : 1);
    const Statistics kind = s.below(2) == 0 ? fermi : bose;
    const double temperature = between(s, 0.4, 2.0);
    const double tau = between(s, 0.05, 0.95) / temperature;
    constexpr double kWidth = 1e-4;
    const Spectrum box{.density = [](double) { return 1 / kWidth; }, .from = e - kWidth / 2, .to = e + kWidth / 2};
    return zip_results(time_of_spectrum(box, kind, temperature, tau), matsubara_time(std::array{GreenPole{.energy = e}}, kind, temperature, tau))
        .transform(unpacked([&](double band, Z level) { return verdict(std::abs(band - level) <= 1e-6 * std::abs(level), std::format("{} and {}", band, level.real())); }))
        .value_or(fuzz::Verdict{"no value"});
}

auto components(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Statistics kind = s.below(2) == 0 ? fermi : bose;
    const double w = between(s, 0.05, 3.0) * (s.below(2) == 0 ? -1 : 1);
    const double temperature = between(s, 0.2, 3.0);
    const double re = between(s, -2.0, 2.0);
    const Z g{re, -between(s, 0.01, 2.0)};
    return equilibrium_components(kind, g, w, temperature)
        .transform([&](const EquilibriumComponents& c) {
            const double size = 1e-14 * (std::abs(c.greater) + std::abs(c.lesser) + std::abs(g));
            const double sign = kind == fermi ? -1 : 1;
            return verdict(std::abs(c.retarded - c.advanced - (c.greater - c.lesser)) <= 4 * size && std::abs(c.greater - sign * std::exp(w / temperature) * c.lesser) <= 4 * size * (1 + std::exp(w / temperature)) && std::abs(c.keldysh - c.feynman - c.dyson) <= 4 * size &&
                               std::abs(c.feynman - c.advanced - c.greater) <= 4 * size,
                           "the relations between the components");
        })
        .value_or(fuzz::Verdict{"no value"});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto number = fuzz::mixed(fuzz::magnitudes(-3, 2, true), fuzz::any_real(), 0.2);
    const auto length = fuzz::mixed(fuzz::magnitudes(-2, 1, false), fuzz::any_real(), 0.1);
    const auto which = fuzz::integers(0, 1);
    const auto kind = [](std::int64_t k) { return k == 0 ? fermi : bose; };
    const auto poles = [](double e, std::int64_t order) { return std::array{GreenPole{.energy = {e, 0.5}, .order = static_cast<int>(order)}, GreenPole{.energy = -e}}; };
    const auto orders = fuzz::integers(0, 21);
    const auto band = [](double a, double b) { return Spectrum{.density = [](double e) { return 1 / (1 + e * e); }, .from = a, .to = b}; };
    return fuzz::Suite("nimblecas.spectral_green", 60)
        .function("occupation", [=](std::int64_t k, double e, double t) { return occupation(kind(k), e, t); }, which, number, length)
        .function("matsubara_frequency", [=](std::int64_t k, std::int64_t n, double t) { return matsubara_frequency(kind(k), n, t); }, which, fuzz::integers(std::numeric_limits<std::int64_t>::min(), std::numeric_limits<std::int64_t>::max()), length)
        .function("pole_green", [=](double e, std::int64_t order, double re, double im) { return pole_green(poles(e, order), {re, im}); }, number, orders, number, number)
        .function("matsubara_sum", [=](double e, std::int64_t order, std::int64_t k, double t) { return matsubara_sum(poles(e, order), kind(k), t); }, number, orders, which, length)
        .function("matsubara_time", [=](double e, std::int64_t order, std::int64_t k, double t, double tau) { return matsubara_time(poles(e, order), kind(k), t, tau); }, number, orders, which, length, length)
        .function("green_of_spectrum", [=](double a, double b, double re, double im) { return green_of_spectrum(band(a, b), {re, im}); }, number, number, number, number)
        .function("time_of_spectrum", [=](double a, double b, std::int64_t k, double t, double tau) { return time_of_spectrum(band(a, b), kind(k), t, tau); }, number, number, which, length, length)
        .function("free_density_of_states", [](std::int64_t n, double m, double e) { return free_density_of_states(static_cast<int>(n), m, e); }, fuzz::integers(0, 101), length, number)
        .function("equilibrium_components", [=](std::int64_t k, double re, double im, double w, double t) { return equilibrium_components(kind(k), {re, im}, w, t); }, which, number, number, number, length)
        .law("by_definition", by_definition, seeds)
        .law("in_time", in_time, seeds)
        .law("bands", bands, seeds)
        .law("levels", levels, seeds)
        .law("components", components, seeds)
        .run();
}
