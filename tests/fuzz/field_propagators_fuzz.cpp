// Fuzz tests for nimblecas.field_propagators (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The equation of Klein and Gordon by finite differences, dG_n / dr = -2 pi r G_(n+2) between one and three dimensions, the relations between the seven, the
// jump of the slope at t = 0 for a mode, and detailed balance of its lines.

import std;
import nimblecas.core;
import nimblecas.field_propagators;
import nimblecas.fuzz;
import nimblecas.railway;

using namespace nimblecas;
using namespace nimblecas::green;

namespace {

using Z = std::complex<double>;
using enum Propagator;
using Kernel = std::function<Result<Z>(double)>;
constexpr std::array kAll{retarded, advanced, feynman, dyson, greater, lesser, keldysh};

auto verdict(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }
auto unit(fuzz::Source& s) -> double { return (static_cast<double>(s.below(1'000'000)) + 0.5) / 1'000'000.0; }
auto between(fuzz::Source& s, double low, double high) -> double { return low + (high - low) * unit(s); }

// Two derivatives of the polynomial through nine points.
struct Jet {
    Z first;
    Z second;
    double size = 0.0;
};
auto jet(const Kernel& f, double x, double h) -> Result<Jet> {
    constexpr std::array kFirst{4.0 / 5, -1.0 / 5, 4.0 / 105, -1.0 / 280};
    constexpr std::array kSecond{8.0 / 5, -1.0 / 5, 8.0 / 315, -1.0 / 560};
    return f(x)
        .and_then([&](Z middle) {
            return try_fold(std::views::enumerate(std::views::zip(kFirst, kSecond)), Jet{.first = {}, .second = -205.0 / 72 * middle, .size = std::abs(middle)}, [&](Jet j, const auto& entry) {
                const auto& [k, weights] = entry;
                const double step = h * static_cast<double>(k + 1);
                return zip_results(f(x - step), f(x + step)).transform(unpacked([&](Z low, Z high) {
                    j.first += std::get<0>(weights) * (high - low);
                    j.second += std::get<1>(weights) * (high + low);
                    j.size = std::max({j.size, std::abs(low), std::abs(high)});
                    return j;
                }));
            });
        })
        .transform([&](const Jet& j) { return Jet{.first = j.first / h, .second = j.second / (h * h), .size = j.size}; });
}

struct Event {
    Propagator which = feynman;
    double mass = 1.0;
    double t = 0.0;
    double r = 1.0;
    double temperature = 0.0;
};
// Away from the cone by at least 0.4.
auto event(fuzz::Source& s) -> Event {
    const Propagator which = kAll.at(s.below(kAll.size()));
    const double mass = between(s, 0.3, 3.0);
    const double r = between(s, 0.6, 2.5);
    const double apart = between(s, 0.4, 2.0);
    const double late = s.below(2) == 0 || r < apart ? r + apart : r - apart;
    const double t = s.below(2) == 0 ? late : -late;
    return {which, mass, t, r, s.below(2) == 0 ? 0.0 : between(s, 0.2, 2.0)};
}
auto value(const Event& e, int d, double t, double r) -> Result<Z> {
    return field_propagator(e.which, d, e.mass, t, r, e.temperature).transform([](const ConeValue& v) { return v.value; });
}

auto klein_gordon(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Event e = event(s);
    const int d = 1 + static_cast<int>(s.below(3));
    constexpr double h = 0.01;
    return zip_results(value(e, d, e.t, e.r), jet([&](double t) { return value(e, d, t, e.r); }, e.t, h), jet([&](double r) { return value(e, d, e.t, r); }, e.r, h), d == 1 ? value(e, 3, e.t, e.r) : Result<Z>{Z{}})
        .transform(unpacked([&](Z g, const Jet& time, const Jet& place, Z higher) {
            const Z rest = time.second - place.second - (d - 1) / e.r * place.first + e.mass * e.mass * g;
            const Z ladder = d == 1 ? place.first + 2 * std::numbers::pi * e.r * higher : Z{};
            return verdict(std::abs(rest) <= 1e-7 * (time.size + place.size) && std::abs(ladder) <= 1e-9 * (place.size + 1e-300), std::format("{} and {} are left of {}", std::abs(rest), std::abs(ladder), time.size));
        }))
        .value_or(fuzz::Verdict{"no value"});
}

auto relations(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Event e = event(s);
    const int d = 1 + static_cast<int>(s.below(3));
    const double energy = between(s, 0.2, 3.0);
    const auto same = [&](const std::function<Result<Z>(Propagator, double)>& g) {
        return try_transform(kAll, [&](Propagator which) { return g(which, e.t); }).and_then([&](const std::vector<Z>& v) {
            return zip_results(g(retarded, -e.t), g(lesser, -e.t)).transform(unpacked([&](Z back, Z turned) {
                const double size = 1e-14 * (std::abs(v[4]) + std::abs(v[0]) + std::abs(v[1]));
                return std::abs(v[6] - v[4] - v[5]) <= size && std::abs(v[2] + v[3] - v[6]) <= size && std::abs(v[2] - v[3] - v[0] - v[1]) <= size && std::abs(v[1] - back) <= size && std::abs(v[4] - turned) <= size && std::abs(v[4] + std::conj(v[5])) <= size;
            }));
        });
    };
    return zip_results(same([&](Propagator which, double t) { return mode_propagator(which, energy, t, e.temperature); }),
                       same([&](Propagator which, double t) { return field_propagator(which, d, e.mass, t, e.r, e.temperature).transform([](const ConeValue& v) { return v.value; }); }),
                       same([&](Propagator which, double t) { return field_propagator(which, 3, e.mass, t, e.r).transform([](const ConeValue& v) { return Z{v.shell}; }); }))
        .transform(unpacked([&](bool modes, bool fields, bool shells) { return verdict(modes && fields && shells, std::format("modes {}, fields {}, shells {}", modes, fields, shells)); }))
        .value_or(fuzz::Verdict{"no value"});
}

auto one_mode(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s{seed};
    const Propagator which = kAll.at(s.below(kAll.size()));
    const double energy = between(s, 0.2, 3.0);
    const double temperature = between(s, 0.1, 3.0);
    const double t = between(s, 0.2, 4.0) * (s.below(2) == 0 ? -1 : 1);
    const double source = which == dyson ? -1 : which == greater || which == lesser || which == keldysh ? 0 : 1;
    constexpr double h = 1e-6;
    const auto g = [&](double time) { return mode_propagator(which, energy, time, temperature); };
    return zip_results(g(t), jet(g, t, 0.02), g(h), g(0.0), g(-h), propagator_lines(greater, energy, 0.5 * energy, temperature), propagator_lines(which, energy, 0.5 * energy, temperature))
        .transform(unpacked([&](Z now, const Jet& j, Z above, Z at, Z below, const PropagatorLines& up, const PropagatorLines& lines) {
            const double balance = up.at_energy.imag() / up.at_minus_energy.imag() / std::exp(energy / temperature);
            // The lines are the transform: at t = 0 those of the functions without a principal part add up to 2 pi G(0).
            const bool sum = source != 0 || std::abs(lines.at_energy + lines.at_minus_energy - 2 * std::numbers::pi * at) <= 1e-13 * std::abs(at);
            const bool resolvent = std::abs(lines.principal * (energy * energy * 0.75) - source) <= 1e-14;
            return verdict(std::abs(j.second + energy * energy * now) <= 1e-9 * (1 + j.size) && std::abs((above + below - 2.0 * at) / h - source) <= 1e-4 * (1 + std::abs(at)) && std::abs(balance - 1) <= 1e-13 && sum && resolvent, std::format("the slope jumps by {}, balance {}, {} {}", ((above + below - 2.0 * at) / h).real(), balance, sum, resolvent));
        }))
        .value_or(fuzz::Verdict{"no value"});
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::mapped(fuzz::integers(0, 1'000'000'000), [](std::int64_t v) { return static_cast<std::uint64_t>(v); });
    const auto number = fuzz::mixed(fuzz::magnitudes(-3, 2, true), fuzz::any_real(), 0.2);
    const auto length = fuzz::mixed(fuzz::magnitudes(-2, 1, false), fuzz::any_real(), 0.1);
    const auto kinds = fuzz::integers(0, 6);
    const auto kind = [](std::int64_t k) { return kAll.at(static_cast<std::size_t>(k)); };
    return fuzz::Suite("nimblecas.field_propagators", 60)
        .function("mode_propagator", [=](std::int64_t k, double e, double t, double temperature) { return mode_propagator(kind(k), e, t, temperature); }, kinds, length, number, length)
        .function("propagator_lines", [=](std::int64_t k, double e, double w, double temperature) { return propagator_lines(kind(k), e, w, temperature); }, kinds, length, number, length)
        .function("field_propagator", [=](std::int64_t k, std::int64_t d, double m, double t, double r, double temperature) { return field_propagator(kind(k), static_cast<int>(d), m, t, r, temperature); }, kinds, fuzz::integers(0, 4), length, number, length, length)
        .law("klein_gordon", klein_gordon, seeds)
        .law("relations", relations, seeds)
        .law("one_mode", one_mode, seeds)
        .run();
}
