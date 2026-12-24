// Fuzz tests for nimblecas.nuclear (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.nuclear;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

namespace k = nuclear_constants;
constexpr double pi = std::numbers::pi;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto close(const Result<double>& a, double b, double relative) -> bool {
    return a.transform([&](double value) { return std::abs(value - b) <= relative * std::max(std::abs(value), std::abs(b)); }).value_or(false);
}
auto drawn(fuzz::Source& s, double lo, double hi) -> double { return fuzz::reals(lo, hi).draw(s); }
// Spread over orders of magnitude.
auto spread(fuzz::Source& s, double lo, double hi) -> double { return std::pow(10.0, drawn(s, lo, hi)); }

auto masses(std::int64_t a, std::int64_t z) -> fuzz::Verdict {
    const bool valid = a >= 1 && a <= 400 && z >= 0 && z <= a;
    const auto b = binding_energy(a, z);
    const auto m = nuclear_mass(a, z);
    const auto best = most_bound_charge(a);
    const auto r = nuclear_radius(a);
    if (b.has_value() != valid || m.has_value() != valid || best.has_value() != (a >= 1 && a <= 400) ||
        r.has_value() != best.has_value()) {
        return "the range";
    }
    if (!valid) {
        return fuzz::pass();
    }
    const auto n = static_cast<double>(a);
    return binding_energy(a, *best).transform([&](const auto& value) -> fuzz::Verdict { return holds(close(*m + *b, static_cast<double>(z) * k::proton_mass + (n - static_cast<double>(z)) * k::neutron_mass, 1e-14) &&
                     value >= *b && close(std::pow(*r / 1.2, 3), n, 1e-13) &&
                     close(binding_energy(a, z, {.volume = 2, .surface = 0, .coulomb = 0, .asymmetry = 0, .pairing = 0}),
                           2 * n, 1e-15),
                 "mass, valley or radius"); }).value_or(fuzz::Verdict{"binding_energy gives an error"});
}

// Random networks. Amounts are positive, conserved when nothing leaves, and those of two half times.
auto network(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto n = static_cast<std::size_t>(fuzz::integers(1, 6).draw(s));
    std::vector<double> amounts;
    for (std::size_t i = 0; i < n; ++i) {
        amounts.push_back(s.chance(0.4) ? 0.0 : drawn(s, 0, 10));
    }
    std::vector<DecayBranch> branches;
    bool closed = true;
    for (auto count = fuzz::integers(0, 8).draw(s); count > 0; --count) {
        const auto from = static_cast<std::size_t>(s.below(n));
        const auto to = static_cast<std::size_t>(s.below(n));
        const bool leaves = to == from;
        const double rate = spread(s, -6, 4);
        closed = closed && !leaves;
        branches.push_back({.from = from, .to = leaves ? std::nullopt : std::optional{to}, .rate = rate});
    }
    const double t = spread(s, -4, 3);
    const auto whole = decay_network(amounts, branches, t);
    const auto half = decay_network(amounts, branches, t / 2);
    const auto twice = half ? decay_network(*half, branches, t / 2) : half;
    if (!whole || !twice) {
        return "refused";
    }
    double before = 0.0;
    double after = 0.0;
    for (const auto& [a, x, y] : std::views::zip(amounts, *whole, *twice)) {
        before += a;
        after += x;
        if (x < 0 || !(close(x, y, 1e-9) || std::max(x, y) < 1e-290)) {
            return std::format("two half steps: {} and {}", x, y);
        }
    }
    return holds(closed ? close(before, after, 1e-9) : after <= before * (1 + 1e-9), "the number of nuclei");
}
// The chain against the formula of Bateman, for rates that are well apart.
auto chain(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto n = static_cast<std::size_t>(fuzz::integers(1, 5).draw(s));
    std::vector<double> rates;
    for (std::size_t i = 0; i < n; ++i) {
        rates.push_back(static_cast<double>(i * 2 + 1) + drawn(s, 0, 1));
    }
    for (std::size_t i = n; i > 1; --i) {
        std::swap(rates.at(i - 1), rates.at(static_cast<std::size_t>(s.below(i))));
    }
    std::vector<double> start(n, 0.0);
    start.front() = 1.0;
    const double t = drawn(s, 0.2, 2);
    const auto got = decay_chain(start, rates, t);
    double sum = 0.0;
    double size = 0.0;
    double front = 1.0;
    for (std::size_t i = 0; i < n; ++i) {
        double term = std::exp(-rates.at(i) * t);
        for (std::size_t j = 0; j < n; ++j) {
            term /= j == i ? 1.0 : rates.at(j) - rates.at(i);
        }
        sum += term;
        size += std::abs(term);
        front *= i + 1 < n ? rates.at(i) : 1.0;
    }
    return holds(got && std::abs(got->back() - front * sum) <= 1e-12 * front * size + 1e-13 * got->back(), "the formula of Bateman");
}
auto shells(std::int64_t z, std::int64_t n) -> fuzz::Verdict {
    const auto state = shell_model_ground_state(z, n);
    if (z < 0 || n < 0 || z > 184 || n > 184 || z + n == 0) {
        return holds(!state && state == std::unexpected(MathError::domain_error), "the range");
    }
    if (z % 2 != 0 && n % 2 != 0) {
        return holds(!state && state == std::unexpected(MathError::not_implemented), "odd-odd");
    }
    // One nucleon more or less than a closure has the level that was last closed or is next.
    return holds(state && state == shell_model_ground_state(n, z) && state->twice_spin % 2 == (z + n) % 2 &&
                     (!is_magic(z) || !is_magic(n) || *state == SpinParity{}),
                 "the state");
}
// Conservation of energy and momentum in the laboratory, from the returned energies and angles.
auto kinematics(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const double a = s.chance(0.2) ? 0.0 : spread(s, 0, 5);
    const double target = spread(s, 0, 5);
    const double b = s.chance(0.2) ? 0.0 : spread(s, 0, 5);
    const double recoil = spread(s, 0, 5);
    const std::array products{b, recoil};
    const auto least = threshold_energy(a, target, products);
    if (!least) { return "threshold_energy gives an error"; }
    const double kinetic = *least * (1 + spread(s, -3, 1)) + spread(s, -3, 4);
    if (*least > 0 && two_body_kinematics(*least * (1 - 1e-6), a, target, b, recoil, 1.0)) {
        return "a reaction below the threshold";
    }
    const auto f = two_body_kinematics(kinetic, a, target, b, recoil, drawn(s, 0, pi));
    if (!f) {
        return "refused above the threshold";
    }
    const auto p = [](double energy, double mass) { return std::sqrt(energy * (energy + 2 * mass)); };
    const double pb = p(f->energy_b, b);
    const double pr = p(f->energy_recoil, recoil);
    const auto q = q_value(std::array{a, target}, products);
    if (!q) { return "q_value gives an error"; }
    const double size = kinetic + a + target + b + recoil;
    return holds(std::abs(f->energy_b + f->energy_recoil - kinetic - *q) <= 1e-12 * size &&
                     std::abs(pb * std::cos(f->angle_b) + pr * std::cos(f->angle_recoil) - p(kinetic, a)) <= 1e-11 * size &&
                     std::abs(pb * std::sin(f->angle_b) - pr * std::sin(f->angle_recoil)) <= 1e-11 * size,
                 std::format("energy or momentum: a {} target {} b {} recoil {} at {}", a, target, b, recoil, kinetic));
}
auto barrier(double energy, double z1, double z2, double mass) -> fuzz::Verdict {
    const auto g = gamow_factor(energy, z1, z2, mass);
    const auto c = coulomb_barrier(z1, z2, energy);
    const bool valid = std::isfinite(energy) && energy > 0 && std::isfinite(z1) && std::isfinite(z2);
    if ((!valid && (g || c)) || (g && !(*g >= 0 && *g <= 1))) {
        return "the range";
    }
    // A greater energy penetrates more; the barrier falls as 1/r.
    const auto more = gamow_factor(energy * 2, z1, z2, mass);
    const auto far = coulomb_barrier(z1, z2, energy * 2);
    return holds((!g || !more || *more >= *g) && (!c || !far || close(*far * 2, *c, 1e-15) || std::abs(*far) < 1e-300), "monotonic");
}
// The total is the integral of the differential section, by Simpson's rule; Mott tends to Rutherford.
auto photon(double exponent, double angle) -> fuzz::Verdict {
    const double e = std::pow(10.0, exponent);
    double sum = 0.0;
    constexpr int steps = 2000;
    // In ln(1 + 2x (1 - cos)), which spreads the forward peak.
    const double x = e / k::electron_mass;
    const double top = std::log1p(2 * x);
    for (int i = 0; i <= steps; ++i) {
        const double v = std::expm1(top * i / steps);
        const double weight = i == 0 || i == steps ? 1 : i % 2 == 0 ? 2 : 4;
        const double sine = std::sqrt(std::clamp(v / x / 2, 0.0, 1.0));
        const auto klein_nishina_result = klein_nishina(e, 2 * std::asin(sine));
        if (!klein_nishina_result) { return "klein_nishina gives an error"; }
        sum += weight * *klein_nishina_result * (1 + v) / x;
    }
    sum *= 2 * pi * top / steps / 3;
    const auto total = klein_nishina_total(e);
    const auto after = compton_energy(e, angle);
    return holds(total && close(*total, sum, 1e-9) && after && *after <= e &&
                     close(1 / *after - 1 / e, 2 * std::pow(std::sin(angle / 2), 2) / k::electron_mass, 1e-9 + 1e-15 / x / std::pow(std::sin(angle / 2), 2)),
                 std::format("{} is not the integral {}", total.value_or(-1), sum));
}
auto charged(double exponent, double z, double angle) -> fuzz::Verdict {
    const double e = std::pow(10.0, exponent);
    const auto r = rutherford_cross_section(e, 1, z, angle);
    const auto scaled = rutherford_cross_section(2 * e, 2, z, angle);
    // A slow electron: Mott is Rutherford at the kinetic energy.
    const double slow = 1e-7;
    const auto mott = mott_cross_section(k::electron_mass + slow, z, angle);
    const auto same = rutherford_cross_section(slow, 1, z, angle);
    const auto fast = mott_cross_section(k::electron_mass + e, z, angle);
    return holds(r && scaled && close(*r, *scaled, 1e-14) && mott && same && close(*mott, *same, 1e-5) && fast && *fast >= 0,
                 "Rutherford and Mott");
}
// The maximum is at the resonance for constant 1/k^2, and unitarity bounds it.
auto resonance(double exponent, double width, double in, double out) -> fuzz::Verdict {
    const double e = std::pow(10.0, exponent);
    const Resonance r{.energy = 1.0, .width = width, .width_in = in * width, .width_out = out * width};
    const auto here = breit_wigner(e, 500, r);
    const double limit = 4 * pi * k::hbar_c * k::hbar_c / (1000 * e);
    const auto edge = breit_wigner(1.0 + width / 2, 500, r);
    const auto peak = breit_wigner(1.0, 500, r);
    return holds(here && *here >= 0 && *here <= limit * (1 + 1e-14) && edge && peak &&
                     close(*edge * (1.0 + width / 2) * 2, *peak, 1e-12 + 1e-15 / width),
                 "the half width or the unitary limit");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto wild = fuzz::Arbitrary<double>::make();
    const auto a = integers(-2, 410);
    return fuzz::Suite("fuzz: nimblecas.nuclear", 300)
        .function("binding_energy", masses, a, a)
        .function("nuclear_mass", masses, integers(1, 400), integers(0, 200))
        .function("most_bound_charge", masses, integers(1, 400), integers(0, 200))
        .function("nuclear_radius", masses, integers(1, 400), integers(0, 200))
        .function("decay_network", network, seeds)
        .function("decay_chain", chain, seeds)
        .function("shell_model_ground_state", shells, integers(-2, 190), integers(-2, 190))
        .function("is_magic", shells, integers(0, 184), integers(0, 184))
        .function("q_value", kinematics, seeds)
        .function("threshold_energy", kinematics, seeds)
        .function("two_body_kinematics", kinematics, seeds)
        .function("coulomb_barrier", barrier, wild, wild, wild, wild)
        .function("gamow_factor", barrier, reals(0.001, 10), reals(0, 90), reals(0, 90), reals(1, 1e5))
        .function("klein_nishina", photon, reals(-6, 4), reals(0.1, pi))
        .function("klein_nishina_total", photon, reals(-2.5, -1.5), reals(0.1, pi))
        .function("compton_energy", photon, reals(-3, 3), reals(0.1, pi))
        .function("rutherford_cross_section", charged, reals(-3, 4), reals(1, 90), reals(0.01, pi))
        .function("mott_cross_section", charged, reals(-3, 4), reals(1, 90), reals(0.01, pi))
        .function("breit_wigner", resonance, reals(-3, 3), reals(1e-6, 2), reals(0, 1), reals(0, 1))
        .excluded("shell_levels", "a constant table: the known-answer tests check its closures")
        .law("ShellLevel::name", [](std::int64_t i) {
                 const auto all = shell_levels();
                 const auto level = *std::ranges::next(all.begin(), i % std::ranges::ssize(all));
                 return holds(level.name().ends_with(std::format("{}/2", level.twice_j)) && level.name().starts_with(std::to_string(level.n)),
                              level.name());
             }, integers(0, 100))
        .run();
}
