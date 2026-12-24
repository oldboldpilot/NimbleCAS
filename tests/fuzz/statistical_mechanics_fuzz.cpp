// Fuzz tests for nimblecas.statistical_mechanics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.evalnum;
import nimblecas.statistical_mechanics;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expression_of(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto close(const Result<double>& a, double b, double relative, double absolute = 0.0) -> bool {
    return a.transform([&](double value) { return std::abs(value - b) <= absolute + relative * std::max(std::abs(value), std::abs(b)); }).value_or(false);
}
auto power(double exponent) -> double { return std::pow(10.0, exponent); }
// f' at x by a central difference of order 4.
template <class F>
auto slope(F f, double x, double h) -> double {
    return (8 * (f(x + h) - f(x - h)) - (f(x + 2 * h) - f(x - 2 * h))) / (12 * h);
}

// Any levels: the definition by a direct sum, the third law, a shift of all energies.
auto ensemble(std::uint64_t seed, double exponent) -> fuzz::Verdict {
    fuzz::Source source(seed);
    std::vector<double> energies;
    for (auto count = source.below(9); count > 0; --count) {
        energies.push_back(fuzz::reals(-50, 50).draw(source));
    }
    const double t = power(exponent);
    std::vector<EnergyLevel> levels;
    std::vector<EnergyLevel> shifted;
    for (const double e : energies) {
        levels.push_back({.energy = e, .degeneracy = 1});
        shifted.push_back({.energy = e + 3, .degeneracy = 1});
    }
    const auto r = canonical_ensemble(levels, t);
    if (levels.empty()) {
        return holds(!r, "no levels");
    }
    const auto s = canonical_ensemble(shifted, t);
    if (!r || !s) {
        return "refused";
    }
    const double low = std::ranges::min(energies);
    double z = 0.0;
    for (const double e : energies) {
        z += std::exp(-(e - low) / t);
    }
    const auto n = static_cast<double>(energies.size());
    return holds(close(r->log_partition, std::log(z) - low / t, 1e-12, 1e-12) && r->energy >= low - 1e-12 &&
                     r->entropy >= -1e-9 * (1 + std::abs(low) / t) && r->entropy <= std::log(n) + 1e-9 * (1 + std::abs(low) / t) &&
                     r->heat_capacity >= 0 && close(s->energy, r->energy + 3, 1e-12, 1e-11) &&
                     close(r->free_energy, r->energy - t * r->entropy, 1e-12, 1e-9),
                 "the ensemble");
}
// The closed forms are those of long lists of levels.
auto oscillator(double exponent, double quantum) -> fuzz::Verdict {
    const double t = quantum * power(exponent);
    std::vector<EnergyLevel> levels;
    for (int n = 0; n < 4000; ++n) {
        levels.push_back({.energy = (n + 0.5) * quantum, .degeneracy = 1});
    }
    const auto a = oscillator_ensemble(quantum, t);
    const auto b = canonical_ensemble(levels, t);
    return holds(a && b && close(a->energy, b->energy, 1e-11) && close(a->log_partition, b->log_partition, 1e-11, 1e-12) &&
                     close(a->entropy, b->entropy, 1e-10, 1e-10) && close(a->heat_capacity, b->heat_capacity, 1e-10, 1e-10),
                 "the sum over the levels");
}
auto rotor(double exponent, double constant) -> fuzz::Verdict {
    const double t = constant * power(exponent);
    std::vector<EnergyLevel> levels;
    for (int l = 0; l < 600; ++l) {
        levels.push_back({.energy = constant * l * (l + 1), .degeneracy = 2.0 * l + 1});
    }
    const auto a = rotor_ensemble(constant, t);
    const auto b = canonical_ensemble(levels, t);
    return holds(a && b && close(a->energy, b->energy, 1e-11, 1e-300) && close(a->log_partition, b->log_partition, 1e-11, 1e-12) &&
                     close(a->heat_capacity, b->heat_capacity, 1e-10, 1e-10),
                 "the sum over the levels");
}
// The symbolic route against the numeric one, for a two-level system.
auto symbolic(std::int64_t gap, std::int64_t degeneracy, double beta) -> fuzz::Verdict {
    const auto text = std::format("ln(1 + {}*exp(-{}*beta))", degeneracy, gap);
    const auto s = symbolic_thermodynamics(expression_of(text));
    const std::array levels{EnergyLevel{0, 1}, EnergyLevel{static_cast<double>(gap), static_cast<double>(degeneracy)}};
    const auto n = canonical_ensemble(levels, 1 / beta);
    const auto value = [&](const Expr& e) { return eval_double(e, "beta", beta).value_or(std::nan("")); };
    return holds(s && n && close(value(s->energy), n->energy, 1e-10, 1e-12) && close(value(s->entropy), n->entropy, 1e-10, 1e-12) &&
                     close(value(s->heat_capacity), n->heat_capacity, 1e-9, 1e-12) &&
                     close(value(s->variance), n->heat_capacity / beta / beta, 1e-9, 1e-12),
                 text);
}
// The Gibbs relation at fixed volume: dE = T dS, S = (5/3 E - mu) / T for a gas of free particles.
template <class F>
auto gibbs(F gas) {
    return [gas](double exponent) -> fuzz::Verdict {
        const double t = power(exponent);
        const auto value = gas(t);
        if (!value) {
            return "refused";
        }
        const double h = 1e-3 * t;
        const auto energy = [&](double x) { return gas(x)->energy; };
        const auto entropy = [&](double x) {
            const auto v = gas(x);
            return (5.0 / 3 * v->energy - v->chemical_potential) / x;
        };
        const double heat = slope(energy, t, h);
        return holds(close(heat, t * slope(entropy, t, h), 1e-6, 1e-8) && heat > 0 && value->condensate >= 0 && value->condensate < 1,
                     std::format("dE = T dS at t = {}", t));
    };
}
auto single(double exponent, double exponent2) -> fuzz::Verdict {
    const double m = power(exponent);
    const double t = power(exponent2);
    const auto a = thermal_wavelength(m, t);
    const auto b = thermal_wavelength(4 * m, t);
    const auto s = sackur_tetrode(t);
    const auto u = sackur_tetrode(t * std::numbers::e);
    return holds(a && b && close(*a, 2 * *b, 1e-14) && s && u && close(*u, *s + 1, 1e-13, 1e-13), "scaling");
}
// Both models: between the classical value 1 and 0, falling with x; Debye's is Einstein's averaged.
auto solids(double x) -> fuzz::Verdict {
    const auto e = einstein_heat_capacity(x);
    const auto d = debye_heat_capacity(x);
    const auto e2 = einstein_heat_capacity(x * 1.01);
    const auto d2 = debye_heat_capacity(x * 1.01);
    constexpr int steps = 400;
    double sum = 0.0;
    for (int i = 0; i <= steps; ++i) {
        const double u = static_cast<double>(i) / steps;
        const auto einstein_heat_capacity_result = einstein_heat_capacity(x * u);
        if (!einstein_heat_capacity_result) { return "einstein_heat_capacity gives an error"; }
        sum += (i == 0 || i == steps ? 1 : i % 2 == 0 ? 2 : 4) * 3 * u * u * *einstein_heat_capacity_result;
    }
    return holds(e && d && e2 && d2 && *e <= 1 && *d <= 1 && *e2 <= *e && *d2 <= *d && *e <= *d + 1e-14 &&
                     close(sum / steps / 3, *d, 1e-6),
                 std::format("heat capacity: {} and {}", *d, sum / steps / 3));
}
// The integral against closed forms: hard core with a well, and Lennard-Jones by its series.
auto virial(double t, double width, double depth, double scale) -> fuzz::Verdict {
    const auto lj = second_virial([&](double r) { const double s = std::pow(scale / r, 6); return 4 * (s * s - s); }, t, scale);
    const auto series = lennard_jones_virial(t);
    if (!lj || !series || !close(*lj, *series * std::pow(scale, 3), 1e-7, 1e-7 * std::pow(scale, 3))) {
        return std::format("Lennard-Jones: {} and {}", lj.value_or(std::nan("")), series.value_or(std::nan("")));
    }
    const auto well = second_virial(
        [&](double r) { return r < scale ? std::numeric_limits<double>::infinity() : r < width * scale ? -depth : 0.0; }, t, scale,
        std::array{scale, width * scale});
    const double want = 2 * std::numbers::pi / 3 * std::pow(scale, 3) * (1 - (std::pow(width, 3) - 1) * std::expm1(depth / t));
    return holds(well && close(*well, want, 1e-6, 1e-6 * std::pow(scale, 3)), std::format("a square well: {} and {}", well.value_or(0), want));
}
// The ring by the sum over all states, and derivatives of the free energy of the chain.
auto chain(double j, double h, double exponent, std::int64_t n) -> fuzz::Verdict {
    const double t = power(exponent);
    double top = -std::numeric_limits<double>::infinity();
    std::vector<double> exponents;
    for (std::uint64_t state = 0; state < std::uint64_t{1} << static_cast<unsigned>(n); ++state) {
        double energy = 0.0;
        for (std::int64_t i = 0; i < n; ++i) {
            const auto spin = [&](std::int64_t k) { return (state >> static_cast<unsigned>(k % n) & 1U) != 0 ? 1.0 : -1.0; };
            energy -= j * spin(i) * spin(i + 1) + h * spin(i);
        }
        exponents.push_back(-energy / t);
        top = std::max(top, exponents.back());
    }
    double sum = 0.0;
    for (const double e : exponents) {
        sum += std::exp(e - top);
    }
    const auto ring = ising_ring_log_partition(j, h, t, n);
    if (!ring || !close(*ring, top + std::log(sum), 1e-12, 1e-12)) {
        return std::format("the ring: {} and {}", ring.value_or(std::nan("")), top + std::log(sum));
    }
    const auto c = ising_chain(j, h, t);
    const auto field = [&](double x) { return ising_chain(j, x, t).transform([](const auto& chain) { return chain.free_energy; }).value_or(std::nan("")); };
    const auto beta = [&](double b) { return ising_chain(j, h, 1 / b).transform([&](const auto& chain) { return chain.free_energy * b; }).value_or(std::nan("")); };
    const double scale = 1 + (std::abs(j) + std::abs(h)) / t;
    // The magnetization changes over the width t e^(-2 j / t) around the field 0, and away from it over |h|. A
    // smaller step only adds rounding.
    const double step = 1e-3 * std::min({1.0, t, std::max(std::abs(h), t * std::exp(-2 * std::abs(j) / t))});
    const double rounding = 1e-14 * t * scale / step;  // of the difference quotient, if the step has to be tiny
    return holds(t < 0.3 || (c && close(c->magnetization, -slope(field, h, step), 1e-5, 1e-6 * scale + rounding) &&
                             close(c->energy, slope(beta, 1 / t, 1e-3 / t), 1e-5, 1e-6 * scale)),
                 "the derivatives of the free energy");
}
// Onsager: energy and heat capacity are derivatives of the free energy; duality of high and low T.
auto square(double k, double j) -> fuzz::Verdict {
    const double critical = std::asinh(1.0) / 2;
    if (std::abs(k - critical) < 0.01) {
        return fuzz::skip();
    }
    const auto at = [&](double x) { return ising_square(j, std::abs(j) / x); };
    const auto r = at(k);
    if (!r) {
        return "refused";
    }
    const auto log_z = [&](double x) { return -at(x)->free_energy * x / std::abs(j); };
    const auto energy = [&](double x) { return at(x)->energy / std::abs(j); };
    const double h = 1e-4 * std::min(1.0, k);
    // sinh 2K sinh 2K* = 1 and ln Z(K) = ln Z(K*) + ln sinh 2K.
    const double dual = std::asinh(1 / std::sinh(2 * k)) / 2;
    return holds(close(r->energy / std::abs(j), -slope(log_z, k, h), 1e-7, 1e-8) &&
                     close(r->heat_capacity, -k * k * slope(energy, k, h), 1e-6, 1e-7) &&
                     close(log_z(k), log_z(dual) + std::log(std::sinh(2 * k)), 1e-9, 1e-9) &&
                     (r->magnetization > 0) == (k > critical) && r->magnetization <= 1 && r->entropy >= 0 &&
                     close(ising_critical_temperature(j), std::abs(j) / critical, 1e-14),
                 std::format("the square lattice at K = {}", k));
}
// The counts: all states, symmetric for bipartite lattices, and the open lattice against its transpose.
auto counts(std::int64_t rows, std::int64_t columns) -> fuzz::Verdict {
    const auto open = ising_state_counts(rows, columns, false);
    const auto turned = ising_state_counts(columns, rows, false);
    const auto torus = ising_state_counts(rows, columns, true);
    if (!open || open != turned || torus.has_value() != (rows >= 3 && columns >= 3)) {
        return "the transpose or the range";
    }
    const std::int64_t all = std::int64_t{1} << static_cast<unsigned>(rows * columns);
    const auto sum = [](const std::vector<std::int64_t>& v) { return std::ranges::fold_left(v, std::int64_t{0}, std::plus{}); };
    if (sum(*open) != all || !std::ranges::equal(*open, *open | std::views::reverse) || (torus && sum(*torus) != all)) {
        return "the number of states";
    }
    // The mean number of broken bonds is half of the bonds.
    if (!torus) {
        return fuzz::pass();
    }
    std::int64_t first = 0;
    for (const auto& [k, c] : std::views::zip(std::views::iota(std::int64_t{0}), *torus)) {
        first += k * c;
    }
    return holds(first == rows * columns * all && torus->front() == 2 && torus == ising_state_counts(columns, rows, true), "the torus");
}
auto mean_field(double j, std::int64_t neighbours, double h, double exponent) -> fuzz::Verdict {
    const auto z = static_cast<double>(neighbours);
    const double t = power(exponent);
    const auto m = mean_field_magnetization(j, z, h, t);
    const auto opposite = mean_field_magnetization(j, z, -h, t);
    if (!m || !opposite) {
        return "refused";
    }
    const double k = j * z / t;
    // It solves the equation, is stable, and is not 0 below the critical temperature.
    const double f = std::tanh(k * *m + h / t);
    return holds(close(*m, f, 1e-9 * (1 + k), 1e-12) && k * (1 - *m * *m) <= 1 + 1e-6 * (1 + k) && (h == 0 || *opposite == -*m) &&
                     (h != 0 || (*m > 0) == (k > 1)),
                 std::format("m = {}, tanh = {}", *m, f));
}
auto hostile(double a, double b, double c) -> fuzz::Verdict {
    const auto fine = [](const auto& r) { return r.has_value() || r.error() != MathError::syntax_error; };
    const auto finite = [](const Result<double>& r) { return !r || std::isfinite(*r); };
    return holds(fine(oscillator_ensemble(a, b)) && fine(fermi_gas(a)) && fine(bose_gas(a)) && fine(ising_chain(a, b, c)) &&
                     fine(ising_square(a, b)) && finite(thermal_wavelength(a, b)) && finite(sackur_tetrode(a)) &&
                     finite(einstein_heat_capacity(a)) && finite(debye_heat_capacity(a)) && finite(lennard_jones_virial(a)) &&
                     finite(ising_ring_log_partition(a, b, c, 7)) && finite(mean_field_magnetization(a, 4, b, c)),
                 "a value that is not finite");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    using fuzz::reals;
    const auto wild = fuzz::Arbitrary<double>::make();
    return fuzz::Suite("fuzz: nimblecas.statistical_mechanics", 60)
        .function("canonical_ensemble", ensemble, fuzz::Arbitrary<std::uint64_t>::make(), reals(-2, 4))
        .function("oscillator_ensemble", oscillator, reals(-1.5, 2), reals(0.1, 10))
        .function("rotor_ensemble", rotor, reals(-1.5, 4), reals(0.1, 10))
        .function("symbolic_thermodynamics", symbolic, integers(1, 5), integers(1, 9), reals(0.1, 4))
        .function("fermi_gas", gibbs([](double t) { return fermi_gas(t); }), reals(-1.3, 1.5))
        .function("bose_gas", gibbs([](double t) { return bose_gas(t); }), reals(0.01, 1.5))
        .function("thermal_wavelength", single, reals(-30, 0), reals(-6, 9))
        .function("sackur_tetrode", single, reals(-30, 0), reals(-6, 9))
        .function("einstein_heat_capacity", solids, reals(0, 60))
        .function("debye_heat_capacity", solids, reals(0, 60))
        .function("second_virial", virial, reals(0.7, 20), reals(1.1, 3), reals(0, 2), reals(0.3, 5))
        .function("lennard_jones_virial", virial, reals(0.7, 20), reals(1.1, 3), reals(0, 2), reals(0.3, 5))
        .function("ising_chain", chain, reals(-3, 3), reals(-2, 2), reals(-1, 1), integers(1, 8))
        .function("ising_ring_log_partition", chain, reals(-3, 3), reals(-2, 2), reals(-1, 1), integers(1, 8))
        .function("ising_square", square, reals(0.05, 2), reals(-3, -0.5))
        .function("ising_critical_temperature", square, reals(0.05, 2), reals(0.5, 3))
        .function("ising_state_counts", counts, integers(1, 5), integers(1, 5))
        .function("mean_field_magnetization", mean_field, reals(0, 3), integers(0, 12), reals(-2, 2), reals(-1, 2))
        .law("any numbers", hostile, wild, wild, wild)
        .run();
}
