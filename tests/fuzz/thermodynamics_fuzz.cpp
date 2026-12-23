// Fuzz tests for nimblecas.thermodynamics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.evalnum;
import nimblecas.thermodynamics;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(double a, double b, double relative) -> bool { return std::abs(a - b) <= relative * std::max(std::abs(a), std::abs(b)); }
auto real(fuzz::Source& s, double least, double greatest) -> double { return least + (greatest - least) * static_cast<double>(s.below(100001)) / 100000; }

// The chain rules: (A/B)_C (B/A)_C = 1, (A/B)_C (B/C)_A (C/A)_B = -1 and (A/D)_C = (A/B)_C (B/D)_C, at numbers.
auto chain(std::int64_t i, std::int64_t j, std::int64_t k, std::int64_t l) -> fuzz::Verdict {
    const auto a = static_cast<StateVariable>(i);
    const auto b = static_cast<StateVariable>(j);
    const auto c = static_cast<StateVariable>(k);
    const auto d = static_cast<StateVariable>(l);
    const std::unordered_map<std::string, double> at{{"P", 1.7}, {"V", 0.6}, {"T", 2.3}, {"S", 1.1}, {"C_P", 3.9}, {"alpha", 0.31}, {"kappa", 0.23}};
    const auto value = [&](StateVariable x, StateVariable y, StateVariable z) { return thermodynamic_derivative(x, y, z).and_then([&](const Expr& e) { return eval_double(e, at); }); };
    const auto ab = value(a, b, c);
    if (b == c) {
        return holds(!ab, "the same variable");
    }
    if (!ab) {
        return "a derivative";
    }
    if (a == c) {
        return holds(*ab == 0, "a constant");
    }
    if (a == b) {
        return holds(*ab == 1, "itself");
    }
    if (!near(*ab * value(b, a, c).value(), 1, 1e-10) || !near(*ab * value(b, c, a).value() * value(c, a, b).value(), -1, 1e-10)) {
        return "a chain rule";
    }
    return holds(d == c || near(value(a, d, c).value() + 1, *ab * value(b, d, c).value() + 1, 1e-10), "the chain rule");
}
// Maxwell's relations for a quadratic U, whose derivatives are linear equations.
auto maxwell(std::int64_t count, std::int64_t mask, bool negative) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(count);
    std::vector<ConjugatePair> pairs;
    std::vector<std::size_t> exchanged;
    for (std::size_t i = 0; i < n; ++i) {
        pairs.push_back({std::format("x{}", i), std::format("y{}", i), negative && i % 2 == 1});
        if ((mask >> i) % 2 == 1) {
            exchanged.push_back(i);
        }
    }
    const auto potential = legendre_potential(pairs, exchanged);
    const auto relations = maxwell_relations(pairs, exchanged);
    if (n == 0) {
        return holds(!potential && !relations, "no pairs");
    }
    if (!potential || !relations || relations->size() != n * (n - 1) / 2) {
        return "the number";
    }
    // A quadratic U = (sum x_i)^2 / 2 + sum x_i^2, so signed forces are s_i y_i = sum x + 2 x_i. Along a small change that keeps
    // the other natural variables constant, both derivatives are found by solving for the change of all x.
    for (const auto& [first, second, sign, third, fourth] : *relations) {
        const auto derivative = [&](const std::string& of, const std::string& by) {
            // d(y_i s_i) = D + 2 dx_i with D = sum dx. Natural i: dx_i = r_i, or s_i dy_i = r_i, so dx_i = (r_i - D) / 2.
            double fixed = 0;
            double free = 0;
            const auto change = [&](std::size_t i, const ConjugatePair& p) {
                const bool turned = std::ranges::contains(exchanged, i);
                return std::pair{turned, (turned ? p.force : p.displacement) == by ? (turned && p.negative ? -1.0 : 1.0) : 0.0};
            };
            for (std::size_t i = 0; const ConjugatePair& p : pairs) {
                const auto [turned, r] = change(i++, p);
                fixed += turned ? r / 2 : r;
                free += turned ? 0.5 : 0;
            }
            const double total = fixed / (1 + free);
            for (std::size_t i = 0; const ConjugatePair& p : pairs) {
                const auto [turned, r] = change(i++, p);
                const double dx = turned ? (r - total) / 2 : r;
                if (p.displacement == of) {
                    return dx;
                }
                if (p.force == of) {
                    return (p.negative ? -1 : 1) * (total + 2 * dx);
                }
            }
            return std::numeric_limits<double>::quiet_NaN();
        };
        if (!(std::abs(derivative(first, second) - sign * derivative(third, fourth)) < 1e-12)) {
            return std::format("d{}/d{}", first, second);
        }
    }
    return fuzz::pass();
}
// Each property against numerical derivatives of others.
auto helmholtz(std::int64_t a, std::int64_t b, std::int64_t c) -> fuzz::Verdict {
    const Expr f = parse(std::format("-T*log(V) - {}*T*log(T) - {}/V + {}*T^2/V", c, a, b)).value();
    const auto h = helmholtz_properties(f);
    if (!h) {
        return "no properties";
    }
    const auto at = [&](const Expr& e, double t, double v) { return eval_double(e, std::unordered_map<std::string, double>{{"T", t}, {"V", v}}).value(); };
    constexpr double t = 1.3;
    constexpr double v = 40;
    constexpr double s = 1e-4;
    const double p = at(h->pressure, t, v);
    const auto slope = [&](const Expr& e, bool by_t) { return by_t ? (at(e, t + s, v) - at(e, t - s, v)) / (2 * s) : (at(e, t, v + s) - at(e, t, v - s)) / (2 * s); };
    const double growth = -slope(h->pressure, true) / slope(h->pressure, false);
    const double cp = at(h->heat_capacity_pressure, t, v);
    return holds(near(p, -slope(f, false), 1e-6) && near(at(h->internal_energy, t, v), at(f, t, v) + t * at(h->entropy, t, v), 1e-10) &&
                     near(at(h->enthalpy, t, v), at(h->internal_energy, t, v) + p * v, 1e-10) && near(at(h->gibbs, t, v), at(f, t, v) + p * v, 1e-9) &&
                     near(at(h->heat_capacity_volume, t, v), slope(h->internal_energy, true), 1e-6) && near(cp, slope(h->enthalpy, true) + slope(h->enthalpy, false) * growth, 1e-5) &&
                     near(at(h->expansion, t, v), growth / v, 1e-5) && near(at(h->compressibility, t, v), -1 / (v * slope(h->pressure, false)), 1e-5) &&
                     std::abs(at(h->joule_thomson, t, v) - (t * growth - v) / cp) < 1e-4 * v,
                 "a property");
}

auto random_fluid(fuzz::Source& s) -> CubicFluid {
    const auto model = static_cast<CubicModel>(s.below(4));
    const double tc = real(s, 5, 900);
    const double pc = real(s, 1e5, 3e7);
    const double w = real(s, -0.2, 1);
    return {model, tc, pc, w};
}
auto isotherms(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const CubicFluid fluid = random_fluid(s);
    const double t = fluid.critical_temperature * real(s, 0.3, 3);
    const double p = fluid.critical_pressure * std::pow(10, real(s, -6, 2));
    const auto volumes = cubic_volumes(fluid, t, p);
    const auto c = cubic_parameters(fluid, t);
    if (!volumes || !c || (volumes->size() != 1 && volumes->size() != 3) || !std::ranges::is_sorted(*volumes) || (t > fluid.critical_temperature && volumes->size() != 1)) {
        return "the volumes";
    }
    for (const double v : *volumes) {
        // The error of P from that of v, near b as large as v / (v - b) in units of the last place.
        if (!near(cubic_pressure(fluid, t, v).value(), p, 1e-13 * v / (v - c->b) * (1 + kGasConstant * t / (v - c->b) / p))) {
            return "a volume";
        }
    }
    // d(log phi)/dP = (Z - 1) / P, d(G^R/RT)/dT = -H^R/(R T^2), and G^R = H^R - T S^R.
    const auto r = residual_properties(fluid, t, p);
    const double h = 1e-4;
    if (!r || !near(1 + r->log_fugacity, 1 + (r->enthalpy - t * r->entropy) / (kGasConstant * t), 1e-10)) {
        return "the residual Gibbs energy";
    }
    const FluidPhase phase = near(r->volume, volumes->front(), 1e-9) ? FluidPhase::liquid : FluidPhase::vapour;
    const auto log_phi = [&](double dt, double dp) { return residual_properties(fluid, t * (1 + dt), p * (1 + dp), phase).transform([](const ResidualProperties& x) { return x.log_fugacity; }); };
    const auto up = log_phi(0, h);
    const auto down = log_phi(0, -h);
    const auto hot = log_phi(h, 0);
    const auto cold = log_phi(-h, 0);
    const bool critical = std::abs(t / fluid.critical_temperature - 1) < 0.05;
    if (!up || !down || !hot || !cold || critical) {
        return fuzz::skip();
    }
    const double size = 1 + std::abs(r->log_fugacity) + r->compressibility;
    return holds(std::abs((*up - *down) / (2 * h) - (r->compressibility - 1)) < 1e-4 * size && std::abs((*hot - *cold) / (2 * h) + r->enthalpy / (kGasConstant * t)) < 1e-3 * size, "the slopes of the fugacity");
}
auto virial(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const CubicFluid fluid = random_fluid(s);
    const double t = fluid.critical_temperature * real(s, 0.5, 3);
    const auto c = cubic_parameters(fluid, t).value();
    const double v = 3000 * c.b;
    const auto two = cubic_virial(fluid, t).value();
    const double z = cubic_pressure(fluid, t, v).value() * v / (kGasConstant * t);
    if (std::abs(virial_factor(two, v).value() - z) > 1e-7) {
        return "the density series";
    }
    // Both series agree up to P^4.
    const auto& [b0, c0] = two;
    const std::array three{b0, c0, 0.0};
    const auto [b1, c1, d1] = virial_pressure_series(three, t).value();
    const double factor = virial_factor(three, v).value();
    const double p = factor * kGasConstant * t / v;
    return holds(std::abs(1 + p * (b1 + p * (c1 + p * d1)) - factor) < 1e-8, "the pressure series");
}
auto saturation(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const CubicFluid fluid = random_fluid(s);
    const double t = fluid.critical_temperature * real(s, 0.35, 0.995);
    const auto state = saturation_at(fluid, t);
    if (!state) {
        return "no saturation";
    }
    const auto liquid = residual_properties(fluid, t, state->pressure, FluidPhase::liquid);
    const auto vapour = residual_properties(fluid, t, state->pressure, FluidPhase::vapour);
    if (!liquid || !vapour || std::abs(liquid->log_fugacity - vapour->log_fugacity) > 1e-9 * (1 + std::abs(liquid->log_fugacity)) || !(state->latent_heat > 0)) {
        return "equal fugacities";
    }
    // Clapeyron's equation, and the inverse function.
    const double h = 1e-5;
    const auto above = saturation_at(fluid, t * (1 + h));
    const auto below = saturation_at(fluid, t * (1 - h));
    const double slope = (above->pressure - below->pressure) / (2 * h * t);
    const double clapeyron = clapeyron_slope(state->latent_heat, t, state->vapour_volume - state->liquid_volume).value();
    if (!near(slope, clapeyron, 1e-5)) {
        return std::format("Clapeyron: {} and {}", slope, clapeyron);
    }
    if (s.chance(0.2) && !near(saturation_at_pressure(fluid, state->pressure)->temperature, t, 1e-9)) {
        return "the temperature";
    }
    // Between the two pressures around saturation the stable phase changes.
    const auto dense = residual_properties(fluid, t, state->pressure * 1.001);
    const auto thin = residual_properties(fluid, t, state->pressure * 0.999);
    return holds(near(dense->volume, state->liquid_volume, 0.05) && near(thin->volume, state->vapour_volume, 0.05), "the stable phase");
}
auto states(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const RealFluid fluid{.equation = random_fluid(s), .heat_capacity = {real(s, 20, 60), real(s, 0, 0.1), real(s, 0, 1e-4)}};
    const double t = fluid.equation.critical_temperature * real(s, 1.1, 3);
    const double p = fluid.equation.critical_pressure * real(s, 0.01, 5);
    // dh = T ds + v dp along each of the two directions.
    const auto at = [&](double dt, double dp) { return fluid_state(fluid, t * (1 + dt), p * (1 + dp)).value(); };
    const double h = 1e-4;
    const auto here = at(0, 0);
    const double by_t = at(h, 0).enthalpy - at(-h, 0).enthalpy - t * (at(h, 0).entropy - at(-h, 0).entropy);
    const double by_p = at(0, h).enthalpy - at(0, -h).enthalpy - t * (at(0, h).entropy - at(0, -h).entropy) - here.volume * 2 * h * p;
    return holds(std::abs(by_t) < 1e-5 * h * kGasConstant * t * 100 && std::abs(by_p) < 1e-5 * h * kGasConstant * t * 100, std::format("dh = T ds + v dp: {} {}", by_t, by_p));
}
auto clausius(double p0, double t0, double l, double t) -> fuzz::Verdict {
    const auto p = clausius_clapeyron(p0, t0, l, t);
    if (!p) {
        return holds(l / (kGasConstant * std::min(t, t0)) > 100, "no pressure");
    }
    const auto back = latent_heat_between(p0, t0, *p, t);
    return holds(std::abs(t - t0) < 1 || (back && near(*back, l, 1e-9)), "the latent heat");
}
auto hostile(double a, double b) -> fuzz::Verdict {
    const CubicFluid odd{CubicModel::soave, a, b, 0.1};
    const auto fine = [](const Result<double>& x) { return !x || std::isfinite(*x); };
    const auto s = saturation_at(odd, a / 2);
    const auto r = residual_properties({CubicModel::peng_robinson, 300, 5e6, 0.1}, a, b);
    const auto f = fluid_state({.equation = {CubicModel::van_der_waals, 300, 5e6}, .heat_capacity = {a}}, 300, b);
    return holds((!s || (std::isfinite(s->pressure) && std::isfinite(s->latent_heat))) && (!r || (std::isfinite(r->log_fugacity) && std::isfinite(r->entropy) && r->volume > 0)) &&
                     (!f || std::isfinite(f->enthalpy)) && fine(cubic_pressure({CubicModel::redlich_kwong, 300, 5e6}, a, b)) && fine(clapeyron_slope(a, b, a)) && fine(clausius_clapeyron(a, b, a, b)) &&
                     fine(latent_heat_between(a, b, b, a)) && fine(virial_factor(std::array{a, b}, b)) && !helmholtz_properties(Expr::symbol("T")) && !fluid_state({}, 300, 1e5),
                 "a value that is not finite");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto any = fuzz::Arbitrary<double>::make();
    using fuzz::integers;
    using fuzz::reals;
    return fuzz::Suite("fuzz: nimblecas.thermodynamics")
        .function("thermodynamic_derivative", chain, integers(0, 7), integers(0, 7), integers(0, 7), integers(0, 7))
        .function("legendre_potential", maxwell, integers(0, 5), integers(0, 31), fuzz::Arbitrary<bool>::make())
        .function("maxwell_relations", maxwell, integers(0, 5), integers(0, 31), fuzz::Arbitrary<bool>::make())
        .function("helmholtz_properties", helmholtz, integers(0, 5), integers(0, 5), integers(1, 4))
        .function("cubic_parameters", isotherms, seeds)
        .function("cubic_pressure", isotherms, seeds)
        .function("cubic_volumes", isotherms, seeds)
        .function("residual_properties", isotherms, seeds)
        .function("cubic_virial", virial, seeds)
        .function("virial_factor", virial, seeds)
        .function("virial_pressure_series", virial, seeds)
        .function("saturation_at", saturation, seeds)
        .function("saturation_at_pressure", saturation, seeds)
        .function("clapeyron_slope", saturation, seeds)
        .function("clausius_clapeyron", clausius, reals(1, 1e6), reals(100, 900), reals(1e3, 1e5), reals(100, 900))
        .function("latent_heat_between", clausius, reals(1, 1e6), reals(100, 900), reals(1e3, 1e5), reals(100, 900))
        .function("fluid_state", states, seeds)
        .law("any argument", hostile, any, any)
        .run();
}
