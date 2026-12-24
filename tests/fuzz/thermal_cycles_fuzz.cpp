// Fuzz tests for nimblecas.thermal_cycles (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.thermodynamics;
import nimblecas.thermal_cycles;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(double a, const Result<double>& b, double relative) -> bool { return b.transform([&](double value) { return std::abs(a - value) <= relative * std::max(std::abs(a), std::abs(value)); }).value_or(false); }
auto real(fuzz::Source& s, double least, double greatest) -> double { return least + (greatest - least) * static_cast<double>(s.below(100001)) / 100000; }
auto random_gas(fuzz::Source& s) -> PerfectGas {
    const double k = real(s, 1.05, 1.67);
    const double t = real(s, 200, 400);
    const double p = real(s, 1e4, 1e6);
    return {k, t, p};
}

auto bounds(double hot, double cold) -> fuzz::Verdict {
    const double eta = carnot_efficiency(hot, cold).value_or(-1);
    if (cold > hot) {
        return holds(eta == -1 && !curzon_ahlborn_efficiency(hot, cold) && !carnot_refrigeration(hot, cold) && !carnot_heat_pump(hot, cold), "heat uphill");
    }
    // The engine run backwards is the heat pump; 1 - eta = (1 - eta_CA)^2.
    const auto ca = curzon_ahlborn_efficiency(hot, cold);
    if (!ca) { return "curzon_ahlborn_efficiency gives an error"; }
    const bool pumps = hot == cold || zip_results(carnot_heat_pump(hot, cold), carnot_refrigeration(hot, cold)).transform(unpacked([&](double pump, double cooling) {
        return near(pump * eta, 1, 1e-12) && near(cooling + 1, pump, 1e-9);
    })).value_or(false);
    return holds(near(1 - eta, (1 - *ca) * (1 - *ca), 1e-12) && *ca <= eta + 1e-15 && pumps, "the bounds");
}
// Balances of a gas cycle: the heats from the states, T ds along each path, and the efficiency below Carnot's.
auto sound_engine(const ThermalCycle& c) -> bool {
    const auto [cold, hot] = std::ranges::minmax(c.states | std::views::transform([](const FluidState& s) { return s.temperature; }));
    return near(c.work, c.heat_in - c.heat_out, 1e-12) && c.performance <= 1 - cold / hot + 1e-12 &&
           std::ranges::all_of(c.states, [](const FluidState& s) { return near(s.pressure * s.volume, kGasConstant * s.temperature, 1e-12); });
}
auto piston(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const PerfectGas gas = random_gas(s);
    const double r = real(s, 2, 25);
    const double a = s.chance(0.3) ? 1 : real(s, 1.01, 3);
    const double c = a == 1 || s.chance(0.7) ? real(s, 1.01, 2) : 1;
    const auto cycle = dual_cycle(gas, r, a, c);
    if (!cycle || !sound_engine(*cycle) || cycle->states.size() != 3UZ + (a > 1 ? 1 : 0) + (c > 1 ? 1 : 0)) {
        return "a cycle";
    }
    // The area in the p-v plane is the work: trapezoids for the straight parts, (p v - p' v') / (k - 1) for the adiabats.
    const auto& [states, in, out, work, eta] = *cycle;
    const auto adiabat = [&](const FluidState& x, const FluidState& y) { return (x.pressure * x.volume - y.pressure * y.volume) / (gas.heat_ratio - 1); };
    double area = adiabat(states.front(), states.at(1)) + adiabat(states.at(states.size() - 2), states.back());
    for (const auto& [x, y] : std::views::zip(states | std::views::drop(1), states | std::views::drop(2) | std::views::take(states.size() - 3))) {
        area += (x.pressure + y.pressure) / 2 * (y.volume - x.volume);
    }
    if (!near(area, work, 1e-9) || !near(states.front().volume, states.back().volume, 1e-12) || !near(states.at(states.size() - 2).entropy + 1000, states.back().entropy + 1000, 1e-12)) {
        return std::format("the area {} and the work {}", area, work);
    }
    if (a == 1) {
        return diesel_cycle(gas, r, c).transform([&](const auto& value) -> fuzz::Verdict { return holds(near(value.work, work, 1e-12), "Diesel"); }).value_or(fuzz::Verdict{"diesel_cycle gives an error"});
    }
    if (c > 1) { return fuzz::pass(); }
    return otto_cycle(gas, r, in).transform([&](const auto& value) -> fuzz::Verdict { return holds(near(value.work, work, 1e-9), "Otto"); }).value_or(fuzz::Verdict{"otto_cycle gives an error"});
}
auto turbine(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const PerfectGas gas = random_gas(s);
    const double r = real(s, 1.5, 30);
    const double hot = gas.temperature * std::pow(r, 1 - 1 / gas.heat_ratio) * real(s, 1.3, 4) / 0.6;
    BraytonOptions options{.compressor_efficiency = real(s, 0.6, 1), .turbine_efficiency = real(s, 0.6, 1), .regenerator = real(s, 0, 1), .stages = static_cast<int>(1 + s.below(4))};
    const auto cycle = brayton_cycle(gas, r, hot, options);
    if (!cycle || !sound_engine(*cycle) || cycle->states.size() != 4UZ * static_cast<std::size_t>(options.stages)) {
        return "a cycle";
    }
    // The work from the enthalpies along the shaft; entropy does not fall in a machine.
    double shaft = 0;
    for (std::size_t i = 0; i + 1 < cycle->states.size(); i += 2) {
        const FluidState& in = cycle->states.at(i);
        const FluidState& out = cycle->states.at(i + 1);
        shaft += in.enthalpy - out.enthalpy;
        if (out.entropy < in.entropy - 1e-9) {
            return "entropy";
        }
    }
    if (std::abs(shaft - cycle->work) > 1e-9 * cycle->heat_in) {
        return "the shaft";
    }
    // Better parts do not make it worse. With perfect parts and many stages it is Ericsson's cycle.
    auto better = options;
    better.regenerator = 1;
    const auto brayton_cycle_result = brayton_cycle(gas, r, hot, better);
    if (!brayton_cycle_result) { return "brayton_cycle gives an error"; }
    if (brayton_cycle_result->performance < cycle->performance - 1e-12) {
        return "the regenerator";
    }
    const auto many = brayton_cycle(gas, r, hot, {.regenerator = 1, .stages = 100});
    const auto ericsson = ericsson_cycle(gas, r, hot);
    if (!many || !ericsson) { return "brayton_cycle or ericsson_cycle gives an error"; }
    return holds(near(many->performance, ericsson->performance, 0.03) && many->performance <= ericsson->performance, "the limit");
}
auto isotherms(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const PerfectGas gas = random_gas(s);
    const double r = real(s, 1.1, 20);
    const double hot = gas.temperature * real(s, 1.1, 5);
    const double part = real(s, 0, 1);
    for (const auto& [some, all, fixed] : {std::tuple{stirling_cycle(gas, r, hot, part), stirling_cycle(gas, r, hot), true}, std::tuple{ericsson_cycle(gas, r, hot, part), ericsson_cycle(gas, r, hot), false}}) {
        if (!some || !all || !sound_engine(*some) || !near(all->performance, 1 - gas.temperature / hot, 1e-12) || some->performance > all->performance + 1e-14 || !near(some->work, all->work, 1e-9)) {
            return "the cycle";
        }
        const auto& p = some->states;
        const bool shape = fixed ? near(p.at(1).volume, p.at(2).volume, 1e-12) && near(p.at(3).volume, p.front().volume, 1e-12)
                                 : near(p.at(1).pressure, p.at(2).pressure, 1e-12) && near(p.at(3).pressure, p.front().pressure, 1e-12);
        // The heat of an isotherm is T ds.
        if (!shape || !near(all->heat_in, hot * (p.at(3).entropy - p.at(2).entropy), 1e-9)) {
            return "the states";
        }
    }
    return fuzz::pass();
}

auto random_fluid(fuzz::Source& s) -> RealFluid {
    const auto model = static_cast<CubicModel>(s.below(4));
    const double tc = real(s, 150, 650);
    const double pc = real(s, 2e6, 2e7);
    const double w = real(s, 0, 0.4);
    const double c0 = real(s, 25, 60);
    const double c1 = real(s, 0, 0.1);
    return {.equation = {model, tc, pc, w}, .heat_capacity = {c0, c1}};
}
auto inversion(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const RealFluid fluid = random_fluid(s);
    const double t = fluid.equation.critical_temperature * real(s, 0.5, 2);
    const double p = fluid.equation.critical_pressure * (s.chance(0.5) ? real(s, 0.01, 0.95) : real(s, 1.2, 4));
    const auto state = fluid_state(fluid, t, p);
    if (!state) { return "fluid_state gives an error"; }
    const auto a = state_from_entropy(fluid, p, state->entropy);
    const auto b = state_from_enthalpy(fluid, p, state->enthalpy);
    if (!a || !b || a->quality || b->quality || !near(a->state.temperature, t, 1e-7) || !near(b->state.temperature, t, 1e-7) || !near(a->state.volume, state->volume, 1e-5)) {
        return "one phase";
    }
    const auto pair = saturation_at(fluid.equation, fluid.equation.critical_temperature * real(s, 0.5, 0.98));
    if (!pair) { return "saturation_at gives an error"; }
    const auto liquid = fluid_state(fluid, pair->temperature, pair->pressure, FluidPhase::liquid);
    if (!liquid) { return "fluid_state gives an error"; }
    const double q = real(s, 0.01, 0.99);
    const auto wet = state_from_enthalpy(fluid, pair->pressure, liquid->enthalpy + q * pair->latent_heat);
    const auto same = state_from_entropy(fluid, pair->pressure, liquid->entropy + q * pair->latent_heat / pair->temperature);
    return holds(wet && same && std::abs(wet->quality.value_or(-1) - q) < 1e-6 && std::abs(same->quality.value_or(-1) - q) < 1e-6, "two phases");
}
auto plant(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const RealFluid fluid = random_fluid(s);
    const double pc = fluid.equation.critical_pressure;
    const double low = pc * real(s, 0.02, 0.2);
    const bool above = s.chance(0.3);
    const double high = pc * (above ? real(s, 1.1, 3) : real(s, 0.3, 0.9));
    RankineOptions options{.pump_efficiency = real(s, 0.5, 1), .turbine_efficiency = real(s, 0.5, 1)};
    if (above || s.chance(0.6)) {
        options.superheat = fluid.equation.critical_temperature * real(s, 1.05, 1.6);
        if (s.chance(0.5)) {
            options.reheat = std::sqrt(low * high);
        }
    }
    const auto cycle = rankine_cycle(fluid, low, high, options);
    if (!cycle) {
        return "no cycle";
    }
    const auto& states = cycle->states;
    // Pump and turbines: the work from the enthalpies, and no loss of entropy.
    double shaft = 0;
    double hottest = 0;
    for (std::size_t i = 0; i + 1 < states.size(); i += 2) {
        shaft += states.at(i).enthalpy - states.at(i + 1).enthalpy;
        hottest = std::max(hottest, states.at(i).temperature);
        if (states.at(i + 1).entropy < states.at(i).entropy - 1e-6) {
            return "entropy";
        }
    }
    return holds(std::abs(shaft - cycle->work) < 1e-8 * cycle->heat_in && cycle->performance < 1 - states.front().temperature / hottest && states.size() == (options.reheat ? 6 : 4), "the balance");
}
auto cooler(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const RealFluid fluid = random_fluid(s);
    const double tc = fluid.equation.critical_temperature;
    const double cold = tc * real(s, 0.55, 0.75);
    const double hot = cold + tc * real(s, 0.02, 0.2);
    const CompressionOptions options{.superheat = real(s, 0, 10), .subcooling = real(s, 0, 5), .compressor_efficiency = real(s, 0.5, 1)};
    const auto cycle = vapour_compression_cycle(fluid, cold, hot, options);
    if (!cycle) {
        return "no cycle";
    }
    const auto& st = cycle->states;
    const double shaft = st.at(1).enthalpy - st.front().enthalpy;
    return holds(near(-cycle->work, shaft, 1e-7) && cycle->performance > 0 && cycle->performance < carnot_refrigeration(hot - options.subcooling, cold + options.superheat).value_or(1e300) + 1e-9 &&
                     near(st.at(2).enthalpy + 1e5, st.at(3).enthalpy + 1e5, 1e-9) && st.at(3).entropy >= st.at(2).entropy - 1e-6,
                 "the balance");
}
auto hostile(double a, double b, double c) -> fuzz::Verdict {
    const PerfectGas gas{};
    const PerfectGas odd{a, b, c};
    const RealFluid fluid{.equation = {CubicModel::soave, 370, 4e6, 0.15}, .heat_capacity = {40}};
    const auto fine = [](const Result<ThermalCycle>& r) { return !r || (std::isfinite(r->work) && std::isfinite(r->performance) && r->heat_in > 0); };
    const auto known = [](const Result<WetState>& r) { return !r || (std::isfinite(r->state.enthalpy) && r->state.volume > 0); };
    return holds(fine(dual_cycle(gas, a, b, c)) && fine(dual_cycle(odd, 5, 2, 2)) && fine(otto_cycle(odd, a, b)) && fine(diesel_cycle(odd, a, b)) && fine(brayton_cycle(gas, a, b, {a, b, c, 2})) &&
                     fine(brayton_cycle(odd, 3, 1000)) && fine(stirling_cycle(gas, a, b, c)) && fine(ericsson_cycle(odd, a, b, c)) && fine(rankine_cycle(fluid, a, b, {.superheat = c})) &&
                     fine(rankine_cycle(fluid, 1e6, 3e6, {.superheat = a, .reheat = b, .pump_efficiency = c})) && fine(vapour_compression_cycle(fluid, a, b)) &&
                     fine(vapour_compression_cycle(fluid, 250, 300, {a, b, c})) && known(state_from_entropy(fluid, a, b)) && known(state_from_enthalpy(fluid, 1e6, a)) && !rankine_cycle({}, 1e5, 1e6),
                 "a value that is not finite");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto any = fuzz::Arbitrary<double>::make();
    const auto kelvin = fuzz::reals(1, 2000);
    return fuzz::Suite("fuzz: nimblecas.thermal_cycles")
        .function("carnot_efficiency", bounds, kelvin, kelvin)
        .function("curzon_ahlborn_efficiency", bounds, kelvin, kelvin)
        .function("carnot_refrigeration", bounds, kelvin, kelvin)
        .function("carnot_heat_pump", bounds, kelvin, kelvin)
        .function("dual_cycle", piston, seeds)
        .function("otto_cycle", piston, seeds)
        .function("diesel_cycle", piston, seeds)
        .function("brayton_cycle", turbine, seeds)
        .function("stirling_cycle", isotherms, seeds)
        .function("ericsson_cycle", isotherms, seeds)
        .function("state_from_entropy", inversion, seeds)
        .function("state_from_enthalpy", inversion, seeds)
        .function("rankine_cycle", plant, seeds)
        .function("vapour_compression_cycle", cooler, seeds)
        .law("any argument", hostile, any, any, any)
        .run();
}
