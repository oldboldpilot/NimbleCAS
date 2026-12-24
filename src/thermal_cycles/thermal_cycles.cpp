// @author Olumuyiwa Oluwasanmi

module nimblecas.thermal_cycles;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.scalar_root;
import nimblecas.thermodynamics;

namespace nimblecas {
namespace {

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
auto within(double v, double least, double greatest) -> bool { return v >= least && v <= greatest; }
auto part(double v) -> bool { return within(v, 1e-6, 1); }
auto temperatures(double hot, double cold) -> bool { return cold > 0 && cold <= hot && std::isfinite(hot); }

auto closed(ThermalCycle c, bool engine) -> Result<ThermalCycle> {
    c.work = c.heat_in - c.heat_out;
    c.performance = engine ? c.work / c.heat_in : c.heat_in / -c.work;
    const bool good = c.heat_in > 0 && c.heat_out >= 0 && std::isfinite(c.performance) && std::ranges::all_of(c.states, [](const FluidState& s) {
        return std::isfinite(s.volume) && s.volume > 0 && std::isfinite(s.pressure) && std::isfinite(s.enthalpy) && std::isfinite(s.entropy);
    });
    return good && (engine || c.work < 0) ? Result<ThermalCycle>{std::move(c)} : domain<ThermalCycle>();
}

// The gas with its heat capacities.
struct Gas {
    double cv = 0.0;
    double cp = 0.0;
    [[nodiscard]] auto at(double t, double p) const -> FluidState {
        constexpr double t0 = 298.15;
        return {.temperature = t, .pressure = p, .volume = kGasConstant * t / p, .enthalpy = cp * (t - t0), .entropy = cp * std::log(t / t0) - kGasConstant * std::log(p / 101325)};
    }
};
auto gas_of(const PerfectGas& g, double hottest) -> Result<Gas> {
    if (!within(g.heat_ratio, 1.0001, 10) || !within(g.temperature, 1e-3, 1e6) || !within(hottest, 1e-3, 1e6) || !within(g.pressure, 1e-6, 1e12)) {
        return domain<Gas>();
    }
    const double cv = kGasConstant / (g.heat_ratio - 1);
    return Gas{.cv = cv, .cp = cv + kGasConstant};
}

// Stirling's and Ericsson's cycles differ in the heat capacity between the isotherms.
auto two_isotherms(const PerfectGas& start, double ratio, double hottest, double regenerator, bool isochores) -> Result<ThermalCycle> {
    if (!(ratio > 1) || !(ratio <= 1e6) || !within(regenerator, 0, 1) || !(hottest > start.temperature)) {
        return domain<ThermalCycle>();
    }
    return gas_of(start, hottest).and_then([&](const Gas& gas) {
        const double cold = start.temperature;
        const double p = start.pressure;
        const double rise = isochores ? hottest / cold : 1;
        const double left = (1 - regenerator) * (isochores ? gas.cv : gas.cp) * (hottest - cold);
        const double each = kGasConstant * std::log(ratio);
        return closed({.states = {gas.at(cold, p), gas.at(cold, p * ratio), gas.at(hottest, p * ratio * rise), gas.at(hottest, p * rise)}, .heat_in = each * hottest + left, .heat_out = each * cold + left}, true);
    });
}

auto mixed(const FluidState& liquid, const FluidState& vapour, double quality) -> FluidState {
    const auto blend = [&](double a, double b) { return a + quality * (b - a); };
    return {.temperature = liquid.temperature,
            .pressure = liquid.pressure,
            .volume = blend(liquid.volume, vapour.volume),
            .enthalpy = blend(liquid.enthalpy, vapour.enthalpy),
            .entropy = blend(liquid.entropy, vapour.entropy)};
}
struct SaturatedPair {
    FluidState liquid;
    FluidState vapour;
};
auto pair_at_pressure(const RealFluid& fluid, double pressure) -> Result<SaturatedPair> {
    return saturation_at_pressure(fluid.equation, pressure).and_then([&](const Saturation& s) {
        const auto liquid = fluid_state(fluid, s.temperature, s.pressure, FluidPhase::liquid);
        const auto vapour = fluid_state(fluid, s.temperature, s.pressure, FluidPhase::vapour);
        return liquid && vapour ? Result<SaturatedPair>{{*liquid, *vapour}} : make_error<SaturatedPair>(liquid ? vapour.error() : liquid.error());
    });
}

// The state at this pressure where `property` of it is `wanted`.
auto state_from(const RealFluid& fluid, double pressure, double wanted, const std::function<double(const FluidState&)>& property) -> Result<WetState> {
    if (!std::isfinite(wanted)) {
        return domain<WetState>();
    }
    const double critical = fluid.equation.critical_temperature;
    double lo = 0.2 * critical * (1 + 1e-12);
    double hi = 5 * critical;
    auto phase = FluidPhase::stable;
    if (const auto pair = pressure < fluid.equation.critical_pressure ? pair_at_pressure(fluid, pressure) : domain<SaturatedPair>()) {
        const double least = property(pair->liquid);
        const double most = property(pair->vapour);
        if (wanted >= least && wanted <= most) {
            const double quality = (wanted - least) / (most - least);
            return WetState{.state = mixed(pair->liquid, pair->vapour, quality), .quality = quality};
        }
        const bool liquid = wanted < least;
        phase = liquid ? FluidPhase::liquid : FluidPhase::vapour;
        (liquid ? hi : lo) = pair->liquid.temperature;
    }
    const auto miss = [&](double t) { return fluid_state(fluid, t, pressure, phase).transform([&](const FluidState& s) { return property(s) - wanted; }); };
    return bracketed_zero(miss, lo, hi).and_then([&](double t) {
        return fluid_state(fluid, t, pressure, phase).and_then([&](const FluidState& s) -> Result<WetState> {
            // At a jump from liquid to vapour the property is not reached. R T is the scale of an enthalpy, R that of an entropy.
            const double scale = kGasConstant * std::max(1.0, std::abs(wanted) / kGasConstant);
            return std::abs(property(s) - wanted) <= 1e-9 * scale ? Result<WetState>{WetState{.state = s}} : make_error<WetState>(MathError::not_converged);
        });
    });
}

// The end of an adiabatic machine from `from` to `pressure`: a compressor needs more than the isentropic work, a turbine
// gives less.
auto machine(const RealFluid& fluid, const FluidState& from, double pressure, double efficiency) -> Result<FluidState> {
    return state_from_entropy(fluid, pressure, from.entropy).and_then([&](const WetState& ideal) -> Result<FluidState> {
        if (efficiency == 1) {
            return ideal.state;
        }
        const double change = ideal.state.enthalpy - from.enthalpy;
        const double enthalpy = from.enthalpy + (pressure > from.pressure ? change / efficiency : change * efficiency);
        return state_from_enthalpy(fluid, pressure, enthalpy).transform([](const WetState& s) { return s.state; });
    });
}

}  // namespace

auto carnot_efficiency(double hot, double cold) -> Result<double> { return temperatures(hot, cold) ? Result<double>{(hot - cold) / hot} : domain<double>(); }
auto curzon_ahlborn_efficiency(double hot, double cold) -> Result<double> { return temperatures(hot, cold) ? Result<double>{1 - std::sqrt(cold / hot)} : domain<double>(); }
auto carnot_refrigeration(double hot, double cold) -> Result<double> {
    const double out = cold / (hot - cold);
    return temperatures(hot, cold) && std::isfinite(out) ? Result<double>{out} : domain<double>();
}
auto carnot_heat_pump(double hot, double cold) -> Result<double> {
    const double out = hot / (hot - cold);
    return temperatures(hot, cold) && std::isfinite(out) ? Result<double>{out} : domain<double>();
}

auto dual_cycle(const PerfectGas& start, double compression, double pressure_ratio, double cutoff) -> Result<ThermalCycle> {
    if (!(compression > 1) || !(compression <= 1e6) || !within(pressure_ratio, 1, 1e6) || !within(cutoff, 1, compression)) {
        return domain<ThermalCycle>();
    }
    const double k = start.heat_ratio;
    const double t1 = start.temperature;
    const double t2 = t1 * std::pow(compression, k - 1);
    const double t3 = t2 * pressure_ratio;
    const double t4 = t3 * cutoff;
    const double t5 = t4 * std::pow(cutoff / compression, k - 1);
    return gas_of(start, t4).and_then([&](const Gas& gas) {
        const double p2 = start.pressure * std::pow(compression, k);
        ThermalCycle out{.states = {gas.at(t1, start.pressure), gas.at(t2, p2)}, .heat_in = gas.cv * (t3 - t2) + gas.cp * (t4 - t3), .heat_out = gas.cv * (t5 - t1)};
        // A heating that does nothing gives no state.
        if (pressure_ratio > 1) {
            out.states.push_back(gas.at(t3, p2 * pressure_ratio));
        }
        if (cutoff > 1) {
            out.states.push_back(gas.at(t4, p2 * pressure_ratio));
        }
        out.states.push_back(gas.at(t5, start.pressure * t5 / t1));
        return closed(std::move(out), true);
    });
}
auto otto_cycle(const PerfectGas& gas, double compression, double heat) -> Result<ThermalCycle> {
    const double cv = kGasConstant / (gas.heat_ratio - 1);
    return heat > 0 ? dual_cycle(gas, compression, 1 + heat / (cv * gas.temperature * std::pow(compression, gas.heat_ratio - 1)), 1) : domain<ThermalCycle>();
}
auto diesel_cycle(const PerfectGas& gas, double compression, double cutoff) -> Result<ThermalCycle> { return dual_cycle(gas, compression, 1, cutoff); }

auto brayton_cycle(const PerfectGas& start, double pressure_ratio, double hottest, const BraytonOptions& options) -> Result<ThermalCycle> {
    const auto& [compressor, turbine, regenerator, stages] = options;
    if (!(pressure_ratio > 1) || !(pressure_ratio <= 1e6) || !part(compressor) || !part(turbine) || !within(regenerator, 0, 1) || stages < 1 || stages > 100) {
        return domain<ThermalCycle>();
    }
    return gas_of(start, hottest).and_then([&](const Gas& gas) -> Result<ThermalCycle> {
        const double cold = start.temperature;
        const double step = std::pow(pressure_ratio, 1.0 / stages);
        const double factor = std::pow(step, kGasConstant / gas.cp);
        const double compressed = cold * (1 + (factor - 1) / compressor);
        const double expanded = hottest * (1 - turbine * (1 - 1 / factor));
        if (!(hottest > compressed)) {
            return domain<ThermalCycle>();
        }
        const double saved = regenerator * std::max(0.0, expanded - compressed);
        const double again = stages - 1;
        ThermalCycle out{.heat_in = gas.cp * (hottest - compressed - saved + again * (hottest - expanded)), .heat_out = gas.cp * (expanded - saved - cold + again * (compressed - cold))};
        double p = start.pressure;
        for (int i = 0; i < stages; ++i) {
            out.states.push_back(gas.at(cold, p));
            p *= step;
            out.states.push_back(gas.at(compressed, p));
        }
        for (int i = 0; i < stages; ++i) {
            out.states.push_back(gas.at(hottest, p));
            p /= step;
            out.states.push_back(gas.at(expanded, p));
        }
        return closed(std::move(out), true);
    });
}
auto stirling_cycle(const PerfectGas& gas, double compression, double hottest, double regenerator) -> Result<ThermalCycle> { return two_isotherms(gas, compression, hottest, regenerator, true); }
auto ericsson_cycle(const PerfectGas& gas, double pressure_ratio, double hottest, double regenerator) -> Result<ThermalCycle> {
    return two_isotherms(gas, pressure_ratio, hottest, regenerator, false);
}

auto state_from_entropy(const RealFluid& fluid, double pressure, double entropy) -> Result<WetState> {
    return state_from(fluid, pressure, entropy, [](const FluidState& s) { return s.entropy; });
}
auto state_from_enthalpy(const RealFluid& fluid, double pressure, double enthalpy) -> Result<WetState> {
    return state_from(fluid, pressure, enthalpy, [](const FluidState& s) { return s.enthalpy; });
}

auto rankine_cycle(const RealFluid& fluid, double low, double high, const RankineOptions& options) -> Result<ThermalCycle> {
    const auto& [superheat, reheat, pump, turbine] = options;
    const double critical = fluid.equation.critical_pressure;
    if (!(low < high) || !(low < critical) || !part(pump) || !part(turbine) || (!superheat && (reheat || high >= critical)) || (reheat && !(*reheat > low && *reheat < high))) {
        return domain<ThermalCycle>();
    }
    return pair_at_pressure(fluid, low).and_then([&](const auto& bottom) -> Result<ThermalCycle> {
        // Vapour at this pressure and the greatest temperature, which has to be above that of boiling.
        const auto heated = [&](double pressure) -> Result<FluidState> {
            if (pressure >= critical) {
                return fluid_state(fluid, *superheat, pressure);
            }
            return pair_at_pressure(fluid, pressure).and_then([&](const SaturatedPair& s) -> Result<FluidState> {
                if (!superheat) {
                    return s.vapour;
                }
                return *superheat >= s.vapour.temperature ? fluid_state(fluid, *superheat, pressure, FluidPhase::vapour) : domain<FluidState>();
            });
        };
        ThermalCycle out;
        const auto add = [&](const Result<FluidState>& s) {
            if (s) {
                out.states.push_back(*s);
            }
            return s;
        };
        return add(bottom.liquid)
            .and_then([&](const FluidState& s) { return add(machine(fluid, s, high, pump)); })
            .and_then([&](const FluidState& pumped) {
                return add(heated(high)).and_then([&](const FluidState& hot) {
                    out.heat_in = hot.enthalpy - pumped.enthalpy;
                    return add(machine(fluid, hot, reheat.value_or(low), turbine));
                });
            })
            .and_then([&](const FluidState& s) -> Result<FluidState> {
                if (!reheat) {
                    return s;
                }
                return add(heated(*reheat)).and_then([&](const FluidState& hot) {
                    out.heat_in += hot.enthalpy - s.enthalpy;
                    return add(machine(fluid, hot, low, turbine));
                });
            })
            .and_then([&](const FluidState& last) {
                out.heat_out = last.enthalpy - bottom.liquid.enthalpy;
                return closed(std::move(out), true);
            });
    });
}

auto vapour_compression_cycle(const RealFluid& fluid, double cold, double hot, const CompressionOptions& options) -> Result<ThermalCycle> {
    const auto& [superheat, subcooling, compressor] = options;
    if (!(cold < hot) || !within(superheat, 0, 1e6) || !within(subcooling, 0, 1e6) || !part(compressor)) {
        return domain<ThermalCycle>();
    }
    return zip_results(saturation_at(fluid.equation, cold), saturation_at(fluid.equation, hot)).and_then(unpacked([&](const auto& evaporator, const auto& condenser) -> Result<ThermalCycle> {
        const auto suction = fluid_state(fluid, cold + superheat, evaporator.pressure, FluidPhase::vapour);
        const auto liquid = fluid_state(fluid, hot - subcooling, condenser.pressure, FluidPhase::liquid);
        return zip_results(suction, liquid).and_then(unpacked([&](const auto& suction, const auto& liquid) -> Result<ThermalCycle> {
            return machine(fluid, suction, condenser.pressure, compressor).and_then([&](const FluidState& compressed) {
                return state_from_enthalpy(fluid, evaporator.pressure, liquid.enthalpy).and_then([&](const WetState& throttled) {
                    return closed({.states = {suction, compressed, liquid, throttled.state}, .heat_in = suction.enthalpy - throttled.state.enthalpy, .heat_out = compressed.enthalpy - liquid.enthalpy}, false);
                });
            });
        }));
    }));
}

}  // namespace nimblecas
