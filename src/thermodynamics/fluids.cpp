// Equations of state and phase equilibrium of nimblecas.thermodynamics.
// @author Olumuyiwa Oluwasanmi

module nimblecas.thermodynamics;

import std;
import nimblecas.core;
import nimblecas.scalar_root;

namespace nimblecas {
namespace {

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
auto within(double v, double least, double greatest) -> bool { return v >= least && v <= greatest; }
auto finite(std::span<const double> v) -> bool { return std::ranges::all_of(v, [](double x) { return std::isfinite(x); }); }

// Omega_a, Omega_b, epsilon, sigma of a model.
struct ModelConstants {
    double a = 0.0;
    double b = 0.0;
    double epsilon = 0.0;
    double sigma = 0.0;
};
auto constants_of(CubicModel model) -> ModelConstants {
    if (model == CubicModel::van_der_waals) {
        return {.a = 27.0 / 64, .b = 1.0 / 8};
    }
    if (model == CubicModel::peng_robinson) {
        const double eta = 1 / (1 + std::cbrt(4 - std::sqrt(8.0)) + std::cbrt(4 + std::sqrt(8.0)));
        return {.a = (8 + 40 * eta) / (49 - 37 * eta), .b = eta / (3 + eta), .epsilon = 1 - std::numbers::sqrt2, .sigma = 1 + std::numbers::sqrt2};
    }
    const double root = std::cbrt(2.0) - 1;
    return {.a = 1 / (9 * root), .b = root / 3, .epsilon = 0, .sigma = 1};
}

// An isotherm in the units b for the volume and R T / b for the pressure: p(y) = 1/y - q / ((x + epsilon) (x + sigma)), x = 1 + y.
struct Isotherm {
    CubicParameters fluid;
    double temperature = 0.0;
    double q = 0.0;
    std::optional<std::array<double, 2>> turns;  // the y between which p rises, below the critical temperature

    [[nodiscard]] auto pressure(double y) const -> double { return 1 / y - q / ((1 + y + fluid.epsilon) * (1 + y + fluid.sigma)); }
    [[nodiscard]] auto scale() const -> double { return kGasConstant * temperature / fluid.b; }
    [[nodiscard]] auto volume_between(double p, double lo, double hi) const -> Result<double> {
        return bracketed_zero([&](double y) -> Result<double> { return pressure(y) - p; }, lo, hi);
    }
    // p(y) < 1/y, so the largest volume is below 1/p; the factor 2 keeps rounding from hiding the sign.
    [[nodiscard]] auto liquid(double p) const -> Result<double> { return volume_between(p, 0, turns ? turns->front() : 2 / p); }
    [[nodiscard]] auto vapour(double p) const -> Result<double> { return turns ? volume_between(p, turns->back(), 2 / p) : liquid(p); }
    // The attraction's share of the integral of p dv from y to infinity, over q.
    [[nodiscard]] auto attraction(double y) const -> double {
        const double x = 1 + y;
        const auto& [a, slope, b, epsilon, sigma] = fluid;
        return sigma == epsilon ? 1 / (x + epsilon) : std::log1p((sigma - epsilon) / (x + epsilon)) / (sigma - epsilon);
    }
    [[nodiscard]] auto log_fugacity(double y, double p) const -> double { return p * (1 + y) - 1 - std::log(p * y) - q * attraction(y); }
};
auto isotherm_of(const CubicParameters& c, double temperature) -> Result<Isotherm> {
    const auto& [a, slope, b, epsilon, sigma] = c;
    Isotherm out{.fluid = c, .temperature = temperature, .q = a / (b * kGasConstant * temperature)};
    if (!(temperature > 0 && a > 0 && b > 0 && epsilon >= -0.9 && sigma >= epsilon && sigma <= 100 && out.q <= 1e4) || !std::isfinite(slope) || !std::isfinite(out.scale())) {
        return domain<Isotherm>();
    }
    // dp/dy times y^2: -1 at both ends, with one maximum, whose place does not depend on q.
    const auto rise = [&](double y) -> Result<double> {
        const double s = 1 + y + epsilon;
        const double t = 1 + y + sigma;
        return out.q * (s + t) * (y / s) * (y / s) / t / t - 1;
    };
    const auto critical = bracketed_zero([&](double y) -> Result<double> { return 1 / (2 + 2 * y + epsilon + sigma) + 1 / y - 1 / (1 + y + epsilon) - 1 / (1 + y + sigma); }, 1e-6, 1e6);
    if (!critical) {
        return make_error<Isotherm>(critical.error());
    }
    if (rise(*critical).value_or(0) > 0) {
        const auto first = bracketed_zero(rise, 0, *critical);
        const auto second = bracketed_zero(rise, *critical, 4 * out.q + 4);
        if (!first || !second) {
            return make_error<Isotherm>(first ? second.error() : first.error());
        }
        out.turns = std::array{*first, *second};
    }
    return out;
}
auto isotherm_of(const CubicFluid& fluid, double temperature) -> Result<Isotherm> {
    return cubic_parameters(fluid, temperature).and_then([&](const CubicParameters& c) { return isotherm_of(c, temperature); });
}
auto residual_at(const Isotherm& line, double y, double p) -> ResidualProperties {
    const double rt = kGasConstant * line.temperature;
    const double z = p * (1 + y);
    const double share = line.attraction(y);
    const auto& [a, slope, b, epsilon, sigma] = line.fluid;
    return {.volume = b * (1 + y),
            .compressibility = z,
            .log_fugacity = line.log_fugacity(y, p),
            .enthalpy = rt * (z - 1) + (line.temperature * slope - a) / b * share,
            .entropy = kGasConstant * std::log(p * y) + slope / b * share};
}
auto good_pressure(const CubicFluid& fluid, double pressure) -> bool { return pressure >= 1e-200 && pressure <= 1e4 * fluid.critical_pressure; }

}  // namespace

auto cubic_parameters(const CubicFluid& fluid, double temperature) -> Result<CubicParameters> {
    const auto& [model, tc, pc, w] = fluid;
    if (model > CubicModel::peng_robinson || !within(tc, 1e-3, 1e6) || !within(pc, 1, 1e12) || !within(w, -0.2, 2) || !within(temperature, 0.2 * tc, 100 * tc)) {
        return domain<CubicParameters>();
    }
    const ModelConstants c = constants_of(model);
    const double tr = temperature / tc;
    // a(T) = a_c alpha(T_r), with the derivative of alpha.
    double alpha = 1;
    double slope = 0;
    if (model == CubicModel::redlich_kwong) {
        alpha = 1 / std::sqrt(tr);
        slope = -alpha / (2 * tr);
    } else if (model != CubicModel::van_der_waals) {
        const double m = model == CubicModel::soave ? 0.480 + w * (1.574 - 0.176 * w) : 0.37464 + w * (1.54226 - 0.26992 * w);
        const double root = 1 + m * (1 - std::sqrt(tr));
        alpha = root * root;
        slope = -root * m / std::sqrt(tr);
    }
    const double critical = c.a * kGasConstant * kGasConstant * tc * tc / pc;
    return CubicParameters{.a = critical * alpha, .a_slope = critical * slope / tc, .b = c.b * kGasConstant * tc / pc, .epsilon = c.epsilon, .sigma = c.sigma};
}

auto cubic_pressure(const CubicFluid& fluid, double temperature, double volume) -> Result<double> {
    return cubic_parameters(fluid, temperature).and_then([&](const CubicParameters& c) -> Result<double> {
        if (!(volume > c.b) || !std::isfinite(volume)) {
            return domain<double>();
        }
        const double out = kGasConstant * temperature / (volume - c.b) - c.a / (volume + c.epsilon * c.b) / (volume + c.sigma * c.b);
        return std::isfinite(out) ? Result<double>{out} : domain<double>();
    });
}

auto cubic_virial(const CubicFluid& fluid, double temperature) -> Result<std::array<double, 2>> {
    return cubic_parameters(fluid, temperature).transform([&](const CubicParameters& c) {
        const double pull = c.a / (kGasConstant * temperature);
        return std::array{c.b - pull, c.b * c.b + (c.epsilon + c.sigma) * c.b * pull};
    });
}

auto cubic_volumes(const CubicFluid& fluid, double temperature, double pressure) -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    if (!good_pressure(fluid, pressure)) {
        return domain<Out>();
    }
    return isotherm_of(fluid, temperature).and_then([&](const Isotherm& line) -> Result<Out> {
        const double p = pressure / line.scale();
        std::vector<Result<double>> found;
        if (!line.turns) {
            found.push_back(line.liquid(p));
        } else {
            const auto& [low, high] = *line.turns;
            const bool above = line.pressure(low) <= p;
            const bool below = line.pressure(high) >= p;
            if (above) {
                found.push_back(line.liquid(p));
            }
            if (above && below) {
                found.push_back(line.volume_between(p, low, high));
            }
            if (below) {
                found.push_back(line.vapour(p));
            }
        }
        Out out;
        for (const auto& y : found) {
            if (!y) {
                return make_error<Out>(y.error());
            }
            out.push_back(line.fluid.b * (1 + *y));
        }
        return out;
    });
}

auto residual_properties(const CubicParameters& fluid, double temperature, double pressure, FluidPhase phase) -> Result<ResidualProperties> {
    using Out = ResidualProperties;
    return isotherm_of(fluid, temperature).and_then([&](const Isotherm& line) -> Result<Out> {
        const double p = pressure / line.scale();
        if (!within(p, 1e-250, 1e6) || phase > FluidPhase::stable) {
            return domain<Out>();
        }
        const bool dense = !line.turns || line.pressure(line.turns->front()) <= p;
        const bool dilute = !line.turns || line.pressure(line.turns->back()) >= p;
        if ((phase == FluidPhase::liquid && !dense) || (phase == FluidPhase::vapour && !dilute)) {
            return domain<Out>();
        }
        // Above the critical temperature there is one phase, and all names mean it.
        const auto liquid = dense ? line.liquid(p) : line.vapour(p);
        const auto vapour = dilute ? line.vapour(p) : line.liquid(p);
        if (!liquid || !vapour) {
            return make_error<Out>(liquid ? vapour.error() : liquid.error());
        }
        const bool first = phase == FluidPhase::liquid || (phase == FluidPhase::stable && line.log_fugacity(*liquid, p) <= line.log_fugacity(*vapour, p));
        return residual_at(line, first ? *liquid : *vapour, p);
    });
}

auto residual_properties(const CubicFluid& fluid, double temperature, double pressure, FluidPhase phase) -> Result<ResidualProperties> {
    if (!good_pressure(fluid, pressure)) {
        return domain<ResidualProperties>();
    }
    return cubic_parameters(fluid, temperature).and_then([&](const CubicParameters& c) { return residual_properties(c, temperature, pressure, phase); });
}

auto virial_factor(std::span<const double> coefficients, double volume) -> Result<double> {
    if (!(volume > 0) || !std::isfinite(volume) || !finite(coefficients)) {
        return domain<double>();
    }
    const double out = 1 + std::accumulate(coefficients.rbegin(), coefficients.rend(), 0.0, [&](double rest, double c) { return (c + rest) / volume; });
    return std::isfinite(out) ? Result<double>{out} : domain<double>();
}

auto virial_pressure_series(const std::array<double, 3>& coefficients, double temperature) -> Result<std::array<double, 3>> {
    const auto& [b, c, d] = coefficients;
    const double rt = kGasConstant * temperature;
    const std::array out{b / rt, (c - b * b) / rt / rt, (d - 3 * b * c + 2 * b * b * b) / rt / rt / rt};
    return temperature > 0 && std::isfinite(rt) && finite(out) ? Result<std::array<double, 3>>{out} : domain<std::array<double, 3>>();
}

auto saturation_at(const CubicFluid& fluid, double temperature) -> Result<Saturation> {
    if (!(temperature <= 0.9999 * fluid.critical_temperature)) {
        return domain<Saturation>();
    }
    return isotherm_of(fluid, temperature).and_then([&](const Isotherm& line) -> Result<Saturation> {
        if (!line.turns) {
            return domain<Saturation>();
        }
        // log fugacity of the liquid less that of the vapour, which falls as the pressure rises. At the lower turn the
        // liquid is about to boil, at the upper one the vapour is about to condense.
        const auto excess = [&](double log_p) -> Result<double> {
            const double p = std::exp(log_p);
            const auto liquid = line.liquid(p);
            const auto vapour = line.vapour(p);
            if (!liquid || !vapour) {
                return domain<double>();
            }
            return line.log_fugacity(*liquid, p) - line.log_fugacity(*vapour, p);
        };
        const double high = std::log(line.pressure(line.turns->back())) - 1e-12;
        const double turn = line.pressure(line.turns->front());
        double low = turn > 0 ? std::log(turn) + 1e-12 : high - 1;
        while (!(turn > 0) && low > -600 && excess(low).value_or(1) < 0) {
            low = high - 2 * (high - low);
        }
        return bracketed_zero(excess, low, high).and_then([&](double log_p) -> Result<Saturation> {
            const double p = std::exp(log_p);
            const auto liquid = line.liquid(p);
            const auto vapour = line.vapour(p);
            if (!liquid || !vapour) {
                return domain<Saturation>();
            }
            const ResidualProperties l = residual_at(line, *liquid, p);
            const ResidualProperties v = residual_at(line, *vapour, p);
            return Saturation{.temperature = temperature, .pressure = p * line.scale(), .liquid_volume = l.volume, .vapour_volume = v.volume, .latent_heat = temperature * (v.entropy - l.entropy)};
        });
    });
}

auto saturation_at_pressure(const CubicFluid& fluid, double pressure) -> Result<Saturation> {
    if (!(pressure > 0) || !std::isfinite(pressure) || !cubic_parameters(fluid, fluid.critical_temperature)) {
        return domain<Saturation>();
    }
    const auto miss = [&](double t) { return saturation_at(fluid, t).transform([&](const Saturation& s) { return std::log(s.pressure / pressure); }); };
    return bracketed_zero(miss, 0.2 * fluid.critical_temperature * (1 + 1e-15), 0.9999 * fluid.critical_temperature).and_then([&](double t) { return saturation_at(fluid, t); });
}

auto clapeyron_slope(double latent_heat, double temperature, double volume_change) -> Result<double> {
    const double out = latent_heat / temperature / volume_change;
    return temperature > 0 && volume_change != 0 && std::isfinite(temperature) && std::isfinite(volume_change) && std::isfinite(out) ? Result<double>{out} : domain<double>();
}

auto clausius_clapeyron(double pressure0, double temperature0, double latent_heat, double temperature) -> Result<double> {
    const double out = pressure0 * std::exp(-latent_heat / kGasConstant * (1 / temperature - 1 / temperature0));
    return pressure0 > 0 && temperature0 > 0 && temperature > 0 && std::isfinite(temperature0) && std::isfinite(temperature) && std::isfinite(out) && out > 0 ? Result<double>{out}
                                                                                                                                                             : domain<double>();
}

auto latent_heat_between(double pressure1, double temperature1, double pressure2, double temperature2) -> Result<double> {
    const double out = -kGasConstant * std::log(pressure2 / pressure1) / (1 / temperature2 - 1 / temperature1);
    return pressure1 > 0 && pressure2 > 0 && temperature1 > 0 && temperature2 > 0 && temperature1 != temperature2 && std::isfinite(out) ? Result<double>{out} : domain<double>();
}

auto fluid_state(const RealFluid& fluid, double temperature, double pressure, FluidPhase phase) -> Result<FluidState> {
    if (fluid.heat_capacity.empty() || fluid.heat_capacity.size() > 10 || !finite(fluid.heat_capacity)) {
        return domain<FluidState>();
    }
    return residual_properties(fluid.equation, temperature, pressure, phase).and_then([&](const ResidualProperties& r) -> Result<FluidState> {
        constexpr double start = 298.15;
        FluidState out{.temperature = temperature, .pressure = pressure, .volume = r.volume, .enthalpy = r.enthalpy, .entropy = r.entropy - kGasConstant * std::log(pressure / 101325)};
        // The integrals of c T^k and c T^(k-1).
        for (double k = 0; const double c : fluid.heat_capacity) {
            out.enthalpy += c * (std::pow(temperature, k + 1) - std::pow(start, k + 1)) / (k + 1);
            out.entropy += c * (k == 0 ? std::log(temperature / start) : (std::pow(temperature, k) - std::pow(start, k)) / k);
            k += 1;
        }
        return std::isfinite(out.enthalpy) && std::isfinite(out.entropy) ? Result<FluidState>{out} : domain<FluidState>();
    });
}

}  // namespace nimblecas
