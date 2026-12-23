// @author Olumuyiwa Oluwasanmi

module nimblecas.heat_convection;

import std;
import nimblecas.core;
import nimblecas.scalar_root;

namespace nimblecas {
namespace {

auto domain() -> Result<double> { return make_error<double>(MathError::domain_error); }
auto positive(std::initializer_list<double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return x > 0 && std::isfinite(x); });
}
auto checked(bool good, double v) -> Result<double> { return good && std::isfinite(v) ? Result<double>{v} : domain(); }
auto within(double v, const std::array<double, 2>& range) -> bool { return v >= range.front() && v <= range.back(); }
auto squared(double v) -> double { return v * v; }

// Churchill's interpolation over the Prandtl number: [1 + (limit / Pr)^(9/16)]^-power.
auto prandtl_factor(double limit, double prandtl, double power) -> double { return std::pow(1 + std::pow(limit / prandtl, 9.0 / 16), -power); }

auto formula(FlowCorrelation kind, const FlowState& s) -> double {
    using enum FlowCorrelation;
    const auto& [re, pr, length, viscosity] = s;
    const double third = std::cbrt(pr);
    switch (kind) {
        case plate_laminar_local:
            return 0.332 * std::sqrt(re) * third;
        case plate_laminar:
            return 0.664 * std::sqrt(re) * third;
        case plate_turbulent_local:
            return 0.0296 * std::pow(re, 0.8) * third;
        case plate_mixed:
            return (0.037 * std::pow(re, 0.8) - 871) * third;
        case cylinder_crossflow:
            return 0.3 + 0.62 * std::sqrt(re) * third / std::pow(1 + std::pow(0.4 / pr, 2.0 / 3), 0.25) * std::pow(1 + std::pow(re / 282000, 0.625), 0.8);
        case sphere_flow:
            return 2 + (0.4 * std::sqrt(re) + 0.06 * std::cbrt(re * re)) * std::pow(pr, 0.4) * std::pow(viscosity, 0.25);
        case tube_laminar_wall:
            return 3.66;
        case tube_laminar_flux:
            return 4.36;
        case tube_laminar_entry: {
            const double graetz = re * pr / length;
            return 3.66 + 0.0668 * graetz / (1 + 0.04 * std::cbrt(graetz * graetz));
        }
        case tube_heating:
            return 0.023 * std::pow(re, 0.8) * std::pow(pr, 0.4);
        case tube_cooling:
            return 0.023 * std::pow(re, 0.8) * std::pow(pr, 0.3);
        case tube_sieder_tate:
            return 0.027 * std::pow(re, 0.8) * third * std::pow(viscosity, 0.14);
        case tube_gnielinski: {
            const double eighth = 1 / squared(0.790 * std::log(re) - 1.64) / 8;
            return eighth * (re - 1000) * pr / (1 + 12.7 * std::sqrt(eighth) * (third * third - 1));
        }
        case natural_plate:
            return squared(0.825 + 0.387 * std::pow(re, 1.0 / 6) * prandtl_factor(0.492, pr, 8.0 / 27));
        case natural_cylinder:
            return squared(0.60 + 0.387 * std::pow(re, 1.0 / 6) * prandtl_factor(0.559, pr, 8.0 / 27));
        case natural_sphere:
            return 2 + 0.589 * std::pow(re, 0.25) * prandtl_factor(0.469, pr, 4.0 / 9);
        case natural_hot_top:
            return re <= 1e7 ? 0.54 * std::pow(re, 0.25) : 0.15 * std::cbrt(re);
        case natural_hot_bottom:
            return 0.27 * std::pow(re, 0.25);
    }
    return std::numeric_limits<double>::quiet_NaN();
}

// Both fluids unmixed: sum over n of P(n + 1, x) P(n + 1, r x) / (r x) with the regularized gamma function
// P(n + 1, x) = 1 - exp(-x) (1 + x + .. + x^n / n!). Each P follows from the one before.
auto unmixed(double x, double ratio) -> double {
    struct Tail {
        double x, term, value;
        explicit Tail(double at) : x{at}, term{std::exp(-at)}, value{-std::expm1(-at)} {}
        auto advance(int n) -> void {
            term *= x / n;
            value = std::max(0.0, value - term);
        }
    };
    Tail one(x);
    Tail two(ratio * x);
    double sum = 0;
    for (int n = 1; n <= 2000; ++n) {
        const double term = one.value * two.value;
        sum += term;
        if (term <= 1e-18 * sum) {
            break;
        }
        one.advance(n);
        two.advance(n);
    }
    return std::min(1.0, sum / (ratio * x));
}

auto good_exchanger(ExchangerKind kind, double ratio, int shells) -> bool { return kind <= ExchangerKind::cross_min_mixed && ratio >= 0 && ratio <= 1 && shells >= 1 && shells <= 100; }

struct Duty {
    double least = 0.0;  // the smaller capacity rate
    double ratio = 0.0;
    double greatest_heat = 0.0;
};
auto duty_of(const FluidStream& hot, const FluidStream& cold) -> Result<Duty> {
    const double least = std::min(hot.capacity_rate, cold.capacity_rate);
    const double most = std::max(hot.capacity_rate, cold.capacity_rate);
    const Duty out{.least = least, .ratio = least / most, .greatest_heat = least * (hot.inlet - cold.inlet)};
    return positive({hot.capacity_rate, cold.capacity_rate}) && out.greatest_heat >= 0 && std::isfinite(out.greatest_heat) ? Result<Duty>{out} : make_error<Duty>(MathError::domain_error);
}

}  // namespace

auto reynolds_number(double speed, double length, double viscosity) -> Result<double> { return checked(positive({length, viscosity}) && speed >= 0, speed * length / viscosity); }
auto rayleigh_number(double gravity, double expansion, double difference, double length, double viscosity, double diffusivity) -> Result<double> {
    return checked(positive({gravity, expansion, length, viscosity, diffusivity}) && difference >= 0, gravity * expansion * difference / viscosity * length * length * length / diffusivity);
}
auto film_coefficient(double nusselt, double conductivity, double length) -> Result<double> { return checked(positive({nusselt, conductivity, length}), nusselt * conductivity / length); }

auto correlation_range(FlowCorrelation kind) -> Result<CorrelationRange> {
    using enum FlowCorrelation;
    const auto range = [](std::array<double, 2> flow, std::array<double, 2> prandtl, double length = 0, std::array<double, 2> viscosity = {1, 1}) -> Result<CorrelationRange> {
        return CorrelationRange{.flow = flow, .prandtl = prandtl, .least_length_ratio = length, .viscosity_ratio = viscosity};
    };
    switch (kind) {
        case plate_laminar_local:
        case plate_laminar:
            return range({0, 5e5}, {0.6, 1e4});
        case plate_turbulent_local:
        case plate_mixed:
            return range({5e5, 1e8}, {0.6, 60});
        case cylinder_crossflow:
            return range({0, 1e7}, {1e-3, 1e4});
        case sphere_flow:
            return range({3.5, 7.6e4}, {0.71, 380}, 0, {1, 3.2});
        case tube_laminar_wall:
        case tube_laminar_flux:
            return range({0, 2300}, {0, 1e4}, 10);
        case tube_laminar_entry:
            return range({0, 2300}, {5, 1e4}, 0.1);
        case tube_heating:
        case tube_cooling:
            return range({1e4, 1e7}, {0.6, 160}, 10);
        case tube_sieder_tate:
            return range({1e4, 1e7}, {0.7, 16700}, 10, {0.0044, 9.75});
        case tube_gnielinski:
            return range({3000, 5e6}, {0.5, 2000}, 10);
        case natural_plate:
            return range({0.1, 1e12}, {1e-3, 1e5});
        case natural_cylinder:
            return range({1e-5, 1e12}, {1e-3, 1e5});
        case natural_sphere:
            return range({0, 1e11}, {0.7, 1e5});
        case natural_hot_top:
            return range({1e4, 1e11}, {0.6, 1e4});
        case natural_hot_bottom:
            return range({1e5, 1e10}, {0.6, 1e4});
    }
    return make_error<CorrelationRange>(MathError::domain_error);
}

auto nusselt_number(FlowCorrelation kind, const FlowState& state) -> Result<double> {
    return correlation_range(kind).and_then([&](const CorrelationRange& r) {
        const bool good = within(state.flow, r.flow) && within(state.prandtl, r.prandtl) && state.length_ratio >= r.least_length_ratio && within(state.viscosity_ratio, r.viscosity_ratio) &&
                          (kind != FlowCorrelation::cylinder_crossflow || state.flow * state.prandtl >= 0.2);
        return good ? checked(true, formula(kind, state)) : domain();
    });
}

auto tube_friction(double reynolds, double roughness) -> Result<double> {
    if (!(roughness >= 0) || !(roughness <= 0.05) || !(reynolds > 0)) {
        return domain();
    }
    if (reynolds <= 2300) {
        return checked(true, 64 / reynolds);
    }
    if (!(reynolds >= 4000) || !(reynolds <= 1e8)) {
        return domain();
    }
    // Colebrook: x = -2 log10(roughness / 3.7 + 2.51 x / Re) for x = 1 / sqrt(f), where the left side less the right one rises.
    const auto miss = [&](double x) -> Result<double> { return x + 2 * std::log10(roughness / 3.7 + 2.51 * x / reynolds); };
    return bracketed_zero(miss, 1, 30).transform([](double x) { return 1 / (x * x); });
}

auto exchanger_effectiveness(ExchangerKind kind, double ntu, double ratio, int shells) -> Result<double> {
    if (!good_exchanger(kind, ratio, shells) || !(ntu >= 0) || !std::isfinite(ntu)) {
        return domain();
    }
    // 1 - exp(-x)
    const auto rise = [](double x) { return -std::expm1(-x); };
    if (ratio < 1e-12 || ntu == 0) {
        return rise(ntu);  // one fluid boils or condenses: the arrangement does not matter
    }
    const auto counter = [&](double e) { return e / ((1 - ratio) + ratio * e); };
    switch (kind) {
        case ExchangerKind::parallel_flow:
            return rise(ntu * (1 + ratio)) / (1 + ratio);
        case ExchangerKind::counter_flow:
            return ratio == 1 ? ntu / (1 + ntu) : counter(rise(ntu * (1 - ratio)));
        case ExchangerKind::shell_and_tube: {
            const double root = std::hypot(1, ratio);
            const double n = shells;
            const double x = ntu / n * root;
            const double one = 2 / (1 + ratio + root * (2 - rise(x)) / rise(x));
            // The shells are in counter flow to each other: ((1 - e) / (1 - ratio e))^n plays the part of exp(-NTU (1 - ratio)).
            return ratio == 1 ? n * one / (1 + (n - 1) * one) : counter(rise(-n * std::log1p(-(1 - ratio) * one / (1 - ratio * one))));
        }
        case ExchangerKind::cross_unmixed:
            return ntu <= 500 ? Result<double>{unmixed(ntu, ratio)} : domain();
        case ExchangerKind::cross_max_mixed:
            return rise(ratio * rise(ntu)) / ratio;
        case ExchangerKind::cross_min_mixed:
            return rise(rise(ratio * ntu) / ratio);
    }
    return domain();
}
auto exchanger_ntu(ExchangerKind kind, double effectiveness, double ratio, int shells) -> Result<double> {
    if (!good_exchanger(kind, ratio, shells) || !(effectiveness >= 0) || !(effectiveness < 1)) {
        return domain();
    }
    return bracketed_zero([&](double ntu) { return exchanger_effectiveness(kind, ntu, ratio, shells).transform([&](double e) { return e - effectiveness; }); }, 0, 500);
}

auto log_mean_difference(double d1, double d2) -> Result<double> {
    if (!positive({d1, d2})) {
        return domain();
    }
    // The difference of the logarithms would cancel for near values.
    const double x = (d1 - d2) / d2;
    return checked(true, x == 0 ? d1 : (d1 - d2) / (std::abs(x) < 0.5 ? std::log1p(x) : std::log(d1) - std::log(d2)));
}
auto log_mean_correction(ExchangerKind kind, double ntu, double ratio, int shells) -> Result<double> {
    if (!(ntu > 0)) {
        return domain();
    }
    return exchanger_effectiveness(kind, ntu, ratio, shells).and_then([&](double e) {
        // The NTU of a counter flow exchanger: log((1 - ratio e) / (1 - e)) / (1 - ratio).
        const double gap = 1 - ratio;
        const double ideal = gap < 1e-9 ? e / (1 - e) : std::log1p(gap * e / (1 - e)) / gap;
        return checked(e < 1, ideal / ntu);
    });
}

auto rate_exchanger(ExchangerKind kind, double conductance, const FluidStream& hot, const FluidStream& cold, int shells) -> Result<ExchangerRating> {
    return duty_of(hot, cold).and_then([&](const Duty& d) {
        const double ntu = conductance / d.least;
        return exchanger_effectiveness(kind, ntu, d.ratio, shells).transform([&](double e) {
            const double heat = e * d.greatest_heat;
            return ExchangerRating{.heat = heat, .hot_outlet = hot.inlet - heat / hot.capacity_rate, .cold_outlet = cold.inlet + heat / cold.capacity_rate, .effectiveness = e, .ntu = ntu, .ratio = d.ratio};
        });
    });
}
auto required_conductance(ExchangerKind kind, double heat, const FluidStream& hot, const FluidStream& cold, int shells) -> Result<double> {
    return duty_of(hot, cold).and_then([&](const Duty& d) {
        return heat > 0 ? exchanger_ntu(kind, heat / d.greatest_heat, d.ratio, shells).and_then([&](double ntu) { return checked(true, ntu * d.least); }) : domain();
    });
}

}  // namespace nimblecas
