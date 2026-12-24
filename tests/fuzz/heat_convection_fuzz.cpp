// Fuzz tests for nimblecas.heat_convection (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.heat_convection;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(const Result<double>& a, const Result<double>& b, double relative) -> bool { return zip_results(a, b).transform(unpacked([&](double x, double y) { return std::abs(x - y) <= relative * std::max(std::abs(x), std::abs(y)); })).value_or(false); }
auto real(fuzz::Source& s, double least, double greatest) -> double { return least + (greatest - least) * static_cast<double>(s.below(100001)) / 100000; }

auto correlations(std::int64_t i, double u, double v) -> fuzz::Verdict {
    const auto kind = static_cast<FlowCorrelation>(i);
    const auto range = correlation_range(kind);
    if (!range) {
        return holds(i > 17 && !nusselt_number(kind, {1e5, 1}), "a range");
    }
    // Between the bounds, on a logarithmic scale.
    const auto inside = [](const std::array<double, 2>& r, double part) {
        const double lo = std::max(r.front(), 1e-3);
        return std::clamp(lo * std::pow(r.back() / lo, part), r.front(), r.back());
    };
    const double flow = inside(range->flow, u);
    const double prandtl = inside(range->prandtl, v);
    if (kind == FlowCorrelation::cylinder_crossflow && flow * prandtl < 0.2) {
        return holds(!nusselt_number(kind, {flow, prandtl}), "slow");
    }
    const auto nu = nusselt_number(kind, {flow, prandtl});
    const auto more = nusselt_number(kind, {std::min(flow * 1.1, range->flow.back()), prandtl});
    if (!nu || !(*nu > 0) || !more || (*more < *nu && !(kind == FlowCorrelation::natural_hot_top && flow <= 1e7))) {
        return "a number that grows with the flow";
    }
    const bool viscous = range->viscosity_ratio.back() > 1;
    return holds(!nusselt_number(kind, {range->flow.back() * 1.01, prandtl}) && !nusselt_number(kind, {flow, range->prandtl.back() * 1.01}) && (range->flow.front() == 0 || !nusselt_number(kind, {range->flow.front() * 0.99, prandtl})) &&
                     (range->least_length_ratio == 0 || !nusselt_number(kind, {flow, prandtl, range->least_length_ratio * 0.99})) && nusselt_number(kind, {flow, prandtl, 100, 1.5}).has_value() == viscous,
                 "the bounds");
}
auto friction(double re, double roughness) -> fuzz::Verdict {
    const auto f = tube_friction(re, roughness);
    if (re > 2300 && re < 4000) {
        return holds(!f, "between the flows");
    }
    if (!f) {
        return !std::isfinite(re) || re > 1e8 ? fuzz::pass() : "no factor";
    }
    if (re <= 2300) {
        return holds(near(*f * re, 64, 1e-14), "laminar");
    }
    const double x = 1 / std::sqrt(*f);
    // Haaland's explicit formula is within 2 percent or so.
    const double haaland = -1.8 * std::log10(std::pow(roughness / 3.7, 1.11) + 6.9 / re);
    return holds(near(x, -2 * std::log10(roughness / 3.7 + 2.51 * x / re), 1e-12) && near(x, haaland, 0.02), "Colebrook");
}
auto numbers(double a, double b, double c) -> fuzz::Verdict {
    return zip_results(reynolds_number(a, b, c), film_coefficient(a, b, c)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(near(first * c, a * b, 1e-14) && near(rayleigh_number(a, b, c, 2 * a, b, c), 8 * a * a * a * a, 1e-13) && near(second * c, a * b, 1e-14) &&
                     !reynolds_number(-a, b, c) && !film_coefficient(a, b, 0) && !rayleigh_number(a, b, -c, a, b, c),
                 "a number"); })).value_or(fuzz::Verdict{"reynolds_number or film_coefficient gives an error"});
}

auto effectiveness(std::int64_t i, double ntu, double ratio, std::int64_t shells) -> fuzz::Verdict {
    const auto kind = static_cast<ExchangerKind>(i);
    const int n = static_cast<int>(shells);
    const auto e = exchanger_effectiveness(kind, ntu, ratio, n);
    const auto counter = exchanger_effectiveness(ExchangerKind::counter_flow, ntu, ratio);
    const auto parallel = exchanger_effectiveness(ExchangerKind::parallel_flow, ntu, ratio);
    if (!e || !counter || !parallel) { return "exchanger_effectiveness gives an error"; }
    // Counter flow is the best and parallel flow the worst.
    if (*e > *counter * (1 + 1e-12) || *e < *parallel * (1 - 1e-12)) {
        return std::format("{} is not between {} and {}", *e, *parallel, *counter);
    }
    const auto back = exchanger_ntu(kind, *e, ratio, n);
    if (*e < 0.999) {
        if ((!back || !near(exchanger_effectiveness(kind, *back, ratio, n), *e, 1e-12) || (exchanger_effectiveness(kind, ntu * 1.01, ratio, n).value_or(std::numeric_limits<double>::infinity()) > *e * (1 + 1e-6) && !near(*back, ntu, 1e-6)))) {
            return "the inverse";
        }
    }
    if (ntu < 1e-3 || *e > 0.9999) {
        return fuzz::pass();
    }
    const auto f = log_mean_correction(kind, ntu, ratio, n);
    if (!f) { return "log_mean_correction gives an error"; }
    if (!(*f > 0) || *f > 1 + 1e-9) {
        return "the correction";
    }
    // The heat from the mean difference, with outlets from the effectiveness: hot is the smaller stream.
    const auto r = rate_exchanger(kind, ntu * 100 * ratio + 1e-9, {100 * ratio + 1e-12, 90}, {100, 10}, n);
    if (!r) { return "rate_exchanger gives an error"; }
    const double mean = log_mean_difference(r->hot_outlet - 10, 90 - r->cold_outlet).value_or(0);
    return holds(ratio < 0.01 || near(r->heat, *f * ntu * 100 * ratio * mean, 1e-5), "the mean difference");
}
auto limits(double ntu, double ratio) -> fuzz::Verdict {
    using enum ExchangerKind;
    // Many shells come near to counter flow, and with a boiling fluid all are the same.
    const auto many = exchanger_effectiveness(shell_and_tube, ntu, ratio, 100);
    if (!many) { return "exchanger_effectiveness gives an error"; }
    const bool boiling = std::ranges::all_of(std::views::iota(0, 6), [&](int i) {
        return near(exchanger_effectiveness(static_cast<ExchangerKind>(i), ntu, 0), 1 - std::exp(-ntu), 1e-12) && near(exchanger_effectiveness(static_cast<ExchangerKind>(i), ntu, 1e-6), 1 - std::exp(-ntu), 1e-4);
    });
    // Around the ratio 1 the formulas change.
    const bool smooth = near(exchanger_effectiveness(shell_and_tube, ntu, 1 - 1e-9, 3), exchanger_effectiveness(shell_and_tube, ntu, 1, 3), 1e-7) &&
                        near(exchanger_effectiveness(counter_flow, ntu, 1 - 1e-9), ntu / (1 + ntu), 1e-7);
    return holds(near(*many, exchanger_effectiveness(counter_flow, ntu, ratio), 3e-3) && boiling && smooth, "a limit");
}
auto ratings(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto kind = static_cast<ExchangerKind>(s.below(6));
    const FluidStream hot{.capacity_rate = real(s, 10, 1000), .inlet = real(s, 50, 200)};
    const FluidStream cold{.capacity_rate = real(s, 10, 1000), .inlet = real(s, 0, 49)};
    const double ua = real(s, 1, 2000);
    const auto r = rate_exchanger(kind, ua, hot, cold);
    if (!r || !near(r->heat, hot.capacity_rate * (hot.inlet - r->hot_outlet), 1e-9) || !near(r->heat, cold.capacity_rate * (r->cold_outlet - cold.inlet), 1e-9) || r->hot_outlet < cold.inlet - 1e-9 || r->cold_outlet > hot.inlet + 1e-9) {
        return "the balance";
    }
    // The inverse is found where the effectiveness still rises.
    const auto exchanger_effectiveness_result = exchanger_effectiveness(kind, 2 * r->ntu, r->ratio);
    if (!exchanger_effectiveness_result) { return "exchanger_effectiveness gives an error"; }
    if (*exchanger_effectiveness_result < r->effectiveness * (1 + 1e-9)) {
        return fuzz::skip();
    }
    const double again = required_conductance(kind, r->heat, hot, cold).value_or(0);
    const auto rate_exchanger_result = rate_exchanger(kind, again, hot, cold);
    if (!rate_exchanger_result) { return "rate_exchanger gives an error"; }
    const double heat = rate_exchanger_result->heat;
    return holds(near(heat, r->heat, 1e-10), "the conductance");
}
auto means(double a, double b) -> fuzz::Verdict {
    const auto m = log_mean_difference(a, b);
    if (!m) { return "log_mean_difference gives an error"; }
    return holds(*m <= (a + b) / 2 * (1 + 1e-14) && *m >= std::sqrt(a * b) * (1 - 1e-14) && near(*m, log_mean_difference(b, a), 1e-13) && near(log_mean_difference(a, a * (1 + 1e-5)), a * (1 + 0.5e-5), 2e-11), "a mean");
}
auto hostile(double a, double b, double c, std::int64_t i) -> fuzz::Verdict {
    const auto fine = [](const Result<double>& r) { return !r || std::isfinite(*r); };
    const auto kind = static_cast<ExchangerKind>(i % 8);
    const int n = static_cast<int>(i) - 2;
    const auto r = rate_exchanger(kind, a, {b, c}, {c, a}, n);
    return holds(fine(reynolds_number(a, b, c)) && fine(rayleigh_number(a, b, c, a, b, c)) && fine(film_coefficient(a, b, c)) && fine(nusselt_number(static_cast<FlowCorrelation>(i), {a, b, c, a})) && fine(tube_friction(a, b)) &&
                     fine(exchanger_effectiveness(kind, a, b, n)) && fine(exchanger_effectiveness(kind, std::abs(a), 0.5)) && fine(exchanger_ntu(kind, a, b, n)) && fine(log_mean_difference(a, b)) && fine(log_mean_correction(kind, a, 0.5, n)) &&
                     (!r || std::isfinite(r->heat)) && fine(required_conductance(kind, a, {b, c}, {c, a}, n)),
                 "a value that is not finite");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto any = fuzz::Arbitrary<double>::make();
    using fuzz::integers;
    using fuzz::reals;
    const auto size = reals(0.01, 10);
    return fuzz::Suite("fuzz: nimblecas.heat_convection")
        .function("correlation_range", correlations, integers(0, 19), reals(0, 1), reals(0, 1))
        .function("nusselt_number", correlations, integers(0, 19), reals(0, 1), reals(0, 1))
        .function("tube_friction", friction, fuzz::magnitudes(1, 1e8), reals(0, 0.05))
        .function("reynolds_number", numbers, size, size, size)
        .function("rayleigh_number", numbers, size, size, size)
        .function("film_coefficient", numbers, size, size, size)
        .function("exchanger_effectiveness", effectiveness, integers(0, 5), reals(0, 8), reals(0, 1), integers(1, 5))
        .function("exchanger_ntu", effectiveness, integers(0, 5), reals(0, 8), reals(0, 1), integers(1, 5))
        .function("log_mean_correction", effectiveness, integers(0, 5), reals(0, 8), reals(0, 1), integers(1, 5))
        .function("rate_exchanger", ratings, seeds)
        .function("required_conductance", ratings, seeds)
        .function("log_mean_difference", means, size, size)
        .law("limits of the effectiveness", limits, reals(0.01, 6), reals(0.01, 1))
        .law("any argument", hostile, any, any, any, integers(0, 20))
        .run();
}
