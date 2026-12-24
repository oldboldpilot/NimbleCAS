// @author Olumuyiwa Oluwasanmi

module nimblecas.mixtures;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.scalar_root;
import nimblecas.thermodynamics;
import nimblecas.eigensolve;

namespace nimblecas {
namespace {

using Values = std::vector<double>;
using View = std::span<const double>;

template <class T>
auto domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
auto dot(View a, View b) -> double { return std::inner_product(a.begin(), a.end(), b.begin(), 0.0); }
auto total(View a) -> double { return std::ranges::fold_left(a, 0.0, std::plus<>{}); }
auto within(View v, double least, double greatest) -> bool { return std::ranges::all_of(v, [&](double x) { return x >= least && x <= greatest; }); }
auto composition(View x) -> bool { return !x.empty() && x.size() <= 50 && within(x, 0, 1 + 1e-9) && std::abs(total(x) - 1) <= 1e-9; }
auto square(const ValueTable& a, std::size_t n) -> bool {
    return a.size() == n && std::ranges::all_of(a, [&](const Values& row) { return row.size() == n; });
}
auto diagonal_is(const ValueTable& a, double v) -> bool {
    return std::ranges::all_of(std::views::iota(0UZ, a.size()), [&](std::size_t i) { return a.at(i).at(i) == v; });
}
auto column(const ValueTable& a, std::size_t j) -> Values {
    return a | std::views::transform([&](const Values& row) { return row.at(j); }) | std::ranges::to<Values>();
}
auto scaled(View a, View b) -> Values { return std::views::zip_transform(std::multiplies<>{}, a, b) | std::ranges::to<Values>(); }
auto normalized(Values x) -> Values {
    const double sum = total(x);
    std::ranges::for_each(x, [&](double& v) { v /= sum; });
    return x;
}
auto gap(View a, View b) -> double {
    return std::ranges::fold_left(std::views::zip_transform([](double x, double y) { return std::abs(x - y); }, a, b), 0.0, [](double x, double y) { return std::isnan(y) ? y : std::max(x, y); });
}

auto good_model(const ActivityModel& m, std::size_t n) -> bool {
    using enum ActivityForm;
    if (m.form == ideal) {
        return true;
    }
    if (m.form > uniquac || !square(m.interaction, n) || !std::ranges::all_of(m.interaction, [](const Values& row) { return within(row, -1e3, 1e3); })) {
        return false;
    }
    const bool positive = std::ranges::all_of(m.interaction, [](const Values& row) { return within(row, 1e-100, 1e3); });
    switch (m.form) {
        case margules:
            return n == 2;
        case van_laar:
            return n == 2 && m.interaction.front().back() * m.interaction.back().front() > 0;
        case wilson:
            return positive && diagonal_is(m.interaction, 1);
        case nrtl:
            // exp(-alpha tau) has to stay far from the limits of a double.
            return m.nonrandomness >= 0 && m.nonrandomness <= 1 && diagonal_is(m.interaction, 0) &&
                   std::ranges::all_of(m.interaction, [&](const Values& row) { return std::ranges::all_of(row, [&](double t) { return std::abs(t * m.nonrandomness) <= 300; }); });
        default:
            return positive && diagonal_is(m.interaction, 1) && m.volumes.size() == n && m.surfaces.size() == n && within(m.volumes, 1e-3, 1e3) && within(m.surfaces, 1e-3, 1e3);
    }
}

auto wilson_terms(const ValueTable& lambda, View x) -> Values {
    Values sums;
    for (const Values& row : lambda) {
        sums.push_back(dot(row, x));
    }
    Values out;
    for (std::size_t i = 0; const double s : sums) {
        double value = 1 - std::log(s);
        for (const auto& [xk, row, sk] : std::views::zip(x, lambda, sums)) {
            value -= xk * row.at(i) / sk;
        }
        out.push_back(value);
        ++i;
    }
    return out;
}
auto nrtl_terms(const ValueTable& tau, double alpha, View x) -> Values {
    const std::size_t n = x.size();
    Values sums;     // sum_k G_kj x_k
    Values means;    // sum_k tau_kj G_kj x_k over that
    ValueTable g;    // by columns
    for (std::size_t j = 0; j < n; ++j) {
        const Values t = column(tau, j);
        g.push_back(t | std::views::transform([&](double v) { return std::exp(-alpha * v); }) | std::ranges::to<Values>());
        sums.push_back(dot(g.back(), x));
        means.push_back(dot(scaled(t, g.back()), x) / sums.back());
    }
    Values out = means;
    for (std::size_t i = 0; double& value : out) {
        for (const auto& [xj, gj, sj, mj, tij] : std::views::zip(x, g, sums, means, tau.at(i))) {
            value += xj * gj.at(i) / sj * (tij - mj);
        }
        ++i;
    }
    return out;
}
auto uniquac_terms(const ActivityModel& m, View x) -> Values {
    constexpr double half_z = 5;
    const double r = dot(m.volumes, x);
    const double q = dot(m.surfaces, x);
    const Values theta = scaled(m.surfaces, x) | std::views::transform([&](double v) { return v / q; }) | std::ranges::to<Values>();
    const auto l = [](double ri, double qi) { return half_z * (ri - qi) - (ri - 1); };
    double mean_l = 0;
    for (const auto& [xi, ri, qi] : std::views::zip(x, m.volumes, m.surfaces)) {
        mean_l += xi * l(ri, qi);
    }
    Values sums;  // sum_k theta_k tau_kj
    for (std::size_t j = 0; j < x.size(); ++j) {
        sums.push_back(dot(theta, column(m.interaction, j)));
    }
    Values out;
    for (const auto& [ri, qi, si, row] : std::views::zip(m.volumes, m.surfaces, sums, m.interaction)) {
        double rest = 1 - std::log(si);
        for (const auto& [t, tau, s] : std::views::zip(theta, row, sums)) {
            rest -= t * tau / s;
        }
        out.push_back(std::log(ri / r) + half_z * qi * std::log(qi / q * r / ri) + l(ri, qi) - ri / r * mean_l + qi * rest);
    }
    return out;
}

// K_i = gamma_i(x) P_i / P.
auto ratios(const ActivityModel& model, View x, View saturation, double pressure) -> Result<Values> {
    return log_activity_coefficients(model, x).transform([&](const Values& g) {
        return std::views::zip_transform([&](double lg, double p) { return std::exp(lg) * p / pressure; }, g, saturation) | std::ranges::to<Values>();
    });
}
auto good_pressures(View p, std::size_t n) -> bool { return p.size() == n && within(p, 1e-100, 1e100); }

struct Split {
    double part = 0.0;
    Values liquid;
    Values vapour;
};
auto split_by(View z, View k) -> Result<Split> {
    return vapour_fraction(z, k).transform([&](double b) {
        Values x = std::views::zip_transform([&](double zi, double ki) { return zi / (1 - b + b * ki); }, z, k) | std::ranges::to<Values>();
        Values y = scaled(x, k);
        return Split{.part = b, .liquid = normalized(std::move(x)), .vapour = normalized(std::move(y))};
    });
}

// The parameters of each component, and of the mixture.
struct MixedParameters {
    std::vector<CubicParameters> pure;
    CubicParameters mixed;
    Values pull;  // sum_j x_j a_ij
};
auto mix(const CubicMixture& mixture, View x, double temperature) -> Result<MixedParameters> {
    const std::size_t n = x.size();
    const auto& k = mixture.interaction;
    bool good = composition(x) && mixture.components.size() == n && (k.empty() || (square(k, n) && diagonal_is(k, 0)));
    for (std::size_t i = 0; good && i < k.size(); ++i) {
        good = k.at(i) == column(k, i) && within(k.at(i), -10, 1) && !std::ranges::contains(k.at(i), 1.0);
    }
    if (!good || !std::ranges::all_of(mixture.components, [&](const CubicFluid& c) { return c.model == mixture.components.front().model; })) {
        return domain<MixedParameters>();
    }
    MixedParameters out;
    for (const CubicFluid& c : mixture.components) {
        const auto p = cubic_parameters(c, temperature);
        if (!p || !(p->a > 0)) {
            return domain<MixedParameters>();
        }
        out.pure.push_back(*p);
    }
    out.mixed.epsilon = out.pure.front().epsilon;
    out.mixed.sigma = out.pure.front().sigma;
    for (std::size_t i = 0; const auto& [xi, own] : std::views::zip(x, out.pure)) {
        double sum = 0;
        for (std::size_t j = 0; const auto& [xj, other] : std::views::zip(x, out.pure)) {
            sum += xj * std::sqrt(own.a * other.a) * (k.empty() ? 1 : 1 - k.at(i).at(j));
            ++j;
        }
        out.pull.push_back(sum);
        out.mixed.a += xi * sum;
        out.mixed.b += xi * own.b;
        ++i;
    }
    return out;
}

// log x_i + log phi_i for the more plentiful of one or two phases in equilibrium, so that a trace is taken where it has digits. The
// plane sum w_i h_i touches the Gibbs energy / (R T) at the phases, and lies below it everywhere when they are stable (Gibbs).
auto tangent_plane(const CubicMixture& mixture, View one, View other, double temperature, double pressure) -> Result<Values> {
    return zip_results(mixture_properties(mixture, one, temperature, pressure), mixture_properties(mixture, other, temperature, pressure)).transform([&](const auto& phases) {
        const auto& [a, b] = phases;
        return std::views::zip_transform([](double x, double y, double fx, double fy) { return x >= y ? std::log(x) + fx : std::log(y) + fy; }, one, other, a.log_fugacity, b.log_fugacity) |
               std::ranges::to<Values>();
    });
}
// The Gibbs energy / (R T) of one mole of the phase w above that plane.
auto height_above(View plane, View w, View log_fugacity) -> double {
    double sum = 0;
    for (const auto& [h, wi, f] : std::views::zip(plane, w, log_fugacity)) {
        sum += wi > 0 ? wi * (std::log(wi) + f - h) : 0;
    }
    return sum;
}

struct Trial {
    Values phase;
    double height = 0.0;
};
// Michelsen's iteration from the phase `start` down to a stationary height. It is slow where the phases are at the limit of
// stability, and may end before its goal: then the height still counts.
auto descend(const CubicMixture& mixture, View plane, Values start, double temperature, double pressure) -> Result<Trial> {
    struct State {
        Trial trial;
        double change = std::numeric_limits<double>::infinity();
    };
    Result<State> state{State{.trial = {.phase = std::move(start)}}};
    const auto goes_on = [](const State& s) { return !(s.change < 1e-11); };
    for (int round = 0; round < 3000 && state.transform(goes_on).value_or(false); ++round) {
        state = state.and_then([&](const State& before) {
            const Values& x = before.trial.phase;
            return mixture_properties(mixture, x, temperature, pressure).and_then([&](const MixtureProperties& phase) -> Result<State> {
                const double height = height_above(plane, x, phase.log_fugacity);
                // Shifted by the height, which keeps the numbers near those of a composition.
                Values next = std::views::zip_transform([&](double h, double f) { return std::exp(h - f + height); }, plane, phase.log_fugacity) | std::ranges::to<Values>();
                const double sum = total(next);
                if (!std::isfinite(sum) || !(sum > 0)) {
                    return make_error<State>(MathError::not_converged);
                }
                next = normalized(std::move(next));
                const double change = gap(next, x);
                return State{.trial = {.phase = std::move(next), .height = height}, .change = change};
            });
        });
    }
    return state.transform([](const State& s) { return s.trial; });
}

// Compositions of the components with z_i > 0, spread over all of them: along the line between each two, close to its ends too
// when there are few, and inside.
auto spread_compositions(View z) -> std::vector<Values> {
    std::vector<std::size_t> there;
    for (std::size_t i = 0; i < z.size(); ++i) {
        if (z[i] > 0) {
            there.push_back(i);
        }
    }
    std::vector<Values> out;
    const auto line = [&](std::size_t i, std::size_t j, double share) {
        out.emplace_back(z.size(), 0.0);
        out.back().at(i) = share;
        out.back().at(j) = 1 - share;
    };
    const int parts = there.size() <= 3 ? 40 : 8;
    for (const std::size_t j : there) {
        for (const std::size_t i : there | std::views::take_while([&](std::size_t k) { return k < j; })) {
            for (int k = 1; k < parts; ++k) {
                line(i, j, static_cast<double>(k) / parts);
            }
            for (int k = 4; there.size() <= 3 && k <= 28; ++k) {
                line(i, j, std::exp(-k));
                line(j, i, std::exp(-k));
            }
        }
    }
    // Kronecker's sequence, made a composition by exponential variables.
    for (int k = 1; there.size() > 2 && k <= 500; ++k) {
        Values w(z.size(), 0.0);
        for (const auto& [n, i] : std::views::enumerate(there)) {
            const double turns = k * std::sqrt(static_cast<double>(n * n + n + 2));
            w.at(i) = -std::log(turns - std::floor(turns) + 1e-9);
        }
        out.push_back(normalized(std::ranges::max(w) > 0 ? std::move(w) : Values(z.begin(), z.end())));
    }
    std::erase_if(out, [](const Values& w) { return !composition(w); });
    return out;
}

struct Equilibrium {
    PhaseSplit split;
    double energy = 0.0;  // G / (R T) of one mole of the feed, but for a part that is the same for every split
};
auto one_phase(const CubicMixture& mixture, View z, double temperature, double pressure) -> Result<Equilibrium> {
    return zip_results(mixture_properties(mixture, z, temperature, pressure), mix(mixture, z, temperature)).transform([&](const auto& parts) {
        const auto& [feed, mixed] = parts;
        const Values own = z | std::ranges::to<Values>();
        const Values nothing(z.size(), 0.0);
        return Equilibrium{.split = {.vapour_fraction = feed.volume > 3.5 * mixed.mixed.b ? 1.0 : 0.0, .liquid = own, .vapour = own}, .energy = height_above(nothing, z, feed.log_fugacity)};
    });
}
// Successive substitution from these two phases.
auto split_from(const CubicMixture& mixture, View z, Values one, Values other, double temperature, double pressure) -> Result<Equilibrium> {
    struct Round {
        Split split;
        double change = std::numeric_limits<double>::infinity();
        double energy = 0.0;
        bool turned = false;
    };
    constexpr double kDone = 1e-12;
    Result<Round> last{Round{.split = {.liquid = std::move(one), .vapour = std::move(other)}}};
    const auto goes_on = [](const Round& r) { return !(r.change < kDone); };
    for (int round = 0; round < 5000 && last.transform(goes_on).value_or(false); ++round) {
        last = last.and_then([&](const Round& before) {
            const Values& x = before.split.liquid;
            const Values& y = before.split.vapour;
            return zip_results(mixture_properties(mixture, x, temperature, pressure), mixture_properties(mixture, y, temperature, pressure)).and_then([&](const auto& phases) {
                const auto& [liquid, vapour] = phases;
                const Values k = std::views::zip_transform([](double l, double v) { return std::exp(l - v); }, liquid.log_fugacity, vapour.log_fugacity) | std::ranges::to<Values>();
                return split_by(z, k).transform([&](Split s) {
                    const auto energy = [](const Values& w, const Values& log_fugacity) {
                        double sum = 0;
                        for (const auto& [wi, f] : std::views::zip(w, log_fugacity)) {
                            sum += wi > 0 ? wi * (std::log(wi) + f) : 0;
                        }
                        return sum;
                    };
                    const double change = std::max(gap(s.liquid, x), gap(s.vapour, y));
                    const double sum = (1 - s.part) * energy(x, liquid.log_fugacity) + s.part * energy(y, vapour.log_fugacity);
                    return Round{.split = std::move(s), .change = change, .energy = sum, .turned = liquid.volume > vapour.volume};
                });
            });
        });
    }
    return last.and_then([](const Round& r) -> Result<Equilibrium> {
        // The feed is unstable, so one phase or two equal ones are a failure of the iteration.
        const auto& [part, liquid, vapour] = r.split;
        if (!(r.change < kDone) || !(part > 0 && part < 1) || gap(liquid, vapour) < 1e-7) {
            return make_error<Equilibrium>(MathError::not_converged);
        }
        // The liquid is the denser phase.
        PhaseSplit out{.two_phases = true, .vapour_fraction = r.turned ? 1 - part : part, .liquid = r.turned ? vapour : liquid, .vapour = r.turned ? liquid : vapour};
        return Equilibrium{.split = std::move(out), .energy = r.energy};
    });
}

}  // namespace

auto log_activity_coefficients(const ActivityModel& model, std::span<const double> x) -> Result<std::vector<double>> {
    if (!composition(x) || !good_model(model, x.size())) {
        return domain<Values>();
    }
    using enum ActivityForm;
    Values out(x.size(), 0.0);
    if (model.form == margules || model.form == van_laar) {
        const double x1 = x.front();
        const double x2 = x.back();
        const double a12 = model.interaction.front().back();
        const double a21 = model.interaction.back().front();
        const double mean = a12 * x1 + a21 * x2;
        out = model.form == margules ? Values{x2 * x2 * (a12 + 2 * (a21 - a12) * x1), x1 * x1 * (a21 + 2 * (a12 - a21) * x2)}
                                     : Values{a12 * (a21 * x2 / mean) * (a21 * x2 / mean), a21 * (a12 * x1 / mean) * (a12 * x1 / mean)};
    } else if (model.form == wilson) {
        out = wilson_terms(model.interaction, x);
    } else if (model.form == nrtl) {
        out = nrtl_terms(model.interaction, model.nonrandomness, x);
    } else if (model.form == uniquac) {
        out = uniquac_terms(model, x);
    }
    return within(out, -1e300, 1e300) ? Result<Values>{std::move(out)} : domain<Values>();
}

auto excess_gibbs(const ActivityModel& model, std::span<const double> x) -> Result<double> {
    return log_activity_coefficients(model, x).transform([&](const Values& g) { return dot(x, g); });
}
auto mixing_gibbs(const ActivityModel& model, std::span<const double> x) -> Result<double> {
    return excess_gibbs(model, x).transform([&](double excess) {
        return std::ranges::fold_left(x, excess, [](double sum, double v) { return v > 0 ? sum + v * std::log(v) : sum; });
    });
}

auto gibbs_duhem_defect(const ActivityFunction& log_gamma, std::span<const double> x, std::size_t from, std::size_t to, double step) -> Result<double> {
    if (!log_gamma || !composition(x) || from >= x.size() || to >= x.size() || from == to || !(step >= 1e-9) || !(step <= 0.5) || x.subspan(from).front() <= step || x.subspan(to).front() <= step) {
        return domain<double>();
    }
    const auto moved = [&](double h) {
        Values out = x | std::ranges::to<Values>();
        out.at(from) -= h;
        out.at(to) += h;
        return log_gamma(out);
    };
    return zip_results(moved(step), moved(-step)).and_then(unpacked([&](const auto& ahead, const auto& behind) -> Result<double> {
        if (ahead.size() != x.size() || behind.size() != x.size()) {
            return domain<double>();
        }
        const double out = (dot(x, ahead) - dot(x, behind)) / (2 * step);
        return std::isfinite(out) ? Result<double>{out} : domain<double>();
    }));
}

auto bubble_pressure(const ActivityModel& model, std::span<const double> x, std::span<const double> saturation) -> Result<PhaseSplit> {
    if (!composition(x) || !good_pressures(saturation, x.size())) {
        return domain<PhaseSplit>();
    }
    return ratios(model, x, saturation, 1).and_then([&](const Values& partial) -> Result<PhaseSplit> {
        const double pressure = dot(x, partial);
        if (!(pressure > 0) || !std::isfinite(pressure)) {
            return domain<PhaseSplit>();
        }
        return PhaseSplit{.two_phases = true, .pressure = pressure, .vapour_fraction = 0, .liquid = x | std::ranges::to<Values>(), .vapour = normalized(scaled(x, partial))};
    });
}

auto dew_pressure(const ActivityModel& model, std::span<const double> y, std::span<const double> saturation) -> Result<PhaseSplit> {
    if (!composition(y) || !good_pressures(saturation, y.size())) {
        return domain<PhaseSplit>();
    }
    Values x = y | std::ranges::to<Values>();
    return try_find_first(std::views::iota(0, 2000), [&](int round) -> Result<std::optional<PhaseSplit>> {
        return ratios(model, x, saturation, 1).and_then([&](const auto& partial) -> Result<std::optional<PhaseSplit>> {
            Values drop = std::views::zip_transform(std::divides<>{}, y, partial) | std::ranges::to<Values>();
            const double pressure = 1 / total(drop);
            if (!(pressure > 0) || !std::isfinite(pressure)) {
                return domain<PhaseSplit>();
            }
            drop = normalized(std::move(drop));
            const double change = gap(drop, x);
            if (change < 1e-13) {
                return PhaseSplit{.two_phases = true, .pressure = pressure, .vapour_fraction = 1, .liquid = std::move(drop), .vapour = y | std::ranges::to<Values>()};
            }
            // Half steps, after the first rounds, for a map that overshoots.
            const double share = round < 30 ? 1 : 0.5;
            x = std::views::zip_transform([&](double a, double b) { return a + share * (b - a); }, x, drop) | std::ranges::to<Values>();
            return {};
        });
    }).and_then([&](auto decided) -> Result<PhaseSplit> {
        if (decided) {
            return *std::move(decided);
        }
        return make_error<PhaseSplit>(MathError::not_converged);
    });
}

auto vapour_fraction(std::span<const double> z, std::span<const double> k_values) -> Result<double> {
    if (!composition(z) || k_values.size() != z.size() || !within(k_values, 1e-200, 1e200)) {
        return domain<double>();
    }
    const auto excess = [&](double b) -> Result<double> {
        return std::ranges::fold_left(std::views::zip_transform([&](double zi, double ki) { return zi > 0 ? zi * (ki - 1) / (1 - b + b * ki) : 0.0; }, z, k_values), 0.0, std::plus<>{});
    };
    if (!(*excess(0) > 0)) {
        return 0.0;
    }
    if (!(*excess(1) < 0)) {
        return 1.0;
    }
    return bracketed_zero(excess, 0, 1);
}

auto flash(const ActivityModel& model, std::span<const double> z, std::span<const double> saturation, double pressure) -> Result<PhaseSplit> {
    if (!composition(z) || !good_pressures(saturation, z.size()) || !(pressure >= 1e-100) || !(pressure <= 1e100)) {
        return domain<PhaseSplit>();
    }
    const auto bubble = bubble_pressure(model, z, saturation);
    if (!bubble || pressure >= bubble->pressure) {
        return bubble.transform([&](PhaseSplit p) {
            p.two_phases = false;
            p.pressure = pressure;
            return p;
        });
    }
    Values x = z | std::ranges::to<Values>();
    return try_find_first(std::views::iota(0, 2000), [&](int round) -> Result<std::optional<PhaseSplit>> {
        return ratios(model, x, saturation, pressure).and_then([&](const Values& k) { return split_by(z, k); }).and_then([&](const auto& next) -> Result<std::optional<PhaseSplit>> {
            if (gap(next.liquid, x) < 1e-13) {
                return PhaseSplit{.two_phases = next.part > 0 && next.part < 1, .pressure = pressure, .vapour_fraction = next.part, .liquid = next.liquid, .vapour = next.vapour};
            }
            const double share = round < 30 ? 1 : 0.5;
            x = std::views::zip_transform([&](double a, double b) { return a + share * (b - a); }, x, next.liquid) | std::ranges::to<Values>();
            return {};
        });
    }).and_then([&](auto decided) -> Result<PhaseSplit> {
        if (decided) {
            return *std::move(decided);
        }
        return make_error<PhaseSplit>(MathError::not_converged);
    });
}

auto azeotropes(const ActivityModel& model, std::span<const double> saturation) -> Result<std::vector<double>> {
    if (!good_pressures(saturation, 2)) {
        return domain<Values>();
    }
    // log of the relative volatility
    const auto volatility = [&](double x) {
        return log_activity_coefficients(model, std::array{x, 1 - x}).transform([&](const Values& g) { return g.front() - g.back() + std::log(saturation.front() / saturation.back()); });
    };
    Values out;
    constexpr int intervals = 400;
    auto before = volatility(0);
    int i = 1;
    return try_repeat([&] { return before && i <= intervals; }, [&]() -> Result<void> {
        const double lo = static_cast<double>(i - 1) / intervals;
        const double hi = static_cast<double>(i) / intervals;
        return volatility(hi).and_then([&](const auto& here) -> Result<void> {
            const auto branch = [&]() -> Result<void> {
                if (here == 0 && i < intervals) {
                    out.push_back(hi);
                } else if (*before * here < 0) {
                    return bracketed_zero(volatility, lo, hi).transform([&](const auto& x) { out.push_back(x); });
                }
                return {};
            };
            return branch().transform([&] {
                before = here;
                ++i;
            });
        });
    }).and_then([&]() -> Result<std::vector<double>> {
        // Equal volatilities everywhere are no azeotrope.
        return !before || out.size() + 1 >= intervals ? domain<Values>() : Result<Values>{std::move(out)};
    });
}

auto mixture_properties(const CubicMixture& mixture, std::span<const double> x, double temperature, double pressure, FluidPhase phase) -> Result<MixtureProperties> {
    return mix(mixture, x, temperature).and_then([&](const MixedParameters& m) {
        return residual_properties(m.mixed, temperature, pressure, phase).transform([&](const ResidualProperties& r) {
            const double z = r.compressibility;
            const double free = std::log(pressure * (r.volume - m.mixed.b) / (kGasConstant * temperature));
            const double pull = z - 1 - free - r.log_fugacity;  // the attraction's share of -log(phi)
            MixtureProperties out{.volume = r.volume, .compressibility = z};
            for (const auto& [own, sum] : std::views::zip(m.pure, m.pull)) {
                const double size = own.b / m.mixed.b;
                out.log_fugacity.push_back(size * (z - 1) - free - pull * (2 * sum / m.mixed.a - size));
            }
            return out;
        });
    });
}

auto flash(const CubicMixture& mixture, std::span<const double> z, double temperature, double pressure) -> Result<PhaseSplit> {
    // An answer is tested by the plane that touches its phases. A phase below the plane leads to a better answer, which is tested in
    // the same way, and so on.
    struct Search {
        Equilibrium best;
        std::vector<Values> known;
        double margin = std::numeric_limits<double>::infinity();
        bool settled = false;
    };
    constexpr double kBelow = -1e-9;
    // Wilson's estimate of K, for a light trial and, inverted, a heavy one. Those two are blind for many pairs of liquids, which
    // trials near the pure components find.
    std::vector<Values> starts;
    Result<Search> search = one_phase(mixture, z, temperature, pressure).transform([&](Equilibrium own) {
        Values light;
        Values heavy;
        for (const auto& [zi, c] : std::views::zip(z, mixture.components)) {
            const double k = std::log(c.critical_pressure / pressure) + 5.373 * (1 + c.acentric) * (1 - c.critical_temperature / temperature);
            light.push_back(zi * std::exp(std::clamp(k, -200.0, 200.0)));
            heavy.push_back(zi * std::exp(std::clamp(-k, -200.0, 200.0)));
        }
        starts = {normalized(std::move(light)), normalized(std::move(heavy))};
        for (std::size_t i = 0; i < z.size(); ++i) {
            if (z[i] > 0) {
                starts.push_back(z | std::views::transform([](double zi) { return 1e-3 * zi; }) | std::ranges::to<Values>());
                starts.back().at(i) = 1;
                starts.back() = normalized(std::move(starts.back()));
            }
        }
        std::erase_if(starts, [](const Values& w) { return !composition(w); });
        return Search{.best = std::move(own), .known = {z | std::ranges::to<Values>()}};
    });
    const std::vector<Values> spread = spread_compositions(z);
    const auto test = [&](Search s) {
        const auto& [liquid, vapour] = std::tie(s.best.split.liquid, s.best.split.vapour);
        return tangent_plane(mixture, liquid, vapour, temperature, pressure).and_then([&](const Values& plane) {
            return try_transform(spread, [&](const Values& w) {
                       return mixture_properties(mixture, w, temperature, pressure).transform([&](const MixtureProperties& phase) { return Trial{.phase = w, .height = height_above(plane, w, phase.log_fugacity)}; });
                   })
                .transform([&](std::vector<Trial> low) {
                    // The lowest ones that are not next to each other.
                    std::ranges::sort(low, {}, &Trial::height);
                    std::vector<Values> from = starts;
                    for (const Trial& t : low) {
                        const bool near = std::ranges::any_of(from | std::views::drop(starts.size()), [&](const Values& w) { return gap(w, t.phase) < 0.1; });
                        if (!near && from.size() < starts.size() + 6) {
                            from.push_back(t.phase);
                        }
                    }
                    const double lowest = low.empty() ? 0.0 : low.front().height;
                    const bool open = s.known.size() < 12;
                    const std::size_t before = s.known.size();
                    s.margin = std::numeric_limits<double>::infinity();
                    for (Values& start : from) {
                        const auto trial = descend(mixture, plane, std::move(start), temperature, pressure);
                        s.margin = std::min(s.margin, trial.transform([&](const Trial& t) {
                            return gap(t.phase, liquid) > 1e-6 && gap(t.phase, vapour) > 1e-6 ? t.height : std::numeric_limits<double>::infinity();
                        }).value_or(std::numeric_limits<double>::infinity()));
                        std::ignore = trial.transform([&](const Trial& t) {
                            if (open && t.height < kBelow && std::ranges::none_of(s.known, [&](const Values& w) { return gap(w, t.phase) < 1e-6; })) {
                                s.known.push_back(t.phase);
                            }
                            return true;
                        });
                    }
                    s.margin = std::min(s.margin, lowest < kBelow ? lowest : s.margin);
                    s.settled = !(s.margin < kBelow);
                    // Each new phase with each known one: the split with the least energy.
                    for (std::size_t i = before; !s.settled && i < s.known.size(); ++i) {
                        for (std::size_t k = 0; k < i; ++k) {
                            std::ignore = split_from(mixture, z, s.known.at(k), s.known.at(i), temperature, pressure).transform([&](Equilibrium next) {
                                if (next.energy < s.best.energy - 1e-13) {
                                    s.best = std::move(next);
                                    s.margin = -std::numeric_limits<double>::infinity();  // to be tested
                                }
                                return true;
                            });
                        }
                    }
                    return s;
                });
        });
    };
    const auto improved = [](const Search& s) { return !s.settled && (s.margin == -std::numeric_limits<double>::infinity() || s.margin == std::numeric_limits<double>::infinity()); };
    for (int round = 0; round < 12 && search.transform(improved).value_or(false); ++round) {
        search = std::move(search).and_then(test);
    }
    return std::move(search).and_then([&](Search s) -> Result<PhaseSplit> {
        if (!s.settled) {
            return make_error<PhaseSplit>(s.best.split.two_phases ? MathError::inexact : MathError::not_converged);
        }
        s.best.split.pressure = pressure;
        s.best.split.margin = s.margin;
        return std::move(s.best.split);
    });
}

auto log_equilibrium_constant(double gibbs_energy, double temperature) -> Result<double> {
    const double out = -gibbs_energy / kGasConstant / temperature;
    return temperature > 0 && std::isfinite(temperature) && std::isfinite(out) ? Result<double>{out} : domain<double>();
}
auto van_t_hoff(double log_constant, double temperature0, double reaction_heat, double temperature) -> Result<double> {
    const double out = log_constant - reaction_heat / kGasConstant * (1 / temperature - 1 / temperature0);
    return temperature0 > 0 && temperature > 0 && std::isfinite(temperature0) && std::isfinite(temperature) && std::isfinite(out) ? Result<double>{out} : domain<double>();
}

auto reaction_equilibrium(std::span<const double> stoichiometry, std::span<const double> moles, double log_constant, double pressure_ratio) -> Result<ReactionState> {
    const double most = moles.empty() ? 0 : std::ranges::max(moles);
    if (moles.size() > 50 || stoichiometry.size() != moles.size() || !within(stoichiometry, -100, 100) || !within(moles, 0, 1e100) || !(most >= 1e-100) || !(std::abs(log_constant) <= 1e6) ||
        !(pressure_ratio >= 1e-100) || !(pressure_ratio <= 1e100)) {
        return domain<ReactionState>();
    }
    double lo = -std::numeric_limits<double>::infinity();
    double hi = -lo;
    for (const auto& [nu, n] : std::views::zip(stoichiometry, moles)) {
        if (nu > 0) {
            lo = std::max(lo, -n / nu);
        } else if (nu < 0) {
            hi = std::min(hi, -n / nu);
        }
    }
    const auto amounts = [&](double extent) {
        return std::views::zip_transform([&](double nu, double n) { return std::max(0.0, n + nu * extent); }, stoichiometry, moles) | std::ranges::to<Values>();
    };
    // Increasing, by Cauchy's inequality; -inf and +inf at the ends.
    const auto excess = [&](double extent) -> Result<double> {
        const Values n = amounts(extent);
        const double shift = std::log(pressure_ratio) - std::log(total(n));
        double sum = -log_constant;
        for (const auto& [nu, amount] : std::views::zip(stoichiometry, n)) {
            sum += nu == 0 ? 0 : nu * (std::log(amount) + shift);
        }
        return sum;
    };
    if (!std::isfinite(lo) || !std::isfinite(hi) || !(lo < hi)) {
        return domain<ReactionState>();
    }
    // Rounding may leave a last trace of the species that vanishes at an end, so that the sign does not change: then the
    // equilibrium is that end.
    const double at_lo = excess(lo).value_or(0);
    const double at_hi = excess(hi).value_or(0);
    const auto extent = at_lo >= 0 ? Result<double>{lo} : at_hi <= 0 ? Result<double>{hi} : bracketed_zero(excess, lo, hi);
    return extent.transform([&](double e) { return ReactionState{.extent = e, .moles = amounts(e)}; });
}

auto gibbs_equilibrium(const ValueTable& elements, std::span<const double> potentials, std::span<const double> moles, double pressure_ratio) -> Result<std::vector<double>> {
    const std::size_t count = moles.size();
    if (count == 0 || count > 50 || potentials.size() != count || elements.empty() || elements.size() > 50 || !within(potentials, -1e4, 1e4) || !within(moles, 0, 1e100) ||
        !(total(moles) >= 1e-100) || !(pressure_ratio >= 1e-100) || !(pressure_ratio <= 1e100) ||
        !std::ranges::all_of(elements, [&](const Values& row) { return row.size() == count && within(row, 0, 1e3); })) {
        return domain<Values>();
    }
    const double size = total(moles);
    // The species that the elements at hand allow, and each made of something.
    std::vector<std::size_t> present;
    for (std::size_t i = 0; i < count; ++i) {
        const Values atoms = column(elements, i);
        if (!(total(atoms) > 0)) {
            return domain<Values>();
        }
        if (std::ranges::all_of(elements, [&](const Values& row) { return row.at(i) == 0 || dot(row, moles) > 0; })) {
            present.push_back(i);
        }
    }
    const auto pick = [&](View v) { return present | std::views::transform([&](std::size_t i) { return v.subspan(i).front(); }) | std::ranges::to<Values>(); };
    // Rows that depend on others say nothing new: they are dropped by elimination.
    ValueTable rows;
    ValueTable reduced;
    for (const Values& row : elements) {
        const Values full = pick(row);
        Values rest = full;
        for (const Values& r : reduced) {
            const auto pivot = std::ranges::max_element(r, {}, [](double v) { return std::abs(v); });
            const double factor = rest.at(static_cast<std::size_t>(pivot - r.begin())) / *pivot;
            std::ranges::transform(rest, r, rest.begin(), [&](double a, double b) { return a - factor * b; });
        }
        if (std::ranges::any_of(rest, [](double v) { return std::abs(v) > 1e-9; })) {
            rows.push_back(full);
            reduced.push_back(std::move(rest));
        }
    }
    const Values start = pick(moles);
    const Values wanted = rows | std::views::transform([&](const Values& row) { return dot(row, start) / size; }) | std::ranges::to<Values>();
    const Values energy = pick(potentials) | std::views::transform([&](double g) { return g + std::log(pressure_ratio); }) | std::ranges::to<Values>();
    const std::size_t m = rows.size();

    // Newton's method for the logarithms of the amounts and of their sum, with the multipliers of the elements (NASA RP-1311).
    Values log_n(present.size(), -std::log(static_cast<double>(present.size())));
    double log_sum = 0;
    for (int round = 0; round < 1000; ++round) {
        const Values n = log_n | std::views::transform([](double v) { return std::exp(v); }) | std::ranges::to<Values>();
        const double sum = std::exp(log_sum);
        const Values mu = std::views::zip_transform([&](double g, double l) { return g + l - log_sum; }, energy, log_n) | std::ranges::to<Values>();
        DenseMatrix a(m + 1, m + 1);
        ComplexVector b;
        for (std::size_t i = 0; const Values& row : rows) {
            const Values weighted = scaled(row, n);
            for (std::size_t j = 0; const Values& other : rows) {
                a(i, j++) = dot(weighted, other);
            }
            a(i, m) = total(weighted);
            a(m, i) = total(weighted);
            b.emplace_back(wanted.at(i) - total(weighted) + dot(weighted, mu));
            ++i;
        }
        a(m, m) = total(n) - sum;
        b.emplace_back(sum - total(n) + dot(n, mu));
        const auto solution = solve_linear(a, b);
        if (!solution) {
            break;
        }
        const double grow = solution->back().real();
        Values change;
        for (std::size_t j = 0; const double potential : mu) {
            double step = grow - potential;
            for (const auto& [row, multiplier] : std::views::zip(rows, *solution)) {
                step += row.at(j) * multiplier.real();
            }
            change.push_back(step);
            ++j;
        }
        double damping = 1;
        double worst = std::abs(grow);
        for (const auto& [l, step, amount] : std::views::zip(log_n, change, n)) {
            const double share = l - log_sum;
            worst = std::max(worst, std::abs(step) * std::max(amount, 1e-13));
            if (share > -18.4) {
                damping = std::min(damping, 2 / std::max({std::abs(step), 5 * std::abs(grow), 2.0}));
            } else if (step > 0) {
                damping = std::min(damping, std::abs((-share - 9.21) / (step - grow)));
            }
        }
        if (!std::isfinite(worst)) {
            break;
        }
        std::ranges::transform(log_n, change, log_n.begin(), [&](double l, double step) { return l + damping * step; });
        log_sum += damping * grow;
        if (worst < 1e-13 && damping == 1) {
            Values out(count, 0.0);
            for (const auto& [i, l] : std::views::zip(present, log_n)) {
                out.at(i) = size * std::exp(l);
            }
            const bool balanced = std::ranges::all_of(elements, [&](const Values& row) { return std::abs(dot(row, out) - dot(row, moles)) <= 1e-10 * dot(row, moles); });
            return balanced && within(out, 0, 1e300) ? Result<Values>{std::move(out)} : make_error<Values>(MathError::not_converged);
        }
    }
    return make_error<Values>(MathError::not_converged);
}

}  // namespace nimblecas
