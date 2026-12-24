// Fuzz tests for nimblecas.mixtures (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.thermodynamics;
import nimblecas.mixtures;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Values = std::vector<double>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(double a, double b, double relative) -> bool { return std::abs(a - b) <= relative * std::max(std::abs(a), std::abs(b)); }
auto real(fuzz::Source& s, double least, double greatest) -> double { return least + (greatest - least) * static_cast<double>(s.below(100001)) / 100000; }
auto random_values(fuzz::Source& s, std::size_t n, double least, double greatest) -> Values {
    Values out;
    for (std::size_t i = 0; i < n; ++i) {
        out.push_back(real(s, least, greatest));
    }
    return out;
}
auto random_composition(fuzz::Source& s, std::size_t n) -> Values {
    Values out = random_values(s, n, 0.05, 1);
    const double sum = std::ranges::fold_left(out, 0.0, std::plus<>{});
    std::ranges::for_each(out, [&](double& v) { v /= sum; });
    return out;
}
auto random_table(fuzz::Source& s, std::size_t n, double least, double greatest, double diagonal) -> ValueTable {
    ValueTable out;
    for (std::size_t i = 0; i < n; ++i) {
        out.push_back(random_values(s, n, least, greatest));
        out.back().at(i) = diagonal;
    }
    return out;
}
// `strength` 1 gives mild deviations from ideality, for which the liquid does not split.
auto random_model(fuzz::Source& s, std::size_t n, double strength) -> ActivityModel {
    auto form = static_cast<ActivityForm>(s.below(6));
    if (n != 2 && (form == ActivityForm::margules || form == ActivityForm::van_laar)) {
        form = ActivityForm::wilson;
    }
    ActivityModel out{.form = form, .nonrandomness = real(s, 0.1, 0.5)};
    if (form == ActivityForm::margules || form == ActivityForm::van_laar) {
        out.interaction = random_table(s, n, 0.1 * strength, strength, 0);
        return out;
    }
    if (form == ActivityForm::nrtl) {
        out.interaction = random_table(s, n, -0.4 * strength, 0.6 * strength, 0);
        return out;
    }
    out.interaction = random_table(s, n, 1 - 0.4 * std::min(strength, 2.0), 1 + 0.4 * strength, 1);
    out.volumes = random_values(s, n, 1, 1 + strength);
    out.surfaces = random_values(s, n, 1, 1 + strength);
    return out;
}
auto partial(const Values& x, const Values& log_gamma, const Values& saturation) -> Values {
    return std::views::zip_transform([](double a, double g, double p) { return a * std::exp(g) * p; }, x, log_gamma, saturation) | std::ranges::to<Values>();
}

auto activities(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 2 + s.below(4);
    const ActivityModel model = random_model(s, n, real(s, 0.1, 2.4));
    const Values x = random_composition(s, n);
    const auto g = log_activity_coefficients(model, x);
    if (!g) {
        return "no coefficients";
    }
    const auto excess = excess_gibbs(model, x);
    const auto mixing = mixing_gibbs(model, x);
    if (!excess || !mixing) { return "excess_gibbs or mixing_gibbs gives an error"; }
    const double ideal = std::ranges::fold_left(x, 0.0, [](double sum, double v) { return sum + v * std::log(v); });
    if (std::abs(*excess + ideal - *mixing) > 1e-12) {
        return "the energy of mixing";
    }
    // log gamma_i - log gamma_j is the slope of G^E from j to i, and Gibbs-Duhem holds.
    const double h = 1e-5;
    Values up = x;
    up.front() += h;
    up.back() -= h;
    Values down = x;
    down.front() -= h;
    down.back() += h;
    const auto excess_gibbs_result = excess_gibbs(model, up);
    const auto excess_gibbs_result_2 = excess_gibbs(model, down);
    if (!excess_gibbs_result || !excess_gibbs_result_2) { return "excess_gibbs gives an error"; }
    const double slope = (*excess_gibbs_result - *excess_gibbs_result_2) / (2 * h);
    const ActivityFunction f = [&](std::span<const double> at) { return log_activity_coefficients(model, at); };
    const auto defect = gibbs_duhem_defect(f, x, 0, n - 1, 1e-4);
    if (!defect) { return "gibbs_duhem_defect gives an error"; }
    return holds(std::abs(slope - (g->front() - g->back())) < 1e-6 && std::abs(*defect) < 1e-4, std::format("Gibbs and Duhem: {} {}", slope - (g->front() - g->back()), *defect));
}
auto low_pressure(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 2 + s.below(3);
    const ActivityModel model = random_model(s, n, 0.8);
    const Values z = random_composition(s, n);
    const Values saturation = random_values(s, n, 10, 200);
    const auto bubble = bubble_pressure(model, z, saturation);
    const auto dew = dew_pressure(model, z, saturation);
    if (!bubble || !dew || !(dew->pressure <= bubble->pressure * (1 + 1e-12))) {
        return "bubble and dew";
    }
    // The first drop has this vapour above it.
    const auto back = bubble_pressure(model, dew->liquid, saturation);
    if (!back) { return "bubble_pressure gives an error"; }
    if (!near(back->pressure, dew->pressure, 1e-10) || !near(back->vapour.front(), z.front(), 1e-10)) {
        return "the dew point";
    }
    const double pressure = dew->pressure + real(s, -0.2, 1.2) * (bubble->pressure - dew->pressure);
    const auto split = flash(model, z, saturation, pressure);
    if (!split) {
        return "no flash";
    }
    const bool between = pressure > dew->pressure * (1 + 1e-9) && pressure < bubble->pressure * (1 - 1e-9);
    const bool outside = pressure < dew->pressure * (1 - 1e-9) || pressure > bubble->pressure * (1 + 1e-9);
    if ((between && !split->two_phases) || (outside && split->two_phases)) {
        return "the number of phases";
    }
    if (!split->two_phases) {
        return holds(split->vapour_fraction == (pressure > bubble->pressure ? 0 : 1) || !outside, "which phase");
    }
    const auto log_activity_coefficients_result = log_activity_coefficients(model, split->liquid);
    if (!log_activity_coefficients_result) { return "log_activity_coefficients gives an error"; }
    const Values p = partial(split->liquid, *log_activity_coefficients_result, saturation);
    for (const auto& [zi, xi, yi, pi] : std::views::zip(z, split->liquid, split->vapour, p)) {
        if (std::abs(xi + split->vapour_fraction * (yi - xi) - zi) > 1e-10 || !near(yi * pressure, pi, 1e-9)) {
            return "balance and equilibrium";
        }
    }
    return fuzz::pass();
}
auto rachford(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 1 + s.below(8);
    const Values z = random_composition(s, n);
    Values k;
    for (std::size_t i = 0; i < n; ++i) {
        k.push_back(std::pow(10, real(s, -6, 6)));
    }
    const auto b = vapour_fraction(z, k);
    if (!b || *b < 0 || *b > 1) {
        return "a part";
    }
    const auto sum = [&](double part) {
        double out = 0;
        double size = 0;
        for (const auto& [zi, ki] : std::views::zip(z, k)) {
            const double term = zi * (ki - 1) / (1 - part + part * ki);
            out += term;
            size += std::abs(term) * (1 + part * std::abs(ki - 1) / (1 - part + part * ki));
        }
        return std::pair{out, size};
    };
    const auto [value, size] = sum(*b);
    return holds(*b == 0 ? sum(0).first <= 0 : *b == 1 ? sum(1).first >= 0 : std::abs(value) < 1e-9 * size, "the equation");
}
auto azeotrope(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const ActivityModel model = random_model(s, 2, 1);
    const Values saturation = random_values(s, 2, 50, 100);
    const auto places = azeotropes(model, saturation);
    if (!places) {
        return holds(saturation.front() == saturation.back(), "no answer");
    }
    for (const double x : *places) {
        // There the bubble pressure has an extremum and the phases are equal.
        const auto here = bubble_pressure(model, Values{x, 1 - x}, saturation);
        if (!here) { return "bubble_pressure gives an error"; }
        if (std::abs(here->vapour.front() - x) > 1e-10) {
            return "equal phases";
        }
    }
    // One sign change at least when the ends differ in sign.
    const auto log_activity_coefficients_result = log_activity_coefficients(model, Values{0, 1});
    if (!log_activity_coefficients_result) { return "log_activity_coefficients gives an error"; }
    const double left = log_activity_coefficients_result->front() + std::log(saturation.front() / saturation.back());
    const auto log_activity_coefficients_result_2 = log_activity_coefficients(model, Values{1, 0});
    if (!log_activity_coefficients_result_2) { return "log_activity_coefficients gives an error"; }
    const double right = -log_activity_coefficients_result_2->back() + std::log(saturation.front() / saturation.back());
    return holds(left * right >= 0 ? places->size() % 2 == 0 : places->size() % 2 == 1, "the number");
}

auto random_mixture(fuzz::Source& s, std::size_t n) -> CubicMixture {
    const auto model = static_cast<CubicModel>(s.below(4));
    CubicMixture out;
    for (std::size_t i = 0; i < n; ++i) {
        const double tc = real(s, 150, 500);
        const double pc = real(s, 2e6, 6e6);
        const double w = real(s, 0, 0.3);
        out.components.push_back({model, tc, pc, w});
    }
    if (s.chance(0.7)) {
        out.interaction.assign(n, Values(n, 0.0));
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < i; ++j) {
                const double k = real(s, -0.05, 0.1);
                out.interaction.at(i).at(j) = k;
                out.interaction.at(j).at(i) = k;
            }
        }
    }
    return out;
}
auto fugacities(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 1 + s.below(4);
    const CubicMixture mixture = random_mixture(s, n);
    const Values x = random_composition(s, n);
    const double t = real(s, 200, 700);
    const double p = std::pow(10, real(s, 3, 7.5));
    const auto here = mixture_properties(mixture, x, t, p);
    if (!here || here->log_fugacity.size() != n || !near(here->compressibility, p * here->volume / (kGasConstant * t), 1e-12)) {
        return "the properties";
    }
    if (n == 1) {
        const auto pure = residual_properties(mixture.components.front(), t, p);
        if (!pure) { return "residual_properties gives an error"; }
        return holds(std::abs(pure->log_fugacity - here->log_fugacity.front()) < 1e-10 * (1 + std::abs(pure->log_fugacity)), "one component");
    }
    // sum x_i d log phi_i = 0 along the composition, in the same phase.
    const double h = 1e-5;
    const auto moved = [&](double step) {
        Values y = x;
        y.front() -= step;
        y.back() += step;
        return mixture_properties(mixture, y, t, p);
    };
    const auto up = moved(h);
    const auto down = moved(-h);
    if (!up || !down) { return "mixture_properties gives an error"; }
    if (!near(up->volume, down->volume, 1e-2)) {
        return fuzz::skip();
    }
    double sum = 0;
    double size = 1;
    for (const auto& [xi, a, b] : std::views::zip(x, up->log_fugacity, down->log_fugacity)) {
        sum += xi * (a - b) / (2 * h);
        size += std::abs(a - b) / (2 * h);
    }
    return holds(std::abs(sum) < 1e-4 * size, std::format("Gibbs and Duhem: {}", sum));
}
auto cubic_flash(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t n = 1 + s.below(4);
    const CubicMixture mixture = random_mixture(s, n);
    const Values z = random_composition(s, n);
    const double t = real(s, 200, 500);
    const double p = std::pow(10, real(s, 4, 7));
    const auto split = flash(mixture, z, t, p);
    if (!split) {
        return "an error";
    }
    if (!split->two_phases) {
        // Trials near the pure components have no lower energy.
        const auto feed = mixture_properties(mixture, z, t, p);
        if (!feed) { return "mixture_properties gives an error"; }
        for (std::size_t i = 0; n > 1 && i < n; ++i) {
            Values w(n, 0.02 / static_cast<double>(n - 1));
            w.at(i) = 0.98;
            const auto trial = mixture_properties(mixture, w, t, p);
            if (!trial) { return "mixture_properties gives an error"; }
            double energy = 0;
            for (const auto& [wi, zi, a, b] : std::views::zip(w, z, trial->log_fugacity, feed->log_fugacity)) {
                energy += wi * (std::log(wi / zi) + a - b);
            }
            if (energy < -1e-9) {
                return "a better phase";
            }
        }
        return fuzz::pass();
    }
    const auto liquid = mixture_properties(mixture, split->liquid, t, p);
    const auto vapour = mixture_properties(mixture, split->vapour, t, p);
    if (!liquid || !vapour) { return "mixture_properties gives an error"; }
    if (liquid->volume > vapour->volume) {
        return "the denser phase";
    }
    for (const auto& [zi, xi, yi, a, b] : std::views::zip(z, split->liquid, split->vapour, liquid->log_fugacity, vapour->log_fugacity)) {
        if (std::abs(xi + split->vapour_fraction * (yi - xi) - zi) > 1e-9 || std::abs(std::log(xi / yi) + a - b) > 1e-6) {
            return "balance and equilibrium";
        }
    }
    return fuzz::pass();
}

// Two components: no two phases on a grid of compositions, and not the feed alone, have less energy than the answer.
auto least_energy(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const double k = real(s, -0.05, 0.2);
    const auto model = static_cast<CubicModel>(1 + s.below(3));
    const std::array<CubicFluid, 5> fluids{{{model, 190.6, 4.6e6, 0.012}, {model, 562, 4.9e6, 0.21}, {model, 647.1, 22.06e6, 0.345}, {model, 304.2, 7.38e6, 0.224}, {model, 369.8, 4.25e6, 0.152}}};
    const std::size_t first = s.below(5);
    const CubicMixture mixture{.components = {fluids.at(first), fluids.at((first + 1 + s.below(4)) % 5)}, .interaction = {{0, k}, {k, 0}}};
    const double z = real(s, 0.02, 0.98);
    const double t = real(s, 0.6, 1.1) * (z * mixture.components.front().critical_temperature + (1 - z) * mixture.components.back().critical_temperature);
    const double p = std::pow(10, real(s, 5, 7.2));
    const auto energy = [&](double x) {
        const double other = std::max(1 - x, 1e-300);
        return mixture_properties(mixture, Values{x, 1 - x}, t, p).transform([&](const MixtureProperties& m) {
            return (x > 0 ? x * (std::log(x) + m.log_fugacity.front()) : 0) + (1 - x) * (std::log(other) + m.log_fugacity.back());
        });
    };
    const auto split = flash(mixture, Values{z, 1 - z}, t, p);
    if (split == std::unexpected(MathError::not_converged) || mixture_properties(mixture, Values{z, 1 - z}, t, p) == std::unexpected(MathError::domain_error)) {
        return fuzz::skip();
    }
    const auto answer = split.and_then([&](const PhaseSplit& a) {
        return zip_results(energy(a.liquid.front()), energy(a.vapour.front())).transform([&](const auto& g) { return std::lerp(std::get<0>(g), std::get<1>(g), a.vapour_fraction); });
    });
    double least = std::numeric_limits<double>::infinity();
    for (int i = 0; i < 40; ++i) {
        for (int j = 1; j <= 40; ++j) {
            const double x = z * std::pow(i / 40.0, 3);
            const double y = 1 - (1 - z) * std::pow(1 - j / 40.0, 3);
            least = std::min(least, zip_results(energy(x), energy(y)).transform([&](const auto& g) { return std::lerp(std::get<0>(g), std::get<1>(g), (z - x) / (y - x)); }).value_or(least));
        }
    }
    return answer.transform([&](double g) { return g < least + 5e-3 ? fuzz::pass() : fuzz::Verdict{std::format("{} and {}", g, least)}; }).value_or(fuzz::Verdict{"an error"});
}
// Gibbs's condition for three components: no composition lies below the plane that touches the Gibbs energy at the phases.
auto below_no_phase(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto model = static_cast<CubicModel>(1 + s.below(3));
    const std::array<CubicFluid, 5> fluids{{{model, 562, 4.9e6, 0.21}, {model, 647.1, 22.06e6, 0.345}, {model, 304.2, 7.38e6, 0.224}, {model, 369.8, 4.25e6, 0.152}, {model, 190.6, 4.6e6, 0.012}}};
    const std::size_t first = s.below(5);
    const double k01 = real(s, 0, 0.2);
    const double k02 = real(s, 0, 0.2);
    const double k12 = real(s, 0, 0.2);
    const CubicMixture mixture{.components = {fluids.at(first), fluids.at((first + 1) % 5), fluids.at((first + 2) % 5)}, .interaction = {{0, k01, k02}, {k01, 0, k12}, {k02, k12, 0}}};
    const Values z = random_composition(s, 3);
    const double t = real(s, 200, 480);
    const double p = std::pow(10, real(s, 5, 7));
    const auto logs = [&](const Values& w) {
        return mixture_properties(mixture, w, t, p).transform([&](const MixtureProperties& m) {
            return std::views::zip_transform([](double x, double f) { return std::log(x) + f; }, w, m.log_fugacity) | std::ranges::to<Values>();
        });
    };
    const auto split = flash(mixture, z, t, p);
    if (split == std::unexpected(MathError::inexact)) {
        return fuzz::skip();  // three phases
    }
    return split.and_then([&](const PhaseSplit& a) { return zip_results(logs(a.liquid), logs(a.vapour)).transform([&](const auto& h) {
                    const auto& [liquid, vapour] = h;
                    return a.liquid.front() > a.vapour.front() ? liquid : vapour;
                }); })
        .transform([&](const Values& plane) {
            for (int k = 0; k < 200; ++k) {
                const Values w = random_composition(s, 3);
                const double height = logs(w).transform([&](const Values& own) {
                    return std::ranges::fold_left(std::views::zip_transform([](double x, double a, double b) { return x * (a - b); }, w, own, plane), 0.0, std::plus{});
                }).value_or(-1.0);
                if (!(height > -1e-7)) {
                    return fuzz::Verdict{std::format("a phase at {}", height)};
                }
            }
            return fuzz::pass();
        })
        .value_or(fuzz::Verdict{"an error"});
}
// Methane and benzene, nearly, where it is so cold that they are two liquids: the denser one comes first.
auto two_liquids(double share, double temperature, double pressure) -> fuzz::Verdict {
    const CubicMixture mixture{.components = {{CubicModel::redlich_kwong, 190.6, 4.6e6, 0.012}, {CubicModel::redlich_kwong, 562, 4.9e6, 0.21}}, .interaction = {{0, 0.12}, {0.12, 0}}};
    const auto volume = [&](const Values& x) { return mixture_properties(mixture, x, temperature, pressure).transform([](const MixtureProperties& m) { return m.volume; }); };
    return flash(mixture, Values{share, 1 - share}, temperature, pressure)
        .and_then([&](const PhaseSplit& s) {
            return zip_results(volume(s.liquid), volume(s.vapour)).transform([&](const auto& v) {
                return !s.two_phases || std::get<0>(v) < std::get<1>(v) ? fuzz::pass() : fuzz::Verdict{"the denser phase"};
            });
        })
        .value_or(fuzz::Verdict{"an error"});
}

auto one_reaction(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    // A + b B = c C + d D.
    const Values nu{-1, -static_cast<double>(1 + s.below(3)), static_cast<double>(1 + s.below(3)), static_cast<double>(1 + s.below(2)), 0};
    const Values moles = random_values(s, 5, 0.1, 2);
    const double log_k = real(s, -15, 15);
    const double pressure = std::pow(10, real(s, -2, 2));
    const auto state = reaction_equilibrium(nu, moles, log_k, pressure);
    if (!state) {
        return "no equilibrium";
    }
    const double sum = std::ranges::fold_left(state->moles, 0.0, std::plus<>{});
    double log_q = 0;
    double sensitivity = 1;
    for (const auto& [v, n, start] : std::views::zip(nu, state->moles, moles)) {
        if (std::abs(n - start - v * state->extent) > 1e-12) {
            return "the balance";
        }
        log_q += v == 0 ? 0 : v * std::log(n / sum * pressure);
        sensitivity += v * v / n;
    }
    if (std::abs(log_q - log_k) > 1e-14 * sensitivity) {
        return "the constant";
    }
    // The same from the least Gibbs energy, with "elements" that the reaction conserves. They span all that is conserved.
    const double b = -nu.at(1);
    const double c = nu.at(2);
    const double d = nu.at(3);
    const ValueTable elements{{c, 0, 1, 0, 0}, {d, 0, 0, 1, 0}, {0, c, b, 0, 0}, {0, 0, 0, 0, 1}};
    const Values potentials{0, 0, 0, -log_k / d, real(s, -5, 5)};
    const auto least = gibbs_equilibrium(elements, potentials, moles, pressure);
    if (!least) {
        return "no least energy";
    }
    for (const auto& [a, b] : std::views::zip(*least, state->moles)) {
        if (std::abs(a - b) > 1e-8) {
            return std::format("two ways: {} and {}", *least, state->moles);
        }
    }
    return fuzz::pass();
}
auto constants(double g, double t0, double h, double t) -> fuzz::Verdict {
    const auto k = log_equilibrium_constant(g, t0);
    if (!k) { return "log_equilibrium_constant gives an error"; }
    // With dG = dH - T dS both constant.
    const double entropy = (h - g) / t0;
    return zip_results(van_t_hoff(*k, t0, h, t), log_equilibrium_constant(h - t * entropy, t)).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(std::abs(first - second) < 1e-10 * (1 + std::abs(g) + std::abs(h)) / 100, "van 't Hoff"); })).value_or(fuzz::Verdict{"van_t_hoff or log_equilibrium_constant gives an error"});
}
auto hostile(double a, double b, std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const Values odd{a, b};
    const Values half{0.5, 0.5};
    const ActivityModel model{.form = static_cast<ActivityForm>(s.below(8)), .interaction = {{0, a}, {b, 0}}, .nonrandomness = b, .volumes = odd, .surfaces = odd};
    ActivityModel ones = model;
    ones.interaction = {{1, a}, {b, 1}};
    ones.volumes = {1, 2};
    const auto fine = [](const auto& r) {
        return !r || std::ranges::all_of(*r, [](double v) { return std::isfinite(v); });
    };
    const auto finite = [](const Result<PhaseSplit>& r) { return !r || (std::isfinite(r->pressure) && std::isfinite(r->vapour_fraction) && std::ranges::all_of(r->liquid, [](double v) { return std::isfinite(v); })); };
    for (const ActivityModel& m : {model, ones}) {
        if (!fine(log_activity_coefficients(m, half)) || !fine(log_activity_coefficients(m, odd)) || !finite(bubble_pressure(m, half, odd)) || !finite(dew_pressure(m, half, odd)) ||
            !finite(flash(m, half, Values{1, 2}, a)) || !fine(azeotropes(m, odd))) {
            return "an activity";
        }
    }
    const auto r = reaction_equilibrium(Values{-1, a, b}, Values{1, b, a}, a, 1);
    const CubicMixture gas{.components = {{CubicModel::soave, 300, 5e6, 0.1}, {CubicModel::soave, 400, 5e6, 0.1}}, .interaction = {{0, a}, {a, 0}}};
    return holds(fine(gibbs_equilibrium({{1, 2}}, odd, half)) && fine(gibbs_equilibrium({{1, a}}, half, half, std::abs(b))) && (!r || fine(Result<Values>{r->moles})) && finite(flash(gas, half, 300, std::abs(b))) &&
                     finite(flash(gas, half, a, 1e6)) && !flash(CubicMixture{}, {}, 1, 1) && !gibbs_equilibrium({}, {}, {}) && !vapour_fraction({}, {}) && !gibbs_duhem_defect({}, half, 0, 1),
                 "a value that is not finite");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto any = fuzz::Arbitrary<double>::make();
    using fuzz::reals;
    return fuzz::Suite("fuzz: nimblecas.mixtures")
        .function("log_activity_coefficients", activities, seeds)
        .function("excess_gibbs", activities, seeds)
        .function("mixing_gibbs", activities, seeds)
        .function("gibbs_duhem_defect", activities, seeds)
        .function("bubble_pressure", low_pressure, seeds)
        .function("dew_pressure", low_pressure, seeds)
        .function("flash", low_pressure, seeds)
        .function("vapour_fraction", rachford, seeds)
        .function("azeotropes", azeotrope, seeds)
        .function("mixture_properties", fugacities, seeds)
        .law("flash of a cubic mixture", cubic_flash, seeds)
        .law("flash of two components has the least energy", least_energy, seeds)
        .law("flash of three components: nothing is below the plane", below_no_phase, seeds)
        .law("flash into two liquids", two_liquids, fuzz::reals(0.2, 0.95), fuzz::reals(140, 185), fuzz::reals(5e6, 2e7))
        .function("reaction_equilibrium", one_reaction, seeds)
        .function("gibbs_equilibrium", one_reaction, seeds)
        .function("log_equilibrium_constant", constants, reals(-1e5, 1e5), reals(200, 2000), reals(-1e5, 1e5), reals(200, 2000))
        .function("van_t_hoff", constants, reals(-1e5, 1e5), reals(200, 2000), reals(-1e5, 1e5), reals(200, 2000))
        .law("any argument", hostile, any, any, seeds)
        .run();
}
