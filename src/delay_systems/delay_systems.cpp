// The implementation of nimblecas.delay_systems.
// @author Olumuyiwa Oluwasanmi

module nimblecas.delay_systems;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.quadrature;

namespace nimblecas {
namespace {

using Vector = std::vector<double>;
using Step = DelaySolution::Step;

constexpr std::size_t kStages = 8;
// Jumps in higher derivatives are left to the step control: with several delays the number of breaking points
// grows like a power of their number with this order.
constexpr int kLastOrder = 5;

// P_0 .. P_8 at x.
using Basis = std::array<double, kStages + 1>;
auto legendre(double x) -> Basis {
    Basis p{};
    double before = 0.0;
    double now = 1.0;
    double m = 0.0;
    for (double& value : p) {
        value = now;
        now = ((2.0 * m + 1.0) * x * now - m * std::exchange(before, now)) / (m + 1.0);
        m += 1.0;
    }
    return p;
}
auto finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

auto slope_in(const Step& s, double t) -> Vector {
    const Basis p = legendre(2.0 * (t - s.from) / s.width - 1.0);
    Vector out(s.value.size(), 0.0);
    for (const auto& [row, weight] : std::views::zip(s.slope, p)) {
        for (auto&& [y, c] : std::views::zip(out, row)) {
            y += weight * c;
        }
    }
    return out;
}
auto value_in(const Step& s, double t) -> Vector {
    const double x = 2.0 * (t - s.from) / s.width - 1.0;
    const Basis p = legendre(x);
    Vector out = s.value;
    // The integral of P_k from -1 to x is (P_(k+1) - P_(k-1)) / (2 k + 1), and x + 1 for k = 0.
    double before = -1.0;
    for (const auto& [k, row] : std::views::enumerate(s.slope)) {
        const auto degree = static_cast<std::size_t>(k);
        const double weight = 0.5 * s.width * (p.at(degree + 1) - before) / (2.0 * static_cast<double>(k) + 1.0);
        before = p.at(degree);
        for (auto&& [y, c] : std::views::zip(out, row)) {
            y += weight * c;
        }
    }
    return out;
}

}  // namespace

class DelaySolver {
public:
    DelaySolver(const DelayProblem& problem, double end, const DelayOptions& options, const GaussRule& rule)
        : p_(problem), end_(end), o_(options), rule_(rule) {
        s_.history_ = p_.history;
        s_.history_slope_ = p_.history_slope;
        for (const double x : rule_.nodes) {
            basis_.push_back(legendre(x));
        }
    }

    [[nodiscard]] auto run() -> Result<DelaySolution> {
        Vector y = p_.history(p_.start);
        const bool jump = !p_.initial.empty();
        if (jump) {
            y = p_.initial;
        }
        s_.dimension_ = y.size();
        if (y.empty() || !finite(y) || p_.history(p_.start).size() != y.size() || (p_.history_slope && p_.history_slope(p_.start).size() != y.size())) {
            return make_error<DelaySolution>(MathError::domain_error);
        }
        for (const double t : p_.history_jumps) {
            if (std::isfinite(t) && t < p_.start) {
                breaks_.push_back({t, 0});
            }
        }
        std::ranges::sort(breaks_, {}, &BreakingPoint::time);
        breaks_.push_back({p_.start, jump ? 0 : 1});
        double t = p_.start;
        double h = std::min({0.01 * (end_ - t), o_.max_step, 0.1});
        std::size_t tries = 0;
        std::optional<int> arrives;  // the order of the breaking point at which the step ends
        std::size_t cuts = 0;
        return try_repeat([&] { return t < end_; }, [&]() -> Result<void> {
            if (++tries > o_.max_steps || !(h > 1e-14 * std::max(std::abs(t), 1e-3 * (end_ - p_.start)))) {
                return make_error<void>(MathError::not_converged);
            }
            const bool last = t + h >= end_ * (1.0 - 1e-15 * (end_ > 0 ? 1.0 : -1.0)) && !arrives;
            h = last ? end_ - t : h;
            Step step{.from = t, .width = h, .value = y, .slope = guess(t, h)};
            return collocate(step).and_then([&](const auto& solved) -> Result<void> {
                return (arrives && cuts > 6 ? Result<std::optional<BreakingPoint>>{std::nullopt} : first_crossing(step)).and_then([&](const auto& crossing) -> Result<void> {
                    if (crossing && solved != Outcome::diverged) {
                        h = crossing->time - t;
                        arrives = crossing->order;
                        ++cuts;
                        return {};
                    }
                    const double error = solved == Outcome::solved ? step_error(step) : 1e10;
                    if (error > 1.0) {
                        h *= solved == Outcome::solved ? std::clamp(0.9 * std::pow(error, -1.0 / 9.0), 0.1, 0.8) : 0.4;
                        arrives.reset();
                        cuts = 0;
                        return {};
                    }
                    y = value_in(step, t + h);
                    t = last ? end_ : t + h;
                    s_.steps_.push_back(std::move(step));
                    if (arrives && *arrives <= kLastOrder && t < end_) {
                        breaks_.push_back({t, *arrives});
                    }
                    arrives.reset();
                    cuts = 0;
                    h = std::min(o_.max_step, h * std::clamp(0.9 * std::pow(std::max(error, 1e-12), -1.0 / 9.0), 0.3, 4.0));
                    return {};
                });
            });
        }).and_then([&]() -> Result<DelaySolution> {
            std::ranges::copy_if(breaks_, std::back_inserter(s_.breaks_), [&](const BreakingPoint& b) { return b.time >= p_.start; });
            return std::move(s_);
        });
    }

    static auto set_error(DelaySolution& s, double error) -> void { s.error_ = error; }
    static auto ends(const DelaySolution& s) -> Vector {
        return s.steps_ | std::views::transform([](const Step& k) { return k.from + k.width; }) | std::ranges::to<Vector>();
    }

private:
    enum class Outcome : std::uint8_t { solved, diverged };

    // The slope of the step before, continued.
    auto guess(double t, double h) const -> std::vector<Vector> {
        std::vector<Vector> rows(kStages, Vector(s_.dimension_, 0.0));
        const bool smooth = !s_.steps_.empty() && !breaks_.empty() && breaks_.back().time < t;
        if (!smooth || h > 3.0 * s_.steps_.back().width) {
            return rows;
        }
        std::vector<Vector> at;
        for (const double x : rule_.nodes) {
            at.push_back(slope_in(s_.steps_.back(), t + 0.5 * h * (x + 1.0)));
        }
        return transformed(at);
    }
    // From values at the Gauss points to Legendre coefficients.
    auto transformed(const std::vector<Vector>& values) const -> std::vector<Vector> {
        std::vector<Vector> rows(kStages, Vector(s_.dimension_, 0.0));
        for (const auto& [node, weight, p] : std::views::zip(values, rule_.weights, basis_)) {
            for (auto&& [k, row] : std::views::enumerate(rows)) {
                const double c = weight * p.at(static_cast<std::size_t>(k)) * (static_cast<double>(k) + 0.5);
                for (auto&& [out, v] : std::views::zip(row, node)) {
                    out += c * v;
                }
            }
        }
        return rows;
    }

    // The breaking points around a delayed time: the nearest at or before it, and the next one.
    struct Window {
        std::optional<BreakingPoint> lower;
        std::optional<BreakingPoint> upper;
    };
    auto window(double when) const -> Window {
        const auto after = std::ranges::upper_bound(breaks_, when, {}, &BreakingPoint::time);
        Window w;
        if (after != breaks_.begin()) {
            w.lower = *std::prev(after);
        }
        if (after != breaks_.end()) {
            w.upper = *after;
        }
        return w;
    }
    auto windows(const Step& now) const -> Result<std::vector<Window>> {
        const double middle = now.from + 0.5 * now.width;
        return times(middle, value_in(now, middle)).transform([&](const Vector& at) {
            return at | std::views::transform([&](double a) { return window(a); }) | std::ranges::to<std::vector<Window>>();
        });
    }
    auto times(double t, const Vector& y) const -> Result<Vector> {
        const double slack = 1e-12 * (1.0 + std::abs(t));
        const auto one = [&](const DelayedTime& a) {
            return a(t, y).and_then([&](double v) { return std::isfinite(v) && v <= t + slack ? Result<double>{std::min(v, t)} : make_error<double>(MathError::domain_error); });
        };
        return zip_results(try_transform(p_.values_at, one), try_transform(p_.slopes_at, one)).transform([](const auto& parts) {
            Vector all = std::get<0>(parts);
            all.append_range(std::get<1>(parts));
            return all;
        });
    }

    // y or y' at a delayed time, from the piece on the side of the breaking points on which the middle of the
    // step looks, so that a jump is met from within.
    auto late(double when, const Window& w, const Step& now, bool slope) const -> Result<Vector> {
        const double slack = 1e-9 * (1.0 + std::abs(when)) + 0.5 * now.width;
        double side = when;
        if (w.lower && when <= w.lower->time && when > w.lower->time - slack) {
            side = std::nextafter(w.lower->time, std::numeric_limits<double>::infinity());
        } else if (w.upper && when >= w.upper->time && when < w.upper->time + slack) {
            side = std::nextafter(w.upper->time, -std::numeric_limits<double>::infinity());
        }
        if (side < p_.start || (side == p_.start && s_.steps_.empty() && now.from > p_.start)) {
            const double at = std::min(when, p_.start);
            const Vector v = slope ? p_.history_slope(at) : p_.history(at);
            return v.size() == s_.dimension_ && finite(v) ? Result<Vector>{v} : make_error<Vector>(MathError::domain_error);
        }
        if (side >= now.from) {
            return slope ? slope_in(now, when) : value_in(now, when);
        }
        const auto after = std::ranges::upper_bound(s_.steps_, side, {}, &Step::from);
        const Step& found = *std::prev(after);
        return slope ? slope_in(found, when) : value_in(found, when);
    }

    auto rhs(double t, const Vector& y, const std::vector<Window>& around, const Step& now) const -> Result<Vector> {
        return times(t, y).and_then([&](const Vector& at) {
            const std::size_t values = p_.values_at.size();
            return try_transform(std::views::zip(std::views::iota(0UZ), at, around), [&](const auto& item) {
                       const auto& [k, when, w] = item;
                       return late(when, w, now, k >= values);
                   })
                .and_then([&](const std::vector<Vector>& all) {
                    Vector out(s_.dimension_, 0.0);
                    const std::span<const Vector> view{all};
                    return p_.rhs(t, y, {.values = view.first(values), .slopes = view.subspan(values)}, out).and_then([&] {
                        return finite(out) ? Result<Vector>{out} : make_error<Vector>(MathError::domain_error);
                    });
                });
        });
    }

    // Fixed-point iteration for the slopes at the Gauss points.
    auto collocate(Step& step) const -> Result<Outcome> {
        double last = std::numeric_limits<double>::infinity();
        return try_find_first(std::views::iota(0, 60), [&](int round) -> Result<std::optional<Outcome>> {
            const auto around = windows(step);
            if (!around) {
                return round == 0 ? make_error<Outcome>(around.error()) : failed(around.error(), step);
            }
            const auto slopes = try_transform(rule_.nodes, [&](double x) {
                const double t = step.from + 0.5 * step.width * (x + 1.0);
                return rhs(t, value_in(step, t), *around, step);
            });
            if (!slopes) {
                return failed(slopes.error(), step);
            }
            auto next = transformed(*slopes);
            double change = 0.0;
            for (const auto& [a, b] : std::views::zip(next, step.slope)) {
                for (const auto& [p, q, y] : std::views::zip(a, b, step.value)) {
                    const double weight = p_.slopes_at.empty() ? step.width : std::max(1.0, step.width);
                    change = std::max(change, weight * std::abs(p - q) / (o_.absolute + o_.relative * std::abs(y) + 1e-15 * weight * std::abs(p)));
                }
            }
            step.slope = std::move(next);
            if (change < 0.01) {
                return Outcome::solved;
            }
            if (round > 3 && change > 0.8 * last) {
                // At the level of rounding nothing better comes.
                return change < 0.1 ? Outcome::solved : Outcome::diverged;
            }
            last = change;
            return {};
        }).and_then([&](auto decided) -> Result<Outcome> {
            if (decided) {
                return *std::move(decided);
            }
            return Outcome::diverged;
        });
    }
    // An iterate far from the solution may leave the domain: a shorter step is tried, unless it is short already.
    auto failed(MathError why, const Step& step) const -> Result<Outcome> {
        return step.width > 1e-9 * (end_ - p_.start) ? Result<Outcome>{Outcome::diverged} : make_error<Outcome>(why);
    }

    // The two last Legendre coefficients of the slope measure what is left out.
    auto step_error(const Step& step) const -> double {
        double worst = 0.0;
        const double weight = p_.slopes_at.empty() ? step.width / static_cast<double>(2 * kStages) : std::max(1.0, step.width);
        const Vector y = value_in(step, step.from + step.width);
        for (const auto& [a, b, u, v] : std::views::zip(step.slope.at(kStages - 1), step.slope.at(kStages - 2), y, step.value)) {
            worst = std::max(worst, weight * (std::abs(a) + 0.05 * std::abs(b)) / (o_.absolute + o_.relative * std::max(std::abs(u), std::abs(v))));
        }
        return worst;
    }

    // The first time inside the step at which a delayed time passes a breaking point, and the order of the jump that this makes.
    auto first_crossing(const Step& step) const -> Result<std::optional<BreakingPoint>> {
        using Found = std::optional<BreakingPoint>;
        const auto at = [&](double t) { return times(t, value_in(step, t)); };
        // A point just met is found again a little later when the state that places it has moved by its error. A
        // jump of y'' over a distance of 1e-7 changes y by 1e-14 of it.
        const bool met = breaks_.back().time == step.from && breaks_.back().order >= 2;
        const double close = (met ? 1e-7 : 1e-11) * (1.0 + std::abs(step.from));
        const double stop = step.from + step.width;
        const auto around = windows(step);
        if (!around) {
            return Found{};
        }
        Found first;
        std::vector<double> places{step.from};
        for (int k = 1; k <= 16; ++k) {
            places.push_back(step.from + step.width * static_cast<double>(k) / 16.0);
        }
        const auto samples = try_transform(places, at);
        if (!samples) {
            return Found{};
        }
        for (const auto& [k, w] : std::views::enumerate(*around)) {
            const auto which = static_cast<std::size_t>(k);
            for (const auto& [bound, above] : {std::pair{w.lower, false}, std::pair{w.upper, true}}) {
                if (!bound || bound->order > kLastOrder) {
                    continue;
                }
                const auto outside = [&](double a) { return above ? a > bound->time : a < bound->time; };
                for (const auto& [here, there] : std::views::zip(std::views::iota(0UZ, places.size() - 1), std::views::iota(1UZ))) {
                    if (outside(samples->at(here).at(which)) == outside(samples->at(there).at(which))) {
                        continue;
                    }
                    double in = places.at(here);
                    double out = places.at(there);
                    const bool start_outside = outside(samples->at(here).at(which));
                    for (int round = 0; round < 60 && out - in > 1e-16 * std::abs(out); ++round) {
                        const double middle = 0.5 * (in + out);
                        const auto a = at(middle);
                        (a && outside(a->at(which)) == start_outside ? in : out) = middle;
                    }
                    if (out > step.from + close && out < stop - close && (!first || out < first->time)) {
                        first = BreakingPoint{out, bound->order + (which < p_.values_at.size() ? 1 : 0)};
                    }
                }
            }
        }
        // A neutral term hands the jump of y' on to y' again.
        return first;
    }

    const DelayProblem& p_;
    double end_;
    DelayOptions o_;
    const GaussRule& rule_;
    std::vector<Basis> basis_;
    std::vector<BreakingPoint> breaks_;
    DelaySolution s_;
};

auto constant_delay(double tau) -> DelayedTime {
    return [tau](double t, std::span<const double>) { return tau >= 0.0 && std::isfinite(tau) ? Result<double>{t - tau} : make_error<double>(MathError::domain_error); };
}

auto DelaySolution::final_time() const -> double { return steps_.empty() ? 0.0 : steps_.back().from + steps_.back().width; }

auto DelaySolution::at(double t) const -> Result<std::vector<double>> {
    if (steps_.empty() || !(t <= final_time())) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    return t < steps_.front().from ? history_(t) : value_in(*std::prev(std::ranges::upper_bound(steps_, t, {}, &Step::from)), t);
}

auto DelaySolution::slope(double t) const -> Result<std::vector<double>> {
    if (steps_.empty() || !(t <= final_time()) || (t < steps_.front().from && !history_slope_)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    return t < steps_.front().from ? history_slope_(t) : slope_in(*std::prev(std::ranges::upper_bound(steps_, t, {}, &Step::from)), t);
}

auto solve_delay_system(const DelayProblem& problem, double end, const DelayOptions& options) -> Result<DelaySolution> {
    const auto set = [](const auto& f) { return static_cast<bool>(f); };
    const bool proper = std::isfinite(problem.start) && std::isfinite(end) && end > problem.start && options.relative > 0.0 && options.absolute > 0.0 && options.max_step > 0.0;
    if (!proper || !problem.rhs || !problem.history || (!problem.slopes_at.empty() && !problem.history_slope) || !std::ranges::all_of(problem.values_at, set) || !std::ranges::all_of(problem.slopes_at, set)) {
        return make_error<DelaySolution>(MathError::domain_error);
    }
    DelayOptions loose = options;
    loose.relative *= 30.0;
    loose.absolute *= 30.0;
    return gauss_legendre(kStages).and_then([&](const GaussRule& rule) {
        return zip_results(DelaySolver(problem, end, options, rule).run(), DelaySolver(problem, end, loose, rule).run());
    }).and_then([&](auto parts) {
        auto& [solution, other] = parts;
        return try_fold(DelaySolver::ends(solution), 0.0, [&](double worst, double t) {
            const double when = std::min({t, solution.final_time(), other.final_time()});
            return zip_results(solution.at(when), other.at(when)).transform([&](const auto& pair) {
                return std::ranges::fold_left(std::views::zip(std::get<0>(pair), std::get<1>(pair)), worst, [](double w, const auto& v) { return std::max(w, std::abs(std::get<0>(v) - std::get<1>(v))); });
            });
        }).transform([&](double error) {
            DelaySolver::set_error(solution, error);
            return std::move(solution);
        });
    });
}

}  // namespace nimblecas
