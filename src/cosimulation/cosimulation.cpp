// The implementation of nimblecas.cosimulation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.cosimulation;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.simulation;

namespace nimblecas::sim {
namespace {

[[nodiscard]] auto failure(MathError code, std::string message) -> std::unexpected<ModelError> {
    return std::unexpected(ModelError{.code = code, .message = std::move(message)});
}

using ByUnit = std::vector<std::vector<double>>;  // values of each unit's inputs or outputs

// Where an input comes from: an output, or a constant.
struct Source {
    std::optional<std::pair<std::size_t, std::size_t>> output;
    double constant = 0.0;
};
struct Network {
    std::span<const CosimulationUnit> units;
    std::vector<std::vector<Source>> sources;  // by unit and input

    [[nodiscard]] auto inputs(const ByUnit& outputs) const -> ByUnit {
        ByUnit out;
        for (const std::vector<Source>& unit : sources) {
            std::vector<double>& row = out.emplace_back();
            for (const Source& s : unit) {
                row.push_back(s.output.transform([&](const auto& at) { return outputs[at.first][at.second]; }).value_or(s.constant));
            }
        }
        return out;
    }
};

[[nodiscard]] auto position(std::span<const std::string> names, std::string_view name) -> std::optional<std::size_t> {
    const auto found = std::ranges::find(names, name);
    return found == names.end() ? std::nullopt : std::optional{static_cast<std::size_t>(std::distance(names.begin(), found))};
}
// "unit.name" as the places of the unit and of the name in its list of inputs or outputs.
[[nodiscard]] auto located(std::span<const CosimulationUnit> units, std::string_view full, bool input) -> Checked<std::pair<std::size_t, std::size_t>> {
    const std::size_t dot = full.find('.');
    for (std::size_t u = 0; dot != std::string_view::npos && u < units.size(); ++u) {
        if (units[u].name == full.substr(0, dot)) {
            if (const auto k = position(input ? units[u].inputs : units[u].outputs, full.substr(dot + 1))) {
                return std::pair{u, *k};
            }
        }
    }
    return failure(MathError::domain_error, std::format("no {} {}", input ? "input" : "output", full));
}

[[nodiscard]] auto wired(std::span<const CosimulationUnit> units, std::span<const SignalLink> links, std::span<const std::pair<std::string, double>> fixed) -> Checked<Network> {
    Network out{.units = units, .sources = {}};
    std::vector<std::vector<int>> given;
    std::set<std::string> names;
    for (const CosimulationUnit& unit : units) {
        if (unit.name.empty() || unit.name.contains('.') || !names.insert(unit.name).second || !unit.advance) {
            return failure(MathError::domain_error, "a unit without a name of its own or without a function: " + unit.name);
        }
        out.sources.emplace_back(unit.inputs.size());
        given.emplace_back(unit.inputs.size(), 0);
    }
    const auto set = [&](std::string_view to, const Source& source) {
        return located(units, to, true).and_then([&](const auto& at) -> Checked<void> {
            if (++given[at.first][at.second] > 1) {
                return failure(MathError::domain_error, std::format("two sources for {}", to));
            }
            out.sources[at.first][at.second] = source;
            return {};
        });
    };
    return try_for_each(links, [&](const SignalLink& link) {
        return located(units, link.from, false).and_then([&](const auto& from) { return set(link.to, {.output = from}); });
    }).and_then([&] {
        return try_for_each(fixed, [&](const auto& item) -> Checked<void> {
            if (!std::isfinite(item.second)) {
                return failure(MathError::domain_error, "a value that is not finite for " + item.first);
            }
            return set(item.first, {.constant = item.second});
        });
    }).and_then([&]() -> Checked<Network> {
        for (std::size_t u = 0; u < units.size(); ++u) {
            if (const auto k = std::ranges::find(given[u], 0); k != given[u].end()) {
                return failure(MathError::domain_error, std::format("no source for {}.{}", units[u].name, units[u].inputs[static_cast<std::size_t>(std::distance(given[u].begin(), k))]));
            }
        }
        return std::move(out);
    });
}

// The situation at a communication point.
struct Point {
    double time = 0.0;
    std::vector<std::any> states;
    ByUnit outputs;
    std::deque<std::pair<double, ByUnit>> past;  // inputs at the last points, the newest first
};

// The polynomial through the points (t, v), in t - origin: Newton's form multiplied out.
[[nodiscard]] auto polynomial(std::vector<std::pair<double, double>> points, double origin) -> std::vector<double> {
    const std::size_t n = points.size();
    for (std::size_t level = 1; level < n; ++level) {
        for (std::size_t i = n; i-- > level;) {
            const std::size_t before = i - 1;
            const std::size_t start = i - level;
            points[i].second = (points[i].second - points[before].second) / (points[i].first - points[start].first);
        }
    }
    std::vector<double> out;
    for (const auto& [t, divided] : points | std::views::reverse) {  // out = out (s - (t - origin)) + divided
        const double shift = origin - t;
        double carried = 0.0;
        for (double& c : out) {
            const double old = c;
            c = c * shift + carried;
            carried = old;
        }
        out.push_back(carried);
        out.front() += divided;
    }
    return out;
}

class Master {
public:
    Master(Network network, double end, const CosimulationOptions& options) : net_(std::move(network)), end_(end), options_(options) {}

    [[nodiscard]] auto first() -> Checked<Point> {
        Point p;
        std::ranges::transform(net_.units, std::back_inserter(p.states), &CosimulationUnit::start);
        ByUnit zero;
        std::ranges::transform(net_.units, std::back_inserter(zero), [](const CosimulationUnit& u) { return std::vector<double>(u.inputs.size(), 0.0); });
        for (std::size_t u = 0; u < zero.size(); ++u) {
            std::ranges::transform(net_.sources[u], zero[u].begin(), &Source::constant);
        }
        return closed(zero, [&](const ByUnit& inputs) { return pass(p, 0.0, [&](std::size_t u, const ByUnit&) { return constants(inputs[u]); }); });
    }

    [[nodiscard]] auto step(const Point& from, double h) -> Checked<Point> {
        // A step that would leave next to nothing goes to the end.
        const double to = end_ - from.time <= h * (1.0 + 1e-9) ? end_ : from.time + h;
        const auto extrapolated = [&](std::size_t u, const ByUnit&) { return inputs_of(from, u, {}, to); };
        if (options_.coupling == Coupling::jacobi) {
            return pass(from, to, extrapolated).and_then([&](Point p) { return refreshed(std::move(p)); });
        }
        const auto in_turn = [&](std::size_t u, const ByUnit& outputs) {
            // The inputs from units that are done are interpolated, the others extrapolated.
            const ByUnit now = net_.inputs(outputs);
            auto ends = inputs_of(from, u, {}, to);
            const auto known = inputs_of(from, u, now[u], to);
            for (std::size_t k = 0; k < ends.size(); ++k) {
                if (net_.sources[u][k].output.transform([u](const auto& at) { return at.first < u; }).value_or(false)) {
                    ends[k] = known[k];
                }
            }
            return ends;
        };
        const auto once = pass(from, to, in_turn);
        if (options_.coupling == Coupling::gauss_seidel) {
            return once.and_then([&](Point p) { return refreshed(std::move(p)); });
        }
        return once.and_then([&](const Point& guess) {
            return closed(net_.inputs(guess.outputs), [&](const ByUnit& inputs) {
                return pass(from, to, [&](std::size_t u, const ByUnit&) { return inputs_of(from, u, inputs[u], to); });
            });
        });
    }

    // The first `degree` steps. Alone, the first would have constant inputs, the second lines, and their errors
    // would be the largest of the whole run. So they are done again, together, with the polynomials through
    // all points of the time before, which gains one order each time.
    [[nodiscard]] auto opening(const Point& start) -> Checked<std::vector<Point>> {
        std::vector<Point> at{start};
        const auto turns = std::views::iota(std::size_t{0}, options_.degree);
        const auto one_more = [&](std::size_t) {
            const Point from = at.back();
            return from.time < end_ ? step(from, options_.step).transform([&](Point p) { at.push_back(std::move(p)); }) : Checked<void>{};
        };
        const auto again = [&](std::size_t) {
            std::vector<Point> next{start};
            return try_for_each(std::views::iota(std::size_t{1}, at.size()), [&](std::size_t j) {
                const Point from = next.back();
                std::vector<std::pair<double, ByUnit>> nodes{newest(at[j])};
                for (std::size_t i = 0; i < at.size(); ++i) {
                    if (i != j) {
                        nodes.push_back(newest(at[i]));
                    }
                }
                const auto with = [&](const ByUnit& ends) {
                    nodes.front().second = ends;
                    return pass(from, at[j].time, [&](std::size_t u, const ByUnit&) { return through(nodes, u, from.time); });
                };
                const ByUnit guess = nodes.front().second;
                const auto done = options_.coupling == Coupling::iterated ? closed(guess, with) : with(guess).and_then([&](Point p) { return refreshed(std::move(p)); });
                return done.transform([&](const Point& p) { next.push_back(p); });
            }).transform([&] { at = std::move(next); });
        };
        return try_for_each(turns, one_more).and_then([&] { return try_for_each(turns, again); }).and_then([&] { return again(0); }).transform([&] { return std::move(at); });
    }

    // How far the inputs of the step from `from` to `whole` are from the outputs that two half steps find,
    // over 1 + |value|. What the units do with that error shows in their outputs only later.
    [[nodiscard]] auto mismatch(const Point& from, const Point& whole, const Point& half, const Point& halves) const -> double {
        double out = 0.0;
        for (std::size_t u = 0; u < net_.units.size(); ++u) {
            const auto ends = options_.coupling == Coupling::iterated ? std::span<const double>{whole.past.front().second[u]} : std::span<const double>{};
            const Polynomials used = inputs_of(from, u, ends, whole.time);
            for (std::size_t k = 0; k < used.size(); ++k) {
                for (const Point& at : {std::cref(half), std::cref(halves)}) {
                    const double s = at.time - from.time;
                    const double have = std::accumulate(used[k].rbegin(), used[k].rend(), 0.0, [s](double sum, double c) { return sum * s + c; });
                    const double want = at.past.front().second[u][k];
                    out = std::max(out, std::abs(have - want) / (1.0 + std::abs(want)));
                }
            }
        }
        return out;
    }
    // The error of these inputs goes with this power of the step.
    [[nodiscard]] auto order(const Point& from) const -> double {
        const std::size_t extra = options_.coupling == Coupling::iterated ? 1 : 0;
        return static_cast<double>(std::min(from.past.size() + extra, options_.degree + 1));
    }

    [[nodiscard]] auto iterations() const -> std::size_t { return iterations_; }

private:
    using Polynomials = std::vector<std::vector<double>>;

    [[nodiscard]] static auto constants(const std::vector<double>& values) -> Polynomials {
        Polynomials out;
        std::ranges::transform(values, std::back_inserter(out), [](double v) { return std::vector{v}; });
        return out;
    }

    [[nodiscard]] static auto newest(const Point& p) -> std::pair<double, ByUnit> { return p.past.front(); }

    // The inputs of unit u in t - origin, through these points.
    [[nodiscard]] static auto through(const auto& nodes, std::size_t u, double origin) -> Polynomials {
        Polynomials out;
        for (std::size_t k = 0; k < nodes.front().second[u].size(); ++k) {
            std::vector<std::pair<double, double>> points;
            for (const auto& [time, inputs] : nodes) {
                points.emplace_back(time, inputs[u][k]);
            }
            out.push_back(polynomial(std::move(points), origin));
        }
        return out;
    }
    // The inputs of unit u from a point on, through the points before it and, when given, the values at `to`.
    [[nodiscard]] auto inputs_of(const Point& from, std::size_t u, std::span<const double> at_end, double to) const -> Polynomials {
        const std::size_t before = options_.degree + (at_end.empty() ? 1 : 0);
        Polynomials out;
        for (std::size_t k = 0; k < net_.sources[u].size(); ++k) {
            std::vector<std::pair<double, double>> points;
            if (!at_end.empty()) {
                points.emplace_back(to, at_end[k]);
            }
            for (const auto& [time, inputs] : from.past | std::views::take(before)) {
                points.emplace_back(time, inputs[u][k]);
            }
            out.push_back(polynomial(std::move(points), from.time));
        }
        return out;
    }

    // Every unit from the point to the time `to`, each with the inputs that `given` makes of the outputs so far.
    [[nodiscard]] auto pass(const Point& from, double to, const auto& given) const -> Checked<Point> {
        Point out{.time = to, .states = {}, .outputs = from.outputs, .past = from.past};
        out.outputs.resize(net_.units.size());
        for (std::size_t u = 0; u < net_.units.size(); ++u) {
            out.outputs[u].resize(net_.units[u].outputs.size(), 0.0);
        }
        return try_for_each(std::views::iota(std::size_t{0}, net_.units.size()), [&](std::size_t u) {
            const CosimulationUnit& unit = net_.units[u];
            const Polynomials inputs = given(u, out.outputs);
            return unit.advance(from.states[u], from.time, to, inputs).and_then([&](UnitStep s) -> Checked<void> {
                if (s.outputs.size() != unit.outputs.size() || !std::ranges::all_of(s.outputs, [](double v) { return std::isfinite(v); })) {
                    return failure(MathError::undefined_value, std::format("{} at {} has not one finite value for each output", unit.name, to));
                }
                out.states.push_back(std::move(s.state));
                out.outputs[u] = std::move(s.outputs);
                return {};
            });
        }).transform([&] { return remembered(std::move(out)); });
    }
    [[nodiscard]] auto remembered(Point p) const -> Point {
        if (!p.past.empty() && p.past.front().first == p.time) {
            p.past.pop_front();
        }
        p.past.emplace_front(p.time, net_.inputs(p.outputs));
        while (p.past.size() > options_.degree + 1) {
            p.past.pop_back();
        }
        return p;
    }
    // The outputs once more with the inputs that belong to them, unit by unit.
    [[nodiscard]] auto refreshed(Point p) const -> Checked<Point> {
        return pass(p, p.time, [&](std::size_t u, const ByUnit& outputs) { return constants(net_.inputs(outputs)[u]); });
    }

    // The point whose inputs are the outputs it has: a zero of r(x) = x - (inputs from the outputs for x), by
    // Broyden's method from the matrix 1, whose first step is the plain repetition.
    [[nodiscard]] auto closed(ByUnit guess, const auto& point_for) -> Checked<Point> {
        std::vector<std::vector<double>> steps;    // of x, and what they did to r, as the factors of the inverse
        std::vector<std::vector<double>> changes;
        std::vector<double> x;
        for (const auto& row : guess) {
            x.append_range(row);
        }
        const auto shaped = [&](const std::vector<double>& flat) {
            ByUnit out = guess;
            auto from = flat.begin();
            for (auto& row : out) {
                for (double& v : row) {
                    v = *from++;
                }
            }
            return out;
        };
        const auto times = [&](std::vector<double> v) {  // (the approximate inverse) v
            for (std::size_t k = 0; k < steps.size(); ++k) {
                const double factor = std::inner_product(steps[k].begin(), steps[k].end(), v.begin(), 0.0);
                std::ranges::transform(v, changes[k], v.begin(), [factor](double a, double b) { return a + factor * b; });
            }
            return v;
        };
        std::vector<double> before;  // r at the last x, and the step taken from there
        std::vector<double> step;
        Checked<Point> best = failure(MathError::not_converged, "the loop of the units does not close");
        for (std::size_t it = 0; it <= options_.max_iterations; ++it) {
            auto now = point_for(shaped(x));
            if (!now) {
                return now;
            }
            ++iterations_;
            std::vector<double> r;
            bool small = true;
            now = std::move(now).transform([&](Point p) {
                std::size_t k = 0;
                for (const auto& row : net_.inputs(p.outputs)) {
                    for (const double v : row) {
                        r.push_back(x[k++] - v);
                        small = small && std::abs(r.back()) <= options_.iteration_tolerance * (1.0 + std::abs(v));
                    }
                }
                return p;
            });
            if (small) {
                return now;
            }
            if (!before.empty()) {
                // The good update of the inverse h: h += (s - h y) (s' h) / (s' h y).
                std::vector<double> y(r.size());
                std::ranges::transform(r, before, y.begin(), std::minus{});
                const std::vector<double> hy = times(y);
                const double scale = std::inner_product(step.begin(), step.end(), hy.begin(), 0.0);
                if (std::abs(scale) > 1e-14 * std::inner_product(step.begin(), step.end(), step.begin(), 0.0)) {
                    std::vector<double> change(r.size());
                    std::ranges::transform(step, hy, change.begin(), [scale](double s, double h) { return (s - h) / scale; });
                    // times() applies 1 + change step' after the earlier factors: (1 + c s') h v = h v + c s' (h v).
                    steps.push_back(step);
                    changes.push_back(std::move(change));
                }
            }
            step = times(r);
            std::ranges::for_each(step, [](double& v) { v = -v; });
            std::ranges::transform(x, step, x.begin(), std::plus{});
            before = std::move(r);
        }
        return best;
    }

    Network net_;
    double end_;
    CosimulationOptions options_;
    std::size_t iterations_ = 0;
};

// Whether the options make sense; the message says which does not.
[[nodiscard]] auto checked(double end, const CosimulationOptions& o) -> Checked<void> {
    if (!(end > 0.0) || !std::isfinite(end)) {
        return failure(MathError::domain_error, "bad end time");
    }
    if (!(o.step > 0.0) || !(end / o.step <= 1e7) || o.degree > 3 || !(o.tolerance >= 0.0) || !(o.iteration_tolerance > 0.0) || o.max_iterations == 0) {
        return failure(MathError::domain_error, "bad options");
    }
    return {};
}

}  // namespace

auto model_unit(std::string name, const Model& model, std::span<const std::string> inputs, std::span<const std::string> outputs, double horizon,
                const SimulationOptions& options) -> Checked<CosimulationUnit> {
    return SteppedSimulation::start(model, inputs, horizon, options).and_then([&](const SteppedSimulation& start) {
        const std::vector<std::string> names(outputs.begin(), outputs.end());
        const auto read = [names](const SteppedSimulation& at) {
            return try_transform(names, [&](const std::string& output) { return at.value(output); });
        };
        return read(start)
            .transform_error([](MathError e) { return ModelError{.code = e, .message = "an output that the model does not have"}; })
            .transform([&](const std::vector<double>&) {
                return CosimulationUnit{.name = std::move(name), .inputs = {inputs.begin(), inputs.end()}, .outputs = names, .start = start,
                                        .advance = [read](const std::any& state, double, double to, std::span<const std::vector<double>> u) -> Checked<UnitStep> {
                                            if (state.type() != typeid(SteppedSimulation)) {
                                                return failure(MathError::domain_error, "the state of another unit");
                                            }
                                            return std::any_cast<const SteppedSimulation&>(state).advanced(to, u).and_then([&](const SteppedSimulation& next) {
                                                return read(next)
                                                    .transform([&](std::vector<double> values) { return UnitStep{.state = next, .outputs = std::move(values)}; })
                                                    .transform_error([](MathError e) { return ModelError{.code = e, .message = "an output without a value"}; });
                                            });
                                        }};
            });
    });
}

auto cosimulate(std::span<const CosimulationUnit> units, std::span<const SignalLink> links, std::span<const std::pair<std::string, double>> fixed, double end,
                const CosimulationOptions& options) -> Checked<CosimulationResult> {
    CosimulationResult out;
    for (const CosimulationUnit& unit : units) {
        std::ranges::transform(unit.outputs, std::back_inserter(out.names), [&](const std::string& name) { return unit.name + "." + name; });
    }
    const auto record = [&](const Point& p) {
        out.times.push_back(p.time);
        out.values.push_back(p.outputs | std::views::join | std::ranges::to<std::vector<double>>());
    };
    return checked(end, options)
        .and_then([&] { return wired(units, links, fixed); })
        .and_then([&](Network network) -> Checked<CosimulationResult> {
            Master master(std::move(network), end, options);
            double h = std::min(options.step, end);
            // One step, or none when the error is too large; h is set for the next one.
            const auto attempt = [&](const Point& from) -> Checked<Point> {
                if (options.tolerance == 0.0) {
                    return master.step(from, h);
                }
                const double now = std::min(h, end - from.time);
                return zip_results(master.step(from, now), master.step(from, 0.5 * now)).and_then(unpacked([&](const Point& whole, const Point& half) {
                    return master.step(half, whole.time - half.time).and_then([&](Point halves) -> Checked<Point> {
                        const double order = master.order(from);
                        const double off = master.mismatch(from, whole, half, halves);
                        const double error = off / options.tolerance / std::exp2(order);
                        const double factor = error > 0.0 ? 0.9 * std::pow(error, -1.0 / order) : 4.0;
                        h = std::min(options.step, now * std::clamp(factor, 0.1, 4.0));
                        if (error <= 1.0) {
                            return halves;
                        }
                        if (off * now <= 0.1 * options.tolerance * options.step) {
                            // A jump: no step makes the inputs follow it, but this one is so short that
                            // it does no harm. The values before it say nothing about those after it.
                            halves.past.resize(1);
                            h = now;
                            return halves;
                        }
                        ++out.rejected;
                        if (h < 1e-12 * end) {
                            return failure(MathError::not_converged, std::format("the step of the coupling vanishes at {}", from.time));
                        }
                        return from;
                    });
                }));
            };
            auto at = master.first().and_then([&](const Point& p) { return options.tolerance == 0.0 ? master.opening(p) : Checked<std::vector<Point>>{std::vector{p}}; }).transform([&](const std::vector<Point>& points) {
                std::ranges::for_each(points, record);
                return points.back();
            });
            while (at.transform([&](const Point& p) { return p.time < end; }).value_or(false)) {
                at = std::move(at).and_then([&](const Point& from) {
                    return attempt(from).transform([&](Point next) {
                        if (next.time > from.time) {
                            record(next);
                        }
                        return next;
                    });
                });
            }
            return std::move(at).transform([&](const Point&) {
                out.iterations = master.iterations();
                return std::move(out);
            });
        });
}

auto series(const CosimulationResult& result, std::string_view name) -> Result<std::vector<double>> {
    return position(result.names, name).transform([&](std::size_t k) {
        std::vector<double> out;
        std::ranges::transform(result.values, std::back_inserter(out), [k](const std::vector<double>& row) { return row[k]; });
        return Result<std::vector<double>>{std::move(out)};
    }).value_or(make_error<std::vector<double>>(MathError::domain_error));
}

}  // namespace nimblecas::sim
