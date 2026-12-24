// The implementation of nimblecas.hybrid_automata.
// @author Olumuyiwa Oluwasanmi

module nimblecas.hybrid_automata;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.odesolve;
import nimblecas.simulation;
import nimblecas.tape;

namespace nimblecas::sim {
namespace {

[[nodiscard]] auto failure(MathError code, std::string message) -> std::unexpected<ModelError> {
    return std::unexpected(ModelError{.code = code, .message = std::move(message)});
}
[[nodiscard]] auto about(std::string message) {
    return [message = std::move(message)](MathError code) { return ModelError{.code = code, .message = message}; };
}

using Named = std::vector<std::pair<std::string, Expr>>;

// The place of a name among the first members of pairs, or of a mode.
[[nodiscard]] auto place(const std::vector<std::pair<std::string, double>>& list, std::string_view name) -> std::optional<std::size_t> {
    const auto found = std::ranges::find(list, name, [](const auto& item) -> std::string_view { return item.first; });
    return found == list.end() ? std::nullopt : std::optional{static_cast<std::size_t>(std::distance(list.begin(), found))};
}
[[nodiscard]] auto place(const std::vector<ContinuousMode>& modes, std::string_view name) -> std::optional<std::size_t> {
    const auto found = std::ranges::find(modes, name, &ContinuousMode::name);
    return found == modes.end() ? std::nullopt : std::optional{static_cast<std::size_t>(std::distance(modes.begin(), found))};
}

// All that expressions can use, in the order of the slots of a program: time, variables, parameters, inputs.
[[nodiscard]] auto known_names(const HybridAutomaton& a) -> std::vector<std::string> {
    std::vector<std::string> out{"time"};
    std::ranges::transform(a.variables, std::back_inserter(out), [](const auto& v) { return v.first; });
    std::ranges::transform(a.parameters, std::back_inserter(out), [](const auto& v) { return v.first; });
    out.append_range(a.inputs);
    return out;
}

[[nodiscard]] auto compiled(const HybridAutomaton& a, std::span<const Expr> list, const std::string& what) -> Checked<tape::Tape> {
    return tape::Tape::compile(list, known_names(a)).transform_error(about(what + " uses something unknown"));
}

// --- Runs ------------------------------------------------------------------------------------------

struct Outgoing {
    std::size_t index;  // in the list of the automaton
    std::size_t to;
    tape::Tape guards;
    tape::Tape resets;
    std::vector<std::size_t> targets;
};
struct CompiledMode {
    std::string name;
    tape::Tape rates;       // of the variables that have one
    std::vector<std::size_t> moving;
    tape::Tape invariants;
    std::vector<Outgoing> outgoing;
};

[[nodiscard]] auto compiled_modes(const HybridAutomaton& a) -> Checked<std::vector<CompiledMode>> {
    const auto assignments = [&](const Named& list, const std::string& what) {
        std::vector<Expr> values;
        std::vector<std::size_t> targets;
        for (const auto& [name, value] : list) {
            values.push_back(value);
            targets.push_back(place(a.variables, name).value_or(0));  // validate has seen the names
        }
        return compiled(a, values, what).transform([&](tape::Tape t) { return std::pair{std::move(t), targets}; });
    };
    return try_transform(a.modes, [&](const ContinuousMode& mode) {
        const std::string where = "mode " + mode.name;
        return zip_results(assignments(mode.rates, where), compiled(a, mode.invariants, where)).and_then(unpacked([&](auto rates, tape::Tape invariants) {
            CompiledMode out{.name = mode.name, .rates = std::move(rates.first), .moving = std::move(rates.second), .invariants = std::move(invariants), .outgoing = {}};
            return try_for_each(std::views::iota(std::size_t{0}, a.transitions.size()), [&](std::size_t k) -> Checked<void> {
                const ModeTransition& t = a.transitions[k];
                if (t.from != mode.name) {
                    return {};
                }
                const std::string what = std::format("the transition from {} to {}", t.from, t.to);
                return zip_results(compiled(a, t.guards, what), assignments(t.resets, what)).transform(unpacked([&](tape::Tape guards, auto resets) {
                    out.outgoing.push_back({.index = k, .to = place(a.modes, t.to).value_or(0), .guards = std::move(guards), .resets = std::move(resets.first), .targets = std::move(resets.second)});
                }));
            }).transform([&] { return std::move(out); });
        }));
    });
}

// Values over [from, to] at the points of DensePiece, halved until a polynomial follows them.
[[nodiscard]] auto interpolated(const DensePiece& piece, std::size_t k, double t) -> double {
    const double x = (2.0 * t - piece.from - piece.to) / (piece.to - piece.from);
    double above = 0.0;
    double below = 0.0;
    for (std::size_t i = 0; i < piece.values.size(); ++i) {
        const double angle = std::numbers::pi * (2.0 * static_cast<double>(i) + 1.0) / 18.0;
        const double gap = x - std::cos(angle);
        if (gap == 0.0) {
            return piece.values[i][k];
        }
        const double weight = (i % 2 == 0 ? 1.0 : -1.0) * std::sin(angle) / gap;
        above += weight * piece.values[i][k];
        below += weight;
    }
    return above / below;
}

class Runner {
public:
    Runner(const HybridAutomaton& a, std::vector<CompiledMode> modes, double end, const HybridOptions& options)
        : automaton_(a), modes_(std::move(modes)), end_(end), options_(options), mode_(place(a.modes, a.initial).value_or(0)) {
        slots_.push_back(0.0);
        std::ranges::transform(a.variables, std::back_inserter(slots_), [](const auto& v) { return v.second; });
        std::ranges::transform(a.parameters, std::back_inserter(slots_), [](const auto& v) { return v.second; });
        std::ranges::transform(a.variables, std::back_inserter(out_.variables), [](const auto& v) { return v.first; });
        enter();
    }

    [[nodiscard]] auto go() -> Checked<HybridRun> {
        Checked<bool> more = true;
        while (more.value_or(false)) {
            more = ready({}).and_then([&](std::optional<std::size_t> first) { return first ? take(*first) : flow(); });
        }
        return std::move(more).transform([&](bool) { return std::move(out_); });
    }

private:
    [[nodiscard]] auto dimension() const -> std::size_t { return automaton_.variables.size(); }
    [[nodiscard]] auto state() const -> std::span<const double> { return std::span{slots_}.subspan(1, dimension()); }
    auto put(double t, std::span<const double> x) -> void {
        slots_.front() = t;
        std::ranges::copy(x, std::next(slots_.begin()));
    }
    auto enter() -> void {
        out_.intervals.push_back({.mode = modes_[mode_].name, .from = slots_.front(), .to = slots_.front(), .pieces = {}, .start = {state().begin(), state().end()}});
    }

    [[nodiscard]] auto run(const tape::Tape& t) -> Result<std::vector<double>> {
        std::vector<double> out(t.output_count());
        return t.run(slots_, work_, out).transform([&] { return out; });
    }
    // The least of the values, infinite for none.
    [[nodiscard]] auto least(const tape::Tape& t) -> Result<double> {
        return run(t).transform([](const std::vector<double>& v) { return v.empty() ? std::numeric_limits<double>::infinity() : std::ranges::min(v); });
    }

    // The first transition that can be taken here. One whose guard the solver has just found at zero counts,
    // though rounding may leave it a little below.
    [[nodiscard]] auto ready(const std::set<std::size_t>& found) -> Checked<std::optional<std::size_t>> {
        const std::vector<Outgoing>& list = modes_[mode_].outgoing;
        return try_find_first(std::views::iota(std::size_t{0}, list.size()), [&](std::size_t k) {
            return least(list[k].guards)
                .transform_error(about("a guard without a value in mode " + modes_[mode_].name))
                .transform([&](double g) { return g >= (found.contains(k) ? -slack : 0.0) ? std::optional{k} : std::nullopt; });
        });
    }

    [[nodiscard]] auto take(std::size_t k) -> Checked<bool> {
        const Outgoing& t = modes_[mode_].outgoing[k];
        const double now = slots_.front();
        at_once_ = out_.taken.empty() || out_.intervals.back().from < now ? 1 : at_once_ + 1;
        if (out_.taken.size() >= options_.max_transitions || at_once_ > 1000) {
            return failure(MathError::not_converged, std::format("transitions pile up at t = {} in mode {}", now, modes_[mode_].name));
        }
        return run(t.resets).transform_error(about("a reset without a value from mode " + modes_[mode_].name)).transform([&](const std::vector<double>& values) {
            for (std::size_t i = 0; i < values.size(); ++i) {
                const std::size_t slot = t.targets[i] + 1;
                slots_[slot] = values[i];
            }
            out_.taken.push_back(t.index);
            mode_ = t.to;
            enter();
            return true;
        });
    }

    // Time passes until a guard or an invariant changes, or to the end; false there.
    [[nodiscard]] auto flow() -> Checked<bool> {
        const CompiledMode& mode = modes_[mode_];
        const double from = slots_.front();
        if (from >= end_) {
            return false;
        }
        const auto here = [&](const tape::Tape& t) {
            return [this, &t](double time, std::span<const double> x) {
                put(time, x);
                return least(t);
            };
        };
        OdeOptions options;
        options.relative = options_.relative;
        options.absolute = options_.absolute;
        options.max_steps = 1'000'000;
        for (const Outgoing& t : mode.outgoing) {
            options.events.push_back({.g = here(t.guards), .direction = 1, .terminal = true});
        }
        if (mode.invariants.output_count() > 0) {
            options.events.push_back({.g = here(mode.invariants), .direction = -1, .terminal = true});
        }
        const OdeRhs rhs = [&](double time, std::span<const double> x, std::span<double> rate) -> Result<void> {
            put(time, x);
            std::ranges::fill(rate, 0.0);
            // Where a rate has no value the solver tries a shorter step.
            const auto values = run(mode.rates);
            for (std::size_t i = 0; i < mode.moving.size(); ++i) {
                rate[mode.moving[i]] = values.transform([i](const std::vector<double>& v) { return v[i]; }).value_or(std::numeric_limits<double>::quiet_NaN());
            }
            return {};
        };
        const std::vector<double> begin(state().begin(), state().end());
        return holds(mode, 0.0).and_then([&] {
            return solve_ivp(rhs, from, begin, end_, options).transform_error(about(std::format("the integration failed in mode {} after t = {}", mode.name, from)));
        }).and_then([&](const OdeSolution& solved) {
            return keep(solved, from, solved.final_time()).and_then([&]() -> Checked<bool> {
                put(solved.final_time(), solved.final_state());
                out_.intervals.back().to = solved.final_time();
                if (solved.stop_reason() == OdeStop::end_reached) {
                    slots_.front() = end_;
                    out_.intervals.back().to = end_;
                }
                std::set<std::size_t> found;
                std::ranges::transform(solved.events(), std::inserter(found, found.end()), &OdeEventRecord::event);
                return ready(found).and_then([&](std::optional<std::size_t> next) -> Checked<bool> {
                    if (next) {
                        return take(*next);
                    }
                    // The bound of an invariant can be met by rounding where a guard has its zero too.
                    return found.contains(mode.outgoing.size()) ? stuck(mode) : Checked<bool>{slots_.front() < end_};
                });
            });
        });
    }
    [[nodiscard]] auto stuck(const CompiledMode& mode) -> Checked<bool> {
        const std::vector<Outgoing>& list = mode.outgoing;
        for (std::size_t k = 0; k < list.size(); ++k) {
            if (least(list[k].guards).transform([](double g) { return g >= -slack; }).value_or(false)) {
                return take(k);
            }
        }
        return failure(MathError::domain_error, std::format("the invariant of mode {} ends at t = {} and no transition can be taken", mode.name, slots_.front()));
    }
    [[nodiscard]] auto holds(const CompiledMode& mode, double from) -> Checked<void> {
        return least(mode.invariants).transform_error(about("an invariant without a value in mode " + mode.name)).and_then([&](double v) -> Checked<void> {
            if (v < from - slack) {
                return failure(MathError::domain_error, std::format("mode {} is entered at t = {} where its invariant does not hold", mode.name, slots_.front()));
            }
            return {};
        });
    }

    [[nodiscard]] auto keep(const OdeSolution& solved, double from, double to, int depth = 0) -> Checked<void> {
        if (!(to > from)) {
            return {};
        }
        DensePiece piece{.from = from, .to = to, .values = {}};
        const auto at = [&](double x) { return solved.at(std::clamp(0.5 * (from + to) + 0.5 * (to - from) * x, from, to)); };
        double worst = 0.0;
        std::size_t node = 0;
        return try_for_each(piece.values, [&](std::vector<double>& values) {
            return at(std::cos(std::numbers::pi * (2.0 * static_cast<double>(node++) + 1.0) / 18.0)).transform(assign_to(values));
        }).and_then([&] {
            return try_for_each(std::array{-0.9, -0.5, 0.1, 0.7, 0.95}, [&](double x) {
                return at(x).transform([&](const std::vector<double>& exact) {
                    for (std::size_t k = 0; k < exact.size(); ++k) {
                        const double miss = std::abs(interpolated(piece, k, 0.5 * (from + to) + 0.5 * (to - from) * x) - exact[k]);
                        worst = std::max(worst, miss / (10.0 * (options_.relative * std::abs(exact[k]) + options_.absolute)));
                    }
                });
            });
        }).transform_error(about("no dense output")).and_then([&]() -> Checked<void> {
            if (worst <= 1.0 || depth >= 30) {
                out_.intervals.back().pieces.push_back(std::move(piece));
                return {};
            }
            const double middle = std::midpoint(from, to);
            return keep(solved, from, middle, depth + 1).and_then([&] { return keep(solved, middle, to, depth + 1); });
        });
    }

    static constexpr double slack = 1e-9;
    const HybridAutomaton& automaton_;
    std::vector<CompiledMode> modes_;
    double end_;
    HybridOptions options_;
    std::size_t mode_;
    std::vector<double> slots_;
    std::vector<double> work_;
    std::size_t at_once_ = 0;
    HybridRun out_;
};

// The interval that holds `time`: the last one that begins there or before, or the first that ends there or later.
[[nodiscard]] auto interval_at(const HybridRun& run, double time, bool before) -> Result<std::size_t> {
    const auto& list = run.intervals;
    if (list.empty() || !(time >= list.front().from) || !(time <= list.back().to)) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    const auto found = before ? std::ranges::lower_bound(list, time, {}, &ModeInterval::to) : std::prev(std::ranges::upper_bound(list, time, {}, &ModeInterval::from));
    return static_cast<std::size_t>(std::distance(list.begin(), found));
}

[[nodiscard]] auto minus(const Expr& a) -> Expr { return Expr::product({Expr::integer(-1), a}); }

}  // namespace

auto validate(const HybridAutomaton& a) -> Checked<void> {
    std::set<std::string> names{"time"};
    const auto fresh = [&](const std::string& name) -> Checked<void> {
        if (name.empty() || name.contains('.') || name.contains('\'') || !names.insert(name).second) {
            return failure(MathError::domain_error, "a name that is empty, not allowed or used twice: " + name);
        }
        return {};
    };
    const auto numbers = [&](const std::vector<std::pair<std::string, double>>& list) {
        return try_for_each(list, [&](const auto& item) {
            return fresh(item.first).and_then([&]() -> Checked<void> {
                return std::isfinite(item.second) ? Checked<void>{} : Checked<void>{failure(MathError::domain_error, "a value that is not finite: " + item.first)};
            });
        });
    };
    std::set<std::string> modes;
    const auto targets = [&](const Named& list, const std::string& what) {
        std::set<std::string> seen;
        return try_for_each(list, [&, seen](const auto& item) mutable -> Checked<void> {
            if (!place(a.variables, item.first) || !seen.insert(item.first).second) {
                return failure(MathError::domain_error, std::format("{} assigns {}, which is no variable or assigned twice", what, item.first));
            }
            return {};
        });
    };
    return numbers(a.variables)
        .and_then([&] { return numbers(a.parameters); })
        .and_then([&] { return try_for_each(a.inputs, fresh); })
        .and_then([&] {
            return try_for_each(a.modes, [&](const ContinuousMode& m) -> Checked<void> {
                if (!modes.insert(m.name).second) {
                    return failure(MathError::domain_error, "two modes named " + m.name);
                }
                return targets(m.rates, "mode " + m.name);
            });
        })
        .and_then([&]() -> Checked<void> {
            if (a.variables.empty() || !modes.contains(a.initial)) {
                return failure(MathError::domain_error, "no variables, or no first mode: " + a.initial);
            }
            return try_for_each(a.transitions, [&](const ModeTransition& t) -> Checked<void> {
                if (!modes.contains(t.from) || !modes.contains(t.to)) {
                    return failure(MathError::domain_error, std::format("a transition from {} to {}: no such mode", t.from, t.to));
                }
                return targets(t.resets, std::format("the transition from {} to {}", t.from, t.to));
            });
        })
        .and_then([&] { return compiled_modes(a).transform([](const auto&) {}); });
}

auto run_automaton(const HybridAutomaton& automaton, double end, const HybridOptions& options) -> Checked<HybridRun> {
    if (!(end > 0.0) || !std::isfinite(end) || !(options.relative > 0.0) || !(options.absolute > 0.0) || !automaton.inputs.empty()) {
        return failure(MathError::domain_error, automaton.inputs.empty() ? "bad end time or options" : "an automaton with inputs cannot run alone");
    }
    return validate(automaton).and_then([&] { return compiled_modes(automaton); }).and_then([&](std::vector<CompiledMode> modes) {
        return Runner(automaton, std::move(modes), end, options).go();
    });
}

auto values_at(const HybridRun& run, double time, bool before) -> Result<std::vector<double>> {
    return interval_at(run, time, before).transform([&](std::size_t k) {
        const ModeInterval& in = run.intervals[k];
        if (in.pieces.empty()) {
            return in.start;
        }
        auto piece = std::ranges::lower_bound(in.pieces, time, {}, &DensePiece::to);
        if (piece == in.pieces.end()) {
            --piece;
        }
        std::vector<double> out;
        for (std::size_t i = 0; i < in.start.size(); ++i) {
            out.push_back(time == in.from ? in.start[i] : interpolated(*piece, i, time));
        }
        return out;
    });
}

auto mode_at(const HybridRun& run, double time, bool before) -> Result<std::string> {
    return interval_at(run, time, before).transform([&](std::size_t k) { return run.intervals[k].mode; });
}

auto compose(const HybridAutomaton& a, const HybridAutomaton& b) -> Checked<HybridAutomaton> {
    HybridAutomaton out{.variables = a.variables, .modes = {}, .transitions = {}, .initial = a.initial + "|" + b.initial, .parameters = a.parameters, .inputs = {}};
    out.variables.append_range(b.variables);
    for (const auto& [name, value] : b.parameters) {
        const auto same = place(a.parameters, name);
        if (same && a.parameters[*same].second != value) {
            return failure(MathError::domain_error, "two values for the parameter " + name);
        }
        if (!same) {
            out.parameters.emplace_back(name, value);
        }
    }
    // An input that the other automaton has as a variable is that variable.
    const auto left = [&](const HybridAutomaton& mine, const HybridAutomaton& other) {
        for (const std::string& input : mine.inputs) {
            if (!place(other.variables, input) && !std::ranges::contains(out.inputs, input)) {
                out.inputs.push_back(input);
            }
        }
    };
    left(a, b);
    left(b, a);
    for (const ContinuousMode& p : a.modes) {
        for (const ContinuousMode& q : b.modes) {
            ContinuousMode both{.name = p.name + "|" + q.name, .rates = p.rates, .invariants = p.invariants};
            both.rates.append_range(q.rates);
            both.invariants.append_range(q.invariants);
            out.modes.push_back(std::move(both));
        }
    }
    const auto shared = [](const ModeTransition& t, const HybridAutomaton& other) { return !t.label.empty() && std::ranges::contains(other.transitions, t.label, &ModeTransition::label); };
    for (const ModeTransition& t : a.transitions) {
        for (const ContinuousMode& q : b.modes) {
            if (!shared(t, b)) {
                out.transitions.push_back({.from = t.from + "|" + q.name, .to = t.to + "|" + q.name, .guards = t.guards, .resets = t.resets, .label = t.label});
            }
        }
        for (const ModeTransition& u : b.transitions) {
            if (shared(t, b) && u.label == t.label) {
                ModeTransition both{.from = t.from + "|" + u.from, .to = t.to + "|" + u.to, .guards = t.guards, .resets = t.resets, .label = t.label};
                both.guards.append_range(u.guards);
                both.resets.append_range(u.resets);
                out.transitions.push_back(std::move(both));
            }
        }
    }
    for (const ModeTransition& u : b.transitions) {
        for (const ContinuousMode& p : a.modes) {
            if (!shared(u, a)) {
                out.transitions.push_back({.from = p.name + "|" + u.from, .to = p.name + "|" + u.to, .guards = u.guards, .resets = u.resets, .label = u.label});
            }
        }
    }
    return validate(a).and_then([&] { return validate(b); }).and_then([&] { return validate(out); }).transform([&] { return std::move(out); });
}

auto automaton_component(std::string name, const HybridAutomaton& a) -> Checked<Component> {
    return validate(a).transform([&] {
        Component out;
        out.name = std::move(name);
        out.parameters = a.parameters;
        const std::size_t first = place(a.modes, a.initial).value_or(0);
        // One held value for each mode, 1 in the present one.
        const auto flag = [](std::size_t k) { return std::format("in_{}", k); };
        std::vector<Expr> number;
        for (std::size_t k = 0; k < a.modes.size(); ++k) {
            out.discrete.emplace_back(flag(k), k == first ? 1.0 : 0.0);
            number.push_back(Expr::product({Expr::integer(static_cast<std::int64_t>(k)), Expr::symbol(flag(k))}));
        }
        for (const auto& [variable, value] : a.variables) {
            out.variables.push_back(variable);
            out.initial.emplace_back(variable, value);
            out.pins.push_back({.name = variable, .domain = Domain::output, .across = variable, .through = ""});
            std::vector<Expr> terms{der(Expr::symbol(variable))};
            for (std::size_t k = 0; k < a.modes.size(); ++k) {
                for (const auto& [target, rate] : a.modes[k].rates) {
                    if (target == variable) {
                        terms.push_back(minus(Expr::product({Expr::symbol(flag(k)), rate})));
                    }
                }
            }
            out.equations.push_back(Expr::sum(std::move(terms)));
        }
        for (const std::string& input : a.inputs) {
            out.variables.push_back(input);
            out.pins.push_back({.name = input, .domain = Domain::input, .across = input, .through = ""});
        }
        out.variables.emplace_back("mode");
        out.pins.push_back({.name = "mode", .domain = Domain::output, .across = "mode", .through = ""});
        out.equations.push_back(Expr::sum({Expr::symbol("mode"), minus(Expr::sum(std::move(number)))}));
        for (const ModeTransition& t : a.transitions) {
            const std::size_t from = place(a.modes, t.from).value_or(0);
            const std::size_t to = place(a.modes, t.to).value_or(0);
            // The least of the guards while the mode lasts, and -1 in the others.
            const Expr here = Expr::symbol(flag(from));
            Expr guard = t.guards.empty() ? Expr::integer(1) : t.guards.front();
            for (const Expr& g : t.guards | std::views::drop(1)) {
                guard = Expr::apply("min", {guard, g});
            }
            Event event{.when = Expr::sum({Expr::product({here, guard}), here, Expr::integer(-1)}), .direction = 1, .assign = t.resets};
            if (from != to) {
                event.assign.emplace_back(flag(from), Expr::integer(0));
                event.assign.emplace_back(flag(to), Expr::integer(1));
            }
            out.events.push_back(std::move(event));
        }
        return out;
    });
}

}  // namespace nimblecas::sim
