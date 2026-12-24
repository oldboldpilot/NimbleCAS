// Solution of the equations at an instant, simulation with events and sampled parts, and
// linearization.
// @author Olumuyiwa Oluwasanmi

module nimblecas.simulation;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.odesolve;
import nimblecas.linear_systems;
import nimblecas.tape;
import :solver;

namespace nimblecas::sim {

namespace detail {

namespace {

// One block while it is turned into assignments.
struct Pending {
    std::vector<tape::Node> residuals;
    std::vector<std::size_t> open;  // unknowns neither assigned nor torn
    std::vector<std::size_t> torn;
    std::vector<std::pair<std::size_t, tape::Node>> assigned;
};

struct Assembly {
    Solver out;
    std::vector<double> fixed;  // parameter values at their slots
    std::vector<char> is_fixed;
    // The stage being built.
    tape::Builder builder;
    std::vector<std::size_t> assigned;
    std::vector<tape::Node> values;
    std::set<std::string> origins;
};

auto origin_list(const std::set<std::string>& origins) -> std::string {
    std::string out;
    for (const auto& o : origins) {
        out += (out.empty() ? "" : ", ") + o;
    }
    return out;
}

auto flush(Assembly& a, std::vector<std::size_t> torn, const std::vector<tape::Node>& extra)
    -> Checked<void> {
    if (a.assigned.empty() && torn.empty()) {
        return {};
    }
    auto outputs = a.values;
    outputs.append_range(extra);
    // Linear when no entry of the Jacobian, which follows the residuals, depends on a torn unknown.
    const bool linear =
        !torn.empty() &&
        std::ranges::all_of(std::views::drop(extra, static_cast<std::ptrdiff_t>(torn.size())),
                            [&](tape::Node entry) {
                                const auto support = a.builder.support(entry);
                                return std::ranges::none_of(torn, [&](std::size_t slot) {
                                    return std::ranges::binary_search(support, slot);
                                });
                            });
    return a.builder.finish(outputs)
        .transform_error(about("the equations of " + origin_list(a.origins) + " cannot be compiled"))
        .transform([&, linear](tape::Tape program) {
            a.out.stages.push_back({.program = std::move(program),
                                    .assigned = std::move(a.assigned),
                                    .torn = std::move(torn),
                                    .origins = origin_list(a.origins),
                                    .linear = linear});
            a.builder = tape::Builder(a.out.names);
            a.assigned.clear();
            a.values.clear();
            a.origins.clear();
        });
}

auto input(const Assembly& a, std::size_t slot) -> Result<tape::Node> {
    return a.builder.named(a.out.names.at(slot));
}

// The node that solves the residual for the slot, when it is linear in it with a coefficient that
// parameters fix and that is not zero.
auto solved_for(Assembly& a, tape::Node residual, tape::Node unknown) -> std::optional<tape::Node> {
    const auto slope = a.builder.derivative(residual, unknown);
    if (!slope || !std::ranges::all_of(a.builder.support(*slope), [&](std::size_t i) {
            return a.is_fixed.at(i) != 0;
        })) {
        return std::nullopt;
    }
    const auto value = a.builder.evaluate(*slope, a.fixed);
    if (!value || std::abs(*value) < 1e-9) {
        return std::nullopt;
    }
    const auto at_zero = a.builder.replace(residual, unknown, a.builder.constant(0.0));
    return a.builder.negate(a.builder.quotient(at_zero, *slope));
}

auto nonlinear_in(Assembly& a, const Pending& p, std::size_t slot) -> bool {
    const auto node = input(a, slot);
    return node && std::ranges::any_of(p.residuals, [&](tape::Node residual) {
               const auto slope = a.builder.derivative(residual, *node);
               return slope && std::ranges::binary_search(a.builder.support(*slope), slot);
           });
}

// Assigns one unknown that an equation has alone; false when there is none.
auto assign_one(Assembly& a, Pending& p, const std::vector<std::vector<std::size_t>>& uses)
    -> Checked<bool> {
    return try_find_first(std::views::iota(0UZ, uses.size()), [&](std::size_t e) -> Checked<std::optional<bool>> {
        if (uses[e].size() != 1) {
            return {};
        }
        const std::size_t u = uses[e].front();
        const auto node = input(a, u);
        if (!node) {
            return fail(node.error(), "an unknown has no slot");
        }
        const auto value = solved_for(a, p.residuals.at(e), *node);
        if (!value) {
            return {};
        }
        p.residuals.erase(p.residuals.begin() + static_cast<std::ptrdiff_t>(e));
        for (auto& other : p.residuals) {
            other = a.builder.replace(other, *node, *value);
        }
        for (auto& assigned : p.assigned) {
            assigned.second = a.builder.replace(assigned.second, *node, *value);
        }
        p.assigned.emplace_back(u, *value);
        std::erase(p.open, u);
        return true;
    }).and_then([&](auto decided) -> Checked<bool> {
        if (decided) {
            return *std::move(decided);
        }
        return false;
    });
}

// Assign what has one unknown left; when nothing has, tear the busiest unknown.
auto causalise(Assembly& a, Pending& p) -> Checked<void> {
    Checked<void> out;
    while (out && !p.open.empty()) {
        std::vector<std::vector<std::size_t>> uses;
        for (const auto node : p.residuals) {
            const auto support = a.builder.support(node);
            std::vector<std::size_t> mine;
            std::ranges::copy_if(p.open, std::back_inserter(mine), [&](std::size_t u) {
                return std::ranges::binary_search(support, u);
            });
            uses.push_back(std::move(mine));
        }
        out = assign_one(a, p, uses).transform([&](bool assigned) {
            if (assigned) {
                return;
            }
            // An unknown that enters nonlinearly is best iterated on: it keeps its guess.
            const auto busiest = std::ranges::max_element(p.open, {}, [&](std::size_t u) {
                return std::pair{nonlinear_in(a, p, u),
                                 std::ranges::count_if(uses, [&](const auto& list) {
                                     return std::ranges::find(list, u) != list.end();
                                 })};
            });
            p.torn.push_back(*busiest);
            p.open.erase(busiest);
        });
    }
    return out;
}

// The residuals, their derivatives by the torn unknowns, and the stage they make.
auto implicit_stage(Assembly& a, Pending& p) -> Checked<void> {
    for (const auto& [slot, value] : p.assigned) {
        a.assigned.push_back(slot);
        a.values.push_back(value);
    }
    std::vector<tape::Node> extra = p.residuals;
    return each(p.residuals,
                [&](tape::Node residual) {
                    return each(p.torn, [&](std::size_t u) {
                        return input(a, u)
                            .and_then([&](tape::Node by) {
                                return a.builder.derivative(residual, by);
                            })
                            .transform_error(about("cannot differentiate an equation of " +
                                                   origin_list(a.origins)))
                            .transform([&](tape::Node d) { extra.push_back(d); });
                    });
                })
        .and_then([&] { return flush(a, p.torn, extra); });
}

auto add_block(Assembly& a, const Structure& s, const Block& block) -> Checked<void> {
    std::set<std::string> origins;
    std::vector<std::size_t> unknowns;
    for (const auto& u : block.unknowns) {
        unknowns.push_back(a.out.slot.at(u));
    }
    Pending p{.residuals = {}, .open = unknowns, .torn = {}, .assigned = {}};
    const auto compile = [&] {
        return each(block.equations, [&](std::size_t e) {
            const auto& equation = s.system.at(e);
            origins.insert(equation.origin);
            return a.builder.compile(equation.residual)
                .transform_error(about("an equation of " + equation.origin +
                                       " uses something unknown"))
                .transform([&](tape::Node n) { p.residuals.push_back(n); });
        });
    };
    return compile()
        .and_then([&] { return causalise(a, p); })
        .and_then([&]() -> Checked<void> {
            if (p.torn.empty()) {
                for (const auto& [slot, value] : p.assigned) {
                    a.builder.bind(a.out.names.at(slot), value);
                    a.assigned.push_back(slot);
                    a.values.push_back(value);
                }
                a.origins.insert_range(origins);
                return {};
            }
            // A stage of its own: what was assigned before is written first, and the block is
            // compiled again in the new program.
            return flush(a, {}, {}).and_then([&] {
                p = Pending{.residuals = {}, .open = unknowns, .torn = {}, .assigned = {}};
                return compile()
                    .and_then([&] { return causalise(a, p); })
                    .and_then([&] {
                        a.origins = origins;
                        return implicit_stage(a, p);
                    });
            });
        });
}

auto evaluate(const Stage& stage, const std::vector<double>& values, std::vector<double>& work,
              std::vector<double>& out) -> Checked<void> {
    out.resize(stage.program.output_count());
    return stage.program.run(values, work, out)
        .transform_error(
            about("an equation of " + stage.origins + " has no value or no derivative"));
}

auto store(const Stage& stage, const std::vector<double>& out, std::vector<double>& values) -> void {
    auto value = out.begin();
    for (const std::size_t slot : stage.assigned) {
        values.at(slot) = *value++;
    }
}

auto size_of(std::span<const double> residuals) -> double {
    double out = 0.0;
    for (const double r : residuals) {
        out = std::max(out, std::abs(r));
    }
    return out;
}

auto search(const Stage& stage, std::vector<double>& values, std::vector<double>& work,
            std::vector<double>& out, std::span<const double> step, double before)
    -> Checked<bool> {
    std::vector<double> from;
    for (const std::size_t slot : stage.torn) {
        from.push_back(values.at(slot));
    }
    double fraction = 1.0;
    for (int halving = 0; halving < 40; ++halving, fraction *= 0.5) {
        bool small = true;
        auto d = step.begin();
        auto old = from.begin();
        for (const std::size_t slot : stage.torn) {
            const double v = *old++ + fraction * *d;
            small = small && std::abs(*d) <= 1e-10 * (1.0 + std::abs(v));
            values.at(slot) = v;
            ++d;
        }
        if (small) {
            return true;
        }
        const auto there = evaluate(stage, values, work, out);
        if (there &&
            size_of(std::span(out).subspan(stage.assigned.size(), stage.torn.size())) <= before) {
            return false;
        }
    }
    return fail(MathError::not_converged, "the equations of " + stage.origins + " diverge");
}

// One Newton step on the torn unknowns, halved while it leads where the residuals have no value or
// are larger; true when it was small enough to stop.
auto newton(const Stage& stage, std::vector<double>& values, std::vector<double>& work,
            std::vector<double>& out) -> Checked<bool> {
    return evaluate(stage, values, work, out).and_then([&]() -> Checked<bool> {
        const std::size_t n = stage.torn.size();
        auto rhs = lti::zeros(n, 1);
        auto jacobian = lti::zeros(n, n);
        const auto residuals = std::span(out).subspan(stage.assigned.size(), n);
        std::ranges::transform(residuals, rhs.entries().begin(), std::negate<>{});
        std::ranges::copy(std::span(out).last(n * n), jacobian.entries().begin());
        return lti::solve(jacobian, rhs)
            .transform_error([&](MathError) {
                return ModelError{.code = MathError::domain_error,
                                  .message = "singular equations in " + stage.origins};
            })
            .and_then([&](const lti::RealMatrix& step) -> Checked<bool> {
                return search(stage, values, work, out, step.entries(), size_of(rhs.entries()));
            });
    });
}

}  // namespace

auto prepare(const FlatModel& flat, const Structure& s) -> Checked<Solver> {
    Assembly a;
    std::set<std::string> variables(s.states.begin(), s.states.end());
    variables.insert_range(s.unknowns);
    a.out.names = {"time"};
    for (const auto& [k, v] : flat.parameters) {
        a.out.names.push_back(k);
    }
    const std::size_t after_parameters = a.out.names.size();
    for (const auto& [k, v] : flat.discrete) {
        a.out.names.push_back(k);
    }
    a.out.names.append_range(variables);
    for (std::size_t i = 0; i < a.out.names.size(); ++i) {
        a.out.slot.emplace(a.out.names[i], i);
    }
    a.fixed.assign(a.out.names.size(), 0.0);
    a.is_fixed.assign(a.out.names.size(), 0);
    for (const auto& [k, v] : flat.parameters) {
        a.fixed.at(a.out.slot.at(k)) = v;
    }
    std::ranges::fill(std::span(a.is_fixed).first(after_parameters).subspan(1), char{1});
    a.builder = tape::Builder(a.out.names);
    return each(s.blocks, [&](const Block& block) { return add_block(a, s, block); })
        .and_then([&] { return flush(a, {}, {}); })
        .transform([&] { return std::move(a.out); });
}

auto solve(const Solver& solver, std::vector<double>& values, std::vector<double>& work, int limit)
    -> Checked<void> {
    std::vector<double> out;
    return each(solver.stages, [&](const Stage& stage) -> Checked<void> {
        Checked<bool> done = stage.torn.empty();
        for (int it = 0; it < limit && done && !*done; ++it) {
            done = newton(stage, values, work, out);
            if (stage.linear && done) {
                done = true;
            }
        }
        return std::move(done).and_then([&](bool ok) -> Checked<void> {
            if (!ok) {
                return fail(MathError::not_converged,
                            "the equations of " + stage.origins + " do not converge");
            }
            // Once more, so that what is assigned belongs to the last values.
            return evaluate(stage, values, work, out).transform([&] { store(stage, out, values); });
        });
    });
}

}  // namespace detail

namespace {

using detail::about;
using detail::each;
using detail::fail;
using detail::Values;

// Expressions to be evaluated on the solved values.
struct Program {
    tape::Tape tape;
    std::vector<std::size_t> targets;  // the slots assigned, if it is a list of assignments
};

struct System {
    FlatModel flat;
    Structure structure;
    detail::Solver solver;
    Program rates;  // the derivatives of the states, the supply and the loss
    Program stored;
    Program delayed;  // the inputs of the delays
    std::vector<Program> events;    // the conditions
    std::vector<Program> actions;   // their assignments
    std::vector<std::vector<Program>> samplers;  // theirs: one, or one per step of a sequence
    Program choices;                // the Jacobians behind the choice of states
    std::vector<std::size_t> state_slots;
    std::vector<double> values;     // one per slot
    std::vector<double> work;
};

auto program(const detail::Solver& solver, std::span<const Expr> list, const std::string& what)
    -> Checked<Program> {
    return tape::Tape::compile(list, solver.names)
        .transform_error(about("cannot compile " + what))
        .transform([](tape::Tape t) { return Program{.tape = std::move(t), .targets = {}}; });
}

auto assignments(const detail::Solver& solver,
                 const std::vector<std::pair<std::string, Expr>>& list) -> Checked<Program> {
    std::vector<Expr> values;
    std::vector<std::size_t> targets;
    for (const auto& [name, value] : list) {
        const auto found = solver.slot.find(name);
        if (found == solver.slot.end()) {
            return fail(MathError::domain_error, "no variable to assign: " + name);
        }
        targets.push_back(found->second);
        values.push_back(value);
    }
    return program(solver, values, "an assignment").transform([&](Program p) {
        p.targets = std::move(targets);
        return p;
    });
}

// The derivatives of one equation by the candidates of its choice.
auto choice_row(tape::Builder& builder, const Equation& equation, const Choice& c,
                std::vector<tape::Node>& into) -> Checked<void> {
    const auto what = about("cannot differentiate an equation of " + equation.origin);
    return builder.compile(equation.residual)
        .transform_error(what)
        .and_then([&](tape::Node residual) {
            return each(c.candidates, [&](const std::string& name) {
                return builder.named(name)
                    .and_then(
                        [&](tape::Node by) { return builder.derivative(residual, by); })
                    .transform_error(what)
                    .transform([&](tape::Node d) { into.push_back(d); });
            });
        });
}

// For each choice with more candidates than equations, the Jacobian by rows.
auto choice_program(const detail::Solver& solver, const Structure& s) -> Checked<Program> {
    tape::Builder builder(solver.names);
    std::vector<tape::Node> outputs;
    return each(s.choices,
                [&](const Choice& c) -> Checked<void> {
                    if (c.candidates.size() <= c.chosen.size()) {
                        return {};
                    }
                    return each(c.equations, [&](std::size_t e) {
                        return choice_row(builder, s.system.at(e), c, outputs);
                    });
                })
        .and_then([&] {
            return builder.finish(outputs).transform_error(about("cannot compile the choices"));
        })
        .transform([](tape::Tape t) { return Program{.tape = std::move(t), .targets = {}}; });
}

// Everything that follows from a structure.
auto build(FlatModel flat, Structure structure) -> Checked<System> {
    System out{.flat = std::move(flat), .structure = std::move(structure), .solver = {},
               .rates = {}, .stored = {}, .delayed = {}, .events = {}, .actions = {}, .samplers = {},
               .choices = {}, .state_slots = {}, .values = {}, .work = {}};
    return detail::prepare(out.flat, out.structure)
        .and_then([&](detail::Solver solver) {
            out.solver = std::move(solver);
            std::vector<Expr> rates;
            for (const auto& name : out.structure.states) {
                rates.push_back(Expr::symbol(name + "'"));
            }
            rates.push_back(out.flat.supply);
            rates.push_back(out.flat.loss);
            return program(out.solver, rates, "the rates");
        })
        .and_then([&](Program p) {
            out.rates = std::move(p);
            return program(out.solver, std::span(&out.flat.stored, 1), "the stored energy");
        })
        .and_then([&](Program p) -> Checked<Program> {
            std::vector<Expr> inputs;
            for (const Delay& delay : out.flat.delays) {
                inputs.push_back(delay.input);
            }
            return program(out.solver, inputs, "the delayed inputs").transform([&](Program d) {
                out.delayed = std::move(d);
                return std::move(p);
            });
        })
        .and_then([&](Program p) {
            out.stored = std::move(p);
            return each(out.flat.events, [&](const Event& event) {
                return program(out.solver, std::span(&event.when, 1), "a condition")
                    .and_then([&](Program when) {
                        out.events.push_back(std::move(when));
                        return assignments(out.solver, event.assign).transform([&](Program a) {
                            out.actions.push_back(std::move(a));
                        });
                    });
            });
        })
        .and_then([&] {
            return each(out.flat.samplers, [&](const Sampler& sampler) {
                std::vector<std::vector<std::pair<std::string, Expr>>> parts;
                if (sampler.sequential) {
                    for (const auto& one : sampler.assign) {
                        parts.push_back({one});
                    }
                } else {
                    parts.push_back(sampler.assign);
                }
                out.samplers.emplace_back();
                return each(parts, [&](const std::vector<std::pair<std::string, Expr>>& part) {
                    return assignments(out.solver, part).transform([&](Program a) {
                        out.samplers.back().push_back(std::move(a));
                    });
                });
            });
        })
        .and_then([&] { return choice_program(out.solver, out.structure); })
        .transform([&](Program p) {
            out.choices = std::move(p);
            out.values.assign(out.solver.names.size(), 0.0);
            for (const auto& name : out.structure.states) {
                out.state_slots.push_back(out.solver.slot.at(name));
            }
            return std::move(out);
        });
}

auto set(System& s, const std::string& name, double value) -> void {
    const auto found = s.solver.slot.find(name);
    if (found != s.solver.slot.end()) {
        s.values.at(found->second) = value;
    }
}

auto value_at(const System& s, const std::string& name) -> double {
    return s.values.at(s.solver.slot.at(name));
}

auto initialise(System out) -> Checked<System> {
    for (const auto& [k, v] : detail::first_values(out.flat)) {
        set(out, k, v);
    }
    return detail::solve(out.solver, out.values, out.work)
        .and_then([&] {
            return each(out.flat.initial, [&](const auto& condition) -> Checked<void> {
                const auto& [k, v] = condition;
                const auto found = out.solver.slot.find(k);
                if (found != out.solver.slot.end() &&
                    std::abs(out.values.at(found->second) - v) > 1e-6 * (1.0 + std::abs(v))) {
                    return fail(MathError::domain_error,
                                std::format("inconsistent initial value of {}: the equations give {}",
                                            k, out.values.at(found->second)));
                }
                return {};
            });
        })
        .transform([&] { return std::move(out); });
}

auto start(const Model& model) -> Checked<System> {
    return flatten(model)
        .and_then([](FlatModel flat) {
            return analyze(flat).and_then(
                [&](Structure structure) { return build(std::move(flat), std::move(structure)); });
        })
        .and_then([](System s) { return initialise(std::move(s)); });
}

// Sets time and states, and solves for the rest.
auto at(System& s, double t, std::span<const double> y, int limit = 200) -> Checked<void> {
    s.values.front() = t;
    auto value = y.begin();
    for (const std::size_t slot : s.state_slots) {
        s.values[slot] = *value++;
    }
    return detail::solve(s.solver, s.values, s.work, limit);
}

auto run_program(System& s, const Program& p) -> Result<std::vector<double>> {
    std::vector<double> out(p.tape.output_count());
    return p.tape.run(s.values, s.work, out).transform([&] { return std::move(out); });
}

// The least, over the choices, of what the chosen columns span against the best that could be.
auto quality(System& s) -> Result<double> {
    return run_program(s, s.choices).transform([&](const std::vector<double>& jacobian) {
        double worst = 1.0;
        auto entry = jacobian.begin();
        for (const auto& c : s.structure.choices) {
            if (c.candidates.size() <= c.chosen.size()) {
                continue;
            }
            if (c.equations.size() == 1) {
                // One pivot: its size against the largest there is.
                double best = 0.0;
                double mine = 0.0;
                for (const auto& name : c.candidates) {
                    const double v = std::abs(*entry++);
                    best = std::max(best, v);
                    if (std::ranges::find(c.chosen, name) != c.chosen.end()) {
                        mine = v;
                    }
                }
                if (best > 0.0) {
                    worst = std::min(worst, mine / best);
                }
                continue;
            }
            std::vector<std::vector<double>> all(c.equations.size());
            std::vector<std::vector<double>> mine(c.equations.size());
            for (std::size_t r = 0; r < c.equations.size(); ++r) {
                for (const auto& name : c.candidates) {
                    all[r].push_back(*entry);
                    if (std::ranges::find(c.chosen, name) != c.chosen.end()) {
                        mine[r].push_back(*entry);
                    }
                    ++entry;
                }
            }
            const double best = detail::volume(std::move(all));
            if (best > 0.0) {
                worst = std::min(worst, detail::volume(std::move(mine)) / best);
            }
        }
        return worst;
    });
}

// The states are chosen again when the chosen pivots span less than this of the best.
constexpr double poor_choice = 0.5;
// Checked a little earlier than the condition fires, which may stop exactly on poor_choice.
constexpr double reconsider = 0.6;

using Assigned = std::vector<std::pair<std::size_t, double>>;

// Values over a piece of time at the Chebyshev points of [from, to], by point and then by variable.
using Piece = DensePiece;
constexpr std::size_t nodes = 9;
auto node(std::size_t i) -> double {
    return std::cos(std::numbers::pi * (2.0 * static_cast<double>(i) + 1.0) /
                    (2.0 * static_cast<double>(nodes)));
}
// The barycentric weights of variable k's polynomial at t applied.
auto interpolate(const Piece& piece, std::size_t k, double t) -> double {
    const double x = (2.0 * t - piece.from - piece.to) / (piece.to - piece.from);
    double above = 0.0;
    double below = 0.0;
    std::size_t i = 0;
    for (const std::vector<double>& values : piece.values) {
        const double gap = x - node(i);
        if (gap == 0.0) {
            return values.at(k);
        }
        const double weight =
            (i % 2 == 0 ? 1.0 : -1.0) *
            std::sin(std::numbers::pi * (2.0 * static_cast<double>(i) + 1.0) /
                     (2.0 * static_cast<double>(nodes))) /
            gap;
        above += weight * values.at(k);
        below += weight;
        ++i;
    }
    return above / below;
}

// One simulation run: the state of the integration and what has been recorded.
class Run {
public:
    Run(System system, double end, const SimulationOptions& options)
        : s_(std::move(system)), end_(end), until_(end), options_(options),
          ticks_(s_.flat.samplers.size(), 0) {
        for (const Delay& delay : s_.flat.delays) {
            shortest_ = std::min(shortest_, delay.tau);
            longest_ = std::max(longest_, delay.tau);
        }
        note(0.0, 0);
        out_.structure = s_.structure;
        out_.names = s_.structure.states;
        out_.names.append_range(s_.structure.unknowns);
        for (const auto& [k, v] : s_.flat.discrete) {
            out_.names.push_back(k);
        }
        load_state();
    }

    auto go() -> Checked<Trajectory> {
        return prepare().and_then([&] { return reach(end_); }).transform([&] {
            return std::move(out_);
        });
    }

    auto prepare() -> Checked<void> {
        inputs_ = detail::input_scales(s_.flat, end_);
        return targets_exist()
            .and_then([&] { return detail::sample_order(s_.flat, s_.structure); })
            .transform([&](std::vector<std::size_t> order) {
                order_ = std::move(order);
                for (const std::size_t level : order_) {
                    levels_ = std::max(levels_, level + 1);
                }
            });
    }

    // Goes on to the time `until`, where everything due has been done.
    auto reach(double until) -> Checked<void> {
        until_ = std::min(until, end_);
        Checked<bool> more = true;
        while (more.value_or(false)) {
            more = step();
        }
        return std::move(more).transform([](bool) {});
    }

    // Nothing is recorded from here on.
    auto silent() -> void { sample_ = options_.samples; }
    auto now() const -> double { return now_; }
    auto horizon() const -> double { return end_; }
    auto system() const -> const System& { return s_; }

    // New values of parameters now, with the events that a jump of them causes.
    auto assign(const std::vector<std::pair<std::string, double>>& parameters) -> Checked<void> {
        std::vector<double> held;
        return here().and_then([&] { return guards(held); }).and_then([&] {
            for (const auto& [name, value] : parameters) {
                set(s_, name, value);
            }
            note(now_, 0);
            return here();
        }).and_then([&] {
            set_anchor();
            return jumps(held);
        }).and_then([&] { return here(); });
    }

private:
    auto states() const -> std::size_t { return s_.structure.states.size(); }

    // The states from the values, then the energies supplied and lost.
    auto load_state() -> void {
        const double supplied = y_.empty() ? 0.0 : y_.at(y_.size() - 2);
        const double lost = y_.empty() ? 0.0 : y_.back();
        y_.clear();
        for (const auto& name : s_.structure.states) {
            y_.push_back(value_at(s_, name));
        }
        y_.push_back(supplied);
        y_.push_back(lost);
        set_anchor();
    }

    // Forgets the solved points but the present one, where s_.values are solved: the branch of a
    // solution is followed from the points kept here.
    auto set_anchor() -> void {
        anchors_.clear();
        anchors_.push_back({.time = now_,
                            .state = std::vector<double>(y_.begin(), y_.end() - 2),
                            .values = s_.values});
        oldest_ = 0;
    }

    // Keeps a point reached from another, so that the next one need not be followed from afar.
    auto keep(double t, std::span<const double> state) -> void {
        Anchor point{.time = t,
                     .state = std::vector<double>(state.begin(), state.begin() + states()),
                     .values = s_.values};
        if (anchors_.size() < 8) {
            anchors_.push_back(std::move(point));
        } else {
            anchors_.at(oldest_) = std::move(point);
            oldest_ = (oldest_ + 1) % anchors_.size();
        }
    }

    auto targets_exist() const -> Checked<void> {
        return each(s_.flat.events, [&](const Event& event) {
            return each(event.assign, [&](const auto& item) -> Checked<void> {
                const bool discrete = std::ranges::any_of(
                    s_.flat.discrete, [&](const auto& d) { return d.first == item.first; });
                if (!discrete && std::ranges::find(s_.structure.states, item.first) ==
                                     s_.structure.states.end()) {
                    return fail(MathError::domain_error, "an event assigns " + item.first +
                                                             ", which is neither state nor discrete");
                }
                return {};
            });
        });
    }

    auto here() -> Checked<void> { return solve_at(now_, std::span(y_).first(states())); }

    // The delayed variables at time t, then the equations.
    auto solve_at(double t, std::span<const double> state, int limit = 200) -> Checked<void> {
        std::size_t k = 0;
        for (const Delay& delay : s_.flat.delays) {
            set(s_, delay.variable, past(k++, delay, t));
        }
        return at(s_, t, state, limit);
    }

    // The input of delay k at t - tau. At a joint of two pieces the side is that of the middle
    // of the segment being integrated, so that a jump is met from within it.
    auto past(std::size_t k, const Delay& delay, double t) const -> double {
        const double slack = 1e-11 * end_;
        const double when = t - delay.tau + (t <= middle_ ? slack : -slack);
        if (when < 0.0 || history_.empty()) {
            return delay.history;
        }
        auto found = std::ranges::lower_bound(history_, when, {}, &Piece::to);
        if (found == history_.end()) {
            --found;
        }
        return interpolate(*found, k, std::min(t - delay.tau, found->to + slack));
    }

    // The values f(t) over [from, to] as pieces given to `take`, halved where nine points do not
    // follow f, unless `noisy` and halving no longer brings them nearer.
    auto fit(double from, double to, const std::function<Checked<std::vector<double>>(double)>& f,
             const std::function<Checked<void>(Piece)>& take, bool noisy, int depth = 0,
             double before = std::numeric_limits<double>::infinity()) -> Checked<void> {
        Piece piece{.from = from, .to = to, .values = {}};
        const auto time = [&](double x) { return 0.5 * (from + to) + 0.5 * (to - from) * x; };
        std::size_t i = 0;
        double worst = 0.0;  // the largest miss over what is allowed
        return try_for_each(piece.values, [&](auto& values) -> Checked<void> {
            return f(time(node(i++))).transform(assign_to(values));
        }).and_then([&] {
            return try_for_each(std::array{-0.9, -0.5, 0.1, 0.7, 0.95}, [&](double x) {
                return f(time(x)).transform([&](const std::vector<double>& exact) {
                    std::size_t k = 0;
                    for (const double v : exact) {
                        const double miss = std::abs(interpolate(piece, k++, time(x)) - v);
                        worst = std::max(worst, miss / (10.0 * (options_.relative * std::abs(v) + options_.absolute)));
                    }
                });
            });
        }).and_then([&]() -> Checked<void> {
            if (worst <= 1.0 || depth >= 24 || (noisy && worst > 0.25 * before)) {
                return take(std::move(piece));
            }
            const double middle = 0.5 * (from + to);
            return fit(from, middle, f, take, noisy, depth + 1, worst).and_then([&] {
                return fit(middle, to, f, take, noisy, depth + 1, worst);
            });
        });
    }

    // Keeps the delayed inputs and, when asked for, all variables over the segment just integrated.
    auto remember(const OdeSolution& solved) -> Checked<void> {
        if (!(solved.final_time() > now_) || (s_.flat.delays.empty() && !options_.dense)) {
            return {};
        }
        const auto followed = [&](double t) {
            return solved.at(t).transform_error(about("no dense output")).and_then(
                [&, t](const std::vector<double>& state) { return follow(t, state); });
        };
        const auto kept = y_;
        const auto delayed = [&]() -> Checked<void> {
            if (s_.flat.delays.empty()) {
                return {};
            }
            return fit(now_, solved.final_time(), [&](double t) {
                return followed(t).and_then([&] {
                    return run_program(s_, s_.delayed)
                        .transform_error(about("no value of a delayed input"));
                });
            }, [&](Piece piece) -> Checked<void> {
                history_.push_back(std::move(piece));
                if (history_.size() > 200'000) {
                    return fail(MathError::not_converged, "the delayed inputs take too many pieces");
                }
                return {};
            }, false);
        };
        const auto all = [&]() -> Checked<void> {
            if (!options_.dense) {
                return {};
            }
            return fit(now_, solved.final_time(), [&](double t) {
                return followed(t).transform([&] { return named_values(); });
            }, [&](Piece piece) -> Checked<void> {
                out_.pieces.push_back(std::move(piece));
                if (out_.pieces.size() > 1'000'000) {
                    return fail(MathError::not_converged, "the dense output takes too many pieces");
                }
                return {};
            }, true);
        };
        return all().and_then(delayed).transform([&] {
            y_ = kept;
            while (!history_.empty() && history_.front().to < solved.final_time() - longest_ -
                                                                  1e-9 * end_) {
                history_.pop_front();
            }
        });
    }

    // What can jump or bend at t does so again in each delayed variable, tau later.
    auto note(double t, int depth) -> void {
        for (const Delay& delay : s_.flat.delays) {
            const double when = t + delay.tau;
            const auto near = breaks_.lower_bound({when - 1e-9 * end_, 0});
            if (when < end_ && depth < 8 && breaks_.size() < 100'000 &&
                (near == breaks_.end() || near->first > when + 1e-9 * end_)) {
                breaks_.emplace(when, depth + 1);
            }
        }
    }

    // At the start of a step: the breaking points reached, and the delayed variables taken from
    // after them, which can carry the condition of an event over zero.
    auto arrive() -> Checked<void> {
        if (s_.flat.delays.empty()) {
            return {};
        }
        std::vector<double> held;
        return here().and_then([&] { return guards(held); }).and_then([&]() -> Checked<void> {
            while (!breaks_.empty() && breaks_.begin()->first <= now_ + close()) {
                const int depth = breaks_.begin()->second;
                breaks_.erase(breaks_.begin());
                note(now_, depth);
            }
            middle_ = now_ + 0.5 * std::min(shortest_, end_);
            return here().and_then([&] {
                set_anchor();
                return jumps(held);
            });
        });
    }

    auto close() const -> double { return 1e-12 * end_; }

    // Whether no torn unknown moved far from where it was.
    auto near_to(const std::vector<double>& before) const -> bool {
        return std::ranges::all_of(s_.solver.stages, [&](const detail::Stage& stage) {
            return std::ranges::all_of(stage.torn, [&](std::size_t slot) {
                const double was = before.at(slot);
                return std::abs(s_.values.at(slot) - was) <= 0.1 * (1.0 + std::abs(was));
            });
        });
    }

    // The solution at (t, state) on the branch the segment is on. Where the equations have
    // several solutions, Newton's method started far away, or at whatever was solved last, can
    // land on another one, so it starts at the kept point nearest in time and takes the way from
    // there in steps that move the unknowns little.
    auto follow(double t, std::span<const double> state, bool trial = false) -> Checked<void> {
        const bool iterates = std::ranges::any_of(
            s_.solver.stages, [](const detail::Stage& stage) { return !stage.torn.empty(); });
        if (!iterates) {
            return solve_at(t, state.first(states()));
        }
        // A reference: nothing below changes the kept points until the way is done.
        const Anchor& from = *std::ranges::min_element(
            anchors_, {}, [t](const Anchor& a) { return std::abs(a.time - t); });
        s_.values = from.values;
        constexpr double finest = 1.0 / 4096.0;
        // A trial state of the solver can be very far from any it will accept, and walking there
        // can cost any amount of work: that walk is given up after this many solves, and the
        // solver shortens its step. A short piece of it that needs many Newton steps is better
        // halved. A state that is kept is walked to however far it is.
        int solves = 256;
        constexpr int trial_limit = 50;
        double done = 0.0;
        double step = 1.0;
        auto& between = between_;
        auto& before = before_;
        between.resize(states());
        while (done < 1.0) {
            const double to = std::min(1.0, done + step);
            auto held = from.state.begin();
            auto wanted = state.begin();
            for (double& v : between) {
                v = *held + to * (*wanted - *held);
                ++held;
                ++wanted;
            }
            before = s_.values;
            auto solved = solve_at(from.time + to * (t - from.time), between,
                                   !trial || step <= finest ? 200 : trial_limit);
            if (trial && --solves == 0 && !(solved && to == 1.0)) {
                return fail(MathError::not_converged,
                            "the equations do not lead from the solved point to the state");
            }
            if (solved && (step <= finest || near_to(before))) {
                done = to;
                step *= 2.0;
            } else if (step <= finest) {
                return solved;
            } else {
                s_.values = before;
                step *= 0.5;
            }
        }
        keep(t, state);
        return {};
    }

    auto tick_time(std::size_t i) const -> double {
        const auto& sampler = s_.flat.samplers.at(i);
        return sampler.offset + static_cast<double>(ticks_.at(i)) * sampler.period;
    }

    auto sample_time() const -> double {
        return sample_ + 1 == options_.samples ? end_
                                               : end_ * static_cast<double>(sample_) /
                                                     static_cast<double>(options_.samples - 1);
    }

    auto energy() -> double {
        return run_program(s_, s_.stored)
            .transform([](const std::vector<double>& v) { return v.front(); })
            .value_or(std::numeric_limits<double>::quiet_NaN());
    }

    auto record(double t) -> Checked<void> {
        return follow(t, y_).transform([&] {
            out_.times.push_back(t);
            out_.values.push_back(named_values());
            out_.stored.push_back(energy());
            out_.supplied.push_back(y_.at(states()));
            out_.lost.push_back(y_.at(states() + 1));
            out_.jumped.push_back(jumped_);
            ++sample_;
        });
    }

    auto named_values() const -> std::vector<double> {
        std::vector<double> out;
        std::ranges::transform(out_.names, std::back_inserter(out),
                               [&](const std::string& name) { return value_at(s_, name); });
        return out;
    }

    // The values of a list of assignments, kept for later.
    auto pending(const Program& p, Assigned& next) -> Checked<void> {
        return run_program(s_, p)
            .transform_error(about("no value to assign"))
            .transform([&](const std::vector<double>& v) {
                auto value = v.begin();
                for (const std::size_t slot : p.targets) {
                    next.emplace_back(slot, *value++);
                }
            });
    }

    // Makes the assignments, keeps the states that were assigned and counts the energy that the
    // jump took away.
    auto apply(const Assigned& next) -> Checked<void> {
        const double before = energy();
        for (const auto& [slot, v] : next) {
            s_.values.at(slot) = v;
            const auto state = std::ranges::find(s_.structure.states, s_.solver.names.at(slot));
            if (state != s_.structure.states.end()) {
                y_.at(static_cast<std::size_t>(state - s_.structure.states.begin())) = v;
            }
        }
        return here().transform([&] {
            set_anchor();
            const double change = before - energy();
            if (std::isfinite(change)) {
                jumped_ += change;
            }
        });
    }

    // The sampled parts due now, stage by stage, each stage on the values the one before left.
    auto sampled() -> Checked<void> {
        std::vector<std::size_t> due_now;
        for (std::size_t i = 0; i < ticks_.size(); ++i) {
            if (tick_time(i) <= now_ + close()) {
                due_now.push_back(i);
            }
        }
        if (!due_now.empty()) {
            note(now_, 0);
        }
        std::vector<double> held;  // the guards of the events before anything is sampled
        return here()
            .and_then([&]() -> Checked<void> {
                if (due_now.empty()) {
                    return {};
                }
                return guards(held);
            })
            .and_then([&] {
                return each(std::views::iota(0, 3), [&](int stage) {
                    return each(std::views::iota(std::size_t{0}, levels_), [&, stage](
                                                                     std::size_t level) {
                    Assigned next;
                    const auto of_stage = [&](std::size_t i, bool sequential) {
                        const Sampler& sampler = s_.flat.samplers.at(i);
                        return sampler.stage == stage && sampler.sequential == sequential &&
                               order_.at(i) == level;
                    };
                    return each(due_now,
                                [&](std::size_t i) -> Checked<void> {
                                    if (!of_stage(i, false)) {
                                        return {};
                                    }
                                    return pending(s_.samplers.at(i).front(), next);
                                })
                        .and_then([&] { return next.empty() ? Checked<void>{} : apply(next); })
                        .and_then([&] {
                            return each(due_now, [&](std::size_t i) -> Checked<void> {
                                if (!of_stage(i, true)) {
                                    return {};
                                }
                                return each(s_.samplers.at(i), [&](const Program& p) {
                                    Assigned one;
                                    return pending(p, one).and_then([&] { return apply(one); });
                                });
                            });
                        });
                    });
                });
            })
            .and_then([&] { return due_now.empty() ? Checked<void>{} : jumps(held); })
            .transform([&] {
                for (const std::size_t i : due_now) {
                    ++ticks_.at(i);
                }
            });
    }

    auto guards(std::vector<double>& out) -> Checked<void> {
        out.clear();
        return each(s_.events, [&](const Program& p) -> Checked<void> {
            return run_program(s_, p)
                .transform_error(about("no value of an event's condition"))
                .transform([&](const std::vector<double>& v) { out.push_back(v.front()); });
        });
    }

    // A held value that jumps can carry the condition of an event over zero between two segments
    // of integration, where the solver does not see it: those events act here, once. What their
    // own assignments carry over zero does not.
    auto jumps(const std::vector<double>& before) -> Checked<void> {
        std::vector<double> after;
        Assigned next;
        std::vector<std::string> origins;
        return guards(after)
            .and_then([&] {
                return each(std::views::iota(std::size_t{0}, after.size()),
                            [&](std::size_t i) -> Checked<void> {
                                const int direction = s_.flat.events.at(i).direction;
                                const bool up = before.at(i) <= 0.0 && after.at(i) > 0.0;
                                const bool down = before.at(i) >= 0.0 && after.at(i) < 0.0;
                                if (!(direction >= 0 && up) && !(direction <= 0 && down)) {
                                    return {};
                                }
                                origins.push_back(s_.flat.event_origins.at(i));
                                out_.events.push_back({.time = now_, .origin = origins.back()});
                                return pending(s_.actions.at(i), next);
                            });
            })
            .and_then([&]() -> Checked<void> {
                if (origins.empty()) {
                    return {};
                }
                if (++events_ > options_.max_events) {
                    return fail(MathError::not_converged,
                                "too many events, the last of " + origins.back());
                }
                return apply(next);
            });
    }

    auto due() -> Checked<void> {
        Checked<void> out;
        while (out && sample_ < options_.samples && sample_time() <= now_ + close()) {
            out = record(sample_time());
        }
        return out;
    }

    // Chooses the states again at the values here, when the present choice has become poor.
    auto reselect() -> Checked<void> {
        if (s_.choices.tape.output_count() == 0) {
            return {};
        }
        return here().and_then([&]() -> Checked<void> {
            const auto q = quality(s_);
            if (!q || *q >= reconsider) {
                return {};
            }
            if (++out_.reselections > options_.max_events) {
                return fail(MathError::not_converged, "the states are chosen again and again");
            }
            Values current;
            for (std::size_t i = 0; i < s_.values.size(); ++i) {
                current.emplace(s_.solver.names[i], s_.values[i]);
            }
            return detail::analyze_at(s_.flat, current)
                .and_then([&](Structure structure) { return build(s_.flat, std::move(structure)); })
                .and_then([&](System next) {
                    for (const auto& [k, v] : current) {
                        set(next, k, v);
                    }
                    s_ = std::move(next);
                    load_state();
                    return here();
                });
        });
    }

    // Integrates to the next sampling instant, event or the end.
    auto integrate() -> Checked<OdeSolution> {
        return here().and_then([&] { return guards(leaving_); }).and_then([&] {
            set_anchor();
            return solve_segment();
        });
    }

    auto solve_segment() -> Checked<OdeSolution> {
        double stop = until_;
        for (std::size_t i = 0; i < ticks_.size(); ++i) {
            stop = std::min(stop, tick_time(i));
        }
        if (!s_.flat.delays.empty()) {
            stop = std::min(stop, now_ + shortest_);
            if (!breaks_.empty()) {
                stop = std::min(stop, std::max(breaks_.begin()->first, now_ + close()));
            }
            middle_ = 0.5 * (now_ + stop);
        }
        double longest = options_.max_step;
        const auto limit = [&longest](double step) {
            if (step > 0.0) {
                longest = longest > 0.0 ? std::min(longest, step) : step;
            }
        };
        limit(inputs_.step);
        for (const detail::Window& w : inputs_.windows) {
            if (w.from > now_ + close()) {
                stop = std::min(stop, w.from);
            } else if (w.to > now_ + close()) {
                stop = std::min(stop, w.to);
                limit(w.step);
            }
        }
        if (const auto next = inputs_.stops.upper_bound(now_ + close());
            next != inputs_.stops.end()) {
            stop = std::min(stop, *next);
        }
        // The solver takes numerical errors; the message of the model goes round it.
        std::optional<ModelError> problem;
        const auto reported = [&problem](ModelError e) {
            problem = e;
            return e.code;
        };
        const auto there = [this, &reported](double t, std::span<const double> state) {
            return follow(t, state).transform_error(reported);
        };
        const auto tried = [this, &reported](double t, std::span<const double> state) {
            return follow(t, state, true).transform_error(reported);
        };
        const OdeRhs rhs = [&](double t, std::span<const double> state,
                               std::span<double> rate) -> Result<void> {
            // Where the model is not defined the rates are not numbers: the solver then tries a
            // smaller step. An error returned to it would end the integration.
            return tried(t, state)
                .and_then([&] { return s_.rates.tape.run(s_.values, s_.work, rate); })
                .or_else([rate](MathError) -> Result<void> {
                    std::ranges::fill(rate, std::numeric_limits<double>::quiet_NaN());
                    return {};
                });
        };
        OdeOptions solver;
        solver.method = OdeMethod::automatic;
        solver.relative = options_.relative;
        solver.absolute = options_.absolute;
        solver.max_steps = 1'000'000;
        solver.max_step = longest;
        for (std::size_t i = 0; i < s_.events.size(); ++i) {
            solver.events.push_back(OdeEvent{
                .g = [this, &there, i](double t,
                                       std::span<const double> state) -> Result<double> {
                    return there(t, state)
                        .and_then([&] { return run_program(s_, s_.events.at(i)); })
                        .transform([](const std::vector<double>& v) { return v.front(); });
                },
                .direction = s_.flat.events.at(i).direction,
                .terminal = true});
        }
        if (s_.choices.tape.output_count() != 0) {
            solver.events.push_back(OdeEvent{
                .g = [this, &there](double t, std::span<const double> state) -> Result<double> {
                    return there(t, state)
                        .and_then([&] { return quality(s_); })
                        .transform([](double q) { return q - poor_choice; });
                },
                .direction = -1,
                .terminal = true,
                // The quality moves slowly, and is judged again where the segment starts.
                .samples = 2,
                .dips = false});
        }
        return solve_ivp(rhs, now_, y_, stop, solver).transform_error([&](MathError code) {
            return problem.value_or(ModelError{
                .code = code,
                .message = "the integration failed at or after t = " + std::to_string(now_)});
        });
    }

    auto dense(const OdeSolution& solved) -> Checked<void> {
        Checked<void> out;
        while (out && sample_ < options_.samples &&
               sample_time() < solved.final_time() - close()) {
            out = solved.at(sample_time())
                      .transform_error(about("no dense output"))
                      .and_then([&](std::vector<double> state) {
                          y_ = std::move(state);
                          return record(sample_time());
                      });
        }
        return out;
    }

    auto fire(const OdeSolution& solved) -> Checked<void> {
        const double reached = solved.final_time();
        y_ = solved.final_state();
        const double before = now_;
        now_ = reached;
        Assigned next;
        std::vector<std::string> origins;
        std::vector<std::size_t> hit;
        std::vector<double> at_end;
        const auto take = [&](std::size_t i) -> Checked<void> {
            origins.push_back(s_.flat.event_origins.at(i));
            out_.events.push_back({.time = reached, .origin = origins.back()});
            return pending(s_.actions.at(i), next);
        };
        return follow(now_, y_)
            .and_then([&] {
                if (solved.stop_reason() != OdeStop::terminal_event) {
                    return Checked<void>{};
                }
                return each(solved.events(), [&](const OdeEventRecord& found) -> Checked<void> {
                    if (found.event >= s_.actions.size()) {
                        return {};  // the choice of states, which reselect sees to
                    }
                    hit.push_back(found.event);
                    return take(found.event);
                });
            })
            .and_then([&] { return guards(at_end); })
            .and_then([&] {
                // A condition that is zero up to rounding where the segment ends, at a sampling
                // instant for one, is taken by the solver for one that starts there in the next
                // segment, and its crossing would be lost: it acts now.
                return each(std::views::iota(std::size_t{0}, at_end.size()),
                            [&](std::size_t i) -> Checked<void> {
                                if (std::ranges::contains(hit, i) || !arrived(i, at_end.at(i))) {
                                    return {};
                                }
                                return take(i);
                            });
            })
            .and_then([&]() -> Checked<void> {
                if (origins.empty()) {
                    return {};
                }
                note(reached, 0);
                piled_ = reached - before <= 1e-9 * end_ ? piled_ + 1 : 0;
                if (++events_ > options_.max_events || piled_ > 20) {
                    return fail(MathError::not_converged, "chattering: events of " +
                                                              origins.back() + " pile up at t = " +
                                                              std::to_string(reached));
                }
                return apply(next);
            });
    }

    // Whether the condition of event i came to zero over the segment, in its direction.
    [[nodiscard]] auto arrived(std::size_t i, double value) const -> bool {
        constexpr double zero = 1e-12;
        const int direction = s_.flat.events.at(i).direction;
        const double start = leaving_.at(i);
        return std::abs(value) <= zero && ((direction >= 0 && start < -zero) ||
                                           (direction <= 0 && start > zero));
    }

    // false when the end is reached.
    auto step() -> Checked<bool> {
        return arrive().and_then([&] { return sampled(); }).and_then([&] {
            return due();
        }).and_then([&]() -> Checked<bool> {
            if (now_ >= until_ - close()) {
                return false;
            }
            return reselect()
                .and_then([&] { return integrate(); })
                .and_then([&](const OdeSolution& solved) {
                    return remember(solved)
                        .and_then([&] { return dense(solved); })
                        .and_then([&] { return fire(solved); });
                })
                .transform([] { return true; });
        });
    }

    // A point of the current segment of integration with its solution.
    struct Anchor {
        double time = 0.0;
        std::vector<double> state;
        std::vector<double> values;
    };

    System s_;
    std::vector<Anchor> anchors_;
    std::vector<double> between_;  // scratch of follow
    std::vector<double> before_;
    std::vector<double> leaving_;  // the conditions of the events where the segment starts
    std::size_t oldest_ = 0;
    double end_;
    double until_;  // how far to go now, at most end_
    SimulationOptions options_;
    std::vector<std::size_t> ticks_;
    std::vector<std::size_t> order_;  // of each sampler, within its stage
    std::deque<Piece> history_;
    detail::InputScales inputs_;
    std::set<std::pair<double, int>> breaks_;  // instants to come, and how smooth they are
    double shortest_ = std::numeric_limits<double>::infinity();
    double longest_ = 0.0;
    double middle_ = 0.0;
    std::size_t levels_ = 0;
    Trajectory out_;
    std::vector<double> y_;
    double now_ = 0.0;
    double jumped_ = 0.0;
    std::size_t sample_ = 0;
    std::size_t events_ = 0;
    std::size_t piled_ = 0;
};

}  // namespace

auto simulate(const Model& model, double end, const SimulationOptions& options)
    -> Checked<Trajectory> {
    if (!(end > 0.0) || !std::isfinite(end) || options.samples < 2 || options.samples > 1'000'000 ||
        !(options.relative > 0.0) || !(options.absolute > 0.0) || !(options.max_step >= 0.0)) {
        return fail(MathError::domain_error, "bad end time or options");
    }
    return start(model).and_then(
        [&](System s) { return Run(std::move(s), end, options).go(); });
}

auto repeated_simulation(const Model& model, std::span<const std::string> parameters, double end,
                         const SimulationOptions& options) -> Checked<Repeated> {
    if (!(end > 0.0) || !std::isfinite(end) || options.samples < 2 || options.samples > 1'000'000 ||
        !(options.relative > 0.0) || !(options.absolute > 0.0) || !(options.max_step >= 0.0)) {
        return fail(MathError::domain_error, "bad end time or options");
    }
    return flatten(model)
        .and_then([](FlatModel flat) {
            return analyze(flat).and_then(
                [&](Structure structure) { return build(std::move(flat), std::move(structure)); });
        })
        .and_then([&](System built) -> Checked<Repeated> {
            std::vector<std::size_t> places;
            for (const std::string& name : parameters) {
                const auto found = std::ranges::find(built.flat.parameters, name,
                                                     [](const auto& p) { return p.first; });
                if (found == built.flat.parameters.end()) {
                    return fail(MathError::domain_error, "no parameter " + name);
                }
                places.push_back(
                    static_cast<std::size_t>(found - built.flat.parameters.begin()));
            }
            return Repeated{[built = std::move(built), places = std::move(places), end, options](
                                std::span<const double> values) -> Checked<Trajectory> {
                if (values.size() != places.size() ||
                    !std::ranges::all_of(values, [](double v) { return std::isfinite(v); })) {
                    return fail(MathError::domain_error, "one finite value for each parameter");
                }
                System system = built;
                auto value = values.begin();
                for (const std::size_t place : places) {
                    system.flat.parameters.at(place).second = *value++;
                }
                return initialise(std::move(system)).and_then([&](System s) {
                    return Run(std::move(s), end, options).go();
                });
            }};
        });
}

auto series(const Trajectory& trajectory, std::string_view name) -> Result<std::vector<double>> {
    const auto found = std::ranges::find(trajectory.names, name);
    if (found == trajectory.names.end()) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const auto k = static_cast<std::size_t>(found - trajectory.names.begin());
    std::vector<double> out;
    for (const auto& row : trajectory.values) {
        out.push_back(row.at(k));
    }
    return out;
}

auto values_between(const Trajectory& trajectory, double time, bool before) -> Result<std::vector<double>> {
    const auto& pieces = trajectory.pieces;
    if (pieces.empty() || !(time >= pieces.front().from) || !(time <= pieces.back().to)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    // The first piece that ends at `time` or later, or the first one that ends after it.
    auto found = before ? std::ranges::lower_bound(pieces, time, {}, &DensePiece::to) : std::ranges::upper_bound(pieces, time, {}, &DensePiece::to);
    if (found == pieces.end()) {
        --found;
    }
    std::vector<double> out;
    for (std::size_t k = 0; k < found->values.front().size(); ++k) {
        out.push_back(interpolate(*found, k, time));
    }
    return out;
}

namespace {

constexpr std::size_t input_terms = 4;
auto input_term(const std::string& input, std::size_t k) -> std::string { return std::format("{}#{}", input, k); }
auto input_origin(const std::string& input) -> std::string { return input + "#t"; }

// The model with each input parameter p replaced by p#0 + p#1 (time - p#t) + ..., of new parameters.
auto with_polynomials(FlatModel flat, std::span<const std::string> inputs) -> Checked<FlatModel> {
    for (const std::string& input : inputs) {
        const auto found = std::ranges::find(flat.parameters, input, [](const auto& p) { return p.first; });
        if (found == flat.parameters.end()) {
            return fail(MathError::domain_error, "no parameter " + input);
        }
        const double value = found->second;
        flat.parameters.erase(found);
        const Expr since = Expr::sum({time_symbol(), Expr::product({Expr::integer(-1), Expr::symbol(input_origin(input))})});
        std::vector<Expr> terms;
        for (std::size_t k = 0; k < input_terms; ++k) {
            flat.parameters.emplace_back(input_term(input, k), k == 0 ? value : 0.0);
            const Expr factor = Expr::symbol(input_term(input, k));
            terms.push_back(k == 0 ? factor : Expr::product({factor, Expr::power(since, Expr::integer(static_cast<std::int64_t>(k)))}));
        }
        flat.parameters.emplace_back(input_origin(input), 0.0);
        const Expr of_time = Expr::sum(terms);
        const auto put = [&](Expr& e) { e = substitute(e, Expr::symbol(input), of_time); };
        const auto put_all = [&](auto& list) {
            for (auto& [target, value_of] : list) {
                put(value_of);
            }
        };
        for (Equation& e : flat.equations) {
            put(e.residual);
        }
        for (Event& e : flat.events) {
            put(e.when);
            put_all(e.assign);
        }
        for (Sampler& e : flat.samplers) {
            put_all(e.assign);
        }
        for (Delay& e : flat.delays) {
            put(e.input);
        }
        put(flat.stored);
        put(flat.loss);
        put(flat.supply);
    }
    return flat;
}

struct Stepped final : detail::SteppedRun {
    Stepped(Run r, std::vector<std::string> names) : run(std::move(r)), inputs(std::move(names)) {}
    Run run;
    std::vector<std::string> inputs;

    [[nodiscard]] auto time() const -> double override { return run.now(); }
    [[nodiscard]] auto value(std::string_view name) const -> Result<double> override {
        const System& s = run.system();
        const auto found = s.solver.slot.find(std::string(name));
        if (found != s.solver.slot.end()) {
            return s.values.at(found->second);
        }
        if (!std::ranges::contains(inputs, name)) {
            return make_error<double>(MathError::domain_error);
        }
        double sum = 0.0;
        for (std::size_t k = input_terms; k-- > 0;) {
            sum = sum * (run.now() - value_at(s, input_origin(std::string(name)))) + value_at(s, input_term(std::string(name), k));
        }
        return sum;
    }
    [[nodiscard]] auto advanced(double to, std::span<const std::vector<double>> terms) const
        -> Checked<std::shared_ptr<const SteppedRun>> override {
        const bool fits = terms.size() == inputs.size() && std::ranges::all_of(terms, [](const std::vector<double>& t) {
            return !t.empty() && t.size() <= input_terms && std::ranges::all_of(t, [](double v) { return std::isfinite(v); });
        });
        if (!fits || !(to >= run.now()) || !(to <= run.horizon())) {
            return fail(MathError::domain_error, "one polynomial of degree 0 to 3 for each input, and a time that is not past");
        }
        std::vector<std::pair<std::string, double>> parameters;
        auto input = inputs.begin();
        for (const std::vector<double>& list : terms) {
            for (std::size_t k = 0; k < input_terms; ++k) {
                parameters.emplace_back(input_term(*input, k), k < list.size() ? list[k] : 0.0);
            }
            parameters.emplace_back(input_origin(*input++), run.now());
        }
        auto next = std::make_shared<Stepped>(*this);
        return next->run.assign(parameters)
            .and_then([&] { return to > next->run.now() ? next->run.reach(to) : Checked<void>{}; })
            .transform([&]() -> std::shared_ptr<const SteppedRun> { return next; });
    }
};

}  // namespace

auto SteppedSimulation::start(const Model& model, std::span<const std::string> inputs, double horizon,
                              const SimulationOptions& options) -> Checked<SteppedSimulation> {
    if (!(horizon > 0.0) || !std::isfinite(horizon) || !(options.relative > 0.0) || !(options.absolute > 0.0) || !(options.max_step >= 0.0) || options.dense) {
        return fail(MathError::domain_error, "bad horizon or options");
    }
    return flatten(model)
        .and_then([&](FlatModel flat) { return with_polynomials(std::move(flat), inputs); })
        .and_then([](FlatModel flat) {
            return analyze(flat).and_then([&](Structure structure) { return build(std::move(flat), std::move(structure)); });
        })
        .and_then([](System s) { return initialise(std::move(s)); })
        .and_then([&](System s) {
            auto run = std::make_shared<Stepped>(Run(std::move(s), horizon, options), std::vector<std::string>(inputs.begin(), inputs.end()));
            run->run.silent();
            // Samplers and delays that act at time 0.
            return run->run.prepare().and_then([&] { return run->run.reach(0.0); }).transform([&] { return SteppedSimulation(run); });
        });
}

auto SteppedSimulation::time() const -> double { return run_->time(); }
auto SteppedSimulation::value(std::string_view name) const -> Result<double> { return run_->value(name); }
auto SteppedSimulation::advanced(double to, std::span<const std::vector<double>> inputs) const -> Checked<SteppedSimulation> {
    return run_->advanced(to, inputs).transform([](std::shared_ptr<const detail::SteppedRun> run) { return SteppedSimulation(std::move(run)); });
}

namespace {

auto linear_about(System& s, std::span<const std::string> inputs,
                  std::span<const std::string> outputs) -> Checked<lti::StateSpace> {
    if (!s.flat.delays.empty()) {
        return fail(MathError::not_implemented, "a model with a transport delay is not linearized");
    }
    for (const auto& u : inputs) {
        if (std::ranges::none_of(s.flat.parameters, [&](const auto& p) { return p.first == u; })) {
            return fail(MathError::domain_error, "not a parameter: " + u);
        }
    }
    const auto& z = s.structure.unknowns;
    const auto& x = s.structure.states;
    for (const auto& y : outputs) {
        if (std::ranges::find(z, y) == z.end() && std::ranges::find(x, y) == x.end()) {
            return fail(MathError::domain_error, "not a variable: " + y);
        }
    }
    std::vector<std::string> by = x;
    by.append_range(inputs);
    const std::size_t n = z.size();
    auto fz = lti::zeros(n, n);
    auto fb = lti::zeros(n, by.size());
    std::size_t row = 0;
    // Derivatives on the compiled form, which knows every function the simulation does.
    tape::Builder builder(s.solver.names);
    const auto fill = [&](const Equation& equation, lti::RealMatrix& into,
                          const std::vector<std::string>& names) {
        std::size_t col = 0;
        const auto what = about("no derivative of an equation of " + equation.origin);
        return builder.compile(equation.residual).transform_error(what).and_then(
            [&](tape::Node residual) {
                return each(names, [&](const std::string& name) {
                    return builder.named(name)
                        .and_then([&](tape::Node by) { return builder.derivative(residual, by); })
                        .and_then([&](tape::Node d) { return builder.evaluate(d, s.values); })
                        .transform_error(what)
                        .transform([&](double v) { into(row, col++) = v; });
                });
            });
    };
    return each(s.structure.system,
                [&](const Equation& equation) {
                    return fill(equation, fz, z)
                        .and_then([&] { return fill(equation, fb, by); })
                        .transform([&] { ++row; });
                })
        .and_then([&] {
            // dz = -fz^-1 fb d(x, u). The equations carry their own units, so each row is
            // brought to size one before the solve judges what is zero.
            for (std::size_t i = 0; i < n; ++i) {
                double largest = 0.0;
                for (std::size_t j = 0; j < n; ++j) {
                    largest = std::max(largest, std::abs(fz.at(i, j)));
                }
                if (largest > 0.0) {
                    for (std::size_t j = 0; j < n; ++j) {
                        fz(i, j) /= largest;
                    }
                    for (std::size_t j = 0; j < by.size(); ++j) {
                        fb(i, j) /= largest;
                    }
                }
            }
            return lti::solve(fz, fb).transform_error(
                about("the equations are singular at this point"));
        })
        .and_then([&](const lti::RealMatrix& solved) {
            // The row of d(name) / d(x, u).
            const auto line = [&](const std::string& name) {
                std::vector<double> out(by.size(), 0.0);
                const auto state = std::ranges::find(x, name);
                if (state != x.end()) {
                    out.at(static_cast<std::size_t>(state - x.begin())) = 1.0;
                } else {
                    const auto k = static_cast<std::size_t>(std::ranges::find(z, name) - z.begin());
                    for (std::size_t j = 0; j < by.size(); ++j) {
                        out.at(j) = -solved.at(k, j);
                    }
                }
                return out;
            };
            const std::size_t states = x.size();
            const std::size_t m = inputs.size();
            auto a = lti::zeros(states, states);
            auto b = lti::zeros(states, m);
            auto c = lti::zeros(outputs.size(), states);
            auto d = lti::zeros(outputs.size(), m);
            const auto split = [&](lti::RealMatrix& left, lti::RealMatrix& right, std::size_t i,
                                   const std::vector<double>& values) {
                std::size_t j = 0;
                for (const double v : values) {
                    if (j < states) {
                        left(i, j) = v;
                    } else {
                        right(i, j - states) = v;
                    }
                    ++j;
                }
            };
            std::size_t i = 0;
            for (const auto& name : x) {
                split(a, b, i++, line(name + "'"));
            }
            i = 0;
            for (const auto& name : outputs) {
                split(c, d, i++, line(name));
            }
            return lti::make_state_space(std::move(a), std::move(b), std::move(c), std::move(d))
                .transform_error(about("the linear model is not finite"));
        });
}

}  // namespace

auto linearize(const Model& model, std::span<const std::string> inputs,
               std::span<const std::string> outputs) -> Checked<lti::StateSpace> {
    return start(model).and_then(
        [&](System s) { return linear_about(s, inputs, outputs); });
}

auto linearize_at(const Model& model, std::span<const std::pair<std::string, double>> point,
                  std::span<const std::string> inputs, std::span<const std::string> outputs)
    -> Checked<lti::StateSpace> {
    return start(model).and_then([&](System s) -> Checked<lti::StateSpace> {
        std::vector<double> y;
        for (const auto& name : s.structure.states) {
            y.push_back(value_at(s, name));
        }
        for (const auto& [name, value] : point) {
            const auto found = std::ranges::find(s.structure.states, name);
            if (found == s.structure.states.end() || !std::isfinite(value)) {
                return fail(MathError::domain_error, "not a state: " + name);
            }
            y.at(static_cast<std::size_t>(found - s.structure.states.begin())) = value;
        }
        return at(s, 0.0, y).and_then([&] { return linear_about(s, inputs, outputs); });
    });
}

namespace {

// One Newton step towards x' = 0; true when x is already there.
auto rest_step(System& s, std::vector<double>& y) -> Checked<bool> {
    return at(s, 0.0, y).and_then([&] {
        return run_program(s, s.rates)
            .transform_error(about("the rates cannot be evaluated"))
            .and_then([&](const std::vector<double>& rates) -> Checked<bool> {
                const auto f = std::span(rates).first(y.size());
                const bool there = std::ranges::all_of(
                    f, [](double v) { return std::abs(v) <= 1e-9; });
                if (there) {
                    return true;
                }
                return linear_about(s, {}, {}).and_then([&](const lti::StateSpace& local) {
                    auto right = lti::zeros(y.size(), 1);
                    std::size_t row = 0;
                    for (const double v : f) {
                        right(row++, 0) = -v;
                    }
                    return lti::solve(local.a, right)
                        .transform_error(about("no isolated rest point: the Jacobian is singular"))
                        .transform([&](const lti::RealMatrix& dx) {
                            double moved = 0.0;
                            std::size_t i = 0;
                            for (double& v : y) {
                                moved = std::max(moved, std::abs(dx.at(i, 0)) / (1 + std::abs(v)));
                                v += dx.at(i++, 0);
                            }
                            // Rates that stay above the bound only by rounding.
                            return moved <= 1e-12;
                        });
                });
            });
    });
}

}  // namespace

auto operating_point(const Model& model, std::span<const std::string> inputs,
                     std::span<const std::string> outputs) -> Checked<OperatingPoint> {
    return start(model).and_then([&](System s) -> Checked<OperatingPoint> {
        if (!s.flat.delays.empty()) {
            return fail(MathError::not_implemented, "no rest point with a transport delay");
        }
        std::vector<double> y;
        for (const auto& name : s.structure.states) {
            y.push_back(value_at(s, name));
        }
        Checked<bool> done = false;
        for (int it = 0; it < 50 && done && !*done; ++it) {
            done = rest_step(s, y);
        }
        return std::move(done).and_then([&](bool there) -> Checked<OperatingPoint> {
            if (!there) {
                return fail(MathError::not_converged, "no rest point found");
            }
            return at(s, 0.0, y)
                .and_then([&] { return linear_about(s, inputs, outputs); })
                .transform([&](lti::StateSpace linear) {
                    OperatingPoint out{.states = {}, .linear = std::move(linear)};
                    auto value = y.begin();
                    for (const auto& name : s.structure.states) {
                        out.states.emplace_back(name, *value++);
                    }
                    return out;
                });
        });
    });
}

}  // namespace nimblecas::sim
