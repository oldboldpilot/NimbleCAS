// Solution of the equations at an instant, simulation with events and sampled parts, and
// linearization.
// @author Olumuyiwa Oluwasanmi

module nimblecas.simulation;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.odesolve;
import nimblecas.linear_systems;

namespace nimblecas::sim {

namespace detail {

auto prepare(const Structure& s) -> Checked<Solver> {
    Solver out;
    return each(s.blocks,
                [&](const Block& block) {
                    Solver::Prepared p{
                        .residual = {}, .jacobian = {}, .unknowns = block.unknowns, .origins = {}};
                    std::set<std::string> origins;
                    return each(block.equations,
                                [&](std::size_t e) {
                                    const auto& equation = s.system.at(e);
                                    p.residual.push_back(equation.residual);
                                    origins.insert(equation.origin);
                                    std::vector<Expr> row;
                                    return each(block.unknowns,
                                                [&](const std::string& u) {
                                                    return differentiate(equation.residual, u)
                                                        .transform_error(about(
                                                            "cannot differentiate an equation of " +
                                                            equation.origin))
                                                        .transform([&](Expr d) {
                                                            row.push_back(std::move(d));
                                                        });
                                                })
                                        .transform(
                                            [&] { p.jacobian.push_back(std::move(row)); });
                                })
                        .transform([&] {
                            for (const auto& o : origins) {
                                p.origins += (p.origins.empty() ? "" : ", ") + o;
                            }
                            out.blocks.push_back(std::move(p));
                        });
                })
        .transform([&] { return std::move(out); });
}

namespace {

auto evaluated(const Expr& e, const Values& values, const std::string& origins) -> Checked<double> {
    return eval_double(e, values)
        .and_then([](double v) -> Result<double> {
            if (!std::isfinite(v)) {
                return make_error<double>(MathError::undefined_value);
            }
            return v;
        })
        .transform_error(about("an equation of " + origins + " has no value or no derivative"));
}

// One Newton step on a block; true when it was small enough to stop.
auto newton(const Solver::Prepared& block, Values& values) -> Checked<bool> {
    const std::size_t n = block.unknowns.size();
    auto rhs = lti::zeros(n, 1);
    auto jacobian = lti::zeros(n, n);
    std::size_t row = 0;
    std::size_t entry = 0;
    return each(block.residual,
                [&](const Expr& e) {
                    return evaluated(e, values, block.origins).transform([&](double v) {
                        rhs.ref(row++, 0) = -v;
                    });
                })
        .and_then([&] {
            return each(block.jacobian, [&](const std::vector<Expr>& line) {
                return each(line, [&](const Expr& e) {
                    return evaluated(e, values, block.origins).transform([&](double v) {
                        jacobian.values.at(entry++) = v;
                    });
                });
            });
        })
        .and_then([&] {
            return lti::solve(jacobian, rhs)
                .transform_error([&](MathError) {
                    return ModelError{.code = MathError::domain_error,
                                      .message = "singular equations in " + block.origins};
                });
        })
        .and_then([&](const lti::RealMatrix& step) -> Checked<bool> {
            bool done = true;
            auto d = step.values.begin();
            for (const auto& u : block.unknowns) {
                double& v = values.at(u);
                v += *d;
                done = done && std::abs(*d) <= 1e-10 * (1.0 + std::abs(v));
                ++d;
                if (!std::isfinite(v)) {
                    return fail(MathError::not_converged,
                                "the equations of " + block.origins + " diverge");
                }
            }
            return done;
        });
}

}  // namespace

auto solve(const Solver& solver, Values& values) -> Checked<void> {
    return each(solver.blocks, [&](const Solver::Prepared& block) -> Checked<void> {
        Checked<bool> done = false;
        for (int it = 0; it < 60 && done && !*done; ++it) {
            done = newton(block, values);
        }
        return std::move(done).and_then([&](bool ok) -> Checked<void> {
            if (!ok) {
                return fail(MathError::not_converged,
                            "the equations of " + block.origins + " do not converge");
            }
            return {};
        });
    });
}

}  // namespace detail

namespace {

using detail::about;
using detail::each;
using detail::fail;
using detail::Values;

struct System {
    FlatModel flat;
    Structure structure;
    detail::Solver solver;
    Values values;  // time, parameters, discrete, states and the last solution
};

auto initialise(System out) -> Checked<System> {
    out.values.emplace("time", 0.0);
    for (const auto& [k, v] : out.flat.parameters) {
        out.values.insert_or_assign(k, v);
    }
    for (const auto& [k, v] : out.flat.discrete) {
        out.values.insert_or_assign(k, v);
    }
    for (const auto& name : out.structure.states) {
        out.values.emplace(name, 0.0);
    }
    for (const auto& name : out.structure.unknowns) {
        out.values.emplace(name, 0.0);
    }
    for (const auto& [k, v] : out.flat.guesses) {
        out.values.insert_or_assign(k, v);
    }
    for (const auto& [k, v] : out.flat.initial) {
        out.values.insert_or_assign(k, v);
    }
    return detail::solve(out.solver, out.values)
        .and_then([&] {
            return each(out.flat.initial, [&](const auto& condition) -> Checked<void> {
                const auto& [k, v] = condition;
                const auto found = out.values.find(k);
                if (found != out.values.end() &&
                    std::abs(found->second - v) > 1e-6 * (1.0 + std::abs(v))) {
                    return fail(MathError::domain_error,
                                std::format("inconsistent initial value of {}: the equations give {}",
                                            k, found->second));
                }
                return {};
            });
        })
        .transform([&] { return std::move(out); });
}

auto build(const Model& model) -> Checked<System> {
    return flatten(model)
        .and_then([](FlatModel flat) {
            return analyze(flat).and_then([&](Structure structure) {
                return detail::prepare(structure).transform([&](detail::Solver solver) {
                    return System{.flat = std::move(flat), .structure = std::move(structure),
                                  .solver = std::move(solver), .values = {}};
                });
            });
        })
        .and_then([](System s) { return initialise(std::move(s)); });
}

// Sets time and states, and solves for the rest.
auto at(System& s, double t, std::span<const double> y) -> Checked<void> {
    s.values.at("time") = t;
    auto value = y.begin();
    for (const auto& name : s.structure.states) {
        s.values.at(name) = *value++;
    }
    return detail::solve(s.solver, s.values);
}

auto value_of(const Expr& e, const Values& values) -> Result<double> {
    return eval_double(e, values).and_then([](double v) -> Result<double> {
        if (!std::isfinite(v)) {
            return make_error<double>(MathError::undefined_value);
        }
        return v;
    });
}

auto assign(const System& s, const std::vector<std::pair<std::string, Expr>>& list, Values& next)
    -> Checked<void> {
    return each(list, [&](const auto& item) {
        return value_of(item.second, s.values)
            .transform_error(about("no value to assign to " + item.first))
            .transform([&](double v) { next[item.first] = v; });
    });
}

// One simulation run: the state of the integration and what has been recorded.
class Run {
public:
    Run(System system, double end, const SimulationOptions& options)
        : s_(std::move(system)), end_(end), options_(options),
          states_(s_.structure.states.size()), ticks_(s_.flat.samplers.size(), 0) {
        out_.structure = s_.structure;
        out_.names = s_.structure.states;
        out_.names.append_range(s_.structure.unknowns);
        for (const auto& [k, v] : s_.flat.discrete) {
            out_.names.push_back(k);
        }
        // The states, then the energies supplied and lost.
        for (const auto& name : s_.structure.states) {
            y_.push_back(s_.values.at(name));
        }
        y_.push_back(0.0);
        y_.push_back(0.0);
    }

    auto go() -> Checked<Trajectory> {
        auto more = targets_exist().transform([] { return true; });
        while (more && *more) {
            more = step();
        }
        return std::move(more).transform([&](bool) { return std::move(out_); });
    }

private:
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

    auto here() -> Checked<void> { return at(s_, now_, std::span(y_).first(states_)); }

    auto close() const -> double { return 1e-12 * end_; }

    auto tick_time(std::size_t i) const -> double {
        const auto& sampler = s_.flat.samplers.at(i);
        return sampler.offset + static_cast<double>(ticks_.at(i)) * sampler.period;
    }

    auto sample_time() const -> double {
        return sample_ + 1 == options_.samples ? end_
                                               : end_ * static_cast<double>(sample_) /
                                                     static_cast<double>(options_.samples - 1);
    }

    auto record(double t) -> Checked<void> {
        return at(s_, t, std::span(y_).first(states_)).transform([&] {
            std::vector<double> row;
            for (const auto& name : out_.names) {
                row.push_back(s_.values.at(name));
            }
            out_.times.push_back(t);
            out_.values.push_back(std::move(row));
            out_.stored.push_back(value_of(s_.flat.stored, s_.values)
                                      .value_or(std::numeric_limits<double>::quiet_NaN()));
            out_.supplied.push_back(y_.at(states_));
            out_.lost.push_back(y_.at(states_ + 1));
            ++sample_;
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
        return here()
            .and_then([&] {
                return each(std::views::iota(0, 3), [&](int stage) {
                    Values next;
                    return each(due_now,
                                [&](std::size_t i) -> Checked<void> {
                                    const auto& sampler = s_.flat.samplers.at(i);
                                    if (sampler.stage != stage) {
                                        return {};
                                    }
                                    return assign(s_, sampler.assign, next);
                                })
                        .and_then([&] {
                            for (const auto& [k, v] : next) {
                                s_.values.at(k) = v;
                            }
                            return here();
                        });
                });
            })
            .transform([&] {
                for (const std::size_t i : due_now) {
                    ++ticks_.at(i);
                }
            });
    }

    auto due() -> Checked<void> {
        Checked<void> out;
        while (out && sample_ < options_.samples && sample_time() <= now_ + close()) {
            out = record(sample_time());
        }
        return out;
    }

    // Integrates to the next sampling instant, event or the end.
    auto integrate() -> Checked<OdeSolution> {
        double stop = end_;
        for (std::size_t i = 0; i < ticks_.size(); ++i) {
            stop = std::min(stop, tick_time(i));
        }
        // The solver takes numerical errors; the message of the model goes round it.
        std::optional<ModelError> problem;
        const auto reported = [&problem](ModelError e) {
            problem = e;
            return e.code;
        };
        const OdeRhs rhs = [&](double t, std::span<const double> state,
                               std::span<double> rate) -> Result<void> {
            return at(s_, t, state.first(states_))
                .transform_error(reported)
                .and_then([&]() -> Result<void> {
                    auto r = rate.begin();
                    for (const auto& name : s_.structure.states) {
                        *r++ = s_.values.at(name + "'");
                    }
                    return value_of(s_.flat.supply, s_.values).and_then([&](double supply) {
                        return value_of(s_.flat.loss, s_.values).transform([&](double loss) {
                            *r++ = supply;
                            *r = loss;
                        });
                    });
                });
        };
        OdeOptions solver;
        solver.method = OdeMethod::automatic;
        solver.relative = options_.relative;
        solver.absolute = options_.absolute;
        solver.max_steps = 1'000'000;
        for (const auto& event : s_.flat.events) {
            solver.events.push_back(OdeEvent{
                .g = [this, &reported, &event](double t, std::span<const double> state)
                    -> Result<double> {
                    return at(s_, t, state.first(states_))
                        .transform_error(reported)
                        .and_then([&] { return value_of(event.when, s_.values); });
                },
                .direction = event.direction,
                .terminal = true});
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
        const bool event = solved.stop_reason() == OdeStop::terminal_event;
        const double before = now_;
        now_ = reached;
        if (!event) {
            return {};
        }
        Values next;
        std::string origin;
        return here()
            .and_then([&] {
                return each(solved.events(), [&](const OdeEventRecord& hit) {
                    origin = s_.flat.event_origins.at(hit.event);
                    out_.events.push_back({.time = reached, .origin = origin});
                    return assign(s_, s_.flat.events.at(hit.event).assign, next);
                });
            })
            .and_then([&]() -> Checked<void> {
                piled_ = reached - before <= 1e-9 * end_ ? piled_ + 1 : 0;
                if (++events_ > options_.max_events || piled_ > 20) {
                    return fail(MathError::not_converged, "chattering: events of " + origin +
                                                              " pile up at t = " +
                                                              std::to_string(reached));
                }
                for (const auto& [k, v] : next) {
                    s_.values.at(k) = v;
                    const auto state = std::ranges::find(s_.structure.states, k);
                    if (state != s_.structure.states.end()) {
                        y_.at(static_cast<std::size_t>(state - s_.structure.states.begin())) = v;
                    }
                }
                return {};
            });
    }

    // false when the end is reached.
    auto step() -> Checked<bool> {
        return sampled().and_then([&] { return due(); }).and_then([&]() -> Checked<bool> {
            if (now_ >= end_ - close()) {
                return false;
            }
            return integrate()
                .and_then([&](const OdeSolution& solved) {
                    return dense(solved).and_then([&] { return fire(solved); });
                })
                .transform([] { return true; });
        });
    }

    System s_;
    double end_;
    SimulationOptions options_;
    std::size_t states_;
    std::vector<std::size_t> ticks_;
    Trajectory out_;
    std::vector<double> y_;
    double now_ = 0.0;
    std::size_t sample_ = 0;
    std::size_t events_ = 0;
    std::size_t piled_ = 0;
};

}  // namespace

auto simulate(const Model& model, double end, const SimulationOptions& options)
    -> Checked<Trajectory> {
    if (!(end > 0.0) || !std::isfinite(end) || options.samples < 2 || options.samples > 1'000'000 ||
        !(options.relative > 0.0) || !(options.absolute > 0.0)) {
        return fail(MathError::domain_error, "bad end time or options");
    }
    return build(model).and_then(
        [&](System s) { return Run(std::move(s), end, options).go(); });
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

namespace {

auto linear_about(System& s, std::span<const std::string> inputs,
                  std::span<const std::string> outputs) -> Checked<lti::StateSpace> {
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
    const auto fill = [&](const Equation& equation, lti::RealMatrix& into,
                          const std::vector<std::string>& names) {
        std::size_t col = 0;
        return each(names, [&](const std::string& name) {
            return differentiate(equation.residual, name)
                .and_then([&](const Expr& d) { return value_of(d, s.values); })
                .transform_error(about("no derivative of an equation of " + equation.origin))
                .transform([&](double v) { into.ref(row, col++) = v; });
        });
    };
    return each(s.structure.system,
                [&](const Equation& equation) {
                    return fill(equation, fz, z)
                        .and_then([&] { return fill(equation, fb, by); })
                        .transform([&] { ++row; });
                })
        .and_then([&] {
            // dz = -fz^-1 fb d(x, u)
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
                        left.ref(i, j) = v;
                    } else {
                        right.ref(i, j - states) = v;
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
    return build(model).and_then(
        [&](System s) { return linear_about(s, inputs, outputs); });
}

}  // namespace nimblecas::sim
