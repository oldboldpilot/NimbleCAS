// Composition of models and flattening to equations.
// @author Olumuyiwa Oluwasanmi

module nimblecas.simulation;

import std;
import nimblecas.core;
import nimblecas.symbolic;

namespace nimblecas::sim {

namespace detail {

auto fail(MathError code, std::string message) -> std::unexpected<ModelError> {
    return std::unexpected(ModelError{.code = code, .message = std::move(message)});
}

auto symbols(const Expr& e, std::set<std::string>& into) -> void {
    std::visit(
        [&](const auto& node) {
            using Node = std::decay_t<decltype(node)>;
            if constexpr (std::is_same_v<Node, SymbolNode>) {
                into.insert(node.name);
            } else if constexpr (std::is_same_v<Node, AddNode>) {
                for (const auto& t : node.terms) {
                    symbols(t, into);
                }
            } else if constexpr (std::is_same_v<Node, MulNode>) {
                for (const auto& f : node.factors) {
                    symbols(f, into);
                }
            } else if constexpr (std::is_same_v<Node, PowerNode>) {
                symbols(node.base, into);
                symbols(node.exponent, into);
            } else if constexpr (std::is_same_v<Node, FunctionNode>) {
                for (const auto& a : node.args) {
                    symbols(a, into);
                }
            }
        },
        e.node().value);
}

auto rename(const Expr& e, const std::unordered_map<std::string, std::string>& names) -> Expr {
    std::set<std::string> used;
    symbols(e, used);
    auto out = e;
    for (const auto& name : used) {
        const auto base = name.substr(0, name.find('\''));
        const auto found = names.find(base);
        if (found != names.end()) {
            out = substitute(out, Expr::symbol(name),
                             Expr::symbol(found->second + name.substr(base.size())));
        }
    }
    return out;
}

auto sample_order(const FlatModel& flat, const Structure& structure)
    -> Checked<std::vector<std::size_t>> {
    std::set<std::string> discrete;
    for (const auto& [name, value] : flat.discrete) {
        discrete.insert(name);
    }
    // The discrete variables that each unknown of the equations follows from at one instant.
    std::unordered_map<std::string, std::set<std::string>> follows;
    for (const Block& block : structure.blocks) {
        std::set<std::string> read;
        for (const std::size_t equation : block.equations) {
            symbols(structure.system.at(equation).residual, read);
        }
        std::set<std::string> from;
        for (const std::string& name : read) {
            if (discrete.contains(name)) {
                from.insert(name);
            } else if (const auto found = follows.find(name); found != follows.end()) {
                from.insert(found->second.begin(), found->second.end());
            }
        }
        for (const std::string& unknown : block.unknowns) {
            follows[unknown] = from;
        }
    }
    const std::size_t n = flat.samplers.size();
    std::vector<std::set<std::string>> reads(n);
    for (std::size_t i = 0; i < n; ++i) {
        std::set<std::string> named;
        for (const auto& [target, value] : flat.samplers.at(i).assign) {
            symbols(value, named);
        }
        for (const std::string& name : named) {
            if (const auto found = follows.find(name); found != follows.end()) {
                reads.at(i).insert(found->second.begin(), found->second.end());
            }
        }
    }
    const auto may_meet = [](const Sampler& a, const Sampler& b) {
        if (a.period != b.period) {
            return true;
        }
        const double apart = std::fmod(std::abs(a.offset - b.offset), a.period);
        return std::min(apart, a.period - apart) <= 1e-9 * a.period;
    };
    std::vector<std::vector<std::size_t>> after(n);  // the samplers whose values each one reads
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const Sampler& one = flat.samplers.at(i);
            const Sampler& other = flat.samplers.at(j);
            if (one.stage == other.stage && may_meet(one, other) &&
                std::ranges::any_of(other.assign, [&](const auto& a) {
                    return reads.at(i).contains(a.first);
                })) {
                after.at(i).push_back(j);
            }
        }
    }
    std::vector<std::size_t> level(n, 0);
    std::vector<char> placed(n, 0);
    for (std::size_t left = n; left > 0;) {
        const std::size_t before = left;
        for (std::size_t i = 0; i < n; ++i) {
            if (placed.at(i) != 0 ||
                !std::ranges::all_of(after.at(i),
                                     [&](std::size_t j) { return placed.at(j) != 0; })) {
                continue;
            }
            for (const std::size_t j : after.at(i)) {
                level.at(i) = std::max(level.at(i), level.at(j) + 1);
            }
            placed.at(i) = 1;
            --left;
        }
        if (left == before) {
            std::set<std::string> parts;
            for (std::size_t i = 0; i < n; ++i) {
                if (placed.at(i) == 0) {
                    for (const auto& [target, value] : flat.samplers.at(i).assign) {
                        parts.insert(target.substr(0, target.find('.')));
                    }
                }
            }
            std::string named;
            for (const std::string& part : parts) {
                named += (named.empty() ? "" : ", ") + part;
            }
            return fail(MathError::domain_error,
                        "an algebraic loop between sampled parts, among: " + named);
        }
    }
    return level;
}

}  // namespace detail

namespace {

using detail::fail;

auto physical(Domain d) -> bool { return d != Domain::input && d != Domain::output; }

struct PinAt {
    Pin pin;          // with the full names of its variables
    std::string key;  // "component.pin"
};

struct Gathered {
    FlatModel flat;
    std::vector<PinAt> pins;
    std::unordered_map<std::string, std::size_t> pin_of;
    std::set<std::string> names;
};

using Names = std::unordered_map<std::string, std::string>;  // local to full

// Variables, parameters and discrete variables, which share the component's name space.
auto declare(Gathered& g, const Component& c, Names& renamed) -> Checked<void> {
    const auto one = [&](const std::string& local) -> Checked<void> {
        if (local == "time" || local.find('\'') != std::string::npos ||
            !renamed.emplace(local, c.name + "." + local).second) {
            return fail(MathError::domain_error, c.name + ": bad or repeated name " + local);
        }
        return {};
    };
    const auto valued = [&](std::vector<std::pair<std::string, double>>& into) {
        return [&](const std::pair<std::string, double>& item) {
            return one(item.first).and_then([&]() -> Checked<void> {
                if (!std::isfinite(item.second)) {
                    return fail(MathError::domain_error,
                                c.name + ": the value of " + item.first + " is not finite");
                }
                into.emplace_back(renamed.at(item.first), item.second);
                return {};
            });
        };
    };
    return detail::each(c.variables,
                        [&](const std::string& v) {
                            return one(v).transform(
                                [&] { g.flat.variables.push_back(renamed.at(v)); });
                        })
        .and_then([&] { return detail::each(c.parameters, valued(g.flat.parameters)); })
        .and_then([&] { return detail::each(c.discrete, valued(g.flat.discrete)); })
        .and_then([&] {
            return detail::each(c.delays, [&](const Delay& d) -> Checked<void> {
                if (!(d.tau > 0.0) || !std::isfinite(d.tau)) {
                    return fail(MathError::domain_error, c.name + ": a delay is not positive");
                }
                return valued(g.flat.discrete)({d.variable, d.history});
            });
        });
}

// Every symbol used is declared, and sampled targets are discrete.
auto check(const Component& c, const Names& renamed) -> Checked<void> {
    std::vector<Expr> all = c.equations;
    all.insert(all.end(), {c.stored, c.loss, c.supply});
    for (const auto& event : c.events) {
        if (event.direction < -1 || event.direction > 1) {
            return fail(MathError::domain_error, c.name + ": an event direction is -1, 0 or 1");
        }
        all.push_back(event.when);
        for (const auto& [target, value] : event.assign) {
            all.push_back(value);
            all.push_back(Expr::symbol(target));
        }
    }
    const auto sampled = [&](const Sampler& s) -> Checked<void> {
        if (!(s.period > 0.0) || !(s.offset >= 0.0) || !std::isfinite(s.period + s.offset)) {
            return fail(MathError::domain_error, c.name + ": bad sampling times");
        }
        if (s.stage > 2) {
            return fail(MathError::domain_error, c.name + ": a sampler stage is 0, 1 or 2");
        }
        return detail::each(s.assign, [&](const auto& item) -> Checked<void> {
            if (std::ranges::none_of(c.discrete,
                                     [&](const auto& d) { return d.first == item.first; })) {
                return fail(MathError::domain_error,
                            c.name + ": " + item.first + " is sampled and not discrete");
            }
            all.push_back(item.second);
            return {};
        });
    };
    for (const auto& delay : c.delays) {
        all.push_back(delay.input);
    }
    return detail::each(c.samplers, sampled).and_then([&] {
        return detail::each(all, [&](const Expr& e) -> Checked<void> {
            std::set<std::string> used;
            detail::symbols(e, used);
            for (const auto& s : used) {
                if (s != "time" && !renamed.contains(s.substr(0, s.find('\'')))) {
                    return fail(MathError::domain_error, c.name + ": unknown symbol " + s);
                }
            }
            return {};
        });
    });
}

// The component's equations, events, conditions and powers under the full names.
auto move_in(FlatModel& flat, const Component& c, const Names& renamed) -> void {
    const auto moved = [&](const Expr& e) { return detail::rename(e, renamed); };
    const auto full = [&c](const std::string& local) { return c.name + "." + local; };
    for (const auto& e : c.equations) {
        flat.equations.push_back({.residual = moved(e), .origin = c.name});
    }
    flat.stored = flat.stored.add(moved(c.stored));
    flat.loss = flat.loss.add(moved(c.loss));
    flat.supply = flat.supply.add(moved(c.supply));
    for (auto delay : c.delays) {
        delay.variable = full(delay.variable);
        delay.input = moved(delay.input);
        flat.delays.push_back(std::move(delay));
    }
    for (auto event : c.events) {
        event.when = moved(event.when);
        for (auto& [target, value] : event.assign) {
            target = full(target);
            value = moved(value);
        }
        flat.events.push_back(std::move(event));
        flat.event_origins.push_back(c.name);
    }
    for (auto s : c.samplers) {
        for (auto& [target, value] : s.assign) {
            target = full(target);
            value = moved(value);
        }
        flat.samplers.push_back(std::move(s));
    }
    for (const auto& [n, v] : c.initial) {
        flat.initial.emplace_back(full(n), v);
    }
    for (const auto& [n, v] : c.guesses) {
        flat.guesses.emplace_back(full(n), v);
    }
}

auto add_pins(Gathered& g, const Component& c, const Names& renamed) -> Checked<void> {
    return detail::each(c.pins, [&](const Pin& pin) -> Checked<void> {
        const bool through = physical(pin.domain);
        if (!renamed.contains(pin.across) || (through && !renamed.contains(pin.through))) {
            return fail(MathError::domain_error,
                        c.name + ": pin " + pin.name + " has no such variable");
        }
        auto at = pin;
        at.across = renamed.at(pin.across);
        if (through) {
            at.through = renamed.at(pin.through);
        }
        const auto key = c.name + "." + pin.name;
        if (!g.pin_of.emplace(key, g.pins.size()).second) {
            return fail(MathError::domain_error, c.name + ": two pins named " + pin.name);
        }
        g.pins.push_back({.pin = std::move(at), .key = key});
        return {};
    });
}

auto add_component(Gathered& g, const Component& c) -> Checked<void> {
    if (c.name.empty() || c.name == "time" || c.name.find_first_of(".'") != std::string::npos) {
        return fail(MathError::domain_error, "component name '" + c.name + "' is not allowed");
    }
    if (!g.names.insert(c.name).second) {
        return fail(MathError::domain_error, "two components are named " + c.name);
    }
    Names renamed;
    return declare(g, c, renamed)
        .and_then([&] { return check(c, renamed); })
        .and_then([&] {
            move_in(g.flat, c, renamed);
            return add_pins(g, c, renamed);
        });
}

// The sets of connected pins, each sorted by name and keyed by its first, so that the order of
// the components does not matter.
auto connected_sets(const Model& model, const Gathered& g)
    -> Checked<std::map<std::string, std::pair<std::vector<std::size_t>, bool>>> {
    const auto& pins = g.pins;
    std::vector<std::size_t> parent(pins.size());
    std::ranges::iota(parent, std::size_t{0});
    const auto root = [&](std::size_t i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    };
    std::vector<char> connected(pins.size(), 0);
    const auto join = [&](const std::pair<std::string, std::string>& c) -> Checked<void> {
        const auto a = g.pin_of.find(c.first);
        const auto b = g.pin_of.find(c.second);
        if (a == g.pin_of.end() || b == g.pin_of.end()) {
            return fail(MathError::domain_error, "connection to a pin that does not exist: " +
                                                     (a == g.pin_of.end() ? c.first : c.second));
        }
        const auto one = pins.at(a->second).pin.domain;
        const auto two = pins.at(b->second).pin.domain;
        if (physical(one) != physical(two) || (physical(one) && one != two)) {
            return fail(MathError::domain_error,
                        "connection of different kinds: " + c.first + " and " + c.second);
        }
        connected.at(a->second) = 1;
        connected.at(b->second) = 1;
        parent.at(root(a->second)) = root(b->second);
        return {};
    };
    const auto leave = [&](const std::string& key) -> Checked<void> {
        const auto found = g.pin_of.find(key);
        if (found == g.pin_of.end() || !physical(pins.at(found->second).pin.domain) ||
            connected.at(found->second) != 0) {
            return fail(MathError::domain_error, "pin " + key + " cannot be left open");
        }
        connected.at(found->second) = 1;
        return {};
    };
    return detail::each(model.connections, join)
        .and_then([&] { return detail::each(model.open, leave); })
        .transform([&] {
            std::map<std::size_t, std::vector<std::size_t>> by_root;
            for (std::size_t i = 0; i < pins.size(); ++i) {
                by_root[root(i)].push_back(i);
            }
            std::map<std::string, std::pair<std::vector<std::size_t>, bool>> sets;
            for (auto& [r, members] : by_root) {
                std::ranges::sort(members, {}, [&](std::size_t i) { return pins[i].key; });
                const auto first = members.front();
                const bool used = connected.at(first) != 0;
                sets.emplace(pins.at(first).key, std::pair{std::move(members), used});
            }
            return sets;
        });
}

// The equations of one set: equal across and flows that sum to zero, or one output to inputs.
auto equations_of(Gathered& g, const std::vector<std::size_t>& members, bool used) -> Checked<void> {
    const auto& first = g.pins.at(members.front());
    if (!used) {
        if (first.pin.domain == Domain::output) {
            return {};
        }
        return fail(MathError::domain_error,
                    "pin " + first.key + " is not connected" +
                        (physical(first.pin.domain) ? " (add it to open if that is meant)" : ""));
    }
    const auto origin = "connection at " + first.key;
    const auto equal = [&](std::size_t i, std::size_t j) {
        g.flat.equations.push_back(
            {.residual = Expr::symbol(g.pins.at(i).pin.across)
                             .add(Expr::integer(-1).mul(Expr::symbol(g.pins.at(j).pin.across))),
             .origin = origin});
    };
    if (physical(first.pin.domain)) {
        std::vector<Expr> flows;
        for (const std::size_t i : members) {
            flows.push_back(Expr::symbol(g.pins.at(i).pin.through));
            if (i != members.front()) {
                equal(i, members.front());
            }
        }
        g.flat.equations.push_back({.residual = Expr::sum(std::move(flows)), .origin = origin});
        return {};
    }
    std::vector<std::size_t> writers;
    std::ranges::copy_if(members, std::back_inserter(writers), [&](std::size_t i) {
        return g.pins[i].pin.domain == Domain::output;
    });
    if (writers.size() != 1) {
        return fail(MathError::domain_error,
                    writers.empty() ? "signal at " + first.key + " has no output"
                                    : "outputs " + g.pins.at(writers[0]).key + " and " +
                                          g.pins.at(writers[1]).key + " are joined");
    }
    for (const std::size_t i : members) {
        if (i != writers.front()) {
            equal(i, writers.front());
        }
    }
    return {};
}

}  // namespace

auto der(const Expr& u) -> Expr {
    std::set<std::string> used;
    detail::symbols(u, used);
    const bool symbol = std::holds_alternative<SymbolNode>(u.node().value);
    return Expr::symbol((symbol ? *used.begin() : u.to_string()) + "'");
}

auto time_symbol() -> Expr { return Expr::symbol("time"); }

auto include(Model model, const Model& part, std::string_view prefix) -> Model {
    const auto named = [prefix](const std::string& s) { return std::string(prefix) + "_" + s; };
    for (auto c : part.components) {
        c.name = named(c.name);
        model.components.push_back(std::move(c));
    }
    for (const auto& [a, b] : part.connections) {
        model.connections.emplace_back(named(a), named(b));
    }
    for (const auto& pin : part.open) {
        model.open.push_back(named(pin));
    }
    return model;
}

auto flatten(const Model& model) -> Checked<FlatModel> {
    Gathered g;
    return detail::each(model.components,
                        [&](const Component& c) { return add_component(g, c); })
        .and_then([&] { return connected_sets(model, g); })
        .and_then([&](const auto& sets) {
            return detail::each(sets, [&](const auto& set) {
                return equations_of(g, set.second.first, set.second.second);
            });
        })
        .transform([&] { return std::move(g.flat); });
}

}  // namespace nimblecas::sim
