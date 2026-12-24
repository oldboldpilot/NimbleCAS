// @author Olumuyiwa Oluwasanmi

module nimblecas.blocks;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.linear_systems;
import nimblecas.simulation;
import nimblecas.reader;
import nimblecas.evalnum;
import nimblecas.optimize;

namespace nimblecas::sim {

namespace {

auto s(std::string_view name) -> Expr { return Expr::symbol(std::string(name)); }
auto num(double v) -> Expr { return Expr::real(v); }
auto minus(const Expr& a, const Expr& b) -> Expr { return a.add(Expr::integer(-1).mul(b)); }
auto call(const std::string& f, const Expr& a) -> Expr { return Expr::apply(f, {a}); }
auto call(const std::string& f, const Expr& a, const Expr& b) -> Expr {
    return Expr::apply(f, {a, b});
}

auto failed(std::string message) -> std::unexpected<ModelError> {
    return std::unexpected(
        ModelError{.code = MathError::domain_error, .message = std::move(message)});
}

auto identifier(std::string_view name) -> bool {
    const auto word = [](char c) {
        return std::isalnum(static_cast<unsigned char>(c)) != 0 || c == '_';
    };
    return !name.empty() && std::isdigit(static_cast<unsigned char>(name.front())) == 0 &&
           std::ranges::all_of(name, word) && name != "time";
}

// Names that are usable and all different.
auto distinct(const std::vector<std::string>& names) -> bool {
    std::set<std::string> seen;
    return std::ranges::all_of(names, [&](const std::string& n) {
        return identifier(n) && seen.insert(n).second;
    });
}

auto signal_in(Component& c, const std::string& name) -> Expr {
    c.variables.push_back(name);
    c.pins.push_back({name, Domain::input, name, ""});
    return s(name);
}

auto signal_out(Component& c, const std::string& pin, const std::string& variable) -> Expr {
    c.variables.push_back(variable);
    c.pins.push_back({pin, Domain::output, variable, ""});
    return s(variable);
}

// --- Charts ----------------------------------------------------------------------------------

// The state and those that contain it, outermost first.
auto path_to(const Region& r, std::size_t state) -> std::vector<std::size_t> {
    std::vector<std::size_t> out;
    for (std::size_t k = state; k != no_state; k = r.states.at(k).parent) {
        out.push_back(k);
    }
    std::ranges::reverse(out);
    return out;
}

auto has_children(const Region& r, std::size_t state) -> bool {
    return std::ranges::any_of(r.states,
                               [&](const ChartState& s) { return s.parent == state; });
}

// The state without children reached by entering `state`.
auto leaf_of(const Region& r, std::size_t state) -> std::size_t {
    while (has_children(r, state)) {
        state = r.states.at(state).initial;
    }
    return state;
}

auto usable(const Region& r, const std::set<std::string>& memory) -> bool {
    const std::size_t n = r.states.size();
    if (n == 0 || n > 64 || r.transitions.size() > 256 || r.initial >= n ||
        r.states.at(r.initial).parent != no_state) {
        return false;
    }
    const auto known = [&](const std::vector<Action>& actions) {
        return std::ranges::all_of(actions,
                                   [&](const Action& a) { return memory.contains(a.first); });
    };
    std::size_t k = 0;
    for (const ChartState& state : r.states) {
        if (state.parent != no_state && state.parent >= k) {
            return false;
        }
        if (has_children(r, k) &&
            (state.initial >= n || r.states.at(state.initial).parent != k)) {
            return false;
        }
        if (!known(state.entry) || !known(state.during) || !known(state.exit)) {
            return false;
        }
        ++k;
    }
    return std::ranges::all_of(r.transitions, [&](const ChartTransition& t) {
        return t.from < n && t.to < n && known(t.actions);
    });
}

// The assignments of one run of a region, on flags that are exactly 0 or 1.
auto run_region(Component& c, Sampler& sampler, const Region& r, std::size_t number) -> void {
    const Expr leaf = s(r.name);
    const Expr started = s("started");
    const std::size_t n = r.states.size();
    const auto one_less = [](const Expr& e) { return minus(num(1.0), e); };
    const auto held = [&](const std::string& name, const Expr& value) {
        c.discrete.emplace_back(name, 0.0);
        sampler.assign.emplace_back(name, value);
        return s(name);
    };
    const auto act = [&](const std::vector<Action>& actions, const Expr& when) {
        for (const auto& [target, value] : actions) {
            sampler.assign.emplace_back(target,
                                        when.mul(value).add(one_less(when).mul(s(target))));
        }
    };
    const std::string prefix = "chart_r" + std::to_string(number) + "_";
    // active(k): the sum over the leaves inside k of "the leaf is it".
    std::vector<Expr> active;
    for (std::size_t k = 0; k < n; ++k) {
        Expr sum = num(0.0);
        for (std::size_t at = 0; at < n; ++at) {
            const auto path = path_to(r, at);
            if (!has_children(r, at) && std::ranges::contains(path, k)) {
                const auto away = call("abs", minus(leaf, num(static_cast<double>(at))));
                sum = sum.add(call("max", num(0.0), one_less(away)));
            }
        }
        active.push_back(sum);
    }
    // Outer sources first.
    std::vector<std::size_t> order(r.transitions.size());
    std::ranges::iota(order, std::size_t{0});
    std::ranges::stable_sort(order, {}, [&](std::size_t i) {
        return path_to(r, r.transitions.at(i).from).size();
    });
    const Expr done = held(prefix + "done", num(0.0));
    sampler.assign.emplace_back(prefix + "done", num(0.0));
    std::vector<Expr> flags;
    std::vector<std::size_t> over;  // per flag, the state that contains both ends, or none
    for (const std::size_t i : order) {
        const ChartTransition& t = r.transitions.at(i);
        const auto positive = call("max", num(0.0), call("sign", t.guard));
        const Expr flag = held(prefix + "t" + std::to_string(i),
                               started.mul(active.at(t.from)).mul(positive).mul(one_less(done)));
        sampler.assign.emplace_back(prefix + "done", done.add(flag));
        flags.push_back(flag);
        const auto from = path_to(r, t.from);
        const auto to = path_to(r, t.to);
        std::size_t common = no_state;
        auto a = from.begin();
        auto b = to.begin();
        while (a != from.end() && b != to.end() && *a == *b && *a != t.from && *a != t.to) {
            common = *a;
            ++a;
            ++b;
        }
        over.push_back(common);
    }
    // States by depth.
    std::vector<std::size_t> by_depth(n);
    std::ranges::iota(by_depth, std::size_t{0});
    std::ranges::stable_sort(by_depth, {},
                             [&](std::size_t k) { return path_to(r, k).size(); });
    const auto inside = [&](std::size_t state, std::size_t container) {
        const auto path = path_to(r, state);
        return container == no_state || (state != container && std::ranges::contains(path, container));
    };
    for (const std::size_t k : by_depth | std::views::reverse) {
        if (r.states.at(k).exit.empty()) {
            continue;
        }
        Expr leaving = num(0.0);
        auto common = over.begin();
        for (const Expr& flag : flags) {
            if (inside(k, *common++)) {
                leaving = leaving.add(flag);
            }
        }
        act(r.states.at(k).exit, held(prefix + "x" + std::to_string(k), leaving.mul(active.at(k))));
    }
    std::size_t f = 0;
    for (const std::size_t i : order) {
        act(r.transitions.at(i).actions, flags.at(f++));
    }
    const auto first_path = path_to(r, leaf_of(r, r.initial));
    for (const std::size_t k : by_depth) {
        if (r.states.at(k).entry.empty()) {
            continue;
        }
        Expr entering = std::ranges::contains(first_path, k) ? one_less(started) : num(0.0);
        for (std::size_t at = 0; at < order.size(); ++at) {
            const ChartTransition& t = r.transitions.at(order.at(at));
            const auto path = path_to(r, leaf_of(r, t.to));
            if (inside(k, over.at(at)) && std::ranges::contains(path, k)) {
                entering = entering.add(flags.at(at));
            }
        }
        act(r.states.at(k).entry, held(prefix + "e" + std::to_string(k), entering));
    }
    for (const std::size_t k : by_depth) {
        if (!r.states.at(k).during.empty()) {
            act(r.states.at(k).during,
                held(prefix + "d" + std::to_string(k),
                     started.mul(one_less(done)).mul(active.at(k))));
        }
    }
    Expr next = one_less(done).mul(leaf);
    std::size_t at = 0;
    for (const std::size_t i : order) {
        const auto target = leaf_of(r, r.transitions.at(i).to);
        next = next.add(flags.at(at++).mul(num(static_cast<double>(target))));
    }
    sampler.assign.emplace_back(r.name, next);
}

auto usable(const FixedFormat& f) -> bool {
    return f.bits >= 1 && f.bits <= 52 && f.fraction >= -52 && f.fraction <= 52;
}

struct Range {
    double low = 0.0;
    double high = 0.0;
    double count = 0.0;
};

auto range_of(const FixedFormat& f) -> Range {
    const double count = std::ldexp(1.0, static_cast<int>(f.bits));
    const double low = f.is_signed ? -count / 2.0 : 0.0;
    return {.low = low, .high = low + count - 1.0, .count = count};
}

}  // namespace

auto lookup(const std::vector<double>& points, const std::vector<double>& values, const Expr& x)
    -> Result<Expr> {
    const auto finite = [](double v) { return std::isfinite(v); };
    if (points.size() < 2 || points.size() > 1000 || values.size() != points.size() ||
        !std::ranges::all_of(points, finite) || !std::ranges::all_of(values, finite) ||
        std::ranges::adjacent_find(points, std::greater_equal{}) != points.end()) {
        return make_error<Expr>(MathError::domain_error);
    }
    // Each segment adds its slope times how far x has gone into it.
    std::vector<Expr> terms{num(values.front())};
    for (std::size_t k = 1; k < points.size(); ++k) {
        const double left = points.at(k - 1);
        const double right = points.at(k);
        const double slope = (values.at(k) - values.at(k - 1)) / (right - left);
        const auto inside = call("min", call("max", x, num(left)), num(right));
        terms.push_back(num(slope).mul(minus(inside, num(left))));
    }
    return Expr::sum(std::move(terms));
}

auto lookup_block(std::string name, const std::vector<double>& points,
                  const std::vector<double>& values) -> Result<Component> {
    return lookup(points, values, s("u")).transform([&](const Expr& of_u) {
        return function_block(std::move(name), of_u);
    });
}

auto quantize(double v, const FixedFormat& format) -> Result<double> {
    if (!usable(format) || !std::isfinite(v)) {
        return make_error<double>(MathError::domain_error);
    }
    const auto r = range_of(format);
    const double scaled = std::ldexp(v, format.fraction);
    // floor(scaled + 1/2) would round the sum first.
    double n = std::floor(scaled);
    if (format.rounding == Rounding::nearest && scaled - n >= 0.5) {
        n += 1.0;
    }
    if (format.overflow == Overflow::saturate) {
        n = std::clamp(n, r.low, r.high);
    } else {
        if (!(std::abs(scaled) < std::ldexp(1.0, 52))) {
            return make_error<double>(MathError::overflow);
        }
        n -= r.count * std::floor((n - r.low) / r.count);
    }
    return std::ldexp(n, -format.fraction);
}

auto quantized(const Expr& u, const FixedFormat& format) -> Result<Expr> {
    if (!usable(format)) {
        return make_error<Expr>(MathError::domain_error);
    }
    const auto r = range_of(format);
    const auto scaled = num(std::ldexp(1.0, format.fraction)).mul(u);
    auto n = call("floor", scaled);
    if (format.rounding == Rounding::nearest) {
        // One more when the part cut off is a half or more.
        const auto half = call("sign", minus(minus(scaled, n), num(0.5)));
        n = n.add(call("min", num(1.0), half.add(num(1.0))));
    }
    if (format.overflow == Overflow::saturate) {
        n = call("min", call("max", n, num(r.low)), num(r.high));
    } else {
        const auto turns = call("floor", num(1.0 / r.count).mul(minus(n, num(r.low))));
        n = minus(n, num(r.count).mul(turns));
    }
    return num(std::ldexp(1.0, -format.fraction)).mul(n);
}

auto quantizer(std::string name, const FixedFormat& format, double period) -> Result<Component> {
    if (!(period > 0.0) || !std::isfinite(period)) {
        return make_error<Component>(MathError::domain_error);
    }
    return quantized(s("u"), format).transform([&](const Expr& of_u) {
        return sampled_block(std::move(name), of_u, period);
    });
}

auto discrete_block(std::string name, const lti::StateSpace& system, double offset)
    -> Result<Component> {
    const auto none = [](const std::vector<double>& d) {
        return std::ranges::all_of(d, [](double v) { return v == 0.0; });
    };
    return lti::validate(system).and_then([&]() -> Result<Component> {
        const std::size_t m = system.b.cols();
        const std::size_t p = system.c.rows();
        if (!(system.dt > 0.0) || !std::isfinite(system.dt) || m < 1 || m > 64 || p < 1 ||
            p > 64 || !none(system.input_delay) || !none(system.output_delay) ||
            !(offset >= 0.0) || !std::isfinite(offset)) {
            return make_error<Component>(MathError::domain_error);
        }
        const auto port = [](char kind, std::size_t i, std::size_t count) {
            return count == 1 ? std::string(1, kind) : std::format("{}{}", kind, i + 1);
        };
        const auto kept = [p](std::size_t k) {
            return p == 1 ? std::string("out") : std::format("out{}", k + 1);
        };
        Component c;
        c.name = std::move(name);
        std::vector<Expr> u;
        for (std::size_t j = 0; j < m; ++j) {
            u.push_back(signal_in(c, port('u', j, m)));
        }
        for (std::size_t k = 0; k < p; ++k) {
            const auto y = signal_out(c, port('y', k, p), port('y', k, p));
            c.discrete.emplace_back(kept(k), 0.0);
            c.equations.push_back(minus(y, s(kept(k))));
        }
        const std::size_t n = system.a.rows();
        const auto at = [](char kind, std::size_t i) { return std::format("{}{}", kind, i); };
        Sampler turn{.period = system.dt, .offset = offset, .assign = {}, .stage = 0};
        Sampler next{.period = system.dt, .offset = offset, .assign = {}, .stage = 2};
        for (std::size_t i = 0; i < n; ++i) {
            c.discrete.emplace_back(at('x', i), 0.0);
            c.discrete.emplace_back(at('n', i), 0.0);
            turn.assign.emplace_back(at('x', i), s(at('n', i)));
            std::vector<Expr> terms{Expr::integer(0)};
            for (std::size_t j = 0; j < m; ++j) {
                terms.push_back(num(system.b.at(i, j)).mul(u.at(j)));
            }
            for (std::size_t j = 0; j < n; ++j) {
                terms.push_back(num(system.a.at(i, j)).mul(s(at('x', j))));
            }
            next.assign.emplace_back(at('n', i), Expr::sum(std::move(terms)));
        }
        // An output without feedthrough comes with the state that is about to be taken. Each
        // with it has a sampler of its own, so that it waits only for what it reads.
        std::vector<Sampler> through;
        for (std::size_t k = 0; k < p; ++k) {
            bool direct = false;
            for (std::size_t j = 0; j < m; ++j) {
                direct = direct || system.d.at(k, j) != 0.0;
            }
            std::vector<Expr> terms{Expr::integer(0)};
            for (std::size_t j = 0; j < n; ++j) {
                terms.push_back(num(system.c.at(k, j)).mul(s(at(direct ? 'x' : 'n', j))));
            }
            for (std::size_t j = 0; j < m; ++j) {
                if (system.d.at(k, j) != 0.0) {
                    terms.push_back(num(system.d.at(k, j)).mul(u.at(j)));
                }
            }
            if (direct) {
                through.push_back({.period = system.dt, .offset = offset,
                                   .assign = {{kept(k), Expr::sum(std::move(terms))}},
                                   .stage = 1});
            } else {
                turn.assign.emplace_back(kept(k), Expr::sum(std::move(terms)));
            }
        }
        c.samplers.push_back(std::move(turn));
        c.samplers.append_range(std::move(through));
        c.samplers.push_back(std::move(next));
        return c;
    });
}

auto rate_limiter(std::string name, double rising, double falling, double time, double y0)
    -> Result<Component> {
    const auto positive = [](double v) { return v > 0.0 && std::isfinite(v); };
    if (!positive(rising) || !positive(falling) || !positive(time) || !std::isfinite(y0)) {
        return make_error<Component>(MathError::domain_error);
    }
    Component c;
    c.name = std::move(name);
    const auto u = signal_in(c, "u");
    const auto y = signal_out(c, "y", "y");
    const auto wanted = minus(u, y).mul(num(1.0 / time));
    c.equations = {minus(der(y), call("max", num(-falling), call("min", num(rising), wanted)))};
    c.initial = {{"y", y0}};
    // The rate has a corner where a limit is met or left: the integration starts afresh there,
    // because a step taken across it can pass the error test and be wrong.
    c.events = {{.when = minus(wanted, num(rising)), .direction = 0, .assign = {}},
                {.when = wanted.add(num(falling)), .direction = 0, .assign = {}}};
    return c;
}

auto backlash(std::string name, double width, double period, double y0) -> Result<Component> {
    if (!(width >= 0.0) || !std::isfinite(width) || !(period > 0.0) || !std::isfinite(period) ||
        !std::isfinite(y0)) {
        return make_error<Component>(MathError::domain_error);
    }
    Component c;
    c.name = std::move(name);
    const auto u = signal_in(c, "u");
    const auto y = signal_out(c, "y", "y");
    c.discrete = {{"out", y0}};
    c.equations = {minus(y, s("out"))};
    const auto half = num(width / 2);
    c.samplers = {{.period = period,
                   .offset = 0.0,
                   .assign = {{"out", call("max", minus(u, half),
                                           call("min", u.add(half), s("out")))}}}};
    return c;
}

auto limited_integrator(std::string name, double low, double high, double y0)
    -> Result<Component> {
    if (!(low < y0 && y0 < high) || !std::isfinite(low) || !std::isfinite(high)) {
        return make_error<Component>(MathError::domain_error);
    }
    Component c;
    c.name = std::move(name);
    const auto u = signal_in(c, "u");
    const auto y = signal_out(c, "y", "y");
    const auto held = s("held");  // 1 at the upper limit, -1 at the lower, else 0
    const auto free = minus(Expr::integer(1), held.mul(held));
    c.discrete = {{"held", 0.0}};
    c.equations = {minus(der(y), free.mul(u))};
    c.initial = {{"y", y0}};
    // Each condition is constant in the modes it does not belong to. A limit holds only when u
    // still pushes: at a release, y is on the limit and u is zero up to rounding.
    c.events = {{.when = free.mul(call("min", minus(y, num(high)), u)), .direction = 1,
                 .assign = {{"held", Expr::integer(1)}, {"y", num(high)}}},
                {.when = free.mul(call("min", minus(num(low), y), num(-1).mul(u))), .direction = 1,
                 .assign = {{"held", Expr::integer(-1)}, {"y", num(low)}}},
                {.when = held.mul(u).add(free), .direction = -1,
                 .assign = {{"held", Expr::integer(0)}}}};
    return c;
}

auto reset_integrator(std::string name, double y0, double low, double high)
    -> Result<Component> {
    if (!(low < y0 && y0 < high) || !std::isfinite(y0)) {
        return make_error<Component>(MathError::domain_error);
    }
    const bool below = std::isfinite(low);
    const bool above = std::isfinite(high);
    Component c;
    c.name = std::move(name);
    const auto u = signal_in(c, "u");
    const auto reset = signal_in(c, "reset");
    const auto to = signal_in(c, "to");
    const auto y = signal_out(c, "y", "y");
    const auto held = s("held");  // 1 at the upper limit, -1 at the lower, else 0
    const auto free = minus(Expr::integer(1), held.mul(held));
    c.discrete = {{"held", 0.0}};
    c.equations = {minus(der(y), free.mul(u))};
    c.initial = {{"y", y0}};
    // The value after a reset, and which limit it is on with u pushing against it.
    const auto positive = [](const Expr& v) { return call("max", num(0), call("sign", v)); };
    auto value = to;
    Expr mode = Expr::integer(0);
    if (below) {
        value = call("max", value, num(low));
        const auto on = minus(Expr::integer(1), positive(minus(to, num(low))));
        mode = minus(mode, on.mul(positive(num(-1).mul(u))));
    }
    if (above) {
        value = call("min", value, num(high));
        const auto on = minus(Expr::integer(1), positive(minus(num(high), to)));
        mode = mode.add(on.mul(positive(u)));
    }
    if (above) {
        c.events.push_back({.when = free.mul(call("min", minus(y, num(high)), u)), .direction = 1,
                            .assign = {{"held", Expr::integer(1)}, {"y", num(high)}}});
    }
    if (below) {
        c.events.push_back(
            {.when = free.mul(call("min", minus(num(low), y), num(-1).mul(u))), .direction = 1,
             .assign = {{"held", Expr::integer(-1)}, {"y", num(low)}}});
    }
    if (above || below) {
        c.events.push_back({.when = held.mul(u).add(free), .direction = -1,
                            .assign = {{"held", Expr::integer(0)}}});
    }
    c.events.push_back({.when = minus(reset, num(0.5)), .direction = 1,
                        .assign = {{"y", value}, {"held", mode}}});
    return c;
}

auto anti_windup_pid(std::string name, const AntiWindupPid& pid) -> Result<Component> {
    const auto finite = [](double v) { return std::isfinite(v); };
    if (!(pid.low < pid.high) || !finite(pid.kp) || !finite(pid.ki) || !finite(pid.kd) ||
        !(pid.kd >= 0.0) || !(pid.filter > 0.0) || !finite(pid.filter) || !(pid.tracking > 0.0) ||
        !finite(pid.tracking)) {
        return make_error<Component>(MathError::domain_error);
    }
    Component c;
    c.name = std::move(name);
    const auto e = signal_in(c, "u");
    const auto y = signal_out(c, "y", "y");
    const auto own = [&c](const std::string& variable) {
        c.variables.push_back(variable);
        c.initial.emplace_back(variable, 0.0);
        return s(variable);
    };
    const auto i = own("i");
    const auto w = own("w");
    c.variables.emplace_back("v");
    const auto v = s("v");
    const auto lag = num(pid.filter).mul(minus(e, w));
    c.equations.push_back(
        minus(v, Expr::sum({num(pid.kp).mul(e), i, num(pid.kd).mul(lag)})));
    auto limited = v;
    if (std::isfinite(pid.low)) {
        limited = call("max", limited, num(pid.low));
        c.events.push_back({.when = minus(v, num(pid.low)), .direction = 0, .assign = {}});
    }
    if (std::isfinite(pid.high)) {
        limited = call("min", limited, num(pid.high));
        c.events.push_back({.when = minus(v, num(pid.high)), .direction = 0, .assign = {}});
    }
    c.equations.push_back(minus(y, limited));
    c.equations.push_back(minus(der(w), lag));
    c.equations.push_back(minus(
        der(i), num(pid.ki).mul(e).add(num(1.0 / pid.tracking).mul(minus(y, v)))));
    return c;
}

auto chart_block(std::string name, const Chart& chart, double period, double offset)
    -> Result<Component> {
    std::vector<std::string> names = chart.inputs;
    std::set<std::string> memory;
    for (const auto& [n, v] : chart.memory) {
        names.push_back(n);
        names.push_back(n + "_out");
        memory.insert(n);
    }
    for (const Region& r : chart.regions) {
        names.push_back(r.name);
        names.push_back(r.name + "_out");
    }
    names.emplace_back("started");
    if (chart.regions.empty() || chart.regions.size() > 8 || !(period > 0.0) ||
        !std::isfinite(period) || !(offset >= 0.0) || !std::isfinite(offset) || !distinct(names) ||
        std::ranges::any_of(names,
                            [](const std::string& n) { return n.starts_with("chart_"); }) ||
        !std::ranges::all_of(chart.regions, [&](const Region& r) { return usable(r, memory); })) {
        return make_error<Component>(MathError::domain_error);
    }
    Component c;
    c.name = std::move(name);
    for (const auto& input : chart.inputs) {
        signal_in(c, input);
    }
    c.discrete.emplace_back("started", 0.0);
    for (const auto& [n, v] : chart.memory) {
        c.discrete.emplace_back(n, v);
        c.equations.push_back(minus(signal_out(c, n, n + "_out"), s(n)));
    }
    Sampler sampler{.period = period, .offset = offset, .assign = {}, .sequential = true};
    std::size_t number = 0;
    for (const Region& region : chart.regions) {
        c.discrete.emplace_back(region.name,
                                static_cast<double>(leaf_of(region, region.initial)));
        c.equations.push_back(
            minus(signal_out(c, region.name, region.name + "_out"), s(region.name)));
        run_region(c, sampler, region, number++);
    }
    sampler.assign.emplace_back("started", num(1.0));
    c.samplers.push_back(std::move(sampler));
    return c;
}

auto lookup_2d(const std::vector<double>& x_points, const std::vector<double>& y_points,
               const std::vector<std::vector<double>>& values, const Expr& x, const Expr& y)
    -> Result<Expr> {
    if (values.size() != x_points.size() || x_points.size() > 10000 || y_points.size() > 10000 ||
        x_points.size() * y_points.size() > 10000) {
        return make_error<Expr>(MathError::domain_error);
    }
    // Along y for each row, then along x through those.
    std::vector<Expr> rows;
    return try_for_each(values, [&](const auto& row) -> Result<void> {
        return lookup(y_points, row, y).transform([&](const auto& along) { rows.push_back(along); });
    }).and_then([&]() -> Result<Expr> {
        return lookup(x_points, std::vector<double>(x_points.size(), 0.0), x).transform([&](const Expr&) {
            std::vector<Expr> terms{rows.front()};
            auto point = x_points.begin();
            auto row = rows.begin();
            for (std::size_t k = 1; k < rows.size(); ++k) {
                const double left = *point++;
                const double right = *point;
                const Expr below = *row++;
                const auto inside = call("min", call("max", x, num(left)), num(right));
                const auto part = num(1.0 / (right - left)).mul(minus(inside, num(left)));
                terms.push_back(part.mul(minus(*row, below)));
            }
            return Expr::sum(std::move(terms));
        });
    });
}

auto lookup_2d_block(std::string name, const std::vector<double>& x_points,
                     const std::vector<double>& y_points,
                     const std::vector<std::vector<double>>& values) -> Result<Component> {
    return lookup_2d(x_points, y_points, values, s("u1"), s("u2")).transform([&](const Expr& of) {
        Component c;
        c.name = std::move(name);
        signal_in(c, "u1");
        signal_in(c, "u2");
        c.equations.push_back(minus(signal_out(c, "y", "y"), of));
        return c;
    });
}

auto state_machine(std::string name, const Machine& machine) -> Result<Component> {
    auto names = machine.inputs;
    std::set<std::string> memory;
    for (const auto& [n, v] : machine.memory) {
        names.push_back(n);
        memory.insert(n);
        names.push_back(n + "_out");
    }
    names.emplace_back("y");
    names.emplace_back("state");
    const bool bad = std::ranges::any_of(machine.transitions, [&](const Transition& t) {
        return t.from >= machine.states || t.to >= machine.states ||
               std::ranges::any_of(t.actions,
                                   [&](const auto& a) { return !memory.contains(a.first); });
    });
    if (machine.states < 2 || machine.states > 16 || machine.initial >= machine.states || bad ||
        !distinct(names)) {
        return make_error<Component>(MathError::domain_error);
    }
    Component c;
    c.name = std::move(name);
    for (const auto& input : machine.inputs) {
        signal_in(c, input);
    }
    const auto q = s("state");
    c.discrete.emplace_back("state", static_cast<double>(machine.initial));
    c.equations.push_back(minus(signal_out(c, "y", "y"), q));
    for (const auto& [n, v] : machine.memory) {
        c.discrete.emplace_back(n, v);
        c.equations.push_back(minus(signal_out(c, n, n + "_out"), s(n)));
    }
    for (const auto& t : machine.transitions) {
        // 1 in state `from` and 0 in every other: the Lagrange polynomial on the states.
        auto here = num(1.0);
        for (std::size_t k = 0; k < machine.states; ++k) {
            if (k != t.from) {
                const double gap = static_cast<double>(t.from) - static_cast<double>(k);
                here = here.mul(num(1.0 / gap).mul(minus(q, num(static_cast<double>(k)))));
            }
        }
        // Exactly 0 or 1, whatever the rounding of `here`. In another state the condition is -1.
        const auto there = call("max", num(0.0), call("sign", minus(here, num(0.5))));
        Event event{.when = there.mul(t.guard).add(there).add(Expr::integer(-1)),
                    .direction = 1,
                    .assign = t.actions};
        event.assign.emplace_back("state", num(static_cast<double>(t.to)));
        c.events.push_back(std::move(event));
    }
    return c;
}

auto enabled_subsystem(std::string name, const Subsystem& system) -> Result<Component> {
    auto names = system.inputs;
    for (const auto& state : system.states) {
        names.push_back(state.name);
    }
    for (const auto& [n, v] : system.outputs) {
        names.push_back(n);
    }
    names.emplace_back("enable");
    names.emplace_back("on");
    if (!distinct(names)) {
        return make_error<Component>(MathError::domain_error);
    }
    Component c;
    c.name = std::move(name);
    for (const auto& input : system.inputs) {
        signal_in(c, input);
    }
    const auto enable = signal_in(c, "enable");
    const auto on = s("on");
    c.discrete.emplace_back("on", 0.0);
    for (const auto& state : system.states) {
        c.variables.push_back(state.name);
        c.equations.push_back(minus(der(s(state.name)), on.mul(state.rate)));
        c.initial.emplace_back(state.name, state.initial);
    }
    for (const auto& [n, value] : system.outputs) {
        c.equations.push_back(minus(signal_out(c, n, n), value));
    }
    const auto level = minus(enable, num(0.5));
    c.events.push_back({.when = level, .direction = 1, .assign = {{"on", num(1.0)}}});
    c.events.push_back({.when = level, .direction = -1, .assign = {{"on", num(0.0)}}});
    // Once, at the start.
    c.samplers.push_back({.period = 1e300,
                          .offset = 0.0,
                          .assign = {{"on", call("max", num(0.0), call("sign", level))}},
                          .stage = 0});
    return c;
}

auto triggered_subsystem(std::string name, const Subsystem& system) -> Result<Component> {
    auto names = system.inputs;
    for (const auto& [n, v] : system.outputs) {
        names.push_back(n);
        names.push_back(n + "_held");
    }
    names.emplace_back("trigger");
    if (!system.states.empty() || system.outputs.empty() || !distinct(names)) {
        return make_error<Component>(MathError::domain_error);
    }
    Component c;
    c.name = std::move(name);
    for (const auto& input : system.inputs) {
        signal_in(c, input);
    }
    Event edge{.when = minus(signal_in(c, "trigger"), num(0.5)), .direction = 1, .assign = {}};
    for (const auto& [n, value] : system.outputs) {
        c.discrete.emplace_back(n + "_held", 0.0);
        c.equations.push_back(minus(signal_out(c, n, n), s(n + "_held")));
        edge.assign.emplace_back(n + "_held", value);
    }
    c.events.push_back(std::move(edge));
    return c;
}

namespace {

struct Words {
    std::vector<std::string> list;
    std::string rest;  // of the line after the first two words
};

auto split(std::string_view line) -> Words {
    Words out;
    std::istringstream in{std::string(line)};
    std::string word;
    while (out.list.size() < 2 && in >> word) {
        out.list.push_back(word);
    }
    std::getline(in >> std::ws, out.rest);
    std::istringstream after(out.rest);
    while (after >> word) {
        out.list.push_back(word);
    }
    return out;
}

auto number(const std::string& text) -> Result<double> {
    // Plain numbers, exponents included; anything else is an expression such as 1/3 or 2*pi.
    std::istringstream in(text);
    double plain = 0.0;
    if (in >> plain && in.peek() == std::istringstream::traits_type::eof() &&
        std::isfinite(plain)) {
        return plain;
    }
    return parse(text)
        .and_then([](const Expr& e) { return eval_double(e, {}); })
        .and_then([](double v) -> Result<double> {
            if (!std::isfinite(v)) {
                return make_error<double>(MathError::domain_error);
            }
            return v;
        });
}

// A part that takes numbers: how many at least and at most, and how it is made from them.
struct Kind {
    std::size_t least = 0;
    std::size_t most = 0;
    std::function<Component(const std::string&, const std::vector<double>&)> make;
};

auto numeric_kinds() -> const std::map<std::string, Kind, std::less<>>& {
    using V = const std::vector<double>&;
    using N = const std::string&;
    const auto or_zero = [](V v, std::size_t i) { return i < v.size() ? v.at(i) : 0.0; };
    static const std::map<std::string, Kind, std::less<>> kinds{
        {"resistor", {1, 1, [](N n, V v) { return resistor(n, v.at(0)); }}},
        {"capacitor", {1, 2, [=](N n, V v) { return capacitor(n, v.at(0), or_zero(v, 1)); }}},
        {"inductor", {1, 2, [=](N n, V v) { return inductor(n, v.at(0), or_zero(v, 1)); }}},
        {"ground", {0, 0, [](N n, V) { return ground(n); }}},
        {"ideal_diode", {0, 0, [](N n, V) { return ideal_diode(n); }}},
        {"mass", {1, 3, [=](N n, V v) { return mass(n, v.at(0), or_zero(v, 1), or_zero(v, 2)); }}},
        {"spring", {1, 2, [=](N n, V v) { return spring(n, v.at(0), or_zero(v, 1)); }}},
        {"damper", {1, 1, [](N n, V v) { return damper(n, v.at(0)); }}},
        {"fixed_point", {0, 1, [=](N n, V v) { return fixed_point(n, or_zero(v, 0)); }}},
        {"inertia",
         {1, 3, [=](N n, V v) { return inertia(n, v.at(0), or_zero(v, 1), or_zero(v, 2)); }}},
        {"torsion_spring",
         {1, 2, [=](N n, V v) { return torsion_spring(n, v.at(0), or_zero(v, 1)); }}},
        {"torsion_damper", {1, 1, [](N n, V v) { return torsion_damper(n, v.at(0)); }}},
        {"heat_capacitor", {2, 2, [](N n, V v) { return heat_capacitor(n, v.at(0), v.at(1)); }}},
        {"thermal_conductor", {1, 1, [](N n, V v) { return thermal_conductor(n, v.at(0)); }}},
        {"gain", {1, 1, [](N n, V v) { return gain(n, v.at(0)); }}},
        {"sum", {2, 2, [](N n, V v) { return sum_block(n, v.at(0), v.at(1)); }}},
        {"product", {0, 0, [](N n, V) { return product_block(n); }}},
        {"integrator", {0, 1, [=](N n, V v) { return integrator(n, or_zero(v, 0)); }}},
    };
    return kinds;
}

using FromExpression = std::function<Component(const std::string&, const Expr&)>;

auto from_expression() -> const std::map<std::string, FromExpression, std::less<>>& {
    using N = const std::string&;
    using E = const Expr&;
    static const std::map<std::string, FromExpression, std::less<>> kinds{
        {"voltage_source", [](N n, E e) { return voltage_source(n, e); }},
        {"current_source", [](N n, E e) { return current_source(n, e); }},
        {"force", [](N n, E e) { return force(n, e); }},
        {"torque", [](N n, E e) { return torque(n, e); }},
        {"heat_source", [](N n, E e) { return heat_source(n, e); }},
        {"temperature_source", [](N n, E e) { return temperature_source(n, e); }},
        {"source", [](N n, E e) { return source(n, e); }},
        {"function", [](N n, E e) { return function_block(n, e); }},
    };
    return kinds;
}

auto read_line(Model& model, const Words& words) -> bool {
    if (words.list.size() < 2) {
        return false;
    }
    const auto& kind = words.list.at(0);
    const auto& name = words.list.at(1);
    if (kind == "connect" || kind == "open") {
        if (words.list.size() != (kind == "open" ? 2U : 3U)) {
            return false;
        }
        if (kind == "open") {
            model.open.push_back(name);
        } else {
            model.connections.emplace_back(name, words.list.at(2));
        }
        return true;
    }
    if (!identifier(name)) {
        return false;
    }
    if (const auto found = from_expression().find(kind); found != from_expression().end()) {
        const auto value = parse(words.rest);
        if (value) {
            model.components.push_back(found->second(name, *value));
        }
        return value.has_value();
    }
    const auto found = numeric_kinds().find(kind);
    const std::size_t given = words.list.size() - 2;
    if (found == numeric_kinds().end() || given < found->second.least ||
        given > found->second.most) {
        return false;
    }
    std::vector<double> numbers;
    for (const auto& word : words.list | std::views::drop(2)) {
        const auto v = number(word);
        if (!v) {
            return false;
        }
        numbers.push_back(*v);
    }
    model.components.push_back(found->second.make(name, numbers));
    return true;
}

}  // namespace

auto parse_model(std::string_view text) -> Checked<Model> {
    if (text.size() > 1'000'000) {
        return failed("the text is too long");
    }
    Model model;
    std::size_t number_of_line = 0;
    for (const auto part : text | std::views::split('\n')) {
        ++number_of_line;
        std::string_view line(part.begin(), part.end());
        line = line.substr(0, line.find('#'));
        if (line.find_first_not_of(" \t\r") == std::string_view::npos) {
            continue;
        }
        std::string clean(line);
        std::erase(clean, '\r');
        if (!read_line(model, split(clean))) {
            return failed(std::format("line {}: cannot read \"{}\"", number_of_line, clean));
        }
    }
    return model;
}

auto with_parameter(Model model, std::string_view parameter, double value) -> Checked<Model> {
    if (std::isfinite(value)) {
        for (auto& component : model.components) {
            for (auto& [name, v] : component.parameters) {
                if (component.name + "." + name == parameter) {
                    v = value;
                    return model;
                }
            }
        }
    }
    return failed("no such parameter, or a value that is not finite: " + std::string(parameter));
}

auto sweep(const Model& model, std::string_view parameter, std::span<const double> values,
           double end, std::string_view variable) -> Checked<std::vector<double>> {
    std::vector<double> out;
    return try_find_first(values, [&](const double value) -> Checked<std::optional<std::vector<double>>> {
        return with_parameter(model, parameter, value).and_then([&](const Model& m) {
            return simulate(m, end, {.samples = 2});
        }).and_then([&](const auto& run) -> Checked<std::optional<std::vector<double>>> {
            const auto found = series(run, variable);
            if (!found || found->empty()) {
                return failed("no variable " + std::string(variable));
            }
            out.push_back(found->back());
            return {};
        });
    }).and_then([&](auto decided) -> Checked<std::vector<double>> {
        if (decided) {
            return *std::move(decided);
        }
        return std::move(out);
    });
}

auto optimize_parameters(const Model& model, const std::vector<std::string>& parameters,
                         const std::vector<double>& start, double end,
                         const std::function<double(const Trajectory&)>& cost)
    -> Checked<Optimum> {
    if (parameters.empty() || parameters.size() != start.size() || !cost) {
        return failed("one start value for each parameter, and a cost, are needed");
    }
    const auto run = [&](std::span<const double> x) -> Checked<Trajectory> {
        Checked<Model> m = model;
        auto value = x.begin();
        for (const auto& parameter : parameters) {
            const double v = *value++;
            m = std::move(m).and_then(
                [&](Model held) { return with_parameter(std::move(held), parameter, v); });
        }
        return m.and_then([&](const Model& set) { return simulate(set, end); });
    };
    // The start must work, so that a mistake is reported and not searched around.
    return run(start).and_then([&](const Trajectory&) -> Checked<Optimum> {
        // The model is prepared once; where that preparation fails for other values, anew.
        const auto prepared = repeated_simulation(model, parameters, end);
        const optimize::Objective objective = [&](std::span<const double> x) {
            const double c = prepared.and_then([&](const auto& simulate_at) { return simulate_at(x); })
                                 .or_else([&](const auto&) { return run(x); })
                                 .transform(cost)
                                 .value_or(std::numeric_limits<double>::infinity());
            return std::isnan(c) ? std::numeric_limits<double>::infinity() : c;
        };
        // Each step costs a simulation, and a search whose least cost is zero never settles by
        // the relative spread of the costs.
        const optimize::Options budget{.max_iterations = 30 * (start.size() + 1)};
        const auto failed_search = [](MathError code) {
            return std::unexpected(ModelError{.code = code, .message = "the search failed"});
        };
        auto found = optimize::nelder_mead(objective, start, budget);
        if (!found) {
            return failed_search(found.error());
        }
        // A simplex whose corners happen to cost the same, one on each side of a minimum, has
        // no spread and stops there. So a point that it calls settled is tried on both sides of
        // each parameter, and where one is lower a fresh simplex goes on from it.
        const auto lower = [&](const std::vector<double>& x,
                               double fx) -> std::optional<std::vector<double>> {
            std::vector<double> y = x;
            for (double& v : y) {
                const double held = v;
                const double step = held != 0.0 ? 1e-3 * held : 1e-3;
                for (const double side : {step, -step}) {
                    v = held + side;
                    if (objective(y) < fx - 1e-9 * std::abs(fx)) {
                        return y;
                    }
                }
                v = held;
            }
            return std::nullopt;
        };
        std::optional<std::vector<double>> on;
        if (found->converged) {
            on = lower(found->x, found->fx);
        }
        int again = 0;
        std::optional<Checked<Optimum>> decided;
        return try_repeat([&] { return !decided && again < 3 && on; }, [&]() -> Checked<void> {
            found = optimize::nelder_mead(objective, *on, budget);
            if (!found) {
                decided = failed_search(found.error());
                return {};
            }
            on = found->converged ? lower(found->x, found->fx) : std::nullopt;
            ++again;
            return {};
        }).and_then([&]() -> Checked<Optimum> {
            if (decided) {
                return *std::move(decided);
            }
            return Optimum{.x = found->x, .cost = found->fx, .converged = found->converged && !on};
        });
    });
}

}  // namespace nimblecas::sim
