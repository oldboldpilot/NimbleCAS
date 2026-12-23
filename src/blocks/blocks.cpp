// @author Olumuyiwa Oluwasanmi

module nimblecas.blocks;

import std;
import nimblecas.core;
import nimblecas.symbolic;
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
    for (const double value : values) {
        const auto run = with_parameter(model, parameter, value).and_then([&](const Model& m) {
            return simulate(m, end, {.samples = 2});
        });
        if (!run) {
            return std::unexpected(run.error());
        }
        const auto found = series(*run, variable);
        if (!found || found->empty()) {
            return failed("no variable " + std::string(variable));
        }
        out.push_back(found->back());
    }
    return out;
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
        const optimize::Objective objective = [&](std::span<const double> x) {
            const auto t = run(x);
            const double c = t ? cost(*t) : std::numeric_limits<double>::infinity();
            return std::isnan(c) ? std::numeric_limits<double>::infinity() : c;
        };
        // Each step costs a simulation, and a search whose least cost is zero never settles by
        // the relative spread of the costs.
        const auto found = optimize::nelder_mead(
            objective, start, {.max_iterations = 60 * (start.size() + 1)});
        if (!found) {
            return std::unexpected(ModelError{.code = found.error(),
                                              .message = "the search failed"});
        }
        return Optimum{.x = found->x, .cost = found->fx, .converged = found->converged};
    });
}

}  // namespace nimblecas::sim
