// Fuzz tests for nimblecas.blocks (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.simulation;
import nimblecas.blocks;
import nimblecas.linear_systems;
import nimblecas.tape;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::sim;
using fuzz::Verdict;

namespace {

struct Random {
    explicit Random(std::int64_t seed)
        : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 17) {}
    auto between(double lo, double hi) -> double {
        return lo + (hi - lo) * static_cast<double>(engine() % 1000001) / 1000000.0;
    }
    auto count(std::size_t lo, std::size_t hi) -> std::size_t {
        return lo + engine() % (hi - lo + 1);
    }
    std::mt19937_64 engine;
};

auto num(double v) -> Expr { return Expr::real(v); }
auto u() -> Expr { return Expr::symbol("u"); }

auto value(const Expr& e, double at) -> std::optional<double> {
    const auto v = eval_double(substitute(e, u(), num(at)), {});
    return v ? std::optional<double>{*v} : std::nullopt;
}

// The variable at the end of a run.
auto final_of(const Model& m, double end, const std::string& name)
    -> std::expected<double, std::string> {
    const auto run = simulate(m, end, {.samples = 2});
    if (!run) {
        return std::unexpected(run.error().message);
    }
    const auto v = series(*run, name);
    if (!v || v->empty()) {
        return std::unexpected("no variable " + name);
    }
    return v->back();
}

auto agrees(const std::expected<double, std::string>& got, double want, double tolerance)
    -> Verdict {
    if (!got) {
        return got.error();
    }
    return std::abs(*got - want) <= tolerance * (1.0 + std::abs(want))
               ? fuzz::pass()
               : Verdict{std::format("{} instead of {}", *got, want)};
}

struct Table {
    std::vector<double> x;
    std::vector<double> y;
    // Straight search, independent of the expression.
    [[nodiscard]] auto at(double v) const -> double {
        if (v <= x.front()) {
            return y.front();
        }
        for (std::size_t k = 1; k < x.size(); ++k) {
            if (v <= x.at(k)) {
                const double part = (v - x.at(k - 1)) / (x.at(k) - x.at(k - 1));
                return (1 - part) * y.at(k - 1) + part * y.at(k);
            }
        }
        return y.back();
    }
};

auto table(Random& r) -> Table {
    Table t;
    double x = r.between(-100, 100);
    const std::size_t n = r.count(2, 9);
    for (std::size_t k = 0; k < n; ++k) {
        t.x.push_back(x);
        t.y.push_back(r.between(-50, 50));
        x += r.between(0.01, 20);
    }
    return t;
}

auto lookup_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto t = table(r);
    const auto e = lookup(t.x, t.y, u());
    if (!e) {
        return "refused";
    }
    // Far outside too.
    for (const double v : {r.between(-200, 300), t.x.front(), t.x.back(), 1e18, -1e18}) {
        const auto got = value(*e, v);
        if (!got) {
            continue;  // evalnum does not know min and max: the simulation check below does
        }
        if (std::abs(*got - t.at(v)) > 1e-9) {
            return std::format("{} instead of {} at {}", *got, t.at(v), v);
        }
    }
    const double v = r.between(0, 1) < 0.3 ? 1e18 : r.between(-200, 300);
    const auto block = lookup_block("f", t.x, t.y);
    if (!block) {
        return "no block";
    }
    const Model m{.components = {source("s", num(v)), *block},
                  .connections = {{"s.y", "f.u"}},
                  .open = {}};
    return agrees(final_of(m, 1, "f.y"), t.at(v), 1e-9);
}

// The two-dimensional table against the interpolation written out for one cell.
auto lookup_2d_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto a = table(r);
    const auto b = table(r);
    std::vector<std::vector<double>> values;
    for (std::size_t i = 0; i < a.x.size(); ++i) {
        values.emplace_back();
        for (std::size_t j = 0; j < b.x.size(); ++j) {
            values.back().push_back(r.between(-20, 20));
        }
    }
    const double u1 = r.between(-200, 300);
    const double u2 = r.between(-200, 300);
    // Along the second variable in every row, then along the first.
    Table along{.x = a.x, .y = {}};
    for (const auto& row : values) {
        along.y.push_back(Table{.x = b.x, .y = row}.at(u2));
    }
    const auto block = lookup_2d_block("f", a.x, b.x, values);
    const auto expr = lookup_2d(a.x, b.x, values, num(u1), num(u2));
    if (!block || !expr) {
        return "refused";
    }
    const Model m{.components = {source("s", num(u1)), source("t", num(u2)), *block},
                  .connections = {{"s.y", "f.u1"}, {"t.y", "f.u2"}},
                  .open = {}};
    return agrees(final_of(m, 1, "f.y"), along.at(u1), 1e-8);
}

// A chart drawn at random, run by the component's assignments and by an interpreter written out
// from the rules.
auto random_region(Random& r, const std::string& name) -> Region {
    Region out{.name = name, .states = {}, .initial = 0, .transitions = {}};
    const std::size_t n = r.count(2, 7);
    std::vector<std::size_t> depth;
    for (std::size_t k = 0; k < n; ++k) {
        ChartState state{.name = "s" + std::to_string(k)};
        // The first state has no parent; a child makes its parent composite.
        if (k > 0 && r.count(0, 1) == 0) {
            state.parent = r.count(0, k - 1);
            if (out.states.at(state.parent).initial == no_state) {
                out.states.at(state.parent).initial = k;
            }
        }
        out.states.push_back(state);
    }
    const auto log = Expr::symbol("log");
    const auto action = [&] {
        std::vector<Action> list;
        if (r.count(0, 1) == 0) {
            list.emplace_back("log", num(0.5).mul(log).add(num(r.between(1, 9))));
        }
        return list;
    };
    for (ChartState& s : out.states) {
        s.entry = action();
        s.during = action();
        s.exit = action();
    }
    const std::size_t t = r.count(1, 6);
    for (std::size_t k = 0; k < t; ++k) {
        const std::size_t from = r.count(0, n - 1);
        const std::size_t to = r.count(0, n - 1);
        const double threshold = r.between(-1, 1);
        out.transitions.push_back({.from = from, .to = to,
                                   .guard = Expr::symbol("u").add(num(-threshold)),
                                   .actions = action()});
    }
    return out;
}

struct Interpreter {
    const Region& r;
    std::size_t leaf = 0;

    [[nodiscard]] auto composite(std::size_t k) const -> bool {
        return std::ranges::any_of(r.states, [k](const ChartState& s) { return s.parent == k; });
    }
    [[nodiscard]] auto down(std::size_t k) const -> std::size_t {
        while (composite(k)) {
            k = r.states.at(k).initial;
        }
        return k;
    }
    // Innermost first.
    [[nodiscard]] auto chain(std::size_t k) const -> std::vector<std::size_t> {
        std::vector<std::size_t> out;
        for (; k != no_state; k = r.states.at(k).parent) {
            out.push_back(k);
        }
        return out;
    }
    static auto act(const std::vector<Action>& actions, double& log) -> void {
        for (const auto& [target, value] : actions) {
            // value = 0.5 log + c
            log = eval_double(value, "log", log).value_or(std::nan(""));
        }
    }
    auto enter(double& log) -> void {
        leaf = down(r.initial);
        auto path = chain(leaf);
        for (const std::size_t k : path | std::views::reverse) {
            act(r.states.at(k).entry, log);
        }
    }
    auto step(double u, double& log, const std::vector<double>& thresholds) -> void {
        const auto active = chain(leaf);
        std::optional<ChartTransition> taken;
        for (const std::size_t source : active | std::views::reverse) {
            auto threshold = thresholds.begin();
            for (const ChartTransition& t : r.transitions) {
                const double limit = *threshold++;
                if (!taken && t.from == source && u > limit) {
                    taken = t;
                }
            }
        }
        if (!taken) {
            for (const std::size_t k : active | std::views::reverse) {
                act(r.states.at(k).during, log);
            }
            return;
        }
        // The nearest state containing both ends and being neither.
        const auto to = chain(taken->to);
        std::size_t common = no_state;
        for (const std::size_t k : chain(r.states.at(taken->from).parent)) {
            if (k != taken->to && std::ranges::contains(to, k)) {
                common = k;
                break;
            }
        }
        for (const std::size_t k : active) {
            if (k == common) {
                break;
            }
            act(r.states.at(k).exit, log);
        }
        act(taken->actions, log);
        leaf = down(taken->to);
        std::vector<std::size_t> entered;
        for (const std::size_t k : chain(leaf)) {
            if (k == common) {
                break;
            }
            entered.push_back(k);
        }
        for (const std::size_t k : entered | std::views::reverse) {
            act(r.states.at(k).entry, log);
        }
    }
};

auto chart_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::vector<Region> regions{random_region(r, "a"), random_region(r, "b")};
    const Chart chart{.inputs = {"u"}, .memory = {{"log", 0}}, .regions = regions};
    const auto block = chart_block("m", chart, 1.0);
    if (!block) {
        return "refused: " + std::to_string(static_cast<int>(block.error()));
    }
    // The assignments, run in order.
    std::vector<std::string> names{"u", "time"};
    std::vector<double> values{0, 0};
    for (const auto& [n, v] : block->discrete) {
        names.push_back(n);
        values.push_back(v);
    }
    std::vector<std::pair<std::size_t, tape::Tape>> program;
    for (const auto& [target, value] : block->samplers.front().assign) {
        const auto compiled = tape::Tape::compile(std::span(&value, 1), names);
        const auto at = std::ranges::find(names, target);
        if (!compiled || at == names.end()) {
            return "cannot compile " + target;
        }
        program.emplace_back(static_cast<std::size_t>(at - names.begin()), *compiled);
    }
    const auto read = [&](const std::string& n) {
        return values.at(static_cast<std::size_t>(std::ranges::find(names, n) - names.begin()));
    };
    std::vector<Interpreter> reference;
    std::vector<std::vector<double>> thresholds;
    for (const Region& region : regions) {
        reference.push_back({.r = region});
        thresholds.emplace_back();
        for (const ChartTransition& t : region.transitions) {
            // The guard is u - c.
            thresholds.back().push_back(
                -eval_double(t.guard, "u", 0.0).value_or(std::nan("")));
        }
    }
    double log = 0.0;
    std::vector<double> work;
    for (int tick = 0; tick < 12; ++tick) {
        const double u = r.between(-1.2, 1.2);
        values.front() = u;
        for (const auto& [slot, tape] : program) {
            std::array<double, 1> out{};
            if (!tape.run(values, work, out)) {
                return "no value";
            }
            values.at(slot) = out[0];
        }
        auto bounds = thresholds.begin();
        for (Interpreter& one : reference) {
            if (tick == 0) {
                one.enter(log);
            } else {
                one.step(u, log, *bounds);
            }
            ++bounds;
        }
        if (read("a") != static_cast<double>(reference.front().leaf) ||
            read("b") != static_cast<double>(reference.back().leaf) ||
            std::abs(read("log") - log) > 1e-9) {
            return std::format("tick {}: {} {} {} instead of {} {} {}", tick, read("a"),
                               read("b"), read("log"), reference.front().leaf,
                               reference.back().leaf, log);
        }
    }
    return fuzz::pass();
}

auto format(Random& r) -> FixedFormat {
    return {.bits = static_cast<unsigned>(r.count(1, 24)),
            .fraction = static_cast<int>(r.count(0, 20)) - 8,
            .is_signed = r.count(0, 1) == 0,
            .rounding = r.count(0, 1) == 0 ? Rounding::down : Rounding::nearest,
            .overflow = r.count(0, 1) == 0 ? Overflow::saturate : Overflow::wrap};
}

// The same in integers.
auto exact(double v, const FixedFormat& f) -> double {
    const double scaled = std::ldexp(v, f.fraction);
    auto n = static_cast<std::int64_t>(std::floor(scaled));
    if (f.rounding == Rounding::nearest && scaled - std::floor(scaled) >= 0.5) {
        ++n;
    }
    const std::int64_t span = std::int64_t{1} << f.bits;
    const std::int64_t low = f.is_signed ? -(span / 2) : 0;
    if (f.overflow == Overflow::saturate) {
        n = std::clamp(n, low, low + span - 1);
    } else {
        n = low + (((n - low) % span) + span) % span;
    }
    return std::ldexp(static_cast<double>(n), -f.fraction);
}

auto quantize_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto f = format(r);
    // Ties too.
    const double v = r.count(0, 1) == 0
                         ? r.between(-1e4, 1e4)
                         : std::ldexp(static_cast<double>(r.count(0, 4000)) - 2000.0 + 0.5,
                                      -f.fraction);
    const auto got = quantize(v, f);
    return got && *got == exact(v, f)
               ? fuzz::pass()
               : Verdict{std::format("{} with {} bits {} fraction", v, f.bits, f.fraction)};
}

auto quantizer_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto f = format(r);
    const double v = r.between(-1e3, 1e3);
    const auto e = quantized(u(), f);
    const auto block = quantizer("q", f, 1);
    if (!e || !block) {
        return "refused";
    }
    const Model m{.components = {source("s", num(v)), *block},
                  .connections = {{"s.y", "q.u"}},
                  .open = {}};
    return agrees(final_of(m, 0.5, "q.y"), exact(v, f), 0.0);
}

// A counter that goes round n states, one step at each upward crossing of sin(2 pi t).
auto machine_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = r.count(2, 6);
    const std::size_t first = r.count(0, n - 1);
    const std::size_t turns = r.count(1, 9);
    Machine machine{.states = n, .initial = first, .inputs = {"v"}, .memory = {{"c", 0}},
                    .transitions = {}};
    for (std::size_t k = 0; k < n; ++k) {
        machine.transitions.push_back(
            {.from = k, .to = (k + 1) % n, .guard = Expr::symbol("v"),
             .actions = {{"c", Expr::symbol("c").add(num(1))}}});
    }
    const auto c = state_machine("m", machine);
    if (!c) {
        return "refused";
    }
    const auto wave = Expr::apply("sin", {num(2 * std::numbers::pi).mul(time_symbol())});
    const Model m{.components = {source("s", wave), *c}, .connections = {{"s.y", "m.v"}},
                  .open = {}};
    // Upward crossings are at 1, 2, ... (the one at 0 is the start).
    const double end = static_cast<double>(turns) + 0.5;
    const auto state = agrees(final_of(m, end, "m.y"), static_cast<double>((first + turns) % n), 0);
    return state ? agrees(final_of(m, end, "m.c_out"), static_cast<double>(turns), 0) : state;
}

// x' = k while enabled, the enable being high on [on, off].
auto enabled_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double on = r.between(0.1, 2);
    const double off = on + r.between(0.1, 2);
    const double k = r.between(-3, 3);
    const Subsystem ramp{.inputs = {"k"}, .states = {{"x", Expr::symbol("k"), 1.0}},
                         .outputs = {{"y", Expr::symbol("x")}}};
    const auto c = enabled_subsystem("e", ramp);
    if (!c) {
        return "refused";
    }
    // 1/2 + (t - on) (off - t)
    const auto t = time_symbol();
    const auto gate = num(0.5).add(t.add(num(-on)).mul(num(off).add(num(-1).mul(t))));
    const Model m{.components = {source("g", gate), source("k", num(k)), *c},
                  .connections = {{"g.y", "e.enable"}, {"k.y", "e.k"}},
                  .open = {}};
    return agrees(final_of(m, off + 0.5, "e.y"), 1 + k * (off - on), 1e-6);
}

// The trigger rises once, at `edge`; the output is the input there.
auto triggered_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double edge = r.between(0.1, 3);
    const double a = r.between(-3, 3);
    const Subsystem hold{.inputs = {"v"}, .states = {},
                         .outputs = {{"y", num(a).mul(Expr::symbol("v"))}}};
    const auto c = triggered_subsystem("h", hold);
    if (!c) {
        return "refused";
    }
    const Model m{
        .components = {source("g", time_symbol().add(num(0.5 - edge))),
                       source("v", time_symbol()), *c},
        .connections = {{"g.y", "h.trigger"}, {"v.y", "h.v"}},
        .open = {}};
    return agrees(final_of(m, edge + 1, "h.y"), a * edge, 1e-7);
}

// An RC circuit from text: v(t) = e (1 - exp(-t / (R C))).
struct Rc {
    double e;
    double r;
    double c;
    [[nodiscard]] auto text() const -> std::string {
        return std::format(
            "voltage_source s {}\nresistor r {}\ncapacitor c {}  # farad\nground g\n\n"
            "connect s.p r.p\r\nconnect r.n c.p\nconnect c.n s.n\nconnect g.p s.n\n",
            e, r, c);
    }
    [[nodiscard]] auto at(double t) const -> double { return e * (1 - std::exp(-t / (r * c))); }
};

auto rc(Random& r) -> Rc {
    return {.e = r.between(-10, 10), .r = r.between(100, 5000), .c = r.between(1e-4, 2e-3)};
}

auto parse_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto circuit = rc(r);
    const auto m = parse_model(circuit.text());
    if (!m) {
        return m.error().message;
    }
    // Damaged text is read or refused, never anything else.
    std::string damaged = circuit.text();
    for (std::size_t k = r.count(1, 8); k > 0; --k) {
        damaged.at(r.count(0, damaged.size() - 1)) =
            static_cast<char>(r.count(0, 1) == 0 ? r.count(32, 126) : r.count(0, 255));
    }
    const auto other = parse_model(damaged);
    if (!other && other.error().message.empty()) {
        return "refused without a reason";
    }
    return agrees(final_of(*m, 0.7, "c.v"), circuit.at(0.7), 1e-6);
}

auto sweep_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const auto circuit = rc(r);
    const auto m = parse_model(circuit.text());
    if (!m) {
        return m.error().message;
    }
    const std::vector<double> values{r.between(100, 5000), r.between(100, 5000)};
    const auto out = sweep(*m, "r.R", values, 0.5, "c.v");
    if (!out || out->size() != 2) {
        return "no sweep";
    }
    auto got = out->begin();
    for (const double ohm : values) {
        const auto same = agrees(*got++, Rc{circuit.e, ohm, circuit.c}.at(0.5), 1e-6);
        if (!same) {
            return same;
        }
    }
    const auto set = with_parameter(*m, "r.R", values.front());
    if (!set || with_parameter(*m, "r.Q", 1)) {
        return "with_parameter";
    }
    return agrees(final_of(*set, 0.5, "c.v"), out->front(), 1e-9);
}

// The source that gives the wanted voltage.
auto optimize_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    auto circuit = rc(r);
    const double wanted = circuit.at(0.5);
    const auto m = parse_model(circuit.text());
    if (!m) {
        return m.error().message;
    }
    Model model = *m;
    model.components.front() = voltage_source("s", Expr::symbol("level"));
    model.components.front().parameters.emplace_back("level", 0.0);
    const auto best = optimize_parameters(
        model, {"s.level"}, {1.0}, 0.5, [&](const Trajectory& t) {
            const auto v = series(t, "c.v");
            return v ? std::pow(v->back() - wanted, 2) : 1e300;
        });
    if (!best) {
        return best.error().message;
    }
    return agrees(best->x.front(), circuit.e, 1e-3);
}

// Sine into the limited integrator, with a sampler of another period beside it that cuts the
// integration into segments, against the clamped increments of the sine's integral. The
// discrete block against its difference equation, and the rate limiter against its bound.
auto limits_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double w = r.between(1.0, 5.0);
    const double high = r.between(0.05, 0.6);
    const double low = -r.between(0.05, 0.6);
    const double end = r.between(1.0, 4.0);
    // Periods that put the instants where the sine or cosine vanishes, too.
    const double period = std::numbers::pi / w / static_cast<double>(r.count(2, 9));
    const auto integral = limited_integrator("i", low, high, 0.0);
    if (!integral) {
        return std::string("limited_integrator refused");
    }
    const auto wave = Expr::apply("cos", {Expr::real(w).mul(Expr::symbol("time"))});
    const Model m{.components = {source("c", wave), *integral,
                                 sampled_block("look", Expr::symbol("u"), period)},
                  .connections = {{"c.y", "i.u"}, {"c.y", "look.u"}}, .open = {}};
    const auto run = simulate(m, end, {.samples = 2});
    if (!run) {
        return run.error().message;
    }
    double y = 0.0;
    constexpr int steps = 200000;
    for (int k = 0; k < steps; ++k) {
        const double a = end * k / steps;
        const double b = end * (k + 1) / steps;
        y = std::clamp(y + (std::sin(w * b) - std::sin(w * a)) / w, low, high);
    }
    const auto got = series(*run, "i.y");
    if (!got || !(std::abs(got->back() - y) <= 1e-4)) {
        return std::format("held integral {} {} w {} high {} low {} end {} period {}",
                           got ? got->back() : 0.0, y, w, high, low, end, period);
    }
    return fuzz::pass();
}

// A ramp of any rate under a limit, reset once: the value at the end is the value reset to plus
// what has been integrated since, but no more than the limit.
auto reset_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double rate = r.between(0.2, 3.0);
    const double when = r.between(0.2, 1.0);
    const double to = r.between(-2.0, 3.0);
    const double high = r.between(0.5, 2.0);
    const double after = r.between(0.1, 2.0);
    const auto part = reset_integrator("r", 0.0, -1.0, high);
    if (!part) {
        return std::string("reset_integrator refused");
    }
    const auto step = Expr::apply(
        "max", {Expr::integer(0),
                Expr::apply("sign", {Expr::symbol("time").add(Expr::real(-when))})});
    const Model m{.components = {*part, source("u", Expr::real(rate)), source("go", step),
                                 source("to", Expr::real(to))},
                  .connections = {{"u.y", "r.u"}, {"go.y", "r.reset"}, {"to.y", "r.to"}},
                  .open = {}};
    const auto run = simulate(m, when + after, {.samples = 2});
    if (!run) {
        return run.error().message;
    }
    const double from = std::min(std::max(to, -1.0), high);
    const double want = std::min(from + rate * after, high);
    const auto got = series(*run, "r.y");
    if (!got || !(std::abs(got->back() - want) <= 1e-6)) {
        return std::format("{} not {}: rate {} when {} to {} high {}", got ? got->back() : 0.0,
                           want, rate, when, to, high);
    }
    return fuzz::pass();
}

// A limited controller on a constant positive error rests with its integral at
// high - kp e + ki e tracking and its output on the limit.
auto windup_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double kp = r.between(0.0, 2.0);
    const double ki = r.between(0.5, 3.0);
    const double high = r.between(0.2, 2.0);
    const double tracking = r.between(0.05, 0.3);
    const double e = r.between(0.5, 2.0);
    const auto pid = anti_windup_pid(
        "c", {.kp = kp, .ki = ki, .low = -high, .high = high, .tracking = tracking});
    if (!pid) {
        return std::string("anti_windup_pid refused");
    }
    const Model m{.components = {*pid, source("e", Expr::real(e))},
                  .connections = {{"e.y", "c.u"}},
                  .open = {}};
    const double rest = high - kp * e + ki * e * tracking;
    const double end = std::abs(rest) / (ki * e) + high / (ki * e) + 30.0 * tracking;
    const auto run = simulate(m, end, {.samples = 2});
    if (!run) {
        return run.error().message;
    }
    const auto i = series(*run, "c.i");
    const auto y = series(*run, "c.y");
    if (!i || !y || !(std::abs(i->back() - rest) <= 1e-5 * (1 + std::abs(rest))) ||
        !(std::abs(y->back() - high) <= 1e-9 * high)) {
        return std::format("integral {} not {} output {}: kp {} ki {} high {} T {} e {}",
                           i ? i->back() : 0.0, rest, y ? y->back() : 0.0, kp, ki, high, tracking,
                           e);
    }
    return fuzz::pass();
}

// Two inputs, two states, two outputs: the difference equation on a constant input.
auto vector_discrete_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    std::array<std::vector<double>, 4> m;
    for (auto& entries : m) {
        for (int i = 0; i < 4; ++i) {
            const double v = r.between(-0.6, 0.6);
            entries.push_back(r.count(0, 3) == 0 ? 0.0 : v);
        }
    }
    const auto& [a, b, c, d] = m;
    const double dt = r.between(0.05, 0.5);
    const auto steps = static_cast<int>(r.count(1, 8));
    const auto f = discrete_block(
        "f", {.a = {2, 2, a}, .b = {2, 2, b}, .c = {2, 2, c}, .d = {2, 2, d}, .dt = dt});
    if (!f) {
        return std::string("discrete_block refused");
    }
    const Model model{.components = {source("one", Expr::integer(1)), *f},
                      .connections = {{"one.y", "f.u1"}, {"one.y", "f.u2"}},
                      .open = {}};
    const auto run = simulate(model, (steps + 0.5) * dt, {.samples = 2});
    if (!run) {
        return run.error().message;
    }
    double x = 0.0;
    double z = 0.0;
    double y1 = 0.0;
    double y2 = 0.0;
    for (int k = 0; k <= steps; ++k) {
        y1 = c.at(0) * x + c.at(1) * z + d.at(0) + d.at(1);
        y2 = c.at(2) * x + c.at(3) * z + d.at(2) + d.at(3);
        const double next = a.at(0) * x + a.at(1) * z + b.at(0) + b.at(1);
        z = a.at(2) * x + a.at(3) * z + b.at(2) + b.at(3);
        x = next;
    }
    const auto first = series(*run, "f.y1");
    const auto second = series(*run, "f.y2");
    if (!first || !second || !(std::abs(first->back() - y1) <= 1e-9 * (1 + std::abs(y1))) ||
        !(std::abs(second->back() - y2) <= 1e-9 * (1 + std::abs(y2)))) {
        return std::format("difference equations {} {}", y1, y2);
    }
    return fuzz::pass();
}

auto discrete_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double a = r.between(-0.9, 0.9);
    const double b = r.between(-2.0, 2.0);
    const double c = r.between(-2.0, 2.0);
    const double d = r.count(0, 1) == 0 ? 0.0 : r.between(-2.0, 2.0);
    const double dt = r.between(0.05, 0.5);
    const auto steps = static_cast<int>(r.count(1, 12));
    const auto f = discrete_block("f", {.a = {1, 1, {a}}, .b = {1, 1, {b}}, .c = {1, 1, {c}},
                                        .d = {1, 1, {d}}, .dt = dt});
    if (!f) {
        return std::string("discrete_block refused");
    }
    const Model m{.components = {source("one", Expr::integer(1)), *f},
                  .connections = {{"one.y", "f.u"}}, .open = {}};
    const auto run = simulate(m, (steps + 0.5) * dt, {.samples = 2});
    if (!run) {
        return run.error().message;
    }
    double x = 0.0;
    double y = 0.0;
    for (int k = 0; k <= steps; ++k) {
        y = c * x + d;
        x = a * x + b;
    }
    const auto got = series(*run, "f.y");
    if (!got || !(std::abs(got->back() - y) <= 1e-9 * (1 + std::abs(y)))) {
        return std::format("difference equation {} {}", got ? got->back() : 0.0, y);
    }
    return fuzz::pass();
}

auto rate_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double rising = r.between(0.2, 5.0);
    const double falling = r.between(0.2, 5.0);
    const double lag = r.between(0.02, 0.5);
    const double target = r.between(-2.0, 2.0);
    const double end = r.between(0.1, 2.0);
    const auto limiter = rate_limiter("r", rising, falling, lag);
    if (!limiter) {
        return std::string("rate_limiter refused");
    }
    const Model m{.components = {source("t", Expr::real(target)), *limiter},
                  .connections = {{"t.y", "r.u"}}, .open = {}};
    const auto run = simulate(m, end, {.samples = 2});
    if (!run) {
        return run.error().message;
    }
    // At the limit while the distance is above speed * lag, then the lag alone.
    const double speed = target > 0 ? rising : falling;
    const double distance = std::abs(target);
    const double straight = std::max(0.0, distance - speed * lag) / speed;
    const double left = end <= straight ? distance - speed * end
                                        : std::min(distance, speed * lag) *
                                              std::exp(-(end - straight) / lag);
    const double want = target - std::copysign(left, target);
    const auto got = series(*run, "r.y");
    if (!got || !(std::abs(got->back() - want) <= 1e-5)) {
        return std::format("rate limited {} {}", got ? got->back() : 0.0, want);
    }
    return fuzz::pass();
}

// Play: the output never leaves the band about the input at the looks, and moves only when
// pushed, so it is the clamp of the clamp.
auto play_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double width = r.between(0.0, 1.5);
    const double w = r.between(1.0, 6.0);
    const double period = r.between(0.05, 0.3);
    const auto looks = static_cast<int>(r.count(1, 20));
    const auto play = backlash("b", width, period);
    if (!play) {
        return std::string("backlash refused");
    }
    const auto wave = Expr::apply("sin", {Expr::real(w).mul(Expr::symbol("time"))});
    const Model m{.components = {source("s", wave), *play},
                  .connections = {{"s.y", "b.u"}}, .open = {}};
    const auto run = simulate(m, (looks + 0.5) * period, {.samples = 2});
    if (!run) {
        return run.error().message;
    }
    double y = 0.0;
    for (int k = 0; k <= looks; ++k) {
        const double u = std::sin(w * period * k);
        y = std::max(u - width / 2, std::min(u + width / 2, y));
    }
    const auto got = series(*run, "b.y");
    if (!got || !(std::abs(got->back() - y) <= 1e-8)) {
        return std::format("play {} {}", got ? got->back() : 0.0, y);
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("fuzz: nimblecas.blocks", 15)
        .function("lookup", lookup_law, seed)
        .function("lookup_block", lookup_law, seed)
        .function("lookup_2d", lookup_2d_law, seed)
        .function("lookup_2d_block", lookup_2d_law, seed)
        .function("chart_block", chart_law, seed)
        .function("limited_integrator", limits_law, seed)
        .function("discrete_block", discrete_law, seed)
        .function("discrete_block", vector_discrete_law, seed)
        .function("reset_integrator", reset_law, seed)
        .function("anti_windup_pid", windup_law, seed)
        .function("rate_limiter", rate_law, seed)
        .function("backlash", play_law, seed)
        .function("quantize", quantize_law, seed)
        .function("quantized", quantizer_law, seed)
        .function("quantizer", quantizer_law, seed)
        .function("state_machine", machine_law, seed)
        .function("enabled_subsystem", enabled_law, seed)
        .function("triggered_subsystem", triggered_law, seed)
        .function("parse_model", parse_law, seed)
        .function("with_parameter", sweep_law, seed)
        .function("sweep", sweep_law, seed)
        .function("optimize_parameters", optimize_law, seed)
        .run();
}
