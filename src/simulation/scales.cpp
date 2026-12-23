// The time scales of the inputs of a model: what a step must not pass over.
// @author Olumuyiwa Oluwasanmi

module nimblecas.simulation;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.evalnum;

namespace nimblecas::sim::detail {

namespace {

using Bindings = std::unordered_map<std::string, double>;

struct Scan {
    Bindings values;  // the parameters, and time
    double end = 0.0;
    InputScales out;

    auto value(const Expr& e, double t) -> std::optional<double> {
        values["time"] = t;
        const auto v = eval_double(e, values);
        return v && std::isfinite(*v) ? std::optional<double>(*v) : std::nullopt;
    }

    // The coefficients of e as a polynomial in time of degree 2 at most, lowest first.
    auto quadratic(const Expr& e) -> std::optional<std::array<double, 3>> {
        const auto first = differentiate(e, "time");
        if (!first) {
            return std::nullopt;
        }
        const auto second = differentiate(*first, "time");
        if (!second) {
            return std::nullopt;
        }
        const auto third = differentiate(*second, "time");
        if (!third) {
            return std::nullopt;
        }
        for (const double t : {0.137, 1.71, 5.33}) {
            const auto v = value(*third, t);
            const auto w = value(*second, t);
            const auto s = value(*second, 0.0);
            if (!v || !w || !s || std::abs(*v) > 0.0 ||
                std::abs(*w - *s) > 1e-9 * std::abs(*s)) {
                return std::nullopt;
            }
        }
        const auto c = value(e, 0.0);
        const auto b = value(*first, 0.0);
        const auto a = value(*second, 0.0);
        if (!c || !b || !a) {
            return std::nullopt;
        }
        return std::array<double, 3>{*c, *b, 0.5 * *a};
    }

    auto limit(double step) -> void {
        if (step > 0.0 && std::isfinite(step)) {
            out.step = out.step > 0.0 ? std::min(out.step, step) : step;
        }
    }

    auto stop_at_zero(const Expr& e) -> void {
        const auto q = quadratic(e);
        if (q && (*q)[2] == 0.0 && (*q)[1] != 0.0) {
            const double t = -(*q)[0] / (*q)[1];
            if (t > 0.0 && t < end) {
                out.stops.insert(t);
            }
        }
    }

    auto function(const FunctionNode& node) -> void {
        const std::string& name = node.name;
        if (node.args.size() == 2 && (name == "min" || name == "max")) {
            stop_at_zero(node.args.front().add(Expr::integer(-1).mul(node.args.back())));
            return;
        }
        if (node.args.size() != 1) {
            return;
        }
        const Expr& of = node.args.front();
        if (name == "sign" || name == "abs") {
            stop_at_zero(of);
            return;
        }
        const auto q = quadratic(of);
        if (!q) {
            return;
        }
        const auto [c, b, a] = *q;
        if (a == 0.0 && b != 0.0) {
            if (name == "sin" || name == "cos" || name == "tan") {
                limit(0.5 * std::numbers::pi / std::abs(b));
            } else if (name == "floor") {
                limit(0.5 / std::abs(b));
            }
        } else if (a < 0.0 && name == "exp") {
            const double width = 1.0 / std::sqrt(-a);
            const double peak = -b / (2.0 * a);
            const Window w{.from = peak - 7.0 * width, .to = peak + 7.0 * width,
                           .step = 0.5 * width};
            if (w.to > 0.0 && w.from < end) {
                out.windows.push_back(w);
            }
        }
    }

    auto walk(const Expr& e) -> void {
        std::visit(
            [&](const auto& node) {
                using Node = std::decay_t<decltype(node)>;
                if constexpr (std::is_same_v<Node, AddNode>) {
                    for (const auto& t : node.terms) {
                        walk(t);
                    }
                } else if constexpr (std::is_same_v<Node, MulNode>) {
                    for (const auto& f : node.factors) {
                        walk(f);
                    }
                } else if constexpr (std::is_same_v<Node, PowerNode>) {
                    walk(node.base);
                    walk(node.exponent);
                } else if constexpr (std::is_same_v<Node, FunctionNode>) {
                    for (const auto& a : node.args) {
                        walk(a);
                    }
                    std::set<std::string> used;
                    symbols(e, used);
                    const bool of_time =
                        used.contains("time") &&
                        std::ranges::all_of(used, [&](const std::string& name) {
                            return name == "time" || values.contains(name);
                        });
                    if (of_time) {
                        function(node);
                    }
                }
            },
            e.node().value);
    }
};

}  // namespace

auto input_scales(const FlatModel& flat, double end) -> InputScales {
    Scan scan{.values = {}, .end = end, .out = {}};
    for (const auto& [name, v] : flat.parameters) {
        scan.values.emplace(name, v);
    }
    scan.values.emplace("time", 0.0);
    for (const Equation& equation : flat.equations) {
        scan.walk(equation.residual);
    }
    for (const Event& event : flat.events) {
        scan.walk(event.when);
        for (const auto& [target, v] : event.assign) {
            scan.walk(v);
        }
    }
    for (const Sampler& sampler : flat.samplers) {
        for (const auto& [target, v] : sampler.assign) {
            scan.walk(v);
        }
    }
    for (const Delay& delay : flat.delays) {
        scan.walk(delay.input);
    }
    // What an input does, a delayed one does later.
    InputScales& out = scan.out;
    for (int round = 0; round < 3; ++round) {
        const auto windows = out.windows;
        const auto stops = out.stops;
        for (const Delay& delay : flat.delays) {
            for (const Window& w : windows) {
                const Window later{.from = w.from + delay.tau, .to = w.to + delay.tau,
                                   .step = w.step};
                const bool known = std::ranges::any_of(out.windows, [&](const Window& other) {
                    return std::abs(other.from - later.from) <= 1e-9 * end &&
                           other.step <= later.step;
                });
                if (!known && later.from < end && out.windows.size() < 1000) {
                    out.windows.push_back(later);
                }
            }
            for (const double t : stops) {
                if (t + delay.tau < end && out.stops.size() < 1000) {
                    out.stops.insert(t + delay.tau);
                }
            }
        }
    }
    return out;
}

}  // namespace nimblecas::sim::detail
