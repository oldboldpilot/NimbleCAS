// Implementation of nimblecas.model_diagrams.
// @author Olumuyiwa Oluwasanmi

module nimblecas.model_diagrams;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.blocks;
import nimblecas.diagram;
import nimblecas.graphics;
import nimblecas.simulation;

namespace nimblecas::model_diagrams {

namespace {

struct PinPlace {
    std::size_t component{0};
    std::size_t pin{0};
    [[nodiscard]] auto operator<=>(const PinPlace&) const = default;
};
// From an output to an input.
struct Signal {
    PinPlace from;
    PinPlace to;
};
struct Wiring {
    std::vector<Signal> signals;
    std::vector<std::pair<PinPlace, PinPlace>> lines;  // physical
};

auto is_signal(const sim::Pin& p) -> bool { return p.domain == sim::Domain::input || p.domain == sim::Domain::output; }
auto pin_at(const sim::Model& m, PinPlace p) -> const sim::Pin& { return m.components[p.component].pins[p.pin]; }

auto wiring_of(const sim::Model& m) -> Result<Wiring> {
    std::map<std::string, PinPlace, std::less<>> places;
    std::set<std::string_view> names;
    for (std::size_t i = 0; i < m.components.size(); ++i) {
        const sim::Component& c = m.components[i];
        if (!names.insert(c.name).second) {
            return make_error<Wiring>(MathError::domain_error);
        }
        for (std::size_t k = 0; k < c.pins.size(); ++k) {
            places.emplace(c.name + "." + c.pins[k].name, PinPlace{i, k});
        }
    }
    Wiring out;
    // The signal pins that hang together; each group is known by its first pin.
    std::map<PinPlace, PinPlace> parent;
    const auto root = [&](PinPlace p) {
        parent.emplace(p, p);
        while (parent.at(p) != p) {
            p = parent.at(p);
        }
        return p;
    };
    for (const auto& [a, b] : m.connections) {
        const auto one = places.find(a);
        const auto other = places.find(b);
        if (one == places.end() || other == places.end() || is_signal(pin_at(m, one->second)) != is_signal(pin_at(m, other->second))) {
            return make_error<Wiring>(MathError::domain_error);
        }
        if (is_signal(pin_at(m, one->second))) {
            const PinPlace first = root(one->second);
            const PinPlace second = root(other->second);
            parent.at(std::max(first, second)) = std::min(first, second);
        } else {
            out.lines.emplace_back(one->second, other->second);
        }
    }
    std::map<PinPlace, std::vector<PinPlace>> groups;
    for (const auto& [p, ignored] : parent) {
        groups[root(p)].push_back(p);
    }
    for (const auto& [ignored, pins] : groups) {
        for (const PinPlace from : pins) {
            for (const PinPlace to : pins) {
                if (pin_at(m, from).domain == sim::Domain::output && pin_at(m, to).domain == sim::Domain::input) {
                    out.signals.push_back({from, to});
                }
            }
        }
    }
    return out;
}

auto label_of(const sim::Component& c, bool parameters) -> std::string {
    std::string numbers;
    for (const auto& [name, value] : c.parameters) {
        numbers += std::format("{}{} = {}", numbers.empty() ? "" : ", ", name, value);
    }
    return parameters && !numbers.empty() ? c.name + " (" + numbers + ")" : c.name;
}

auto network_of(const sim::Model& m, const Wiring& w, bool parameters) -> diagram::Network {
    diagram::Network out;
    for (const sim::Component& c : m.components) {
        const auto physical = std::ranges::count_if(c.pins, [](const sim::Pin& p) { return !is_signal(p); });
        const auto shape = physical == 0 ? diagram::Shape::box : c.pins.size() == 1 ? diagram::Shape::ellipse : diagram::Shape::rounded;
        out.nodes.push_back({label_of(c, parameters), shape});
    }
    const auto many = [&](PinPlace p) { return m.components[p.component].pins.size() > 2; };
    for (const auto& [a, b] : w.lines) {
        out.edges.push_back({.from = a.component, .to = b.component, .label = many(a) || many(b) ? pin_at(m, a).name + " - " + pin_at(m, b).name : "", .arrow = false});
    }
    for (const Signal& s : w.signals) {
        out.edges.push_back({.from = s.from.component, .to = s.to.component, .label = many(s.to) ? pin_at(m, s.to).name : ""});
    }
    return out;
}

// The number of a pin among the inputs or the outputs of its component.
auto port_of(const sim::Model& m, PinPlace p) -> std::size_t {
    const auto& pins = m.components[p.component].pins;
    const sim::Domain domain = pins[p.pin].domain;
    return static_cast<std::size_t>(std::ranges::count_if(pins | std::views::take(p.pin), [domain](const sim::Pin& q) { return q.domain == domain; }));
}

}  // namespace

auto model_network(const sim::Model& m, bool parameters) -> Result<diagram::Network> {
    return wiring_of(m).transform([&](const Wiring& w) { return network_of(m, w, parameters); });
}

auto model_diagram(const sim::Model& m, const ModelOptions& options) -> Result<graphics::Scene> {
    return wiring_of(m).and_then([&](const Wiring& w) -> Result<graphics::Scene> {
        const diagram::Options page{options.title, options.dark};
        const bool signals_only = std::ranges::all_of(m.components, [](const sim::Component& c) { return std::ranges::all_of(c.pins, is_signal); });
        const diagram::Network network = network_of(m, w, options.parameters);
        if (signals_only) {
            std::vector<diagram::Block> blocks;
            for (const sim::Component& c : m.components) {
                const auto count = [&](sim::Domain d) { return static_cast<std::size_t>(std::ranges::count(c.pins, d, &sim::Pin::domain)); };
                blocks.push_back({label_of(c, options.parameters), count(sim::Domain::input), count(sim::Domain::output)});
            }
            std::vector<diagram::Wire> wires;
            for (const Signal& s : w.signals) {
                wires.push_back({s.from.component, port_of(m, s.from), s.to.component, port_of(m, s.to)});
            }
            // Too many blocks or ports for one: a network of them.
            return diagram::block_diagram(blocks, wires, page).or_else([&](MathError) { return diagram::draw(network, diagram::Layout::layered, page); });
        }
        if (!w.signals.empty()) {
            return diagram::draw(network, diagram::Layout::layered, page);
        }
        // Circuits and the like have no direction, and most can be drawn without crossings.
        return diagram::draw(network, diagram::Layout::planar, page).or_else([&](MathError) { return diagram::draw(network, diagram::Layout::force, page); }).or_else([&](MathError) {
            return diagram::draw(network, diagram::Layout::layered, page);
        });
    });
}

auto model_diagram(std::string_view text, const ModelOptions& options) -> Result<graphics::Scene> {
    return sim::parse_model(text).transform_error([](const sim::ModelError& e) { return e.code; }).and_then([&](const sim::Model& m) { return model_diagram(m, options); });
}

}  // namespace nimblecas::model_diagrams
