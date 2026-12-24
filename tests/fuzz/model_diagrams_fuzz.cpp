// Fuzz tests for nimblecas.model_diagrams (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Models are put together from random connections. The network has what the connections say, found here pin by pin.

import std;
import nimblecas.core;
import nimblecas.diagram;
import nimblecas.graphics;
import nimblecas.model_diagrams;
import nimblecas.simulation;
import nimblecas.scene_fuzz;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::model_diagrams;

namespace {

auto any_model(fuzz::Source& s) -> sim::Model {
    sim::Model m;
    const std::size_t count = 1 + s.below(9);
    const bool signals = s.chance(0.7);
    const bool wires = s.chance(0.7);
    for (std::size_t i = 0; i < count; ++i) {
        const std::string name = std::format("c{}", s.chance(0.99) ? i : 0);
        const std::size_t first = signals ? 0 : 4;
        switch (first + s.below(wires ? 8 - first : 4)) {
            case 0: m.components.push_back(sim::gain(name, 2.0)); break;
            case 1: m.components.push_back(sim::sum_block(name, 1.0, -1.0)); break;
            case 2: m.components.push_back(sim::source(name, sim::time_symbol())); break;
            case 3: m.components.push_back(sim::integrator(name)); break;
            case 4: m.components.push_back(sim::resistor(name, 1e3)); break;
            case 5: m.components.push_back(sim::ground(name)); break;
            case 6: m.components.push_back(sim::op_amp(name)); break;
            default: m.components.push_back(sim::signal_voltage_source(name)); break;
        }
    }
    const auto pin = [&] {
        const sim::Component& c = m.components.at(s.below(count));
        return std::pair{c.name + "." + c.pins.at(s.below(c.pins.size())).name, c.pins.front().domain};
    };
    for (std::uint64_t k = s.below(14); k > 0; --k) {
        const auto a = pin();
        m.connections.emplace_back(a.first, pin().first);
    }
    if (s.chance(0.7)) {
        // Mostly such that a signal meets a signal.
        const auto signal = [&](const std::string& name) {
            for (const sim::Component& c : m.components) {
                for (const sim::Pin& p : c.pins) {
                    if (c.name + "." + p.name == name) {
                        return p.domain == sim::Domain::input || p.domain == sim::Domain::output;
                    }
                }
            }
            return false;
        };
        std::erase_if(m.connections, [&](const auto& c) { return signal(c.first) != signal(c.second); });
    }
    return m;
}

auto network_says_the_connections(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const sim::Model m = any_model(s);
    const auto network = model_network(m);
    // Every pin with its component and kind, and what hangs together, by spreading along the connections.
    struct Pin {
        std::string name;
        std::size_t component;
        sim::Domain domain;
    };
    std::vector<Pin> pins;
    std::set<std::string> names;
    for (std::size_t i = 0; i < m.components.size(); ++i) {
        names.insert(m.components[i].name);
        for (const sim::Pin& p : m.components[i].pins) {
            pins.push_back({m.components[i].name + "." + p.name, i, p.domain});
        }
    }
    const auto find = [&](const std::string& name) { return std::ranges::find(pins, name, &Pin::name); };
    const auto signal = [](sim::Domain d) { return d == sim::Domain::input || d == sim::Domain::output; };
    const bool good = names.size() == m.components.size() && std::ranges::all_of(m.connections, [&](const auto& c) { return signal(find(c.first)->domain) == signal(find(c.second)->domain); });
    if (!network || !good) {
        return network.has_value() == good ? fuzz::pass() : fuzz::Verdict{good ? "refused" : "accepted"};
    }
    std::multiset<std::tuple<std::size_t, std::size_t, bool>> expected;
    for (const auto& [a, b] : m.connections) {
        if (!signal(find(a)->domain)) {
            expected.emplace(find(a)->component, find(b)->component, false);
        }
    }
    for (const Pin& from : pins) {
        if (from.domain != sim::Domain::output) {
            continue;
        }
        std::set<std::string> reached{from.name};
        for (bool grown = true; grown;) {
            grown = false;
            for (const auto& [a, b] : m.connections) {
                if (reached.contains(a) != reached.contains(b)) {
                    reached.insert({a, b});
                    grown = true;
                }
            }
        }
        for (const Pin& to : pins) {
            if (to.domain == sim::Domain::input && reached.contains(to.name)) {
                expected.emplace(from.component, to.component, true);
            }
        }
    }
    std::multiset<std::tuple<std::size_t, std::size_t, bool>> found;
    for (const diagram::Edge& e : network.value_or(diagram::Network{}).edges) {
        found.emplace(e.from, e.to, e.arrow);
    }
    return found == expected ? fuzz::pass() : fuzz::Verdict{std::format("{} edges, not {}", found.size(), expected.size())};
}

auto draws(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    ModelOptions options;
    options.title = scene_fuzz::any_words(s);
    options.dark = s.chance(0.5);
    options.parameters = s.chance(0.5);
    const sim::Model m = any_model(s);
    return scene_fuzz::sound_scene(model_diagram(m, options));
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.model_diagrams", 300)
        .law("model_network", network_says_the_connections, seeds)
        .law("model_diagram", draws, seeds)
        .function("model_diagram: text", [](const std::string& text) { return model_diagram(text).has_value(); }, fuzz::any_string(60))
        .run();
}
