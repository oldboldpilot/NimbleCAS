// Systems of independent events for nimblecas.reliability.
// @author Olumuyiwa Oluwasanmi

module nimblecas.reliability;

import std;
import nimblecas.boolean_functions;
import nimblecas.core;
import nimblecas.railway;

namespace nimblecas {
namespace {

using boolean::Bdd;
using boolean::Family;
using boolean::Operation;
using Sets = std::vector<std::vector<std::size_t>>;
constexpr std::size_t kMostSets = 1'000'000;
constexpr std::size_t kMostEvents = 10'000;

template <class T>
auto fail(MathError e = MathError::domain_error) -> Result<T> { return make_error<T>(e); }
auto are_probabilities(std::span<const double> p) -> bool { return std::ranges::all_of(p, [](double v) { return v >= 0.0 && v <= 1.0; }); }

auto either(const Bdd& a, const Bdd& b) -> Result<Bdd> { return Bdd::apply(Operation::either, a, b); }
auto both(const Bdd& a, const Bdd& b) -> Result<Bdd> { return Bdd::apply(Operation::both, a, b); }
// Families of the minimal sets of events that make something happen.
auto either(const Family& a, const Family& b) -> Result<Family> { return a.united(b).and_then([](const Family& f) { return f.minimal(); }); }
auto both(const Family& a, const Family& b) -> Result<Family> { return a.joined(b).and_then([](const Family& f) { return f.minimal(); }); }

// The top as a T, from `events` with what stands for each event. "At least j of the inputs" is built up input by input.
template <class T>
auto top_of(std::vector<T> parts, const std::vector<SystemGate>& gates, const T& always, const T& never) -> Result<T> {
    return try_for_each(gates,
                        [&](const SystemGate& gate) {
                            std::vector<T> least(gate.least + 1, never);
                            least.front() = always;
                            return try_for_each(gate.inputs, [&](std::size_t input) {
                                       return try_for_each(std::views::iota(std::size_t{1}, least.size()) | std::views::reverse, [&](std::size_t j) {
                                           const std::size_t fewer = j - 1;
                                           return both(least[fewer], parts[input]).and_then([&](const T& with) { return either(least[j], with); }).transform([&](T next) { least[j] = std::move(next); });
                                       });
                                   })
                                .transform([&] { parts.push_back(std::move(least.back())); });
                        })
        .transform([&] { return std::move(parts.back()); });
}
auto valid(std::size_t events, const std::vector<SystemGate>& gates) -> bool {
    std::size_t known = events;
    return events > 0 && !gates.empty() && std::ranges::all_of(gates, [&](const SystemGate& gate) {
        std::vector<std::size_t> inputs = gate.inputs;
        std::ranges::sort(inputs);
        const bool good = gate.least >= 1 && gate.least <= inputs.size() && inputs.back() < known && std::ranges::adjacent_find(inputs) == inputs.end();
        ++known;
        return good;
    });
}

auto listed(const Family& family) -> Result<Sets> {
    return family.sets(kMostSets).transform([](Sets sets) {
        std::ranges::stable_sort(sets, {}, [](const std::vector<std::size_t>& s) { return s.size(); });
        return sets;
    });
}

}  // namespace

struct EventSystem::State {
    std::size_t events{};
    std::vector<SystemGate> gates;
    Bdd top;

    [[nodiscard]] auto minimal() const -> Result<Family> {
        return zip_results(Family::from_sets(events, std::vector<std::vector<std::size_t>>{{}}), Family::none(events)).and_then(unpacked([&](const Family& always, const Family& never) {
            return try_transform(std::views::iota(std::size_t{0}, events), [&](std::size_t i) { return Family::from_sets(events, std::vector<std::vector<std::size_t>>{{i}}); })
                .and_then([&](std::vector<Family> parts) { return top_of(std::move(parts), gates, always, never); });
        }));
    }
};

EventSystem::EventSystem(std::shared_ptr<const State> state) : state_(std::move(state)) {}

auto EventSystem::from_gates(std::size_t events, std::vector<SystemGate> gates) -> Result<EventSystem> {
    if (events > Bdd::kMostVariables) {
        return fail<EventSystem>(MathError::not_implemented);
    }
    if (!valid(events, gates)) {
        return fail<EventSystem>();
    }
    return zip_results(Bdd::constant(events, true), Bdd::constant(events, false))
        .and_then(unpacked([&](const Bdd& always, const Bdd& never) {
            return try_transform(std::views::iota(std::size_t{0}, events), [&](std::size_t i) { return Bdd::variable(events, i); }).and_then([&](std::vector<Bdd> parts) {
                return top_of(std::move(parts), gates, always, never);
            });
        }))
        .transform([&](Bdd top) { return EventSystem(std::make_shared<const State>(events, std::move(gates), std::move(top))); });
}
auto EventSystem::from_sets(std::size_t events, std::span<const std::vector<std::size_t>> sets) -> Result<EventSystem> {
    std::vector<SystemGate> gates;
    SystemGate any{.least = 1, .inputs = {}};
    for (std::vector<std::size_t> set : sets) {
        std::ranges::sort(set);
        const auto repeated = std::ranges::unique(set);
        set.erase(repeated.begin(), repeated.end());
        if (set.empty() || set.back() >= events) {
            return fail<EventSystem>();
        }
        any.inputs.push_back(events + gates.size());
        const std::size_t size = set.size();
        gates.push_back({.least = size, .inputs = std::move(set)});
    }
    gates.push_back(std::move(any));
    return from_gates(events, std::move(gates));
}

auto EventSystem::events() const -> std::size_t { return state_->events; }
auto EventSystem::probability(std::span<const double> p) const -> Result<double> {
    return p.size() == state_->events && are_probabilities(p) ? state_->top.probability(p) : fail<double>();
}
auto EventSystem::happens(const std::vector<bool>& events) const -> Result<bool> { return state_->top.evaluate(events); }

auto EventSystem::importance(std::span<const double> p) const -> Result<std::vector<EventImportance>> {
    return zip_results(probability(p), minimal_sets()).and_then(unpacked([&](double top, const Sets& sets) {
        if (top == 0.0) {
            return fail<std::vector<EventImportance>>(MathError::undefined_value);
        }
        return try_transform(std::views::iota(std::size_t{0}, p.size()), [&](std::size_t i) {
            std::vector<double> changed(p.begin(), p.end());
            const auto when = [&](double value) {
                changed[i] = value;
                return probability(changed);
            };
            const Result<double> with = when(1.0);
            const Result<double> without = when(0.0);
            const Sets own = sets | std::views::filter([&](const std::vector<std::size_t>& s) { return std::ranges::binary_search(s, i); }) | std::ranges::to<Sets>();
            const Result<double> through = own.empty() ? Result<double>{0.0} : from_sets(p.size(), own).and_then([&](const EventSystem& s) { return s.probability(p); });
            return zip_results(with, without, through).and_then(unpacked([&](double high, double low, double part) {
                const EventImportance out{.birnbaum = high - low, .criticality = (high - low) * (p[i] / top), .fussell_vesely = part / top, .achievement = high / top, .prevented = low / top};
                return std::isfinite(out.achievement) && std::isfinite(out.criticality) ? Result<EventImportance>{out} : fail<EventImportance>(MathError::overflow);
            }));
        });
    }));
}

auto EventSystem::minimal_sets() const -> Result<Sets> { return state_->minimal().and_then(listed); }
auto EventSystem::preventing_sets() const -> Result<Sets> {
    return state_->minimal().and_then([](const Family& f) { return f.hitting_sets(); }).and_then(listed);
}

auto success_count_law(std::span<const double> p) -> Result<std::vector<double>> {
    if (!are_probabilities(p)) {
        return fail<std::vector<double>>();
    }
    if (p.size() > kMostEvents) {
        return fail<std::vector<double>>(MathError::not_implemented);
    }
    std::vector<double> law{1.0};
    for (const double v : p) {
        law.push_back(0.0);
        for (std::size_t k = law.size() - 1; k > 0; --k) {
            const std::size_t fewer = k - 1;
            law[k] = law[k] * (1.0 - v) + law[fewer] * v;
        }
        law.front() *= 1.0 - v;
    }
    return law;
}

auto run_probability(std::span<const double> p, std::size_t k) -> Result<double> {
    if (k == 0 || !are_probabilities(p)) {
        return fail<double>();
    }
    if (p.size() > kMostEvents || k > kMostEvents) {
        return fail<double>(MathError::not_implemented);
    }
    // The probabilities that no run of k has been seen and the last one has the length 0, 1, ..., k - 1.
    std::vector<double> length(k);
    length.front() = 1.0;
    double seen = 0.0;
    for (const double v : p) {
        seen += length.back() * v;
        const double all = std::ranges::fold_left(length, 0.0, std::plus{});
        std::ranges::shift_right(length, 1);
        length.front() = 0.0;
        std::ranges::transform(length, length.begin(), [&](double q) { return q * v; });
        length.front() = all * (1.0 - v);
    }
    return std::min(seen, 1.0);
}

auto availability(double failure_rate, double repair_rate, double time) -> Result<double> {
    if (!(failure_rate > 0.0) || !(repair_rate > 0.0) || !std::isfinite(failure_rate) || !std::isfinite(repair_rate) || !(time >= 0.0)) {
        return fail<double>();
    }
    const double late = 1.0 / (1.0 + failure_rate / repair_rate);
    const double lost = 1.0 / (1.0 + repair_rate / failure_rate);
    return time == 0.0 ? 1.0 : std::min(late + lost * std::exp(-(failure_rate * time) - repair_rate * time), 1.0);
}

}  // namespace nimblecas
