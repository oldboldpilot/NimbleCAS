// Fuzz tests for nimblecas.random_sampling (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws are those that every single result obeys; the chances are in the unit tests, except for
// the table of aliases, which can be read exactly.

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.fuzz;
import nimblecas.random_sampling;

using namespace nimblecas;
using namespace nimblecas::sampling;

namespace {

using i64 = std::int64_t;
using u64 = std::uint64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto is_permutation_of_all(Indices p) -> bool {
    std::ranges::sort(p);
    return std::ranges::equal(p, std::views::iota(std::size_t{0}, p.size()));
}

auto bounds(u64 seed, u64 bound) -> fuzz::Verdict {
    Rng rng = Rng::seeded(seed);
    const auto x = uniform_below(rng, bound);
    return bound == 0 ? holds(!x, "accepted 0") : holds(*x < bound, "not below");
}
auto orders(u64 seed, u64 size) -> fuzz::Verdict {
    Rng rng = Rng::seeded(seed);
    const std::size_t n = size > 300 ? size | kMostItems << 1 : size;
    const auto p = random_permutation(rng, n);
    const auto cycle = random_cycle(rng, n);
    const auto moved = random_derangement(rng, n);
    if (n > 300) {
        return holds(!p && !cycle && !moved, "accepted too many");
    }
    if (!is_permutation_of_all(*p) || !is_permutation_of_all(*cycle) || p->size() != n || cycle->size() != n) {
        return "no permutation";
    }
    std::size_t length = 0;
    for (std::size_t at = 0; length < n && (at != 0 || length == 0); ++length) {
        at = cycle->at(at);
    }
    if (length != n) {
        return "more than one cycle";
    }
    if (n == 1) {
        return holds(!moved, "a derangement of one");
    }
    if (!is_permutation_of_all(*moved) || moved->size() != n || std::ranges::any_of(std::views::zip(*moved, std::views::iota(std::size_t{0})), [](const auto& e) { return std::get<0>(e) == std::get<1>(e); })) {
        return "a fixed point";
    }
    auto bag = *p | std::views::transform([](std::size_t i) { return i / 2; }) | std::ranges::to<std::deque<std::size_t>>();
    auto mixed = bag;
    shuffle_in_place(mixed, rng);
    std::ranges::sort(bag);
    std::ranges::sort(mixed);
    return holds(bag == mixed, "shuffling changes the elements");
}
auto samples(u64 seed, u64 n, u64 k) -> fuzz::Verdict {
    Rng rng = Rng::seeded(seed);
    const std::size_t wanted = k > 400 ? k | kMostItems << 1 : k;
    const auto good = [&](const Result<Indices>& s) {
        return s && s->size() == wanted && std::ranges::is_sorted(*s, std::less_equal{}) == (wanted < 2 || std::ranges::adjacent_find(*s, std::greater_equal{}) == s->end()) &&
               std::ranges::adjacent_find(*s, std::greater_equal{}) == s->end() && (s->empty() || s->back() < n);
    };
    const auto quick = floyd_sample(rng, n, wanted);
    if (wanted > n || wanted > 400) {
        return holds(!quick && !selection_sample(rng, n, wanted), "accepted too many");
    }
    if (!good(quick)) {
        return "floyd_sample";
    }
    const std::size_t few = n > 5000 ? n | std::size_t{1} << 40 : n;
    const auto slow = selection_sample(rng, few, wanted);
    return few > 5000 ? holds(!slow, "accepted too large a set") : holds(good(slow), "selection_sample");
}
auto reservoirs(u64 seed, i64 capacity, i64 offers, const std::vector<double>& weights) -> fuzz::Verdict {
    const auto most = static_cast<std::size_t>(capacity);
    auto plain = Reservoir<i64>::make(most, Rng::seeded(seed));
    auto weighted = WeightedReservoir<std::size_t>::make(most, Rng::seeded(seed));
    if (capacity == 0) {
        return holds(!plain && !weighted, "accepted no room");
    }
    for (i64 i = 0; i < offers; ++i) {
        plain->offer(i);
    }
    const std::set<i64> kept(plain->sample().begin(), plain->sample().end());
    if (kept.size() != static_cast<std::size_t>(std::min(capacity, offers)) || kept.size() != plain->sample().size() || (!kept.empty() && *kept.rbegin() >= offers) ||
        plain->offered() != static_cast<u64>(offers)) {
        return "Reservoir";
    }
    std::size_t positive = 0;
    for (std::size_t i = 0; i < weights.size(); ++i) {
        const double w = weights[i];
        if (weighted->offer(i, w).has_value() != (w >= 0 && std::isfinite(w))) {
            return "a weight is misjudged";
        }
        positive += w > 0 && std::isfinite(w) ? 1 : 0;
    }
    const auto sample = weighted->sample();
    return holds(sample.size() == std::min(most, positive) && std::set<std::size_t>(sample.begin(), sample.end()).size() == sample.size() &&
                     std::ranges::all_of(sample, [&](std::size_t i) { return weights.at(i) > 0; }), "WeightedReservoir");
}
auto aliases(u64 seed, const std::vector<double>& weights) -> fuzz::Verdict {
    const auto table = AliasTable::make(weights);
    const double sum = std::ranges::fold_left(weights, 0.0, std::plus{});
    if (!(sum > 0) || !std::isfinite(sum) || !std::ranges::all_of(weights, [](double w) { return w >= 0; })) {
        return holds(!table, "accepted bad weights");
    }
    for (std::size_t i = 0; i < weights.size(); ++i) {
        if (std::abs(table->probability(i) - weights[i] / sum) > 1e-12 || (weights[i] == 0 && table->probability(i) != 0)) {
            return "a chance is wrong";
        }
    }
    Rng rng = Rng::seeded(seed);
    const std::size_t i = table->draw(rng);
    return holds(table->size() == weights.size() && i < weights.size() && weights[i] > 0 && table->probability(weights.size()) == 0, "draw");
}

}  // namespace

auto main() -> int {
    const auto word = fuzz::Arbitrary<u64>::make();
    const auto small = [](i64 most) { return fuzz::mapped(fuzz::integers(0, most), [](i64 x) { return static_cast<u64>(x); }); };
    const auto weight = fuzz::mixed(fuzz::mapped(fuzz::integers(0, 5), [](i64 x) { return static_cast<double>(x); }), fuzz::reals(0, 1), 0.5);
    return fuzz::Suite("fuzz: nimblecas.random_sampling", 1000)
        .function("uniform_below", bounds, word, fuzz::mixed(word, small(9), 0.5))
        .function("random_permutation", orders, word, fuzz::mixed(small(12), word, 0.2))
        .function("random_cycle", orders, word, small(300))
        .function("random_derangement", orders, word, small(6))
        .function("shuffle_in_place", orders, word, small(40))
        .function("selection_sample", samples, word, fuzz::mixed(small(40), small(6000), 0.2), small(20))
        .function("floyd_sample", samples, word, word, fuzz::mixed(small(400), word, 0.1))
        .law("reservoirs", reservoirs, word, fuzz::integers(0, 8), fuzz::integers(0, 60), fuzz::vectors_of(fuzz::mixed(weight, fuzz::any_real(), 0.2), 0, 20))
        .law("AliasTable", aliases, word, fuzz::vectors_of(weight, 0, 40))
        .law("AliasTable_any", aliases, word, fuzz::vectors_of(fuzz::mixed(weight, fuzz::any_real(), 0.1), 0, 5))
        .run();
}
