// Fuzz tests for nimblecas.filter.
// @author Olumuyiwa Oluwasanmi
//
// Every key of the set is found, whatever the keys are. The share of foreign keys that are found is held to
// the probability of the filter, with room for six standard deviations.

import std;
import nimblecas.core;
import nimblecas.filter;
import nimblecas.fuzz;
import nimblecas.rng;

using namespace nimblecas;

namespace {

using Keys = std::vector<std::uint64_t>;

// Different kinds of sets: random numbers, neighbours, multiples of a large step, and few with many repeats.
auto keys_of(std::int64_t count, std::int64_t kind, std::int64_t seed) -> Keys {
    const auto start = splitmix64(static_cast<std::uint64_t>(seed));
    return std::views::iota(std::uint64_t{0}, static_cast<std::uint64_t>(count)) | std::views::transform([=](std::uint64_t i) {
               switch (kind) {
               case 0: return splitmix64(start + i);
               case 1: return start + i;
               case 2: return start + (i << 40U);
               default: return start + i % 7;
               }
           }) |
           std::ranges::to<std::vector>();
}

// Whether `found` of `asked` foreign keys is too many for that probability.
auto too_many(std::size_t found, std::size_t asked, double probability) -> bool {
    const double mean = static_cast<double>(asked) * probability;
    return static_cast<double>(found) > mean + 6.0 * std::sqrt(mean) + 6.0;
}

template <class Filter>
auto membership(std::int64_t count, std::int64_t kind, std::int64_t seed) -> fuzz::Verdict {
    const Keys keys = keys_of(count, kind, seed);
    const std::set<std::uint64_t> exact(keys.begin(), keys.end());
    return Filter::build(keys)
        .transform([&](const Filter& filter) -> fuzz::Verdict {
            if (filter.size() != exact.size()) {
                return "the number of keys";
            }
            if (!std::ranges::all_of(keys, [&](std::uint64_t key) { return filter.contains(key); })) {
                return "a key of the set is not found";
            }
            if (exact.size() > 1000 && filter.table_size() > 7 * exact.size() / 4) {
                return "the table is too large";
            }
            constexpr std::size_t asked = 20000;
            std::size_t found = 0;
            for (std::uint64_t i = 0; i < asked; ++i) {
                // Foreign keys near those of the set, and far from them.
                const std::uint64_t key = i % 2 == 0 ? splitmix64(~i) : keys.empty() ? i : keys.front() - 1 - i;
                found += static_cast<std::size_t>(!exact.contains(key) && filter.contains(key));
            }
            return too_many(found, asked, std::ldexp(1.0, -static_cast<int>(filter.bit_width())))
                       ? fuzz::Verdict{std::format("{} of {} foreign keys are found", found, asked)}
                       : fuzz::pass();
        })
        .value_or("not built");
}

// A cuckoo filter against a multiset, through additions and removals.
auto additions_and_removals(std::int64_t capacity, std::int64_t steps, std::int64_t seed) -> fuzz::Verdict {
    return CuckooFilter::make(static_cast<std::size_t>(capacity))
        .transform([&](CuckooFilter filter) -> fuzz::Verdict {
            std::multiset<std::uint64_t> exact;
            std::uint64_t random = splitmix64(static_cast<std::uint64_t>(seed));
            for (std::int64_t step = 0; step < steps; ++step) {
                random = splitmix64(random);
                if (random % 3 != 0) {
                    const std::uint64_t key = splitmix64(random % static_cast<std::uint64_t>(2 * capacity + 3));
                    if (filter.insert(key)) {
                        exact.insert(key);
                    }
                } else if (!exact.empty()) {
                    const auto next = exact.lower_bound(splitmix64(random));
                    const auto gone = next == exact.end() ? exact.begin() : next;
                    if (!filter.erase(*gone)) {
                        return "a key of the set cannot be erased";
                    }
                    exact.erase(gone);
                }
                if (filter.size() != exact.size()) {
                    return "the number of keys";
                }
            }
            if (!std::ranges::all_of(exact, [&](std::uint64_t key) { return filter.contains(key); })) {
                return "a key of the set is not found";
            }
            constexpr std::size_t asked = 20000;
            std::size_t found = 0;
            for (std::uint64_t i = 0; i < asked; ++i) {
                const std::uint64_t key = splitmix64(~i);
                found += static_cast<std::size_t>(!exact.contains(key) && filter.contains(key));
            }
            return too_many(found, asked, std::ldexp(1.0, -13)) ? fuzz::Verdict{std::format("{} foreign keys are found", found)} : fuzz::pass();
        })
        .value_or("not made");
}

// A full filter refuses a key and still has all the others.
auto a_full_filter(std::int64_t capacity, std::int64_t seed) -> fuzz::Verdict {
    return CuckooFilter::make(static_cast<std::size_t>(capacity))
        .transform([&](CuckooFilter filter) -> fuzz::Verdict {
            Keys added;
            for (std::uint64_t i = 0; i < filter.slot_count() + 1; ++i) {
                const std::uint64_t key = splitmix64(static_cast<std::uint64_t>(seed) + i);
                if (filter.insert(key)) {
                    added.push_back(key);
                }
            }
            if (added.size() > filter.slot_count() || added.size() != filter.size() || added.size() < static_cast<std::size_t>(capacity)) {
                return std::format("{} keys in {} places", added.size(), filter.slot_count());
            }
            if (!std::ranges::all_of(added, [&](std::uint64_t key) { return filter.contains(key); })) {
                return "a key was lost when another one was refused";
            }
            for (const std::uint64_t key : added) {
                if (!filter.erase(key)) {
                    return "a key cannot be erased";
                }
            }
            return filter.size() == 0 && std::ranges::none_of(added, [&](std::uint64_t key) { return filter.contains(key); })
                       ? fuzz::pass()
                       : fuzz::Verdict{"not empty at the end"};
        })
        .value_or("not made");
}

// The three places of a hash value are different places of the table.
template <class Slots>
auto places(std::int64_t keys, std::uint64_t hash) -> fuzz::Verdict {
    const Slots slots(static_cast<std::size_t>(keys));
    const auto [a, b, c] = slots.places(hash);
    return a < b && b < c && c < slots.table_size() ? fuzz::pass() : fuzz::Verdict{std::format("{} {} {} of {}", a, b, c, slots.table_size())};
}

template <class Filter>
auto of_texts(const std::vector<std::string>& texts) -> fuzz::Verdict {
    const std::vector<std::string_view> views(texts.begin(), texts.end());
    const auto keys = views | std::views::transform(hash_string_64) | std::ranges::to<std::vector>();
    return Filter::build_strings(views)
        .and_then([&](const Filter& of_views) {
            return Filter::build(keys).transform([&](const Filter& of_keys) -> fuzz::Verdict {
                return std::ranges::all_of(views, [&](std::string_view text) { return of_views.contains_string(text) && of_keys.contains_string(text); }) &&
                               of_views.size() == of_keys.size()
                           ? fuzz::pass()
                           : fuzz::Verdict{"a text is not found"};
            });
        })
        .value_or("not built");
}

}  // namespace

auto main() -> int {
    const auto counts = fuzz::mixed(fuzz::integers(0, 40), fuzz::integers(40, 4000), 0.5);
    const auto kinds = fuzz::integers(0, 3);
    const auto seeds = fuzz::integers(0, 1'000'000'000);
    const auto capacities = fuzz::mixed(fuzz::integers(0, 30), fuzz::integers(30, 2000), 0.5);
    const auto texts = fuzz::vectors_of(fuzz::any_string(12), 0, 30);
    return fuzz::Suite("fuzz: nimblecas.filter", 300)
        .law("BinaryFuse8 membership", membership<BinaryFuse8>, counts, kinds, seeds)
        .law("BinaryFuse16 membership", membership<BinaryFuse16>, counts, kinds, seeds)
        .law("XorFilter8 membership", membership<XorFilter8>, counts, kinds, seeds)
        .law("XorFilter16 membership", membership<XorFilter16>, counts, kinds, seeds)
        .law("CuckooFilter insert erase contains", additions_and_removals, capacities, fuzz::integers(0, 6000), seeds)
        .law("CuckooFilter that is full", a_full_filter, capacities, seeds)
        .law("XorSlots::places table_size", places<XorSlots>, fuzz::integers(0, 1 << 28), fuzz::Arbitrary<std::uint64_t>::make())
        .law("FuseSlots::places table_size", places<FuseSlots>, fuzz::integers(0, 1 << 28), fuzz::Arbitrary<std::uint64_t>::make())
        .law("build_strings contains_string", of_texts<BinaryFuse16>, texts)
        .law("build_strings contains_string of an xor filter", of_texts<XorFilter8>, texts)
        .function("hash_string_64", [](const std::string& text) { return hash_string_64(text); }, fuzz::any_string(40))
        .function("predefined_function_filter", [](const std::string& name) { return predefined_function_filter().contains_string(name); },
                  fuzz::any_string(12))
        .run();
}
