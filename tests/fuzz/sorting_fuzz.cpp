// Fuzz tests for nimblecas.sorting (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Every sort is compared with std::stable_sort on records that carry their original position, so a
// lost element, a wrong order and a broken promise of stability all show. Comparison counts are
// held to the documented bounds.

import std;
import nimblecas.core;
import nimblecas.sorting;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using i64 = std::int64_t;
using Keys = std::vector<i64>;
using Indices = std::vector<std::size_t>;

struct Item {
    i64 key{};
    std::size_t at{};
    auto operator<=>(const Item&) const = default;
};
using Items = std::vector<Item>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto items(const Keys& keys) -> Items {
    Items out;
    for (const i64 k : keys) {
        out.push_back({k, out.size()});
    }
    return out;
}
auto reference(Items v) -> Items {
    std::ranges::stable_sort(v, {}, &Item::key);
    return v;
}
auto keys_of(const Items& v) -> Keys { return v | std::views::transform(&Item::key) | std::ranges::to<Keys>(); }

enum class Order { stable, any };
// `sorter` sorts items by key.
auto judge(const Items& input, const Items& got, Order order) -> fuzz::Verdict {
    const Items want = reference(input);
    if (order == Order::stable) {
        return holds(got == want, "differs from a stable sort");
    }
    auto same = got;
    std::ranges::sort(same);
    auto all = input;
    std::ranges::sort(all);
    return holds(keys_of(got) == keys_of(want) && same == all, "not sorted, or elements changed");
}
auto sorts(Order order, auto sorter) {
    return [=](const Keys& keys) -> fuzz::Verdict {
        Items v = items(keys);
        sorter(v);
        return judge(items(keys), v, order);
    };
}
// Comparisons and moves of a sort of plain integers.
auto work(const Keys& keys, const auto& sorter) -> sorting::WorkCount {
    return sorting::measure(keys, sorter).work;
}
auto ceil_lg(std::size_t n) -> std::uint64_t {
    return n < 2 ? 0 : static_cast<std::uint64_t>(std::bit_width(n - 1));
}

auto shell(const Keys& keys, i64 which) -> fuzz::Verdict {
    const std::array gaps{sorting::halving_gaps(keys.size()),   sorting::hibbard_gaps(keys.size()),
                          sorting::pratt_gaps(keys.size()),     sorting::ternary_gaps(keys.size()),
                          sorting::sedgewick_gaps(keys.size()), sorting::ciura_gaps(keys.size())};
    Items v = items(keys);
    const auto done = sorting::shell_sort(v, gaps.at(static_cast<std::size_t>(which)), {}, &Item::key);
    return done ? judge(items(keys), v, Order::any) : fuzz::Verdict{"refused its own gaps"};
}
auto any_gaps(const Keys& keys, const Keys& raw) -> fuzz::Verdict {
    const auto gaps = raw | std::views::transform([](i64 g) { return static_cast<std::size_t>(g); }) |
                      std::ranges::to<Indices>();
    const bool legal = !gaps.empty() && gaps.back() == 1 && !std::ranges::contains(gaps, 0U);
    Items v = items(keys);
    const auto done = sorting::shell_sort(v, gaps, {}, &Item::key);
    if (done.has_value() != legal) {
        return "gaps misjudged";
    }
    return legal ? judge(items(keys), v, Order::any) : holds(v == items(keys), "changed on error");
}
auto gaps_are_legal(auto make) {
    return [=](i64 n) -> fuzz::Verdict {
        const auto gaps = make(static_cast<std::size_t>(n));
        return holds(!gaps.empty() && gaps.back() == 1 &&
                         std::ranges::adjacent_find(gaps, std::ranges::less_equal{}) == gaps.end() &&
                         (gaps.front() == 1 || std::cmp_less(gaps.front(), n)),
                     "not descending to 1 from below n");
    };
}

// The bounds of comparisons that the interface promises.
auto comparison_bounds(const Keys& keys) -> fuzz::Verdict {
    const std::uint64_t n = keys.size();
    const auto inversions = sorting::count_inversions(keys);
    const std::uint64_t pairs = n * (n - std::min<std::uint64_t>(n, 1)) / 2;
    if (work(keys, [](auto& r, auto l) { sorting::insertion_sort(r, l); }).comparisons >
        inversions + (n > 0 ? n - 1 : 0)) {
        return "insertion";
    }
    if (work(keys, [](auto& r, auto l) { sorting::binary_insertion_sort(r, l); }).comparisons >
        *sorting::binary_insertion_comparisons(n)) {
        return "binary insertion";
    }
    if (work(keys, [](auto& r, auto l) { sorting::merge_insertion_sort(r, l); }).comparisons >
        *sorting::merge_insertion_comparisons(n)) {
        return "merge insertion";
    }
    if (work(keys, [](auto& r, auto l) { sorting::merge_sort(r, l); }).comparisons > n * ceil_lg(n)) {
        return "merge sort";
    }
    if (work(keys, [](auto& r, auto l) { sorting::heap_sort(r, l); }).comparisons >
        2 * n * (ceil_lg(n) + 1)) {
        return "heap sort";
    }
    if (work(keys, [](auto& r, auto l) { sorting::selection_sort(r, l); }).comparisons != pairs) {
        return "selection";
    }
    return holds(work(keys, [](auto& r, auto l) { static_cast<void>(sorting::sorted_order(r, l)); })
                         .moves == 0, "sorted_order moved an element");
}
// A comparator without any consistency must give a permutation and stay in range.
auto hostile_order(const Keys& keys, i64 seed) -> fuzz::Verdict {
    const auto run = [&](const auto& sorter) {
        std::uint64_t state = static_cast<std::uint64_t>(seed) + 1;
        const auto coin = [&state](i64, i64) {
            state = state * 6364136223846793005U + 1442695040888963407U;
            return (state >> 60 & 1U) != 0;
        };
        Keys v = keys;
        sorter(v, coin);
        std::ranges::sort(v);
        Keys want = keys;
        std::ranges::sort(want);
        return v == want;
    };
    return holds(run([](auto& r, auto l) { sorting::quick_sort(r, l); }) &&
                     run([](auto& r, auto l) { sorting::heap_sort(r, l); }) &&
                     run([](auto& r, auto l) { sorting::merge_sort(r, l); }) &&
                     run([](auto& r, auto l) { sorting::natural_merge_sort(r, l); }) &&
                     run([](auto& r, auto l) { sorting::in_place_merge_sort(r, l); }) &&
                     run([](auto& r, auto l) { sorting::merge_insertion_sort(r, l); }) &&
                     run([](auto& r, auto l) { sorting::bottom_up_heap_sort(r, l); }) &&
                     run([](auto& r, auto l) { sorting::binary_insertion_sort(r, l); }) &&
                     run([](auto& r, auto l) {
                         static_cast<void>(sorting::median_of_medians_select(r, r.size() / 2, l));
                     }),
                 "elements lost under an inconsistent order");
}
auto sorted_order(const Keys& keys) -> fuzz::Verdict {
    const Items v = items(keys);
    const auto order = sorting::sorted_order(v, {}, &Item::key);
    Items moved = v;
    if (!sorting::rearrange(moved, order)) {
        return "not a permutation";
    }
    return holds(moved == reference(v) &&
                     std::ranges::equal(order, moved, {}, {}, &Item::at), "wrong order");
}
auto rearrange(const Keys& picks) -> fuzz::Verdict {
    const auto order = picks | std::views::transform([](i64 p) { return static_cast<std::size_t>(p); }) |
                       std::ranges::to<Indices>();
    auto sorted = order;
    std::ranges::sort(sorted);
    const bool legal = std::ranges::equal(sorted, std::views::iota(std::size_t{0}, order.size()));
    Items v = items(picks);
    if (sorting::rearrange(v, order).has_value() != legal) {
        return "permutation misjudged";
    }
    return holds(legal ? std::ranges::equal(v, order, {}, &Item::at) : v == items(picks), "wrong place");
}

auto counting(const Keys& keys, i64 limit) -> fuzz::Verdict {
    const bool legal = std::ranges::all_of(keys, [&](i64 k) { return k >= 0 && k < limit; });
    Items v = items(keys);
    if (sorting::counting_sort(v, static_cast<std::size_t>(limit), &Item::key).has_value() != legal) {
        return "keys misjudged";
    }
    return legal ? judge(items(keys), v, Order::stable) : holds(v == items(keys), "changed on error");
}
auto radix(const Keys& keys, i64 bits) -> fuzz::Verdict {
    const auto key = [](const Item& i) { return static_cast<std::uint64_t>(i.key); };
    Items v = items(keys);
    if (sorting::radix_sort(v, static_cast<int>(bits), key).has_value() != (bits >= 1 && bits <= 16)) {
        return "digit size misjudged";
    }
    Items want = items(keys);
    std::ranges::stable_sort(want, {}, key);
    Items exchanged = items(keys);
    sorting::radix_exchange_sort(exchanged, key);
    return holds((bits < 1 || bits > 16 || v == want) &&
                     std::ranges::equal(exchanged, want, {}, key, key), "not sorted by bits");
}
auto bucket(const std::vector<double>& keys) -> fuzz::Verdict {
    const bool legal = std::ranges::all_of(keys, [](double k) { return k >= 0 && k < 1; });
    auto v = keys;
    if (sorting::bucket_sort(v).has_value() != legal) {
        return "keys misjudged";
    }
    auto want = keys;
    std::ranges::stable_sort(want);
    return legal ? holds(v == want, "not sorted") : fuzz::pass();
}

auto selects(auto select) {
    return [=](const Keys& keys, i64 rank) -> fuzz::Verdict {
        const auto k = static_cast<std::size_t>(rank);
        auto v = keys;
        const auto got = select(v, k);
        if (k >= keys.size()) {
            return holds(!got && v == keys, "accepted a rank out of range");
        }
        auto want = keys;
        std::ranges::sort(want);
        const auto at = v.begin() + rank;
        const bool split = std::ranges::all_of(v.begin(), at, [&](i64 x) { return x <= *got; }) &&
                           std::ranges::all_of(at, v.end(), [&](i64 x) { return x >= *got; });
        std::ranges::sort(v);
        return holds(got && *got == want.at(k) && split && v == want, "wrong element or partition");
    };
}
auto linear_selection(i64 size, i64 seed) -> fuzz::Verdict {
    // Medians of five need fewer than 24 n comparisons for any input; a sorted one is the test.
    Keys v(static_cast<std::size_t>(size));
    std::iota(v.begin(), v.end(), i64{0});
    std::ranges::rotate(v, v.begin() + seed % size);
    const auto n = static_cast<std::uint64_t>(size);
    return holds(work(v, [&](auto& r, auto l) {
                     static_cast<void>(sorting::median_of_medians_select(r, v.size() / 2, l));
                 }).comparisons <= 24 * n + 50, "not linear");
}
auto min_and_max(const Keys& keys) -> fuzz::Verdict {
    const Items v = items(keys);
    const auto got = sorting::min_and_max(v, {}, &Item::key);
    if (v.empty()) {
        return holds(!got, "an empty range has no extremes");
    }
    const Items s = reference(v);
    return holds(got && got->first == s.front() && got->second == s.back() &&
                     work(keys, [](auto& r, auto l) { static_cast<void>(sorting::min_and_max(r, l)); })
                             .comparisons == (3 * keys.size() + 1) / 2 - 2,
                 "wrong extremes or count");
}
auto least_two(const Keys& keys) -> fuzz::Verdict {
    const auto got = sorting::least_two(keys);
    if (keys.size() < 2) {
        return holds(!got, "needs two elements");
    }
    auto s = keys;
    std::ranges::sort(s);
    return holds(got && *got == std::pair{s[0], s[1]} &&
                     work(keys, [](auto& r, auto l) { static_cast<void>(sorting::least_two(r, l)); })
                             .comparisons <= keys.size() - 2 + ceil_lg(keys.size()),
                 "wrong elements or too many comparisons");
}

auto binary_merge(const Keys& a, const Keys& b) -> fuzz::Verdict {
    Items left = reference(items(a));
    Items right = reference(items(b));
    for (Item& i : right) {
        i.at += a.size();
    }
    Items want = left;
    want.insert(want.end(), right.begin(), right.end());
    return holds(sorting::binary_merge(left, right, {}, &Item::key) == reference(want), "not the stable merge");
}
auto binary_merge_count(i64 value, const Keys& b) -> fuzz::Verdict {
    // One element into n: ceil(lg(n + 1)) comparisons, as binary search.
    auto sorted = b;
    std::ranges::sort(sorted);
    std::uint64_t count = 0;
    const auto less = [&count](i64 x, i64 y) {
        ++count;
        return x < y;
    };
    const auto merged = sorting::binary_merge(Keys{value}, sorted, less);
    return holds(merged.size() == b.size() + 1 && count <= ceil_lg(b.size() + 1) + 1, "too many comparisons");
}
auto k_way_merge(const Keys& keys, const Keys& cuts) -> fuzz::Verdict {
    // The keys cut into runs, some of them empty.
    std::vector<Items> runs;
    auto rest = std::span(keys);
    Items all;
    for (const i64 c : cuts) {
        const auto take = std::min(static_cast<std::size_t>(c), rest.size());
        Items run;
        for (const i64 k : rest.first(take)) {
            run.push_back({k, all.size() + run.size()});
        }
        rest = rest.subspan(take);
        all.insert(all.end(), run.begin(), run.end());
        runs.push_back(reference(run));
    }
    std::uint64_t count = 0;
    const auto less = [&count](i64 x, i64 y) {
        ++count;
        return x < y;
    };
    const auto merged = sorting::k_way_merge(runs, less, &Item::key);
    return holds(merged == reference(all) && count <= (all.size() + runs.size()) * ceil_lg(runs.size()),
                 "not the stable merge, or too many comparisons");
}
auto replacement_selection(const Keys& keys, i64 memory) -> fuzz::Verdict {
    const auto m = static_cast<std::size_t>(memory);
    const Items v = items(keys);
    const auto runs = sorting::replacement_selection(v, m, {}, &Item::key);
    if (m == 0) {
        return holds(!runs, "accepted no memory");
    }
    if (!runs || sorting::k_way_merge(*runs, {}, &Item::key) != reference(v)) {
        return "the runs do not merge to the sorted input";
    }
    if (!std::ranges::all_of(*runs, [](const Items& r) { return std::ranges::is_sorted(r, {}, &Item::key); })) {
        return "a run is not sorted";
    }
    // Every run but the last fills the memory at least once.
    if (std::ranges::count_if(*runs, [&](const Items& r) { return r.size() < m; }) > 1 ||
        (runs->size() > 1 && runs->front().size() < m)) {
        return "a run shorter than the memory";
    }
    // One run exactly when no element has m greater ones before it.
    std::size_t most = 0;
    for (std::size_t i = 0; i < keys.size(); ++i) {
        most = std::max(most, static_cast<std::size_t>(std::ranges::count_if(
                                  std::span(keys).first(i), [&](i64 k) { return k > keys[i]; })));
    }
    return holds(keys.empty() || (runs->size() == 1) == (most < m), "number of runs");
}
auto polyphase_distribution(i64 level, i64 tapes) -> fuzz::Verdict {
    const auto t = static_cast<std::size_t>(tapes);
    const auto runs = sorting::polyphase_distribution(static_cast<std::size_t>(level), t);
    if (t < 3) {
        return holds(!runs, "accepted too few tapes");
    }
    if (!runs) {
        return holds(runs == std::unexpected(MathError::overflow) && level > 60, "overflow");
    }
    // Merging a phase leads back to one run in `level` steps.
    auto tape = *runs;
    i64 phases = 0;
    while (std::ranges::count(tape, 0U) != std::ssize(tape) - 1) {
        const auto least = std::ranges::min(tape);
        for (auto& r : tape) {
            r -= least;
        }
        *std::ranges::find(tape, 0U) = least;
        ++phases;
    }
    return holds(phases == level && std::ranges::max(tape) == 1, "not perfect");
}
auto polyphase_layout(i64 runs, i64 tapes) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(runs);
    const auto layout = sorting::polyphase_layout(n, static_cast<std::size_t>(tapes));
    if (tapes < 3) {
        return holds(!layout, "accepted too few tapes");
    }
    std::vector<std::uint64_t> totals;
    Indices all;
    for (const auto& [real, dummies] : std::views::zip(layout->runs, layout->dummies)) {
        totals.push_back(real.size() + dummies);
        all.insert(all.end(), real.begin(), real.end());
    }
    std::ranges::sort(all);
    if (!std::ranges::equal(all, std::views::iota(std::size_t{0}, n))) {
        return "a run is missing or repeated";
    }
    // The least perfect distribution with room for the runs.
    const auto sum = [](const auto& v) { return std::ranges::fold_left(v, std::uint64_t{0}, std::plus{}); };
    for (std::size_t level = 0; n > 0; ++level) {
        const auto perfect = *sorting::polyphase_distribution(level, static_cast<std::size_t>(tapes));
        if (sum(perfect) >= n) {
            return holds(perfect == totals, "not the least perfect distribution");
        }
    }
    return holds(sum(totals) == 0, "dummies for nothing");
}
auto cascade(i64 count, i64 tapes, const Keys& keys) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(count);
    const auto k = static_cast<std::size_t>(tapes);
    const auto layout = sorting::cascade_layout(n, k);
    if (tapes < 3) {
        return holds(!layout && !sorting::cascade_merge(std::vector<Items>{}, k), "accepted too few tapes");
    }
    std::vector<std::uint64_t> totals;
    Indices all;
    for (const auto& [real, dummies] : std::views::zip(layout->runs, layout->dummies)) {
        totals.push_back(real.size() + dummies);
        all.insert(all.end(), real.begin(), real.end());
    }
    std::ranges::sort(all);
    const auto sum = [](const auto& v) { return std::ranges::fold_left(v, std::uint64_t{0}, std::plus{}); };
    if (!std::ranges::equal(all, std::views::iota(std::size_t{0}, n)) || (n == 0 && sum(totals) != 0)) {
        return "runs";
    }
    std::size_t level = 0;
    while (n > 0 && sum(*sorting::cascade_distribution(level, k)) < n) {
        ++level;
    }
    if (n > 0 && sorting::cascade_distribution(level, k) != totals) {
        return "not the least perfect distribution";
    }
    // The elements in runs of the lengths 0, 1, 2, 0, 1, ...
    std::vector<Items> runs;
    const Items v = items(keys);
    std::size_t at = 0;
    for (std::size_t i = 0; i < n; ++i) {
        Items run;
        while (at < v.size() && (run.size() < i % 3 || i + 1 == n)) {
            run.push_back(v[at++]);
        }
        std::ranges::stable_sort(run, {}, &Item::key);
        runs.push_back(std::move(run));
    }
    const auto done = sorting::cascade_merge(runs, k, {}, &Item::key);
    if (!done || done->phases != level || done->elements_moved > level * v.size() || done->dummy_runs + n != sum(totals)) {
        return "passes";
    }
    return n == 0 ? holds(done->values.empty(), "something from nothing") : judge(v, done->values, Order::any);
}
auto external(const Keys& keys, i64 memory, i64 tapes) -> fuzz::Verdict {
    const Items v = items(keys);
    const auto done = sorting::external_sort(
        v, {.memory = static_cast<std::size_t>(memory), .tapes = static_cast<std::size_t>(tapes)}, {}, &Item::key);
    if (memory == 0 || tapes < 3) {
        return holds(!done, "accepted impossible hardware");
    }
    return done ? judge(v, done->values, Order::any) : fuzz::Verdict{"refused"};
}

auto network(const Keys& keys, i64 which) -> fuzz::Verdict {
    const std::array make{sorting::merge_exchange_network(keys.size()), sorting::bitonic_network(keys.size()),
                          sorting::odd_even_transposition_network(keys.size()),
                          sorting::optimal_network(std::min<std::size_t>(keys.size(), 10))};
    const auto& net = make.at(static_cast<std::size_t>(which));
    Items v = items(keys);
    v.resize(net->lines);
    const Items input = v;
    return sorting::run_network(*net, v, {}, &Item::key) ? judge(input, v, Order::any)
                                                       : fuzz::Verdict{"refused"};
}
// Random networks: the zero-one principle against every permutation of the lines.
auto zero_one(i64 lines, const Keys& picks) -> fuzz::Verdict {
    sorting::Network net{.lines = static_cast<std::size_t>(lines), .comparators = {}};
    for (const i64 p : picks) {
        net.comparators.push_back({static_cast<std::size_t>(p / 6), static_cast<std::size_t>(p % 6)});
    }
    const bool legal = std::ranges::all_of(net.comparators, [&](const sorting::Comparator& c) {
        return c.low != c.high && c.low < net.lines && c.high < net.lines;
    });
    const auto verdict = sorting::sorts_everything(net);
    const auto depth = sorting::network_depth(net);
    if (verdict.has_value() != legal || depth.has_value() != legal) {
        return "comparators misjudged";
    }
    if (!legal) {
        return fuzz::pass();
    }
    if (*depth > net.comparators.size() || (*depth == 0) != net.comparators.empty()) {
        return "depth";
    }
    Indices p(net.lines);
    std::iota(p.begin(), p.end(), std::size_t{0});
    bool all = true;
    do {
        auto v = p;
        static_cast<void>(sorting::run_network(net, v));
        all = all && std::ranges::is_sorted(v);
    } while (std::ranges::next_permutation(p).found);
    return holds(*verdict == all, "zero-one principle and permutations disagree");
}

auto count_inversions(const Keys& keys) -> fuzz::Verdict {
    std::uint64_t want = 0;
    std::uint64_t index = 0;
    for (std::size_t i = 0; i < keys.size(); ++i) {
        want += static_cast<std::uint64_t>(std::ranges::count_if(
            std::span(keys).subspan(i), [&](i64 k) { return k < keys[i]; }));
        index += i > 0 && keys[i] < keys.at(i - 1) ? i : 0;
    }
    return holds(sorting::count_inversions(keys) == want && sorting::major_index(keys) == index, "count");
}
auto inversion_table(const Keys& keys) -> fuzz::Verdict {
    const auto p = sorting::sorted_order(keys);
    const auto table = sorting::inversion_table(p);
    if (!table) {
        return "refused a permutation";
    }
    for (std::size_t at = 0; at < p.size(); ++at) {
        const auto greater = std::ranges::count_if(std::span(p).first(at), [&](std::size_t v) { return v > p[at]; });
        if (std::cmp_not_equal(greater, table->at(p[at]))) {
            return "entry";
        }
    }
    return holds(sorting::from_inversion_table(*table) == p, "not inverse");
}
auto from_inversion_table(const Keys& raw) -> fuzz::Verdict {
    const auto table = raw | std::views::transform([](i64 v) { return static_cast<std::size_t>(v); }) |
                       std::ranges::to<Indices>();
    bool legal = true;
    for (std::size_t v = 0; v < table.size(); ++v) {
        legal = legal && table[v] < table.size() - v;
    }
    const auto p = sorting::from_inversion_table(table);
    if (p.has_value() != legal) {
        return "table misjudged";
    }
    return holds(!legal || sorting::inversion_table(*p) == table, "not inverse");
}

auto bounds(i64 n) -> fuzz::Verdict {
    const auto m = static_cast<std::uint64_t>(n);
    const auto lower = sorting::comparison_lower_bound(m);
    const auto merge = sorting::merge_insertion_comparisons(m);
    const auto binary = sorting::binary_insertion_comparisons(m);
    if (!lower || !merge || !binary || *lower > *merge || *merge > *binary) {
        return "ceil(lg n!) <= F(n) <= B(n) fails";
    }
    std::uint64_t sum = 0;
    for (std::uint64_t k = 1; k <= m; ++k) {
        sum += ceil_lg(k);
    }
    // Stirling's series brackets lg n! to far less than one bit.
    const double x = static_cast<double>(n) + 1;
    const double lg = ((x - 0.5) * std::log(x) - x + 0.5 * std::log(2 * std::numbers::pi) + 1 / (12 * x)) /
                      std::numbers::ln2;
    return holds(sum == *binary && std::abs(static_cast<double>(*lower) - lg) < 1.01, "definition");
}

// ---- Arguments of any size -----------------------------------------------------------------------

auto any_size(std::uint64_t a, std::uint64_t b) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(a);
    const auto k = static_cast<std::size_t>(b);
    Keys v{3, 0, 2, 3};
    if (sorting::counting_sort(v, n).has_value() != (n > 3 && n <= sorting::kMaxKeys)) {
        return "counting_sort";
    }
    const bool tapes = k >= 3 && k <= sorting::kMaxTapes;
    if ((!tapes && (sorting::polyphase_distribution(n, k) || sorting::polyphase_merge(std::vector<Keys>{{1}, {0}}, k) || sorting::external_sort(v, {.memory = 2, .tapes = k}))) ||
        (tapes && n < 20 && !sorting::polyphase_distribution(n, k)) || (n < 1000 || n > std::size_t{1} << 24 ? sorting::polyphase_layout(n, k).has_value() != (tapes && n < 1000) : false)) {
        return "tapes";
    }
    static_cast<void>(sorting::polyphase_distribution(n, k));
    const bool lines = n <= sorting::kMaxLines;
    if (sorting::network_depth({.lines = n, .comparators = {{0, k}}}).has_value() != (lines && k > 0 && k < n) || (!lines && (sorting::merge_exchange_network(n) || sorting::bitonic_network(n) || sorting::odd_even_transposition_network(n) || sorting::optimal_network(n)))) {
        return "networks";
    }
    static_cast<void>(sorting::sorts_everything({.lines = n % 40, .comparators = {}}));
    for (const auto& gaps : {sorting::halving_gaps(n), sorting::hibbard_gaps(n), sorting::pratt_gaps(n), sorting::ternary_gaps(n), sorting::sedgewick_gaps(n), sorting::ciura_gaps(n)}) {
        if (gaps.empty() || gaps.back() != 1 || (n > 1 && gaps.front() >= n) || std::ranges::adjacent_find(gaps, std::less_equal{}) != gaps.end()) {
            return "gaps";
        }
    }
    static_cast<void>(sorting::binary_insertion_comparisons(n));
    static_cast<void>(sorting::merge_insertion_comparisons(n > 1000 ? n | std::size_t{1} << 40 : n));
    static_cast<void>(sorting::comparison_lower_bound(n));
    static_cast<void>(sorting::minimum_comparisons(n));
    Keys w{5, 1, 4};
    std::vector<std::uint64_t> words{a, b, 0};
    const auto bits = static_cast<int>(k % 100) - 20;
    if (sorting::radix_sort(words, bits).has_value() != (bits >= 1 && bits <= 16) || (bits >= 1 && bits <= 16 && !std::ranges::is_sorted(words))) {
        return "radix_sort";
    }
    return holds(!sorting::from_inversion_table(Indices{n}).has_value() == (n > 0) && !sorting::rearrange(w, Indices{0, n, k}).has_value() == !(std::max(n, k) == 2 && std::min(n, k) == 1), "tables");
}

}  // namespace

auto main() -> int {
    using sorting::WorkCount;
    const auto keys = fuzz::mixed(fuzz::vectors_of(fuzz::integers(-9, 9), 0, 40),
                                  fuzz::vectors_of(fuzz::integers(-1000, 1000), 0, 90), 0.4);
    const auto any_keys = fuzz::vectors_of(fuzz::Arbitrary<i64>::make(), 0, 30);
    const auto small = fuzz::vectors_of(fuzz::integers(0, 7), 0, 8);
    const auto by_key = &Item::key;
    const auto size = fuzz::mixed(fuzz::Arbitrary<std::uint64_t>::make(), fuzz::mapped(fuzz::integers(0, 60), [](i64 v) { return static_cast<std::uint64_t>(v); }), 0.6);
    return fuzz::Suite("fuzz: nimblecas.sorting", 600)
        .function("insertion_sort", sorts(Order::stable, [=](Items& v) { sorting::insertion_sort(v, {}, by_key); }), keys)
        .function("binary_insertion_sort", sorts(Order::stable, [=](Items& v) { sorting::binary_insertion_sort(v, {}, by_key); }), keys)
        .function("bubble_sort", sorts(Order::stable, [=](Items& v) { sorting::bubble_sort(v, {}, by_key); }), keys)
        .function("selection_sort", sorts(Order::any, [=](Items& v) { sorting::selection_sort(v, {}, by_key); }), keys)
        .function("quick_sort", sorts(Order::any, [=](Items& v) { sorting::quick_sort(v, {}, by_key); }), keys)
        .function("heap_sort", sorts(Order::any, [=](Items& v) { sorting::heap_sort(v, {}, by_key); }), keys)
        .function("bottom_up_heap_sort", sorts(Order::any, [=](Items& v) { sorting::bottom_up_heap_sort(v, {}, by_key); }), keys)
        .function("merge_sort", sorts(Order::stable, [=](Items& v) { sorting::merge_sort(v, {}, by_key); }), keys)
        .function("natural_merge_sort", sorts(Order::stable, [=](Items& v) { sorting::natural_merge_sort(v, {}, by_key); }), keys)
        .function("in_place_merge_sort", sorts(Order::stable, [=](Items& v) { sorting::in_place_merge_sort(v, {}, by_key); }), keys)
        .function("merge_insertion_sort", sorts(Order::any, [=](Items& v) { sorting::merge_insertion_sort(v, {}, by_key); }), keys)
        .function("shell_sort", shell, keys, fuzz::integers(0, 5))
        .law("shell_sort_any_gaps", any_gaps, keys, fuzz::vectors_of(fuzz::integers(0, 3), 0, 5))
        .function("halving_gaps", gaps_are_legal(sorting::halving_gaps), fuzz::integers(0, 100000))
        .function("hibbard_gaps", gaps_are_legal(sorting::hibbard_gaps), fuzz::integers(0, 100000))
        .function("pratt_gaps", gaps_are_legal(sorting::pratt_gaps), fuzz::integers(0, 100000))
        .function("ternary_gaps", gaps_are_legal(sorting::ternary_gaps), fuzz::integers(0, 100000))
        .function("sedgewick_gaps", gaps_are_legal(sorting::sedgewick_gaps), fuzz::integers(0, 100000))
        .function("ciura_gaps", gaps_are_legal(sorting::ciura_gaps), fuzz::integers(0, 100000))
        .function("measure", comparison_bounds, keys)
        .law("hostile_order", hostile_order, keys, fuzz::integers(0, 1000000))
        .function("sorted_order", sorted_order, keys)
        .function("rearrange", rearrange, fuzz::vectors_of(fuzz::integers(0, 3), 0, 4))
        .function("counting_sort", counting, fuzz::vectors_of(fuzz::integers(-1, 40), 0, 20), fuzz::integers(1, 45))
        .function("radix_sort", radix, any_keys, fuzz::integers(-1, 18))
        .function("radix_exchange_sort", radix, any_keys, fuzz::integers(1, 16))
        .function("bucket_sort", bucket,
                  fuzz::mixed(fuzz::vectors_of(fuzz::reals(0, 0.9999999999999999), 0, 40),
                              fuzz::vectors_of(fuzz::any_real(), 0, 3), 0.2))
        .function("quick_select", selects([](Keys& v, std::size_t k) { return sorting::quick_select(v, k); }),
                  keys, fuzz::integers(0, 60))
        .function("median_of_medians_select",
                  selects([](Keys& v, std::size_t k) { return sorting::median_of_medians_select(v, k); }),
                  keys, fuzz::integers(0, 60))
        .law("linear_selection", linear_selection, fuzz::integers(1, 600), fuzz::integers(0, 1000))
        .function("min_and_max", min_and_max, keys)
        .function("least_two", least_two, keys)
        .function("binary_merge", binary_merge, keys, keys)
        .law("binary_merge_count", binary_merge_count, fuzz::integers(-9, 9), keys)
        .function("k_way_merge", k_way_merge, keys, fuzz::vectors_of(fuzz::integers(0, 12), 0, 12))
        .function("replacement_selection", replacement_selection, keys, fuzz::integers(0, 12))
        .function("polyphase_distribution", polyphase_distribution, fuzz::integers(0, 100), fuzz::integers(0, 8))
        .function("polyphase_layout", polyphase_layout, fuzz::integers(0, 300), fuzz::integers(0, 8))
        .function("polyphase_merge", external, keys, fuzz::integers(1, 3), fuzz::integers(2, 7))
        .function("external_sort", external, keys, fuzz::integers(0, 9), fuzz::integers(2, 7))
        .function("merge_exchange_network", network, keys, fuzz::integers(0, 0))
        .function("bitonic_network", network, keys, fuzz::integers(1, 1))
        .function("odd_even_transposition_network", network, keys, fuzz::integers(2, 2))
        .function("optimal_network", network, keys, fuzz::integers(3, 3))
        .function("run_network", network, keys, fuzz::integers(0, 3))
        .function("sorts_everything", zero_one, fuzz::integers(0, 5), fuzz::vectors_of(fuzz::integers(0, 35), 0, 14))
        .function("network_depth", zero_one, fuzz::integers(0, 5), fuzz::vectors_of(fuzz::integers(0, 35), 0, 5))
        .function("count_inversions", count_inversions, keys)
        .function("major_index", count_inversions, keys)
        .function("inversion_table", inversion_table, keys)
        .function("from_inversion_table", from_inversion_table, small)
        .function("binary_insertion_comparisons", bounds, fuzz::integers(0, 500))
        .function("merge_insertion_comparisons", bounds, fuzz::integers(0, 500))
        .function("comparison_lower_bound", bounds, fuzz::integers(0, 500))
        .function("minimum_comparisons", [](i64 n) { return sorting::minimum_comparisons(static_cast<std::uint64_t>(n)); },
                  fuzz::integers(0, 40))
        .excluded("Tracked::value", "read by every count that measure() makes")
        .law("cascade_merge", cascade, fuzz::integers(0, 60), fuzz::integers(0, 9), fuzz::vectors_of(fuzz::integers(0, 30), 0, 50))
        .function("cascade_distribution", cascade, fuzz::integers(0, 900), fuzz::integers(2, 6), fuzz::vectors_of(fuzz::integers(0, 3), 0, 4))
        .function("cascade_layout", cascade, fuzz::integers(0, 300), fuzz::integers(2, 40), fuzz::vectors_of(fuzz::integers(0, 3), 0, 4))
        .law("any_size", any_size, size, size)
        .run();
}
