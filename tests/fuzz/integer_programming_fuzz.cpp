// Fuzz tests for nimblecas.integer_programming (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Small programs against a search through all integer points, the rest against plain recursion.

import std;
import nimblecas.core;
import nimblecas.integer_programming;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::integer_programming;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;
using Counts = std::vector<std::uint64_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto size(i64 x) -> std::size_t { return static_cast<std::size_t>(x); }
auto q(i64 n) -> BigRational { return BigRational::from_int(n); }
auto first(const Numbers& xs, std::size_t n) -> Numbers { return xs | std::views::take(static_cast<std::ptrdiff_t>(n)) | std::ranges::to<Numbers>(); }

auto fits(const IntegerProgram& p, const std::vector<BigRational>& x) -> bool {
    for (const auto& [row, bound] : std::views::zip(p.rows, p.bounds)) {
        BigRational sum = q(0);
        for (const auto& [a, y] : std::views::zip(row, x)) {
            sum = sum.add(q(a).multiply(y));
        }
        if (sum > q(bound)) {
            return false;
        }
    }
    return std::ranges::all_of(x, [](const BigRational& y) { return y.sign() >= 0; });
}
auto value_of(const IntegerProgram& p, const std::vector<BigRational>& x) -> BigRational {
    BigRational sum = q(0);
    for (const auto& [c, y] : std::views::zip(p.objective, x)) {
        sum = sum.add(q(c).multiply(y));
    }
    return sum;
}
// Three unknowns from 0 to 4 and up to three rows.
auto program_of(const Numbers& raw, const Numbers& bounds, const Numbers& objective) -> IntegerProgram {
    IntegerProgram p{.rows = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, .bounds = {4, 4, 4}, .objective = objective, .continuous = {}};
    for (std::size_t i = 0; i + 2 < raw.size(); i += 3) {
        p.rows.push_back({raw[i], raw.at(i + 1), raw.at(i + 2)});
        p.bounds.push_back(bounds.at(i / 3));
    }
    return p;
}
auto points() -> std::vector<Numbers> {
    std::vector<Numbers> out;
    for (i64 i = 0; i < 125; ++i) {
        out.push_back({i % 5, i / 5 % 5, i / 25});
    }
    return out;
}
auto best_point(const IntegerProgram& p) -> std::optional<i64> {
    std::optional<i64> best;
    for (const Numbers& x : points()) {
        const auto dot = [&](const Numbers& a) { return a[0] * x[0] + a[1] * x[1] + a[2] * x[2]; };
        if (std::ranges::all_of(std::views::zip(p.rows, p.bounds), [&](const auto& r) { return dot(std::get<0>(r)) <= std::get<1>(r); })) {
            best = std::max(best.value_or(dot(p.objective)), dot(p.objective));
        }
    }
    return best;
}
auto integers(const Numbers& raw, const Numbers& bounds, const Numbers& objective, i64 rounds, i64 later) -> fuzz::Verdict {
    const IntegerProgram p = program_of(raw, bounds, objective);
    const auto best = best_point(p);
    const auto got = maximize_integer(p, {.steps = 100000, .rounds_first = static_cast<std::uint32_t>(rounds), .rounds_later = static_cast<std::uint32_t>(later)});
    if (!best) {
        return holds(got->outcome == Outcome::infeasible && got->x.empty(), "no point");
    }
    return holds(got->outcome == Outcome::optimal && got->value == q(*best) && fits(p, got->x) && value_of(p, got->x) == got->value && std::ranges::all_of(got->x, [](const BigRational& y) { return y.is_integer(); }) && got->nodes >= 1 && got->steps >= got->nodes, "best point");
}
// With some unknowns continuous: each integer choice of the others gives a program of its own.
auto mixed(const Numbers& raw, const Numbers& bounds, const Numbers& objective, i64 mask, i64 rounds) -> fuzz::Verdict {
    IntegerProgram p = program_of(raw, bounds, objective);
    p.continuous = {(mask & 1) != 0, (mask & 2) != 0, (mask & 4) != 0};
    const auto got = maximize_integer(p, {.rounds_first = static_cast<std::uint32_t>(rounds), .rounds_later = static_cast<std::uint32_t>(rounds)});
    std::optional<BigRational> best;
    std::set<Numbers> done;
    for (Numbers x : points()) {
        for (std::size_t j = 0; j < 3; ++j) {
            x[j] = p.continuous[j] ? 0 : x[j];
        }
        if (!done.insert(x).second) {
            continue;
        }
        IntegerProgram fixed = p;
        for (std::size_t j = 0; j < 3; ++j) {
            if (!p.continuous[j]) {
                Numbers row(3);
                row[j] = 1;
                fixed.rows.push_back(row);
                fixed.bounds.push_back(x[j]);
                row[j] = -1;
                fixed.rows.push_back(row);
                fixed.bounds.push_back(-x[j]);
            }
        }
        const auto one = maximize_relaxation(fixed);
        if (one->outcome == Outcome::optimal) {
            if (!fits(fixed, one->x)) {
                return "relaxation";
            }
            best = best ? std::max(*best, one->value) : one->value;
        }
    }
    if (!best) {
        return holds(got->outcome == Outcome::infeasible, "nothing fits");
    }
    return holds(got->outcome == Outcome::optimal && got->value == *best && fits(p, got->x) && value_of(p, got->x) == *best && std::ranges::all_of(std::views::iota(std::size_t{0}, std::size_t{3}), [&](std::size_t j) { return p.continuous[j] || got->x[j].is_integer(); }), "mixed");
}
// Duality: y >= 0 with y A >= c and the same value proves that x is best.
auto relaxation(const Numbers& raw, i64 columns, const Numbers& numbers) -> fuzz::Verdict {
    const std::size_t n = size(columns);
    const std::size_t m = raw.size() / n;
    IntegerProgram p{.rows = {}, .bounds = first(numbers, m), .objective = Numbers(numbers.begin() + 6, numbers.begin() + 6 + columns), .continuous = {}};
    IntegerProgram dual{.rows = std::vector<Numbers>(n), .bounds = {}, .objective = {}, .continuous = {}};
    for (std::size_t i = 0; i < m; ++i) {
        p.rows.emplace_back();
        for (std::size_t j = 0; j < n; ++j) {
            p.rows[i].push_back(raw.at(i * n + j));
            dual.rows[j].push_back(-raw.at(i * n + j));
        }
        dual.objective.push_back(-p.bounds[i]);
    }
    for (const i64 c : p.objective) {
        dual.bounds.push_back(-c);
    }
    const auto x = maximize_relaxation(p);
    const auto y = maximize_relaxation(dual);
    if (x->outcome == Outcome::optimal) {
        return holds(y->outcome == Outcome::optimal && x->value == y->value.negate() && fits(p, x->x) && value_of(p, x->x) == x->value, "optimal");
    }
    if (x->outcome == Outcome::unbounded) {
        return holds(y->outcome == Outcome::infeasible && fits(p, x->x), "unbounded");
    }
    return holds(x->outcome == Outcome::infeasible && y->outcome != Outcome::optimal, "infeasible");
}
// Without bounds of its own: whatever is claimed can be checked, and points nearby are not better.
auto open_program(const Numbers& raw, const Numbers& bounds, const Numbers& objective) -> fuzz::Verdict {
    IntegerProgram p = program_of(raw, bounds, objective);
    p.rows.erase(p.rows.begin(), p.rows.begin() + 3);
    p.bounds.erase(p.bounds.begin(), p.bounds.begin() + 3);
    const auto got = maximize_integer(p, {.steps = 1000});
    const auto best = best_point(p);
    if (got->outcome == Outcome::infeasible) {
        return holds(!best, "there is a point");
    }
    if (!got->x.empty() && (!fits(p, got->x) || value_of(p, got->x) != got->value || !std::ranges::all_of(got->x, [](const BigRational& y) { return y.is_integer(); }))) {
        return "no solution";
    }
    const auto loose = maximize_relaxation(p, {.steps = 1000});
    if (got->outcome == Outcome::unbounded) {
        return holds(loose->outcome == Outcome::unbounded && !got->x.empty(), "unbounded");
    }
    return holds(got->outcome == Outcome::stopped || (loose->outcome == Outcome::optimal && got->value <= loose->value && (!best || q(*best) <= got->value)), "optimal");
}

// ---- Knapsacks ----

// The most that fits from item i on; -1 for limits means any number.
auto fill(const Numbers& w, const Numbers& v, const Counts& most, std::size_t i, i64 room) -> i64 {
    if (i == w.size()) {
        return 0;
    }
    i64 best = 0;
    for (std::uint64_t k = 0; k <= most[i] && static_cast<i64>(k) * w[i] <= room; ++k) {
        best = std::max(best, static_cast<i64>(k) * v[i] + fill(w, v, most, i + 1, room - static_cast<i64>(k) * w[i]));
    }
    return best;
}
auto is_load(const Load& load, const Numbers& w, const Numbers& v, const Counts& most, i64 room, i64 best) -> bool {
    i64 weight = 0;
    i64 value = 0;
    for (std::size_t i = 0; i < w.size(); ++i) {
        weight += static_cast<i64>(load.copies.at(i)) * w[i];
        value += static_cast<i64>(load.copies.at(i)) * v[i];
        if (load.copies.at(i) > most[i]) {
            return false;
        }
    }
    return weight <= room && value == load.value && value == best && load.copies.size() == w.size();
}
auto bounded(const Numbers& weights, const Numbers& values, const Numbers& copies, i64 capacity) -> fuzz::Verdict {
    const std::size_t n = std::min({weights.size(), values.size(), copies.size()});
    const Numbers w = first(weights, n);
    const Numbers v = first(values, n);
    const Counts most(copies.begin(), copies.begin() + static_cast<std::ptrdiff_t>(n));
    return holds(is_load(*bounded_knapsack(w, v, most, capacity), w, v, most, capacity, fill(w, v, most, 0, capacity)), "bounded");
}
auto unbounded(const Numbers& weights, const Numbers& values, i64 capacity) -> fuzz::Verdict {
    const std::size_t n = std::min(weights.size(), values.size());
    const Numbers w = first(weights, n);
    const Numbers v = first(values, n);
    if (std::ranges::contains(w, 0)) {
        return holds(!unbounded_knapsack(w, v, capacity), "no weight");
    }
    const Counts most(n, 1000);
    return holds(is_load(*unbounded_knapsack(w, v, capacity), w, v, most, capacity, fill(w, v, most, 0, capacity)), "unbounded");
}
auto halves(const Numbers& weights, const Numbers& values, i64 capacity) -> fuzz::Verdict {
    const std::size_t n = std::min(weights.size(), values.size());
    const Numbers w = first(weights, n);
    const Numbers v = first(values, n);
    const Counts most(n, 1);
    return holds(is_load(*knapsack_by_halves(w, v, capacity), w, v, most, capacity, fill(w, v, most, 0, capacity)), "by halves");
}
auto subset(const Numbers& numbers, i64 target) -> fuzz::Verdict {
    const auto got = subset_with_sum(numbers, target);
    bool any = false;
    for (std::size_t mask = 0; mask >> numbers.size() == 0; ++mask) {
        i64 sum = 0;
        for (std::size_t i = 0; i < numbers.size(); ++i) {
            sum += (mask >> i & 1) != 0 ? numbers[i] : 0;
        }
        any = any || sum == target;
    }
    if (!*got) {
        return holds(!any, "there is one");
    }
    i64 sum = 0;
    std::ranges::for_each(**got, [&](std::size_t i) { sum += numbers.at(i); });
    return holds(sum == target && std::ranges::adjacent_find(**got, std::greater_equal{}) == (*got)->end(), "sum");
}

// ---- Bins and coins ----

auto bins(const Numbers& sizes, i64 capacity) -> fuzz::Verdict {
    if (std::ranges::any_of(sizes, [&](i64 s) { return s > capacity; })) {
        return holds(!pack_bins(sizes, capacity) && !fewest_bins_bound(sizes, capacity), "too large");
    }
    // Each item into every bin.
    std::size_t best = sizes.size();
    Numbers room;
    const auto place = [&](this const auto& self, std::size_t i) -> void {
        if (i == sizes.size()) {
            best = std::min(best, room.size());
            return;
        }
        for (std::size_t b = 0; b < room.size(); ++b) {
            if (room[b] >= sizes[i]) {
                room[b] -= sizes[i];
                self(i + 1);
                room[b] += sizes[i];
            }
        }
        if (room.size() + 1 < best) {
            room.push_back(capacity - sizes[i]);
            self(i + 1);
            room.pop_back();
        }
    };
    place(0);
    const auto got = pack_bins(sizes, capacity);
    std::set<std::size_t> packed;
    std::vector<std::size_t> starts;
    for (const auto& bin : got->bins) {
        i64 sum = 0;
        std::ranges::for_each(bin, [&](std::size_t i) { sum += sizes.at(i); });
        if (sum > capacity || bin.empty() || !std::ranges::is_sorted(bin)) {
            return "a bin";
        }
        packed.insert(bin.begin(), bin.end());
        starts.push_back(bin.front());
    }
    const auto quick = pack_bins(sizes, capacity, 0);
    return holds(got->is_optimal && got->bins.size() == best && packed.size() == sizes.size() && std::ranges::is_sorted(starts) && *fewest_bins_bound(sizes, capacity) <= best && quick->bins.size() >= best && (!quick->is_optimal || quick->bins.size() == best), "bins");
}
// Bins that are cut into pieces without a rest: no other packing has fewer, and large items first
// often need one more at first.
auto full_bins(i64 count, i64 capacity, const Numbers& cuts) -> fuzz::Verdict {
    std::vector<std::set<i64>> places(size(count), std::set<i64>{0, capacity});
    for (const i64 c : cuts) {
        places.at(size(c % count)).insert(c / count % capacity);
    }
    std::vector<std::pair<i64, i64>> pieces;
    for (const auto& bin : places) {
        for (auto end = std::next(bin.begin()); end != bin.end(); ++end) {
            pieces.emplace_back((*end * 7919 + *std::prev(end) * 104729) % 1009, *end - *std::prev(end));
        }
    }
    std::ranges::sort(pieces);
    const auto got = pack_bins(pieces | std::views::values | std::ranges::to<Numbers>(), capacity, 100000);
    return holds(!got->is_optimal || got->bins.size() == size(count), "a bin too many");
}
auto coins(const Numbers& kinds, i64 amount) -> fuzz::Verdict {
    const auto best = [&](this const auto& self, std::size_t i, i64 left) -> i64 {
        if (i == kinds.size()) {
            return left == 0 ? 0 : 1000;
        }
        i64 least = 1000;
        for (i64 k = 0; k * kinds[i] <= left; ++k) {
            least = std::min(least, k + self(i + 1, left - k * kinds[i]));
        }
        return least;
    }(0, amount);
    const auto got = fewest_coins(kinds, amount);
    if (!*got) {
        return holds(best >= 1000, "it can be paid");
    }
    i64 sum = 0;
    i64 number = 0;
    for (const auto& [coin, k] : std::views::zip(kinds, **got)) {
        sum += coin * static_cast<i64>(k);
        number += static_cast<i64>(k);
    }
    return holds(sum == amount && number == best, "coins");
}
auto largest(const Numbers& kinds) -> fuzz::Verdict {
    const auto got = largest_unpayable(kinds);
    if (std::ranges::fold_left(kinds, i64{0}, [](i64 a, i64 b) { return std::gcd(a, b); }) != 1) {
        return holds(!got, "a common divisor");
    }
    // Everything from (a - 1)(b - 1) on can be paid by two coins, and by more it is no worse.
    std::vector<bool> pays(4000);
    pays[0] = true;
    i64 last = -1;
    for (std::size_t x = 1; x < pays.size(); ++x) {
        pays[x] = std::ranges::any_of(kinds, [&](i64 c) { return size(c) <= x && pays.at(x - size(c)); });
        last = pays[x] ? last : static_cast<i64>(x);
    }
    return holds(got == last, "largest");
}

auto any_size(std::uint64_t a, i64 b, i64 c, const Numbers& any) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(a);
    std::size_t some = 0;
    const auto use = [&](const auto& r) { some += r.has_value() ? 1U : 0U; };
    const Numbers two{b, c};
    use(bounded_knapsack(two, any, Counts{a, a}, b));
    use(bounded_knapsack(any, any, Counts(any.size(), a), c % 1000));
    use(bounded_knapsack(two, two, Counts{a, 1}, b % 1000));
    use(unbounded_knapsack(two, any, c % 100000));
    use(unbounded_knapsack(two, two, c));
    use(knapsack_by_halves(any, any, b));
    use(knapsack_by_halves(Numbers(n % 50 < 30 ? n % 50 : 41, b), Numbers(n % 50 < 30 ? n % 50 : 41, 1), c));
    use(subset_with_sum(any, b));
    use(pack_bins(any, b, 1000));
    use(pack_bins(Numbers(n % 1100, 3), c, 100));
    use(fewest_coins(any, c % 100000));
    use(fewest_coins(two, b));
    use(largest_unpayable(two));
    use(largest_unpayable(any));
    IntegerProgram p{.rows = {any, any}, .bounds = two, .objective = any, .continuous = {}};
    use(maximize_integer(p, {.steps = 30, .rounds_first = 1}));
    use(maximize_integer(p, {.steps = a < 100 ? a : a | std::uint64_t{1} << 40}));
    p.bounds = any;
    use(maximize_integer(p, {.steps = 30}));
    use(maximize_relaxation(IntegerProgram{.rows = {}, .bounds = {}, .objective = Numbers(n % 300, b), .continuous = {}}, {.steps = 30}));
    return holds(some <= 18, "never");
}

}  // namespace

auto main() -> int {
    const auto rows = fuzz::vectors_of(fuzz::integers(-6, 9), 0, 9);
    const auto bounds = fuzz::vectors_of(fuzz::integers(-5, 25), 3, 3);
    const auto goal = fuzz::vectors_of(fuzz::integers(-5, 9), 3, 3);
    const auto items = fuzz::vectors_of(fuzz::integers(0, 9), 0, 5);
    const auto numbers = fuzz::mixed(fuzz::integers(-5, 40), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.3);
    const auto sizes = fuzz::mapped(fuzz::mixed(fuzz::integers(0, 2000), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.4), [](i64 x) { return static_cast<std::uint64_t>(x); });
    return fuzz::Suite("fuzz: nimblecas.integer_programming", 400)
        .function("maximize_integer", integers, rows, bounds, goal, fuzz::integers(0, 5), fuzz::integers(0, 2))
        .law("mixed", mixed, rows, bounds, goal, fuzz::integers(1, 7), fuzz::integers(0, 1))
        .law("full_bins", full_bins, fuzz::integers(2, 5), fuzz::integers(20, 60), fuzz::vectors_of(fuzz::integers(0, 9999), 4, 14))
        .law("open_program", open_program, rows, bounds, goal)
        .function("maximize_relaxation", relaxation, fuzz::vectors_of(fuzz::integers(-4, 6), 1, 12), fuzz::integers(1, 4), fuzz::vectors_of(fuzz::integers(-5, 9), 18, 18))
        .function("bounded_knapsack", bounded, items, items, fuzz::vectors_of(fuzz::integers(0, 5), 0, 5), fuzz::integers(0, 40))
        .function("unbounded_knapsack", unbounded, fuzz::vectors_of(fuzz::integers(0, 9), 0, 3), fuzz::vectors_of(fuzz::integers(0, 9), 0, 3), fuzz::integers(0, 40))
        .function("knapsack_by_halves", halves, fuzz::vectors_of(fuzz::integers(0, 20), 0, 9), fuzz::vectors_of(fuzz::integers(0, 20), 0, 9), fuzz::integers(0, 60))
        .function("subset_with_sum", subset, fuzz::vectors_of(fuzz::integers(-15, 20), 0, 9), fuzz::integers(-40, 60))
        .function("pack_bins", bins, fuzz::vectors_of(fuzz::integers(1, 12), 0, 8), fuzz::integers(8, 20))
        .function("fewest_bins_bound", bins, fuzz::vectors_of(fuzz::integers(3, 60), 0, 8), fuzz::integers(50, 100))
        .function("fewest_coins", coins, fuzz::vectors_of(fuzz::integers(1, 12), 0, 3), fuzz::integers(0, 40))
        .function("largest_unpayable", largest, fuzz::vectors_of(fuzz::integers(1, 40), 0, 4))
        .law("any_size", any_size, sizes, numbers, numbers, fuzz::vectors_of(numbers, 0, 4))
        .run();
}
