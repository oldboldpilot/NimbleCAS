// Branch and cut in exact arithmetic, knapsacks, bins, coins.
// @author Olumuyiwa Oluwasanmi

module nimblecas.integer_programming;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

namespace nimblecas::integer_programming {

namespace {

using i64 = std::int64_t;
constexpr i64 kMost = std::numeric_limits<i64>::max();
constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
constexpr std::uint64_t kMostCells = std::uint64_t{1} << 26;

auto zero() -> BigRational { return BigRational::from_int(0); }
auto one() -> BigRational { return BigRational::from_int(1); }
auto times(const BigRational& a, const BigRational& b) -> BigRational { return a.multiply(b); }
// For a divisor that is not 0.
auto over(const BigRational& a, const BigRational& b) -> BigRational { return a.divide(b).value_or(zero()); }
auto floor_of(const BigRational& x) -> BigRational {
    return x.numerator()
        .divmod(x.denominator())
        .transform([](const auto& qr) { return BigRational::from_bigint(qr.second.is_negative() ? qr.first - BigInt::from_i64(1) : qr.first); })
        .value_or(zero());
}
auto fraction_of(const BigRational& x) -> BigRational { return x.subtract(floor_of(x)); }

enum class Kind : std::uint8_t { integer, continuous, cut };
enum class State : std::uint8_t { good, impossible, endless, tired };

// Some unknowns are written by the others, which are 0: x = constant + sum of factors times others.
struct Row {
    std::size_t name = 0;
    BigRational constant = zero();
    std::vector<BigRational> factors;
};

class Dictionary {
public:
    explicit Dictionary(const IntegerProgram& p) {
        const std::size_t n = p.objective.size();
        for (std::size_t j = 0; j < n; ++j) {
            others_.push_back(j);
            kinds_.push_back(!p.continuous.empty() && p.continuous[j] ? Kind::continuous : Kind::integer);
        }
        for (const auto& [row, bound] : std::views::zip(p.rows, p.bounds)) {
            Row r{.name = kinds_.size(), .constant = BigRational::from_int(bound), .factors = {}};
            bool whole = true;
            for (std::size_t j = 0; j < n; ++j) {
                r.factors.push_back(BigRational::from_int(row[j]).negate());
                whole = whole && (row[j] == 0 || kinds_[j] == Kind::integer);
            }
            kinds_.push_back(whole ? Kind::integer : Kind::continuous);
            rows_.push_back(std::move(r));
        }
        goal_.factors.assign(n, zero());
    }
    auto set_goal(std::span<const i64> objective) -> void {
        goal_ = {.factors = std::vector<BigRational>(others_.size(), zero())};
        for (std::size_t j = 0; j < objective.size(); ++j) {
            const BigRational c = BigRational::from_int(objective[j]);
            const auto row = std::ranges::find(rows_, j, &Row::name);
            if (row != rows_.end()) {
                add(goal_, *row, c);
            } else {
                auto& f = goal_.factors.at(static_cast<std::size_t>(std::ranges::find(others_, j) - others_.begin()));
                f = f.add(c);
            }
        }
    }
    // Makes all constants at least 0, while no factor of the goal is above 0. The least name decides
    // between equals, so it comes to an end (Bland).
    auto repair(std::uint64_t& steps, std::uint64_t most) -> State {
        while (true) {
            std::size_t leaves = kNone;
            for (std::size_t i = 0; i < rows_.size(); ++i) {
                if (rows_[i].constant.sign() < 0 && (leaves == kNone || rows_[i].name < rows_[leaves].name)) {
                    leaves = i;
                }
            }
            if (leaves == kNone) {
                return State::good;
            }
            const Row& r = rows_[leaves];
            std::size_t enters = kNone;
            BigRational least = zero();
            for (std::size_t j = 0; j < others_.size(); ++j) {
                if (r.factors[j].sign() > 0) {
                    const BigRational ratio = over(goal_.factors[j].negate(), r.factors[j]);
                    if (enters == kNone || ratio < least || (ratio == least && others_[j] < others_[enters])) {
                        enters = j;
                        least = ratio;
                    }
                }
            }
            if (enters == kNone) {
                return State::impossible;
            }
            if (steps >= most) {
                return State::tired;
            }
            ++steps;
            exchange(leaves, enters);
        }
    }
    // Makes all factors of the goal at most 0, while no constant is below 0.
    auto climb(std::uint64_t& steps, std::uint64_t most) -> State {
        while (true) {
            std::size_t enters = kNone;
            for (std::size_t j = 0; j < others_.size(); ++j) {
                if (goal_.factors[j].sign() > 0 && (enters == kNone || others_[j] < others_[enters])) {
                    enters = j;
                }
            }
            if (enters == kNone) {
                return State::good;
            }
            std::size_t leaves = kNone;
            BigRational least = zero();
            for (std::size_t i = 0; i < rows_.size(); ++i) {
                if (rows_[i].factors[enters].sign() < 0) {
                    const BigRational ratio = over(rows_[i].constant, rows_[i].factors[enters].negate());
                    if (leaves == kNone || ratio < least || (ratio == least && rows_[i].name < rows_[leaves].name)) {
                        leaves = i;
                        least = ratio;
                    }
                }
            }
            if (leaves == kNone) {
                return State::endless;
            }
            if (steps >= most) {
                return State::tired;
            }
            ++steps;
            exchange(leaves, enters);
        }
    }
    [[nodiscard]] auto value() const -> const BigRational& { return goal_.constant; }
    // The row of an integer unknown whose value is not one: the fraction nearest to a half.
    [[nodiscard]] auto broken() const -> std::size_t {
        std::size_t out = kNone;
        BigRational farthest = zero();
        for (std::size_t i = 0; i < rows_.size(); ++i) {
            if (kinds_[rows_[i].name] == Kind::integer && !rows_[i].constant.is_integer()) {
                const BigRational f = fraction_of(rows_[i].constant);
                const BigRational distance = std::min(f, one().subtract(f));
                if (distance > farthest) {
                    farthest = distance;
                    out = i;
                }
            }
        }
        return out;
    }
    // Cuts for all broken rows (Gomory): the present values break them, but no solution does.
    // Earlier cuts that no longer touch are forgotten.
    auto cut() -> std::uint64_t {
        std::erase_if(rows_, [&](const Row& r) { return kinds_[r.name] == Kind::cut; });
        std::vector<Row> fresh;
        for (const Row& r : rows_) {
            if (kinds_[r.name] != Kind::integer || r.constant.is_integer()) {
                continue;
            }
            const BigRational f = fraction_of(r.constant);
            const BigRational odds = over(f, one().subtract(f));
            Row c{.name = kinds_.size(), .constant = f.negate(), .factors = {}};
            for (std::size_t j = 0; j < others_.size(); ++j) {
                // On one side with the unknown the factor has the other sign.
                const BigRational a = r.factors[j].negate();
                if (kinds_[others_[j]] == Kind::integer) {
                    const BigRational g = fraction_of(a);
                    c.factors.push_back(g <= f ? g : times(odds, one().subtract(g)));
                } else {
                    c.factors.push_back(a.sign() >= 0 ? a : times(odds, a.negate()));
                }
            }
            kinds_.push_back(Kind::cut);
            fresh.push_back(std::move(c));
        }
        rows_.append_range(fresh);
        return fresh.size();
    }
    // The unknown of a row is at most the integer below its value, or at least the one above.
    auto halve(std::size_t row, bool below) -> void {
        const Row& r = rows_[row];
        const BigRational limit = below ? floor_of(r.constant) : floor_of(r.constant).add(one());
        Row s{.name = kinds_.size(), .constant = below ? limit : limit.negate(), .factors = std::vector<BigRational>(others_.size(), zero())};
        add(s, r, below ? one().negate() : one());
        kinds_.push_back(Kind::integer);
        rows_.push_back(std::move(s));
    }
    [[nodiscard]] auto solution(std::size_t n) const -> std::vector<BigRational> {
        std::vector<BigRational> x(n, zero());
        for (const Row& r : rows_) {
            if (r.name < n) {
                x[r.name] = r.constant;
            }
        }
        return x;
    }

private:
    static auto add(Row& to, const Row& from, const BigRational& factor) -> void {
        if (factor.is_zero()) {
            return;
        }
        to.constant = to.constant.add(times(factor, from.constant));
        for (auto&& [x, y] : std::views::zip(to.factors, from.factors)) {
            if (!y.is_zero()) {
                x = x.add(times(factor, y));
            }
        }
    }
    auto exchange(std::size_t leaves, std::size_t enters) -> void {
        // Solve the row for the one that enters.
        Row r = rows_[leaves];
        const BigRational pivot = r.factors[enters];
        r.factors[enters] = one().negate();
        r.constant = over(r.constant.negate(), pivot);
        for (BigRational& f : r.factors) {
            f = over(f.negate(), pivot);
        }
        std::swap(r.name, others_[enters]);
        const auto put_in = [&](Row& to) {
            const BigRational factor = std::exchange(to.factors[enters], zero());
            add(to, r, factor);
        };
        for (std::size_t i = 0; i < rows_.size(); ++i) {
            if (i != leaves) {
                put_in(rows_[i]);
            }
        }
        put_in(goal_);
        rows_[leaves] = std::move(r);
    }

    std::vector<std::size_t> others_;
    std::vector<Kind> kinds_;  // of every name
    std::vector<Row> rows_;
    Row goal_;
};

struct Search {
    IntegerProgram program;
    SearchLimits limits;
    IntegerSolution out;

    // Whether something above the best value is still possible below this bound.
    [[nodiscard]] auto promises(const BigRational& bound) const -> bool {
        const bool whole = std::ranges::all_of(std::views::iota(std::size_t{0}, program.objective.size()), [&](std::size_t j) { return program.objective[j] == 0 || program.continuous.empty() || !program.continuous[j]; });
        return out.x.empty() || (whole ? floor_of(bound) : bound) > out.value;
    }
    auto run() -> Outcome {
        std::vector<Dictionary> open{Dictionary(program)};
        for (bool first = true; !open.empty(); first = false) {
            Dictionary d = std::move(open.back());
            open.pop_back();
            if (!first && !promises(d.value())) {
                continue;
            }
            if (out.steps >= limits.steps) {
                return Outcome::stopped;
            }
            ++out.steps;
            ++out.nodes;
            State state = d.repair(out.steps, limits.steps);
            if (first && state == State::good) {
                d.set_goal(program.objective);
                state = d.climb(out.steps, limits.steps);
            }
            for (std::uint32_t round = first ? limits.rounds_first : limits.rounds_later; round > 0 && state == State::good && d.broken() != kNone && promises(d.value()); --round) {
                out.cuts += d.cut();
                state = d.repair(out.steps, limits.steps);
            }
            if (state == State::tired || state == State::endless) {
                return state == State::tired ? Outcome::stopped : Outcome::unbounded;
            }
            if (state == State::impossible || !promises(d.value())) {
                continue;
            }
            const std::size_t row = d.broken();
            if (row == kNone) {
                out.x = d.solution(program.objective.size());
                out.value = d.value();
                continue;
            }
            open.push_back(d);
            open.back().halve(row, true);
            d.halve(row, false);
            open.push_back(std::move(d));
        }
        return out.x.empty() ? Outcome::infeasible : Outcome::optimal;
    }
};

auto check(const IntegerProgram& p, const SearchLimits& limits) -> Result<void> {
    const std::size_t n = p.objective.size();
    if (p.rows.size() > 200 || n > 200 || limits.steps > std::uint64_t{1} << 32 || limits.rounds_first > 100 || limits.rounds_later > 100) {
        return make_error<void>(MathError::overflow);
    }
    const bool fits = p.rows.size() == p.bounds.size() && (p.continuous.empty() || p.continuous.size() == n) && std::ranges::all_of(p.rows, [&](const auto& row) { return row.size() == n; });
    return fits ? Result<void>{} : make_error<void>(MathError::domain_error);
}

}  // namespace

auto maximize_integer(const IntegerProgram& program, SearchLimits limits) -> Result<IntegerSolution> {
    return check(program, limits).transform([&] {
        if (program.objective.empty()) {
            // Without unknowns the rows say 0 <= bound.
            const bool good = std::ranges::all_of(program.bounds, [](i64 b) { return b >= 0; });
            return IntegerSolution{.outcome = good ? Outcome::optimal : Outcome::infeasible, .x = {}, .value = zero()};
        }
        Search search{.program = program, .limits = limits, .out = {.x = {}, .value = zero()}};
        search.out.outcome = search.run();
        if (search.out.outcome == Outcome::unbounded) {
            // Without the integers there is no limit. With them there is none either if there is any
            // solution at all, because all numbers are rational.
            std::ranges::fill(search.program.objective, 0);
            const Outcome found = search.run();
            search.out.outcome = found == Outcome::optimal ? Outcome::unbounded : found;
            search.out.value = zero();
            for (const auto& [c, x] : std::views::zip(program.objective, search.out.x)) {
                search.out.value = search.out.value.add(times(BigRational::from_int(c), x));
            }
        }
        return search.out;
    });
}
auto maximize_relaxation(const IntegerProgram& program, SearchLimits limits) -> Result<IntegerSolution> {
    return check(program, limits).and_then([&] {
        IntegerProgram loose = program;
        loose.continuous.assign(program.objective.size(), true);
        return maximize_integer(loose, limits);
    });
}

// ---- Knapsacks ---------------------------------------------------------------------------------

namespace {

auto no_negative(std::span<const i64> xs) -> bool {
    return std::ranges::all_of(xs, [](i64 x) { return x >= 0; });
}
// For numbers that are not negative; nothing for a sum that is too large.
auto plus(std::optional<i64> a, i64 b) -> std::optional<i64> { return a && *a <= kMost - b ? std::optional{*a + b} : std::nullopt; }
auto total(std::span<const i64> xs) -> std::optional<i64> { return std::ranges::fold_left(xs, std::optional<i64>{0}, plus); }
auto small_table(std::size_t items, i64 capacity) -> bool {
    const auto room = static_cast<std::uint64_t>(capacity);
    return items <= kMostCells && room < kMostCells && items * (room + 1) <= kMostCells;
}

}  // namespace

auto bounded_knapsack(std::span<const i64> weights, std::span<const i64> values, std::span<const std::uint64_t> copies, i64 capacity) -> Result<Load> {
    const std::size_t n = weights.size();
    if (values.size() != n || copies.size() != n || capacity < 0 || !no_negative(weights) || !no_negative(values)) {
        return make_error<Load>(MathError::domain_error);
    }
    if (!small_table(n, capacity)) {
        return make_error<Load>(MathError::overflow);
    }
    const auto room = static_cast<std::size_t>(capacity);
    std::vector<i64> best(room + 1);
    std::vector<std::vector<std::uint32_t>> taken(n);
    Load out{.copies = std::vector<std::uint64_t>(n)};
    std::optional<i64> always = 0;  // of items without weight, which are all taken
    for (std::size_t i = 0; i < n; ++i) {
        const auto w = static_cast<std::uint64_t>(weights[i]);
        const std::uint64_t most = w == 0 ? copies[i] : std::min<std::uint64_t>(copies[i], room / w);
        if (values[i] == 0 || most == 0) {
            continue;
        }
        if (most > static_cast<std::uint64_t>(kMost / values[i])) {
            return make_error<Load>(MathError::overflow);
        }
        if (w == 0) {
            always = plus(always, static_cast<i64>(most) * values[i]);
            out.copies[i] = most;
            continue;
        }
        // For each remainder of the room by w: the best of the last most + 1 entries, each with the
        // value of the copies that fill the difference.
        const std::vector<i64> before = best;
        taken[i].resize(room + 1);
        const auto weight = static_cast<std::size_t>(w);
        for (std::size_t rest = 0; rest < weight && rest <= room; ++rest) {
            std::deque<std::size_t> window;  // numbers k of weights, the best first
            for (std::size_t k = 0; rest + k * weight <= room; ++k) {
                const i64 here = before.at(rest + k * weight);
                const auto old = [&](std::size_t from) { return before.at(rest + from * weight); };
                const auto gain = [&](std::size_t from) { return static_cast<i64>(k - from) * values[i]; };
                if (!window.empty() && k - window.front() > most) {
                    window.pop_front();
                }
                while (!window.empty() && here - old(window.back()) >= gain(window.back())) {
                    window.pop_back();
                }
                window.push_back(k);
                const auto sum = plus(old(window.front()), gain(window.front()));
                if (!sum) {
                    return make_error<Load>(MathError::overflow);
                }
                best.at(rest + k * weight) = *sum;
                taken[i].at(rest + k * weight) = static_cast<std::uint32_t>(k - window.front());
            }
        }
    }
    const auto sum = plus(always, best[room]);
    if (!sum) {
        return make_error<Load>(MathError::overflow);
    }
    out.value = *sum;
    std::size_t left = room;
    for (std::size_t i = n; i-- > 0;) {
        if (!taken[i].empty()) {
            out.copies[i] = taken[i].at(left);
            left -= static_cast<std::size_t>(out.copies[i]) * static_cast<std::size_t>(weights[i]);
        }
    }
    return out;
}
auto unbounded_knapsack(std::span<const i64> weights, std::span<const i64> values, i64 capacity) -> Result<Load> {
    const std::size_t n = weights.size();
    if (values.size() != n || capacity < 0 || !no_negative(weights) || !no_negative(values) || std::ranges::contains(weights, 0)) {
        return make_error<Load>(MathError::domain_error);
    }
    if (!small_table(n, capacity)) {
        return make_error<Load>(MathError::overflow);
    }
    const auto room = static_cast<std::size_t>(capacity);
    std::vector<i64> best(room + 1);
    std::vector<std::size_t> last(room + 1, kNone);
    for (std::size_t here = 1; here <= room; ++here) {
        best[here] = best.at(here - 1);
        for (std::size_t i = 0; i < n; ++i) {
            const auto w = static_cast<std::uint64_t>(weights[i]);
            if (w > here) {
                continue;
            }
            const auto sum = plus(best.at(here - static_cast<std::size_t>(w)), values[i]);
            if (!sum) {
                return make_error<Load>(MathError::overflow);
            }
            if (*sum > best[here]) {
                best[here] = *sum;
                last[here] = i;
            }
        }
    }
    Load out{.copies = std::vector<std::uint64_t>(n), .value = best[room]};
    for (std::size_t here = room; here > 0;) {
        const std::size_t i = last[here];
        if (i == kNone) {
            --here;
        } else {
            ++out.copies[i];
            here -= static_cast<std::size_t>(weights[i]);
        }
    }
    return out;
}

namespace {

struct Choice {
    i64 weight = 0;
    i64 value = 0;
    std::uint32_t mask = 0;
};
// All choices among some items, by weight: each item doubles the list, and two lists are merged.
auto choices(std::span<const i64> weights, std::span<const i64> values) -> std::vector<Choice> {
    std::vector<Choice> out{{}};
    for (std::size_t i = 0; i < weights.size(); ++i) {
        std::vector<Choice> more = out;
        for (Choice& c : more) {
            c = {.weight = c.weight + weights[i], .value = c.value + (values.empty() ? 0 : values[i]), .mask = c.mask | 1U << i};
        }
        std::vector<Choice> all;
        all.reserve(2 * out.size());
        std::ranges::merge(out, more, std::back_inserter(all), {}, &Choice::weight, &Choice::weight);
        out = std::move(all);
    }
    return out;
}

}  // namespace

auto knapsack_by_halves(std::span<const i64> weights, std::span<const i64> values, i64 capacity) -> Result<Load> {
    const std::size_t n = weights.size();
    if (values.size() != n || capacity < 0 || !no_negative(weights) || !no_negative(values)) {
        return make_error<Load>(MathError::domain_error);
    }
    if (n > 40 || !total(weights) || !total(values)) {
        return make_error<Load>(MathError::overflow);
    }
    const std::size_t half = n / 2;
    const auto low = choices(weights.first(half), values.first(half));
    const auto high = choices(weights.subspan(half), values.subspan(half));
    // The less one half weighs, the more there is to choose from in the other.
    Load out{.copies = std::vector<std::uint64_t>(n), .value = -1};
    std::uint64_t mask = 0;
    Choice best{.value = -1};
    auto next = high.begin();
    for (const Choice& a : low | std::views::reverse) {
        for (; next != high.end() && next->weight <= capacity - a.weight; ++next) {
            best = next->value > best.value ? *next : best;
        }
        if (best.value >= 0 && a.value + best.value > out.value) {
            out.value = a.value + best.value;
            mask = a.mask | static_cast<std::uint64_t>(best.mask) << half;
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        out.copies[i] = mask >> i & 1;
    }
    return out;
}
auto subset_with_sum(std::span<const i64> numbers, i64 target) -> Result<std::optional<std::vector<std::size_t>>> {
    using Out = std::optional<std::vector<std::size_t>>;
    const auto sizes = numbers | std::views::transform([](i64 x) { return x < 0 && x > -kMost ? -x : x < 0 ? kMost : x; }) | std::ranges::to<std::vector<i64>>();
    if (numbers.size() > 40 || std::ranges::contains(numbers, std::numeric_limits<i64>::min()) || !total(sizes)) {
        return make_error<Out>(MathError::overflow);
    }
    // To take a negative number is the same as to leave out its size, if all negative numbers are
    // taken at first and the target is raised by them.
    i64 goal = target;
    for (const auto& [x, size] : std::views::zip(numbers, sizes)) {
        if (x < 0) {
            if (goal > kMost - size) {
                return Out{};
            }
            goal += size;
        }
    }
    const std::size_t half = numbers.size() / 2;
    const auto low = choices(std::span(sizes).first(half), {});
    const auto high = choices(std::span(sizes).subspan(half), {});
    auto next = high.begin();
    for (const Choice& a : low | std::views::reverse) {
        if (a.weight > goal) {
            continue;
        }
        while (next != high.end() && next->weight < goal - a.weight) {
            ++next;
        }
        if (next != high.end() && next->weight == goal - a.weight) {
            const std::uint64_t mask = a.mask | static_cast<std::uint64_t>(next->mask) << half;
            return Out{std::views::iota(std::size_t{0}, numbers.size()) | std::views::filter([&](std::size_t i) { return ((mask >> i & 1) != 0) != (numbers[i] < 0); }) | std::ranges::to<std::vector<std::size_t>>()};
        }
    }
    return Out{};
}

// ---- Bins --------------------------------------------------------------------------------------

auto fewest_bins_bound(std::span<const i64> sizes, i64 capacity) -> Result<std::size_t> {
    if (sizes.size() > 1000 || capacity > i64{1} << 50) {
        return make_error<std::size_t>(MathError::overflow);
    }
    if (std::ranges::any_of(sizes, [&](i64 s) { return s < 1 || s > capacity; })) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    i64 best = 0;
    std::set<i64> smallest{0};
    std::ranges::copy_if(sizes, std::inserter(smallest, smallest.end()), [&](i64 s) { return s <= capacity / 2; });
    for (const i64 k : smallest) {
        // Above a half: one in each bin, and up to capacity - k with room for others. From k to a half:
        // into that room, and what is too much into new bins.
        i64 large = 0;
        i64 room = 0;
        i64 small = 0;
        for (const i64 s : sizes) {
            if (s > capacity / 2) {
                ++large;
                room += s <= capacity - k ? capacity - s : 0;
            } else if (s >= k) {
                small += s;
            }
        }
        best = std::max(best, large + (small > room ? (small - room - 1) / capacity + 1 : 0));
    }
    return static_cast<std::size_t>(best);
}
auto pack_bins(std::span<const i64> sizes, i64 capacity, std::uint64_t steps) -> Result<Packing> {
    return fewest_bins_bound(sizes, capacity).transform([&](std::size_t bound) {
        const std::size_t n = sizes.size();
        std::vector<std::size_t> order(n);
        std::ranges::iota(order, std::size_t{0});
        std::ranges::stable_sort(order, std::greater{}, [&](std::size_t i) { return sizes[i]; });
        std::vector<std::size_t> bin_of(n);
        std::vector<i64> room;
        for (const std::size_t i : order) {
            // The bin with the least room that is enough.
            std::size_t best = room.size();
            for (std::size_t b = 0; b < room.size(); ++b) {
                if (room[b] >= sizes[i] && (best == room.size() || room[b] < room[best])) {
                    best = b;
                }
            }
            if (best == room.size()) {
                room.push_back(capacity);
            }
            room[best] -= sizes[i];
            bin_of[i] = best;
        }
        std::size_t fewest = room.size();
        // What still has to be packed from each place on.
        std::vector<i64> rest(n + 1);
        for (std::size_t k = n; k-- > 0;) {
            rest[k] = rest.at(k + 1) + sizes[order[k]];
        }
        // One item after another into each open bin or a new one. An item as large as the one before
        // does not go further to the left, and of bins with the same room the first one is enough.
        std::vector<std::size_t> now(n);
        std::vector<std::size_t> next(n);
        const auto leftmost = [&](std::size_t k) -> std::size_t {
            if (k == 0) {
                return 0;
            }
            const std::size_t before = order.at(k - 1);
            return sizes[order[k]] == sizes[before] ? now.at(k - 1) : 0;
        };
        room.clear();
        std::size_t k = 0;
        bool tired = false;
        while (fewest > bound) {
            if (steps == 0) {
                tired = true;
                break;
            }
            --steps;
            std::size_t b = kNone;
            if (k == n) {
                // Each step kept the number below the best one.
                fewest = room.size();
                for (std::size_t i = 0; i < n; ++i) {
                    bin_of[order[i]] = now[i];
                }
            } else {
                const i64 lacks = rest[k] - std::ranges::fold_left(room, i64{0}, std::plus{});
                const std::size_t more = lacks > 0 ? static_cast<std::size_t>((lacks - 1) / capacity) + 1 : 0;
                const auto open = std::span(room).subspan(leftmost(k));
                for (std::size_t c = next[k]; more + room.size() < fewest && c <= room.size() && b == kNone; ++c) {
                    if (c == room.size() ? room.size() + 1 < fewest : room[c] >= sizes[order[k]] && std::ranges::find(open, room[c]) - open.begin() + leftmost(k) == c) {
                        b = c;
                    }
                }
            }
            if (b != kNone) {
                if (b == room.size()) {
                    room.push_back(capacity);
                }
                room[b] -= sizes[order[k]];
                now[k] = b;
                next[k] = b + 1;
                if (++k < n) {
                    next[k] = leftmost(k);
                }
                continue;
            }
            if (k == 0) {
                break;
            }
            --k;
            i64& back = room.at(now[k]);
            back += sizes[order[k]];
            if (back == capacity) {
                room.pop_back();  // the item had opened the bin, and later ones are gone
            }
        }
        Packing out{.bins = {}, .is_optimal = !tired};
        std::vector<std::size_t> number(n, kNone);
        for (std::size_t i = 0; i < n; ++i) {
            std::size_t& b = number.at(bin_of[i]);
            if (b == kNone) {
                b = out.bins.size();
                out.bins.emplace_back();
            }
            out.bins[b].push_back(i);
        }
        return out;
    });
}

// ---- Coins -------------------------------------------------------------------------------------

auto fewest_coins(std::span<const i64> coins, i64 amount) -> Result<std::optional<std::vector<std::uint64_t>>> {
    using Out = std::optional<std::vector<std::uint64_t>>;
    if (amount < 0 || std::ranges::any_of(coins, [](i64 c) { return c < 1; })) {
        return make_error<Out>(MathError::domain_error);
    }
    if (!small_table(coins.size(), amount)) {
        return make_error<Out>(MathError::overflow);
    }
    const auto all = static_cast<std::size_t>(amount);
    std::vector<std::size_t> fewest(all + 1, kNone);
    std::vector<std::size_t> last(all + 1);
    fewest[0] = 0;
    for (std::size_t here = 1; here <= all; ++here) {
        for (std::size_t i = 0; i < coins.size(); ++i) {
            const std::size_t before = static_cast<std::uint64_t>(coins[i]) <= here ? fewest.at(here - static_cast<std::size_t>(coins[i])) : kNone;
            if (before != kNone && before + 1 < fewest[here]) {
                fewest[here] = before + 1;
                last[here] = i;
            }
        }
    }
    if (fewest[all] == kNone) {
        return Out{};
    }
    std::vector<std::uint64_t> out(coins.size());
    for (std::size_t here = all; here > 0; here -= static_cast<std::size_t>(coins[last[here]])) {
        ++out[last[here]];
    }
    return Out{std::move(out)};
}
auto largest_unpayable(std::span<const i64> coins) -> Result<i64> {
    if (coins.size() > 1000 || std::ranges::any_of(coins, [](i64 c) { return c > i64{1} << 40; })) {
        return make_error<i64>(MathError::overflow);
    }
    if (std::ranges::any_of(coins, [](i64 c) { return c < 1; }) || std::ranges::fold_left(coins, i64{0}, [](i64 a, i64 b) { return std::gcd(a, b); }) != 1) {
        return make_error<i64>(MathError::domain_error);
    }
    const i64 least = std::ranges::min(coins);
    if (least > i64{1} << 20) {
        return make_error<i64>(MathError::overflow);
    }
    // For each remainder by the least coin the least amount that can be paid: each further coin goes
    // twice round every circle of remainders that it makes (Boecker and Liptak).
    const auto n = static_cast<std::size_t>(least);
    std::vector<i64> first(n, kMost);
    first[0] = 0;
    for (const i64 c : coins) {
        const auto step = static_cast<std::size_t>(c % least);
        const auto circles = static_cast<std::size_t>(std::gcd(c, least));
        for (std::size_t start = 0; step != 0 && start < circles; ++start) {
            std::size_t at = start;
            i64 now = kMost;
            for (std::size_t k = 0; k < 2 * (n / circles); ++k) {
                now = std::min(now == kMost ? kMost : now + c, first[at]);
                first[at] = now;
                at = (at + step) % n;
            }
        }
    }
    return std::ranges::max(first) - least;
}

}  // namespace nimblecas::integer_programming
