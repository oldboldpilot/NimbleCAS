// Gap sequences, sorting networks, inversion tables and comparison bounds.
// @author Olumuyiwa Oluwasanmi

module nimblecas.sorting;

import std;
import nimblecas.core;
import nimblecas.bigint;

namespace nimblecas::sorting {

namespace detail {

auto is_order(std::span<const std::size_t> order, std::size_t n) -> bool {
    if (order.size() != n) {
        return false;
    }
    std::vector<bool> seen(n);
    for (const std::size_t i : order) {
        if (i >= n || seen[i]) {
            return false;
        }
        seen[i] = true;
    }
    return true;
}

namespace {

using Compare = std::function<bool(std::size_t, std::size_t)>;

struct Links {
    const Compare& goes_before;
    std::vector<std::size_t> next;  // next.size() ends a list

    // Sorts the elements lo .. hi-1 and returns the head of their list.
    auto sort(std::size_t lo, std::size_t hi) -> std::size_t {
        if (hi - lo == 1) {
            return lo;
        }
        const std::size_t middle = lo + (hi - lo) / 2;
        const std::size_t left = sort(lo, middle);
        return merge(left, sort(middle, hi));
    }
    auto merge(std::size_t left, std::size_t right) -> std::size_t {
        const std::size_t end = next.size();
        const auto take = [&] {
            std::size_t& from = goes_before(right, left) ? right : left;
            return std::exchange(from, next.at(from));
        };
        const std::size_t head = take();
        std::size_t tail = head;
        while (left != end && right != end) {
            next.at(tail) = take();
            tail = next[tail];
        }
        next.at(tail) = left == end ? right : left;
        return head;
    }
};

auto ford_johnson_of(std::vector<std::size_t> items, const Compare& goes_before)
    -> std::vector<std::size_t> {
    if (items.size() < 2) {
        return items;
    }
    std::vector<std::size_t> winners;
    std::map<std::size_t, std::size_t> loser_of;
    for (std::size_t i = 1; i < items.size(); i += 2) {
        std::size_t low = items.at(i - 1);
        std::size_t high = items[i];
        if (goes_before(high, low)) {
            std::swap(low, high);
        }
        winners.push_back(high);
        loser_of.emplace(high, low);
    }
    const auto sorted = ford_johnson_of(std::move(winners), goes_before);
    std::vector<std::size_t> losers;  // in the order of their winners, an odd one last
    for (const std::size_t w : sorted) {
        losers.push_back(loser_of.at(w));
    }
    if (items.size() % 2 == 1) {
        losers.push_back(items.back());
    }
    std::vector<std::size_t> chain{losers.front()};
    chain.insert(chain.end(), sorted.begin(), sorted.end());

    // Losers 2 .. t of each group go in from the last to the first, so that each is searched for
    // among at most 2^k - 1 elements. The groups end at t = 1, 3, 5, 11, 21, ...: t' = 2^k - t.
    std::size_t done = 1;
    for (std::size_t power = 4; done < losers.size(); power *= 2) {
        const std::size_t end = std::min(power - done, losers.size());
        for (std::size_t i = end; i-- > done;) {
            // The winner of loser i bounds the search; an unpaired loser has none.
            const auto bound = i < sorted.size() ? std::ranges::find(chain, sorted[i]) : chain.end();
            chain.insert(upper(chain.begin(), bound, losers[i], goes_before), losers[i]);
        }
        done = end;
    }
    return chain;
}

}  // namespace

auto merge_links(std::size_t n, const Compare& goes_before) -> std::vector<std::size_t> {
    std::vector<std::size_t> order;
    if (n == 0) {
        return order;
    }
    Links links{.goes_before = goes_before, .next = std::vector<std::size_t>(n, n)};
    for (std::size_t i = links.sort(0, n); i != n; i = links.next[i]) {
        order.push_back(i);
    }
    return order;
}

auto ford_johnson(std::size_t n, const Compare& goes_before) -> std::vector<std::size_t> {
    std::vector<std::size_t> items(n);
    std::iota(items.begin(), items.end(), std::size_t{0});
    return ford_johnson_of(std::move(items), goes_before);
}

}  // namespace detail

// ---- Gap sequences ---------------------------------------------------------------------------

namespace {

// 1 and the following values below n, greatest first. next(previous) gives the values.
auto descending_gaps(std::size_t n, const auto& next) -> std::vector<std::size_t> {
    std::vector<std::size_t> gaps{1};
    for (std::size_t gap = next(1); gap < n; gap = next(gap)) {
        gaps.push_back(gap);
        if (gap > std::numeric_limits<std::size_t>::max() / 9) {
            break;
        }
    }
    std::ranges::reverse(gaps);
    return gaps;
}

}  // namespace

auto halving_gaps(std::size_t n) -> std::vector<std::size_t> {
    std::vector<std::size_t> gaps;
    for (std::size_t gap = n / 2; gap > 1; gap /= 2) {
        gaps.push_back(gap);
    }
    gaps.push_back(1);
    return gaps;
}
auto hibbard_gaps(std::size_t n) -> std::vector<std::size_t> {
    return descending_gaps(n, [](std::size_t gap) { return 2 * gap + 1; });
}
auto ternary_gaps(std::size_t n) -> std::vector<std::size_t> {
    return descending_gaps(n, [](std::size_t gap) { return 3 * gap + 1; });
}
auto pratt_gaps(std::size_t n) -> std::vector<std::size_t> {
    std::set<std::size_t, std::greater<>> gaps{1};
    std::vector<std::size_t> queue{1};
    while (!queue.empty()) {
        const std::size_t gap = queue.back();
        queue.pop_back();
        for (const std::size_t factor : {std::size_t{2}, std::size_t{3}}) {
            // gap * factor < n, without overflow
            if (n > 0 && gap <= (n - 1) / factor && gaps.insert(gap * factor).second) {
                queue.push_back(gap * factor);
            }
        }
    }
    return {gaps.begin(), gaps.end()};
}
auto sedgewick_gaps(std::size_t n) -> std::vector<std::size_t> {
    // 9 (2^s - 2^(s/2)) + 1 for even s and 8 * 2^s - 6 * 2^((s+1)/2) + 1 for odd s.
    std::vector<std::size_t> gaps;
    for (int s = 0; s < 58; ++s) {
        const std::size_t whole = std::size_t{1} << s;
        const std::size_t half = std::size_t{1} << ((s + 1) / 2);
        const std::size_t gap = s % 2 == 0 ? 9 * (whole - half) + 1 : 8 * whole - 6 * half + 1;
        if (gap >= n && s > 0) {
            break;
        }
        gaps.push_back(gap);
    }
    std::ranges::reverse(gaps);
    return gaps;
}
auto ciura_gaps(std::size_t n) -> std::vector<std::size_t> {
    static constexpr std::array<std::size_t, 8> kMeasured{1, 4, 10, 23, 57, 132, 301, 701};
    return descending_gaps(n, [](std::size_t gap) {
        const auto at = std::ranges::upper_bound(kMeasured, gap);
        return at != kMeasured.end() ? *at : gap / 4 * 9 + gap % 4 * 9 / 4;
    });
}

// ---- Tapes -----------------------------------------------------------------------------------

auto polyphase_distribution(std::size_t level, std::size_t tapes)
    -> Result<std::vector<std::uint64_t>> {
    if (tapes < 3) {
        return make_error<std::vector<std::uint64_t>>(MathError::domain_error);
    }
    if (tapes > kMaxTapes) {
        return make_error<std::vector<std::uint64_t>>(MathError::overflow);
    }
    std::vector<std::uint64_t> runs(tapes - 1);
    runs.front() = 1;
    for (std::size_t l = 0; l < level; ++l) {
        // The fullest tape is emptied last, so its count is added to every other tape.
        const std::uint64_t most = runs.front();
        std::ranges::rotate(runs, std::next(runs.begin()));
        runs.back() = 0;
        for (std::uint64_t& r : runs) {
            if (r > std::numeric_limits<std::uint64_t>::max() - most) {
                return make_error<std::vector<std::uint64_t>>(MathError::overflow);
            }
            r += most;
        }
    }
    return runs;
}

auto polyphase_layout(std::size_t runs, std::size_t tapes) -> Result<PolyphaseLayout> {
    if (tapes < 3) {
        return make_error<PolyphaseLayout>(MathError::domain_error);
    }
    if (tapes > kMaxTapes || runs > std::size_t{1} << 24) {
        return make_error<PolyphaseLayout>(MathError::overflow);
    }
    const std::size_t inputs = tapes - 1;
    PolyphaseLayout layout{.runs = std::vector<std::vector<std::size_t>>(inputs),
                           .dummies = std::vector<std::size_t>(inputs)};
    if (runs < 2) {
        if (runs == 1) {
            layout.runs.front().push_back(0);
        }
        return layout;
    }
    // Every tape starts a level full of dummies, and each real run replaces one where most are
    // left, so that the dummies stay spread evenly.
    std::vector<std::size_t> perfect(inputs, 1);
    layout.dummies = perfect;
    std::size_t j = 0;
    for (std::size_t r = 0; r < runs; ++r) {
        if (layout.dummies.at(j) == 0) {
            const std::size_t most = perfect.front();
            for (std::size_t i = 0; i < inputs; ++i) {
                const std::size_t wanted = most + (i + 1 < inputs ? perfect.at(i + 1) : 0);
                layout.dummies[i] += wanted - perfect[i];
                perfect[i] = wanted;
            }
            j = 0;
        }
        layout.runs.at(j).push_back(r);
        --layout.dummies.at(j);
        if (j + 1 < inputs && layout.dummies.at(j) < layout.dummies.at(j + 1)) {
            ++j;
        } else if (layout.dummies.at(j) != 0) {
            j = 0;
        }
    }
    return layout;
}

auto cascade_distribution(std::size_t level, std::size_t tapes) -> Result<std::vector<std::uint64_t>> {
    using Runs = std::vector<std::uint64_t>;
    if (tapes < 3) {
        return make_error<Runs>(MathError::domain_error);
    }
    if (tapes > kMaxTapes) {
        return make_error<Runs>(MathError::overflow);
    }
    Runs runs(tapes - 1);
    runs.front() = 1;
    for (std::size_t i = 0; i < level; ++i) {
        // The sums of the first 1, 2, ..., tapes - 1 numbers, the last one first.
        for (std::size_t k = 1; k < runs.size(); ++k) {
            const std::uint64_t before = runs.at(k - 1);
            if (before > std::numeric_limits<std::uint64_t>::max() - runs[k]) {
                return make_error<Runs>(MathError::overflow);
            }
            runs[k] += before;
        }
        std::ranges::reverse(runs);
    }
    return runs;
}

auto cascade_layout(std::size_t runs, std::size_t tapes) -> Result<PolyphaseLayout> {
    if (runs > std::size_t{1} << 24) {
        return make_error<PolyphaseLayout>(MathError::overflow);
    }
    auto perfect = cascade_distribution(0, tapes);
    for (std::size_t level = 1; perfect && std::ranges::fold_left(*perfect, std::uint64_t{0}, std::plus{}) < runs; ++level) {
        perfect = cascade_distribution(level, tapes);
    }
    return perfect.transform([&](const std::vector<std::uint64_t>& room) {
        PolyphaseLayout layout{.runs = std::vector<std::vector<std::size_t>>(room.size()), .dummies = {}};
        if (runs == 0) {
            layout.dummies.resize(room.size());
            return layout;
        }
        // Each run takes the place of a dummy where most are left.
        std::priority_queue<std::pair<std::uint64_t, std::size_t>> most;
        for (std::size_t i = 0; i < room.size(); ++i) {
            most.emplace(room[i], room.size() - i);
        }
        for (std::size_t r = 0; r < runs; ++r) {
            const auto [left, tape] = most.top();
            most.pop();
            layout.runs.at(room.size() - tape).push_back(r);
            most.emplace(left - 1, tape);
        }
        for (std::size_t i = 0; i < room.size(); ++i) {
            layout.dummies.push_back(static_cast<std::size_t>(room[i]) - layout.runs[i].size());
        }
        return layout;
    });
}

// ---- Networks --------------------------------------------------------------------------------

auto merge_exchange_network(std::size_t lines) -> Result<Network> {
    if (lines > kMaxLines) {
        return make_error<Network>(MathError::overflow);
    }
    Network network{.lines = lines, .comparators = {}};
    const std::size_t top = std::bit_ceil(lines) / 2;
    for (std::size_t p = top; p > 0; p /= 2) {
        std::size_t remainder = 0;
        std::size_t distance = p;
        for (std::size_t q = top;; q /= 2) {
            for (std::size_t i = 0; i + distance < lines; ++i) {
                if ((i & p) == remainder) {
                    network.comparators.push_back({i, i + distance});
                }
            }
            if (q == p) {
                break;
            }
            distance = q - p;
            remainder = p;
        }
    }
    return network;
}

auto bitonic_network(std::size_t lines) -> Result<Network> {
    if (lines > kMaxLines) {
        return make_error<Network>(MathError::overflow);
    }
    Network network{.lines = lines, .comparators = {}};
    // Lines beyond the last hold +infinity: no comparator moves it, so they need not exist.
    const auto compare = [&](std::size_t low, std::size_t high) {
        if (high < lines) {
            network.comparators.push_back({low, high});
        }
    };
    for (std::size_t block = 2; block / 2 < lines; block *= 2) {
        for (std::size_t start = 0; start < lines; start += block) {
            for (std::size_t i = 0; i < block / 2; ++i) {
                compare(start + i, start + block - 1 - i);
            }
        }
        for (std::size_t half = block / 4; half > 0; half /= 2) {
            for (std::size_t i = 0; i < lines; ++i) {
                if ((i & half) == 0) {
                    compare(i, i + half);
                }
            }
        }
    }
    return network;
}

auto odd_even_transposition_network(std::size_t lines) -> Result<Network> {
    if (lines > kMaxLines) {
        return make_error<Network>(MathError::overflow);
    }
    Network network{.lines = lines, .comparators = {}};
    for (std::size_t step = 0; step < lines; ++step) {
        for (std::size_t i = step % 2; i + 1 < lines; i += 2) {
            network.comparators.push_back({i, i + 1});
        }
    }
    return network;
}

auto optimal_network(std::size_t lines) -> Result<Network> {
    if (lines <= 8) {
        return merge_exchange_network(lines);  // attains the minimum there
    }
    if (lines == 9) {
        return Network{.lines = 9, .comparators = {{0, 3}, {1, 7}, {2, 5}, {4, 8}, {0, 7}, {2, 4},
                                                   {3, 8}, {5, 6}, {0, 2}, {1, 3}, {4, 5}, {7, 8},
                                                   {1, 4}, {3, 6}, {5, 7}, {0, 1}, {2, 4}, {3, 5},
                                                   {6, 8}, {2, 3}, {4, 5}, {6, 7}, {1, 2}, {3, 4},
                                                   {5, 6}}};
    }
    if (lines == 10) {
        return Network{.lines = 10,
                       .comparators = {{0, 8}, {1, 9}, {2, 7}, {3, 5}, {4, 6}, {0, 2},
                                       {1, 4}, {5, 8}, {7, 9}, {0, 3}, {2, 4}, {5, 7},
                                       {6, 9}, {0, 1}, {3, 6}, {8, 9}, {1, 5}, {2, 3},
                                       {4, 8}, {6, 7}, {1, 2}, {3, 5}, {4, 6}, {7, 8},
                                       {2, 3}, {4, 5}, {6, 7}, {3, 4}, {5, 6}}};
    }
    return make_error<Network>(MathError::not_implemented);
}

auto network_depth(const Network& network) -> Result<std::size_t> {
    if (network.lines > kMaxLines) {
        return make_error<std::size_t>(MathError::overflow);
    }
    std::vector<std::size_t> busy(network.lines);
    std::size_t depth = 0;
    for (const auto& [low, high] : network.comparators) {
        if (low == high || std::max(low, high) >= network.lines) {
            return make_error<std::size_t>(MathError::domain_error);
        }
        const std::size_t step = std::max(busy[low], busy[high]) + 1;
        busy[low] = step;
        busy[high] = step;
        depth = std::max(depth, step);
    }
    return depth;
}

auto sorts_everything(const Network& network) -> Result<bool> {
    return network_depth(network).and_then([&](std::size_t) -> Result<bool> {
        if (network.lines > kMaxZeroOneLines) {
            return make_error<bool>(MathError::not_implemented);
        }
        // 64 inputs at a time: bit b of word i is the value on line i in input 64 * block + b.
        static constexpr std::array<std::uint64_t, 6> kPatterns{
            0xAAAAAAAAAAAAAAAA, 0xCCCCCCCCCCCCCCCC, 0xF0F0F0F0F0F0F0F0,
            0xFF00FF00FF00FF00, 0xFFFF0000FFFF0000, 0xFFFFFFFF00000000};
        const std::size_t blocks = network.lines > 6 ? std::size_t{1} << (network.lines - 6) : 1;
        std::vector<std::uint64_t> line(network.lines);
        for (std::size_t block = 0; block < blocks; ++block) {
            for (std::size_t i = 0; i < line.size(); ++i) {
                line[i] = i < 6 ? kPatterns.at(i)
                                : ((block >> (i - 6)) & 1U) != 0 ? ~std::uint64_t{0} : 0;
            }
            for (const auto& [low, high] : network.comparators) {
                const std::uint64_t both = line[low] & line[high];
                line[high] |= line[low];
                line[low] = both;
            }
            for (const auto& [a, b] : line | std::views::pairwise) {
                if ((a & ~b) != 0) {
                    return false;
                }
            }
        }
        return true;
    });
}

// ---- Inversions ------------------------------------------------------------------------------

auto inversion_table(std::span<const std::size_t> permutation)
    -> Result<std::vector<std::size_t>> {
    const std::size_t n = permutation.size();
    if (!detail::is_order(permutation, n)) {
        return make_error<std::vector<std::size_t>>(MathError::domain_error);
    }
    // One level for each bit: among the values that agree above the bit, those with the bit set
    // are greater, and are counted as they pass.
    std::vector<std::size_t> table(n);
    for (std::size_t bit = 1; bit < n; bit *= 2) {
        std::vector<std::size_t> greater(n / (2 * bit) + 1);
        for (const std::size_t v : permutation) {
            const std::size_t group = v / (2 * bit);
            if ((v & bit) != 0) {
                ++greater.at(group);
            } else {
                table[v] += greater.at(group);
            }
        }
    }
    return table;
}

auto from_inversion_table(std::span<const std::size_t> table) -> Result<std::vector<std::size_t>> {
    const std::size_t n = table.size();
    std::vector<std::size_t> permutation;
    permutation.reserve(n);
    for (std::size_t v = n; v-- > 0;) {
        // The greater values stand already, and exactly table[v] of them go to the left of v.
        if (table[v] > permutation.size()) {
            return make_error<std::vector<std::size_t>>(MathError::domain_error);
        }
        permutation.insert(permutation.begin() + static_cast<std::ptrdiff_t>(table[v]), v);
    }
    return permutation;
}

// ---- Bounds ----------------------------------------------------------------------------------

auto binary_insertion_comparisons(std::uint64_t n) -> Result<std::uint64_t> {
    // n c - 2^c + 1 with c = ceil(lg n).
    if (n < 2) {
        return 0;
    }
    const auto c = static_cast<std::uint64_t>(std::bit_width(n - 1));
    if (c == 64 || n > std::numeric_limits<std::uint64_t>::max() / c) {
        return make_error<std::uint64_t>(MathError::overflow);
    }
    return n * c - (std::uint64_t{1} << c) + 1;
}

auto merge_insertion_comparisons(std::uint64_t n) -> Result<std::uint64_t> {
    if (n > 10'000'000) {
        return make_error<std::uint64_t>(MathError::overflow);
    }
    std::uint64_t sum = 0;
    for (std::uint64_t k = 2; k <= n; ++k) {
        // ceil(lg(3k / 4)) is the least e with 3k <= 2^(e + 2).
        sum += static_cast<std::uint64_t>(std::bit_width(3 * k - 1)) - 2;
    }
    return sum;
}

auto comparison_lower_bound(std::uint64_t n) -> Result<std::uint64_t> {
    if (n > 5000) {
        return make_error<std::uint64_t>(MathError::overflow);
    }
    BigInt factorial = BigInt::from_u64(1);
    for (std::uint64_t k = 2; k <= n; ++k) {
        factorial = factorial.multiply(BigInt::from_u64(k));
    }
    // The floating-point estimate starts below the answer, and exact comparisons settle it.
    const double estimate = std::lgamma(static_cast<double>(n) + 1) / std::numbers::ln2;
    auto bits = static_cast<std::uint64_t>(std::max(0.0, std::floor(estimate) - 1));
    BigInt power = BigInt::from_u64(2).pow(bits);
    for (; power < factorial; ++bits) {
        power = power.add(power);
    }
    return bits;
}

auto minimum_comparisons(std::uint64_t n) -> Result<std::uint64_t> {
    return n > 22 ? make_error<std::uint64_t>(MathError::not_implemented)
                  : merge_insertion_comparisons(n);
}

}  // namespace nimblecas::sorting
