// The steps from one object to the next, and ranks.
// @author Olumuyiwa Oluwasanmi

module nimblecas.combinatorial_generation;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigcombinatorics;

namespace nimblecas::generation {

struct Maker {
    template <Cursor C>
    static auto sequence(auto&&... arguments) -> Sequence<C> {
        return Sequence{C{std::forward<decltype(arguments)>(arguments)...}};
    }
};

namespace {

auto first_numbers(std::size_t n) -> Tuple {
    return std::views::iota(std::size_t{0}, n) | std::ranges::to<Tuple>();
}
auto big(std::size_t n) -> BigInt { return BigInt::from_u64(n); }
// a * b / c, where the quotient is known to be exact and c is not 0.
auto scaled(const BigInt& a, std::size_t b, std::size_t c) -> BigInt {
    return a.multiply(big(b)).divide(big(c)).value_or(BigInt{});
}
// The sequence, unless its objects have too many entries.
auto up_to_most(std::size_t entries, auto make) -> Result<decltype(make())> {
    return entries > kMostEntries ? make_error<decltype(make())>(MathError::overflow) : Result<decltype(make())>{make()};
}
auto below(const BigInt& rank, const BigInt& count) -> bool { return rank.sign() >= 0 && rank < count; }

// The number of ways to complete a balanced string with that many '(' and ')' to come.
auto completions(std::size_t opens, std::size_t closes) -> Result<BigInt> {
    if (opens > closes) {
        return BigInt{};
    }
    return binomial(static_cast<std::int64_t>(opens + closes), static_cast<std::int64_t>(opens))
        .transform([&](const BigInt& all) { return scaled(all, closes - opens + 1, closes + 1); });
}

}  // namespace

// ---- Tuples ------------------------------------------------------------------------------------

auto TupleCursor::advance() -> bool {
    for (auto [digit, radix] : std::views::zip(digits_, radices_) | std::views::reverse) {
        if (++digit < radix) {
            return true;
        }
        digit = 0;
    }
    return false;
}

GrayTupleCursor::GrayTupleCursor(Tuple radices)
    : radices_(std::move(radices)), digits_(radices_.size()), down_(radices_.size()) {
    for (std::size_t i = radices_.size(); i-- > 0;) {
        if (radices_[i] > 1) {
            places_.push_back(i);
        }
    }
    focus_ = first_numbers(places_.size() + 1);
}

auto GrayTupleCursor::advance() -> bool {
    const std::size_t j = std::exchange(focus_.front(), 0);
    if (j == places_.size()) {
        return false;
    }
    const std::size_t i = places_[j];
    std::size_t& digit = digits_[i];
    down_[i] ? --digit : ++digit;
    if (digit == 0 || digit + 1 == radices_[i]) {
        down_[i] = !down_[i];
        focus_[j] = std::exchange(focus_.at(j + 1), j + 1);
    }
    return true;
}

auto tuples(Tuple radices) -> Sequence<TupleCursor> {
    return std::ranges::contains(radices, 0U) ? Sequence<TupleCursor>{}
                                              : Maker::sequence<TupleCursor>(std::move(radices));
}
auto gray_tuples(Tuple radices) -> Sequence<GrayTupleCursor> {
    return std::ranges::contains(radices, 0U) ? Sequence<GrayTupleCursor>{}
                                              : Maker::sequence<GrayTupleCursor>(std::move(radices));
}

auto gray_rank(std::uint64_t code) -> std::uint64_t {
    for (const int shift : {1, 2, 4, 8, 16, 32}) {
        code ^= code >> shift;
    }
    return code;
}

namespace {

// From a balanced cycle of n bits to one of n + 2 bits (Robinson and Cohn). The cycle is cut at l
// chosen flips into blocks, l odd; every block is run four times, every chosen flip but the last
// one twice, and each new coordinate flips l + 1 times.
auto two_more_bits(Tuple cycle, std::size_t n) -> Tuple {
    const std::size_t total = std::size_t{4} << n;
    const std::size_t low = total / (2 * (n + 2)) * 2;
    const std::size_t raised = (total - low * (n + 2)) / 2;  // coordinates with low + 2 flips
    Tuple count(n);
    for (const std::size_t c : cycle) {
        ++count.at(c);
    }
    // The new coordinates get low + 2 if there is room, and the most frequent old ones follow.
    const std::size_t fresh = raised >= 2 ? low + 2 : low;
    Tuple order = first_numbers(n);
    std::ranges::stable_sort(order, std::greater{}, [&](std::size_t c) { return count.at(c); });
    // How many flips of each coordinate to choose; the last chosen one counts twice.
    Tuple quota(n);
    for (std::size_t i = 0; i < n; ++i) {
        const std::size_t want = low + (i < raised - (fresh > low ? 2 : 0) ? 2 : 0);
        quota.at(order[i]) = (4 * count.at(order[i]) - want) / 2;
    }
    const auto last = static_cast<std::size_t>(std::ranges::max_element(quota) - quota.begin());
    quota.at(last) -= 2;
    std::ranges::rotate(cycle, std::next(std::ranges::find(cycle, last)));  // it ends the cycle
    std::vector<Tuple> blocks(1);
    Tuple cuts;
    for (const std::size_t c : cycle | std::views::take(cycle.size() - 1)) {
        if (quota.at(c) > 0) {
            --quota.at(c);
            cuts.push_back(c);
            blocks.emplace_back();
        } else {
            blocks.back().push_back(c);
        }
    }
    Tuple out;
    out.reserve(total);
    const auto forward = [&](const Tuple& b) { out.append_range(b); };
    const auto backward = [&](const Tuple& b) { out.append_range(b | std::views::reverse); };
    std::size_t a = n + 1;
    std::size_t b = n;
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        forward(blocks[i]);
        out.push_back(a);
        backward(blocks[i]);
        out.push_back(b);
        forward(blocks[i]);
        if (i < cuts.size()) {
            out.push_back(cuts[i]);
        }
        std::swap(a, b);
    }
    out.push_back(n + 1);
    for (std::size_t i = blocks.size(); i-- > 0;) {
        backward(blocks[i]);
        if (i > 0) {
            out.push_back(cuts.at(i - 1));
        }
    }
    out.push_back(n);
    return out;
}

}  // namespace

auto balanced_gray_code(std::size_t bits) -> Result<Tuple> {
    if (bits == 0 || bits > 24) {
        return make_error<Tuple>(MathError::domain_error);
    }
    Tuple cycle = bits % 2 == 1 ? Tuple{0, 0} : Tuple{0, 1, 0, 1};
    for (std::size_t n = bits % 2 == 1 ? 1 : 2; n < bits; n += 2) {
        cycle = two_more_bits(std::move(cycle), n);
    }
    return cycle;
}

auto de_bruijn_sequence(std::size_t m, std::size_t n) -> Result<Tuple> {
    if (m == 0 || n == 0) {
        return make_error<Tuple>(MathError::domain_error);
    }
    constexpr std::size_t kMost = std::size_t{1} << 26;
    std::size_t length = 1;
    for (std::size_t i = 0; i < n && m > 1; ++i) {
        if (length > kMost / m) {
            return make_error<Tuple>(MathError::overflow);
        }
        length *= m;
    }
    if (m == 1) {
        return Tuple{0};
    }
    return lyndon_words(m, n).transform([&](const Sequence<LyndonCursor>& words) {
        Tuple out;
        out.reserve(length);
        for (const Tuple& word : words) {
            if (n % word.size() == 0) {
                out.append_range(word);
            }
        }
        return out;
    });
}

// ---- Permutations ------------------------------------------------------------------------------

PlainChangesCursor::PlainChangesCursor(std::size_t n)
    : items_(first_numbers(n)), where_(items_), left_(n, true) {}

auto PlainChangesCursor::advance() -> bool {
    // The greatest item with a smaller neighbour ahead of it moves; the greater ones turn round.
    for (std::size_t item = items_.size(); item-- > 0;) {
        const std::size_t at = where_[item];
        const bool blocked = left_[item] ? at == 0 : at + 1 == items_.size();
        if (!blocked) {
            const std::size_t to = left_[item] ? at - 1 : at + 1;
            if (const std::size_t other = items_.at(to); other < item) {
                std::swap(items_[at], items_.at(to));
                std::swap(where_[item], where_[other]);
                return true;
            }
        }
        left_[item] = !left_[item];
    }
    return false;
}

HeapCursor::HeapCursor(std::size_t n) : items_(first_numbers(n)), count_(n) {}

auto HeapCursor::advance() -> bool {
    for (std::size_t i = 1; i < items_.size(); ++i) {
        if (count_[i] < i) {
            std::swap(items_[i], items_.at(i % 2 == 0 ? 0 : count_[i]));
            ++count_[i];
            return true;
        }
        count_[i] = 0;
    }
    return false;
}

auto permutations_of(std::size_t n) -> Result<Sequence<ArrangementCursor>> {
    return up_to_most(n, [&] { return Maker::sequence<ArrangementCursor>(first_numbers(n)); });
}
auto multiset_permutations(Tuple items) -> Sequence<ArrangementCursor> {
    std::ranges::sort(items);
    return Maker::sequence<ArrangementCursor>(std::move(items));
}
auto plain_changes(std::size_t n) -> Result<Sequence<PlainChangesCursor>> {
    return up_to_most(n, [&] { return Maker::sequence<PlainChangesCursor>(n); });
}
auto heap_permutations(std::size_t n) -> Result<Sequence<HeapCursor>> {
    return up_to_most(n, [&] { return Maker::sequence<HeapCursor>(n); });
}

namespace {

using Counts = std::map<std::size_t, std::size_t>;

auto counts_of(const Tuple& items) -> Counts {
    Counts counts;
    for (const std::size_t x : items) {
        ++counts[x];
    }
    return counts;
}
auto arrangements(const Counts& counts) -> Result<BigInt> {
    const auto sizes = counts | std::views::values |
                       std::views::transform([](std::size_t c) { return static_cast<std::int64_t>(c); }) |
                       std::ranges::to<std::vector<std::int64_t>>();
    return multinomial(sizes);
}

}  // namespace

auto permutation_rank(const Tuple& arrangement) -> Result<BigInt> {
    Counts counts = counts_of(arrangement);
    return arrangements(counts).transform([&](BigInt all) {
        BigInt rank;
        std::size_t left = arrangement.size();
        for (const std::size_t x : arrangement) {
            // Of all arrangements of what is left, a share of c / left begins with an item.
            std::size_t smaller = 0;
            for (const auto& [y, c] : counts) {
                smaller += y < x ? c : 0;
            }
            rank = rank.add(scaled(all, smaller, left));
            all = scaled(all, counts[x]--, left--);
        }
        return rank;
    });
}

auto permutation_unrank(Tuple items, const BigInt& rank) -> Result<Tuple> {
    Counts counts = counts_of(items);
    return arrangements(counts).and_then([&](BigInt all) -> Result<Tuple> {
        if (!below(rank, all)) {
            return make_error<Tuple>(MathError::domain_error);
        }
        BigInt rest = rank;
        std::size_t left = items.size();
        for (std::size_t& item : items) {
            for (auto& [x, c] : counts) {
                const BigInt here = scaled(all, c, left);
                if (rest < here) {
                    item = x;
                    all = here;
                    --c;
                    --left;
                    break;
                }
                rest = rest.subtract(here);
            }
        }
        return std::move(items);
    });
}

// ---- Combinations ------------------------------------------------------------------------------

CombinationCursor::CombinationCursor(std::size_t n, std::size_t k) : n_(n), chosen_(first_numbers(k)) {}

auto CombinationCursor::advance() -> bool {
    std::size_t limit = n_;  // each element has to stay below the limit of its place
    for (auto at = chosen_.rbegin(); at != chosen_.rend(); ++at, --limit) {
        if (*at + 1 < limit) {
            std::iota(std::prev(at.base()), chosen_.end(), *at + 1);
            return true;
        }
    }
    return false;
}

// Both orders list the bit strings with their first digit at the greatest element. A string of
// zeros and ones begins with one digit for the first part of the list and with the other digit for
// the rest; a flag gives the digit to begin with, and next_flag the flag for what follows.
GrayCombinationCursor::GrayCombinationCursor(std::size_t n, std::size_t k, CombinationOrder order)
    : k_(k), order_(order), bits_(n) {
    complete(n, n - k, k, false);
}

auto GrayCombinationCursor::next_flag(std::size_t length, bool flag, bool digit) const -> bool {
    if (order_ == CombinationOrder::revolving_door) {
        return digit != flag;  // the second part runs backwards
    }
    return length % 2 == 0 ? flag && digit : flag || !digit;
}

auto GrayCombinationCursor::complete(std::size_t at, std::size_t zeros, std::size_t ones, bool flag)
    -> void {
    for (; at > 0; --at) {
        const bool digit = zeros == 0 || (ones > 0 && flag);
        bits_.at(at - 1) = digit;
        --(digit ? ones : zeros);
        flag = next_flag(at, flag, digit);
    }
    chosen_.clear();
    for (std::size_t i = 0; i < bits_.size(); ++i) {
        if (bits_[i]) {
            chosen_.push_back(i);
        }
    }
}

auto GrayCombinationCursor::advance() -> bool {
    struct Place {
        std::size_t length, zeros, ones;
        bool flag;
    };
    // The last place that still has its first digit and could have the other one.
    std::optional<Place> turn;
    Place at{.length = bits_.size(), .zeros = bits_.size() - k_, .ones = k_, .flag = false};
    for (; at.zeros > 0 && at.ones > 0; --at.length) {
        const bool digit = bits_.at(at.length - 1);
        if (digit == at.flag) {
            turn = at;
        }
        --(digit ? at.ones : at.zeros);
        at.flag = next_flag(at.length, at.flag, digit);
    }
    if (!turn) {
        return false;
    }
    const bool digit = !turn->flag;
    bits_.at(turn->length - 1) = digit;
    complete(turn->length - 1, turn->zeros - (digit ? 0 : 1), turn->ones - (digit ? 1 : 0),
             next_flag(turn->length, turn->flag, digit));
    return true;
}

auto combinations_of(std::size_t n, std::size_t k) -> Result<Sequence<CombinationCursor>> {
    if (k > n) {
        return Sequence<CombinationCursor>{};
    }
    return up_to_most(k, [&] { return Maker::sequence<CombinationCursor>(n, k); });
}
auto revolving_door(std::size_t n, std::size_t k) -> Result<Sequence<GrayCombinationCursor>> {
    if (k > n) {
        return Sequence<GrayCombinationCursor>{};
    }
    return up_to_most(n, [&] { return Maker::sequence<GrayCombinationCursor>(n, k, CombinationOrder::revolving_door); });
}
auto homogeneous_combinations(std::size_t n, std::size_t k) -> Result<Sequence<GrayCombinationCursor>> {
    if (k > n) {
        return Sequence<GrayCombinationCursor>{};
    }
    return up_to_most(n, [&] { return Maker::sequence<GrayCombinationCursor>(n, k, CombinationOrder::chase); });
}

namespace {

auto subsets(std::size_t n, std::size_t k) -> Result<BigInt> {
    constexpr std::size_t kMost = std::numeric_limits<std::int64_t>::max();
    if (n > kMost || k > kMost) {
        return make_error<BigInt>(MathError::overflow);
    }
    return binomial(static_cast<std::int64_t>(n), static_cast<std::int64_t>(k));
}

}  // namespace

auto combination_rank(std::size_t n, const Tuple& chosen) -> Result<BigInt> {
    if (std::ranges::adjacent_find(chosen, std::greater_equal{}) != chosen.end() ||
        (!chosen.empty() && chosen.back() >= n)) {
        return make_error<BigInt>(MathError::domain_error);
    }
    // Lists that agree before place i and are smaller there: the sum of the subsets of what is
    // above each smaller element, which telescopes.
    Result<BigInt> rank = BigInt{};
    std::size_t from = 0;
    std::size_t left = chosen.size();
    for (const std::size_t c : chosen) {
        rank = std::move(rank).and_then([&](const BigInt& sum) {
            return subsets(n - from, left).and_then([&](const BigInt& all) {
                return subsets(n - c, left).transform([&](const BigInt& rest) {
                    return sum.add(all).subtract(rest);
                });
            });
        });
        from = c + 1;
        --left;
    }
    return rank;
}

auto combination_unrank(std::size_t n, std::size_t k, const BigInt& rank) -> Result<Tuple> {
    if (n > std::size_t{1} << 20 || (k <= n && std::min(k, n - k) > std::size_t{1} << 15)) {
        return make_error<Tuple>(MathError::overflow);
    }
    return subsets(n, k).and_then([&](BigInt all) -> Result<Tuple> {
        if (!below(rank, all)) {
            return make_error<Tuple>(MathError::domain_error);
        }
        Tuple chosen;
        BigInt rest = rank;
        for (std::size_t v = 0; chosen.size() < k; ++v) {
            const BigInt with = scaled(all, k - chosen.size(), n - v);
            if (rest < with) {
                chosen.push_back(v);
                all = with;
            } else {
                rest = rest.subtract(with);
                all = all.subtract(with);
            }
        }
        return chosen;
    });
}

// ---- Compositions and partitions ---------------------------------------------------------------

auto CompositionCursor::advance() -> bool {
    if (parts_.size() < 2) {
        return false;
    }
    const std::size_t last = parts_.back();
    parts_.pop_back();
    ++parts_.back();
    parts_.insert(parts_.end(), last - 1, 1);
    return true;
}

auto FixedCompositionCursor::advance() -> bool {
    // Behind the part that grows, the parts are 1 but for the last one, which takes the rest.
    std::size_t spare = 0;  // the sum of the parts passed, less one for each
    for (auto at = parts_.rbegin(); at != parts_.rend(); ++at) {
        if (spare > 0) {
            ++*at;
            std::fill(at.base(), parts_.end(), 1);
            parts_.back() = spare;
            return true;
        }
        spare += *at - 1;
    }
    return false;
}

auto PartitionCursor::advance() -> bool {
    std::size_t rest = 1;
    while (!parts_.empty() && parts_.back() == 1) {
        parts_.pop_back();
        ++rest;
    }
    if (parts_.empty()) {
        return false;
    }
    const std::size_t part = --parts_.back();
    parts_.insert(parts_.end(), rest / part, part);
    if (rest % part != 0) {
        parts_.push_back(rest % part);
    }
    return true;
}

auto FixedPartitionCursor::advance() -> bool {
    // The first part that is at least 2 below the greatest one grows, and those before it follow.
    std::size_t sum = parts_.empty() ? 0 : parts_.front();
    for (std::size_t j = 1; j < parts_.size(); ++j) {
        sum += parts_[j];
        if (const std::size_t part = parts_[j] + 1; part < parts_.front()) {
            std::ranges::fill(parts_ | std::views::take(j + 1), part);
            parts_.front() = sum - j * part;
            return true;
        }
    }
    return false;
}

auto compositions(std::size_t n) -> Result<Sequence<CompositionCursor>> {
    return up_to_most(n, [&] { return Maker::sequence<CompositionCursor>(Tuple(n, 1)); });
}
auto compositions_into(std::size_t n, std::size_t k) -> Result<Sequence<FixedCompositionCursor>> {
    if (k > n || (k == 0 && n > 0)) {
        return Sequence<FixedCompositionCursor>{};
    }
    return up_to_most(k, [&] {
        Tuple first(k, 1);
        if (k > 0) {
            first.back() = n - k + 1;
        }
        return Maker::sequence<FixedCompositionCursor>(std::move(first));
    });
}
auto partitions(std::size_t n) -> Result<Sequence<PartitionCursor>> {
    return up_to_most(n, [&] { return Maker::sequence<PartitionCursor>(n == 0 ? Tuple{} : Tuple{n}); });
}
auto partitions_into(std::size_t n, std::size_t k) -> Result<Sequence<FixedPartitionCursor>> {
    if (k > n || (k == 0 && n > 0)) {
        return Sequence<FixedPartitionCursor>{};
    }
    return up_to_most(k, [&] {
        Tuple first(k, 1);
        if (k > 0) {
            first.front() = n - k + 1;
        }
        return Maker::sequence<FixedPartitionCursor>(std::move(first));
    });
}

auto SetPartitionCursor::advance() -> bool {
    for (std::size_t i = blocks_.size(); i-- > 1;) {
        if (blocks_[i] < most_[i]) {
            const std::size_t most = std::max(most_[i], ++blocks_[i] + 1);
            std::ranges::fill(blocks_ | std::views::drop(i + 1), 0);
            std::ranges::fill(most_ | std::views::drop(i + 1), most);
            return true;
        }
    }
    return false;
}

auto set_partitions(std::size_t n) -> Result<Sequence<SetPartitionCursor>> {
    return up_to_most(n, [&] { return Maker::sequence<SetPartitionCursor>(n); });
}

auto blocks_of(const Tuple& growth) -> Result<std::vector<Tuple>> {
    std::vector<Tuple> blocks;
    for (std::size_t i = 0; i < growth.size(); ++i) {
        if (growth[i] > blocks.size()) {
            return make_error<std::vector<Tuple>>(MathError::domain_error);
        }
        if (growth[i] == blocks.size()) {
            blocks.emplace_back();
        }
        blocks.at(growth[i]).push_back(i);
    }
    return blocks;
}

// ---- Trees -------------------------------------------------------------------------------------

auto ParenthesesCursor::advance() -> bool {
    // The last '(' with an open pair before it becomes ')'; behind it come all '(' and then ')'.
    std::size_t opens = 0;
    std::size_t depth = 0;  // open pairs before the current place
    for (std::size_t i = text_.size(); i-- > 0;) {
        if (text_[i] == ')') {
            ++depth;
            continue;
        }
        --depth;
        ++opens;
        if (depth > 0) {
            text_.resize(i);
            text_.push_back(')');
            text_.append(opens, '(').append(opens + depth - 1, ')');
            return true;
        }
    }
    return false;
}

auto nested_parentheses(std::size_t n) -> Result<Sequence<ParenthesesCursor>> {
    return up_to_most(n, [&] { return Maker::sequence<ParenthesesCursor>(std::string(n, '(') + std::string(n, ')')); });
}

namespace {

auto is_balanced(std::string_view text) -> bool {
    std::size_t depth = 0;
    for (const char c : text) {
        if (c == '(') {
            ++depth;
        } else if (c != ')' || depth-- == 0) {
            return false;
        }
    }
    return depth == 0;
}

}  // namespace

auto parentheses_rank(std::string_view text) -> Result<BigInt> {
    if (!is_balanced(text)) {
        return make_error<BigInt>(MathError::domain_error);
    }
    Result<BigInt> rank = BigInt{};
    std::size_t opens = text.size() / 2;
    std::size_t closes = opens;
    for (const char c : text) {
        if (c == '(') {
            --opens;
            continue;
        }
        if (opens > 0) {  // the strings with '(' here come first
            rank = std::move(rank).and_then([&](const BigInt& sum) {
                return completions(opens - 1, closes).transform([&](const BigInt& n) { return sum.add(n); });
            });
        }
        --closes;
    }
    return rank;
}

auto parentheses_unrank(std::size_t n, const BigInt& rank) -> Result<std::string> {
    if (n > std::size_t{1} << 15) {
        return make_error<std::string>(MathError::overflow);
    }
    return completions(n, n).and_then([&](const BigInt& all) -> Result<std::string> {
        if (!below(rank, all)) {
            return make_error<std::string>(MathError::domain_error);
        }
        Result<std::string> text = std::string{};
        BigInt rest = rank;
        std::size_t opens = n;
        std::size_t closes = n;
        while (text && closes > 0) {
            const auto step = opens == 0 ? Result<BigInt>{BigInt{}} : completions(opens - 1, closes);
            text = std::move(text).and_then([&](std::string s) {
                return step.transform([&](const BigInt& here) {
                    if (rest < here) {
                        --opens;
                        s.push_back('(');
                    } else {
                        rest = rest.subtract(here);
                        --closes;
                        s.push_back(')');
                    }
                    return std::move(s);
                });
            });
        }
        return text;
    });
}

auto tree_of_parentheses(std::string_view text) -> Result<LinkedTree> {
    if (!is_balanced(text)) {
        return make_error<LinkedTree>(MathError::domain_error);
    }
    const std::size_t n = text.size() / 2;
    LinkedTree tree{.left = std::vector<std::optional<std::size_t>>(n),
                    .right = std::vector<std::optional<std::size_t>>(n)};
    Tuple open;
    std::optional<std::size_t> closed;  // the node of the ')' just read
    std::size_t node = 0;
    for (const char c : text) {
        if (c == ')') {
            closed = open.back();
            open.pop_back();
            continue;
        }
        if (closed) {
            tree.right.at(*closed) = node;
        } else if (!open.empty()) {
            tree.left.at(open.back()) = node;
        }
        closed.reset();
        open.push_back(node++);
    }
    return tree;
}

auto parentheses_of_tree(const LinkedTree& tree) -> Result<std::string> {
    const std::size_t n = tree.left.size();
    const auto refuse = [] { return make_error<std::string>(MathError::domain_error); };
    if (tree.right.size() != n) {
        return refuse();
    }
    std::string text;
    std::size_t next = 0;  // the number the next node in preorder must have
    std::vector<std::optional<std::size_t>> path;  // nodes whose left subtree is not finished
    std::optional<std::size_t> at = n == 0 ? std::nullopt : std::optional<std::size_t>{0};
    while (at || !path.empty()) {
        if (at) {
            if (*at != next || next == n) {
                return refuse();
            }
            ++next;
            text.push_back('(');
            path.push_back(at);
            at = tree.left.at(*at);
        } else {
            text.push_back(')');
            at = tree.right.at(*path.back());
            path.pop_back();
        }
    }
    return next == n ? Result<std::string>{std::move(text)} : refuse();
}

BinaryTreeCursor::BinaryTreeCursor(std::size_t n)
    : text_(std::string(n, '(') + std::string(n, ')')),
      tree_(tree_of_parentheses(text_.current()).value_or(LinkedTree{})) {}

auto BinaryTreeCursor::advance() -> bool {
    if (!text_.advance()) {
        return false;
    }
    tree_ = tree_of_parentheses(text_.current()).value_or(LinkedTree{});
    return true;
}

auto binary_trees(std::size_t n) -> Result<Sequence<BinaryTreeCursor>> {
    return up_to_most(n, [&] { return Maker::sequence<BinaryTreeCursor>(n); });
}

namespace {

// The next smaller level sequence: the node at p moves one level up, and the subtree of its old
// parent is repeated from there on. False if p is 0.
auto lower(Tuple& levels, std::size_t p) -> bool {
    if (p == 0) {
        return false;
    }
    std::size_t q = p - 1;
    while (levels.at(q) + 1 != levels.at(p)) {
        --q;
    }
    for (std::size_t i = p; i < levels.size(); ++i, ++q) {
        levels[i] = levels.at(q);
    }
    return true;
}
auto lower(Tuple& levels) -> bool {
    std::size_t p = levels.size() - 1;
    while (levels.at(p) == 1) {
        --p;
    }
    return lower(levels, p);
}

struct Halves {
    std::size_t size{};           // the number of nodes of the first subtree
    std::size_t height{};         // its height
    std::size_t other_height{};   // that of the tree without it
    bool central{};               // whether the root is the chosen centre
};
// The first subtree of the root against the rest, for at least two nodes.
auto halves(const Tuple& levels) -> Halves {
    const auto behind = std::ranges::find(levels.begin() + 2, levels.end(), 1U);
    const auto first = std::ranges::subrange(levels.begin() + 1, behind);
    const auto rest = std::ranges::subrange(behind, levels.end());
    Halves h{.size = first.size(), .height = std::ranges::max(first) - 1,
             .other_height = rest.empty() ? 0 : std::ranges::max(rest)};
    const std::size_t rest_size = rest.size() + 1;
    if (h.height != h.other_height) {
        h.central = h.height < h.other_height;
    } else if (h.size != rest_size) {
        h.central = h.size < rest_size;
    } else {
        // Two centres with halves of the same size: the greater half has the root.
        h.central = !std::ranges::lexicographical_compare(
            rest, first | std::views::drop(1), {}, {}, [](std::size_t level) { return level - 1; });
    }
    return h;
}
// The first sequence from this one down that has its root at the centre.
auto centre(Tuple& levels) -> void {
    const Halves h = halves(levels);
    if (h.central) {
        return;
    }
    const std::size_t p = h.size;  // the last node of the first subtree
    const bool deep = levels.at(p) > 2;
    lower(levels, p);
    if (deep) {
        // The rest has to be as high as the first subtree: it ends with a path of that length.
        const std::size_t path = halves(levels).height + 1;
        std::iota(levels.end() - static_cast<std::ptrdiff_t>(path), levels.end(), std::size_t{1});
    }
}

}  // namespace

RootedTreeCursor::RootedTreeCursor(std::size_t n) : levels_(first_numbers(n)) {}
auto RootedTreeCursor::advance() -> bool { return lower(levels_); }

FreeTreeCursor::FreeTreeCursor(std::size_t n) : levels_(first_numbers(n / 2 + 1)) {
    if (n == 1) {
        return;
    }
    levels_.append_range(std::views::iota(std::size_t{1}, (n + 1) / 2));
    centre(levels_);
}
auto FreeTreeCursor::advance() -> bool {
    if (!lower(levels_)) {
        return false;
    }
    centre(levels_);
    return true;
}

auto rooted_trees(std::size_t n) -> Result<Sequence<RootedTreeCursor>> {
    if (n == 0) {
        return Sequence<RootedTreeCursor>{};
    }
    return up_to_most(n, [&] { return Maker::sequence<RootedTreeCursor>(n); });
}
auto free_trees(std::size_t n) -> Result<Sequence<FreeTreeCursor>> {
    if (n == 0) {
        return Sequence<FreeTreeCursor>{};
    }
    return up_to_most(n, [&] { return Maker::sequence<FreeTreeCursor>(n); });
}

auto parents_of(const Tuple& levels) -> Result<std::vector<std::optional<std::size_t>>> {
    std::vector<std::optional<std::size_t>> parents;
    Tuple path;  // the last node on each level
    for (std::size_t i = 0; i < levels.size(); ++i) {
        const std::size_t level = levels[i];
        if (level > path.size() || (level == 0) != (i == 0)) {
            return make_error<std::vector<std::optional<std::size_t>>>(MathError::domain_error);
        }
        path.resize(level);
        parents.push_back(path.empty() ? std::nullopt : std::optional{path.back()});
        path.push_back(i);
    }
    return parents;
}

// ---- Necklaces, Lyndon words, Langford pairings --------------------------------------------------

auto LyndonCursor::advance() -> bool {
    const std::size_t period = word_.size();
    while (word_.size() < n_) {
        word_.push_back(word_.at(word_.size() - period));
    }
    while (!word_.empty() && word_.back() + 1 == m_) {
        word_.pop_back();
    }
    if (word_.empty()) {
        return false;
    }
    ++word_.back();
    return true;
}

auto NecklaceCursor::advance() -> bool {
    // Each word visited is a prefix of a power of a Lyndon word; it is a necklace if that word fits
    // a whole number of times.
    while (true) {
        std::size_t period = word_.size();
        while (period > 0 && word_.at(period - 1) + 1 == m_) {
            --period;
        }
        if (period == 0) {
            return false;
        }
        ++word_.at(period - 1);
        for (std::size_t i = period; i < word_.size(); ++i) {
            word_[i] = word_.at(i - period);
        }
        if (word_.size() % period == 0) {
            return true;
        }
    }
}

auto lyndon_words(std::size_t m, std::size_t n) -> Result<Sequence<LyndonCursor>> {
    if (m == 0 || n == 0) {
        return Sequence<LyndonCursor>{};
    }
    return up_to_most(n, [&] { return Maker::sequence<LyndonCursor>(m, n); });
}
auto necklaces(std::size_t m, std::size_t n) -> Result<Sequence<NecklaceCursor>> {
    if (m == 0 && n > 0) {
        return Sequence<NecklaceCursor>{};
    }
    return up_to_most(n, [&] { return Maker::sequence<NecklaceCursor>(m, n); });
}

LangfordCursor::LangfordCursor(std::size_t n) : n_(n), row_(2 * n), used_(n + 1) {}

auto LangfordCursor::advance() -> bool {
    std::size_t from = 1;  // the least number to try at the first empty place
    const auto take_back = [&] {
        if (moves_.empty()) {
            return false;
        }
        const auto [place, k] = moves_.back();
        moves_.pop_back();
        row_.at(place) = row_.at(place + k + 1) = 0;
        used_.at(k) = false;
        from = k + 1;
        return true;
    };
    if (moves_.size() == n_ && !take_back()) {
        return false;
    }
    while (moves_.size() < n_) {
        const auto place = static_cast<std::size_t>(std::ranges::find(row_, 0U) - row_.begin());
        std::size_t k = from;
        while (k <= n_ && place + k + 1 < row_.size() && (used_[k] || row_.at(place + k + 1) != 0)) {
            ++k;
        }
        if (k > n_ || place + k + 1 >= row_.size()) {
            if (!take_back()) {
                return false;
            }
            continue;
        }
        row_.at(place) = row_.at(place + k + 1) = k;
        used_[k] = true;
        moves_.emplace_back(place, k);
        from = 1;
    }
    return true;
}

auto langford_pairings(std::size_t n) -> Result<Sequence<LangfordCursor>> {
    if (n % 4 == 1 || n % 4 == 2) {
        return Sequence<LangfordCursor>{};
    }
    if (n > 16) {
        return make_error<Sequence<LangfordCursor>>(MathError::overflow);
    }
    // The cursor starts before the first pairing.
    const auto start = Maker::sequence<LangfordCursor>(n);
    return start.first().and_then([&](LangfordCursor cursor) {
        return n == 0 || cursor.advance() ? std::optional{Sequence{std::move(cursor)}} : std::nullopt;
    }).value_or(Sequence<LangfordCursor>{});
}

// ---- Topological orders ------------------------------------------------------------------------

TopologicalOrderCursor::TopologicalOrderCursor(std::size_t n, std::span<const std::pair<std::size_t, std::size_t>> relations) : after_(n), waits_for_(n) {
    for (const auto& [a, b] : relations) {
        after_.at(a).push_back(b);
        ++waits_for_.at(b);
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (waits_for_[i] == 0) {
            ready_.insert(i);
        }
    }
    fill();
}
auto TopologicalOrderCursor::take(std::size_t item) -> void {
    ready_.erase(item);
    order_.push_back(item);
    for (const std::size_t next : after_.at(item)) {
        if (--waits_for_.at(next) == 0) {
            ready_.insert(next);
        }
    }
}
auto TopologicalOrderCursor::fill() -> void {
    while (!ready_.empty()) {
        take(*ready_.begin());
    }
}
auto TopologicalOrderCursor::advance() -> bool {
    // Items go back from the end until another, greater one can take the place.
    while (!order_.empty()) {
        const std::size_t item = order_.back();
        order_.pop_back();
        for (const std::size_t next : after_.at(item)) {
            if (waits_for_.at(next)++ == 0) {
                ready_.erase(next);
            }
        }
        const auto greater = ready_.upper_bound(item);
        const std::optional<std::size_t> other = greater == ready_.end() ? std::nullopt : std::optional{*greater};
        ready_.insert(item);
        if (other) {
            take(*other);
            fill();
            return true;
        }
    }
    return false;
}

auto topological_orders(std::size_t n, std::span<const std::pair<std::size_t, std::size_t>> relations) -> Result<Sequence<TopologicalOrderCursor>> {
    using Orders = Sequence<TopologicalOrderCursor>;
    if (std::max(n, relations.size()) > kMostEntries) {
        return make_error<Orders>(MathError::overflow);
    }
    if (std::ranges::any_of(relations, [&](const auto& r) { return std::max(r.first, r.second) >= n; })) {
        return make_error<Orders>(MathError::domain_error);
    }
    const auto start = Maker::sequence<TopologicalOrderCursor>(n, relations);
    // A cycle leaves items over.
    return start.first()->current().size() == n ? start : Orders{};
}

}  // namespace nimblecas::generation
