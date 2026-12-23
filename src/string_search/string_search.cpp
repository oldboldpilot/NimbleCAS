// Matching, suffix arrays and automata, palindromes, Lyndon words, approximate matching.
// @author Olumuyiwa Oluwasanmi

module nimblecas.string_search;

import std;
import nimblecas.core;

namespace nimblecas::strings {

namespace {

auto byte(char c) -> unsigned char { return static_cast<unsigned char>(c); }

auto every_position(std::string_view text) -> Positions {
    return std::views::iota(std::size_t{0}, text.size() + 1) | std::ranges::to<Positions>();
}
// Whether a search has windows to look at; the empty pattern is answered by every_position.
auto fits(std::string_view text, std::string_view pattern) -> bool {
    return !pattern.empty() && pattern.size() <= text.size();
}
auto trivial(std::string_view text, std::string_view pattern) -> Positions {
    return pattern.empty() ? every_position(text) : Positions{};
}

}  // namespace

// ---- One pattern -----------------------------------------------------------------------------

auto border_lengths(std::string_view text) -> std::vector<std::size_t> {
    std::vector<std::size_t> border(text.size());
    std::size_t k = 0;
    for (std::size_t i = 1; i < text.size(); ++i) {
        while (k > 0 && text[k] != text[i]) {
            k = border.at(k - 1);
        }
        k += text[k] == text[i] ? 1 : 0;
        border[i] = k;
    }
    return border;
}

auto smallest_period(std::string_view text) -> std::size_t {
    return text.empty() ? 0 : text.size() - border_lengths(text).back();
}

auto z_function(std::string_view text) -> std::vector<std::size_t> {
    const std::size_t n = text.size();
    std::vector<std::size_t> z(n);
    if (n > 0) {
        z.front() = n;
    }
    // [start, end) is the match with the prefix that reaches farthest to the right.
    std::size_t start = 0;
    std::size_t end = 0;
    for (std::size_t i = 1; i < n; ++i) {
        std::size_t length = i < end ? std::min(end - i, z.at(i - start)) : 0;
        while (i + length < n && text[length] == text.at(i + length)) {
            ++length;
        }
        z[i] = length;
        if (i + length > end) {
            start = i;
            end = i + length;
        }
    }
    return z;
}

auto knuth_morris_pratt(std::string_view text, std::string_view pattern) -> Positions {
    if (!fits(text, pattern)) {
        return trivial(text, pattern);
    }
    const auto border = border_lengths(pattern);
    Positions found;
    std::size_t k = 0;  // bytes of the pattern that match
    for (std::size_t i = 0; i < text.size(); ++i) {
        while (k > 0 && (k == pattern.size() || pattern[k] != text[i])) {
            k = border.at(k - 1);
        }
        k += pattern[k] == text[i] ? 1 : 0;
        if (k == pattern.size()) {
            found.push_back(i + 1 - k);
        }
    }
    return found;
}

auto z_search(std::string_view text, std::string_view pattern) -> Positions {
    if (!fits(text, pattern)) {
        return trivial(text, pattern);
    }
    // No separator is needed: a longer match than the pattern is a match as well.
    const auto z = z_function(std::string{pattern}.append(text));
    Positions found;
    for (std::size_t i = pattern.size(); i + pattern.size() <= z.size(); ++i) {
        if (z[i] >= pattern.size()) {
            found.push_back(i - pattern.size());
        }
    }
    return found;
}

auto boyer_moore(std::string_view text, std::string_view pattern) -> Positions {
    if (!fits(text, pattern)) {
        return trivial(text, pattern);
    }
    const std::size_t m = pattern.size();
    std::array<std::size_t, 256> last{};  // 1 + the last place of each byte
    for (std::size_t i = 0; i < m; ++i) {
        last.at(byte(pattern[i])) = i + 1;
    }
    // shift[j]: how far to move when the suffix from j on matches and byte j-1 does not. Either the
    // suffix occurs again after another byte, or a border of the pattern fits its end.
    std::vector<std::size_t> shift(m + 1);
    std::vector<std::size_t> border(m + 1);  // border[i]: where the longest border of suffix i starts
    std::size_t i = m;
    std::size_t j = m + 1;
    border[i] = j;
    while (i > 0) {
        while (j <= m && pattern.at(i - 1) != pattern.at(j - 1)) {
            if (shift[j] == 0) {
                shift[j] = j - i;
            }
            j = border[j];
        }
        --i;
        --j;
        border[i] = j;
    }
    j = border.front();
    for (std::size_t k = 0; k <= m; ++k) {
        if (shift[k] == 0) {
            shift[k] = j;
        }
        if (k == j) {
            j = border[j];
        }
    }
    Positions found;
    for (std::size_t at = 0; at + m <= text.size();) {
        std::size_t left = m;
        while (left > 0 && pattern.at(left - 1) == text.at(at + left - 1)) {
            --left;
        }
        if (left == 0) {
            found.push_back(at);
            at += shift.front();
            continue;
        }
        const std::size_t seen = last.at(byte(text.at(at + left - 1)));
        at += std::max(shift[left], left > seen ? left - seen : 1);
    }
    return found;
}

auto horspool(std::string_view text, std::string_view pattern) -> Positions {
    if (!fits(text, pattern)) {
        return trivial(text, pattern);
    }
    const std::size_t m = pattern.size();
    std::array<std::size_t, 256> skip{};
    skip.fill(m);
    for (std::size_t i = 0; i + 1 < m; ++i) {
        skip.at(byte(pattern[i])) = m - 1 - i;
    }
    Positions found;
    for (std::size_t at = 0; at + m <= text.size();) {
        const auto window = text.substr(at, m);
        if (window == pattern) {
            found.push_back(at);
        }
        at += skip.at(byte(window.back()));
    }
    return found;
}

auto rabin_karp(std::string_view text, std::string_view pattern, std::uint64_t seed) -> Positions {
    if (!fits(text, pattern)) {
        return trivial(text, pattern);
    }
    constexpr std::uint64_t kPrime = 4294967291;  // the greatest below 2^32, so products fit
    const std::uint64_t base = 256 + seed % (kPrime - 512);
    const auto push = [&](std::uint64_t h, char c) { return (h * base + byte(c)) % kPrime; };
    const std::size_t m = pattern.size();
    std::uint64_t lead = 1;  // base^(m-1)
    for (std::size_t i = 1; i < m; ++i) {
        lead = lead * base % kPrime;
    }
    const std::uint64_t wanted = std::ranges::fold_left(pattern, std::uint64_t{0}, push);
    std::uint64_t hash = std::ranges::fold_left(text.substr(0, m), std::uint64_t{0}, push);
    Positions found;
    for (std::size_t at = 0;; ++at) {
        if (hash == wanted && text.substr(at, m) == pattern) {
            found.push_back(at);
        }
        if (at + m == text.size()) {
            return found;
        }
        hash = push((hash + kPrime - lead * byte(text[at]) % kPrime) % kPrime, text.at(at + m));
    }
}

auto shift_and(std::string_view text, std::string_view pattern) -> Result<Positions> {
    if (pattern.size() > 64) {
        return make_error<Positions>(MathError::not_implemented);
    }
    if (!fits(text, pattern)) {
        return trivial(text, pattern);
    }
    std::array<std::uint64_t, 256> places{};
    for (std::size_t i = 0; i < pattern.size(); ++i) {
        places.at(byte(pattern[i])) |= std::uint64_t{1} << i;
    }
    Positions found;
    std::uint64_t state = 0;  // bit i: the pattern up to byte i ends here
    for (std::size_t i = 0; i < text.size(); ++i) {
        state = (state << 1 | 1) & places.at(byte(text[i]));
        if ((state >> (pattern.size() - 1) & 1U) != 0) {
            found.push_back(i + 1 - pattern.size());
        }
    }
    return found;
}

// ---- Many patterns ---------------------------------------------------------------------------

PatternSet::PatternSet(std::span<const std::string> patterns) : states_(1) {
    for (std::size_t p = 0; p < patterns.size(); ++p) {
        std::size_t at = 0;
        for (const char c : patterns[p]) {
            const auto [place, fresh] = states_[at].next.try_emplace(byte(c), states_.size());
            at = place->second;
            if (fresh) {
                states_.emplace_back();
            }
        }
        states_[at].patterns.push_back(p);
        lengths_.push_back(patterns[p].size());
    }
    // Breadth first, so the links of shorter states are ready.
    std::deque<std::size_t> queue{0};
    while (!queue.empty()) {
        const std::size_t at = queue.front();
        queue.pop_front();
        for (const auto& [b, child] : states_[at].next) {
            State& state = states_[child];
            state.suffix = at == 0 ? 0 : step(states_[at].suffix, b);
            const State& suffix = states_[state.suffix];
            state.next_match = suffix.patterns.empty() ? suffix.next_match : state.suffix;
            queue.push_back(child);
        }
    }
}

auto PatternSet::step(std::size_t state, unsigned char b) const -> std::size_t {
    while (true) {
        const auto& next = states_[state].next;
        if (const auto to = next.find(b); to != next.end()) {
            return to->second;
        }
        if (state == 0) {
            return 0;
        }
        state = states_[state].suffix;
    }
}

auto PatternSet::find_all(std::string_view text) const -> std::vector<PatternMatch> {
    std::vector<PatternMatch> found;
    std::size_t state = 0;
    for (std::size_t end = 0; end <= text.size(); ++end) {
        // The root, the empty pattern's state, comes last on every chain.
        for (std::size_t at = state;; at = states_[at].next_match) {
            for (const std::size_t p : states_[at].patterns) {
                found.push_back({.position = end - lengths_[p], .pattern = p});
            }
            if (at == 0) {
                break;
            }
        }
        if (end < text.size()) {
            state = step(state, byte(text[end]));
        }
    }
    std::ranges::sort(found);
    return found;
}

// ---- Suffix array ----------------------------------------------------------------------------

auto suffix_array(std::string_view text) -> Positions {
    const std::size_t n = text.size();
    Positions suffixes(n);
    if (n == 0) {
        return suffixes;
    }
    std::vector<std::size_t> rank(n);  // by the first `length` bytes, from 0 without gaps
    std::vector<std::size_t> next(n);
    std::vector<std::size_t> count;
    // Stable counting sort of `next` by rank into `suffixes`.
    const auto sort_by_rank = [&](std::size_t ranks) {
        count.assign(ranks, 0);
        for (const std::size_t r : rank) {
            ++count.at(r);
        }
        std::exclusive_scan(count.begin(), count.end(), count.begin(), std::size_t{0});
        for (const std::size_t s : next) {
            suffixes.at(count.at(rank.at(s))++) = s;
        }
    };
    std::ranges::transform(text, rank.begin(), byte);
    std::iota(next.begin(), next.end(), std::size_t{0});
    sort_by_rank(256);
    for (std::size_t length = 0;; length = std::max<std::size_t>(1, 2 * length)) {
        // The suffixes are sorted by their first 2 * length bytes (one byte at first): rank them.
        const auto half = [&](std::size_t s) {  // 0 for a suffix that ends within the first half
            return length == 0 || s + length >= n ? 0 : rank.at(s + length) + 1;
        };
        std::vector<std::size_t> fresh(n);
        std::size_t ranks = 0;
        for (std::size_t i = 1; i < n; ++i) {
            const std::size_t a = suffixes.at(i - 1);
            const std::size_t b = suffixes[i];
            ranks += rank[a] != rank[b] || half(a) != half(b) ? 1 : 0;
            fresh[b] = ranks;
        }
        rank = std::move(fresh);
        if (ranks + 1 == n) {
            return suffixes;
        }
        // In the order of the second halves: the suffixes that have none, then the others.
        const std::size_t step = std::max<std::size_t>(1, 2 * length);
        std::size_t filled = 0;
        for (std::size_t s = n - std::min(n, step); s < n; ++s) {
            next.at(filled++) = s;
        }
        for (const std::size_t s : suffixes) {
            if (s >= step) {
                next.at(filled++) = s - step;
            }
        }
        sort_by_rank(ranks + 1);
    }
}

auto common_prefixes(std::string_view text, std::span<const std::size_t> suffixes)
    -> Result<std::vector<std::size_t>> {
    const std::size_t n = text.size();
    constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
    const auto refuse = [] { return make_error<std::vector<std::size_t>>(MathError::domain_error); };
    if (suffixes.size() != n) {
        return refuse();
    }
    std::vector<std::size_t> place(n + 1, kNone);
    for (std::size_t i = 0; i < n; ++i) {
        if (suffixes[i] >= n || place[suffixes[i]] != kNone) {
            return refuse();
        }
        place[suffixes[i]] = i + 1;
    }
    place[n] = 0;  // the empty suffix comes first
    for (const auto& [a, b] : suffixes | std::views::pairwise) {
        // a < b by the first byte, or by the rest of the suffixes.
        const unsigned char x = byte(text[a]);
        const unsigned char y = byte(text[b]);
        if (x > y || (x == y && place.at(a + 1) > place.at(b + 1))) {
            return refuse();
        }
    }
    std::vector<std::size_t> common(n);
    std::size_t length = 0;
    for (std::size_t s = 0; s < n; ++s) {
        const std::size_t i = place[s] - 1;
        if (i == 0) {
            length = 0;
            continue;
        }
        const std::size_t before = suffixes.subspan(i - 1).front();
        while (std::max(s, before) + length < n && text.at(s + length) == text.at(before + length)) {
            ++length;
        }
        common[i] = length;
        length -= std::min<std::size_t>(length, 1);  // dropping a byte loses one of the prefix
    }
    return common;
}

auto suffix_array_search(std::string_view text, std::span<const std::size_t> suffixes,
                         std::string_view pattern) -> Result<Positions> {
    if (suffixes.size() != text.size() ||
        std::ranges::any_of(suffixes, [&](std::size_t s) { return s >= text.size(); })) {
        return make_error<Positions>(MathError::domain_error);
    }
    if (pattern.empty()) {
        return every_position(text);
    }
    const auto places = std::ranges::equal_range(
        suffixes, pattern, {}, [&](std::size_t s) { return text.substr(s, pattern.size()); });
    Positions found(places.begin(), places.end());
    std::ranges::sort(found);
    return found;
}

auto longest_repeated(std::string_view text) -> std::string {
    const auto suffixes = suffix_array(text);
    const auto common = common_prefixes(text, suffixes).value_or(std::vector<std::size_t>{});
    const auto best = std::ranges::max_element(common);
    if (best == common.end()) {
        return {};
    }
    return std::string{text.substr(suffixes.at(static_cast<std::size_t>(best - common.begin())), *best)};
}

auto burrows_wheeler(std::string_view text) -> Transformed {
    const std::size_t n = text.size();
    Transformed out;
    // The suffixes of the doubled text that start in its first half are in the order of the rotations.
    const std::string twice = std::string{text}.append(text);
    for (const std::size_t s : suffix_array(twice)) {
        if (s < n) {
            out.row = s == 0 ? out.last.size() : out.row;
            out.last.push_back(twice.at(s + n - 1));
        }
    }
    return out;
}

auto inverse_burrows_wheeler(const Transformed& transformed) -> Result<std::string> {
    const auto& [last, row] = transformed;
    const std::size_t n = last.size();
    if (row >= std::max<std::size_t>(n, 1)) {
        return make_error<std::string>(MathError::domain_error);
    }
    // The k-th occurrence of a byte in the first column is its k-th in the last one. Going from a
    // row to the place of its first byte in the last column moves one byte ahead in the text.
    std::vector<std::size_t> ahead(n);
    std::iota(ahead.begin(), ahead.end(), std::size_t{0});
    std::ranges::stable_sort(ahead, {}, [&](std::size_t i) { return byte(last.at(i)); });
    std::string text;
    for (std::size_t at = row; text.size() < n;) {
        at = ahead[at];
        text.push_back(last[at]);
    }
    return burrows_wheeler(text) == transformed ? Result<std::string>{std::move(text)}
                                                : make_error<std::string>(MathError::domain_error);
}

// ---- Suffix automaton ------------------------------------------------------------------------

SuffixAutomaton::SuffixAutomaton(std::string_view text) : states_(1) {
    std::size_t last = 0;
    for (const char c : text) {
        extend(last, byte(c));
    }
    // Every end position of a state is one of its link as well: add them up from the longest on.
    std::vector<std::size_t> order(states_.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::ranges::sort(order, std::greater{}, [&](std::size_t s) { return states_.at(s).length; });
    for (const std::size_t s : order) {
        if (s != 0) {
            states_.at(states_[s].link).count += states_[s].count;
        }
    }
    states_.front().count = text.size() + 1;
}

auto SuffixAutomaton::extend(std::size_t& last, unsigned char b) -> void {
    const std::size_t fresh = states_.size();
    states_.push_back({.next = {}, .link = 0, .length = states_[last].length + 1, .count = 1});
    // Walk the suffixes of the old text that cannot be followed by the byte yet.
    std::size_t at = last;
    last = fresh;
    while (states_[at].next.try_emplace(b, fresh).second) {
        if (at == 0) {
            return;
        }
        at = states_[at].link;
    }
    const std::size_t target = states_[at].next.at(b);
    if (states_[target].length == states_[at].length + 1) {
        states_[fresh].link = target;
        return;
    }
    // The target also stands for longer words that do not end here: split the shorter ones off.
    const std::size_t clone = states_.size();
    State copy = states_[target];
    copy.length = states_[at].length + 1;
    copy.count = 0;
    states_.push_back(std::move(copy));
    states_[target].link = clone;
    states_[fresh].link = clone;
    while (true) {
        std::size_t& to = states_[at].next.at(b);
        if (to != target) {
            return;
        }
        to = clone;
        if (at == 0) {
            return;
        }
        at = states_[at].link;
    }
}

auto SuffixAutomaton::walk(std::string_view word) const -> std::optional<std::size_t> {
    std::size_t at = 0;
    for (const char c : word) {
        const auto to = states_[at].next.find(byte(c));
        if (to == states_[at].next.end()) {
            return std::nullopt;
        }
        at = to->second;
    }
    return at;
}

auto SuffixAutomaton::contains(std::string_view word) const -> bool { return walk(word).has_value(); }

auto SuffixAutomaton::occurrences(std::string_view word) const -> std::size_t {
    return walk(word).transform([&](std::size_t s) { return states_[s].count; }).value_or(0);
}

auto SuffixAutomaton::distinct_substrings() const -> std::uint64_t {
    // A state stands for the suffixes of its longest word that are longer than its link's.
    std::uint64_t sum = 0;
    for (const State& s : states_ | std::views::drop(1)) {
        sum += s.length - states_[s.link].length;
    }
    return sum;
}

auto SuffixAutomaton::longest_common(std::string_view other) const -> std::string {
    std::size_t at = 0;
    std::size_t length = 0;
    std::size_t best = 0;
    std::size_t best_end = 0;
    for (std::size_t i = 0; i < other.size(); ++i) {
        const unsigned char b = byte(other[i]);
        while (at != 0 && !states_[at].next.contains(b)) {
            at = states_[at].link;
            length = states_[at].length;
        }
        if (const auto to = states_[at].next.find(b); to != states_[at].next.end()) {
            at = to->second;
            ++length;
        }
        if (length > best) {
            best = length;
            best_end = i + 1;
        }
    }
    return std::string{other.substr(best_end - best, best)};
}

// ---- Palindromes and Lyndon words ------------------------------------------------------------

auto palindromes(std::string_view text) -> PalindromeCounts {
    const std::size_t n = text.size();
    PalindromeCounts out{.odd = std::vector<std::size_t>(n), .even = std::vector<std::size_t>(n)};
    // gap 1: centres on bytes; gap 0: centres before them. [low, high) is the palindrome that ends
    // farthest to the right; inside it, a centre starts with the count of its mirror image.
    const auto scan = [&](std::vector<std::size_t>& counts, std::size_t gap) {
        std::size_t low = 0;
        std::size_t high = 0;
        for (std::size_t i = 0; i < n; ++i) {
            std::size_t k = i < high ? std::min(counts.at(low + high - gap - i), high - i) : gap;
            while (i + k < n && i + gap > k && text.at(i + k) == text.at(i + gap - k - 1)) {
                ++k;
            }
            counts[i] = k;
            if (i + k > high) {
                low = i + gap - k;
                high = i + k;
            }
        }
    };
    scan(out.odd, 1);
    scan(out.even, 0);
    return out;
}

auto longest_palindrome(std::string_view text) -> std::string {
    const auto [odd, even] = palindromes(text);
    std::size_t start = 0;
    std::size_t length = 0;
    const auto offer = [&](std::size_t from, std::size_t size) {
        if (size > length || (size == length && from < start)) {
            start = from;
            length = size;
        }
    };
    for (std::size_t i = 0; i < text.size(); ++i) {
        offer(i + 1 - odd[i], 2 * odd[i] - 1);
        offer(i - even[i], 2 * even[i]);
    }
    return std::string{text.substr(start, length)};
}

auto lyndon_factors(std::string_view text) -> std::vector<std::string> {
    std::vector<std::string> factors;
    for (std::size_t start = 0; start < text.size();) {
        // text[start, j) is a power of a Lyndon word of length j - k, and perhaps a prefix of it.
        std::size_t k = start;
        std::size_t j = start + 1;
        for (; j < text.size() && byte(text[k]) <= byte(text[j]); ++j) {
            k = byte(text[k]) < byte(text[j]) ? start : k + 1;
        }
        for (; start <= k; start += j - k) {
            factors.emplace_back(text.substr(start, j - k));
        }
    }
    return factors;
}

auto least_rotation(std::string_view text) -> std::size_t {
    const std::size_t n = text.size();
    std::size_t i = 0;
    std::size_t j = 1;
    std::size_t k = 0;  // the rotations from i and j agree on k bytes
    while (i < n && j < n && k < n) {
        const unsigned char a = byte(text.at((i + k) % n));
        const unsigned char b = byte(text.at((j + k) % n));
        if (a == b) {
            ++k;
            continue;
        }
        // None of the k + 1 starts from the greater one on can be least.
        (a > b ? i : j) += k + 1;
        j += i == j ? 1 : 0;
        k = 0;
    }
    return n == 0 ? 0 : std::min(i, j);
}

// ---- Approximate matching --------------------------------------------------------------------

namespace {

// The lengths of the longest common subsequences of a with every prefix of b.
auto subsequence_row(const auto& a, const auto& b) -> std::vector<std::size_t> {
    std::vector<std::size_t> row(static_cast<std::size_t>(std::ranges::distance(b)) + 1);
    for (const char x : a) {
        std::size_t diagonal = 0;
        std::size_t left = 0;
        for (auto&& [y, cell] : std::views::zip(b, row | std::views::drop(1))) {
            const std::size_t above = std::exchange(cell, x == y ? diagonal + 1 : std::max(cell, left));
            diagonal = above;
            left = cell;
        }
    }
    return row;
}

auto subsequence(std::string_view a, std::string_view b, std::string& out) -> void {
    if (a.empty() || b.empty()) {
        return;
    }
    if (a.size() == 1) {
        if (b.contains(a.front())) {
            out.push_back(a.front());
        }
        return;
    }
    // Where to cut b so that the halves of a do best together.
    const auto front = a.substr(0, a.size() / 2);
    const auto back = a.substr(a.size() / 2);
    const auto before = subsequence_row(front, b);
    const auto after = subsequence_row(back | std::views::reverse, b | std::views::reverse);
    std::size_t cut = 0;
    std::size_t best = 0;
    for (std::size_t i = 0; i <= b.size(); ++i) {
        if (const std::size_t total = before[i] + after.at(b.size() - i); total > best) {
            best = total;
            cut = i;
        }
    }
    if (best > 0) {
        subsequence(front, b.substr(0, cut), out);
        subsequence(back, b.substr(cut), out);
    }
}

}  // namespace

auto common_subsequence(std::string_view a, std::string_view b) -> std::string {
    std::string out;
    subsequence(a, b, out);
    return out;
}

auto approximate_search(std::string_view text, std::string_view pattern, std::size_t most)
    -> std::vector<ApproximateMatch> {
    std::vector<ApproximateMatch> found;
    const std::size_t m = pattern.size();
    const auto report = [&](std::size_t end, std::size_t distance) {
        if (distance <= most) {
            found.push_back({.end = end, .distance = distance});
        }
    };
    report(0, m);
    if (m == 0) {
        for (std::size_t end = 1; end <= text.size(); ++end) {
            report(end, 0);
        }
        return found;
    }
    if (m <= 64) {
        // The column of distances as its vertical differences: +1 where `up` has a bit, -1 where
        // `down` has one.
        std::array<std::uint64_t, 256> places{};
        for (std::size_t i = 0; i < m; ++i) {
            places.at(byte(pattern[i])) |= std::uint64_t{1} << i;
        }
        const std::uint64_t bottom = std::uint64_t{1} << (m - 1);
        std::uint64_t up = ~std::uint64_t{0};
        std::uint64_t down = 0;
        std::size_t distance = m;
        for (std::size_t i = 0; i < text.size(); ++i) {
            const std::uint64_t equal = places.at(byte(text[i]));
            const std::uint64_t diagonal = (((equal & up) + up) ^ up) | equal | down;  // zeros
            std::uint64_t right_up = down | ~(diagonal | up);
            std::uint64_t right_down = up & diagonal;
            distance += (right_up & bottom) != 0 ? 1 : 0;
            distance -= (right_down & bottom) != 0 ? 1 : 0;
            right_up <<= 1;  // the top row is zero: a match may start anywhere
            right_down <<= 1;
            up = right_down | ~(diagonal | right_up);
            down = right_up & diagonal;
            report(i + 1, distance);
        }
        return found;
    }
    std::vector<std::size_t> column(m + 1);  // of the prefixes of the pattern
    std::iota(column.begin(), column.end(), std::size_t{0});
    for (std::size_t i = 0; i < text.size(); ++i) {
        std::size_t diagonal = 0;
        std::size_t above = 0;
        for (auto&& [p, cell] : std::views::zip(pattern, column | std::views::drop(1))) {
            const std::size_t left = std::exchange(
                cell, std::min({cell + 1, above + 1, diagonal + (p == text[i] ? 0 : 1)}));
            diagonal = left;
            above = cell;
        }
        report(i + 1, column.back());
    }
    return found;
}

auto mismatch_search(std::string_view text, std::string_view pattern, std::size_t most) -> Positions {
    Positions found;
    for (std::size_t at = 0; at + pattern.size() <= text.size(); ++at) {
        std::size_t wrong = 0;
        for (const auto& [x, y] : std::views::zip(text.substr(at, pattern.size()), pattern)) {
            wrong += x == y ? 0 : 1;
            if (wrong > most) {
                break;
            }
        }
        if (wrong <= most) {
            found.push_back(at);
        }
    }
    return found;
}

}  // namespace nimblecas::strings
