// Fuzz tests for nimblecas.string_search (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Texts over two or three letters, where repetitions are frequent, and over all bytes. Every method
// is compared with the definition applied to all windows, substrings or rotations.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.search;
import nimblecas.string_search;

using namespace nimblecas;
using namespace nimblecas::strings;

namespace {

using i64 = std::int64_t;
using Texts = std::vector<std::string>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto windows(std::string_view text, std::string_view pattern) -> Positions {
    Positions found;
    for (std::size_t i = 0; i + pattern.size() <= text.size(); ++i) {
        if (text.substr(i, pattern.size()) == pattern) {
            found.push_back(i);
        }
    }
    return found;
}
// The pattern, or a piece of the text in its place so that there is something to find.
auto choose(const std::string& text, const std::string& pattern, i64 cut) -> std::string {
    return cut % 2 == 0 ? pattern
                        : text.substr(static_cast<std::size_t>(cut) % (text.size() + 1), pattern.size() + 1);
}
auto finds(auto search) {
    return [=](const std::string& text, const std::string& raw, i64 cut) -> fuzz::Verdict {
        const std::string pattern = choose(text, raw, cut);
        return holds(search(text, pattern, cut) == windows(text, pattern), "not the occurrences");
    };
}

auto borders(const std::string& text) -> fuzz::Verdict {
    const auto border = border_lengths(text);
    const auto z = z_function(text);
    for (std::size_t i = 0; i < text.size(); ++i) {
        const auto prefix = std::string_view{text}.substr(0, i + 1);
        std::size_t longest = 0;
        for (std::size_t k = 1; k < prefix.size(); ++k) {
            longest = prefix.starts_with(prefix.substr(prefix.size() - k)) ? k : longest;
        }
        const auto [a, b] = std::ranges::mismatch(text, std::string_view{text}.substr(i));
        if (border.at(i) != longest || z.at(i) != static_cast<std::size_t>(a - text.begin())) {
            return "borders or Z";
        }
    }
    const std::size_t p = smallest_period(text);
    std::size_t want = text.empty() ? 0 : 1;
    while (want < text.size() && !std::ranges::equal(std::string_view{text}.substr(want), std::string_view{text}.substr(0, text.size() - want))) {
        ++want;
    }
    return holds(border.size() == text.size() && p == want, "period");
}
auto many(const std::string& text, const Texts& patterns) -> fuzz::Verdict {
    const PatternSet set(patterns);
    std::vector<PatternMatch> want;
    std::set<std::string> prefixes{""};
    for (std::size_t p = 0; p < patterns.size(); ++p) {
        for (const std::size_t at : windows(text, patterns[p])) {
            want.push_back({.position = at, .pattern = p});
        }
        for (std::size_t n = 1; n <= patterns[p].size(); ++n) {
            prefixes.insert(patterns[p].substr(0, n));
        }
    }
    std::ranges::sort(want);
    return holds(set.find_all(text) == want && set.state_count() == prefixes.size(), "not the occurrences");
}

auto suffixes(const std::string& text) -> fuzz::Verdict {
    const std::string_view view = text;
    Positions want(text.size());
    std::iota(want.begin(), want.end(), std::size_t{0});
    std::ranges::sort(want, {}, [&](std::size_t s) { return view.substr(s); });
    if (suffix_array(text) != want) {
        return "suffix array";
    }
    const auto common = common_prefixes(text, want);
    if (!common) {
        return "refused the suffix array";
    }
    std::size_t longest = 0;
    for (std::size_t i = 0; i < want.size(); ++i) {
        std::size_t length = 0;
        if (i > 0) {
            const auto a = view.substr(want.at(i - 1));
            length = static_cast<std::size_t>(std::ranges::mismatch(a, view.substr(want[i])).in1 - a.begin());
        }
        longest = std::max(longest, length);
        if (common->at(i) != length) {
            return "common prefix";
        }
    }
    const std::string repeated = longest_repeated(text);
    return holds(repeated.size() == longest && (longest == 0 || windows(text, repeated).size() > 1), "repeated substring");
}
auto wrong_suffix_arrays(const std::string& text, const std::vector<i64>& swaps) -> fuzz::Verdict {
    const auto right = suffix_array(text);
    auto other = right;
    for (const i64 s : swaps) {
        if (!other.empty()) {
            std::swap(other.at(static_cast<std::size_t>(s / 40) % other.size()), other.at(static_cast<std::size_t>(s % 40) % other.size()));
        }
    }
    other.resize(other.size() + (swaps.size() > 3 ? 1 : 0));
    return holds(common_prefixes(text, other).has_value() == (other == right), "a wrong array is accepted");
}
auto array_search(const std::string& text, const std::string& pattern, i64 cut) -> fuzz::Verdict {
    const std::string p = choose(text, pattern, cut);
    return holds(suffix_array_search(text, suffix_array(text), p) == windows(text, p) &&
                     !suffix_array_search(text, Positions(text.size() + 1), p), "not the occurrences");
}
auto transform(const std::string& text) -> fuzz::Verdict {
    const auto t = burrows_wheeler(text);
    Texts rotations;
    for (std::size_t i = 0; i < text.size(); ++i) {
        rotations.push_back(text.substr(i) + text.substr(0, i));
    }
    std::ranges::sort(rotations);
    const auto last = rotations | std::views::transform([](const std::string& r) { return r.back(); });
    if (!std::ranges::equal(t.last, last) || (!text.empty() && rotations.at(t.row) != text)) {
        return "not the last column";
    }
    return holds(inverse_burrows_wheeler(t) == text, "not inverted");
}
auto any_transform(const std::string& last, i64 row) -> fuzz::Verdict {
    const Transformed t{.last = last, .row = static_cast<std::size_t>(row)};
    const auto text = inverse_burrows_wheeler(t);
    return holds(!text || burrows_wheeler(*text) == t, "a value that is no transform is accepted");
}
auto automaton(const std::string& text, const std::string& raw, i64 cut) -> fuzz::Verdict {
    const SuffixAutomaton a(text);
    std::set<std::string_view> all;
    const std::string_view view = text;
    for (std::size_t i = 0; i < text.size(); ++i) {
        for (std::size_t n = 1; i + n <= text.size(); ++n) {
            all.insert(view.substr(i, n));
        }
    }
    const std::string word = choose(text, raw, cut);
    const auto found = windows(text, word).size();
    if (a.occurrences(word) != found || a.contains(word) != (found > 0) || a.distinct_substrings() != all.size() ||
        a.state_count() > std::max<std::size_t>(2 * text.size(), 2)) {
        return "occurrences, substrings or states";
    }
    std::string best;
    for (std::size_t i = 0; i < raw.size(); ++i) {
        for (std::size_t n = 1; i + n <= raw.size(); ++n) {
            if (n > best.size() && all.contains(std::string_view{raw}.substr(i, n))) {
                best = raw.substr(i, n);
            }
        }
    }
    return holds(a.longest_common(raw).size() == best.size() && (best.empty() || text.contains(a.longest_common(raw))), "common substring");
}

auto palindromic(const std::string& text) -> fuzz::Verdict {
    const auto counts = palindromes(text);
    const auto is_palindrome = [&](std::size_t from, std::size_t n) {
        const auto piece = std::string_view{text}.substr(from, n);
        return std::ranges::equal(piece, piece | std::views::reverse);
    };
    std::size_t longest = 0;
    std::optional<std::size_t> first;
    for (std::size_t i = 0; i < text.size(); ++i) {
        std::size_t odd = 0;
        std::size_t even = 0;
        while (odd <= i && i + odd < text.size() && is_palindrome(i - odd, 2 * odd + 1)) {
            ++odd;
        }
        while (even < i && i + even < text.size() && is_palindrome(i - even - 1, 2 * even + 2)) {
            ++even;
        }
        if (counts.odd.at(i) != odd || counts.even.at(i) != even) {
            return "counts";
        }
        for (std::size_t n = text.size() - i; n > longest; --n) {
            if (is_palindrome(i, n)) {
                longest = n;
                first = i;
            }
        }
    }
    return holds(longest_palindrome(text) == text.substr(first.value_or(0), longest), "longest");
}
auto lyndon(const std::string& text) -> fuzz::Verdict {
    const auto factors = lyndon_factors(text);
    std::string joined;
    for (const auto& f : factors) {
        joined += f;
        for (std::size_t i = 1; i < f.size(); ++i) {
            if (f.substr(i) <= f) {
                return "not a Lyndon word";
            }
        }
    }
    return holds(joined == text && !std::ranges::contains(factors, "") && std::ranges::is_sorted(factors, std::greater{}), "not the factorization");
}
auto rotation(const std::string& text) -> fuzz::Verdict {
    const auto turn = [&](std::size_t i) { return text.substr(i) + text.substr(0, i); };
    std::size_t best = 0;
    for (std::size_t i = 1; i < text.size(); ++i) {
        best = turn(i) < turn(best) ? i : best;
    }
    return holds(least_rotation(text) == best, "not the first least rotation");
}

auto subsequence(const std::string& a, const std::string& b) -> fuzz::Verdict {
    const std::string s = common_subsequence(a, b);
    const auto within = [&](const std::string& text) {
        std::size_t matched = 0;
        for (const char c : text) {
            matched += matched < s.size() && s[matched] == c ? 1 : 0;
        }
        return matched == s.size();
    };
    const auto numbers = [](const std::string& text) {
        return text | std::views::transform([](char c) { return static_cast<i64>(c); }) | std::ranges::to<std::vector<i64>>();
    };
    return holds(within(a) && within(b) && longest_common_subsequence(numbers(a), numbers(b)) == std::ssize(s),
                 "not a longest common subsequence");
}
auto approximate(const std::string& text, const std::string& pattern, i64 most) -> fuzz::Verdict {
    std::vector<ApproximateMatch> want;
    for (std::size_t end = 0; end <= text.size(); ++end) {
        i64 best = std::numeric_limits<i64>::max();
        for (std::size_t from = 0; from <= end; ++from) {
            const auto edit_distance_result = edit_distance(std::string_view{text}.substr(from, end - from), pattern);
            if (!edit_distance_result) { return "edit_distance gives an error"; }
            best = std::min(best, *edit_distance_result);
        }
        if (best <= most) {
            want.push_back({.end = end, .distance = static_cast<std::size_t>(best)});
        }
    }
    return holds(approximate_search(text, pattern, static_cast<std::size_t>(most)) == want, "not the matches");
}
// The two methods meet at 64 bytes: a longer pattern with a tail that cannot match costs its length.
auto long_patterns(const std::string& text, i64 length) -> fuzz::Verdict {
    std::string pattern;
    while (std::ssize(pattern) < length) {
        pattern += text + "b";
    }
    pattern.resize(static_cast<std::size_t>(length));
    const std::string longer = pattern + std::string(70, '\x01');
    const auto shorter = approximate_search(text, pattern, 500);
    const auto other = approximate_search(text, longer, 500);
    // Deleting the tail costs 70; a cheaper way replaces nothing here, since no byte of it matches.
    return holds(std::ranges::equal(shorter, other, [&](const auto& x, const auto& y) {
                     return x.end == y.end && y.distance <= x.distance + 70 && y.distance >= 70;
                 }) && other.back().distance == [&] {
                     std::size_t best = longer.size();
                     for (std::size_t from = 0; from <= text.size(); ++from) {
                         best = std::min(best, static_cast<std::size_t>(edit_distance(std::string_view{text}.substr(from), longer).value_or(std::numeric_limits<std::int64_t>::min())));
                     }
                     return best;
                 }(), "the two methods disagree");
}
auto mismatches(const std::string& text, const std::string& pattern, i64 most) -> fuzz::Verdict {
    Positions want;
    for (std::size_t i = 0; i + pattern.size() <= text.size(); ++i) {
        if (std::inner_product(pattern.begin(), pattern.end(), text.begin() + static_cast<std::ptrdiff_t>(i), i64{0},
                               std::plus{}, [](char x, char y) { return x == y ? 0 : 1; }) <= most) {
            want.push_back(i);
        }
    }
    return holds(mismatch_search(text, pattern, static_cast<std::size_t>(most)) == want, "not the windows");
}

// Arrays that belong to no text, and patterns of any length.
auto any_size(const std::string& text, const std::string& pattern, const std::vector<std::uint64_t>& raw, i64 length) -> fuzz::Verdict {
    Positions wild;
    for (const std::uint64_t x : raw) {
        wild.push_back(static_cast<std::size_t>(x % 2 == 0 ? x : x % 7));
    }
    static_cast<void>(common_prefixes(text, wild));
    static_cast<void>(suffix_array_search(text, wild, pattern));
    wild.resize(text.size());
    static_cast<void>(common_prefixes(text, wild));
    const auto found = suffix_array_search(text, wild, pattern);
    if (found.has_value() != std::ranges::all_of(wild, [&](std::size_t s) { return s < text.size(); })) {
        return "suffix_array_search";
    }
    const std::string p = pattern + std::string(static_cast<std::size_t>(length % 130), 'a');
    return holds(shift_and(text, p).has_value() == (p.size() <= 64) && (p.size() > 64 || shift_and(text, p) == knuth_morris_pratt(text, p)), "shift_and");
}

auto text_of(std::vector<char> letters, std::size_t most) -> fuzz::Domain<std::string> {
    const auto chars = fuzz::vectors_of(fuzz::one_of(std::move(letters)), 0, most);
    return {.draw = [=](fuzz::Source& s) {
                const auto c = chars.draw(s);
                return std::string(c.begin(), c.end());
            },
            .simpler = [](const std::string& s) {
                return s.empty() ? Texts{} : Texts{s.substr(1), s.substr(0, s.size() - 1)};
            }};
}

}  // namespace

auto main() -> int {
    const auto text = fuzz::mixed(text_of({'a', 'b'}, 40), text_of({'a', 'b', '\0', '\xff', '\x80'}, 40), 0.4);
    const auto pattern = fuzz::mixed(text_of({'a', 'b'}, 6), text_of({'a', 'b', '\0', '\xff', '\x80'}, 6), 0.4);
    const auto brief = text_of({'a', 'b', '\xff'}, 12);
    const auto cut = fuzz::integers(0, 1000);
    const auto most = fuzz::mixed(fuzz::integers(0, 6), fuzz::integers(0, std::numeric_limits<i64>::max()), 0.2);
    return fuzz::Suite("fuzz: nimblecas.string_search", 1500)
        .function("knuth_morris_pratt", finds([](const auto& t, const auto& p, i64) { return knuth_morris_pratt(t, p); }), text, pattern, cut)
        .function("z_search", finds([](const auto& t, const auto& p, i64) { return z_search(t, p); }), text, pattern, cut)
        .function("boyer_moore", finds([](const auto& t, const auto& p, i64) { return boyer_moore(t, p); }), text, pattern, cut)
        .function("horspool", finds([](const auto& t, const auto& p, i64) { return horspool(t, p); }), text, pattern, cut)
        .function("rabin_karp", finds([](const auto& t, const auto& p, i64 s) { return rabin_karp(t, p, static_cast<std::uint64_t>(s) * 0x123456789ABCDEFU); }), text, pattern, cut)
        .function("shift_and", finds([](const auto& t, const auto& p, i64) { return shift_and(t, p).value_or(Positions{std::numeric_limits<std::size_t>::max()}); }), text, pattern, cut)
        .function("border_lengths", borders, text)
        .function("z_function", borders, text)
        .function("smallest_period", borders, text)
        .law("PatternSet", many, text, fuzz::vectors_of(pattern, 0, 6))
        .function("suffix_array", suffixes, text)
        .function("common_prefixes", wrong_suffix_arrays, text, fuzz::vectors_of(fuzz::integers(0, 1599), 0, 4))
        .function("longest_repeated", suffixes, text)
        .function("suffix_array_search", array_search, text, pattern, cut)
        .function("burrows_wheeler", transform, text)
        .function("inverse_burrows_wheeler", any_transform, pattern, most)
        .law("SuffixAutomaton", automaton, text, brief, cut)
        .function("palindromes", palindromic, text)
        .function("longest_palindrome", palindromic, text)
        .function("lyndon_factors", lyndon, text)
        .function("least_rotation", rotation, text)
        .function("common_subsequence", subsequence, text, text)
        .function("approximate_search", approximate, brief, brief, most)
        .law("long_patterns", long_patterns, brief, fuzz::integers(0, 64))
        .function("mismatch_search", mismatches, text, pattern, most)
        .law("any_size", any_size, text, pattern, fuzz::vectors_of(fuzz::Arbitrary<std::uint64_t>::make(), 0, 5), most)
        .run();
}
