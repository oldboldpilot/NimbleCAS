// Fuzz tests for nimblecas.combinatorial_generation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// For each kind: every object belongs to it, none comes twice, their number is the one of the
// counting formula, and the step from each to the next is of the promised form. Together these say
// that the list is complete.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigcombinatorics;
import nimblecas.fuzz;
import nimblecas.combinatorial_generation;

using namespace nimblecas;
using namespace nimblecas::generation;

namespace {

using i64 = std::int64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto to_size(i64 n) -> std::size_t { return static_cast<std::size_t>(n); }
auto sizes(const std::vector<i64>& v) -> Tuple { return v | std::views::transform(to_size) | std::ranges::to<Tuple>(); }
auto count_is(std::size_t seen, const Result<BigInt>& want) -> bool { return want && *want == BigInt::from_u64(seen); }
auto sum_of(const Tuple& t) -> std::size_t { return std::ranges::fold_left(t, std::size_t{0}, std::plus{}); }

// The objects of a sequence, all of which must satisfy `member`, and each two neighbours `step`.
template <class Sequence>
auto collect(const Sequence& sequence, auto member, auto step) {
    if constexpr (requires { sequence.has_value(); }) {
        using Collected = decltype(collect(*sequence, member, step));
        return sequence.transform([&](const auto& objects) { return collect(objects, member, step); }).value_or(Collected{});
    } else {
        using Objects = std::vector<std::ranges::range_value_t<Sequence>>;
        Objects all;
        for (const auto& object : sequence) {
            if (!member(object) || (!all.empty() && !step(all.back(), object))) {
                return std::optional<Objects>{};
            }
            all.push_back(object);
        }
        return std::optional{std::move(all)};
    }
}
auto distinct(auto all) -> bool {
    std::ranges::sort(all);
    return std::ranges::adjacent_find(all) == all.end();
}
const auto kAny = [](const auto&...) { return true; };
const auto kAscending = [](const auto& a, const auto& b) { return a < b; };
auto differences(const Tuple& a, const Tuple& b) -> Tuple {
    Tuple at;
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (a[i] != b.at(i)) {
            at.push_back(i);
        }
    }
    return at;
}

// ---- Tuples ------------------------------------------------------------------------------------

auto all_tuples(const std::vector<i64>& raw) -> fuzz::Verdict {
    const Tuple radices = sizes(raw);
    const std::size_t want = std::ranges::fold_left(radices, std::size_t{1}, std::multiplies{});
    const auto member = [&](const Tuple& t) {
        return t.size() == radices.size() && std::ranges::all_of(std::views::zip(t, radices), [](const auto& p) { return std::get<0>(p) < std::get<1>(p); });
    };
    const auto sorted = collect(tuples(radices), member, kAscending);
    const auto gray = collect(gray_tuples(radices), member, [](const Tuple& a, const Tuple& b) {
        const auto at = differences(a, b);
        return at.size() == 1 && (a.at(at.front()) + 1 == b.at(at.front()) || b.at(at.front()) + 1 == a.at(at.front()));
    });
    return holds(sorted && sorted->size() == want && gray && gray->size() == want && distinct(*gray), "tuples");
}
auto binary_gray(std::uint64_t k) -> fuzz::Verdict {
    return holds(gray_rank(gray_code(k)) == k && gray_code(gray_rank(k)) == k && std::has_single_bit(gray_code(k) ^ gray_code(k + 1)), "Gray code");
}
auto balanced(i64 n) -> fuzz::Verdict {
    const auto flips = balanced_gray_code(to_size(n));
    if (n < 1) {
        return holds(!flips, "accepted no bits");
    }
    std::vector<bool> seen(std::size_t{1} << n);
    Tuple count(to_size(n));
    std::size_t word = 0;
    for (const std::size_t c : *flips) {
        if (seen.at(word)) {
            return "a word comes twice";
        }
        seen.at(word) = true;
        ++count.at(c);
        word ^= std::size_t{1} << c;
    }
    const auto [least, most] = std::ranges::minmax(count);
    return holds(word == 0 && flips->size() == seen.size() && most - least <= 2, "not a balanced cycle");
}
auto de_bruijn(i64 m, i64 n) -> fuzz::Verdict {
    const auto cycle = de_bruijn_sequence(to_size(m), to_size(n));
    if (m == 0 || n == 0) {
        return holds(!cycle, "accepted no digits");
    }
    std::set<Tuple> words;
    Tuple twice = *cycle;
    for (i64 i = 0; i < n; ++i) {
        twice.push_back(cycle->at(to_size(i) % cycle->size()));
    }
    for (std::size_t i = 0; i < cycle->size(); ++i) {
        words.insert(std::span(twice).subspan(i, to_size(n)) | std::ranges::to<Tuple>());
    }
    const auto want = tuples(Tuple(to_size(n), to_size(m)));
    return holds(words.size() == cycle->size() && std::ranges::equal(words, want), "not every word once");
}

// ---- Permutations ------------------------------------------------------------------------------

auto permuted(i64 raw) -> fuzz::Verdict {
    const std::size_t n = to_size(raw);
    const auto member = [&](const Tuple& p) { return std::ranges::is_permutation(p, std::views::iota(std::size_t{0}, n)); };
    const auto sorted = collect(permutations_of(n), member, kAscending);
    const auto plain = collect(plain_changes(n), member, [](const Tuple& a, const Tuple& b) {
        const auto at = differences(a, b);
        return at.size() == 2 && at.front() + 1 == at.back();
    });
    const auto heap = collect(heap_permutations(n), member, [](const Tuple& a, const Tuple& b) { return differences(a, b).size() == 2; });
    if (!sorted || !plain || !heap || !distinct(*plain) || !distinct(*heap)) {
        return "a step, a member or a repetition";
    }
    const auto closing = differences(plain->front(), plain->back());
    return holds(count_is(sorted->size(), factorial(raw)) && plain->size() == sorted->size() && heap->size() == sorted->size() &&
                     (n < 2 || (closing.size() == 2 && closing.front() + 1 == closing.back())), "number, or the last step");
}
auto arranged(const std::vector<i64>& raw) -> fuzz::Verdict {
    const Tuple items = sizes(raw);
    std::size_t rank = 0;
    for (const Tuple& p : multiset_permutations(items)) {
        const auto big = BigInt::from_u64(rank++);
        if (permutation_rank(p) != big || permutation_unrank(items, big) != p) {
            return "rank";
        }
    }
    std::map<std::size_t, i64> counts;
    for (const std::size_t x : items) {
        ++counts[x];
    }
    const auto k = counts | std::views::values | std::ranges::to<std::vector<i64>>();
    return holds(count_is(rank, multinomial(k)) && !permutation_unrank(items, BigInt::from_u64(rank)), "number");
}
// Ranks far beyond a machine word.
auto long_ranks(const std::vector<i64>& raw, std::uint64_t seed) -> fuzz::Verdict {
    const Tuple items = sizes(raw);
    const auto text = std::string(items.size(), '(') + std::string(items.size(), ')');
    std::mt19937_64 engine(seed);
    const auto draw = [&](const BigInt& below_this) {
        BigInt x;
        for (int i = 0; i < 8; ++i) {
            x = x.multiply(BigInt::from_u64(1ULL << 63)).add(BigInt::from_u64(engine() >> 1));
        }
        return x.mod(below_this).value_or(BigInt::from_i64(-987654321));
    };
    const auto n = std::ssize(items);
    const auto permutation_rank_result = permutation_rank([&] { auto last = items; std::ranges::sort(last, std::greater{}); return last; }());
    if (!permutation_rank_result) { return "permutation_rank gives an error"; }
    const auto permutation = draw(permutation_rank_result->add(BigInt::from_i64(1)));
    const auto binomial_result = binomial(2 * n, n);
    if (!binomial_result) { return "binomial gives an error"; }
    const auto combination = draw(*binomial_result);
    const auto catalan_result = catalan(n);
    if (!catalan_result) { return "catalan gives an error"; }
    const auto tree = draw(*catalan_result);
    return holds(permutation_unrank(items, permutation).and_then(permutation_rank) == permutation &&
                     combination_unrank(2 * items.size(), items.size(), combination).and_then([&](const Tuple& c) { return combination_rank(2 * items.size(), c); }) == combination &&
                     parentheses_unrank(items.size(), tree).and_then(parentheses_rank) == tree, "not inverse");
}

// ---- Combinations ------------------------------------------------------------------------------

auto combined(i64 n, i64 k) -> fuzz::Verdict {
    const auto member = [&](const Tuple& c) {
        return std::ssize(c) == k && std::ranges::adjacent_find(c, std::greater_equal{}) == c.end() && (c.empty() || c.back() < to_size(n));
    };
    const auto sorted = collect(combinations_of(to_size(n), to_size(k)), member, kAscending);
    const auto exchange = [](const Tuple& a, const Tuple& b) {
        Tuple both;
        std::ranges::set_intersection(a, b, std::back_inserter(both));
        return both.size() + 1 == a.size();
    };
    const auto door = collect(revolving_door(to_size(n), to_size(k)), member, exchange);
    const auto chase = collect(homogeneous_combinations(to_size(n), to_size(k)), member, [](const Tuple& a, const Tuple& b) {
        const auto at = differences(a, b);
        if (at.size() != 1) {
            return false;
        }
        const auto [low, high] = std::minmax(a.at(at.front()), b.at(at.front()));
        return high - low <= 2;
    });
    if (!sorted || !door || !chase || !distinct(*door) || !distinct(*chase)) {
        return "a step, a member or a repetition";
    }
    for (std::size_t rank = 0; rank < sorted->size(); ++rank) {
        const auto big = BigInt::from_u64(rank);
        if (combination_rank(to_size(n), sorted->at(rank)) != big || combination_unrank(to_size(n), to_size(k), big) != sorted->at(rank)) {
            return "rank";
        }
    }
    return holds(count_is(sorted->size(), binomial(n, k)) && door->size() == sorted->size() && chase->size() == sorted->size() &&
                     (door->size() < 2 || exchange(door->back(), door->front())) &&
                     !combination_unrank(to_size(n), to_size(k), BigInt::from_u64(sorted->size())), "number, or the last step");
}

// ---- Sums and set partitions -------------------------------------------------------------------

auto composed(i64 n, i64 k) -> fuzz::Verdict {
    const auto member = [&](const Tuple& c) { return sum_of(c) == to_size(n) && !std::ranges::contains(c, 0U); };
    const auto all = collect(compositions(to_size(n)), member, kAscending);
    const auto some = collect(compositions_into(to_size(n), to_size(k)), [&](const Tuple& c) { return member(c) && std::ssize(c) == k; }, kAscending);
    if (!all || !some) {
        return "a member or the order";
    }
    return holds(all->size() == (n == 0 ? 1 : std::size_t{1} << (n - 1)) && std::ranges::count(*all, to_size(k), &Tuple::size) == std::ssize(*some), "number");
}
auto partitioned(i64 n, i64 k) -> fuzz::Verdict {
    const auto member = [&](const Tuple& p) { return sum_of(p) == to_size(n) && !std::ranges::contains(p, 0U) && std::ranges::is_sorted(p, std::greater{}); };
    const auto all = collect(partitions(to_size(n)), member, [](const Tuple& a, const Tuple& b) { return b < a; });
    const auto some = collect(partitions_into(to_size(n), to_size(k)), [&](const Tuple& p) { return member(p) && std::ssize(p) == k; },
                              [](const Tuple& a, const Tuple& b) { return std::ranges::lexicographical_compare(a | std::views::reverse, b | std::views::reverse); });
    return holds(all && some && count_is(all->size(), partition_count(n)) && std::ranges::count_if(*all, [&](const Tuple& p) { return std::ssize(p) == k; }) == std::ssize(*some),
                 "partitions");
}
auto set_partitioned(i64 n) -> fuzz::Verdict {
    std::map<std::size_t, std::size_t> by_blocks;
    const auto all = collect(set_partitions(to_size(n)), [&](const Tuple& growth) {
        const auto blocks = blocks_of(growth);
        if (!blocks || std::ssize(growth) != n) {
            return false;
        }
        ++by_blocks[blocks->size()];
        for (std::size_t i = 0; i < growth.size(); ++i) {
            if (!std::ranges::contains(blocks->at(growth[i]), i)) {
                return false;
            }
        }
        return true;
    }, kAscending);
    return holds(all && count_is(all->size(), bell(n)) && std::ranges::all_of(by_blocks, [&](const auto& p) {
                     return count_is(p.second, stirling_second(n, static_cast<i64>(p.first)));
                 }), "set partitions");
}
auto any_growth(const std::vector<i64>& raw) -> fuzz::Verdict {
    const Tuple growth = sizes(raw);
    std::size_t used = 0;
    bool good = true;
    for (const std::size_t b : growth) {
        good = good && b <= used;
        used = std::max(used, b + 1);
    }
    const auto blocks = blocks_of(growth);
    return holds(blocks.has_value() == good && (!good || blocks->size() == used), "blocks");
}

// ---- Trees -------------------------------------------------------------------------------------

auto parenthesized(i64 n) -> fuzz::Verdict {
    const auto all = collect(nested_parentheses(to_size(n)), kAny, kAscending);
    const auto trees = collect(binary_trees(to_size(n)), kAny, kAny);
    if (!all || !count_is(all->size(), catalan(n)) || trees->size() != all->size()) {
        return "number or order";
    }
    for (std::size_t rank = 0; rank < all->size(); ++rank) {
        const auto big = BigInt::from_u64(rank);
        const std::string& text = all->at(rank);
        if (parentheses_rank(text) != big || parentheses_unrank(to_size(n), big) != text) {
            return "rank";
        }
        if (parentheses_of_tree(trees->at(rank)) != text || tree_of_parentheses(text) != trees->at(rank)) {
            return "tree";
        }
    }
    return holds(!parentheses_unrank(to_size(n), BigInt::from_u64(all->size())), "a rank too many");
}
auto any_parentheses(const std::vector<char>& chars) -> fuzz::Verdict {
    const std::string text(chars.begin(), chars.end());
    i64 depth = 0;
    bool good = true;
    for (const char c : text) {
        depth += c == '(' ? 1 : -1;
        good = good && depth >= 0 && c != 'x';
    }
    good = good && depth == 0;
    const auto tree = tree_of_parentheses(text);
    return holds(tree.has_value() == good && parentheses_rank(text).has_value() == good && (!good || parentheses_of_tree(*tree) == text), "balance misjudged");
}
auto any_tree(const std::vector<i64>& left, const std::vector<i64>& right) -> fuzz::Verdict {
    const auto size = fuzz::mixed(fuzz::Arbitrary<std::uint64_t>::make(), fuzz::mapped(fuzz::integers(0, 40), [](i64 v) { return static_cast<std::uint64_t>(v); }), 0.5);
    const auto links = [](const std::vector<i64>& v) {
        return v | std::views::transform([](i64 x) { return x < 0 ? std::nullopt : std::optional{to_size(x)}; }) |
               std::ranges::to<std::vector<std::optional<std::size_t>>>();
    };
    const LinkedTree tree{.left = links(left), .right = links(right)};
    const auto text = parentheses_of_tree(tree);
    return holds(!text || tree_of_parentheses(*text) == tree, "accepted links that are no tree");
}

// The nested levels below each child of the root, with every list of children sorted.
auto canonical(std::span<const std::size_t> levels) -> std::string {
    std::vector<std::string> children;
    for (std::size_t i = 1; i < levels.size();) {
        std::size_t j = i + 1;
        while (j < levels.size() && levels[j] > levels[i]) {
            ++j;
        }
        children.push_back(canonical(levels.subspan(i, j - i)));
        i = j;
    }
    std::ranges::sort(children, std::greater{});
    return "(" + (children | std::views::join | std::ranges::to<std::string>()) + ")";
}
auto rooted(i64 n) -> fuzz::Verdict {
    // n a(n+1) = sum over k of (sum over d | k of d a(d)) a(n+1-k)
    std::vector<i64> a{0, 1};
    for (i64 m = 1; m < n; ++m) {
        i64 sum = 0;
        for (i64 k = 1; k <= m; ++k) {
            i64 s = 0;
            for (i64 d = 1; d <= k; ++d) {
                s += k % d == 0 ? d * a.at(to_size(d)) : 0;
            }
            sum += s * a.at(to_size(m + 1 - k));
        }
        a.push_back(sum / m);
    }
    std::set<std::string> kinds;
    const auto all = collect(rooted_trees(to_size(n)), [&](const Tuple& levels) {
        kinds.insert(canonical(levels));
        const auto parents = parents_of(levels);
        return std::ssize(levels) == n && parents && std::ranges::all_of(std::views::iota(std::size_t{1}, levels.size()), [&](std::size_t i) {
                   return parents->at(i).transform([&](const auto& value) { return value < i && levels.at(*parents->at(i)) + 1 == levels[i]; }).value_or(false);
               });
    }, [](const Tuple& x, const Tuple& y) { return y < x; });
    if (!all || std::ssize(*all) != a.at(to_size(n)) || kinds.size() != all->size()) {
        return "rooted trees";
    }
    // Otter: free trees = rooted trees - pairs of different ones joined by an edge.
    i64 pairs = 0;
    for (i64 k = 1; k < n; ++k) {
        pairs += a.at(to_size(k)) * a.at(to_size(n - k));
    }
    const i64 want = a.at(to_size(n)) - (pairs - (n % 2 == 0 ? a.at(to_size(n / 2)) : 0)) / 2;
    std::set<std::string> free_kinds;
    const auto free_ones = collect(free_trees(to_size(n)), [&](const Tuple& levels) {
        free_kinds.insert(canonical(levels));
        // The root is a centre: two branches reach the greatest depth, or one lower than the other.
        std::vector<std::size_t> heights{0, 0};
        for (std::size_t i = 1; i < levels.size(); ++i) {
            levels[i] == 1 ? heights.push_back(1) : void(heights.back() = std::max(heights.back(), levels[i]));
        }
        std::ranges::sort(heights, std::greater{});
        return std::ssize(levels) == n && parents_of(levels) && heights.front() <= heights.at(1) + 1;
    }, kAny);
    return holds(n == 0 || (free_ones && std::ssize(*free_ones) == want && std::ssize(free_kinds) == want), "free trees");
}
auto any_levels(const std::vector<i64>& raw) -> fuzz::Verdict {
    const Tuple levels = sizes(raw);
    bool good = true;
    for (std::size_t i = 0; i < levels.size(); ++i) {
        good = good && (i == 0 ? levels[i] == 0 : levels[i] > 0 && levels[i] <= levels.at(i - 1) + 1);
    }
    return holds(parents_of(levels).has_value() == good, "levels misjudged");
}

// ---- Words and pairings ------------------------------------------------------------------------

auto worded(i64 m, i64 n) -> fuzz::Verdict {
    const auto rotations = [](const Tuple& w) {
        std::vector<Tuple> all;
        for (std::size_t i = 1; i < w.size(); ++i) {
            Tuple r = w;
            std::ranges::rotate(r, r.begin() + static_cast<std::ptrdiff_t>(i));
            all.push_back(std::move(r));
        }
        return all;
    };
    // From all the words.
    std::vector<Tuple> beads;
    std::vector<Tuple> lyndon;
    for (i64 length = 0; length <= n; ++length) {
        for (const Tuple& w : tuples(Tuple(to_size(length), to_size(m)))) {
            const auto others = rotations(w);
            if (length == n && std::ranges::all_of(others, [&](const Tuple& r) { return w <= r; })) {
                beads.push_back(w);
            }
            if (length > 0 && std::ranges::all_of(others, [&](const Tuple& r) { return w < r; })) {
                lyndon.push_back(w);
            }
        }
    }
    std::ranges::sort(lyndon);
    return zip_results(necklaces(to_size(m), to_size(n)), lyndon_words(to_size(m), to_size(n))).transform(unpacked([&](const auto& first, const auto& second) -> fuzz::Verdict { return holds(std::ranges::equal(first, beads) && std::ranges::equal(second, lyndon), "words"); })).value_or(fuzz::Verdict{"necklaces or lyndon_words gives an error"});
}
auto langford(i64 n) -> fuzz::Verdict {
    const auto all = collect(langford_pairings(to_size(n)), [&](const Tuple& row) {
        for (std::size_t k = 1; k <= to_size(n); ++k) {
            const auto first = std::ranges::find(row, k);
            const auto second = std::find(first == row.end() ? first : std::next(first), row.end(), k);
            if (second == row.end() || second - first != static_cast<std::ptrdiff_t>(k) + 1) {
                return false;
            }
        }
        return std::ssize(row) == 2 * n;
    }, kAscending);
    if (!all) {
        return "not a pairing, or the order";
    }
    std::set<Tuple> mirrored;
    for (const Tuple& row : *all) {
        mirrored.insert(row | std::views::reverse | std::ranges::to<Tuple>());
    }
    return holds(std::ranges::equal(mirrored, *all), "not closed under reversal");
}

// ---- Cursors -------------------------------------------------------------------------------------

// The cursor of a sequence visits what the sequence does, and a copy of it goes its own way.
auto walks(const auto& made) -> bool {
    if (!made) {
        return false;
    }
    return made.transform([&](const auto& sequence) -> bool {
        auto cursor = sequence.first();
        auto behind = cursor;
        std::size_t place = 0;
        for (const auto& object : sequence) {
            if (place > 0 && !cursor->advance()) {
                return false;
            }
            if (cursor->current() != object || (place > 1 && (!behind->advance() || behind->current() == cursor->current()))) {
                return false;
            }
            ++place;
        }
        return !cursor || !cursor->advance();
    }).value_or(false);
}
auto cursors(i64 raw) -> fuzz::Verdict {
    const std::size_t n = to_size(raw);
    return holds(walks(std::optional{tuples(Tuple(n, 2))}) && walks(std::optional{gray_tuples(Tuple(n, 2))}) && walks(std::optional{multiset_permutations(Tuple(n, 1))}) &&
                     walks(plain_changes(n)) && walks(heap_permutations(n)) && walks(combinations_of(2 * n, n)) && walks(homogeneous_combinations(2 * n, n)) &&
                     walks(set_partitions(n)) && walks(binary_trees(n)) && walks(necklaces(2, n)) && walks(rooted_trees(n)) && walks(free_trees(n)) &&
                     walks(lyndon_words(3, n)) && walks(compositions(n)) && walks(partitions(n)) && walks(compositions_into(n + 1, 2)) &&
                     walks(partitions_into(n + 1, 2)) && walks(nested_parentheses(n)) && walks(langford_pairings(n)), "a cursor leaves its sequence");
}

// ---- Arguments of any size -------------------------------------------------------------------------

// Objects of too many entries are refused, and otherwise the first ones can be made.
auto linear_extensions(std::int64_t size, const std::vector<std::int64_t>& raw) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(size);
    std::vector<std::pair<std::size_t, std::size_t>> relations;
    for (const std::int64_t r : raw) {
        relations.emplace_back(static_cast<std::size_t>(r / 7), static_cast<std::size_t>(r % 7));
    }
    const auto orders = topological_orders(n, relations);
    if (std::ranges::any_of(relations, [&](const auto& r) { return std::max(r.first, r.second) >= n; })) {
        return holds(!orders, "accepted an item outside");
    }
    // All permutations that keep the relations, in the same order.
    std::vector<Tuple> want;
    Tuple p = std::views::iota(std::size_t{0}, n) | std::ranges::to<Tuple>();
    do {
        const auto place = [&](std::size_t x) { return std::ranges::find(p, x) - p.begin(); };
        if (std::ranges::all_of(relations, [&](const auto& r) { return place(r.first) < place(r.second); })) {
            want.push_back(p);
        }
    } while (std::ranges::next_permutation(p).found);
    return holds(std::ranges::equal(*orders, want), "not the topological orders");
}
auto any_size(std::uint64_t a, std::uint64_t b) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(a);
    const auto k = static_cast<std::size_t>(b);
    const auto good = [](const auto& made, std::size_t entries, bool any = true) {
        const bool fits = entries <= kMostEntries || !any;
        if (made.has_value() != fits || (made && made->first().has_value() != any)) {
            return false;
        }
        if (made && any) {
            auto at = made->begin();
            for (int i = 0; i < 3 && at != std::default_sentinel; ++i) {
                ++at;
            }
        }
        return true;
    };
    const bool subset = k <= n;
    const bool parts = k <= n && (k > 0 || n == 0);
    if (!good(permutations_of(n), n) || !good(plain_changes(n), n) || !good(heap_permutations(n), n) || !good(compositions(n), n) || !good(partitions(n), n) ||
        !good(set_partitions(n), n) || !good(nested_parentheses(n), n) || !good(binary_trees(n), n) || !good(rooted_trees(n), n, n > 0) || !good(free_trees(n), n, n > 0)) {
        return "one size";
    }
    if (!good(combinations_of(n, k), k, subset) || !good(revolving_door(n, k), n, subset) || !good(homogeneous_combinations(n, k), n, subset) ||
        !good(compositions_into(n, k), k, parts) || !good(partitions_into(n, k), k, parts) || !good(lyndon_words(k, n), n, k > 0 && n > 0) ||
        (k > 1 && n < 64 && !good(necklaces(k, n), n))) {
        return "two sizes";
    }
    // Zero is the rank of the first object.
    const auto chosen = combination_unrank(n, std::min<std::size_t>(k, 20), BigInt{});
    const auto text = parentheses_unrank(n % 100 + (n > kMostEntries ? n / 2 : 0), BigInt{});
    static_cast<void>(balanced_gray_code(n > 12 ? n | 32 : n));
    static_cast<void>(de_bruijn_sequence(k, n > 5 ? n | 32 : n));
    static_cast<void>(combination_rank(n, {k}));
    return holds((!chosen || combination_rank(n, *chosen) == BigInt{}) && (!text || parentheses_rank(*text) == BigInt{}) &&
                     langford_pairings(n | 32).has_value() == (n % 4 == 1 || n % 4 == 2), "ranks");
}

}  // namespace

auto main() -> int {
    const auto n6 = fuzz::integers(0, 6);
    const auto n10 = fuzz::integers(0, 10);
    const auto items = fuzz::vectors_of(fuzz::integers(0, 3), 0, 6);
    const auto size = fuzz::mixed(fuzz::Arbitrary<std::uint64_t>::make(), fuzz::mapped(fuzz::integers(0, 40), [](i64 v) { return static_cast<std::uint64_t>(v); }), 0.5);
    const auto links = fuzz::vectors_of(fuzz::integers(-3, 4), 0, 4);
    const auto parens = fuzz::vectors_of(fuzz::one_of(std::vector<char>{'(', ')', '(', ')', '(', ')', 'x'}), 0, 8);
    return fuzz::Suite("fuzz: nimblecas.combinatorial_generation", 60)
        .function("tuples", all_tuples, fuzz::vectors_of(fuzz::integers(0, 5), 0, 4))
        .function("gray_tuples", all_tuples, fuzz::vectors_of(fuzz::integers(1, 3), 0, 6))
        .function("gray_code", binary_gray, fuzz::Arbitrary<std::uint64_t>::make())
        .function("gray_rank", binary_gray, fuzz::Arbitrary<std::uint64_t>::make())
        .function("balanced_gray_code", balanced, fuzz::integers(0, 13))
        .function("de_bruijn_sequence", de_bruijn, fuzz::integers(0, 4), fuzz::integers(0, 5))
        .function("permutations_of", permuted, n6)
        .function("plain_changes", permuted, n6)
        .function("heap_permutations", permuted, n6)
        .function("multiset_permutations", arranged, items)
        .function("permutation_rank", arranged, items)
        .function("permutation_unrank", long_ranks, fuzz::vectors_of(fuzz::integers(0, 90), 0, 60), fuzz::Arbitrary<std::uint64_t>::make())
        .function("combinations_of", combined, fuzz::integers(0, 9), n10)
        .function("revolving_door", combined, fuzz::integers(0, 9), n10)
        .function("homogeneous_combinations", combined, fuzz::integers(0, 9), n10)
        .function("combination_rank", combined, n6, n6)
        .function("combination_unrank", combined, n6, n6)
        .function("compositions", composed, n10, n6)
        .function("compositions_into", composed, n10, n10)
        .function("partitions", partitioned, fuzz::integers(0, 18), n6)
        .function("partitions_into", partitioned, fuzz::integers(0, 18), fuzz::integers(0, 19))
        .function("set_partitions", set_partitioned, fuzz::integers(0, 7))
        .function("blocks_of", any_growth, items)
        .function("nested_parentheses", parenthesized, fuzz::integers(0, 7))
        .function("binary_trees", parenthesized, fuzz::integers(0, 7))
        .function("parentheses_rank", any_parentheses, parens)
        .function("parentheses_unrank", parenthesized, fuzz::integers(0, 5))
        .function("tree_of_parentheses", any_parentheses, parens)
        .function("parentheses_of_tree", any_tree, links, links)
        .function("rooted_trees", rooted, fuzz::integers(0, 11))
        .function("free_trees", rooted, fuzz::integers(1, 12))
        .function("parents_of", any_levels, items)
        .function("lyndon_words", worded, fuzz::integers(0, 3), fuzz::integers(0, 5))
        .function("necklaces", worded, fuzz::integers(0, 2), fuzz::integers(0, 8))
        .law("cursors", cursors, fuzz::integers(0, 5))
        .function("langford_pairings", langford, fuzz::integers(0, 8))
        .function("topological_orders", linear_extensions, fuzz::integers(0, 6), fuzz::vectors_of(fuzz::mixed(fuzz::one_of(std::vector<std::int64_t>{1, 2, 3, 8, 9, 15, 23, 31}), fuzz::integers(0, 48), 0.3), 0, 5))
        .law("any_size", any_size, size, size)
        .run();
}
