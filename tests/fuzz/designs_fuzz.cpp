// Fuzz tests for nimblecas.designs (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.designs;
import nimblecas.fuzz;
import nimblecas.table_field;

using namespace nimblecas;
using namespace nimblecas::designs;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;
using Set = std::vector<std::uint64_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto size(i64 x) -> std::size_t { return static_cast<std::size_t>(x); }
auto block_of(i64 mask) -> Block {
    Block out;
    for (std::size_t i = 0; i < 63; ++i) {
        if ((mask >> i & 1) != 0) {
            out.push_back(i);
        }
    }
    return out;
}
auto mask_of(const Block& b) -> i64 {
    return std::ranges::fold_left(b, i64{0}, [](i64 m, std::size_t p) { return m | i64{1} << p; });
}

// Blocks as sets of bits.
auto properties(i64 points, const Numbers& masks, i64 t, i64 point) -> fuzz::Verdict {
    Design d{.points = size(points), .blocks = masks | std::views::transform(block_of) | std::ranges::to<std::vector<Block>>()};
    const bool good = std::ranges::all_of(masks, [&](i64 m) { return m < i64{1} << points; });
    const auto lambda = balance(d, size(t));
    if (!good || t > points) {
        return holds(!lambda && (good || (!dual(d) && !complement(d) && !derived(d, 0) && !residual(d, 0))), "accepted");
    }
    std::set<i64> counts;
    for (i64 s = 0; s < i64{1} << points; ++s) {
        if (std::popcount(static_cast<std::uint64_t>(s)) == t) {
            counts.insert(std::ranges::count_if(masks, [&](i64 m) { return (m & s) == s; }));
        }
    }
    if (*lambda != (counts.size() == 1 ? std::optional{static_cast<std::uint64_t>(*counts.begin())} : std::nullopt)) {
        return "balance";
    }
    const std::set<std::size_t> sizes(std::from_range, d.blocks | std::views::transform([](const Block& b) { return b.size(); }));
    if (block_size(d) != (sizes.size() == 1 ? std::optional{*sizes.begin()} : std::nullopt)) {
        return "block size";
    }
    const auto turned = dual(d);
    for (std::size_t i = 0; i < masks.size(); ++i) {
        for (std::size_t p = 0; p < d.points; ++p) {
            if (std::ranges::contains(turned->blocks.at(p), i) != ((masks[i] >> p & 1) != 0)) {
                return "dual";
            }
        }
    }
    if (dual(*turned) != d || complement(*complement(d)) != d) {
        return "twice";
    }
    const auto around = derived(d, size(point));
    const auto without = residual(d, size(point));
    if (point >= points) {
        return holds(!around && !without, "accepted a point");
    }
    std::vector<i64> with_it;
    std::vector<i64> others;
    for (const i64 m : masks) {
        const i64 low = m & ((i64{1} << point) - 1);
        ((m >> point & 1) != 0 ? with_it : others).push_back(low | m >> (point + 1) << point);
    }
    return holds(std::ranges::equal(around->blocks, with_it, {}, mask_of) && std::ranges::equal(without->blocks, others, {}, mask_of) && std::ranges::equal(complement(d)->blocks, masks, {}, [&](const Block& b) { return ((i64{1} << points) - 1) ^ mask_of(b); }), "derived designs");
}
auto power(std::uint64_t q, i64 e) -> std::uint64_t {
    std::uint64_t out = 1;
    for (; e > 0; --e) {
        out *= q;
    }
    return out;
}
auto geometry(i64 n, i64 order, i64 k) -> fuzz::Verdict {
    const auto q = static_cast<std::uint64_t>(order);
    if (n > 3 && q > 3) {
        return fuzz::skip();  // much work for little
    }
    const auto projective = projective_geometry(size(n), q, size(k));
    const auto affine = affine_geometry(size(n), q, size(k));
    if (k > n || q == 6 || q < 2) {
        return holds(projective == std::unexpected(MathError::domain_error) && affine == std::unexpected(MathError::domain_error), "accepted");
    }
    // The largest ones only have to be made.
    const auto small = [](const Design& d) { return d.blocks.size() * d.blocks.front().size() * d.blocks.front().size() < 20000; };
    const auto count = [&](i64 m) { return (power(q, m + 1) - 1) / (q - 1); };
    if (projective) {
        // Any two points are on the same number of flats; for lines on one.
        const auto two = k == 0 || !small(*projective) ? std::optional<std::uint64_t>{1} : balance(*projective, std::min<std::size_t>(projective->points, 2)).value_or(std::uint64_t{1});
        const std::set<Block> distinct(projective->blocks.begin(), projective->blocks.end());
        if (projective->points != count(n) || block_size(*projective) != count(k) || !two || (k == 1 && *two != 1) || distinct.size() != projective->blocks.size() || (k == n - 1 && distinct.size() != count(n))) {
            return "projective";
        }
    }
    if (affine) {
        const auto two = n == 0 || k == 0 || !small(*affine) ? std::optional<std::uint64_t>{1} : balance(*affine, 2).value_or(std::uint64_t{1});
        const std::set<Block> distinct(affine->blocks.begin(), affine->blocks.end());
        if (affine->points != power(q, n) || block_size(*affine) != power(q, k) || !two || (k == 1 && *two != 1) || distinct.size() != affine->blocks.size()) {
            return "affine";
        }
        // Parallel flats are next to each other and cover everything.
        const std::size_t many = affine->points / *block_size(*affine);
        std::set<std::size_t> covered;
        for (std::size_t i = 0; i < affine->blocks.size(); ++i) {
            covered.insert_range(affine->blocks[i]);
            if ((i + 1) % many == 0) {
                if (covered.size() != affine->points) {
                    return "not parallel";
                }
                covered.clear();
            }
        }
    }
    return holds(projective.has_value() || q * power(q, n) * power(q, k) > 1000, "too early an overflow");
}
auto differences(i64 v, const Numbers& raw) -> fuzz::Verdict {
    const Set set = raw | std::views::transform([](i64 x) { return static_cast<std::uint64_t>(x); }) | std::ranges::to<Set>();
    const auto got = difference_count(static_cast<std::uint64_t>(v), set);
    const auto translates = develop(static_cast<std::uint64_t>(v), std::vector<Set>{set, set});
    if (v == 0 || std::ranges::any_of(raw, [&](i64 x) { return x >= v; }) || std::set<i64>(raw.begin(), raw.end()).size() != raw.size()) {
        return holds(!got && !translates, "accepted");
    }
    std::set<std::uint64_t> counts;
    for (i64 d = 1; d < v; ++d) {
        counts.insert(static_cast<std::uint64_t>(std::ranges::count_if(raw, [&](i64 x) { return std::ranges::contains(raw, (x + d) % v); })));
    }
    if (*got != (counts.size() == 1 ? std::optional{*counts.begin()} : v == 1 ? std::optional<std::uint64_t>{0} : std::nullopt)) {
        return "count";
    }
    // The translates of a difference set are a design with its count.
    if (translates->blocks.size() != 2 * size(v) || (v > 1 && balance(*translates, 2)->has_value() != got->has_value())) {
        return "translates";
    }
    return holds(v < 2 || !*got || **balance(*translates, 2) == 2 * **got, "the count of the design");
}
auto search(i64 v, i64 k, i64 lambda) -> fuzz::Verdict {
    const auto got = find_difference_set(static_cast<std::uint64_t>(v), static_cast<std::uint64_t>(k), static_cast<std::uint64_t>(lambda));
    if (k <= 0 || k > v) {
        return holds(!got, "accepted");
    }
    // All sets with 0 (and 1), as bits; the first in the order of lists is wanted.
    std::optional<Set> want;
    for (i64 m = 0; m < i64{1} << v; ++m) {
        if (std::popcount(static_cast<std::uint64_t>(m)) != k || (m & 1) == 0 || (k > 1 && lambda > 0 && (m & 2) == 0)) {
            continue;
        }
        const Set set = block_of(m) | std::views::transform([](std::size_t x) { return static_cast<std::uint64_t>(x); }) | std::ranges::to<Set>();
        if (*difference_count(static_cast<std::uint64_t>(v), set) == std::optional{static_cast<std::uint64_t>(lambda)} && (!want || set < *want)) {
            want = set;
        }
    }
    if (v == 1 || (k == 1 && lambda == 0)) {
        return holds(got.has_value(), "trivial");
    }
    return holds(*got == want && (!want || k == v || k <= 1 || lambda >= k || symmetric_design_possible(static_cast<std::uint64_t>(v), static_cast<std::uint64_t>(k), static_cast<std::uint64_t>(lambda)) == true), "search");
}
auto likely(i64 which) -> fuzz::Verdict {
    // Parameters that fit, most of them with a set.
    constexpr std::array<std::array<i64, 3>, 11> kParameters{{{7, 3, 1}, {13, 4, 1}, {11, 5, 2}, {7, 4, 2}, {15, 7, 3}, {13, 9, 6}, {16, 6, 2}, {11, 6, 3}, {15, 8, 4}, {4, 3, 2}, {3, 2, 1}}};
    const auto [v, k, lambda] = kParameters.at(size(which));
    return search(v, k, lambda);
}
auto known(i64 n, i64 order, i64 p) -> fuzz::Verdict {
    const auto q = static_cast<std::uint64_t>(order);
    const auto singer = singer_difference_set(size(n), q);
    if (n == 0 || q == 6) {
        return holds(!singer, "accepted");
    }
    if (singer) {
        const std::uint64_t v = (power(q, n + 1) - 1) / (q - 1);
        const std::uint64_t k = (power(q, n) - 1) / (q - 1);
        const auto lambda = difference_count(v, *singer);
        if (singer->size() != k || !lambda->has_value() || **lambda * (v - 1) != k * (k - 1) || (**lambda > 0 && **lambda < k && symmetric_design_possible(v, k, **lambda) != true)) {
            return "Singer";
        }
    } else if (power(q, n + 1) <= 65536) {
        return "Singer is missing";
    }
    const auto paley = paley_difference_set(static_cast<std::uint64_t>(p));
    bool prime = p > 1;
    for (i64 d = 2; d < p; ++d) {
        prime = prime && p % d != 0;
    }
    return holds(paley.has_value() == (prime && p % 4 == 3) && (!paley || *difference_count(static_cast<std::uint64_t>(p), *paley) == std::optional{static_cast<std::uint64_t>((p - 3) / 4)}), "Paley");
}
// The test of Bruck, Ryser and Chowla against a search for small solutions, which proves a yes.
auto chowla(i64 k, i64 lambda) -> fuzz::Verdict {
    if (k * (k - 1) % lambda != 0) {
        return fuzz::skip();
    }
    const i64 v = k * (k - 1) / lambda + 1;
    const auto got = symmetric_design_possible(static_cast<std::uint64_t>(v), static_cast<std::uint64_t>(k), static_cast<std::uint64_t>(lambda));
    if (v <= k) {
        return holds(!got, "accepted");
    }
    const i64 n = k - lambda;
    if (v % 2 == 0) {
        bool square = false;
        for (i64 r = 1; r <= n; ++r) {
            square = square || r * r == n;
        }
        return holds(got == square, "square");
    }
    const i64 sign = v % 4 == 1 ? lambda : -lambda;
    // By Holzer's theorem a solution, if there is one, is small; this range is more than enough here.
    bool found = false;
    for (i64 y = 0; y <= 60 && !found; ++y) {
        for (i64 z = 0; z <= 60 && !found; ++z) {
            const i64 square = n * y * y + sign * z * z;
            const auto root = square < 0 ? -1 : static_cast<i64>(std::sqrt(static_cast<double>(square)) + 0.5);
            found = (y != 0 || z != 0) && root >= 0 && root * root == square;
        }
    }
    return holds(got == found, "solutions");
}
auto triples(i64 v) -> fuzz::Verdict {
    const auto got = steiner_triple_system(size(v));
    return holds(got.has_value() == (v % 6 == 1 || v % 6 == 3) && (!got || (got->blocks.size() == size(v * (v - 1) / 6) && (v < 3 || (block_size(*got) == 3U && *balance(*got, 2) == std::optional<std::uint64_t>{1})))), "triples");
}
auto hadamard(i64 n, const Numbers& flips) -> fuzz::Verdict {
    const auto h = hadamard_matrix(size(n));
    if (n == 0 || (n > 2 && n % 4 != 0)) {
        return holds(!h, "accepted");
    }
    if (!h) {
        return holds(n >= 92 && h == std::unexpected(MathError::not_implemented), "missing");
    }
    // Signs of rows and columns do not matter, one entry does.
    SignMatrix other = *h;
    for (const i64 f : flips) {
        const auto i = size(f) % other.size();
        for (std::size_t j = 0; j < other.size(); ++j) {
            auto& x = f % 2 == 0 ? other.at(i).at(j) : other.at(j).at(i);
            x = static_cast<std::int8_t>(-x);
        }
    }
    if (!is_hadamard(*h) || !is_hadamard(other)) {
        return "not a Hadamard matrix";
    }
    other.back().back() = static_cast<std::int8_t>(-other.back().back());
    if (n > 1 && is_hadamard(other)) {
        return "accepted a wrong entry";
    }
    other.back().back() = 0;
    const auto d = hadamard_design(*h);
    if (is_hadamard(other) || d.has_value() != (n >= 8)) {
        return "accepted another entry, or which designs";
    }
    return holds(!d || (block_size(*d) == size(n / 2 - 1) && (n > 48 || *balance(*d, 2) == std::optional{static_cast<std::uint64_t>(n / 4 - 1)})), "design");
}
auto any_size(std::uint64_t a, std::uint64_t b, std::uint64_t c) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(a);
    const auto k = static_cast<std::size_t>(c);
    std::size_t some = 0;
    const auto use = [&](const auto& r) { some += r.has_value() ? 1U : 0U; };
    use(projective_geometry(n, b, k));
    use(affine_geometry(n, b, k));
    use(singer_difference_set(n, b));
    use(paley_difference_set(a));
    use(find_difference_set(a, b, c, 1000));
    use(symmetric_design_possible(a, b, c));
    use(develop(a, std::vector<Set>{{0, 1}, {b}}));
    use(difference_count(a, Set{0, b, c}));
    use(balance({.points = n, .blocks = {{0, 1}}}, k));
    use(dual({.points = n, .blocks = {{0, 1}}}));
    use(complement({.points = n % 1000000, .blocks = {{0, 1}}}));
    if (n < 200 || n > 2048) {
        use(steiner_triple_system(n));
        use(hadamard_matrix(n));
    }
    return holds(some < 50, "never");
}

}  // namespace

auto main() -> int {
    const auto masks = fuzz::vectors_of(fuzz::mixed(fuzz::integers(0, 63), fuzz::one_of(Numbers{7, 25, 42, 52, 11, 200}), 0.5), 0, 8);
    const auto order = fuzz::one_of(Numbers{2, 2, 3, 4, 5, 6, 7, 8, 9});
    const auto n = fuzz::integers(0, 4);
    const auto sizes = fuzz::mapped(fuzz::mixed(fuzz::mixed(fuzz::integers(0, 9), fuzz::integers(0, 5000), 0.2), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.3), [](i64 x) { return static_cast<std::uint64_t>(x); });
    return fuzz::Suite("fuzz: nimblecas.designs", 120)
        .function("balance", properties, fuzz::integers(0, 8), masks, fuzz::integers(0, 5), fuzz::integers(0, 8))
        .function("block_size", properties, fuzz::integers(6, 8), masks, fuzz::integers(0, 2), fuzz::integers(0, 8))
        .function("dual", properties, fuzz::integers(6, 8), masks, fuzz::integers(1, 2), fuzz::integers(0, 7))
        .function("complement", properties, fuzz::integers(6, 8), masks, fuzz::integers(1, 2), fuzz::integers(0, 7))
        .function("derived", properties, fuzz::integers(6, 8), masks, fuzz::integers(1, 2), fuzz::integers(0, 7))
        .function("residual", properties, fuzz::integers(6, 8), masks, fuzz::integers(1, 2), fuzz::integers(0, 7))
        .function("projective_geometry", geometry, n, order, n)
        .function("affine_geometry", geometry, n, order, fuzz::integers(0, 2))
        .function("difference_count", differences, fuzz::integers(0, 13), fuzz::vectors_of(fuzz::integers(0, 13), 0, 5))
        .function("develop", differences, fuzz::integers(6, 9), fuzz::vectors_of(fuzz::integers(0, 8), 2, 4))
        .function("find_difference_set", search, fuzz::integers(1, 14), fuzz::integers(0, 8), fuzz::integers(0, 4))
        .law("find_known_sets", likely, fuzz::integers(0, 10))
        .function("singer_difference_set", known, fuzz::integers(0, 5), order, fuzz::integers(0, 300))
        .function("paley_difference_set", known, fuzz::integers(1, 1), fuzz::integers(2, 5), fuzz::integers(0, 500))
        .function("symmetric_design_possible", chowla, fuzz::integers(2, 40), fuzz::integers(1, 12))
        .function("steiner_triple_system", triples, fuzz::integers(0, 120))
        .function("hadamard_matrix", hadamard, fuzz::mixed(fuzz::mapped(fuzz::integers(0, 25), [](i64 x) { return 4 * x; }), fuzz::integers(0, 100), 0.2), fuzz::vectors_of(fuzz::integers(0, 999), 0, 6))
        .function("is_hadamard", hadamard, fuzz::one_of(Numbers{1, 2, 4, 8, 12, 16, 20, 28}), fuzz::vectors_of(fuzz::integers(0, 999), 0, 6))
        .function("hadamard_design", hadamard, fuzz::one_of(Numbers{4, 8, 12, 16, 20, 28, 36}), fuzz::vectors_of(fuzz::integers(0, 999), 0, 6))
        .law("any_size", any_size, sizes, sizes, sizes)
        .run();
}
