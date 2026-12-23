// Fuzz tests for nimblecas.matroids (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Small matroids of all kinds, against searches through all subsets.

import std;
import nimblecas.core;
import nimblecas.matroids;
import nimblecas.bigint;
import nimblecas.table_field;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::matroids;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;
using Edges = std::vector<std::pair<std::size_t, std::size_t>>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto size(i64 x) -> std::size_t { return static_cast<std::size_t>(x); }
auto elements(std::size_t mask) -> Elements {
    Elements out;
    for (std::size_t x = 0; mask >> x != 0; ++x) {
        if ((mask >> x & 1) != 0) {
            out.push_back(x);
        }
    }
    return out;
}
auto mask_of(const Elements& set) -> std::size_t {
    return std::ranges::fold_left(set, std::size_t{0}, [](std::size_t m, std::size_t x) { return m | std::size_t{1} << x; });
}
auto subsets(std::size_t n) { return std::views::iota(std::size_t{0}, std::size_t{1} << n); }
auto count(std::size_t mask) -> std::size_t { return static_cast<std::size_t>(std::popcount(mask)); }
auto rank_of(const Matroid& m, std::size_t mask) -> std::size_t { return *m.rank_of(elements(mask)); }
auto free_in(const Matroid& m, std::size_t mask) -> bool { return rank_of(m, mask) == count(mask); }

// ---- What the matroids stand for, from the same numbers ----

auto edges_of(const Numbers& raw) -> Edges {
    return raw | std::views::transform([](i64 r) { return std::pair{size(r % 5), size(r / 5 % 5)}; }) | std::ranges::to<Edges>();
}
auto vectors_of(const Numbers& raw, std::uint32_t q) -> std::vector<std::vector<std::uint32_t>> {
    std::vector<std::vector<std::uint32_t>> out;
    for (const i64 r : raw) {
        const auto x = static_cast<std::uint32_t>(r);
        out.push_back({x % q, x / q % q, x / (q * q) % q});
    }
    return out;
}
auto sets_of(const Numbers& raw) -> std::vector<Elements> {
    std::vector<Elements> out(4);
    for (std::size_t x = 0; x < raw.size(); ++x) {
        for (std::size_t s = 0; s < 4; ++s) {
            if ((raw[x] >> s & 1) != 0) {
                out[s].push_back(x);
            }
        }
    }
    return out;
}
struct Blocks {
    std::vector<Elements> blocks{3};
    std::vector<std::size_t> limits;
};
auto blocks_of(const Numbers& raw) -> Blocks {
    Blocks out;
    i64 sum = 0;
    for (std::size_t x = 0; x < raw.size(); ++x) {
        out.blocks.at(size(raw[x] % 3)).push_back(x);
        sum += raw[x];
    }
    out.limits = {size(sum % 3), size(sum / 3 % 3), size(sum / 9 % 3)};
    return out;
}
auto matroid_of(i64 kind, const Numbers& raw) -> Matroid {
    switch (kind / 2) {
        case 0:
            return *graphic_matroid(5, edges_of(raw));
        case 1:
            return *linear_matroid(*gf::TableField::make(2), vectors_of(raw, 2));
        case 2:
            return *linear_matroid(*gf::TableField::make(4), vectors_of(raw, 4));
        case 3:
            return *transversal_matroid(raw.size(), sets_of(raw));
        case 4: {
            const Blocks b = blocks_of(raw);
            return *partition_matroid(raw.size(), b.blocks, b.limits);
        }
        default:
            return *uniform_matroid(raw.size() / 2, raw.size());
    }
}
// Odd kinds are the duals.
auto any_matroid(i64 kind, const Numbers& raw) -> Matroid {
    const Matroid m = matroid_of(kind, raw);
    return kind % 2 == 1 ? m.dual() : m;
}

// ---- The kinds ----

auto uniform(i64 r, i64 n) -> fuzz::Verdict {
    const auto m = uniform_matroid(size(r), size(n));
    if (r > n) {
        return holds(!m, "accepted");
    }
    return holds(m->rank() == size(r) && m->size() == size(n) && std::ranges::all_of(subsets(size(n)), [&](std::size_t s) { return rank_of(*m, s) == std::min(size(r), count(s)); }), "uniform");
}
auto graphic(const Numbers& raw) -> fuzz::Verdict {
    const Edges edges = edges_of(raw);
    const auto m = graphic_matroid(5, edges);
    for (const std::size_t s : subsets(raw.size())) {
        std::array<std::size_t, 5> part{0, 1, 2, 3, 4};
        std::size_t joined = 0;
        for (const std::size_t e : elements(s)) {
            const auto [a, b] = edges[e];
            const std::size_t from = part.at(a);
            const std::size_t to = part.at(b);
            joined += from != to ? 1 : 0;
            std::ranges::replace(part, from, to);
        }
        if (rank_of(*m, s) != joined) {
            return "graphic";
        }
    }
    return holds(!graphic_matroid(4, {{0, 4}}), "vertex 4 of 4");
}
auto linear(const Numbers& raw, i64 kind) -> fuzz::Verdict {
    const auto field = kind == 0 ? *gf::TableField::make(2) : kind == 1 ? *gf::TableField::make(3) : *gf::TableField::make(4);
    const std::uint32_t q = field.order();
    const auto vectors = vectors_of(raw, q);
    const auto m = linear_matroid(field, vectors);
    for (const std::size_t s : subsets(raw.size())) {
        // Everything that the vectors span.
        std::set<std::vector<std::uint32_t>> span{{0, 0, 0}};
        for (const std::size_t i : elements(s)) {
            std::set<std::vector<std::uint32_t>> more;
            for (const auto& v : span) {
                for (std::uint32_t c = 0; c < q; ++c) {
                    std::vector<std::uint32_t> sum;
                    for (const auto& [x, y] : std::views::zip(v, vectors[i])) {
                        sum.push_back(field.add(x, field.multiply(c, y)));
                    }
                    more.insert(sum);
                }
            }
            span = std::move(more);
        }
        std::size_t power = 1;
        for (std::size_t r = rank_of(*m, s); r > 0; --r) {
            power *= q;
        }
        if (power != span.size()) {
            return "linear";
        }
    }
    return holds(!linear_matroid(field, {{0}, {q}}) && !linear_matroid(field, {{0}, {0, 0}}), "wrong vectors");
}
auto transversal(const Numbers& raw) -> fuzz::Verdict {
    const auto sets = sets_of(raw);
    const auto m = transversal_matroid(raw.size(), sets);
    for (const std::size_t s : subsets(raw.size())) {
        // Every element takes one of the sets that are left, or none.
        const auto best = [&](this const auto& self, const Elements& rest, std::size_t used) -> std::size_t {
            if (rest.empty()) {
                return 0;
            }
            const Elements later(rest.begin() + 1, rest.end());
            std::size_t most = self(later, used);
            for (std::size_t i = 0; i < 4; ++i) {
                if ((used >> i & 1) == 0 && std::ranges::contains(sets[i], rest.front())) {
                    most = std::max(most, 1 + self(later, used | std::size_t{1} << i));
                }
            }
            return most;
        };
        if (rank_of(*m, s) != best(elements(s), 0)) {
            return "transversal";
        }
    }
    return holds(!transversal_matroid(2, {{2}}), "element 2 of 2");
}
auto partitioned(const Numbers& raw) -> fuzz::Verdict {
    const Blocks b = blocks_of(raw);
    const std::size_t n = raw.size();
    const auto m = partition_matroid(n, b.blocks, b.limits);
    auto twice = b.blocks;
    twice.front().push_back(0);
    return holds(std::ranges::all_of(subsets(n), [&](std::size_t s) {
                     std::size_t sum = 0;
                     for (const auto& [block, limit] : std::views::zip(b.blocks, b.limits)) {
                         sum += std::min(limit, count(s & mask_of(block)));
                     }
                     return rank_of(*m, s) == sum;
                 }) && !partition_matroid(n + 1, b.blocks, b.limits) && !partition_matroid(n, twice, b.limits) && !partition_matroid(n, b.blocks, {1, 1}),
                 "partition");
}
auto from_bases(i64 n, i64 r, const Numbers& raw, i64 kind) -> fuzz::Verdict {
    // Some sets of r elements; or the bases of a matroid, at times without one of them.
    std::vector<Elements> given;
    if (kind < 12) {
        given = *bases(any_matroid(kind, raw));
        n = static_cast<i64>(raw.size());
        if (r > 2 && given.size() > 1) {
            given.erase(given.begin() + r % static_cast<i64>(given.size()));
        }
    } else {
        for (const std::size_t s : subsets(size(n))) {
            if (count(s) == size(r) && raw.at(s % raw.size()) % 3 != 0) {
                given.push_back(elements(s));
            }
        }
    }
    std::ranges::sort(given);
    const auto m = matroid_from_bases(size(n), given);
    if (given.empty()) {
        return holds(!m, "no bases");
    }
    const auto best = [&](std::size_t s) { return std::ranges::max(given | std::views::transform([&](const Elements& b) { return count(mask_of(b) & s); })); };
    bool good = true;
    for (const std::size_t a : subsets(size(n))) {
        for (const std::size_t b : subsets(size(n))) {
            good = good && best(a | b) + best(a & b) <= best(a) + best(b);
        }
    }
    return holds(m.has_value() == good && (!good || *bases(*m) == given), "from bases");
}
auto sum(i64 kind, const Numbers& raw, i64 other, const Numbers& more) -> fuzz::Verdict {
    const Matroid a = any_matroid(kind, raw);
    const Matroid b = any_matroid(other, more);
    const auto m = direct_sum(a, b);
    return holds(std::ranges::all_of(subsets(m->size()), [&](std::size_t s) { return rank_of(*m, s) == rank_of(a, s & ((std::size_t{1} << a.size()) - 1)) + rank_of(b, s >> a.size()); }), "direct sum");
}

// ---- Properties ----

auto definition(i64 n, const Numbers& raw, i64 cap) -> fuzz::Verdict {
    // Rank functions that grow by a rule of thumb: often right, often not.
    std::vector<std::size_t> table;
    for (const std::size_t s : subsets(size(n))) {
        table.push_back(s == 0 ? size(raw[0] / 9) : std::min(size(cap), count(s)) - std::min<std::size_t>(raw.at(s % raw.size()) == 0 ? 1 : 0, std::min(size(cap), count(s))));
    }
    const auto m = Matroid::from_rank(size(n), [table](std::span<const std::size_t> set) { return table.at(mask_of(Elements(set.begin(), set.end()))); });
    if (!m) {
        return holds(table.back() > size(n), "refused");
    }
    bool good = true;
    for (const std::size_t a : subsets(size(n))) {
        good = good && table[a] <= count(a);
        for (const std::size_t b : subsets(size(n))) {
            good = good && table.at(a | b) >= table[a] && table.at(a | b) + table.at(a & b) <= table[a] + table[b];
        }
    }
    (void)tutte_polynomial(*m);
    (void)connected_components(*m);
    (void)matroid_intersection(*m, m->dual());
    return holds(is_matroid(*m) == good, "is_matroid");
}
auto families(i64 kind, const Numbers& raw) -> fuzz::Verdict {
    const Matroid m = any_matroid(kind, raw);
    const std::size_t n = m.size();
    if (is_matroid(m) != true) {
        return "no matroid";
    }
    std::set<Elements> base;
    std::set<Elements> circuit;
    std::set<Elements> flat;
    std::set<Elements> dual;
    const Matroid other = m.dual();
    std::vector<std::size_t> part(n);
    std::ranges::iota(part, std::size_t{0});
    for (const std::size_t s : subsets(n)) {
        const auto inside = [&](std::size_t t) { return t != s && (t & s) == t; };
        if (count(s) == m.rank() && free_in(m, s)) {
            base.insert(elements(s));
        }
        if (count(s) == other.rank() && free_in(other, s)) {
            dual.insert(elements(s));
        }
        if (!free_in(m, s) && std::ranges::all_of(subsets(n), [&](std::size_t t) { return !inside(t) || free_in(m, t); })) {
            circuit.insert(elements(s));
            for (const std::size_t x : elements(s)) {
                std::ranges::replace(part, part[x], part.at(elements(s).front()));
            }
        }
        if (std::ranges::none_of(subsets(n), [&](std::size_t t) { return t != s && (t & s) == s && rank_of(m, t) == rank_of(m, s); })) {
            flat.insert(elements(s));
        }
    }
    std::set<Elements> complements;
    for (const Elements& b : base) {
        complements.insert(elements(((std::size_t{1} << n) - 1) ^ mask_of(b)));
    }
    if (*bases(m) != std::vector<Elements>(base.begin(), base.end()) || complements != dual || m.dual().rank() + m.rank() != n) {
        return "bases";
    }
    if (*circuits(m) != std::vector<Elements>(circuit.begin(), circuit.end()) || *flats(m) != std::vector<Elements>(flat.begin(), flat.end())) {
        return "circuits or flats";
    }
    std::set<Elements> parts;
    for (const std::size_t p : part) {
        Elements same;
        for (std::size_t x = 0; x < n; ++x) {
            if (part[x] == p) {
                same.push_back(x);
            }
        }
        parts.insert(same);
    }
    if (connected_components(m) != std::vector<Elements>(parts.begin(), parts.end())) {
        return "components";
    }
    for (const std::size_t s : subsets(n)) {
        Elements set = elements(s);
        std::ranges::reverse(set);
        const auto closure = m.closure(set);
        const auto basis = m.basis_of(set);
        if (rank_of(m, mask_of(*closure)) != rank_of(m, s) || !flat.contains(*closure) || (mask_of(*closure) & s) != s) {
            return "closure";
        }
        if (!free_in(m, mask_of(*basis)) || basis->size() != rank_of(m, s) || (mask_of(*basis) & ~s) != 0 || m.is_independent(set) != free_in(m, s)) {
            return "basis";
        }
        for (std::size_t x = 0; x < n; ++x) {
            const auto c = m.fundamental_circuit(set, x);
            if (!free_in(m, s) || (s >> x & 1) != 0) {
                if (c) {
                    return "a circuit without a question";
                }
            } else if (const std::size_t all = s | std::size_t{1} << x; free_in(m, all) ? c != Elements{} : !c || !circuit.contains(*c) || (mask_of(*c) & ~all) != 0) {
                return "fundamental circuit";
            }
        }
    }
    return holds(!m.rank_of(Elements{n}) && !m.closure(Elements{n}) && !m.basis_of(std::vector<std::size_t>(2, 0)), "elements that do not exist");
}
auto minors(i64 kind, const Numbers& raw, i64 gone) -> fuzz::Verdict {
    const Matroid m = any_matroid(kind, raw);
    std::size_t deleted = 0;
    std::size_t contracted = 0;
    Elements left;
    for (std::size_t x = 0; x < m.size(); ++x, gone /= 3) {
        const std::size_t bit = std::size_t{1} << x;
        deleted |= gone % 3 == 1 ? bit : 0;
        contracted |= gone % 3 == 2 ? bit : 0;
        if (gone % 3 == 0) {
            left.push_back(x);
        }
    }
    const auto small = m.minor(elements(deleted), elements(contracted));
    return holds(small->size() == left.size() && std::ranges::all_of(subsets(left.size()), [&](std::size_t s) {
                     std::size_t old = contracted;
                     std::ranges::for_each(elements(s), [&](std::size_t x) { old |= std::size_t{1} << left[x]; });
                     return rank_of(*small, s) + rank_of(m, contracted) == rank_of(m, old);
                 }),
                 "minor");
}
// Without and with an element, down to nothing.
using Polynomial = std::map<std::pair<std::size_t, std::size_t>, i64>;
auto by_deletion(const Matroid& m) -> Polynomial {
    if (m.size() == 0) {
        return {{{0, 0}, 1}};
    }
    const bool loop = rank_of(m, 1) == 0;
    const bool bridge = rank_of(m, (std::size_t{1} << m.size()) - 2) < m.rank();
    Polynomial out;
    if (!loop) {
        for (const auto& [e, c] : by_deletion(*m.minor({}, Elements{0}))) {
            const auto key = std::pair{e.first + (bridge ? 1 : 0), e.second};
            out[key] += c;
        }
    }
    if (!bridge) {
        for (const auto& [e, c] : by_deletion(*m.minor(Elements{0}, {}))) {
            const auto key = std::pair{e.first, e.second + (loop ? 1 : 0)};
            out[key] += c;
        }
    }
    return out;
}
auto tutte(i64 kind, const Numbers& raw) -> fuzz::Verdict {
    const Matroid m = any_matroid(kind, raw);
    const auto got = tutte_polynomial(m);
    auto want = by_deletion(m);
    if (got->size() != m.rank() + 1 || got->front().size() != m.size() - m.rank() + 1) {
        return "size";
    }
    for (std::size_t i = 0; i < got->size(); ++i) {
        for (std::size_t j = 0; j < got->front().size(); ++j) {
            if (got->at(i).at(j) != BigInt::from_i64(want[{i, j}])) {
                return "coefficient";
            }
        }
    }
    return fuzz::pass();
}
auto heaviest(i64 kind, const Numbers& raw, const Numbers& weights) -> fuzz::Verdict {
    const Matroid m = any_matroid(kind, raw);
    const auto w = weights | std::views::take(static_cast<std::ptrdiff_t>(m.size())) | std::views::transform([](i64 x) { return static_cast<double>(x); }) | std::ranges::to<std::vector<double>>();
    const auto total = [&](const Elements& s) { return std::ranges::fold_left(s, 0.0, [&](double x, std::size_t e) { return x + w[e]; }); };
    const auto got = heaviest_basis(m, w);
    return holds(std::ranges::contains(*bases(m), *got) && total(*got) == std::ranges::max(*bases(m) | std::views::transform(total)), "heaviest");
}
auto intersection(i64 kind, const Numbers& raw, i64 other, const Numbers& more) -> fuzz::Verdict {
    const std::size_t n = std::min(raw.size(), more.size());
    const Matroid a = any_matroid(kind, Numbers(raw.begin(), raw.begin() + static_cast<std::ptrdiff_t>(n)));
    const Matroid b = any_matroid(other, Numbers(more.begin(), more.begin() + static_cast<std::ptrdiff_t>(n)));
    std::size_t best = 0;
    for (const std::size_t s : subsets(n)) {
        best = free_in(a, s) && free_in(b, s) ? std::max(best, count(s)) : best;
    }
    const auto got = matroid_intersection(a, b);
    const std::size_t set = mask_of(got->set);
    const std::size_t witness = mask_of(got->witness);
    if (got->set.size() != best || !free_in(a, set) || !free_in(b, set) || !std::ranges::is_sorted(got->set)) {
        return "intersection";
    }
    return holds(rank_of(a, witness) + rank_of(b, ((std::size_t{1} << n) - 1) ^ witness) == best && !matroid_intersection(a, *uniform_matroid(0, n + 1)), "witness");
}
auto divide(i64 kind, const Numbers& raw, i64 other, i64 third) -> fuzz::Verdict {
    const std::size_t n = raw.size();
    std::vector<Matroid> all{any_matroid(kind, raw), any_matroid(other, raw)};
    if (third < 12) {
        all.push_back(any_matroid(third, raw));
    }
    // The largest union of independent sets.
    std::set<std::size_t> unions{0};
    for (const Matroid& m : all) {
        std::set<std::size_t> next;
        for (const std::size_t s : subsets(n)) {
            if (free_in(m, s)) {
                std::ranges::for_each(unions, [&](std::size_t u) { next.insert(u | s); });
            }
        }
        unions = std::move(next);
    }
    const auto got = matroid_partition(all);
    std::size_t together = 0;
    for (const auto& [m, set] : std::views::zip(all, *got)) {
        if (!free_in(m, mask_of(set)) || (together & mask_of(set)) != 0) {
            return "a part";
        }
        together |= mask_of(set);
    }
    return holds(got->size() == all.size() && count(together) == std::ranges::max(unions | std::views::transform(count)), "union");
}
auto any_size(std::uint64_t a, std::uint64_t b) -> fuzz::Verdict {
    const auto n = static_cast<std::size_t>(a);
    const auto k = static_cast<std::size_t>(b);
    std::size_t some = 0;
    const auto use = [&](const auto& r) { some += r.has_value() ? 1U : 0U; };
    use(uniform_matroid(k, n));
    use(uniform_matroid(n, n));
    use(graphic_matroid(n, {{k, k}}));
    use(transversal_matroid(n, {{k}}));
    use(partition_matroid(n, {{k}}, {k}));
    use(matroid_from_bases(n, {{k}}));
    use(Matroid::from_rank(n, {}));
    use(Matroid::from_rank(n, [k](std::span<const std::size_t>) { return k; }));
    const auto m = uniform_matroid(std::min<std::size_t>(k, n % 1025 / 2), n % 1025);
    use(m->rank_of(Elements{k}));
    use(m->minor(Elements{k}, Elements{n}));
    use(m->fundamental_circuit({}, k));
    use(direct_sum(*m, *m));
    if (m->size() > 20) {
        some += is_matroid(*m) || bases(*m) || circuits(*m) || flats(*m) || tutte_polynomial(*m) ? 1000 : 0;
    }
    return holds(some < 100, "without a limit");
}

}  // namespace

auto main() -> int {
    const auto kinds = fuzz::integers(0, 11);
    const auto raw = fuzz::vectors_of(fuzz::integers(0, 124), 0, 6);
    const auto few = fuzz::vectors_of(fuzz::integers(0, 124), 0, 4);
    const auto sizes = fuzz::mapped(fuzz::mixed(fuzz::integers(0, 2000), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.4), [](i64 x) { return static_cast<std::uint64_t>(x); });
    return fuzz::Suite("fuzz: nimblecas.matroids", 300)
        .function("uniform_matroid", uniform, fuzz::integers(0, 7), fuzz::integers(0, 7))
        .function("graphic_matroid", graphic, raw)
        .function("linear_matroid", linear, few, fuzz::integers(0, 2))
        .function("transversal_matroid", transversal, raw)
        .function("partition_matroid", partitioned, raw)
        .function("matroid_from_bases", from_bases, fuzz::integers(0, 4), fuzz::integers(0, 4), fuzz::vectors_of(fuzz::integers(0, 124), 1, 5), fuzz::integers(0, 17))
        .function("direct_sum", sum, kinds, few, kinds, few)
        .function("is_matroid", definition, fuzz::integers(0, 4), fuzz::vectors_of(fuzz::integers(0, 9), 1, 9), fuzz::integers(0, 4))
        .law("Matroid", families, kinds, raw)
        .function("bases", families, kinds, few)
        .function("circuits", families, kinds, few)
        .function("flats", families, kinds, few)
        .function("connected_components", families, fuzz::integers(0, 1), raw)
        .law("Matroid_minor", minors, kinds, raw, fuzz::integers(0, 728))
        .function("tutte_polynomial", tutte, kinds, raw)
        .function("heaviest_basis", heaviest, kinds, raw, fuzz::vectors_of(fuzz::integers(-9, 9), 6, 6))
        .function("matroid_intersection", intersection, kinds, raw, kinds, raw)
        .function("matroid_partition", divide, kinds, fuzz::vectors_of(fuzz::integers(0, 124), 0, 5), kinds, fuzz::integers(0, 23))
        .law("any_size", any_size, sizes, sizes)
        .run();
}
