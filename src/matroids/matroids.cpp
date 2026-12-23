// Independence in vectors, graphs and elsewhere, and the greedy algorithm.
// @author Olumuyiwa Oluwasanmi

module nimblecas.matroids;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.table_field;

namespace nimblecas::matroids {

namespace {

constexpr std::size_t kMostElements = 1024;
constexpr std::size_t kMostToIntersect = 512;
constexpr std::size_t kMostForAll = 20;

using RankFunction = std::function<std::size_t(std::span<const std::size_t>)>;

auto numbers(std::size_t n) -> Elements { return std::views::iota(std::size_t{0}, n) | std::ranges::to<Elements>(); }
auto with(Elements set, std::size_t x) -> Elements {
    set.push_back(x);
    return set;
}
auto without(Elements set, std::size_t x) -> Elements {
    std::erase(set, x);
    return set;
}
auto elements_of(std::uint32_t mask) -> Elements {
    Elements out;
    for (; mask != 0; mask &= mask - 1) {
        out.push_back(static_cast<std::size_t>(std::countr_zero(mask)));
    }
    return out;
}
// The rank of every set, by its bits.
auto all_ranks(const Matroid& m) -> std::vector<std::size_t> {
    return std::views::iota(0U, 1U << m.size()) | std::views::transform([&](std::uint32_t mask) { return *m.rank_of(elements_of(mask)); }) |  // the elements exist
           std::ranges::to<std::vector<std::size_t>>();
}
auto size_of(std::uint32_t mask) -> std::size_t { return static_cast<std::size_t>(std::popcount(mask)); }
// All sets whose bits pass the rule, in lexicographic order.
auto those(const Matroid& m, const auto& rule) -> std::vector<Elements> {
    std::vector<Elements> out;
    for (std::uint32_t mask = 0; mask < 1U << m.size(); ++mask) {
        if (rule(mask)) {
            out.push_back(elements_of(mask));
        }
    }
    std::ranges::sort(out);
    return out;
}

}  // namespace

// ---- The matroid -------------------------------------------------------------------------------

auto Matroid::from_rank(std::size_t n, RankFunction rank) -> Result<Matroid> {
    if (n > kMostElements) {
        return make_error<Matroid>(MathError::overflow);
    }
    if (!rank) {
        return make_error<Matroid>(MathError::domain_error);
    }
    Matroid out;
    out.n_ = n;
    out.function_ = std::make_shared<const RankFunction>(std::move(rank));
    out.rank_ = out.value(numbers(n));
    return out.rank_ > n ? make_error<Matroid>(MathError::domain_error) : Result<Matroid>{std::move(out)};
}
auto Matroid::fits(std::span<const std::size_t> set) const -> bool {
    std::vector<bool> seen(n_);
    return std::ranges::all_of(set, [&](std::size_t x) {
        const bool fresh = x < n_ && !seen[x];
        if (fresh) {
            seen[x] = true;
        }
        return fresh;
    });
}
auto Matroid::value(Elements set) const -> std::size_t {
    std::ranges::sort(set);
    return std::invoke(*function_, set);
}
auto Matroid::rank_of(std::span<const std::size_t> set) const -> Result<std::size_t> {
    return fits(set) ? Result<std::size_t>{value(set | std::ranges::to<Elements>())} : make_error<std::size_t>(MathError::domain_error);
}
auto Matroid::is_independent(std::span<const std::size_t> set) const -> Result<bool> {
    return rank_of(set).transform([&](std::size_t r) { return r == set.size(); });
}
auto Matroid::closure(std::span<const std::size_t> set) const -> Result<Elements> {
    return basis_of(set).transform([&](const Elements& basis) {
        return numbers(n_) | std::views::filter([&](std::size_t x) { return std::ranges::contains(set, x) || value(with(basis, x)) == basis.size(); }) | std::ranges::to<Elements>();
    });
}
auto Matroid::basis_of(std::span<const std::size_t> set) const -> Result<Elements> {
    if (!fits(set)) {
        return make_error<Elements>(MathError::domain_error);
    }
    Elements out;
    Elements sorted(set.begin(), set.end());
    std::ranges::sort(sorted);
    for (const std::size_t x : sorted) {
        if (value(with(out, x)) > out.size()) {
            out.push_back(x);
        }
    }
    return out;
}
auto Matroid::fundamental_circuit(std::span<const std::size_t> independent, std::size_t element) const -> Result<Elements> {
    Elements all(independent.begin(), independent.end());
    all.push_back(element);
    if (!fits(all) || value(without(all, element)) != independent.size()) {
        return make_error<Elements>(MathError::domain_error);
    }
    if (value(all) == all.size()) {
        return Elements{};
    }
    // What can be left out so that the rest is independent.
    std::ranges::sort(all);
    return all | std::views::filter([&](std::size_t x) { return value(without(all, x)) + 1 == all.size(); }) | std::ranges::to<Elements>();
}
auto Matroid::dual() const -> Matroid {
    Matroid out;
    out.n_ = n_;
    out.rank_ = n_ - rank_;
    out.function_ = std::make_shared<const RankFunction>([self = *this](std::span<const std::size_t> set) {
        Elements rest;
        std::ranges::set_difference(numbers(self.n_), set, std::back_inserter(rest));
        return set.size() + self.value(std::move(rest)) - self.rank_;
    });
    return out;
}
auto Matroid::minor(std::span<const std::size_t> deleted, std::span<const std::size_t> contracted) const -> Result<Matroid> {
    Elements gone(deleted.begin(), deleted.end());
    gone.append_range(contracted);
    if (!fits(gone)) {
        return make_error<Matroid>(MathError::domain_error);
    }
    std::ranges::sort(gone);
    Elements left;
    std::ranges::set_difference(numbers(n_), gone, std::back_inserter(left));
    const std::size_t n = left.size();
    const Elements base(contracted.begin(), contracted.end());
    return from_rank(n, [self = *this, left = std::move(left), base, below = value(base)](std::span<const std::size_t> set) {
        Elements all = base;
        all.append_range(set | std::views::transform([&](std::size_t x) { return left.at(x); }));
        return self.value(std::move(all)) - below;
    });
}

// ---- Kinds -------------------------------------------------------------------------------------

auto uniform_matroid(std::size_t r, std::size_t n) -> Result<Matroid> {
    return r > n ? make_error<Matroid>(MathError::domain_error) : Matroid::from_rank(n, [r](std::span<const std::size_t> set) { return std::min(r, set.size()); });
}
auto graphic_matroid(std::size_t vertices, std::vector<std::pair<std::size_t, std::size_t>> edges) -> Result<Matroid> {
    if (vertices > std::size_t{1} << 20) {
        return make_error<Matroid>(MathError::overflow);
    }
    if (std::ranges::any_of(edges, [&](const auto& e) { return std::max(e.first, e.second) >= vertices; })) {
        return make_error<Matroid>(MathError::domain_error);
    }
    const std::size_t n = edges.size();
    return Matroid::from_rank(n, [edges = std::move(edges)](std::span<const std::size_t> set) {
        // Trees that grow together: each vertex knows one nearer to the root.
        std::map<std::size_t, std::size_t> up;
        const auto root = [&](std::size_t v) {
            auto at = up.try_emplace(v, v).first;
            while (at->first != at->second) {
                const auto next = up.find(at->second);
                at->second = next->second;
                at = next;
            }
            return at->first;
        };
        std::size_t rank = 0;
        for (const std::size_t e : set) {
            const std::size_t a = root(edges.at(e).first);
            const std::size_t b = root(edges.at(e).second);
            rank += a != b ? 1 : 0;
            up[a] = b;
        }
        return rank;
    });
}
auto linear_matroid(gf::TableField field, std::vector<std::vector<std::uint32_t>> vectors) -> Result<Matroid> {
    if (std::ranges::any_of(vectors, [&](const auto& v) { return v.size() != vectors.front().size() || std::ranges::any_of(v, [&](std::uint32_t x) { return x >= field.order(); }); })) {
        return make_error<Matroid>(MathError::domain_error);
    }
    const std::size_t n = vectors.size();
    return Matroid::from_rank(n, [field = std::move(field), vectors = std::move(vectors)](std::span<const std::size_t> set) {
        // Each vector that is kept has a 1 at a place where the later ones are made 0.
        std::vector<std::pair<std::size_t, std::vector<std::uint32_t>>> kept;
        const auto add = [&](std::vector<std::uint32_t>& v, std::uint32_t c, const std::vector<std::uint32_t>& w) {
            for (auto&& [x, y] : std::views::zip(v, w)) {
                x = field.add(x, field.multiply(c, y));
            }
        };
        for (const std::size_t i : set) {
            auto v = vectors.at(i);
            for (const auto& [place, w] : kept) {
                add(v, field.negate(v.at(place)), w);
            }
            const auto first = std::ranges::find_if(v, [](std::uint32_t x) { return x != 0; });
            if (first != v.end()) {
                std::vector<std::uint32_t> unit(v.size());
                add(unit, *field.inverse(*first), v);  // *first is not 0
                kept.emplace_back(static_cast<std::size_t>(first - v.begin()), std::move(unit));
            }
        }
        return kept.size();
    });
}
auto transversal_matroid(std::size_t n, std::vector<Elements> sets) -> Result<Matroid> {
    if (n > kMostElements || sets.size() > kMostElements) {
        return make_error<Matroid>(MathError::overflow);
    }
    std::vector<Elements> member_of(n);
    for (std::size_t i = 0; i < sets.size(); ++i) {
        for (const std::size_t x : sets[i]) {
            if (x >= n) {
                return make_error<Matroid>(MathError::domain_error);
            }
            member_of[x].push_back(i);
        }
    }
    return Matroid::from_rank(n, [member_of = std::move(member_of), count = sets.size()](std::span<const std::size_t> set) {
        // A matching of elements and sets that grows along alternating paths.
        constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
        std::vector<std::size_t> owner(count, kNone);
        std::size_t rank = 0;
        for (const std::size_t start : set) {
            std::vector<std::size_t> from(count, kNone);  // the element that asked for the set
            std::map<std::size_t, std::size_t> given;     // the set that an element had to leave
            Elements asking{start};
            std::size_t end = kNone;
            for (std::size_t next = 0; next < asking.size() && end == kNone; ++next) {
                const std::size_t x = asking[next];
                for (const std::size_t s : member_of.at(x)) {
                    if (from[s] == kNone) {
                        from[s] = x;
                        if (owner[s] == kNone) {
                            end = s;
                            break;
                        }
                        given.emplace(owner[s], s);
                        asking.push_back(owner[s]);
                    }
                }
            }
            rank += end != kNone ? 1 : 0;
            while (end != kNone) {
                const std::size_t x = from[end];
                owner[end] = x;
                end = x == start ? kNone : given.at(x);
            }
        }
        return rank;
    });
}
auto partition_matroid(std::size_t n, const std::vector<Elements>& blocks, std::vector<std::size_t> limits) -> Result<Matroid> {
    if (n > kMostElements) {
        return make_error<Matroid>(MathError::overflow);
    }
    std::vector<std::optional<std::size_t>> block_of(n);
    std::size_t count = 0;
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        for (const std::size_t x : blocks[i]) {
            if (x >= n || block_of[x]) {
                return make_error<Matroid>(MathError::domain_error);
            }
            block_of[x] = i;
            ++count;
        }
    }
    if (count != n || limits.size() != blocks.size()) {
        return make_error<Matroid>(MathError::domain_error);
    }
    return Matroid::from_rank(n, [block_of = std::move(block_of), limits = std::move(limits)](std::span<const std::size_t> set) {
        std::map<std::size_t, std::size_t> used;
        return static_cast<std::size_t>(std::ranges::count_if(set, [&](std::size_t x) { return used[*block_of.at(x)]++ < limits.at(*block_of.at(x)); }));
    });
}
auto matroid_from_bases(std::size_t n, std::vector<Elements> bases) -> Result<Matroid> {
    if (n > kMostElements || bases.size() > 2000) {
        return make_error<Matroid>(MathError::overflow);
    }
    for (Elements& b : bases) {
        std::ranges::sort(b);
        if (b.size() != bases.front().size() || (!b.empty() && b.back() >= n) || std::ranges::adjacent_find(b) != b.end()) {
            return make_error<Matroid>(MathError::domain_error);
        }
    }
    const std::set<Elements> known(bases.begin(), bases.end());
    // For each x in A but not in B there is a y in B but not in A such that A - x + y is a basis.
    const auto exchanges = [&](const Elements& a, const Elements& b) {
        return std::ranges::all_of(a, [&](std::size_t x) {
            return std::ranges::binary_search(b, x) || std::ranges::any_of(b, [&](std::size_t y) {
                       Elements c = without(a, x);
                       c.insert(std::ranges::lower_bound(c, y), y);
                       return known.contains(c);
                   });
        });
    };
    if (bases.empty() || !std::ranges::all_of(known, [&](const Elements& a) { return std::ranges::all_of(known, [&](const Elements& b) { return exchanges(a, b); }); })) {
        return make_error<Matroid>(MathError::domain_error);
    }
    return Matroid::from_rank(n, [bases = std::move(bases)](std::span<const std::size_t> set) {
        return std::ranges::max(bases | std::views::transform([&](const Elements& b) {
                                    Elements common;
                                    std::ranges::set_intersection(b, set, std::back_inserter(common));
                                    return common.size();
                                }));
    });
}
auto direct_sum(const Matroid& a, const Matroid& b) -> Result<Matroid> {
    return Matroid::from_rank(a.size() + b.size(), [a, b](std::span<const std::size_t> set) {
        const auto cut = static_cast<std::size_t>(std::ranges::lower_bound(set, a.size()) - set.begin());
        const auto rest = set.subspan(cut) | std::views::transform([&](std::size_t x) { return x - a.size(); }) | std::ranges::to<Elements>();
        return *a.rank_of(set.first(cut)) + *b.rank_of(rest);  // the elements are divided between them
    });
}

// ---- All of it ---------------------------------------------------------------------------------

auto is_matroid(const Matroid& m) -> Result<bool> {
    if (m.size() > kMostForAll) {
        return make_error<bool>(MathError::overflow);
    }
    const auto rank = all_ranks(m);
    bool good = rank.front() == 0;
    for (std::uint32_t mask = 0; good && mask < 1U << m.size(); ++mask) {
        for (std::uint32_t x = 1; x < 1U << m.size(); x <<= 1) {
            if ((mask & x) != 0) {
                continue;
            }
            const std::size_t one = rank[mask | x];
            good = good && (one == rank[mask] || one == rank[mask] + 1);
            for (std::uint32_t y = 1; one == rank[mask] && y < x; y <<= 1) {
                good = good && (rank[mask | y] != rank[mask] || rank[mask | x | y] == rank[mask]);
            }
        }
    }
    return good;
}
auto bases(const Matroid& m) -> Result<std::vector<Elements>> {
    if (m.size() > kMostForAll) {
        return make_error<std::vector<Elements>>(MathError::overflow);
    }
    const auto rank = all_ranks(m);
    return those(m, [&](std::uint32_t mask) { return size_of(mask) == m.rank() && rank[mask] == m.rank(); });
}
auto circuits(const Matroid& m) -> Result<std::vector<Elements>> {
    if (m.size() > kMostForAll) {
        return make_error<std::vector<Elements>>(MathError::overflow);
    }
    const auto rank = all_ranks(m);
    return those(m, [&](std::uint32_t mask) {
        bool least = rank[mask] < size_of(mask);
        for (std::uint32_t rest = mask; least && rest != 0; rest &= rest - 1) {
            const std::uint32_t smaller = mask & ~(rest & -rest);
            least = rank[smaller] == size_of(smaller);
        }
        return least;
    });
}
auto flats(const Matroid& m) -> Result<std::vector<Elements>> {
    if (m.size() > kMostForAll) {
        return make_error<std::vector<Elements>>(MathError::overflow);
    }
    const auto rank = all_ranks(m);
    return those(m, [&](std::uint32_t mask) {
        return std::ranges::all_of(std::views::iota(std::size_t{0}, m.size()), [&](std::size_t x) { return (mask >> x & 1) != 0 || rank[mask | 1U << x] > rank[mask]; });
    });
}
auto tutte_polynomial(const Matroid& m) -> Result<std::vector<std::vector<BigInt>>> {
    using Table = std::vector<std::vector<BigInt>>;
    if (m.size() > kMostForAll) {
        return make_error<Table>(MathError::overflow);
    }
    const auto rank = all_ranks(m);
    // How many sets lack a of the rank and have b too many; then x - 1 and y - 1 are put in.
    std::vector<std::vector<std::int64_t>> count(m.rank() + 1, std::vector<std::int64_t>(m.size() - m.rank() + 1));
    for (std::uint32_t mask = 0; mask < 1U << m.size(); ++mask) {
        const std::size_t r = rank[mask];
        if (r > m.rank() || r > size_of(mask) || size_of(mask) - r > m.size() - m.rank()) {
            return make_error<Table>(MathError::domain_error);  // not a rank function
        }
        ++count.at(m.rank() - r).at(size_of(mask) - r);
    }
    // p(x) becomes p(x - 1) by repeated division with remainder.
    const auto shift = [](std::vector<std::int64_t>& p) {
        for (std::size_t first = 0; first < p.size(); ++first) {
            for (std::size_t i = p.size() - 1; i > first; --i) {
                p.at(i - 1) -= p[i];
            }
        }
    };
    std::ranges::for_each(count, shift);
    for (std::size_t j = 0; j < count.front().size(); ++j) {
        auto column = count | std::views::transform([&](const auto& row) { return row.at(j); }) | std::ranges::to<std::vector<std::int64_t>>();
        shift(column);
        for (auto&& [row, c] : std::views::zip(count, column)) {
            row.at(j) = c;
        }
    }
    Table out;
    for (const auto& row : count) {
        out.push_back(row | std::views::transform([](std::int64_t c) { return BigInt::from_i64(c); }) | std::ranges::to<std::vector<BigInt>>());
    }
    return out;
}

// ---- Algorithms --------------------------------------------------------------------------------

auto connected_components(const Matroid& m) -> std::vector<Elements> {
    // The circuits of a basis with one more element are enough to connect everything.
    Elements part = numbers(m.size());
    const auto basis = m.basis_of(part);
    for (std::size_t x = 0; basis && x < m.size(); ++x) {
        const auto circuit = std::ranges::contains(*basis, x) ? Result<Elements>{} : m.fundamental_circuit(*basis, x);
        if (circuit && !circuit->empty()) {
            std::set<std::size_t> joined;
            std::ranges::for_each(*circuit, [&](std::size_t y) { joined.insert(part.at(y)); });
            std::ranges::replace_if(part, [&](std::size_t p) { return joined.contains(p); }, *joined.begin());
        }
    }
    std::map<std::size_t, Elements> out;
    for (std::size_t x = 0; x < m.size(); ++x) {
        out[part[x]].push_back(x);
    }
    return out | std::views::values | std::ranges::to<std::vector<Elements>>();
}
auto heaviest_basis(const Matroid& m, std::span<const double> weights) -> Result<Elements> {
    if (weights.size() != m.size() || std::ranges::any_of(weights, [](double w) { return std::isnan(w); })) {
        return make_error<Elements>(MathError::domain_error);
    }
    Elements order = numbers(m.size());
    std::ranges::stable_sort(order, std::greater{}, [&](std::size_t x) { return weights[x]; });
    Result<Elements> out = Elements{};
    for (const std::size_t x : order) {
        out = out.and_then([&](const Elements& set) {
            const auto larger = with(set, x);
            return m.is_independent(larger).transform([&](bool fits) { return fits ? larger : set; });
        });
    }
    return out.transform([](Elements set) {
        std::ranges::sort(set);
        return set;
    });
}
auto matroid_intersection(const Matroid& a, const Matroid& b) -> Result<CommonIndependentSet> {
    if (a.size() != b.size()) {
        return make_error<CommonIndependentSet>(MathError::domain_error);
    }
    if (a.size() > kMostToIntersect) {
        return make_error<CommonIndependentSet>(MathError::overflow);
    }
    constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
    const std::size_t n = a.size();
    const auto independent = [](const Matroid& m, const Elements& set) { return m.is_independent(set).value_or(false); };
    CommonIndependentSet out;
    while (true) {
        Elements& now = out.set;
        const std::vector<bool> inside = [&] {
            std::vector<bool> s(n);
            std::ranges::for_each(now, [&](std::size_t x) { s[x] = true; });
            return s;
        }();
        // The shortest way from an element that fits into the first set to one that fits into the
        // second; between them elements are exchanged, in turn by the rules of the one and the other.
        std::vector<std::size_t> from(n, kNone);
        std::vector<bool> seen(n);
        Elements queue;
        for (std::size_t x = 0; x < n; ++x) {
            if (!inside[x] && independent(a, with(now, x))) {
                seen[x] = true;
                queue.push_back(x);
            }
        }
        std::size_t end = kNone;
        for (std::size_t next = 0; next < queue.size() && end == kNone; ++next) {
            const std::size_t x = queue[next];
            if (!inside[x] && independent(b, with(now, x))) {
                end = x;
                break;
            }
            for (std::size_t y = 0; y < n; ++y) {
                if (seen[y] || inside[x] == inside[y]) {
                    continue;
                }
                // Out of the set: y makes room for x in b. Into it: x makes room for y in a.
                if (inside[y] ? independent(b, with(without(now, y), x)) : independent(a, with(without(now, x), y))) {
                    seen[y] = true;
                    from[y] = x;
                    queue.push_back(y);
                }
            }
        }
        if (end == kNone) {
            std::ranges::sort(now);
            // The elements that are reached have a full rank in b, the others in a.
            for (std::size_t x = 0; x < n; ++x) {
                if (!seen[x]) {
                    out.witness.push_back(x);
                }
            }
            return out;
        }
        for (std::size_t x = end; x != kNone; x = from[x]) {
            now = inside[x] ? without(std::move(now), x) : with(std::move(now), x);
        }
    }
}
auto matroid_partition(std::span<const Matroid> all) -> Result<std::vector<Elements>> {
    using Sets = std::vector<Elements>;
    if (all.empty() || std::ranges::any_of(all, [&](const Matroid& m) { return m.size() != all.front().size(); })) {
        return make_error<Sets>(MathError::domain_error);
    }
    // A copy of every element for each matroid, of which one can be used.
    const std::size_t n = all.front().size();
    if (n > kMostToIntersect / all.size()) {
        return make_error<Sets>(MathError::overflow);
    }
    Result<Matroid> sum = uniform_matroid(0, 0);
    std::vector<Elements> copies(n);
    for (std::size_t i = 0; i < all.size(); ++i) {
        sum = sum.and_then([&](const Matroid& m) { return direct_sum(m, all[i]); });
        for (std::size_t x = 0; x < n; ++x) {
            copies[x].push_back(i * n + x);
        }
    }
    return sum.and_then([&](const Matroid& together) {
        return partition_matroid(n * all.size(), copies, std::vector<std::size_t>(n, 1)).and_then([&](const Matroid& once) { return matroid_intersection(together, once); });
    }).transform([&](const CommonIndependentSet& found) {
        Sets out(all.size());
        std::ranges::for_each(found.set, [&](std::size_t c) { out.at(c / n).push_back(c % n); });
        return out;
    });
}

}  // namespace nimblecas::matroids
