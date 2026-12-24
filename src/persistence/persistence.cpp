// nimblecas.persistence: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.persistence;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.homology;

namespace nimblecas::topology {
namespace {

auto number(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto quotient(const BigRational& a, const BigRational& b) -> BigRational {
    return a.divide(b).value_or(BigRational{});  // callers have b != 0
}
auto square(const BigRational& v) -> BigRational { return v.multiply(v); }
auto larger(const BigRational& a, const BigRational& b) -> const BigRational& {
    return a < b ? b : a;
}

auto without(const Simplex& s, std::size_t position) -> Simplex {
    Simplex out = s;
    out.erase(std::next(out.begin(), static_cast<std::ptrdiff_t>(position)));
    return out;
}

auto earlier(const FilteredSimplex& a, const FilteredSimplex& b) -> bool {
    if (a.value != b.value) {
        return a.value < b.value;
    }
    if (a.simplex.size() != b.simplex.size()) {
        return a.simplex.size() < b.simplex.size();
    }
    return a.simplex < b.simplex;
}

auto is_prime(std::uint32_t p) -> bool {
    if (p < 2 || p >= (1U << 31U)) {
        return false;
    }
    for (std::uint64_t d = 2; d * d <= p; ++d) {
        if (p % d == 0) {
            return false;
        }
    }
    return true;
}

// The complex of all sets of at most max_size vertices whose value exists and is within the
// limit. `value_of` must be monotone: a set that is refused has no accepted superset.
auto flag_filtration(
    std::size_t vertices, std::size_t max_size,
    const std::function<std::optional<BigRational>(const Simplex&, const BigRational&)>& value_of)
    -> Result<Filtration> {
    std::vector<FilteredSimplex> out;
    std::vector<FilteredSimplex> level;
    for (std::size_t v = 0; v < vertices; ++v) {
        if (const auto value = value_of({v}, BigRational{})) {
            level.push_back({{v}, *value});
        }
    }
    while (!level.empty()) {
        if (out.size() + level.size() > kMaxFilteredSimplices) {
            return make_error<Filtration>(MathError::not_implemented);
        }
        out.insert(out.end(), level.begin(), level.end());
        std::vector<FilteredSimplex> next;
        if (level.front().simplex.size() < max_size) {
            for (const FilteredSimplex& s : level) {
                for (std::size_t v = s.simplex.back() + 1; v < vertices; ++v) {
                    Simplex t = s.simplex;
                    t.push_back(v);
                    if (const auto value = value_of(t, s.value)) {
                        next.push_back({std::move(t), *value});
                    }
                }
                if (next.size() > kMaxFilteredSimplices) {
                    return make_error<Filtration>(MathError::not_implemented);
                }
            }
        }
        level = std::move(next);
    }
    return Filtration::make(std::move(out));
}

auto within(const BigRational& v, const std::optional<BigRational>& limit)
    -> std::optional<BigRational> {
    if (limit && *limit < v) {
        return std::nullopt;
    }
    return v;
}

// The squared radius of the smallest circle enclosing three points, from its squared sides.
auto enclosing(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> BigRational {
    const auto side = [](const PlanePoint& p, const PlanePoint& q) {
        return square(p.x.subtract(q.x)).add(square(p.y.subtract(q.y)));
    };
    std::array<BigRational, 3> s{side(a, b), side(b, c), side(a, c)};
    std::ranges::sort(s);
    // A right or obtuse angle: the longest side is a diameter.
    if (!(s[2] < s[0].add(s[1]))) {
        return quotient(s[2], number(4));
    }
    const BigRational cross = b.x.subtract(a.x).multiply(c.y.subtract(a.y)).subtract(
        b.y.subtract(a.y).multiply(c.x.subtract(a.x)));
    return quotient(s[0].multiply(s[1]).multiply(s[2]), number(4).multiply(square(cross)));
}

}  // namespace

// --- Filtrations -------------------------------------------------------------

auto Filtration::make(std::vector<FilteredSimplex> simplices) -> Result<Filtration> {
    if (simplices.size() > kMaxFilteredSimplices) {
        return make_error<Filtration>(MathError::not_implemented);
    }
    std::map<Simplex, BigRational> seen;
    for (FilteredSimplex& s : simplices) {
        std::ranges::sort(s.simplex);
        if (s.simplex.empty() || std::ranges::adjacent_find(s.simplex) != s.simplex.end() ||
            !seen.emplace(s.simplex, s.value).second) {
            return make_error<Filtration>(MathError::domain_error);
        }
    }
    for (const auto& [simplex, value] : seen) {
        for (std::size_t i = 0; simplex.size() > 1 && i < simplex.size(); ++i) {
            const auto face = seen.find(without(simplex, i));
            if (face == seen.end() || value < face->second) {
                return make_error<Filtration>(MathError::domain_error);
            }
        }
    }
    std::ranges::sort(simplices, earlier);
    Filtration out;
    out.simplices_ = std::move(simplices);
    return out;
}
auto Filtration::simplices() const -> std::span<const FilteredSimplex> { return simplices_; }
auto Filtration::complex_at(const BigRational& value) const -> Result<SimplicialComplex> {
    std::vector<Simplex> present;
    for (const FilteredSimplex& s : simplices_) {
        if (!(value < s.value)) {
            present.push_back(s.simplex);
        }
    }
    return SimplicialComplex::from_facets(std::move(present));
}

auto squared_distances(const std::vector<std::vector<BigRational>>& points)
    -> Result<DistanceMatrix> {
    DistanceMatrix out;
    for (const auto& a : points) {
        out.emplace_back();
        for (const auto& b : points) {
            if (a.size() != b.size()) {
                return make_error<DistanceMatrix>(MathError::domain_error);
            }
            BigRational sum;
            for (const auto [x, y] : std::views::zip(a, b)) {
                sum = sum.add(square(x.subtract(y)));
            }
            out.back().push_back(std::move(sum));
        }
    }
    return out;
}

auto vietoris_rips(const DistanceMatrix& distances, std::size_t max_dimension,
                   const std::optional<BigRational>& limit) -> Result<Filtration> {
    const std::size_t n = distances.size();
    if (!std::ranges::all_of(distances, [n](const auto& row) { return row.size() == n; })) {
        return make_error<Filtration>(MathError::domain_error);
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const BigRational& d = distances[i][j];
            if (d.sign() < 0 || d != distances[j][i] || (i == j && !d.is_zero())) {
                return make_error<Filtration>(MathError::domain_error);
            }
        }
    }
    const std::size_t size = std::min(max_dimension, kMaxSimplexSize - 1) + 1;
    return flag_filtration(n, size, [&](const Simplex& s, const BigRational& before) {
        BigRational value = before;
        for (const std::size_t v : s) {
            value = larger(value, distances[v][s.back()]);
        }
        return s.size() == 1 ? std::optional{value} : within(value, limit);
    });
}

auto cech_plane(const std::vector<PlanePoint>& points, std::size_t max_dimension,
                const std::optional<BigRational>& limit) -> Result<Filtration> {
    const std::size_t size = std::min(max_dimension, kMaxSimplexSize - 1) + 1;
    return flag_filtration(points.size(), size, [&](const Simplex& s, const BigRational& before) {
        // Only the pairs and triples with the new last vertex can raise the value.
        BigRational value = before;
        const PlanePoint& last = points[s.back()];
        for (std::size_t i = 0; i + 1 < s.size(); ++i) {
            const PlanePoint& a = points[s[i]];
            const BigRational edge =
                square(a.x.subtract(last.x)).add(square(a.y.subtract(last.y)));
            value = larger(value, quotient(edge, number(4)));
            for (std::size_t j = i + 1; j + 1 < s.size(); ++j) {
                value = larger(value, enclosing(a, points[s[j]], last));
            }
        }
        return s.size() == 1 ? std::optional{value} : within(value, limit);
    });
}

auto nerve(const std::vector<std::vector<std::size_t>>& sets, std::size_t max_dimension,
           const std::vector<BigRational>& appears) -> Result<Filtration> {
    std::vector<std::vector<std::size_t>> members = sets;
    for (auto& set : members) {
        std::ranges::sort(set);
        const auto repeated = std::ranges::unique(set);
        set.erase(repeated.begin(), repeated.end());
        if (!appears.empty() && !set.empty() && set.back() >= appears.size()) {
            return make_error<Filtration>(MathError::domain_error);
        }
    }
    const std::size_t size = std::min(max_dimension, kMaxSimplexSize - 1) + 1;
    return flag_filtration(
        sets.size(), size,
        [&](const Simplex& s, const BigRational&) -> std::optional<BigRational> {
            std::vector<std::size_t> common = members[s.front()];
            for (const std::size_t v : s) {
                std::vector<std::size_t> both;
                std::ranges::set_intersection(common, members[v], std::back_inserter(both));
                common = std::move(both);
            }
            std::optional<BigRational> value;
            for (const std::size_t point : common) {
                const BigRational time = appears.empty() ? BigRational{} : appears[point];
                if (!value || time < *value) {
                    value = time;
                }
            }
            return value;
        });
}

// --- Persistent homology -----------------------------------------------------

namespace {

using Column = std::map<std::size_t, std::uint64_t>;

auto add_column(Column& target, const Column& source, std::uint64_t factor, std::uint64_t p)
    -> void {
    for (const auto& [row, value] : source) {
        std::uint64_t& t = target[row];
        t = (t + factor * value) % p;
        if (t == 0) {
            target.erase(row);
        }
    }
}
auto inverse_mod(std::uint64_t a, std::uint64_t p) -> std::uint64_t {
    std::uint64_t result = 1;
    for (std::uint64_t e = p - 2; e > 0; e >>= 1U) {
        if (e % 2 == 1) {
            result = result * a % p;
        }
        a = a * a % p;
    }
    return result;
}
auto terms(const Column& c) -> std::vector<Term> {
    std::vector<Term> out;
    for (const auto& [row, value] : c) {
        out.push_back({row, static_cast<std::uint32_t>(value)});
    }
    return out;
}

}  // namespace

auto persistent_homology(const Filtration& filtration, std::uint32_t p)
    -> Result<std::vector<PersistencePair>> {
    if (!is_prime(p)) {
        return make_error<std::vector<PersistencePair>>(MathError::domain_error);
    }
    const auto simplices = filtration.simplices();
    const std::size_t n = simplices.size();
    std::map<Simplex, std::size_t> index;
    for (std::size_t i = 0; i < n; ++i) {
        index.emplace(simplices[i].simplex, i);
    }
    // reduced[j] is the boundary of chains[j]; owner[i] is the column whose last row is i.
    std::vector<Column> reduced(n);
    std::vector<Column> chains(n);
    std::vector<std::optional<std::size_t>> owner(n);
    for (std::size_t j = 0; j < n; ++j) {
        const Simplex& s = simplices[j].simplex;
        for (std::size_t i = 0; s.size() > 1 && i < s.size(); ++i) {
            reduced[j][index.at(without(s, i))] = i % 2 == 0 ? 1 : p - 1;
        }
        chains[j][j] = 1;
        while (!reduced[j].empty()) {
            const auto [low, value] = *reduced[j].rbegin();
            if (!owner[low]) {
                owner[low] = j;
                break;
            }
            const std::size_t other = *owner[low];
            const std::uint64_t pivot = reduced[other].rbegin()->second;
            const std::uint64_t factor = (p - value) * inverse_mod(pivot, p) % p;
            add_column(reduced[j], reduced[other], factor, p);
            add_column(chains[j], chains[other], factor, p);
        }
    }
    std::vector<PersistencePair> out;
    for (std::size_t i = 0; i < n; ++i) {
        const int dimension = static_cast<int>(simplices[i].simplex.size()) - 1;
        if (owner[i]) {
            out.push_back({dimension, i, owner[i], terms(reduced[*owner[i]])});
        } else if (reduced[i].empty()) {
            out.push_back({dimension, i, std::nullopt, terms(chains[i])});
        }
    }
    return out;
}

auto diagram(const Filtration& filtration, const std::vector<PersistencePair>& pairs,
             int dimension) -> Result<Diagram> {
    const auto simplices = filtration.simplices();
    Diagram out;
    for (const PersistencePair& pair : pairs) {
        if (pair.birth >= simplices.size() || (pair.death && *pair.death >= simplices.size())) {
            return make_error<Diagram>(MathError::domain_error);
        }
        if (pair.dimension != dimension) {
            continue;
        }
        DiagramPoint point{simplices[pair.birth].value, std::nullopt};
        if (pair.death) {
            point.death = simplices[*pair.death].value;
            if (*point.death == point.birth) {
                continue;
            }
        }
        out.push_back(std::move(point));
    }
    return out;
}

// --- Distances ---------------------------------------------------------------

namespace {

using Costs = std::vector<std::vector<BigRational>>;

struct Split {
    Diagram finite;
    std::vector<BigRational> forever;  // births of the classes that never die, in order
};
auto split(const Diagram& d) -> Result<Split> {
    Split out;
    for (const DiagramPoint& p : d) {
        if (!p.death) {
            out.forever.push_back(p.birth);
        } else if (*p.death < p.birth) {
            return make_error<Split>(MathError::domain_error);
        } else {
            out.finite.push_back(p);
        }
    }
    std::ranges::sort(out.forever);
    return out;
}

auto distance(const BigRational& a, const BigRational& b) -> BigRational {
    const BigRational d = a.subtract(b);
    return d.sign() < 0 ? d.negate() : d;
}

// Rows: the points of a, then a diagonal place for each of b. Columns: the other way round.
auto costs(const Diagram& a, const Diagram& b) -> Costs {
    const std::size_t n = a.size() + b.size();
    Costs out(n, std::vector<BigRational>(n));
    const auto to_diagonal = [](const DiagramPoint& p) {
        return quotient(p.death->subtract(p.birth), number(2));
    };
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const bool point_a = i < a.size();
            const bool point_b = j < b.size();
            if (point_a && point_b) {
                out[i][j] = larger(distance(a[i].birth, b[j].birth),
                                   distance(*a[i].death, *b[j].death));
            } else if (point_a) {
                out[i][j] = to_diagonal(a[i]);
            } else if (point_b) {
                out[i][j] = to_diagonal(b[j]);
            }
        }
    }
    return out;
}

// Whether a perfect matching uses only costs within `bound` (augmenting paths).
auto matchable(const Costs& c, const BigRational& bound) -> bool {
    const std::size_t n = c.size();
    std::vector<std::optional<std::size_t>> holder(n);
    std::vector<bool> visited;
    const auto augment = [&](this const auto& self, std::size_t row) -> bool {
        for (std::size_t j = 0; j < n; ++j) {
            if (visited[j] || bound < c[row][j]) {
                continue;
            }
            visited[j] = true;
            if (!holder[j] || self(*holder[j])) {
                holder[j] = row;
                return true;
            }
        }
        return false;
    };
    for (std::size_t i = 0; i < n; ++i) {
        visited.assign(n, false);
        if (!augment(i)) {
            return false;
        }
    }
    return true;
}

// The least total cost of a perfect matching: the Hungarian method with potentials. Rows and
// columns are numbered from 1, 0 standing for "none".
auto assignment(const Costs& c) -> BigRational {
    const std::size_t n = c.size();
    Costs a(n + 1, std::vector<BigRational>(n + 1));
    for (std::size_t i = 0; i < n; ++i) {
        std::ranges::copy(c[i], std::next(a.at(i + 1).begin()));
    }
    std::vector<BigRational> u(n + 1);
    std::vector<BigRational> v(n + 1);
    std::vector<std::size_t> match(n + 1, 0);  // the row of each column
    std::vector<std::size_t> way(n + 1, 0);
    for (std::size_t i = 1; i <= n; ++i) {
        match[0] = i;
        std::size_t j0 = 0;
        std::vector<std::optional<BigRational>> slack(n + 1);
        std::vector<bool> used(n + 1, false);
        do {
            used[j0] = true;
            const std::size_t i0 = match[j0];
            std::optional<BigRational> delta;
            std::size_t j1 = 0;
            for (std::size_t j = 1; j <= n; ++j) {
                if (used[j]) {
                    continue;
                }
                const BigRational current = a[i0][j].subtract(u[i0]).subtract(v[j]);
                if (!slack[j] || current < *slack[j]) {
                    slack[j] = current;
                    way[j] = j0;
                }
                if (!delta || *slack[j] < *delta) {
                    delta = slack[j];
                    j1 = j;
                }
            }
            for (std::size_t j = 0; j <= n; ++j) {
                if (used[j]) {
                    u[match[j]] = u[match[j]].add(*delta);
                    v[j] = v[j].subtract(*delta);
                } else if (slack[j]) {
                    slack[j] = slack[j]->subtract(*delta);
                }
            }
            j0 = j1;
        } while (match[j0] != 0);
        do {
            const std::size_t j1 = way[j0];
            match[j0] = match[j1];
            j0 = j1;
        } while (j0 != 0);
    }
    BigRational total;
    for (std::size_t j = 1; j <= n; ++j) {
        total = total.add(a[match[j]][j]);
    }
    return total;
}

struct Problem {
    Costs matrix;
    std::vector<BigRational> forever;  // the distances of the matched infinite classes
};
auto prepare(const Diagram& a, const Diagram& b) -> Result<std::optional<Problem>> {
    using Out = std::optional<Problem>;
    if (a.size() > kMaxDiagramPoints || b.size() > kMaxDiagramPoints - a.size()) {
        return make_error<Out>(MathError::not_implemented);
    }
    const auto x = split(a);
    const auto y = split(b);
    if (!x || !y) {
        return make_error<Out>(MathError::domain_error);
    }
    if (x->forever.size() != y->forever.size()) {
        return Out{};
    }
    // Matching the births in order is optimal on a line for every convex cost.
    Problem out{costs(x->finite, y->finite), {}};
    for (const auto [s, t] : std::views::zip(x->forever, y->forever)) {
        out.forever.push_back(distance(s, t));
    }
    return Out{std::move(out)};
}

}  // namespace

auto bottleneck_distance(const Diagram& a, const Diagram& b)
    -> Result<std::optional<BigRational>> {
    using Out = std::optional<BigRational>;
    return prepare(a, b).and_then([&](const auto& problem) -> Result<Out> {
        if (!problem) {
            return Out{};
        }
        const Costs& c = problem->matrix;
        std::vector<BigRational> values{BigRational{}};
        for (const auto& row : c) {
            values.insert(values.end(), row.begin(), row.end());
        }
        std::ranges::sort(values);
        const auto first = std::ranges::partition_point(
            values, [&](const BigRational& v) { return !matchable(c, v); });
        BigRational out = first == values.end() ? BigRational{} : *first;
        for (const BigRational& d : problem->forever) {
            out = larger(out, d);
        }
        return Out{std::move(out)};
    });
}

auto wasserstein_power(const Diagram& a, const Diagram& b, std::uint32_t q)
    -> Result<std::optional<BigRational>> {
    using Out = std::optional<BigRational>;
    if (q < 1 || q > 8) {
        return make_error<Out>(MathError::domain_error);
    }
    return prepare(a, b).and_then([&](auto problem) -> Result<Out> {
        if (!problem) {
            return Out{};
        }
        const auto raise = [q](const BigRational& v) { return v.pow(q).value_or(BigRational{}); };
        for (auto& row : problem->matrix) {
            for (BigRational& v : row) {
                v = raise(v);
            }
        }
        BigRational out = assignment(problem->matrix);
        for (const BigRational& d : problem->forever) {
            out = out.add(raise(d));
        }
        return Out{std::move(out)};
    });
}

// --- Discrete Morse theory ---------------------------------------------------

auto morse_reduction(const SimplicialComplex& k) -> Result<MorseReduction> {
    // Cells are numbered through the dimensions.
    std::vector<Simplex> cells;
    std::vector<std::size_t> start;
    for (int d = 0; d <= k.dimension(); ++d) {
        start.push_back(cells.size());
        std::ranges::copy(k.faces(d), std::back_inserter(cells));
    }
    const std::size_t n = cells.size();
    std::vector<std::vector<std::size_t>> faces(n);  // in the order of the removed vertex
    std::vector<std::vector<std::size_t>> cofaces(n);
    for (std::size_t c = 0; c < n; ++c) {
        for (std::size_t i = 0; cells[c].size() > 1 && i < cells[c].size(); ++i) {
            const Simplex face = without(cells[c], i);
            const auto at = k.index_of(face);
            if (!at) {
                return make_error<MorseReduction>(MathError::domain_error);
            }
            const std::size_t f = start.at(face.size() - 1) + *at;
            faces[c].push_back(f);
            cofaces[f].push_back(c);
        }
    }
    std::vector<std::size_t> left(n);  // faces not yet removed
    std::vector<bool> gone(n, false);
    std::vector<std::size_t> order(n, 0);
    std::vector<std::optional<std::size_t>> up(n);  // the coface a cell is matched with
    std::vector<bool> down(n, false);
    std::deque<std::size_t> ready;
    for (std::size_t c = 0; c < n; ++c) {
        left[c] = faces[c].size();
        if (left[c] == 1) {
            ready.push_back(c);
        }
    }
    std::size_t clock = 0;
    const auto remove = [&](std::size_t c) {
        gone[c] = true;
        order[c] = clock++;
        for (const std::size_t above : cofaces[c]) {
            if (--left[above] == 1 && !gone[above]) {
                ready.push_back(above);
            }
        }
    };
    MorseReduction out;
    std::vector<std::vector<std::size_t>> critical(start.size());
    std::size_t next = 0;
    while (true) {
        if (!ready.empty()) {
            const std::size_t c = ready.front();
            ready.pop_front();
            if (gone[c] || left[c] != 1) {
                continue;
            }
            const auto face = std::ranges::find_if(faces[c], [&](std::size_t f) { return !gone[f]; });
            up[*face] = c;
            down[c] = true;
            out.matched.emplace_back(cells[*face], cells[c]);
            remove(*face);
            remove(c);
            continue;
        }
        while (next < n && gone[next]) {
            ++next;
        }
        if (next == n) {
            break;
        }
        // All its faces are gone, the lower dimensions being exhausted.
        critical.at(cells[next].size() - 1).push_back(next);
        remove(next);
    }

    // The boundary in the Morse complex: replace each cell matched upwards by the rest of the
    // boundary of its partner, latest first; drop the cells matched downwards.
    const auto incidence = [&](std::size_t c, std::size_t face) {
        const auto at = std::ranges::find(faces[c], face);
        return std::distance(faces[c].begin(), at) % 2 == 0 ? 1 : -1;
    };
    std::vector<std::size_t> counts;
    for (const auto& level : critical) {
        if (level.size() > kMaxMatrixSize) {
            return make_error<MorseReduction>(MathError::not_implemented);
        }
        counts.push_back(level.size());
        out.critical.emplace_back();
        for (const std::size_t c : level) {
            out.critical.back().push_back(cells[c]);
        }
    }
    while (!counts.empty() && counts.back() == 0) {
        counts.pop_back();
        critical.pop_back();
        out.critical.pop_back();
    }
    std::vector<IntMatrix> boundaries;
    for (std::size_t d = 1; d < counts.size(); ++d) {
        IntMatrix m = IntMatrix::zero(counts.at(d - 1), counts[d]);
        for (std::size_t column = 0; column < critical[d].size(); ++column) {
            std::map<std::size_t, BigInt> chain;
            std::set<std::pair<std::size_t, std::size_t>> pending;  // (order, cell) matched up
            const auto add = [&](std::size_t cell, const BigInt& value) {
                BigInt& t = chain[cell];
                t = t + value;
                if (up[cell]) {
                    pending.emplace(order[cell], cell);
                }
            };
            const std::size_t top = critical[d][column];
            for (const std::size_t f : faces[top]) {
                add(f, BigInt::from_i64(incidence(top, f)));
            }
            while (!pending.empty()) {
                const std::size_t cell = std::prev(pending.end())->second;
                pending.erase(std::prev(pending.end()));
                const BigInt value = chain[cell];
                if (value.is_zero()) {
                    continue;
                }
                const std::size_t partner = *up[cell];
                const BigInt factor = value * BigInt::from_i64(-incidence(partner, cell));
                chain[cell] = BigInt{};
                for (const std::size_t f : faces[partner]) {
                    if (f != cell) {
                        add(f, factor * BigInt::from_i64(incidence(partner, f)));
                    }
                }
            }
            for (const auto [row, c] : std::views::enumerate(critical.at(d - 1))) {
                if (const auto at = chain.find(c); at != chain.end()) {
                    m.data.at(static_cast<std::size_t>(row)).at(column) = at->second;
                }
            }
        }
        boundaries.push_back(std::move(m));
    }
    return ChainComplex::make(std::move(counts), std::move(boundaries)).and_then([&](auto complex) -> Result<MorseReduction> {
        out.complex = std::move(complex);
        return std::move(out);
    });
}

// --- Simplicial maps ---------------------------------------------------------

namespace {

// The image simplex in increasing order and the sign of the sorting, or no value when two
// vertices meet.
struct Image {
    Simplex simplex;
    int sign;
};
auto image_of(const SimplicialComplex& k, const VertexMap& images, const Simplex& s) -> Image {
    Simplex t;
    for (const std::size_t v : s) {
        t.push_back(images[k.index_of({v}).value_or(0)]);
    }
    int sign = 1;
    for (std::size_t i = 0; i < t.size(); ++i) {
        for (std::size_t j = i + 1; j < t.size(); ++j) {
            if (t[j] < t[i]) {
                sign = -sign;
            }
        }
    }
    std::ranges::sort(t);
    const auto repeated = std::ranges::unique(t);
    if (!repeated.empty()) {
        sign = 0;
        t.erase(repeated.begin(), repeated.end());
    }
    return {std::move(t), sign};
}
auto simplicial(const SimplicialComplex& k, const SimplicialComplex& l, const VertexMap& images)
    -> bool {
    return images.size() == k.faces(0).size() &&
           std::ranges::all_of(k.facets(), [&](const Simplex& s) {
               return l.index_of(image_of(k, images, s).simplex).has_value();
           });
}

}  // namespace

auto chain_map(const SimplicialComplex& k, const SimplicialComplex& l, const VertexMap& images,
               int n) -> Result<IntMatrix> {
    if (!simplicial(k, l, images)) {
        return make_error<IntMatrix>(MathError::domain_error);
    }
    const auto from = k.faces(n);
    const auto to = l.faces(n);
    if (from.size() > kMaxMatrixSize || to.size() > kMaxMatrixSize) {
        return make_error<IntMatrix>(MathError::not_implemented);
    }
    IntMatrix out = IntMatrix::zero(to.size(), from.size());
    for (std::size_t c = 0; c < from.size(); ++c) {
        const auto [simplex, sign] = image_of(k, images, from[c]);
        if (sign != 0) {
            if (const auto row = l.index_of(simplex)) {
                out.data.at(*row).at(c) = BigInt::from_i64(sign);
            }
        }
    }
    return out;
}

auto lefschetz_number(const SimplicialComplex& k, const VertexMap& images) -> Result<BigInt> {
    if (!simplicial(k, k, images)) {
        return make_error<BigInt>(MathError::domain_error);
    }
    std::int64_t trace = 0;
    for (int d = 0; d <= k.dimension(); ++d) {
        for (const Simplex& s : k.faces(d)) {
            const auto [simplex, sign] = image_of(k, images, s);
            if (simplex == s) {
                trace += d % 2 == 0 ? sign : -sign;
            }
        }
    }
    return BigInt::from_i64(trace);
}

auto simplicial_degree(const SimplicialComplex& k, const SimplicialComplex& l,
                       const VertexMap& images) -> Result<BigInt> {
    const auto from = examine_pseudomanifold(k);
    const auto to = examine_pseudomanifold(l);
    if (!from.closed || !from.orientable || !to.closed || !to.orientable ||
        k.dimension() != l.dimension() || k.dimension() < 1 || !simplicial(k, l, images)) {
        return make_error<BigInt>(MathError::domain_error);
    }
    // The coefficient of one facet of l in the image of the fundamental cycle.
    const Simplex& target = l.faces(l.dimension()).front();
    std::int64_t sum = 0;
    for (const auto [s, orientation] : std::views::zip(k.faces(k.dimension()), from.orientation)) {
        const auto [simplex, sign] = image_of(k, images, s);
        if (sign != 0 && simplex == target) {
            sum += sign * orientation;
        }
    }
    return BigInt::from_i64(sum * to.orientation.front());
}

namespace {

using Vector = std::vector<BigInt>;

// The unique solution of the augmented integer system `rows` as numerators over one positive
// denominator, or none. Fraction-free Gauss-Jordan elimination (Bareiss): every division is
// exact, and no greatest common divisor is taken.
struct Solution {
    Vector numerators;
    BigInt denominator;
};
auto solve(std::vector<Vector> rows, std::size_t unknowns) -> std::optional<Solution> {
    std::size_t done = 0;
    BigInt previous = BigInt::from_i64(1);
    for (std::size_t c = 0; c < unknowns; ++c) {
        std::size_t found = done;
        while (found < rows.size() && rows[found][c].is_zero()) {
            ++found;
        }
        if (found == rows.size()) {
            return std::nullopt;  // underdetermined
        }
        std::swap(rows[done], rows[found]);
        const BigInt pivot = rows[done][c];
        for (std::size_t i = 0; i < rows.size(); ++i) {
            if (i == done) {
                continue;
            }
            const BigInt factor = rows[i][c];
            for (auto [t, s] : std::views::zip(rows[i], rows[done])) {
                t = (pivot * t - factor * s).divide(previous).value_or(BigInt{});
            }
        }
        previous = pivot;
        ++done;
    }
    for (std::size_t i = done; i < rows.size(); ++i) {
        if (!rows[i].back().is_zero()) {
            return std::nullopt;  // inconsistent
        }
    }
    Solution out{{}, previous.abs()};
    for (std::size_t i = 0; i < unknowns; ++i) {
        out.numerators.push_back(previous.sign() < 0 ? rows[i].back().negate() : rows[i].back());
    }
    return out;
}
auto nonnegative(const Vector& v) -> bool {
    return std::ranges::all_of(v, [](const BigInt& x) { return x.sign() >= 0; });
}

// Integer coordinates of the points, all scaled by one positive factor, which leaves the
// directions unchanged.
using Points = std::vector<Vector>;
auto integral(const std::vector<std::vector<BigRational>>& points) -> Points {
    BigInt scale = BigInt::from_i64(1);
    for (const auto& p : points) {
        for (const BigRational& x : p) {
            const BigInt g = BigInt::gcd(scale, x.denominator());
            scale = scale * x.denominator().divide(g).value_or(BigInt{});
        }
    }
    Points out;
    for (const auto& p : points) {
        out.emplace_back();
        for (const BigRational& x : p) {
            out.back().push_back(x.numerator() * scale.divide(x.denominator()).value_or(BigInt{}));
        }
    }
    return out;
}

// Whether 0 lies in the convex hull of the points: by Caratheodory, in that of an affinely
// independent subset.
auto contains_origin(const Points& points) -> bool {
    const std::size_t space = points.front().size();
    for (std::uint64_t mask = 1; mask < (std::uint64_t{1} << points.size()); ++mask) {
        std::vector<std::size_t> chosen;
        for (std::size_t j = 0; j < points.size(); ++j) {
            if ((mask >> j) % 2 == 1) {
                chosen.push_back(j);
            }
        }
        std::vector<Vector> rows(space + 1);
        for (const std::size_t j : chosen) {
            for (std::size_t i = 0; i < space; ++i) {
                rows[i].push_back(points[j][i]);
            }
            rows.back().push_back(BigInt::from_i64(1));
        }
        for (std::size_t i = 0; i < space; ++i) {
            rows[i].push_back(BigInt{});
        }
        rows.back().push_back(BigInt::from_i64(1));
        const auto weights = solve(std::move(rows), chosen.size());
        if (weights && nonnegative(weights->numerators)) {
            return true;
        }
    }
    return false;
}

// The vertices j of a simplex that have positive weight somewhere in the region
// { x in the simplex : row(x) <= 0 for every row }, rows[i][j] being row i at vertex j.
// The region is a polytope, so its vertices show this.
auto support_of_region(const std::vector<Vector>& rows, std::size_t count) -> std::vector<bool> {
    std::vector<bool> out(count, false);
    for (std::uint64_t mask = 1; mask < (std::uint64_t{1} << count); ++mask) {
        std::vector<std::size_t> chosen;
        for (std::size_t j = 0; j < count; ++j) {
            if ((mask >> j) % 2 == 1) {
                chosen.push_back(j);
            }
        }
        const std::size_t tight = chosen.size() - 1;
        // A subset whose vertices are all known to occur can tell nothing new.
        if (tight > rows.size() ||
            std::ranges::all_of(chosen, [&](std::size_t j) { return out[j]; })) {
            continue;
        }
        for (std::uint64_t which = 0; which < (std::uint64_t{1} << rows.size()); ++which) {
            if (static_cast<std::size_t>(std::popcount(which)) != tight) {
                continue;
            }
            std::vector<Vector> system;
            for (std::size_t i = 0; i < rows.size(); ++i) {
                if ((which >> i) % 2 == 1) {
                    system.emplace_back();
                    for (const std::size_t j : chosen) {
                        system.back().push_back(rows[i][j]);
                    }
                    system.back().push_back(BigInt{});
                }
            }
            system.emplace_back(chosen.size() + 1, BigInt::from_i64(1));
            const auto weights = solve(std::move(system), chosen.size());
            if (!weights || !nonnegative(weights->numerators)) {
                continue;
            }
            const bool inside = std::ranges::all_of(rows, [&](const Vector& row) {
                BigInt value;
                for (const auto [w, j] : std::views::zip(weights->numerators, chosen)) {
                    value = value + w * row[j];
                }
                return value.sign() <= 0;
            });
            if (inside) {
                for (const auto [w, j] : std::views::zip(weights->numerators, chosen)) {
                    if (w.sign() > 0) {
                        out[j] = true;
                    }
                }
            }
        }
    }
    return out;
}

// For each vertex of k the first vertex of the sphere whose open star holds the image of its
// open star, or none.
auto star_images(const SimplicialComplex& k, const Points& points, std::size_t n)
    -> std::optional<VertexMap> {
    const std::size_t targets = n + 2;
    std::vector<std::vector<bool>> allowed(k.faces(0).size(), std::vector<bool>(targets, true));
    for (const Simplex& s : k.facets()) {
        // Barycentric coordinates of the direction, up to a positive factor and a constant:
        // the n + 1 coordinates of g(x), and minus their sum.
        std::vector<Vector> coordinates(targets);
        std::vector<std::size_t> vertex;
        for (const std::size_t v : s) {
            vertex.push_back(k.index_of({v}).value_or(0));
            BigInt sum;
            for (std::size_t i = 0; i <= n; ++i) {
                coordinates[i].push_back(points[vertex.back()][i]);
                sum = sum + points[vertex.back()][i];
            }
            coordinates.back().push_back(sum.negate());
        }
        // The point at direction d lies in the open star of w unless d_w is a least coordinate.
        for (std::size_t w = 0; w < targets; ++w) {
            if (std::ranges::none_of(vertex, [&](std::size_t v) { return allowed[v][w]; })) {
                continue;
            }
            std::vector<Vector> rows;
            for (std::size_t i = 0; i < targets; ++i) {
                if (i == w) {
                    continue;
                }
                rows.emplace_back();
                for (const auto [a, b] : std::views::zip(coordinates[w], coordinates[i])) {
                    rows.back().push_back(a - b);
                }
            }
            // A coordinate below d_w at every vertex is below it everywhere: nothing fails. This
            // settles most cases once the simplices are small.
            if (std::ranges::any_of(rows, [](const auto& row) {
                    return std::ranges::all_of(row, [](const BigInt& v) { return v.sign() > 0; });
                })) {
                continue;
            }
            const auto bad = support_of_region(rows, s.size());
            for (const auto [v, fails] : std::views::zip(vertex, bad)) {
                if (fails) {
                    allowed[v][w] = false;
                }
            }
        }
    }
    VertexMap out;
    for (const auto& choices : allowed) {
        const auto it = std::ranges::find(choices, true);
        if (it == choices.end()) {
            return std::nullopt;
        }
        out.push_back(static_cast<std::size_t>(std::distance(choices.begin(), it)));
    }
    return out;
}

}  // namespace

auto sphere_approximation(const SimplicialComplex& k,
                          const std::vector<std::vector<BigRational>>& points, std::size_t n,
                          std::size_t max_subdivisions) -> Result<SphereApproximation> {
    using Out = SphereApproximation;
    if (n > 5 || k.dimension() > 5) {
        return make_error<Out>(MathError::not_implemented);
    }
    if (points.size() != k.faces(0).size() || k.dimension() < 0 ||
        !std::ranges::all_of(points, [n](const auto& p) { return p.size() == n + 1; })) {
        return make_error<Out>(MathError::domain_error);
    }
    Points current = integral(points);
    for (const Simplex& s : k.facets()) {
        Points corners;
        for (const std::size_t v : s) {
            corners.push_back(current[k.index_of({v}).value_or(0)]);
        }
        if (contains_origin(corners)) {
            return make_error<Out>(MathError::domain_error);
        }
    }
    SimplicialComplex domain = k;
    // Every barycentre of at most 6 integer points scaled by 60 is an integer point.
    const BigInt scale = BigInt::from_i64(60);
    return try_find_first(std::views::iota(0UZ), [&](std::size_t step) -> Result<std::optional<Out>> {
        if (const auto images = star_images(domain, current, n)) {
            return Out{std::move(domain), *images, step};
        }
        if (step == max_subdivisions) {
            return make_error<std::optional<Out>>(MathError::not_converged);
        }
        return barycentric_subdivision(domain).and_then([&](auto finer) -> Result<std::optional<Out>> {
            Points next;
            for (const Simplex& carrier : finer.carrier) {
                Vector mean(n + 1);
                for (const std::size_t v : carrier) {
                    const auto& p = current[domain.index_of({v}).value_or(0)];
                    for (auto [t, x] : std::views::zip(mean, p)) {
                        t = t + x;
                    }
                }
                const BigInt count = BigInt::from_i64(static_cast<std::int64_t>(carrier.size()));
                for (BigInt& t : mean) {
                    t = (t * scale).divide(count).value_or(BigInt{});
                }
                next.push_back(std::move(mean));
            }
            current = std::move(next);
            domain = std::move(finer.complex);
            return {};
        });
    }).and_then([&](auto decided) -> Result<Out> { return *std::move(decided); });
}

auto sphere_map_degree(const SimplicialComplex& k,
                       const std::vector<std::vector<BigRational>>& points, std::size_t n,
                       std::size_t max_subdivisions) -> Result<BigInt> {
    const auto report = examine_pseudomanifold(k);
    if (n < 1 || !report.closed || !report.orientable || k.dimension() != static_cast<int>(n)) {
        return make_error<BigInt>(MathError::domain_error);
    }
    return sphere_approximation(k, points, n, max_subdivisions).and_then([&](const auto& approximation) -> Result<BigInt> {
        return sphere(n).and_then([&](const auto& target) { return simplicial_degree(approximation.domain, target, approximation.images); }).and_then([&](auto degree) -> Result<BigInt> {
            // Subdivision renumbers the vertices but keeps the orientation: the first facet of the
            // subdivision is the flag v0, v0 v1, .. of the first facet of k, which has its sign, and
            // examine_pseudomanifold makes both positive.
            // sphere(n) with its first facet positive is oriented as the boundary of a ball in R^(n+1):
            // both that facet's coefficient in the boundary of the simplex and the orientation of the
            // simplex against R^(n+1) are (-1)^(n+1).
            return degree;
        });
    });
}

}  // namespace nimblecas::topology
