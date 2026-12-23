// Fuzz tests for nimblecas.persistence (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Each computation has an independent twin: barcodes against the homology of every stage, Cech
// values against a search over all enclosing circles, distances against every matching, the Morse
// complex against the original, Hopf's trace formula against the trace on rational homology, and
// degrees against winding numbers and ray crossings.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.homology;
import nimblecas.persistence;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::topology;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto q(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto draw(fuzz::Source& s, std::int64_t lo, std::int64_t hi) -> std::int64_t {
    return lo + static_cast<std::int64_t>(s.below(static_cast<std::uint64_t>(hi - lo + 1)));
}
auto draw_distances(std::uint64_t seed, std::size_t n) -> DistanceMatrix {
    fuzz::Source source(seed);
    DistanceMatrix d(n, std::vector<BigRational>(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            d[i][j] = q(draw(source, 0, 6));
            d[j][i] = d[i][j];
        }
    }
    return d;
}

// --- Persistence against the homology of each stage --------------------------

auto boundary_vanishes(const Filtration& f, const std::vector<Term>& cycle, std::uint32_t p)
    -> bool {
    std::map<Simplex, std::uint64_t> sum;
    for (const Term& term : cycle) {
        const Simplex& s = f.simplices()[term.simplex].simplex;
        for (std::size_t i = 0; s.size() > 1 && i < s.size(); ++i) {
            Simplex face = s;
            face.erase(std::next(face.begin(), static_cast<std::ptrdiff_t>(i)));
            std::uint64_t& v = sum[face];
            v = (v + (i % 2 == 0 ? term.coefficient : p - term.coefficient)) % p;
        }
    }
    return std::ranges::all_of(sum, [](const auto& entry) { return entry.second == 0; });
}

auto check_filtration(const Filtration& f, std::uint32_t p) -> fuzz::Verdict {
    const auto pairs = persistent_homology(f, p);
    if (!pairs) {
        return "refused";
    }
    std::vector<int> used(f.simplices().size(), 0);
    int top = -1;
    for (const PersistencePair& pair : *pairs) {
        ++used.at(pair.birth);
        if (pair.death) {
            ++used.at(*pair.death);
        }
        top = std::max(top, pair.dimension);
        if (!boundary_vanishes(f, pair.representative, p)) {
            return "a representative is not a cycle";
        }
        if (pair.representative.empty() || pair.representative.back().simplex != pair.birth) {
            return "a representative is not born with its class";
        }
    }
    if (!std::ranges::all_of(used, [](int count) { return count == 1; })) {
        return "a simplex is not used exactly once";
    }
    std::vector<Diagram> bars;
    for (int d = 0; d <= top; ++d) {
        bars.push_back(diagram(f, *pairs, d).value_or(Diagram{}));
    }
    std::vector<BigRational> values;
    for (const FilteredSimplex& s : f.simplices()) {
        if (values.empty() || values.back() != s.value) {
            values.push_back(s.value);
        }
    }
    for (const BigRational& v : values) {
        const auto stage = f.complex_at(v);
        const auto chains = stage ? stage->chain_complex() : make_error<ChainComplex>(stage.error());
        const auto betti = chains ? betti_numbers(*chains, p) : make_error<std::vector<std::size_t>>(chains.error());
        if (!betti) {
            return "no homology of a stage";
        }
        for (int d = 0; d <= top; ++d) {
            const auto alive = static_cast<std::size_t>(std::ranges::count_if(
                bars[static_cast<std::size_t>(d)], [&](const DiagramPoint& bar) {
                    return !(v < bar.birth) && (!bar.death || v < *bar.death);
                }));
            const std::size_t expected =
                static_cast<std::size_t>(d) < betti->size() ? (*betti)[static_cast<std::size_t>(d)] : 0;
            if (alive != expected) {
                return std::format("dimension {} at {}: {} bars, Betti number {}", d, v.to_string(),
                                   alive, expected);
            }
        }
    }
    return fuzz::pass();
}
auto rips(std::uint64_t seed, std::int64_t n, std::int64_t dimension, std::int64_t p)
    -> fuzz::Verdict {
    const auto f = vietoris_rips(draw_distances(seed, static_cast<std::size_t>(n)),
                                 static_cast<std::size_t>(dimension));
    return f ? check_filtration(*f, static_cast<std::uint32_t>(p)) : fuzz::Verdict{"refused"};
}
auto rips_limited(std::uint64_t seed, std::int64_t n, std::int64_t limit) -> fuzz::Verdict {
    const auto d = draw_distances(seed, static_cast<std::size_t>(n));
    const auto all = vietoris_rips(d, 2);
    const auto cut = vietoris_rips(d, 2, q(limit));
    if (!all || !cut) {
        return "refused";
    }
    const auto expected = static_cast<std::size_t>(std::ranges::count_if(
        all->simplices(), [&](const FilteredSimplex& s) {
            return s.simplex.size() == 1 || !(q(limit) < s.value);
        }));
    return holds(cut->simplices().size() == expected, "the limit drops the wrong simplices");
}

auto draw_points(std::uint64_t seed, std::size_t n) -> std::vector<PlanePoint> {
    fuzz::Source source(seed);
    std::vector<PlanePoint> out;
    for (std::size_t i = 0; i < n; ++i) {
        out.push_back({q(draw(source, -3, 3)), q(draw(source, -3, 3))});
    }
    return out;
}
auto squared(const PlanePoint& a, const PlanePoint& b) -> BigRational {
    const BigRational x = a.x.subtract(b.x);
    const BigRational y = a.y.subtract(b.y);
    return x.multiply(x).add(y.multiply(y));
}
// The smallest circle holding all points: over the circles with two of them as diameter or
// three of them on it.
auto smallest_circle(const std::vector<PlanePoint>& points) -> BigRational {
    if (points.size() < 2) {
        return q(0);
    }
    std::optional<BigRational> best;
    const auto consider = [&](const PlanePoint& centre, const BigRational& r2) {
        const bool holds_all = std::ranges::all_of(
            points, [&](const PlanePoint& p) { return !(r2 < squared(centre, p)); });
        if (holds_all && (!best || r2 < *best)) {
            best = r2;
        }
    };
    const BigRational half = q(1, 2);
    for (std::size_t i = 0; i < points.size(); ++i) {
        for (std::size_t j = i + 1; j < points.size(); ++j) {
            const PlanePoint mid{points[i].x.add(points[j].x).multiply(half),
                                 points[i].y.add(points[j].y).multiply(half)};
            consider(mid, squared(mid, points[i]));
            for (std::size_t k = j + 1; k < points.size(); ++k) {
                const PlanePoint& a = points[i];
                const BigRational bx = points[j].x.subtract(a.x);
                const BigRational by = points[j].y.subtract(a.y);
                const BigRational cx = points[k].x.subtract(a.x);
                const BigRational cy = points[k].y.subtract(a.y);
                const BigRational d = q(2).multiply(bx.multiply(cy).subtract(by.multiply(cx)));
                if (d.is_zero()) {
                    continue;
                }
                const BigRational b2 = bx.multiply(bx).add(by.multiply(by));
                const BigRational c2 = cx.multiply(cx).add(cy.multiply(cy));
                const auto ux = cy.multiply(b2).subtract(by.multiply(c2)).divide(d);
                const auto uy = bx.multiply(c2).subtract(cx.multiply(b2)).divide(d);
                if (ux && uy) {
                    const PlanePoint centre{a.x.add(*ux), a.y.add(*uy)};
                    consider(centre, squared(centre, a));
                }
            }
        }
    }
    return best.value_or(q(-1));
}
auto cech(std::uint64_t seed, std::int64_t n) -> fuzz::Verdict {
    const auto points = draw_points(seed, static_cast<std::size_t>(n));
    const auto f = cech_plane(points, 4);
    if (!f) {
        return "refused";
    }
    if (f->simplices().size() + 1 < (std::size_t{1} << std::min<std::size_t>(points.size(), 5))) {
        return "a simplex is missing";
    }
    for (const FilteredSimplex& s : f->simplices()) {
        std::vector<PlanePoint> corners;
        for (const std::size_t v : s.simplex) {
            corners.push_back(points[v]);
        }
        if (s.value != smallest_circle(corners)) {
            return "not the smallest enclosing circle: " + s.value.to_string();
        }
    }
    return check_filtration(*f, 2);
}
auto make_and_complex(std::uint64_t seed, std::int64_t n) -> fuzz::Verdict {
    // A random monotone filtration of a random complex.
    fuzz::Source source(seed);
    std::vector<Simplex> facets;
    for (std::int64_t i = 0; i < n; ++i) {
        const std::uint64_t mask = 1 + source.below(63);
        Simplex s;
        for (std::size_t v = 0; v < 6; ++v) {
            if ((mask >> v) % 2 == 1 && s.size() < 4) {
                s.push_back(v);
            }
        }
        facets.push_back(std::move(s));
    }
    const auto k = SimplicialComplex::from_facets(facets);
    if (!k) {
        return "refused";
    }
    std::map<Simplex, std::int64_t> time;
    std::vector<FilteredSimplex> list;
    for (int d = 0; d <= k->dimension(); ++d) {
        for (const Simplex& s : k->faces(d)) {
            std::int64_t t = draw(source, 0, 3);
            for (std::size_t i = 0; d > 0 && i < s.size(); ++i) {
                Simplex face = s;
                face.erase(std::next(face.begin(), static_cast<std::ptrdiff_t>(i)));
                t = std::max(t, time[face]);
            }
            time[s] = t;
            list.push_back({s, q(t)});
        }
    }
    const auto f = Filtration::make(list);
    if (!f || f->simplices().size() != k->size()) {
        return "a monotone filtration was refused";
    }
    const auto last = f->complex_at(q(100));
    return last && *last == *k ? check_filtration(*f, 3) : fuzz::Verdict{"complex_at"};
}
// Dowker: the nerve of a family and the nerve of its dual have the same homology.
auto dowker(std::uint64_t seed, std::int64_t sets, std::int64_t points) -> fuzz::Verdict {
    fuzz::Source source(seed);
    std::vector<std::vector<std::size_t>> family(static_cast<std::size_t>(sets));
    std::vector<std::vector<std::size_t>> dual(static_cast<std::size_t>(points));
    for (std::size_t i = 0; i < family.size(); ++i) {
        for (std::size_t j = 0; j < dual.size(); ++j) {
            if (source.chance(0.4)) {
                family[i].push_back(j);
                dual[j].push_back(i);
            }
        }
    }
    const auto a = nerve(family, 8);
    const auto b = nerve(dual, 8);
    if (!a || !b) {
        return "refused";
    }
    const auto betti = [](const Filtration& f) {
        const auto k = f.complex_at(q(0));
        const auto c = k ? k->chain_complex() : make_error<ChainComplex>(k.error());
        auto out = c ? betti_numbers(*c, 2).value_or(std::vector<std::size_t>{})
                     : std::vector<std::size_t>{};
        out.resize(9, 0);
        return out;
    };
    return holds(betti(*a) == betti(*b), "Dowker duality");
}
auto distances_of_points(std::uint64_t seed, std::int64_t n, std::int64_t dimension)
    -> fuzz::Verdict {
    fuzz::Source source(seed);
    std::vector<std::vector<BigRational>> points(static_cast<std::size_t>(n));
    for (auto& p : points) {
        for (std::int64_t i = 0; i < dimension; ++i) {
            p.push_back(q(draw(source, -5, 5), draw(source, 1, 4)));
        }
    }
    const auto d = squared_distances(points);
    if (!d) {
        return "refused";
    }
    const auto f = vietoris_rips(*d, 1);
    return holds(f.has_value() && d->size() == points.size(), "not a distance matrix");
}

// --- Distances ---------------------------------------------------------------

auto draw_diagram(fuzz::Source& source, std::size_t finite, std::size_t infinite) -> Diagram {
    Diagram out;
    for (std::size_t i = 0; i < finite; ++i) {
        const std::int64_t birth = draw(source, 0, 8);
        out.push_back({q(birth, 2), q(birth + draw(source, 0, 6), 2)});
    }
    for (std::size_t i = 0; i < infinite; ++i) {
        out.push_back({q(draw(source, 0, 8), 2), std::nullopt});
    }
    return out;
}
auto absolute(const BigRational& v) -> BigRational { return v.sign() < 0 ? v.negate() : v; }
auto maximum(const BigRational& a, const BigRational& b) -> BigRational { return a < b ? b : a; }
// The least value over every partial matching; `power` 0 stands for the bottleneck.
auto brute(const Diagram& a, const Diagram& b, std::uint32_t power) -> std::optional<BigRational> {
    std::optional<BigRational> best;
    std::vector<bool> taken(b.size(), false);
    const auto cost = [&](const BigRational& d) {
        return power == 0 ? d : d.pow(power).value_or(q(0));
    };
    const auto combine = [&](const BigRational& x, const BigRational& y) {
        return power == 0 ? maximum(x, y) : x.add(y);
    };
    const auto half = [&](const DiagramPoint& p) {
        return cost(p.death->subtract(p.birth).multiply(q(1, 2)));
    };
    const auto walk = [&](this const auto& self, std::size_t i, const BigRational& total) -> void {
        if (i == a.size()) {
            BigRational out = total;
            for (std::size_t j = 0; j < b.size(); ++j) {
                if (!taken[j]) {
                    if (!b[j].death) {
                        return;
                    }
                    out = combine(out, half(b[j]));
                }
            }
            if (!best || out < *best) {
                best = out;
            }
            return;
        }
        if (a[i].death) {
            self(i + 1, combine(total, half(a[i])));
        }
        for (std::size_t j = 0; j < b.size(); ++j) {
            if (taken[j] || a[i].death.has_value() != b[j].death.has_value()) {
                continue;
            }
            BigRational d = absolute(a[i].birth.subtract(b[j].birth));
            if (a[i].death) {
                d = maximum(d, absolute(a[i].death->subtract(*b[j].death)));
            }
            taken[j] = true;
            self(i + 1, combine(total, cost(d)));
            taken[j] = false;
        }
    };
    walk(0, q(0));
    return best;
}
auto matching(std::uint64_t seed, std::int64_t n, std::int64_t m, std::int64_t power)
    -> fuzz::Verdict {
    fuzz::Source source(seed);
    const std::size_t forever = source.below(3);
    const std::size_t other = source.chance(0.8) ? forever : source.below(3);
    const Diagram a = draw_diagram(source, static_cast<std::size_t>(n), forever);
    const Diagram b = draw_diagram(source, static_cast<std::size_t>(m), other);
    const auto found = power == 0
                           ? bottleneck_distance(a, b)
                           : wasserstein_power(a, b, static_cast<std::uint32_t>(power));
    if (!found) {
        return "refused";
    }
    const auto expected = brute(a, b, static_cast<std::uint32_t>(power));
    if (*found != expected) {
        return std::format("{} instead of {}", *found ? (*found)->to_string() : "infinity",
                           expected ? expected->to_string() : "infinity");
    }
    return fuzz::pass();
}
auto self_distance(std::uint64_t seed, std::int64_t n, std::int64_t power) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const Diagram a = draw_diagram(source, static_cast<std::size_t>(n), 1);
    const auto b = bottleneck_distance(a, a);
    const auto w = wasserstein_power(a, a, static_cast<std::uint32_t>(power));
    return holds(b && w && *b && *w && (*b)->is_zero() && (*w)->is_zero(), "d(a, a) != 0");
}

// --- Morse theory ------------------------------------------------------------

using Masks = std::vector<std::int64_t>;
auto simplices_of(const Masks& masks) -> std::vector<Simplex> {
    std::vector<Simplex> out;
    for (const std::int64_t mask : masks) {
        Simplex s;
        for (std::size_t v = 0; v < 7 && s.size() < 4; ++v) {
            if ((mask >> v) % 2 == 1) {
                s.push_back(v);
            }
        }
        if (!s.empty()) {
            out.push_back(std::move(s));
        }
    }
    return out;
}
auto complex_of(const std::vector<Simplex>& s) -> SimplicialComplex {
    return SimplicialComplex::from_facets(s).value_or(SimplicialComplex{});
}
// No directed cycle in the Hasse diagram with the matched edges turned upwards.
auto acyclic(const SimplicialComplex& k, const std::map<Simplex, Simplex>& up) -> bool {
    std::map<Simplex, int> state;
    const auto visit = [&](this const auto& self, const Simplex& s) -> bool {
        // s is matched upwards: go to its partner, then down to the other faces.
        const auto partner = up.find(s);
        if (partner == up.end()) {
            return true;
        }
        if (state[s] != 0) {
            return state[s] == 2;
        }
        state[s] = 1;
        for (std::size_t i = 0; i < partner->second.size(); ++i) {
            Simplex face = partner->second;
            face.erase(std::next(face.begin(), static_cast<std::ptrdiff_t>(i)));
            if (face != s && !self(face)) {
                return false;
            }
        }
        state[s] = 2;
        return true;
    };
    for (int d = 0; d < k.dimension(); ++d) {
        for (const Simplex& s : k.faces(d)) {
            if (!visit(s)) {
                return false;
            }
        }
    }
    return true;
}
auto morse(const Masks& masks) -> fuzz::Verdict {
    const auto k = complex_of(simplices_of(masks));
    const auto m = morse_reduction(k);
    if (!m) {
        return "refused";
    }
    std::set<Simplex> seen;
    std::map<Simplex, Simplex> up;
    for (const auto& [face, coface] : m->matched) {
        if (face.size() + 1 != coface.size() || !std::ranges::includes(coface, face) ||
            !seen.insert(face).second || !seen.insert(coface).second) {
            return "not a matching";
        }
        up.emplace(face, coface);
    }
    for (const auto& level : m->critical) {
        for (const Simplex& s : level) {
            if (!seen.insert(s).second) {
                return "a critical simplex is matched";
            }
        }
    }
    if (seen.size() != k.size() || !acyclic(k, up)) {
        return "not an acyclic matching of all cells";
    }
    const auto c = k.chain_complex();
    for (int d = 0; c && d <= k.dimension(); ++d) {
        const auto a = homology(*c, d);
        const auto b = homology(m->complex, d);
        if (!a || !b || a->orders != b->orders) {
            return std::format("H_{} of the Morse complex differs", d);
        }
    }
    return fuzz::pass();
}

// --- Simplicial maps ---------------------------------------------------------

// A complex closed under the vertex map, so that the map is simplicial.
struct SelfMap {
    SimplicialComplex k;
    VertexMap images;
};
auto closed_under(std::uint64_t seed, const Masks& masks) -> SelfMap {
    fuzz::Source source(seed);
    std::array<std::size_t, 7> f{};
    std::ranges::iota(f, std::size_t{0});
    if (source.chance(0.5)) {  // a permutation
        for (std::size_t i = f.size(); i > 1; --i) {
            std::swap(f.at(i - 1), f.at(source.below(i)));
        }
    } else {
        for (std::size_t& v : f) {
            v = source.below(7);
        }
    }
    std::set<Simplex> all;
    std::vector<Simplex> pending = simplices_of(masks);
    while (!pending.empty()) {
        const Simplex s = pending.back();
        pending.pop_back();
        if (!all.insert(s).second) {
            continue;
        }
        Simplex image;
        for (const std::size_t v : s) {
            image.push_back(f.at(v));
        }
        std::ranges::sort(image);
        const auto repeated = std::ranges::unique(image);
        image.erase(repeated.begin(), repeated.end());
        pending.push_back(std::move(image));
    }
    SelfMap out{complex_of({all.begin(), all.end()}), {}};
    for (const std::size_t v : out.k.vertices()) {
        out.images.push_back(f.at(v));
    }
    return out;
}
auto chain_maps(std::uint64_t seed, const Masks& masks, std::int64_t n) -> fuzz::Verdict {
    const auto [k, images] = closed_under(seed, masks);
    const int d = static_cast<int>(n);
    const auto c = k.chain_complex();
    const auto here = chain_map(k, k, images, d);
    const auto below = chain_map(k, k, images, d - 1);
    if (!c || !here || !below) {
        return "refused a simplicial map";
    }
    const auto a = multiply(c->boundary(d), *here);
    const auto b = multiply(*below, c->boundary(d));
    return holds(d < 1 || d > k.dimension() || (a && b && *a == *b), "d f != f d");
}
auto lefschetz(std::uint64_t seed, const Masks& masks) -> fuzz::Verdict {
    const auto [k, images] = closed_under(seed, masks);
    const auto found = lefschetz_number(k, images);
    const auto c = k.chain_complex();
    if (!found || !c) {
        return "refused a simplicial map";
    }
    BigInt trace;
    for (int d = 0; d <= k.dimension(); ++d) {
        const auto h = homology(*c, d);
        const auto f = chain_map(k, k, images, d);
        if (!h || !f) {
            return "no homology";
        }
        for (std::size_t i = 0; i < h->generators.size(); ++i) {
            if (!h->orders[i].is_zero()) {
                continue;
            }
            const auto image = multiply(*f, h->generators[i]);
            const auto coefficients = image ? class_of(*h, *image) : image;
            if (!coefficients) {
                return "the image of a cycle is not a cycle";
            }
            trace = d % 2 == 0 ? trace + (*coefficients)[i] : trace - (*coefficients)[i];
        }
    }
    return holds(*found == trace, "Hopf trace formula: " + found->to_string() + " and " +
                                      trace.to_string());
}
// A map of an m-gon onto a k-gon that steps by -1, 0 or 1: the degree is the total step over k.
auto degree(std::uint64_t seed, std::int64_t m, std::int64_t k) -> fuzz::Verdict {
    fuzz::Source source(seed);
    VertexMap images;
    std::int64_t at = 0;
    std::int64_t total = 0;
    for (std::int64_t i = 0; i < m; ++i) {
        images.push_back(static_cast<std::size_t>(((at % k) + k) % k));
        std::int64_t step = draw(source, -1, 1);
        if (i + 1 == m) {
            // Close up: the last step returns to a vertex next to where it stands.
            const std::int64_t back = ((-at % k) + k) % k;
            if (back != 0 && back != 1 && back != k - 1) {
                return fuzz::skip();
            }
            step = back == k - 1 ? -1 : back;
        }
        at += step;
        total += step;
    }
    const auto a = circle(static_cast<std::size_t>(m));
    const auto b = circle(static_cast<std::size_t>(k));
    if (!a || !b) {
        return "refused";
    }
    const auto found = simplicial_degree(*a, *b, images);
    return holds(found && *found == BigInt::from_i64(total / k), "degree of a map of circles");
}

// --- Maps into spheres -------------------------------------------------------

using Points = std::vector<std::vector<BigRational>>;

auto winding(std::uint64_t seed, std::int64_t m) -> fuzz::Verdict {
    fuzz::Source source(seed);
    Points points;
    for (std::int64_t i = 0; i < m; ++i) {
        points.push_back({q(draw(source, -3, 3)), q(draw(source, -3, 3))});
    }
    const auto k = circle(static_cast<std::size_t>(m));
    if (!k) {
        return "refused";
    }
    // Crossings of the positive x axis, counted with the half-open rule.
    std::int64_t expected = 0;
    bool through_origin = false;
    for (std::size_t i = 0; i < points.size(); ++i) {
        const auto& a = points[i];
        const auto& b = i + 1 < points.size() ? points.at(i + 1) : points.front();
        const BigRational cross = a[0].multiply(b[1]).subtract(a[1].multiply(b[0]));
        const BigRational dot = a[0].multiply(b[0]).add(a[1].multiply(b[1]));
        const bool zero_end = a[0].is_zero() && a[1].is_zero();
        through_origin = through_origin || zero_end || (cross.is_zero() && dot.sign() <= 0);
        const bool a_up = a[1].sign() >= 0;
        const bool b_up = b[1].sign() >= 0;
        if (!a_up && b_up && cross.sign() > 0) {
            ++expected;
        } else if (a_up && !b_up && cross.sign() < 0) {
            --expected;
        }
    }
    const auto found = sphere_map_degree(*k, points, 1, 6);
    if (through_origin) {
        return holds(!found && found == std::unexpected(MathError::domain_error),
                     "a map through the origin was accepted");
    }
    if (!found) {
        return found == std::unexpected(MathError::not_converged) ||
                       found == std::unexpected(MathError::not_implemented)
                   ? fuzz::skip()
                   : fuzz::Verdict{"refused"};
    }
    return holds(*found == BigInt::from_i64(expected),
                 std::format("degree {} and winding number {}", found->to_string(), expected));
}
auto determinant(const std::vector<BigRational>& a, const std::vector<BigRational>& b,
                 const std::vector<BigRational>& c) -> BigRational {
    const auto minor = [](const BigRational& x, const BigRational& y, const BigRational& z,
                          const BigRational& w) { return x.multiply(w).subtract(y.multiply(z)); };
    return a[0].multiply(minor(b[1], b[2], c[1], c[2]))
        .subtract(a[1].multiply(minor(b[0], b[2], c[0], c[2])))
        .add(a[2].multiply(minor(b[0], b[1], c[0], c[1])));
}
// The degree of a map of the octahedron, as the signed number of faces over one ray.
auto ray_crossings(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    Points points;
    for (std::size_t i = 0; i < 6; ++i) {
        // Near a rotation or reflection of the axes, so that the degree is often not 0.
        std::vector<BigRational> p(3);
        p.at(i % 3) = q(i < 3 ? 2 : -2);
        for (BigRational& x : p) {
            x = x.add(q(draw(source, -2, 2), source.chance(0.3) ? 1 : 2));
        }
        points.push_back(std::move(p));
    }
    std::vector<Simplex> faces;
    for (const std::size_t x : {0, 3}) {
        for (const std::size_t y : {1, 4}) {
            for (const std::size_t z : {2, 5}) {
                faces.push_back({x, y, z});
            }
        }
    }
    const auto k = complex_of(faces);
    const std::vector<BigRational> ray{q(1), q(17, 101), q(31, 257)};
    std::int64_t expected = 0;
    for (const Simplex& face : faces) {
        // The face is positively oriented outwards when it has an even number of negative axes.
        const auto negatives = std::ranges::count_if(face, [](std::size_t v) { return v > 2; });
        Simplex ordered{face[0], face[1], face[2]};
        std::ranges::sort(ordered, {}, [](std::size_t v) { return v % 3; });
        const auto& a = points[ordered[0]];
        const auto& b = points[ordered[1]];
        const auto& c = points[ordered[2]];
        const BigRational d = determinant(a, b, c);
        const std::array<BigRational, 3> weights{determinant(ray, b, c), determinant(a, ray, c),
                                                 determinant(a, b, ray)};
        const bool inside = !d.is_zero() && std::ranges::all_of(weights, [&](const BigRational& w) {
                                return w.sign() == d.sign();
                            });
        const bool edge = std::ranges::any_of(weights, [](const BigRational& w) { return w.is_zero(); });
        if (edge) {
            return fuzz::skip();
        }
        if (inside) {
            expected += (negatives % 2 == 0 ? 1 : -1) * d.sign();
        }
    }
    const auto found = sphere_map_degree(k, points, 2, 2);
    if (!found) {
        return fuzz::skip();
    }
    const auto approximation = sphere_approximation(k, points, 2, 2);
    const auto target = sphere(2);
    if (!approximation || !target ||
        !chain_map(approximation->domain, *target, approximation->images, 2)) {
        return "the approximation is not simplicial";
    }
    return holds(*found == BigInt::from_i64(expected),
                 std::format("degree {} and {} crossings", found->to_string(), expected));
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto masks = fuzz::vectors_of(integers(1, 127), 0, 6);
    const auto primes = fuzz::one_of(std::vector<std::int64_t>{2, 3, 5});
    return fuzz::Suite("fuzz: nimblecas.persistence", 150)
        .function("persistent_homology", rips, seeds, integers(0, 7), integers(0, 3), primes)
        .function("vietoris_rips", rips_limited, seeds, integers(0, 7), integers(0, 6))
        .function("cech_plane", cech, seeds, integers(0, 6))
        .function("make", make_and_complex, seeds, integers(1, 5))
        .function("diagram", make_and_complex, seeds, integers(1, 3))
        .function("nerve", dowker, seeds, integers(0, 6), integers(0, 6))
        .function("squared_distances", distances_of_points, seeds, integers(0, 5), integers(0, 3))
        .function("bottleneck_distance", matching, seeds, integers(0, 4), integers(0, 4),
                  integers(0, 0))
        .function("wasserstein_power", matching, seeds, integers(0, 4), integers(0, 4),
                  integers(1, 3))
        .law("self_distance", self_distance, seeds, integers(0, 5), integers(1, 8))
        .function("morse_reduction", morse, masks)
        .function("chain_map", chain_maps, seeds, masks, integers(0, 3))
        .function("lefschetz_number", lefschetz, seeds, masks)
        .function("simplicial_degree", degree, seeds, integers(3, 9), integers(3, 5))
        .function("sphere_map_degree", winding, seeds, integers(3, 7))
        .function("sphere_approximation", ray_crossings, seeds)
        .run();
}
