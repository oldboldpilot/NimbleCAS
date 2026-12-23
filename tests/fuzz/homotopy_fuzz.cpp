// Fuzz tests for nimblecas.homotopy (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The laws are the ones the theory gives: the simplicial identities, the coboundary formula of the
// cup-i products, the Cartan formula and Adem relations, exactness of the sequence of a pair, the
// cone of the identity being contractible, additivity of minimal models under products, and the
// splittings of the homotopy groups of S^2, S^4 and S^8.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.homology;
import nimblecas.surfaces;
import nimblecas.homotopy;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::topology;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto complex_of(const std::vector<Simplex>& facets) -> SimplicialComplex {
    return SimplicialComplex::from_facets(facets).value_or(SimplicialComplex{});
}
auto draw_complex(const std::vector<std::int64_t>& masks) -> SimplicialComplex {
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
    return complex_of(out);
}
auto betti_of(const SimplicialSet& x, std::uint32_t p) -> std::vector<std::size_t> {
    const auto c = x.chain_complex();
    return c ? betti_numbers(*c, p).value_or(std::vector<std::size_t>{})
             : std::vector<std::size_t>{};
}
// A small space: a random complex, a projective space, the Klein bottle or the complex plane.
auto draw_space(const std::vector<std::int64_t>& masks, std::int64_t kind) -> SimplicialSet {
    const auto out = kind == 0   ? SimplicialSet::from_complex(draw_complex(masks))
                     : kind == 1 ? SimplicialSet::real_projective_space(7)
                     : kind == 2 ? SimplicialSet::from_complex(klein_bottle())
                                 : SimplicialSet::from_complex(complex_projective_plane());
    return out.value_or(SimplicialSet{});
}
auto random_cochain(const SimplicialSet& x, std::size_t p, fuzz::Source& source) -> Cochain {
    Cochain out(x.count(p), 0);
    for (auto& v : out) {
        v = source.chance(0.5) ? 1 : 0;
    }
    return out;
}
auto sum(Cochain a, const Cochain& b) -> Cochain {
    for (auto [x, y] : std::views::zip(a, b)) {
        x = static_cast<std::uint8_t>(x ^ y);
    }
    return a;
}
// A combination of the cohomology basis plus a coboundary.
auto random_cocycle(const SimplicialSet& x, std::size_t p, fuzz::Source& source) -> Cochain {
    Cochain out(x.count(p), 0);
    if (p > 0) {
        out = coboundary(x, random_cochain(x, p - 1, source), p - 1).value_or(out);
    }
    for (const Cochain& z : cohomology_basis(x, p).value_or(std::vector<Cochain>{})) {
        if (source.chance(0.7)) {
            out = sum(std::move(out), z);
        }
    }
    return out;
}
auto cohomologous(const SimplicialSet& x, const Cochain& a, const Cochain& b, std::size_t p)
    -> bool {
    return is_coboundary(x, sum(a, b), p).value_or(false);
}

// --- Simplicial sets ---------------------------------------------------------

auto identities(const std::vector<std::int64_t>& masks, std::int64_t kind, std::uint64_t seed)
    -> fuzz::Verdict {
    const auto x = draw_space(masks, kind);
    fuzz::Source source(seed);
    if (x.top() < 0) {
        return fuzz::skip();
    }
    const auto n = static_cast<std::size_t>(source.below(static_cast<std::uint64_t>(x.top()) + 1));
    SimplexRef s = SimplexRef::nondegenerate(n, source.below(x.count(n)));
    for (std::uint64_t k = source.below(3); k > 0; --k) {
        s = x.degeneracy(s, source.below(s.dimension() + 1)).value_or(s);
    }
    if (s.degenerate() != (s.dimension() != n) || s.dimension() < n) {
        return "degeneracy flag";
    }
    const std::size_t d = s.dimension();
    const auto face = [&](const SimplexRef& y, std::size_t i) { return x.face(y, i).value_or(y); };
    const auto deg = [&](const SimplexRef& y, std::size_t j) {
        return x.degeneracy(y, j).value_or(y);
    };
    const std::size_t j = source.below(d + 1);
    for (std::size_t i = 0; i < j && d >= 2; ++i) {
        if (face(face(s, j), i) != face(face(s, i), j - 1)) {
            return "d_i d_j";
        }
    }
    for (std::size_t i = 0; i <= d + 1; ++i) {
        const SimplexRef got = face(deg(s, j), i);
        const SimplexRef want = i == j || i == j + 1 ? s
                                : d == 0             ? got
                                : i < j              ? deg(face(s, i), j - 1)
                                                     : deg(face(s, i - 1), j);
        if (got != want) {
            return "d_i s_j";
        }
    }
    for (std::size_t i = 0; i <= j; ++i) {
        if (deg(deg(s, j), i) != deg(deg(s, i), j + 1)) {
            return "s_i s_j";
        }
    }
    // The degenerate simplex on a vertex is every face of a sphere's top cell.
    if (SimplexRef::point(d, 0).dimension() != d || SimplexRef::point(d, 0).degenerate() != (d > 0)) {
        return "point";
    }
    return holds(!x.face(s, d + 1) && !x.degeneracy(s, d + 1), "index out of range accepted");
}
auto from_complex(const std::vector<std::int64_t>& masks) -> fuzz::Verdict {
    const auto k = draw_complex(masks);
    const auto x = SimplicialSet::from_complex(k);
    const auto c = k.chain_complex();
    if (!x || !c) {
        return "refused";
    }
    for (const std::uint32_t p : {0U, 2U, 3U}) {
        if (betti_of(*x, p) != betti_numbers(*c, p).value_or(std::vector<std::size_t>{})) {
            return "homology differs from the complex";
        }
    }
    for (std::size_t n = 0; n <= static_cast<std::size_t>(std::max(k.dimension(), 0)); ++n) {
        const auto basis = cohomology_basis(*x, n);
        const auto betti = betti_of(*x, 2);
        if (!basis || (n < betti.size() && basis->size() != betti[n])) {
            return "size of the cohomology basis";
        }
        for (const Cochain& z : *basis) {
            const auto d = coboundary(*x, z, n);
            if (!d || std::ranges::contains(*d, std::uint8_t{1}) ||
                is_coboundary(*x, z, n) != Result<bool>{false}) {
                return "not a nontrivial cocycle";
            }
        }
    }
    return fuzz::pass();
}
auto models_of_spheres(std::int64_t n, std::int64_t m) -> fuzz::Verdict {
    const auto s = SimplicialSet::sphere(static_cast<std::size_t>(n));
    const auto r = SimplicialSet::real_projective_space(static_cast<std::size_t>(m));
    if (!s || !r) {
        return "refused";
    }
    std::vector<std::size_t> sphere_betti(static_cast<std::size_t>(n) + 1, 0);
    sphere_betti.front() = 1;
    sphere_betti.back() = 1;
    const std::vector<std::size_t> all(static_cast<std::size_t>(m) + 1, 1);
    return holds(betti_of(*s, 0) == sphere_betti && betti_of(*r, 2) == all, "homology");
}

// --- Cochains ----------------------------------------------------------------

// d(u i v) = du i v + u i dv + u (i-1) v + v (i-1) u over Z/2.
auto cup_formula(const std::vector<std::int64_t>& masks, std::int64_t kind, std::uint64_t seed)
    -> fuzz::Verdict {
    const auto x = draw_space(masks, kind);
    fuzz::Source source(seed);
    const std::size_t p = source.below(4);
    const std::size_t q = source.below(4);
    const std::size_t i = source.below(std::min(p, q) + 1);
    const auto u = random_cochain(x, p, source);
    const auto v = random_cochain(x, q, source);
    const auto du = coboundary(x, u, p);
    const auto dv = coboundary(x, v, q);
    const auto product = cup_i(x, u, p, v, q, i);
    if (!du || !dv || !product) {
        return "refused";
    }
    const auto left = coboundary(x, *product, p + q - i);
    const auto first = cup_i(x, *du, p + 1, v, q, i);
    const auto second = cup_i(x, u, p, *dv, q + 1, i);
    if (!left || !first || !second) {
        return "refused";
    }
    Cochain right = sum(*first, *second);
    if (i > 0) {
        const auto a = cup_i(x, u, p, v, q, i - 1);
        const auto b = cup_i(x, v, q, u, p, i - 1);
        if (!a || !b) {
            return "refused";
        }
        right = sum(sum(std::move(right), *a), *b);
    }
    return holds(*left == right, "coboundary formula");
}
auto squares(const std::vector<std::int64_t>& masks, std::int64_t kind, std::uint64_t seed)
    -> fuzz::Verdict {
    const auto x = draw_space(masks, kind);
    fuzz::Source source(seed);
    const std::size_t p = source.below(4);
    const std::size_t q = source.below(3);
    const auto u = random_cocycle(x, p, source);
    const auto v = random_cocycle(x, p, source);
    const auto w = random_cocycle(x, q, source);
    const auto square = [&](const Cochain& z, std::size_t degree, std::size_t k) {
        return steenrod_square(x, z, degree, k).value_or(Cochain{});
    };
    if (!cohomologous(x, square(u, p, 0), u, p)) {
        return "Sq^0 is not the identity";
    }
    for (std::size_t k = 0; k <= p + 1; ++k) {
        const auto s = steenrod_square(x, u, p, k);
        if (!s || !coboundary(x, *s, p + k) ||
            std::ranges::contains(*coboundary(x, *s, p + k), std::uint8_t{1})) {
            return "a square of a cocycle is not a cocycle";
        }
        if (!cohomologous(x, square(sum(u, v), p, k), sum(*s, square(v, p, k)), p + k)) {
            return "not additive";
        }
    }
    // Adem: Sq^1 Sq^1 = 0, Sq^1 Sq^2 = Sq^3, Sq^2 Sq^2 = Sq^3 Sq^1.
    if (!is_coboundary(x, square(square(u, p, 1), p + 1, 1), p + 2).value_or(false)) {
        return "Sq^1 Sq^1";
    }
    if (!cohomologous(x, square(square(u, p, 2), p + 2, 1), square(u, p, 3), p + 3)) {
        return "Sq^1 Sq^2 = Sq^3";
    }
    if (!cohomologous(x, square(square(u, p, 2), p + 2, 2), square(square(u, p, 1), p + 1, 3),
                      p + 4)) {
        return "Sq^2 Sq^2 = Sq^3 Sq^1";
    }
    // Cartan.
    const auto product = cup_i(x, u, p, w, q, 0);
    if (!product) {
        return "no product";
    }
    for (std::size_t k = 0; k <= 3; ++k) {
        Cochain total(x.count(p + q + k), 0);
        for (std::size_t a = 0; a <= k; ++a) {
            const auto left = square(u, p, a);
            const auto right = square(w, q, k - a);
            total = sum(std::move(total),
                        cup_i(x, left, p + a, right, q + k - a, 0).value_or(Cochain{}));
        }
        if (!cohomologous(x, square(*product, p + q, k), total, p + q + k)) {
            return "Cartan formula";
        }
    }
    return fuzz::pass();
}

// On a complex, cup_0 is the front-face, back-face product computed over Z by nimblecas.homology.
auto alexander_whitney(const std::vector<std::int64_t>& masks, std::uint64_t seed)
    -> fuzz::Verdict {
    const auto k = draw_complex(masks);
    const auto x = SimplicialSet::from_complex(k);
    fuzz::Source source(seed);
    const std::size_t p = source.below(3);
    const std::size_t q = source.below(3);
    if (!x || static_cast<int>(p + q) > k.dimension()) {
        return fuzz::skip();
    }
    const auto u = random_cochain(*x, p, source);
    const auto v = random_cochain(*x, q, source);
    const auto lift = [](const Cochain& c) {
        Chain out;
        for (const std::uint8_t value : c) {
            out.push_back(BigInt::from_i64(value));
        }
        return out;
    };
    const auto mine = cup_i(*x, u, p, v, q, 0);
    const auto other = cup_product(k, lift(u), static_cast<int>(p), lift(v), static_cast<int>(q));
    if (!mine || !other) {
        return "refused";
    }
    Cochain reduced;
    for (const BigInt& value : *other) {
        reduced.push_back(value.is_zero() ? 0 : 1);
    }
    return holds(*mine == reduced, "cup_0 is not the cup product");
}

// --- Cones, pairs, Hurewicz --------------------------------------------------

auto trivial_cone(const std::vector<std::int64_t>& masks) -> fuzz::Verdict {
    const auto k = draw_complex(masks);
    if (k.dimension() < 0) {
        return fuzz::skip();
    }
    const auto cone = mapping_cone(k, k, k.vertices());
    const auto c = cone ? cone->chain_complex() : make_error<ChainComplex>(cone.error());
    if (!c) {
        return "refused the identity";
    }
    for (int n = 0; n <= c->top(); ++n) {
        const auto h = reduced_homology(*c, n);
        if (!h || !h->orders.empty()) {
            return "the cone of the identity is not acyclic";
        }
    }
    return fuzz::pass();
}
// The cone of a map of degree +-d of circles has H_1 = Z/d.
auto circle_cone(std::int64_t d, std::int64_t direction, std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto n = static_cast<std::size_t>(d == 0 ? 4 : 3 * d);
    const std::size_t shift = source.below(3);
    std::vector<std::size_t> images;
    for (std::size_t i = 0; i < n; ++i) {
        images.push_back(d == 0 ? shift : (shift + (direction == 0 ? i : 3 * n - i)) % 3);
    }
    const auto cone = mapping_cone(circle(n).value_or(SimplicialComplex{}),
                                   circle(3).value_or(SimplicialComplex{}), images);
    const auto c = cone ? cone->chain_complex() : make_error<ChainComplex>(cone.error());
    const auto h = c ? homology(*c, 1) : make_error<HomologyGroup>(c.error());
    const std::string expected = d == 0 ? "Z" : d == 1 ? "0" : std::format("Z/{}", d);
    return holds(h && h->to_string() == expected, "H_1 of the cone");
}
// The invariant does not depend on the labelling of the vertices.
auto hopf(std::int64_t kind, std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto k = kind == 0 ? complex_projective_plane()
                             : wedge(sphere(2).value_or(SimplicialComplex{}), 0,
                                     sphere(4).value_or(SimplicialComplex{}), 0)
                                   .value_or(SimplicialComplex{});
    std::vector<std::size_t> label(k.vertices().back() + 1);
    std::ranges::iota(label, std::size_t{0});
    for (std::size_t i = label.size(); i > 1; --i) {
        std::swap(label.at(i - 1), label.at(source.below(i)));
    }
    std::vector<Simplex> facets = k.facets();
    for (Simplex& s : facets) {
        for (std::size_t& v : s) {
            v = label.at(v);
        }
        std::ranges::sort(s);
    }
    const auto h = hopf_invariant(complex_of(facets), 2);
    return holds(h && h->abs() == BigInt::from_i64(kind == 0 ? 1 : 0), "Hopf invariant");
}
auto pairs(const std::vector<std::int64_t>& masks, std::uint64_t seed) -> fuzz::Verdict {
    const auto x = draw_complex(masks);
    fuzz::Source source(seed);
    std::vector<Simplex> chosen;
    for (const Simplex& s : x.facets()) {
        for (const std::size_t v : s) {
            if (s.size() > 1 && source.chance(0.4)) {
                Simplex f = s;
                std::erase(f, v);
                chosen.push_back(std::move(f));
            }
        }
        if (source.chance(0.3)) {
            chosen.push_back(s);
        }
    }
    const std::uint32_t p = std::array{2U, 3U, 7U}.at(source.below(3));
    const auto a = complex_of(chosen);
    const auto s = pair_sequence(x, a, p);
    if (!s) {
        return "refused a subcomplex";
    }
    const auto chains = x.chain_complex();
    const auto betti = chains ? betti_numbers(*chains, p)
                              : make_error<std::vector<std::size_t>>(chains.error());
    for (std::size_t n = 0; betti && n < s->dimensions.size(); ++n) {
        if (s->dimensions[n][1] != betti->at(n)) {
            return "dimension of H_n(X)";
        }
    }
    return holds(betti && is_exact(*s), "the sequence is not exact");
}
// A double suspension of a connected complex is simply connected, and its homology is shifted.
auto first_group(const std::vector<std::int64_t>& masks) -> fuzz::Verdict {
    auto facets = draw_complex(masks).facets();
    for (std::size_t v = 1; v < 7; ++v) {
        facets.push_back({0, v});
    }
    const auto base = complex_of(facets);
    const auto once = suspension(base);
    const auto h = once ? hurewicz(*once, 3000)
                        : make_error<std::optional<HurewiczGroup>>(once.error());
    const auto c = base.chain_complex();
    if (!h || !c) {
        return !h && h == std::unexpected(MathError::not_implemented)
                   ? fuzz::skip()
                   : fuzz::Verdict{"refused a suspension"};
    }
    for (int n = 1; n <= base.dimension(); ++n) {
        const auto below = homology(*c, n);
        if (!below) {
            return "no homology";
        }
        if (!below->orders.empty()) {
            return holds(*h && (*h)->degree == static_cast<std::size_t>(n) + 1 &&
                             (*h)->group == AbelianGroup{below->rank(), below->torsion()},
                         "not the suspended homology group");
        }
    }
    return holds(!*h, "a group for a contractible space");
}

// --- Minimal models and spheres ----------------------------------------------

auto power(std::size_t g, std::size_t n) -> GradedPolynomial {
    return {{BigRational::from_int(1), std::vector<std::size_t>(n, g)}};
}
// A product of spheres and projective spaces: the ranks add.
auto products(std::uint64_t seed, std::int64_t factors) -> fuzz::Verdict {
    constexpr std::size_t top = 9;
    fuzz::Source source(seed);
    CohomologyPresentation h;
    std::vector<std::size_t> expected(top + 1, 0);
    const auto count = [&](std::size_t degree) {
        if (degree <= top) {
            ++expected[degree];
        }
    };
    for (std::int64_t f = 0; f < factors; ++f) {
        const std::size_t degree = 2 + source.below(3);
        const std::size_t g = h.degrees.size();
        h.degrees.push_back(degree);
        count(degree);
        if (degree % 2 == 0) {  // Q[x]/x^height
            const std::size_t height = 2 + source.below(2);
            h.relations.push_back(power(g, height));
            count(degree * height - 1);
        }
    }
    const auto model = sullivan_model(h, top);
    if (!model) {
        return "refused";
    }
    for (const ModelGenerator& x : model->generators) {
        // Minimal: no linear terms in a differential.
        for (const GradedTerm& t : x.differential) {
            if (t.factors.size() < 2) {
                return "a linear term in a differential";
            }
        }
    }
    return holds(model->ranks == expected, "ranks of a product");
}
// The rational ranks of the table are those of the minimal model of S^n.
auto rational_ranks(std::int64_t n) -> fuzz::Verdict {
    const auto dimension = static_cast<std::size_t>(n);
    CohomologyPresentation h{{dimension}, {}};
    if (n % 2 == 0) {
        h.relations.push_back(power(0, 2));
    }
    const std::size_t top = dimension + kMaxStem;
    const auto model = sullivan_model(h, top);
    if (!model) {
        return "refused";
    }
    for (std::size_t i = 2; i <= top; ++i) {
        const auto g = sphere_homotopy_group(i, dimension);
        if (!g || g->rank != model->ranks[i]) {
            return std::format("rank of pi_{}(S^{})", i, dimension);
        }
    }
    return fuzz::pass();
}
// pi_i(S^2) = pi_i(S^3), pi_i(S^4) = pi_{i-1}(S^3) + pi_i(S^7), pi_i(S^8) likewise.
auto splittings(std::int64_t i, std::int64_t which) -> fuzz::Verdict {
    const auto at = static_cast<std::size_t>(i);
    const std::size_t n = std::array<std::size_t, 3>{2, 4, 8}.at(static_cast<std::size_t>(which));
    const auto whole = sphere_homotopy_group(at, n);
    if (!whole || at < 3) {
        return fuzz::skip();
    }
    // The order of the torsion and the rank determine enough to compare sums.
    const auto order = [](const AbelianGroup& g) {
        BigInt out = BigInt::from_i64(1);
        for (const BigInt& d : g.torsion) {
            out = out * d;
        }
        return out;
    };
    if (n == 2) {
        const auto other = sphere_homotopy_group(at, 3);
        // At the last stem of S^2 the group of S^3 is still inside the table.
        return holds(other && *other == *whole, "S^2 and S^3");
    }
    const auto first = sphere_homotopy_group(at - 1, n - 1);
    const auto second = sphere_homotopy_group(at, 2 * n - 1);
    if (!first || !second) {
        return fuzz::skip();
    }
    return holds(whole->rank == first->rank + second->rank &&
                     order(*whole) == order(*first) * order(*second),
                 "the Hopf fibration splitting");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto masks = fuzz::vectors_of(integers(1, 127), 1, 6);
    return fuzz::Suite("fuzz: nimblecas.homotopy", 100)
        .function("face", identities, masks, integers(0, 3), seeds)
        .function("degeneracy", identities, masks, integers(0, 1), seeds)
        .function("from_complex", from_complex, masks)
        .function("cohomology_basis", from_complex, masks)
        .function("real_projective_space", models_of_spheres, integers(1, 6), integers(0, 7))
        .function("cup_i", cup_formula, masks, integers(0, 3), seeds)
        .law("alexander_whitney", alexander_whitney, masks, seeds)
        .function("coboundary", cup_formula, masks, integers(0, 1), seeds)
        .function("steenrod_square", squares, masks, integers(0, 3), seeds)
        .function("is_coboundary", squares, masks, integers(0, 1), seeds)
        .function("mapping_cone", trivial_cone, masks)
        .law("circle_cone", circle_cone, integers(0, 5), integers(0, 1), seeds)
        .function("hopf_invariant", hopf, integers(0, 1), seeds)
        .function("pair_sequence", pairs, masks, seeds)
        .function("is_exact", pairs, masks, seeds)
        .function("hurewicz", first_group, masks)
        .function("sullivan_model", products, seeds, integers(0, 3))
        .function("sphere_homotopy_group", rational_ranks, integers(2, 12))
        .law("splittings", splittings, integers(3, 15), integers(0, 2))
        .run();
}
