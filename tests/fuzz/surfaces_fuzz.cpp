// Fuzz tests for nimblecas.surfaces (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A polygon word is checked against a triangulation of the surface it glues. The abelianized
// fundamental group must be H_1, Tietze moves must keep the group, the amalgam of two pieces
// must have the group of their union, and forms keep their invariants under a change of basis.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.homology;
import nimblecas.knots;
import nimblecas.surfaces;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::topology;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto complex_of(const std::vector<Simplex>& facets) -> SimplicialComplex {
    return SimplicialComplex::from_facets(facets).value_or(SimplicialComplex{});
}
auto abelian_of(const HomologyGroup& h) -> AbelianGroup { return {h.rank(), h.torsion()}; }

// --- Surfaces ----------------------------------------------------------------

auto draw_word(std::uint64_t seed, std::int64_t labels) -> EdgeWord {
    fuzz::Source source(seed);
    EdgeWord word;
    for (std::int64_t i = 1; i <= labels; ++i) {
        for (int copy = 0; copy < 2; ++copy) {
            const auto letter = static_cast<int>(source.chance(0.5) ? i : -i);
            const auto at = static_cast<std::ptrdiff_t>(source.below(word.size() + 1));
            word.insert(std::next(word.begin(), at), letter);
        }
    }
    return word;
}

// The polygon with each side in three edges, an inner ring and a centre: the identifications on
// the boundary then leave a simplicial complex.
auto triangulate(const EdgeWord& word) -> SimplicialComplex {
    const std::size_t n = word.size();
    // Boundary points 3i + j, j = 0, 1, 2; corners are glued as the edges demand.
    std::vector<std::size_t> parent(3 * n);
    std::ranges::iota(parent, std::size_t{0});
    const auto find = [&](std::size_t i) {
        while (parent[i] != i) {
            i = parent[i];
        }
        return i;
    };
    const auto point = [n](std::size_t side, std::size_t step) {
        return (3 * side + step) % (3 * n);
    };
    std::map<int, std::size_t> first;
    for (std::size_t i = 0; i < n; ++i) {
        const int label = std::abs(word[i]);
        const auto [at, fresh] = first.emplace(label, i);
        if (fresh) {
            continue;
        }
        const std::size_t j = at->second;
        const bool same = (word[i] > 0) == (word[j] > 0);
        for (std::size_t step = 0; step <= 3; ++step) {
            const std::size_t a = find(point(i, step));
            const std::size_t b = find(point(j, same ? step : 3 - step));
            parent[a] = b;
        }
    }
    const std::size_t ring = 3 * n;
    const std::size_t centre = 6 * n;
    std::vector<Simplex> facets;
    for (std::size_t k = 0; k < 3 * n; ++k) {
        const std::size_t next = (k + 1) % (3 * n);
        facets.push_back({find(k), find(next), ring + k});
        facets.push_back({find(next), ring + k, ring + next});
        facets.push_back({ring + k, ring + next, centre});
    }
    return complex_of(facets);
}

auto words(std::uint64_t seed, std::int64_t labels) -> fuzz::Verdict {
    const auto word = draw_word(seed, labels);
    const auto type = classify_edge_word(word);
    const auto k = triangulate(word);
    const auto found = classify_surface(k);
    if (!type || !found) {
        return "refused a closed surface";
    }
    if (*type != *found) {
        return "word: " + type->to_string() + ", triangulation: " + found->to_string();
    }
    const auto chains = k.chain_complex();
    const auto h = chains ? homology(*chains, 1) : make_error<HomologyGroup>(chains.error());
    const auto group = edge_word_group(word);
    const auto a = group ? abelianization(*group) : make_error<AbelianGroup>(group.error());
    if (!h || !a || *a != abelian_of(*h)) {
        return "H_1 is not the abelianized group of the polygon";
    }
    const std::size_t rank = type->orientable ? 2 * type->genus : type->genus - 1;
    const std::vector<BigInt> torsion =
        type->orientable ? std::vector<BigInt>{} : std::vector<BigInt>{big(2)};
    if (*a != AbelianGroup{rank, torsion}) {
        return "H_1 does not fit the classification";
    }
    return holds(!type->to_string().empty() && !a->to_string().empty() &&
                     type->euler_characteristic == euler_characteristic(*chains),
                 "Euler characteristic");
}
// Rotating, reversing or cancelling in the word keeps the surface.
auto moves(std::uint64_t seed, std::int64_t labels) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const auto word = draw_word(seed + 1, labels);
    EdgeWord other = word;
    std::ranges::rotate(other, std::next(other.begin(), static_cast<std::ptrdiff_t>(
                                                            source.below(other.size()))));
    if (source.chance(0.5)) {
        std::ranges::reverse(other);
        for (int& letter : other) {
            letter = -letter;
        }
    }
    const int fresh = static_cast<int>(labels) + 1;
    const auto at = static_cast<std::ptrdiff_t>(source.below(other.size() + 1));
    other.insert(std::next(other.begin(), at), {fresh, -fresh});
    return holds(classify_edge_word(word) == classify_edge_word(other), "the surface changed");
}
auto random_surfaces(const std::vector<std::int64_t>& masks) -> fuzz::Verdict {
    std::vector<Simplex> facets;
    for (const std::int64_t mask : masks) {
        Simplex s;
        for (std::size_t v = 0; v < 6 && s.size() < 3; ++v) {
            if ((mask >> v) % 2 == 1) {
                s.push_back(v);
            }
        }
        if (!s.empty()) {
            facets.push_back(s);
        }
    }
    const auto k = complex_of(facets);
    const auto type = classify_surface(k);
    if (!type) {
        return fuzz::pass();
    }
    const auto c = k.chain_complex();
    const auto betti = c ? betti_numbers(*c, 2) : make_error<std::vector<std::size_t>>(c.error());
    return holds(betti && *betti == std::vector<std::size_t>{
                                        1, type->orientable ? 2 * type->genus : type->genus, 1},
                 "accepted what is not a surface");
}

// A sphere drawn as rings of three vertices with two caps, the two cap centres then made one
// vertex: every edge still lies on two triangles, but the triangles at that vertex form two discs.
auto pinched(std::int64_t rings) -> fuzz::Verdict {
    const auto layers = static_cast<std::size_t>(rings);
    const std::size_t apex = 3 * layers;
    std::vector<Simplex> facets;
    for (std::size_t i = 0; i < 3; ++i) {
        const std::size_t next = (i + 1) % 3;
        const std::size_t last = 3 * (layers - 1);
        facets.push_back({i, next, apex});
        facets.push_back({last + i, last + next, apex});
        for (std::size_t l = 0; l + 1 < layers; ++l) {
            const std::size_t low = 3 * l;
            const std::size_t high = low + 3;
            facets.push_back({low + i, low + next, high + i});
            facets.push_back({low + next, high + i, high + next});
        }
    }
    const auto k = complex_of(facets);
    return holds(examine_pseudomanifold(k).closed && !classify_surface(k),
                 "a pinched point was accepted");
}

// --- Groups ------------------------------------------------------------------

auto draw_presentation(std::uint64_t seed, std::int64_t generators, std::int64_t relators)
    -> Presentation {
    fuzz::Source source(seed);
    Presentation g{static_cast<std::size_t>(generators), {}};
    for (std::int64_t r = 0; r < relators; ++r) {
        std::vector<int> w;
        for (std::uint64_t i = 1 + source.below(5); i > 0 && generators > 0; --i) {
            const auto x = static_cast<int>(1 + source.below(g.generators));
            w.push_back(source.chance(0.5) ? x : -x);
        }
        g.relators.push_back(std::move(w));
    }
    return g;
}
// The number of homomorphisms into S_3: an invariant of the group, not of the presentation.
auto into_s3(const Presentation& g) -> std::size_t {
    using P = std::array<std::uint8_t, 3>;
    const std::array<P, 6> elements{P{0, 1, 2}, P{1, 0, 2}, P{2, 1, 0},
                                    P{0, 2, 1}, P{1, 2, 0}, P{2, 0, 1}};
    std::size_t total = 0;
    std::size_t tuples = 1;
    for (std::size_t i = 0; i < g.generators; ++i) {
        tuples *= elements.size();
    }
    for (std::size_t code = 0; code < tuples; ++code) {
        std::vector<P> value;
        for (std::size_t i = 0, rest = code; i < g.generators; ++i, rest /= elements.size()) {
            value.push_back(elements.at(rest % elements.size()));
        }
        const bool fine = std::ranges::all_of(g.relators, [&](const std::vector<int>& r) {
            P product{0, 1, 2};
            for (const int letter : r) {
                const P& x = value.at(static_cast<std::size_t>(std::abs(letter)) - 1);
                P step = x;
                if (letter < 0) {
                    for (std::uint8_t i = 0; i < 3; ++i) {
                        step.at(x.at(i)) = i;
                    }
                }
                product = P{product.at(step[0]), product.at(step[1]), product.at(step[2])};
            }
            return product == P{0, 1, 2};
        });
        total += fine ? 1U : 0U;
    }
    return total;
}
auto tietze(std::uint64_t seed, std::int64_t generators, std::int64_t relators)
    -> fuzz::Verdict {
    const auto g = draw_presentation(seed, generators, relators);
    const auto s = tietze_simplify(g);
    if (!s) {
        return "refused";
    }
    if (s->generators > g.generators) {
        return "generators were added";
    }
    const auto a = abelianization(g);
    const auto b = abelianization(*s);
    if (!a || !b || *a != *b || into_s3(g) != into_s3(*s)) {
        return "Tietze changed the group";
    }
    const auto x = group_order(g, 2000);
    const auto y = group_order(*s, 2000);
    if (!x || !y) {
        return "no order";
    }
    if (*x && *y && **x != **y) {
        return std::format("orders {} and {}", **x, **y);
    }
    const auto verdict = triviality(g, 2000);
    if (!verdict) {
        return "no verdict";
    }
    if (*verdict == Triviality::trivial && (!a->is_trivial() || into_s3(g) != 1)) {
        return "a nontrivial group called trivial";
    }
    if (*x && (**x == 1) != (*verdict == Triviality::trivial)) {
        return "the verdict disagrees with the order";
    }
    return fuzz::pass();
}
// Dihedral and cyclic orders, on a presentation disguised by a change of generators.
auto orders(std::int64_t n, std::int64_t kind, std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source source(seed);
    const std::vector<int> power(static_cast<std::size_t>(n), 1);
    Presentation g = kind == 0 ? Presentation{1, {power}}
                               : Presentation{2, {power, {2, 2}, {1, 2, 1, 2}}};
    const std::size_t expected = static_cast<std::size_t>(kind == 0 ? n : 2 * n);
    // A new generator defined as a word in the old ones leaves the group alone.
    const auto x = static_cast<int>(1 + source.below(g.generators));
    const int fresh = static_cast<int>(g.generators) + 1;
    g.relators.push_back({fresh, x, source.chance(0.5) ? x : -x});
    ++g.generators;
    return holds(group_order(g, 5000) == Result<std::optional<std::size_t>>{expected},
                 "wrong order");
}

auto draw_complex(const std::vector<std::int64_t>& masks) -> std::vector<Simplex> {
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
    // A cone of edges from vertex 0 keeps everything connected.
    for (std::size_t v = 1; v < 7; ++v) {
        out.push_back({0, v});
    }
    return out;
}
auto fundamental(const std::vector<std::int64_t>& masks) -> fuzz::Verdict {
    const auto k = complex_of(draw_complex(masks));
    const auto g = edge_path_group(k);
    const auto c = k.chain_complex();
    if (!g || !c) {
        return "refused a connected complex";
    }
    const auto h = homology(*c, 1);
    const auto a = abelianization(g->presentation);
    if (!h || !a || *a != abelian_of(*h)) {
        return "H_1 is not the abelianized fundamental group";
    }
    if (g->tree.size() + 1 != k.faces(0).size() ||
        g->tree.size() + g->generator_edges.size() != k.faces(1).size()) {
        return "not a spanning tree";
    }
    const auto verdict = simply_connected(k, 3000);
    return holds(verdict && (*verdict != Triviality::trivial || a->is_trivial()),
                 "simply connected with nonzero H_1");
}
// A group amalgamated with itself along itself is that group.
auto double_along_identity(std::uint64_t seed, std::int64_t relators) -> fuzz::Verdict {
    const auto g = draw_presentation(seed, 2, relators);
    const std::vector<std::vector<int>> all{{1}, {2}, {1, 2}};
    const auto d = van_kampen(g, g, all, all);
    if (!d) {
        return "refused";
    }
    return holds(abelianization(*d) == abelianization(g) && into_s3(*d) == into_s3(g),
                 "not the group itself");
}
// Seifert and van Kampen for two pieces that both contain the cone, so that they meet in a
// connected complex.
auto amalgam(const std::vector<std::int64_t>& first, const std::vector<std::int64_t>& second)
    -> fuzz::Verdict {
    const auto a = draw_complex(first);
    const auto b = draw_complex(second);
    const auto ka = complex_of(a);
    const auto kb = complex_of(b);
    std::vector<Simplex> common;
    std::vector<Simplex> all = a;
    all.insert(all.end(), b.begin(), b.end());
    for (int d = 0; d <= ka.dimension(); ++d) {
        for (const Simplex& s : ka.faces(d)) {
            if (kb.index_of(s)) {
                common.push_back(s);
            }
        }
    }
    const auto c = edge_path_group(complex_of(common));
    if (!c) {
        return "no group of the intersection";
    }
    const auto ga = edge_path_group(ka, c->tree);
    const auto gb = edge_path_group(kb, c->tree);
    const auto whole = edge_path_group(complex_of(all));
    if (!ga || !gb || !whole) {
        return "no group of a piece";
    }
    // A generator edge of the intersection is a generator edge of each piece.
    const auto image = [](const EdgePathGroup& g, const Simplex& edge) {
        const auto at = std::ranges::find(g.generator_edges, edge);
        return at == g.generator_edges.end()
                   ? std::vector<int>{}
                   : std::vector<int>{static_cast<int>(at - g.generator_edges.begin()) + 1};
    };
    std::vector<std::vector<int>> into_a;
    std::vector<std::vector<int>> into_b;
    for (const Simplex& edge : c->generator_edges) {
        into_a.push_back(image(*ga, edge));
        into_b.push_back(image(*gb, edge));
    }
    const auto pushout = van_kampen(ga->presentation, gb->presentation, into_a, into_b);
    if (!pushout) {
        return "no amalgam";
    }
    if (abelianization(*pushout) != abelianization(whole->presentation)) {
        return "abelianizations differ";
    }
    const auto x = group_order(*pushout, 3000);
    const auto y = group_order(whole->presentation, 3000);
    return holds(x && y && (!*x || !*y || **x == **y), "orders differ");
}

// --- Manifolds and forms -----------------------------------------------------

auto lens(std::int64_t p, std::int64_t half) -> fuzz::Verdict {
    const auto dimension = static_cast<std::size_t>(2 * half + 1);
    const auto c = lens_space_complex(static_cast<std::uint64_t>(p), dimension);
    if (p == 0) {
        return holds(!c, "p = 0");
    }
    if (!c) {
        return "refused";
    }
    for (int k = 0; k <= c->top(); ++k) {
        const auto h = homology(*c, k);
        const bool end = k == 0 || k == c->top();
        const std::string expected =
            end ? "Z" : (k % 2 == 1 && p > 1 ? std::format("Z/{}", p) : "0");
        if (!h || h->to_string() != expected) {
            return "homology of a lens space";
        }
    }
    return fuzz::pass();
}

auto draw_form(std::uint64_t seed, std::size_t n) -> IntMatrix {
    fuzz::Source source(seed);
    IntMatrix out = IntMatrix::zero(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            out.data[i][j] = big(static_cast<std::int64_t>(source.below(7)) - 3);
            out.data[j][i] = out.data[i][j];
        }
    }
    return out;
}
auto change_basis(const IntMatrix& form, std::uint64_t seed) -> IntMatrix {
    fuzz::Source source(seed);
    IntMatrix out = form;
    for (int step = 0; step < 10 && out.rows > 1; ++step) {
        const std::size_t i = source.below(out.rows);
        const std::size_t j = (i + 1 + source.below(out.rows - 1)) % out.rows;
        IntMatrix p = IntMatrix::identity(out.rows);
        p.data[i][j] = big(source.chance(0.5) ? 1 : -1);
        const auto left = multiply(p.transposed(), out);
        out = left ? multiply(*left, p).value_or(out) : out;
    }
    return out;
}
auto forms(std::uint64_t seed, std::int64_t n) -> fuzz::Verdict {
    const auto f = draw_form(seed, static_cast<std::size_t>(n));
    const auto g = change_basis(f, seed + 1);
    const auto a = form_invariants(f);
    const auto b = form_invariants(g);
    if (!a || !b || *a != *b) {
        return "the invariants depend on the basis";
    }
    // van der Blij: an even unimodular form has signature divisible by 8.
    if (a->unimodular && a->even && a->signature % 8 != 0) {
        return "even unimodular with signature not divisible by 8";
    }
    const auto h = surgery_homology(f);
    if (!h || (*h)[1].rank != a->rank - a->positive - a->negative) {
        return "H_1 of surgery";
    }
    BigInt order = big(1);
    for (const BigInt& d : (*h)[1].torsion) {
        order = order * d;
    }
    if (a->definite() != (a->positive == a->rank || a->negative == a->rank)) {
        return "definite";
    }
    return holds((*h)[1].rank > 0 || order == a->determinant.abs(), "order of H_1 is |det|");
}
// Sums of the standard forms are recognized after any change of basis.
auto standard_forms(std::int64_t e8, std::int64_t h, std::int64_t sign, std::uint64_t seed)
    -> fuzz::Verdict {
    IntMatrix block = e8_form();
    if (sign == 1) {
        for (auto& row : block.data) {
            for (BigInt& v : row) {
                v = v.negate();
            }
        }
    }
    IntMatrix total = IntMatrix::zero(0, 0);
    for (std::int64_t i = 0; i < e8; ++i) {
        total = direct_sum(total, block).value_or(total);
    }
    for (std::int64_t i = 0; i < h; ++i) {
        total = direct_sum(total, hyperbolic_form()).value_or(total);
    }
    const auto found = classify_form(change_basis(total, seed));
    if (e8 == 0 && h == 0) {
        return holds(found == Result<std::string>{"0"}, "the empty form");
    }
    if (h == 0) {
        return holds(!found && found == std::unexpected(MathError::not_implemented), "definite");
    }
    std::string expected = e8 > 0 ? std::format("{} {} + ", e8, sign == 1 ? "-E8" : "E8") : "";
    expected += std::format("{} H", h);
    return holds(found && *found == expected, "not recognized");
}
auto framed(const std::vector<std::int64_t>& letters, std::uint64_t seed) -> fuzz::Verdict {
    std::vector<int> word;
    for (const std::int64_t l : letters) {
        if (l != 0) {
            word.push_back(static_cast<int>(l));
        }
    }
    const auto link = Link::from_braid(word, 4);
    if (!link) {
        return "no link";
    }
    fuzz::Source source(seed);
    std::vector<std::int64_t> framings;
    for (std::size_t i = 0; i < link->components(); ++i) {
        framings.push_back(static_cast<std::int64_t>(source.below(7)) - 3);
    }
    const auto m = linking_matrix(*link, framings);
    if (!m || *m != m->transposed()) {
        return "not a symmetric matrix";
    }
    for (std::size_t i = 0; i < framings.size(); ++i) {
        if (m->data[i][i] != big(framings[i])) {
            return "framing";
        }
    }
    framings.push_back(0);
    return holds(!linking_matrix(*link, framings) && surgery_homology(*m).has_value(),
                 "wrong number of framings");
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto masks = fuzz::vectors_of(integers(1, 127), 0, 7);
    return fuzz::Suite("fuzz: nimblecas.surfaces", 150)
        .function("classify_edge_word", words, seeds, integers(1, 6))
        .function("classify_surface", random_surfaces,
                  fuzz::vectors_of(integers(1, 63), 4, 14))
        .law("word_moves", moves, seeds, integers(1, 6))
        .function("tietze_simplify", tietze, seeds, integers(0, 3), integers(0, 4))
        .function("group_order", orders, integers(1, 9), integers(0, 1), seeds)
        .function("triviality", tietze, seeds, integers(1, 3), integers(2, 5))
        .function("edge_path_group", fundamental, masks)
        .function("simply_connected", fundamental, fuzz::vectors_of(integers(1, 127), 3, 9))
        .function("van_kampen", amalgam, masks, masks)
        .law("double", double_along_identity, seeds, integers(1, 3))
        .law("pinched_point", pinched, integers(2, 6))
        .function("abelianization", words, seeds, integers(1, 4))
        .function("edge_word_group", words, seeds, integers(1, 3))
        .function("lens_space_complex", lens, integers(0, 12), integers(0, 4))
        .function("form_invariants", forms, seeds, integers(0, 5))
        .function("surgery_homology", forms, seeds, integers(1, 4))
        .function("classify_form", standard_forms, integers(0, 2), integers(0, 2), integers(0, 1),
                  seeds)
        .function("e8_form", standard_forms, integers(1, 1), integers(0, 1), integers(0, 1), seeds)
        .function("hyperbolic_form", standard_forms, integers(0, 0), integers(1, 4), integers(0, 0),
                  seeds)
        .function("direct_sum", standard_forms, integers(0, 1), integers(0, 3), integers(0, 1),
                  seeds)
        .function("linking_matrix", framed, fuzz::vectors_of(integers(-3, 3), 0, 8), seeds)
        .run();
}
