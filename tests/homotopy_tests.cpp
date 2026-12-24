// Tests for nimblecas.homotopy against textbook values: A. Hatcher, Algebraic Topology (2002),
// H. Toda, Composition Methods in Homotopy Groups of Spheres (1962), and Y. Felix, S. Halperin
// and J.-C. Thomas, Rational Homotopy Theory (2001).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.homology;
import nimblecas.surfaces;
import nimblecas.homotopy;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::topology;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto nonzero(const Cochain& c) -> bool { return std::ranges::contains(c, std::uint8_t{1}); }
auto betti(const Result<SimplicialSet>& x) -> std::vector<std::size_t> {
    const auto c = x ? x->chain_complex() : make_error<ChainComplex>(x.error());
    return c ? betti_numbers(*c, 2).value_or(std::vector<std::size_t>{})
             : std::vector<std::size_t>{};
}

auto simplicial_sets(TestContext& t) -> void {
    t.expect(betti(SimplicialSet::sphere(3)) == std::vector<std::size_t>{1, 0, 0, 1}, "S^3");
    const auto rp3 = SimplicialSet::real_projective_space(3);
    const auto c = rp3 ? rp3->chain_complex() : make_error<ChainComplex>(rp3.error());
    const auto h1 = c ? homology(*c, 1) : make_error<HomologyGroup>(c.error());
    const auto h3 = c ? homology(*c, 3) : make_error<HomologyGroup>(c.error());
    t.expect(h1 && h1->to_string() == "Z/2" && h3 && h3->to_string() == "Z", "H_*(RP^3)");
    // One vertex, one edge, one triangle with faces (e, s0 v, e): the boundary is 2e, and the
    // space the projective plane.
    const auto e = SimplexRef::nondegenerate(1, 0);
    const auto v = SimplexRef::nondegenerate(0, 0);
    const auto rp2 = SimplicialSet::make(1, {{{v, v}}, {{e, SimplexRef::point(1, 0), e}}});
    t.expect(betti(rp2) == std::vector<std::size_t>{1, 1, 1}, "RP^2 from its faces");
    const auto bad = SimplicialSet::make(2, {{{SimplexRef::nondegenerate(0, 1), v}},
                                             {{e, e, e}}});
    t.expect(!bad, "the simplicial identities fail");
    t.expect(!SimplicialSet::make(1, {{{v}}}), "an edge has two faces");
    const auto x = SimplicialSet::sphere(2);
    const auto top = SimplexRef::nondegenerate(2, 0);
    const auto s = x ? x->degeneracy(top, 1) : make_error<SimplexRef>(x.error());
    t.expect(s && x->face(*s, 1) == Result<SimplexRef>{top} &&
                 x->face(*s, 2) == Result<SimplexRef>{top},
             "d_j s_j = id = d_{j+1} s_j");
    t.expect(x && !x->face(top, 3), "no such face");
}
auto squares(TestContext& t) -> void {
    // Sq^k x^m = C(m, k) x^{m+k} in H*(RP^n; Z/2) (Hatcher, section 4.L).
    const auto x = SimplicialSet::real_projective_space(6);
    if (!x) {
        t.expect(false, "RP^6");
        return;
    }
    for (std::size_t m = 1; m <= 5; ++m) {
        for (std::size_t k = 0; m + k <= 6; ++k) {
            const auto square = steenrod_square(*x, Cochain{1}, m, k);
            std::size_t binomial = 1;
            for (std::size_t i = 0; i < k; ++i) {
                binomial = binomial * (m > i ? m - i : 0) / (i + 1);
            }
            t.expect(square && nonzero(*square) == (binomial % 2 == 1), "Sq^k x^m");
        }
    }
    // The generator of H^2(CP^2) squares to the generator of H^4.
    const auto plane = SimplicialSet::from_complex(complex_projective_plane());
    const auto u = plane ? cohomology_basis(*plane, 2)
                         : make_error<std::vector<Cochain>>(plane.error());
    const auto square = u && u->size() == 1 ? steenrod_square(*plane, u->front(), 2, 2)
                                            : make_error<Cochain>(MathError::domain_error);
    const auto exact = square ? is_coboundary(*plane, *square, 4)
                              : make_error<bool>(square.error());
    t.expect(exact && !*exact, "Sq^2 on CP^2");
    t.expect(!steenrod_square(*x, Cochain{}, 1, 1), "wrong length");
    constexpr auto most = std::numeric_limits<std::size_t>::max();
    t.expect(coboundary(*x, Cochain{}, most) == Result<Cochain>{Cochain{}} && coboundary(*x, Cochain{}, most - 1) == Result<Cochain>{Cochain{}},
             "no cochains in the largest degrees");
    t.expect(!cup_i(*x, Cochain{1}, 1, Cochain{1}, 1, 2), "i above the degrees");
}
auto cones(TestContext& t) -> void {
    const auto hexagon = circle(6).value_or(SimplicialComplex{});
    const auto triangle = circle(3).value_or(SimplicialComplex{});
    const auto twice = mapping_cone(hexagon, triangle, {0, 1, 2, 0, 1, 2});
    const auto c = twice ? twice->chain_complex() : make_error<ChainComplex>(twice.error());
    const auto h1 = c ? homology(*c, 1) : make_error<HomologyGroup>(c.error());
    t.expect(h1 && h1->to_string() == "Z/2", "the cone of degree 2 is the projective plane");
    t.expect(!mapping_cone(hexagon, triangle, {0, 1, 2}), "too few images");
    // CP^2 is the cone of the Hopf map: invariant one. S^2 v S^4: invariant zero.
    const auto hopf = hopf_invariant(complex_projective_plane(), 2);
    t.expect(hopf && hopf->abs() == BigInt::from_i64(1), "the Hopf map");
    const auto trivial = wedge(sphere(2).value_or(SimplicialComplex{}), 0,
                               sphere(4).value_or(SimplicialComplex{}), 0);
    const auto zero = trivial ? hopf_invariant(*trivial, 2) : make_error<BigInt>(trivial.error());
    t.expect(zero && zero->is_zero(), "the constant map");
    t.expect(!hopf_invariant(torus(), 1), "H^1 of the torus is not Z");
}
auto pairs(TestContext& t) -> void {
    // The disc relative to its boundary circle.
    const auto disc = SimplicialComplex::from_facets({{0, 1, 2}}).value_or(SimplicialComplex{});
    const auto rim = circle(3).value_or(SimplicialComplex{});
    const auto s = pair_sequence(disc, rim, 2);
    using D = std::vector<std::array<std::size_t, 3>>;
    t.expect(s && s->dimensions == D{{1, 1, 0}, {1, 0, 0}, {0, 0, 1}} && is_exact(*s), "(D^2, S^1)");
    t.expect(s && s->maps[2][2] == ModMatrix{{1}}, "the connecting map is an isomorphism");
    if (s) {
        auto broken = *s;
        broken.maps[2][2] = ModMatrix{{0}};
        t.expect(!is_exact(broken), "a wrong map is noticed");
    }
    t.expect(!pair_sequence(rim, disc, 2), "not a subcomplex");
    t.expect(!pair_sequence(disc, rim, 4), "not a prime");
    const auto two = hurewicz(sphere(2).value_or(SimplicialComplex{}));
    t.expect(two && *two && (*two)->degree == 2 && (*two)->group == AbelianGroup{1, {}}, "pi_2 S^2");
    const auto point = hurewicz(disc);
    t.expect(point && !*point, "contractible");
    t.expect(hurewicz(torus()) == std::unexpected(MathError::domain_error), "not simply connected");
}
auto models(TestContext& t) -> void {
    const auto power = [](std::size_t g, std::size_t n) {
        return GradedPolynomial{{BigRational::from_int(1), std::vector<std::size_t>(n, g)}};
    };
    const auto ranks = [](const Result<MinimalModel>& m) {
        return m ? m->ranks : std::vector<std::size_t>{};
    };
    using R = std::vector<std::size_t>;
    t.expect(ranks(sullivan_model({{2}, {power(0, 2)}}, 6)) == R{0, 0, 1, 1, 0, 0, 0}, "S^2");
    t.expect(ranks(sullivan_model({{3}, {}}, 6)) == R{0, 0, 0, 1, 0, 0, 0}, "S^3");
    t.expect(ranks(sullivan_model({{2}, {power(0, 4)}}, 8)) == R{0, 0, 1, 0, 0, 0, 0, 1, 0}, "CP^3");
    // S^2 v S^2: the free graded Lie algebra on two odd letters has 2, 3, 2, 3 (Hilton).
    const GradedPolynomial xy{{BigRational::from_int(1), {0, 1}}};
    t.expect(ranks(sullivan_model({{2, 2}, {power(0, 2), power(1, 2), xy}}, 5)) ==
                 R{0, 0, 2, 3, 2, 3},
             "S^2 v S^2");
    // S^3 v S^3: necklaces on two even letters, 2, 1, 2, 3 in degrees 3, 5, 7, 9.
    t.expect(ranks(sullivan_model({{3, 3}, {xy}}, 9)) == R{0, 0, 0, 2, 0, 1, 0, 2, 0, 3},
             "S^3 v S^3");
    t.expect(!sullivan_model({{1}, {}}, 4), "not simply connected");
    t.expect(!sullivan_model({{2, 3}, {{power(0, 1).front(), power(1, 1).front()}}}, 4),
             "not homogeneous");
}
auto spheres(TestContext& t) -> void {
    const auto pi = [](std::size_t i, std::size_t n) {
        const auto g = sphere_homotopy_group(i, n);
        return g ? g->to_string() : std::string{to_string_view(g.error())};
    };
    t.expect_eq(pi(3, 2), std::string{"Z"}, "the Hopf map");
    t.expect_eq(pi(6, 3), std::string{"Z/12"}, "pi_6 S^3");
    t.expect_eq(pi(7, 4), std::string{"Z + Z/12"}, "pi_7 S^4");
    t.expect(sphere_homotopy_group(10, 4).value_or(AbelianGroup{}) ==
                 AbelianGroup{0, {BigInt::from_i64(3), BigInt::from_i64(24)}},
             "pi_10 S^4");
    t.expect_eq(pi(11, 6), std::string{"Z"}, "pi_11 S^6");
    t.expect_eq(pi(2, 5), std::string{"0"}, "below the dimension");
    t.expect_eq(pi(4, 1), std::string{"0"}, "the circle");
    t.expect(!sphere_homotopy_group(20, 3) && !sphere_homotopy_group(0, 1), "outside the table");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.homotopy")
        .test("simplicial sets", simplicial_sets)
        .test("Steenrod squares", squares)
        .test("cones and the Hopf invariant", cones)
        .test("pairs and Hurewicz", pairs)
        .test("minimal models", models)
        .test("homotopy groups of spheres", spheres)
        .run();
}
