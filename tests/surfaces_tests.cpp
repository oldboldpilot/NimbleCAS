// Tests for nimblecas.surfaces against textbook values: A. Hatcher, Algebraic Topology (2002),
// and J. Milnor and D. Husemoller, Symmetric Bilinear Forms (1973).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.homology;
import nimblecas.knots;
import nimblecas.surfaces;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::topology;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto name_of(const Result<SurfaceType>& r) -> std::string {
    return r ? r->to_string() : std::string{to_string_view(r.error())};
}
auto abelian(const Result<Presentation>& g) -> std::string {
    if (!g) {
        return "error";
    }
    const auto a = abelianization(*g);
    return a ? a->to_string() : "error";
}
auto complex_of(std::vector<Simplex> facets) -> SimplicialComplex {
    return SimplicialComplex::from_facets(std::move(facets)).value_or(SimplicialComplex{});
}
auto order_of(const Presentation& g) -> std::optional<std::size_t> {
    return group_order(g).value_or(std::nullopt);
}

auto surfaces(TestContext& t) -> void {
    t.expect_eq(name_of(classify_surface(sphere(2).value_or(SimplicialComplex{}))),
                std::string{"sphere"}, "sphere");
    t.expect_eq(name_of(classify_surface(torus())), std::string{"torus"}, "torus");
    t.expect_eq(name_of(classify_surface(klein_bottle())), std::string{"Klein bottle"}, "Klein");
    t.expect_eq(name_of(classify_surface(projective_plane())), std::string{"projective plane"},
                "RP^2");
    t.expect(!classify_surface(complex_of({{0, 1, 2}})), "a disc is not closed");
    // Two spheres touching at a point.
    t.expect(!classify_surface(complex_of({{0, 1, 2}, {0, 1, 3}, {0, 2, 3}, {1, 2, 3},
                                           {0, 4, 5}, {0, 4, 6}, {0, 5, 6}, {4, 5, 6}})),
             "a pinched point");
    // A sphere with two points made one: a pseudomanifold, but no surface.
    t.expect(!classify_surface(complex_of({{0, 1, 6}, {1, 2, 6}, {0, 2, 6}, {3, 4, 6}, {4, 5, 6},
                                           {3, 5, 6}, {0, 1, 3}, {1, 3, 4}, {1, 2, 4}, {2, 4, 5},
                                           {0, 2, 5}, {0, 3, 5}})),
             "a sphere pinched to itself");
    t.expect(!classify_surface(sphere(3).value_or(SimplicialComplex{})), "dimension 3");
    // Polygon words (Hatcher, section 1.2).
    t.expect_eq(name_of(classify_edge_word({1, -1})), std::string{"sphere"}, "a a^-1");
    t.expect_eq(name_of(classify_edge_word({1, 1})), std::string{"projective plane"}, "a a");
    t.expect_eq(name_of(classify_edge_word({1, 2, -1, -2})), std::string{"torus"}, "commutator");
    t.expect_eq(name_of(classify_edge_word({1, 2, -1, 2})), std::string{"Klein bottle"}, "abAb");
    t.expect_eq(name_of(classify_edge_word({1, 2, -1, -2, 3, 4, -3, -4})),
                std::string{"orientable surface of genus 2"}, "genus 2");
    t.expect_eq(name_of(classify_edge_word({1, 1, 2, 2, 3, 3})),
                std::string{"non-orientable surface with 3 crosscaps"}, "three crosscaps");
    t.expect(!classify_edge_word({1, 2, 1}), "a label used once");
    t.expect(!classify_edge_word({}), "empty word");
    t.expect_eq(abelian(edge_word_group({1, 2, -1, -2, 3, 4, -3, -4})), std::string{"Z^4"},
                "H_1 of genus 2");
    t.expect_eq(abelian(edge_word_group({1, -1})), std::string{"0"}, "the sphere");
    t.expect_eq(abelian(edge_word_group({1, 1, 2, 2})), std::string{"Z + Z/2"}, "Klein bottle");
}
auto groups(TestContext& t) -> void {
    const Presentation s3{2, {{1, 1}, {2, 2, 2}, {1, 2, 1, 2}}};
    const Presentation a5{2, {{1, 1}, {2, 2, 2}, {1, 2, 1, 2, 1, 2, 1, 2, 1, 2}}};
    // The binary icosahedral group <a, b | (ab)^2 = a^3 = b^5>: order 120 and perfect.
    const Presentation binary{2, {{1, 2, 1, 2, -1, -1, -1}, {1, 1, 1, -2, -2, -2, -2, -2}}};
    const Presentation quaternion{2, {{1, 1, 1, 1}, {1, 1, -2, -2}, {-2, 1, 2, 1}}};
    t.expect(order_of(s3) == 6U, "S_3");
    t.expect(order_of(a5) == 60U, "A_5");
    t.expect(order_of(quaternion) == 8U, "Q_8");
    t.expect(order_of(binary) == 120U, "binary icosahedral");
    t.expect(abelianization(binary).value_or(AbelianGroup{9, {}}).is_trivial(), "perfect");
    t.expect(triviality(binary) == Result<Triviality>{Triviality::nontrivial}, "perfect, not 1");
    t.expect(triviality(binary, 10) == Result<Triviality>{Triviality::undecided}, "budget");
    // <a, b | a b^2 = b^3 a, b a^2 = a^3 b> is trivial (Miller and Schupp).
    const Presentation hidden{2, {{1, 2, 2, -1, -2, -2, -2}, {2, 1, 1, -2, -1, -1, -1}}};
    t.expect(triviality(hidden) == Result<Triviality>{Triviality::trivial}, "trivial in disguise");
    const Presentation free_abelian{2, {{1, 2, -1, -2}}};
    t.expect(!order_of(free_abelian), "Z^2 is infinite");
    t.expect(triviality(free_abelian) == Result<Triviality>{Triviality::nontrivial}, "Z^2");
    const auto simple = tietze_simplify({3, {{1, 2}, {2, 3}, {1, 1, 1}}});
    t.expect(simple && simple->generators == 1 && simple->relators.size() == 1 &&
                 simple->relators.front().size() == 3,
             "Tietze to <x | x^3>");
    t.expect(!abelianization({1, {{2}}}), "letter out of range");
    t.expect(!group_order({1, {{0}}}), "letter 0");
    const auto pushout = van_kampen({1, {}}, {1, {}}, {{1, 1}}, {{1, 1, 1}});
    t.expect(pushout && abelian(pushout) == "Z", "the trefoil group abelianizes to Z");
    t.expect(!van_kampen({1, {}}, {1, {}}, {{1}}, {}), "image lists differ");
    // Z/7 x| Z/3 doubled along itself; identifying a generator with an inverse would leave Z/3.
    const Presentation frobenius{2, {{1, 1, 1, 1, 1, 1, 1}, {2, 2, 2}, {2, 1, -2, -1, -1}}};
    const auto doubled = van_kampen(frobenius, frobenius, {{1}, {2}}, {{1}, {2}});
    t.expect(doubled && order_of(*doubled) == 21U, "the double of a group along itself");
}
auto complexes(TestContext& t) -> void {
    const auto pi1 = [](const SimplicialComplex& k) {
        const auto g = edge_path_group(k);
        return g ? tietze_simplify(g->presentation) : make_error<Presentation>(g.error());
    };
    const auto rp = pi1(projective_plane());
    t.expect(rp && group_order(*rp) == Result<std::optional<std::size_t>>{2U}, "pi_1 RP^2 = Z/2");
    t.expect_eq(abelian(pi1(torus())), std::string{"Z^2"}, "torus");
    t.expect_eq(abelian(pi1(klein_bottle())), std::string{"Z + Z/2"}, "Klein bottle");
    const auto figure = wedge(circle(3).value_or(SimplicialComplex{}), 0,
                              circle(3).value_or(SimplicialComplex{}), 0);
    const auto free = figure ? pi1(*figure) : make_error<Presentation>(figure.error());
    t.expect(free && free->generators == 2 && free->relators.empty(), "free on two generators");
    t.expect(simply_connected(sphere(2).value_or(SimplicialComplex{})) ==
                 Result<Triviality>{Triviality::trivial},
             "S^2");
    t.expect(simply_connected(complex_projective_plane()) ==
                 Result<Triviality>{Triviality::trivial},
             "CP^2");
    t.expect(simply_connected(torus()) == Result<Triviality>{Triviality::nontrivial}, "torus");
    t.expect(!simply_connected(complex_of({{0}, {1}})), "not connected");
}
auto manifolds(TestContext& t) -> void {
    const auto lens = lens_space_complex(5, 3);
    const auto h1 = lens ? homology(*lens, 1) : make_error<HomologyGroup>(MathError::domain_error);
    const auto h3 = lens ? homology(*lens, 3) : make_error<HomologyGroup>(MathError::domain_error);
    t.expect(h1 && h1->to_string() == "Z/5" && h3 && h3->to_string() == "Z", "L(5, q)");
    t.expect(!lens_space_complex(5, 4) && !lens_space_complex(0, 3), "bad lens space");
    const auto text = [](const Result<std::array<AbelianGroup, 4>>& h) {
        return h ? std::format("{}, {}, {}, {}", (*h)[0].to_string(), (*h)[1].to_string(),
                               (*h)[2].to_string(), (*h)[3].to_string())
                 : std::string{"error"};
    };
    // 0-surgery on the unknot gives S^1 x S^2; p-surgery a lens space; the E8 plumbing bounds
    // the Poincare homology sphere.
    t.expect_eq(text(surgery_homology(IntMatrix::zero(1, 1))), std::string{"Z, Z, Z, Z"},
                "S^1 x S^2");
    t.expect_eq(text(surgery_homology({1, 1, {{BigInt::from_i64(7)}}})),
                std::string{"Z, Z/7, 0, Z"}, "L(7, 1)");
    t.expect_eq(text(surgery_homology(e8_form())), std::string{"Z, 0, 0, Z"},
                "Poincare homology sphere");
    t.expect(!surgery_homology(IntMatrix::zero(1, 2)), "not square");
    // The Borromean rings with framings 0 give the 3-torus.
    const auto borromean = Link::from_braid({1, -2, 1, -2, 1, -2}, 3);
    const auto m = borromean ? linking_matrix(*borromean, {0, 0, 0})
                             : make_error<IntMatrix>(MathError::domain_error);
    t.expect(m && text(surgery_homology(*m)) == "Z, Z^3, Z^3, Z", "T^3");
    t.expect(borromean && !linking_matrix(*borromean, {0}), "framings missing");

    const auto e8 = form_invariants(e8_form());
    t.expect(e8 && e8->even && e8->unimodular && e8->signature == 8 && e8->definite(), "E8");
    t.expect(classify_form(e8_form()) == std::unexpected(MathError::not_implemented), "definite");
    const auto h = hyperbolic_form();
    t.expect(classify_form(h) == Result<std::string>{"1 H"}, "S^2 x S^2");
    // The K3 surface: 2(-E8) + 3H (rank 22, signature -16).
    IntMatrix minus = e8_form();
    for (auto& row : minus.data) {
        for (BigInt& v : row) {
            v = v.negate();
        }
    }
    auto k3 = direct_sum(minus, minus);
    for (int i = 0; k3 && i < 3; ++i) {
        k3 = direct_sum(*k3, h);
    }
    t.expect(k3 && classify_form(*k3) == Result<std::string>{"2 -E8 + 3 H"}, "K3");
    const IntMatrix odd{2, 2, {{BigInt::from_i64(1), BigInt{}}, {BigInt{}, BigInt::from_i64(-1)}}};
    t.expect(classify_form(odd) == Result<std::string>{"1 <1> + 1 <-1>"}, "CP^2 # -CP^2");
    t.expect(!classify_form(IntMatrix::zero(1, 1)), "degenerate");
    t.expect(classify_form(IntMatrix::zero(0, 0)) == Result<std::string>{"0"}, "S^4");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.surfaces")
        .test("closed surfaces", surfaces)
        .test("presentations", groups)
        .test("fundamental groups", complexes)
        .test("3- and 4-manifolds", manifolds)
        .run();
}
