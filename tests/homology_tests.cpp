// Tests for nimblecas.homology against textbook values (A. Hatcher, Algebraic Topology, 2002).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.homology;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::topology;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

// "Z, Z^2, Z": the groups in every degree.
auto groups(const Result<ChainComplex>& c, bool dual = false) -> std::string {
    if (!c) {
        return std::string{to_string_view(c.error())};
    }
    std::string out;
    for (int k = 0; k <= c->top(); ++k) {
        const auto h = dual ? cohomology(*c, k) : homology(*c, k);
        out += (k > 0 ? ", " : "") + (h ? h->to_string() : std::string{"error"});
    }
    return out;
}
auto groups(const SimplicialComplex& k) -> std::string { return groups(k.chain_complex()); }
auto groups(const Result<SimplicialComplex>& k) -> std::string {
    return k ? groups(*k) : std::string{to_string_view(k.error())};
}
auto complex_of(std::vector<Simplex> facets) -> SimplicialComplex {
    return SimplicialComplex::from_facets(std::move(facets)).value_or(SimplicialComplex{});
}

auto smith(TestContext& t) -> void {
    // The worked example of the Smith normal form article: diag(2, 6, 12).
    const auto a = IntMatrix::from_rows({{2, 4, 4}, {-6, 6, 12}, {10, -4, -16}}, 3);
    const auto s = a ? smith_normal_form(*a) : make_error<SmithForm>(MathError::domain_error);
    t.expect(s.has_value(), "the form exists");
    if (s) {
        t.expect(s->invariant_factors == std::vector{big(2), big(6), big(12)}, "diag(2, 6, 12)");
        const auto ua = multiply(s->u, *a);
        const auto uav = ua ? multiply(*ua, s->v) : ua;
        t.expect(uav && *uav == s->d, "u a v = d");
        const auto one = multiply(s->u, s->u_inverse);
        const auto other = multiply(s->v, s->v_inverse);
        t.expect(one && *one == IntMatrix::identity(3) && other && *other == IntMatrix::identity(3),
                 "unimodular");
    }
    t.expect(!IntMatrix::from_rows({{1, 2}, {3}}, 2), "ragged rows");
    t.expect(!multiply(IntMatrix::zero(2, 3), IntMatrix::zero(2, 3)), "shapes");
    t.expect(!smith_normal_form(IntMatrix{2, 2, {}}), "missing rows");
}
auto forms(TestContext& t) -> void {
    // The E8 form is even, unimodular and positive definite; the hyperbolic plane has signature 0.
    const auto e8 = IntMatrix::from_rows({{2, 1, 0, 0, 0, 0, 0, 0},
                                          {1, 2, 1, 0, 0, 0, 0, 0},
                                          {0, 1, 2, 1, 0, 0, 0, 0},
                                          {0, 0, 1, 2, 1, 0, 0, 0},
                                          {0, 0, 0, 1, 2, 1, 0, 1},
                                          {0, 0, 0, 0, 1, 2, 1, 0},
                                          {0, 0, 0, 0, 0, 1, 2, 0},
                                          {0, 0, 0, 0, 1, 0, 0, 2}},
                                         8);
    t.expect(e8 && determinant(*e8) == Result<BigInt>{big(1)}, "det E8 = 1");
    t.expect(e8 && inertia(*e8) == Result<Inertia>{Inertia{8, 0, 0}}, "E8 is positive definite");
    const auto h = IntMatrix::from_rows({{0, 1}, {1, 0}}, 2);
    t.expect(h && inertia(*h) == Result<Inertia>{Inertia{1, 1, 0}}, "hyperbolic plane");
    t.expect(h && determinant(*h) == Result<BigInt>{big(-1)}, "det H");
    t.expect(inertia(IntMatrix::zero(2, 2)) == Result<Inertia>{Inertia{0, 0, 2}}, "zero form");
    t.expect(determinant(IntMatrix::zero(0, 0)) == Result<BigInt>{big(1)}, "empty determinant");
    t.expect(!determinant(IntMatrix::zero(1, 2)), "not square");
    const auto skew = IntMatrix::from_rows({{0, 1}, {0, 0}}, 2);
    t.expect(skew && !inertia(*skew), "not symmetric");
}
auto surfaces(TestContext& t) -> void {
    t.expect_eq(groups(sphere(0)), std::string{"Z^2"}, "S^0");
    t.expect_eq(groups(circle(5)), std::string{"Z, Z"}, "circle");
    t.expect_eq(groups(sphere(2)), std::string{"Z, 0, Z"}, "S^2 (Corollary 2.14)");
    t.expect_eq(groups(sphere(4)), std::string{"Z, 0, 0, 0, Z"}, "S^4");
    t.expect_eq(groups(torus()), std::string{"Z, Z^2, Z"}, "torus (Example 2.3)");
    t.expect_eq(groups(klein_bottle()), std::string{"Z, Z + Z/2, 0"}, "Klein bottle (Example 2.47)");
    t.expect_eq(groups(projective_plane()), std::string{"Z, Z/2, 0"}, "RP^2 (Example 2.42)");
    t.expect_eq(groups(complex_projective_plane()), std::string{"Z, 0, Z, 0, Z"}, "CP^2");
    const auto cp2 = complex_projective_plane();
    t.expect(cp2.faces(0).size() == 9 && cp2.faces(1).size() == 36 && cp2.faces(2).size() == 84 &&
                 cp2.faces(3).size() == 90 && cp2.faces(4).size() == 36,
             "f-vector of the 9-vertex CP^2");
    t.expect_eq(groups(projective_plane().chain_complex(), true), std::string{"Z, 0, Z/2"},
                "cohomology of RP^2");
    const auto betti = [](const SimplicialComplex& k, std::uint32_t p) {
        const auto c = k.chain_complex();
        return c ? betti_numbers(*c, p).value_or(std::vector<std::size_t>{})
                 : std::vector<std::size_t>{};
    };
    t.expect(betti(klein_bottle(), 2) == std::vector<std::size_t>{1, 2, 1}, "Klein bottle mod 2");
    t.expect(betti(klein_bottle(), 3) == std::vector<std::size_t>{1, 1, 0}, "Klein bottle mod 3");
    t.expect(betti(klein_bottle(), 0) == std::vector<std::size_t>{1, 1, 0}, "Klein bottle over Q");
    const auto c = torus().chain_complex();
    t.expect(c && !betti_numbers(*c, 4) && !homology_mod(*c, 1, 1), "not a prime");
}
auto manifolds(TestContext& t) -> void {
    const auto check = [&](const SimplicialComplex& k, bool orientable, std::string_view name) {
        const auto r = examine_pseudomanifold(k);
        t.expect(r.pure && r.pseudomanifold && r.closed && r.orientable == orientable, name);
    };
    check(torus(), true, "torus");
    check(klein_bottle(), false, "Klein bottle");
    check(projective_plane(), false, "RP^2");
    check(complex_projective_plane(), true, "CP^2");
    check(sphere(3).value_or(SimplicialComplex{}), true, "S^3");
    check(sphere(0).value_or(SimplicialComplex{}), true, "S^0");
    const auto disk = examine_pseudomanifold(complex_of({{0, 1, 2}}));
    t.expect(disk.pseudomanifold && !disk.closed && disk.orientable, "a disk has a boundary");
    t.expect(!examine_pseudomanifold(complex_of({{0, 1, 2}, {3, 4}})).pure, "not pure");
    t.expect(!examine_pseudomanifold(complex_of({{0, 1, 2}, {0, 1, 3}, {0, 1, 4}})).pseudomanifold,
             "three triangles on an edge");
    t.expect(!examine_pseudomanifold(complex_of({{0, 1, 2}, {2, 3, 4}})).pseudomanifold,
             "joined at a vertex only");
}
auto cup(TestContext& t) -> void {
    // H^1 x H^1 -> H^2 of the torus is a unimodular alternating form (Example 3.7).
    const auto k = torus();
    const auto c = k.chain_complex();
    if (!c) {
        t.expect(false, "chain complex");
        return;
    }
    const auto one = cohomology(*c, 1);
    const auto two = cohomology(*c, 2);
    if (!one || !two || one->rank() != 2 || two->rank() != 1) {
        t.expect(false, "cohomology of the torus");
        return;
    }
    const auto pairing = [&](std::size_t i, std::size_t j) {
        const auto product = cup_product(k, one->generators[i], 1, one->generators[j], 1);
        const auto value = product ? class_of(*two, *product) : product;
        return value ? value->front() : big(99);
    };
    t.expect(pairing(0, 0).is_zero() && pairing(1, 1).is_zero(), "squares vanish");
    t.expect(pairing(0, 1) == pairing(1, 0).negate(), "anticommutative");
    t.expect(pairing(0, 1).abs() == big(1), "unimodular");
    // The generator of H^2(CP^2) squares to a generator of H^4 (Theorem 3.19).
    const auto cp2 = complex_projective_plane();
    const auto cc = cp2.chain_complex();
    const auto x = cc ? cohomology(*cc, 2) : make_error<HomologyGroup>(MathError::domain_error);
    const auto y = cc ? cohomology(*cc, 4) : make_error<HomologyGroup>(MathError::domain_error);
    if (x && y && x->rank() == 1 && y->rank() == 1) {
        const auto square = cup_product(cp2, x->generators[0], 2, x->generators[0], 2);
        const auto value = square ? class_of(*y, *square) : square;
        t.expect(value && value->front().abs() == big(1), "x^2 generates H^4 of CP^2");
    } else {
        t.expect(false, "cohomology of CP^2");
    }
    // Over Z/2 the generator of H^1(RP^2) has a nonzero square (Theorem 3.19).
    const auto rp = projective_plane();
    const auto rc = rp.chain_complex();
    const auto a = rc ? cohomology_mod(*rc, 1, 2) : make_error<ModGroup>(MathError::domain_error);
    const auto b = rc ? cohomology_mod(*rc, 2, 2) : make_error<ModGroup>(MathError::domain_error);
    if (a && b && a->rank() == 1 && b->rank() == 1) {
        const auto square = cup_product(rp, a->generators[0], 1, a->generators[0], 1);
        const auto value = square ? class_of_mod(*b, *square) : square;
        t.expect(value && value->front() == big(1), "a^2 != 0 in RP^2");
    } else {
        t.expect(false, "cohomology of RP^2 mod 2");
    }
    t.expect(!cup_product(k, Chain{}, 1, Chain{}, 1), "cochains of the wrong length");
}
auto constructions(TestContext& t) -> void {
    const auto c3 = circle(3).value_or(SimplicialComplex{});
    const auto s0 = sphere(0).value_or(SimplicialComplex{});
    const auto rp = projective_plane();
    t.expect_eq(groups(join(s0, s0)), std::string{"Z, Z"}, "S^0 * S^0 = S^1");
    t.expect_eq(groups(join(c3, c3)), std::string{"Z, 0, 0, Z"}, "S^1 * S^1 = S^3");
    t.expect_eq(groups(suspension(rp)), std::string{"Z, 0, Z/2, 0"}, "suspension of RP^2");
    t.expect_eq(groups(wedge(c3, 0, c3, 1)), std::string{"Z, Z^2"}, "two circles");
    t.expect_eq(groups(wedge(torus(), 0, rp, 0)), std::string{"Z, Z^2 + Z/2, Z"}, "torus v RP^2");
    t.expect_eq(groups(disjoint_union(c3, c3)), std::string{"Z^2, Z^2"}, "two disjoint circles");
    t.expect_eq(groups(product(c3, c3)), std::string{"Z, Z^2, Z"}, "S^1 x S^1");
    // Kuenneth (Theorem 3B.6): H_2 = Z/2 (x) Z/2 and H_3 = Tor(Z/2, Z/2).
    t.expect_eq(groups(product(rp, rp)), std::string{"Z, Z/2 + Z/2, Z/2, Z/2, 0"}, "RP^2 x RP^2");
    const auto rc = rp.chain_complex();
    t.expect(rc && groups(tensor_product(*rc, *rc)) == "Z, Z/2 + Z/2, Z/2, Z/2, 0",
             "tensor product of the chain complexes");
    const auto sd = barycentric_subdivision(rp);
    t.expect(sd && sd->complex.faces(2).size() == 60 && sd->carrier.size() == 31, "subdivided RP^2");
    t.expect(sd && groups(sd->complex) == "Z, Z/2, 0", "same homology");
    t.expect(!wedge(c3, 7, c3, 0), "no such vertex");
    t.expect(!circle(2), "a circle needs three vertices");
    t.expect(!SimplicialComplex::from_facets({{1, 1}}), "repeated vertex");
    t.expect(!SimplicialComplex::from_facets({{}}), "empty simplex");
    const auto reduced = [](const SimplicialComplex& k) {
        const auto c = k.chain_complex();
        const auto h = c ? reduced_homology(*c, 0) : make_error<HomologyGroup>(MathError::domain_error);
        return h ? h->to_string() : std::string{"error"};
    };
    t.expect_eq(reduced(s0), std::string{"Z"}, "reduced H_0 of S^0");
    t.expect_eq(reduced(rp), std::string{"0"}, "reduced H_0 of a connected space");
    t.expect_eq(reduced(SimplicialComplex{}), std::string{"error"}, "empty space");
}
auto relative(TestContext& t) -> void {
    // H_n(D^n, S^(n-1)) = Z.
    const auto ball = complex_of({{0, 1, 2, 3}});
    const auto boundary = sphere(2).value_or(SimplicialComplex{});
    t.expect_eq(groups(relative_chain_complex(ball, boundary)), std::string{"0, 0, 0, Z"},
                "(D^3, S^2)");
    // The Moebius band relative to its boundary circle: H_1 = 0 and H_1(M, dM) = Z/2.
    const auto band = complex_of({{0, 1, 2}, {1, 2, 3}, {2, 3, 4}, {3, 4, 0}, {4, 0, 1}});
    const auto edge = complex_of({{0, 2}, {2, 4}, {1, 4}, {1, 3}, {0, 3}});
    t.expect_eq(groups(relative_chain_complex(band, edge)), std::string{"0, Z/2, 0"},
                "(Moebius band, boundary)");
    t.expect(!relative_chain_complex(boundary, ball), "not a subcomplex");
}
auto cells(TestContext& t) -> void {
    // Cellular chains of RP^3 (Example 2.42) and of the lens space L(5, q) (Example 2.43).
    const auto cw = [](std::int64_t d2) {
        return ChainComplex::make({1, 1, 1, 1}, {IntMatrix::zero(1, 1),
                                                 IntMatrix{1, 1, {Chain{big(d2)}}},
                                                 IntMatrix::zero(1, 1)});
    };
    t.expect_eq(groups(cw(2)), std::string{"Z, Z/2, 0, Z"}, "RP^3");
    t.expect_eq(groups(cw(5)), std::string{"Z, Z/5, 0, Z"}, "L(5, q)");
    t.expect_eq(groups(cw(5), true), std::string{"Z, 0, Z/5, Z"}, "cohomology of L(5, q)");
    t.expect(!ChainComplex::make({1, 1, 1}, {IntMatrix::identity(1), IntMatrix::identity(1)}),
             "boundary squared is not 0");
    t.expect(!ChainComplex::make({1, 2}, {IntMatrix::identity(1)}), "wrong shape");

    // The surface of the unit cube, and a square frame of eight squares.
    std::vector<Cube> faces;
    for (std::size_t axis = 0; axis < 3; ++axis) {
        for (const std::int64_t side : {0, 1}) {
            Cube square{{0, 0, 0}, {true, true, true}};
            square.extends[axis] = false;
            square.corner[axis] = side;
            faces.push_back(square);
        }
    }
    t.expect_eq(groups(cubical_complex(faces)), std::string{"Z, 0, Z"}, "surface of a cube");
    std::vector<Cube> frame;
    for (std::int64_t x = 0; x < 3; ++x) {
        for (std::int64_t y = 0; y < 3; ++y) {
            if (x != 1 || y != 1) {
                frame.push_back({{x, y}, {true, true}});
            }
        }
    }
    t.expect_eq(groups(cubical_complex(frame)), std::string{"Z, Z, 0"}, "square annulus");
    t.expect(!cubical_complex({{{0}, {true}}, {{0, 0}, {true, true}}}), "mixed dimensions");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.homology")
        .test("Smith normal form", smith)
        .test("determinant and signature", forms)
        .test("spheres and surfaces", surfaces)
        .test("pseudomanifolds", manifolds)
        .test("cup products", cup)
        .test("constructions", constructions)
        .test("relative homology", relative)
        .test("cell and cubical complexes", cells)
        .run();
}
