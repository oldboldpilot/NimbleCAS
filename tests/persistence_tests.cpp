// Tests for nimblecas.persistence with values derived by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.homology;
import nimblecas.persistence;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::topology;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto interval(std::int64_t birth, std::int64_t death) -> DiagramPoint { return {q(birth), q(death)}; }
auto forever(std::int64_t birth) -> DiagramPoint { return {q(birth), std::nullopt}; }
auto barcode(const Result<Filtration>& f, int dimension, std::uint32_t p = 2) -> Diagram {
    if (!f) {
        return {forever(-1)};
    }
    const auto pairs = persistent_homology(*f, p);
    return pairs ? diagram(*f, *pairs, dimension).value_or(Diagram{forever(-2)})
                 : Diagram{forever(-3)};
}
auto complex_of(std::vector<Simplex> facets) -> SimplicialComplex {
    return SimplicialComplex::from_facets(std::move(facets)).value_or(SimplicialComplex{});
}
auto value_is(const Result<std::optional<BigRational>>& r, const BigRational& v) -> bool {
    return r && *r && **r == v;
}

auto rips(TestContext& t) -> void {
    // The corners of a unit square: the loop lives from the sides (1) to the diagonals (2).
    const auto square = squared_distances({{q(0), q(0)}, {q(1), q(0)}, {q(1), q(1)}, {q(0), q(1)}});
    const auto f = square ? vietoris_rips(*square, 3) : make_error<Filtration>(MathError::domain_error);
    t.expect(barcode(f, 1) == Diagram{interval(1, 2)}, "the loop of the square");
    t.expect(barcode(f, 0) == Diagram{forever(0), interval(0, 1), interval(0, 1), interval(0, 1)},
             "components of the square");
    t.expect(barcode(f, 2).empty(), "no voids");
    const auto line = squared_distances({{q(0)}, {q(1)}, {q(3)}});
    const auto g = line ? vietoris_rips(*line, 1) : make_error<Filtration>(MathError::domain_error);
    t.expect(barcode(g, 0, 3) == Diagram{forever(0), interval(0, 1), interval(0, 4)},
             "three points on a line");
    t.expect(barcode(g, 1) == Diagram{forever(9)}, "the unfilled triangle");
    t.expect(!vietoris_rips({{q(0), q(1)}, {q(2), q(0)}}, 1), "not symmetric");
    t.expect(!vietoris_rips({{q(1)}}, 1), "diagonal");
    t.expect(!squared_distances({{q(0)}, {q(0), q(1)}}), "dimensions differ");
    t.expect(f && !persistent_homology(*f, 6), "6 is not a prime");
    t.expect(!Filtration::make({{{0, 1}, q(0)}}), "an edge without its ends");
    t.expect(!Filtration::make({{{0}, q(1)}, {{1}, q(0)}, {{0, 1}, q(0)}}), "a face that comes late");
}
auto cech(TestContext& t) -> void {
    // An acute triangle: sides squared 16, 13, 13; the circumradius squared is 169/36.
    const auto f = cech_plane({{q(0), q(0)}, {q(4), q(0)}, {q(2), q(3)}}, 2);
    t.expect(barcode(f, 1) == Diagram{DiagramPoint{q(4), q(169, 36)}}, "acute triangle");
    // A right angle: the triangle is filled when its longest side appears.
    const auto g = cech_plane({{q(0), q(0)}, {q(2), q(0)}, {q(0), q(2)}}, 2);
    t.expect(barcode(g, 1).empty(), "right triangle");
    t.expect(barcode(g, 0) == Diagram{forever(0), interval(0, 1), interval(0, 1)}, "components");
    const auto limited = cech_plane({{q(0), q(0)}, {q(4), q(0)}, {q(2), q(3)}}, 2, q(4));
    t.expect(barcode(limited, 1) == Diagram{forever(4)}, "cut at the limit");
}
auto nerves(TestContext& t) -> void {
    // Three arcs covering a circle.
    const auto f = nerve({{0, 1}, {1, 2}, {2, 0}}, 2);
    t.expect(barcode(f, 1) == Diagram{forever(0)}, "nerve of three arcs");
    const auto g = nerve({{0, 1}, {1, 2}, {2, 0}}, 2, {q(1), q(2), q(3)});
    t.expect(barcode(g, 1) == Diagram{forever(2)} || barcode(g, 1) == Diagram{forever(3)},
             "the loop closes with the last overlap");
    t.expect(!nerve({{5}}, 1, {q(0)}), "no time for point 5");
}
auto distances(TestContext& t) -> void {
    const Diagram a{interval(0, 4)};
    const Diagram b{interval(1, 5)};
    t.expect(value_is(bottleneck_distance(a, b), q(1)), "shifted interval");
    t.expect(value_is(bottleneck_distance(a, {}), q(2)), "to the diagonal");
    const Diagram c{interval(0, 4), interval(10, 11)};
    const Diagram d{interval(0, 5)};
    t.expect(value_is(bottleneck_distance(c, d), q(1)), "bottleneck");
    t.expect(value_is(wasserstein_power(c, d, 1), q(3, 2)), "W_1");
    t.expect(value_is(wasserstein_power(c, d, 2), q(5, 4)), "W_2 squared");
    t.expect(value_is(bottleneck_distance({forever(0)}, {forever(7)}), q(7)), "classes that stay");
    const auto infinite = bottleneck_distance({forever(0)}, {});
    t.expect(infinite && !*infinite, "infinitely far");
    t.expect(!bottleneck_distance({interval(2, 1)}, {}), "dies before birth");
    t.expect(!wasserstein_power(a, b, 0), "q = 0");
}
auto morse(TestContext& t) -> void {
    const auto check = [&](const SimplicialComplex& k, std::vector<std::size_t> critical,
                           std::string_view name) {
        const auto m = morse_reduction(k);
        std::vector<std::size_t> counts;
        for (int d = 0; m && d <= m->complex.top(); ++d) {
            counts.push_back(m->complex.cells(d));
        }
        t.expect(counts == critical, name);
        const auto c = k.chain_complex();
        for (int d = 0; m && c && d <= k.dimension(); ++d) {
            const auto a = homology(*c, d);
            const auto b = homology(m->complex, d);
            t.expect(a && b && a->to_string() == b->to_string(), name);
        }
    };
    check(sphere(2).value_or(SimplicialComplex{}), {1, 0, 1}, "S^2");
    check(torus(), {1, 2, 1}, "torus");
    check(projective_plane(), {1, 1, 1}, "RP^2");
    check(complex_of({{0, 1, 2, 3}}), {1}, "a ball collapses");
}
auto maps(TestContext& t) -> void {
    const auto square = circle(4).value_or(SimplicialComplex{});
    const VertexMap reflect{0, 3, 2, 1};
    const VertexMap turn{1, 2, 3, 0};
    const auto big = [](std::int64_t v) { return BigInt::from_i64(v); };
    t.expect(simplicial_degree(square, square, reflect) == Result<BigInt>{big(-1)}, "reflection");
    t.expect(simplicial_degree(square, square, turn) == Result<BigInt>{big(1)}, "rotation");
    t.expect(lefschetz_number(square, reflect) == Result<BigInt>{big(2)}, "1 - (-1)");
    t.expect(lefschetz_number(square, turn) == Result<BigInt>{big(0)}, "no fixed points");
    t.expect(lefschetz_number(torus(), {0, 1, 2, 3, 4, 5, 6}) == Result<BigInt>{big(0)},
             "identity: the Euler characteristic");
    // Twice around: a hexagon onto a triangle.
    const auto hexagon = circle(6).value_or(SimplicialComplex{});
    const auto triangle = circle(3).value_or(SimplicialComplex{});
    t.expect(simplicial_degree(hexagon, triangle, {0, 1, 2, 0, 1, 2}) == Result<BigInt>{big(2)},
             "double cover");
    t.expect(!chain_map(square, square, {0, 2, 0, 0}, 1), "not simplicial");
    t.expect(!simplicial_degree(projective_plane(), projective_plane(), {0, 1, 2, 3, 4, 5}),
             "no fundamental class");
}
auto approximation(TestContext& t) -> void {
    const auto big = [](std::int64_t v) { return BigInt::from_i64(v); };
    const auto hexagon = circle(6).value_or(SimplicialComplex{});
    using Points = std::vector<std::vector<BigRational>>;
    const std::vector<BigRational> a{q(1), q(0)};
    const std::vector<BigRational> b{q(-1, 2), q(1)};
    const std::vector<BigRational> c{q(-1, 2), q(-1)};
    t.expect(sphere_map_degree(hexagon, Points{a, b, c, a, b, c}, 1) == Result<BigInt>{big(2)},
             "z -> z^2");
    t.expect(sphere_map_degree(hexagon, Points{a, c, b, a, c, b}, 1) == Result<BigInt>{big(-2)},
             "the conjugate of z^2");
    t.expect(sphere_map_degree(hexagon, Points{a, a, a, a, a, a}, 1) == Result<BigInt>{big(0)},
             "constant");
    // The octahedron, vertices +x, +y, +z, -x, -y, -z.
    std::vector<Simplex> faces;
    for (const std::size_t x : {0, 3}) {
        for (const std::size_t y : {1, 4}) {
            for (const std::size_t z : {2, 5}) {
                faces.push_back({x, y, z});
            }
        }
    }
    const auto octahedron = complex_of(faces);
    const auto axis = [](std::size_t i, std::int64_t sign) {
        std::vector<BigRational> p(3);
        p.at(i) = q(sign);
        return p;
    };
    const Points same{axis(0, 1),  axis(1, 1),  axis(2, 1),
                      axis(0, -1), axis(1, -1), axis(2, -1)};
    const Points antipodal{axis(0, -1), axis(1, -1), axis(2, -1),
                           axis(0, 1),  axis(1, 1),  axis(2, 1)};
    t.expect(sphere_map_degree(octahedron, same, 2) == Result<BigInt>{big(1)}, "identity of S^2");
    t.expect(sphere_map_degree(octahedron, antipodal, 2) == Result<BigInt>{big(-1)}, "antipodal map");
    const auto approx = sphere_approximation(octahedron, same, 2);
    const auto target = sphere(2);
    t.expect(approx && target && chain_map(approx->domain, *target, approx->images, 2).has_value(),
             "the approximation is simplicial");
    const auto triangle = circle(3).value_or(SimplicialComplex{});
    t.expect(sphere_map_degree(triangle, Points{a, {q(-1), q(0)}, b}, 1) ==
                 std::unexpected(MathError::domain_error),
             "an edge through the origin");
    t.expect(sphere_approximation(triangle, Points{a, b, c}, 1, 0) ==
                 std::unexpected(MathError::not_converged),
             "needs a subdivision");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.persistence")
        .test("Vietoris-Rips", rips)
        .test("Cech complexes in the plane", cech)
        .test("nerves", nerves)
        .test("diagram distances", distances)
        .test("discrete Morse theory", morse)
        .test("simplicial maps", maps)
        .test("simplicial approximation", approximation)
        .run();
}
