// Tests for nimblecas.planar_graphs. The numbers of faces of the solids are Euclid's; the dual of the
// cube is the octahedron; a tree is one face; K4 and K2,3 are the graphs that keep others from being
// outerplanar (Chartrand and Harary).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.planar_graphs;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::planar_graphs;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// The value in a result that may also be "none", which is an error here.
auto present(const auto& result) {
    return result.and_then([](const auto& found) {
        using Found = std::remove_cvref_t<decltype(*found)>;
        return found ? Result<Found>{*found} : make_error<Found>(MathError::undefined_value);
    });
}

constexpr auto kDomain = std::unexpected(MathError::domain_error);

auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return Graph::make(n, std::move(edges)).value_or(Graph{}); }
auto rotation_of(const Graph& g) -> Rotation { return planarity(g).transform([&](const auto& value) -> Rotation { return value.rotation; }).value_or(Rotation{}); }

auto turn(GridPoint a, GridPoint b, GridPoint c) -> std::int64_t {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}
auto between(GridPoint a, GridPoint b, GridPoint c) -> bool {
    return turn(a, b, c) == 0 && std::min(a, b) <= c && c <= std::max(a, b);
}
// Whether the segments meet anywhere but in a common end.
auto collide(GridPoint a, GridPoint b, GridPoint c, GridPoint d) -> bool {
    const auto inside = [](GridPoint p, GridPoint q, GridPoint r) { return r != p && r != q && between(p, q, r); };
    const auto sign = [](std::int64_t v) { return (v > 0) - (v < 0); };
    return inside(a, b, c) || inside(a, b, d) || inside(c, d, a) || inside(c, d, b) ||
           (sign(turn(a, b, c)) * sign(turn(a, b, d)) < 0 && sign(turn(c, d, a)) * sign(turn(c, d, b)) < 0);
}
auto clean(const Graph& g, const std::vector<GridPoint>& at) -> bool {
    for (const Edge& e : g.edges()) {
        for (const Edge& f : g.edges()) {
            if (e != f && collide(at.at(e.from), at.at(e.to), at.at(f.from), at.at(f.to))) {
                return false;
            }
        }
    }
    return std::set<GridPoint>(std::from_range, at).size() == at.size();
}

auto faces_and_duals(TestContext& t) -> void {
    t.with(cycle_graph(3), "cycle_graph gives a value", [&](const Graph& triangle) {
        t.with(faces(triangle, rotation_of(triangle)), "faces gives a value", [&](const auto& two) {
            t.expect(two.size() == 2 && two.front().vertices == std::vector<Vertex>{0, 1, 2} && two.front().edges == std::vector<EdgeId>{0, 1, 2}, "a triangle has two sides");
        });
        t.with(path_graph(3), "path_graph gives a value", [&](const Graph& path) {
            t.with(faces(path, rotation_of(path)), "faces gives a value", [&](const auto& one) {
                t.expect(one.size() == 1 && one.front().edges == std::vector<EdgeId>{0, 1, 1, 0}, "around a tree");
            });
        });
        const Graph lonely = graph(2, {});
        t.expect(faces(lonely, rotation_of(lonely)) == std::vector<FaceWalk>{{.vertices = {0}, .edges = {}}, {.vertices = {1}, .edges = {}}}, "around single vertices");

        t.with(hypercube_graph(3), "hypercube_graph gives a value", [&](const Graph& cube) {
            t.with(dual_graph(cube, rotation_of(cube)), "dual_graph gives a value", [&](const auto& dual) {
                t.expect(dual.faces.size() == 6 && dual.graph.vertex_count() == 6 && dual.graph.edge_count() == 12, "six faces");
                const std::vector<std::size_t> steps{1, 2};
                t.with(circulant_graph(6, steps), "circulant_graph gives a value", [&](const Graph& octahedron) {
                    t.expect_that(find_isomorphism(dual.graph, octahedron), [&](const auto& value) {
                        return value.has_value();
                    }, "the dual of the cube is the octahedron");
                });
                t.expect(rotation_genus(dual.graph, dual.rotation) == std::size_t{0}, "and drawn in the plane");
            });
        });
        const Graph loop = graph(1, {{0, 0}});
        t.expect_that(dual_graph(loop, rotation_of(loop)), [&](const auto& value) { return value.graph == graph(2, {{0, 1}}); }, "a loop separates two faces");
        t.expect(!dual_graph(lonely, rotation_of(lonely)), "not connected");
        t.expect(faces(triangle, {{0, 2}, {0, 1}, {1, 1}}) == kDomain && faces(triangle, {{0, 2}, {0, 1}}) == kDomain && faces(triangle, {{0, 2}, {0, 1}, {1}}) == kDomain && faces(triangle, {{0, 2}, {0, 1}, {1, 9}}) == kDomain, "not rotations");
    });
}

auto genus(TestContext& t) -> void {
    // K5 with the neighbours v + 1, v + 2, v + 4, v + 3 around each v is on the torus: 5 - 10 + 5 = 0.
    t.with(complete_graph(5), "complete_graph gives a value", [&](const Graph& k5) {
        std::map<std::pair<Vertex, Vertex>, EdgeId> id;
        for (EdgeId e = 0; e < k5.edge_count(); ++e) {
            id[{k5.edges()[e].from, k5.edges()[e].to}] = e;
            id[{k5.edges()[e].to, k5.edges()[e].from}] = e;
        }
        Rotation around(5);
        for (Vertex v = 0; v < 5; ++v) {
            for (const std::size_t d : {1, 2, 4, 3}) {
                around[v].push_back(id.at({v, (v + d) % 5}));
            }
        }
        t.expect_that(faces(k5, around), [&](const auto& value) { return value.size() == 5 && rotation_genus(k5, around) == std::size_t{1}; }, "K5 on the torus");
    });
    t.expect(rotation_genus(graph(3, {}), Rotation(3)) == std::size_t{0} && rotation_genus(Graph{}, {}) == std::size_t{0}, "no edges");
}

auto drawings(TestContext& t) -> void {
    t.with(zip_results(complete_graph(4), hypercube_graph(3), grid_graph(7, 5), path_graph(9)), "complete_graph, hypercube_graph, grid_graph and path_graph give values", [&](const auto& made) {
        const auto& [first, second, third, fourth] = made;
        for (const auto& g : {first, second, third, fourth, graph(7, {}),
                              graph(6, {{0, 1}, {1, 2}, {2, 0}, {3, 4}}), graph(6, {{0, 1}, {0, 2}, {0, 3}, {0, 4}, {0, 5}}), graph(3, {}), graph(2, {{0, 1}}), Graph{}}) {
            t.with(planar_drawing(g), "planar_drawing gives a value", [&](const auto& at) {
                const auto n = static_cast<std::int64_t>(g.vertex_count());
                t.expect(at.size() == g.vertex_count() && clean(g, at), g.to_string());
                t.expect(n < 3 || std::ranges::all_of(at, [n](GridPoint p) { return p.x >= 0 && p.y >= 0 && p.x <= 2 * n - 4 && p.y <= n - 2; }), "on the grid");
            });
        }
    });
    t.with(grid_graph(150, 150), "grid_graph gives a value", [&](const auto& value) {
        const auto large = planar_drawing(value);
        t.expect(large.has_value() && std::set<GridPoint>(std::from_range, *large).size() == 22500, "a large grid");
    });
    t.expect_that(complete_graph(5), [&](const auto& value) { return planar_drawing(value) == kDomain; }, "K5");
    t.expect_that(zip_results(grid_graph(3, 3), path_graph(2)), [&](const auto& made) {
        const auto& [first, second] = made;
        return triangulated(first)->edge_count() == 21 && !triangulated(second) && triangulated(graph(5, {}))->edge_count() == 9;
    }, "3 n - 6");
}

auto convex(TestContext& t) -> void {
    // The square face outside has radius 1. By symmetry the inner square has a radius r with
    // 3 r = 1 + 2 r cos(90 degrees), so r = 1/3.
    t.with(hypercube_graph(3), "hypercube_graph gives a value", [&](const Graph& cube) {
        t.with(convex_drawing(cube), "convex_drawing gives a value", [&](const auto& at) {
            std::vector<double> radii;
            for (const auto& [x, y] : at) {
                radii.push_back(std::hypot(x, y));
            }
            std::ranges::sort(radii);
            t.expect(std::ranges::all_of(radii | std::views::take(4), [](double r) { return std::abs(r - 1.0 / 3) < 1e-14; }) && std::ranges::all_of(radii | std::views::drop(4), [](double r) { return std::abs(r - 1.0) < 1e-14; }), "the cube");
        });
        t.expect_that(cycle_graph(6), [&](const auto& value) { return convex_drawing(value).has_value(); }, "a polygon");
        t.expect(convex_drawing(graph(5, {{0, 1}, {1, 2}, {2, 3}, {3, 0}, {0, 4}, {4, 2}}), 0) == std::unexpected(MathError::not_implemented), "a vertex with two neighbours inside");
        t.expect_that(complete_graph(5), [&](const auto& value) {
            return convex_drawing(value) == kDomain && convex_drawing(graph(4, {{0, 1}})) == kDomain && convex_drawing(cube, 6) == kDomain;
        }, "refused");
    });
}

auto relaxed(TestContext& t) -> void {
    // Two vertices with an edge: they push each other apart by length^2 / d and the edge pulls by d^2 / length, so d is the length.
    t.with(path_graph(2), "path_graph gives a value", [&](const Graph& g) {
        t.expect_that(relaxed_drawing(g, {{0.0, 0.0}, {3.0, 4.0}}, {.length = 50.0}), [](const Places& at) { return std::abs(std::hypot(at[1].first - at[0].first, at[1].second - at[0].second) - 50.0) < 1e-6; }, "the length of an edge");
        t.expect(relaxed_drawing(g, {{0.0, 0.0}}) == std::unexpected(MathError::domain_error) && relaxed_drawing(g, {{0.0, 0.0}, {1e10, 0.0}}) == std::unexpected(MathError::domain_error) &&
                     relaxed_drawing(g, {{0.0, 0.0}, {1.0, 0.0}}, {.length = 0.0}) == std::unexpected(MathError::domain_error),
                 "refused");
    });
}

auto outerplanar(TestContext& t) -> void {
    using Order = std::optional<std::vector<Vertex>>;
    const Graph k23 = graph(5, {{0, 2}, {0, 3}, {0, 4}, {1, 2}, {1, 3}, {1, 4}});
    t.expect_that(zip_results(complete_graph(4).and_then([&](const auto& value) { return outerplanar_order(value); }), outerplanar_order(k23)), [&](const auto& made) {
        const auto& [first, second] = made;
        return first == Order{} && second == Order{};
    }, "K4 and K2,3");
    // A hexagon with three chords: the order must be the hexagon.
    t.with(present(outerplanar_order(graph(6, {{0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 5}, {5, 0}, {0, 2}, {2, 4}, {4, 0}}))), "outerplanar_order gives a value", [&](const auto& order) {
        bool around = true;
        for (std::size_t i = 0; i < 6; ++i) {
            const std::size_t next = (i + 1) % 6;
            const std::size_t step = (order.at(next) + 6 - order.at(i)) % 6;
            around = around && (step == 1 || step == 5);
        }
        t.expect(around, "a hexagon with chords");
    });
    t.expect_that(present(outerplanar_order(Graph{})), [&](const auto& value) { return value.empty(); }, "nothing");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.planar_graphs")
        .test("faces and duals", faces_and_duals)
        .test("genus", genus)
        .test("drawings", drawings)
        .test("convex", convex)
        .test("relaxed", relaxed)
        .test("outerplanar", outerplanar)
        .run();
}
