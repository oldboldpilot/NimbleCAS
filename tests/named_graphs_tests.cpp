// Tests for nimblecas.named_graphs. The numbers of vertices and edges, girth, diameter, order of the
// automorphism group and chromatic number of the named graphs are those published in Wolfram MathWorld and
// in F. Harary, "Graph Theory", and A. E. Brouwer's pages on strongly regular graphs.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.bigint;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_operations;
import nimblecas.graph_symmetry;
import nimblecas.named_graphs;
import nimblecas.planar_graphs;
import nimblecas.subgraphs;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::named_graphs;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr auto kLarge = std::unexpected(MathError::not_implemented);
constexpr std::size_t kMost = std::numeric_limits<std::size_t>::max();

using Sizes = std::vector<std::size_t>;

// An absent graph becomes the empty one, which fails the tests that use it.
auto built(const Result<Graph>& g) -> Graph { return g.value_or(Graph{}); }
auto graph(std::size_t n, std::vector<Edge> edges) -> Graph { return built(Graph::make(n, std::move(edges))); }
auto alike(const Result<Graph>& g, const Result<Graph>& h) -> bool {
    return zip_results(g, h).and_then(unpacked([](const Graph& a, const Graph& b) { return graph_symmetry::isomorphism(a, b); })).transform([](const auto& map) { return map.has_value(); }).value_or(false);
}
auto edges_in(const Result<Graph>& g) -> Result<std::size_t> { return g.transform([](const Graph& h) { return h.edge_count(); }); }
auto vertices_in(const Result<Graph>& g) -> Result<std::size_t> { return g.transform([](const Graph& h) { return h.vertex_count(); }); }
auto girth(const Graph& g) -> Result<std::size_t> { return shortest_cycle(g).transform([](const std::vector<EdgeId>& c) { return c.size(); }); }
// domain_error also for a graph that is not connected.
auto width(const Graph& g) -> Result<std::size_t> {
    return diameter(g).and_then([](const std::optional<Diameter>& d) -> Result<std::size_t> { return d ? Result<std::size_t>{d->hops} : kDomain; });
}
auto symmetries(const Graph& g) -> Result<std::string> {
    return graph_symmetry::automorphisms(g).transform([](const graph_symmetry::Symmetries& s) { return s.order.to_string(); });
}
// What was found instead, for the report.
template <class T>
auto shown(const Result<T>& r) -> std::string {
    return r.transform([](const T& v) { return std::format("{}", v); }).value_or("an error");
}

struct Published {
    NamedGraph which;
    std::size_t vertices;
    std::size_t edges;
    std::size_t girth;  // 0: no cycle
    std::size_t diameter;
    std::string_view symmetries;
    std::size_t colours;  // 0: not compared
};

auto published(TestContext& t) -> void {
    using enum NamedGraph;
    const std::vector<Published> all{
        {bull, 5, 5, 3, 3, "2", 3},
        {butterfly, 5, 6, 3, 2, "8", 3},
        {claw, 4, 3, 0, 2, "6", 2},
        {dart, 5, 6, 3, 2, "2", 3},
        {diamond, 4, 5, 3, 2, "4", 3},
        {gem, 5, 7, 3, 2, "2", 3},
        {house, 5, 6, 3, 2, "2", 3},
        {net, 6, 6, 3, 3, "6", 3},
        {paw, 4, 4, 3, 2, "2", 3},
        {golomb, 10, 18, 3, 3, "6", 4},
        {moser_spindle, 7, 11, 3, 2, "8", 4},
        {wagner, 8, 12, 4, 2, "16", 3},
        {tetrahedron, 4, 6, 3, 1, "24", 4},
        {cube, 8, 12, 4, 3, "48", 2},
        {octahedron, 6, 12, 3, 2, "48", 3},
        {dodecahedron, 20, 30, 5, 5, "120", 3},
        {icosahedron, 12, 30, 3, 3, "120", 4},
        {cuboctahedron, 12, 24, 3, 3, "48", 3},
        {icosidodecahedron, 30, 60, 3, 5, "120", 3},
        {truncated_tetrahedron, 12, 18, 3, 3, "24", 3},
        {truncated_cube, 24, 36, 3, 6, "48", 3},
        {truncated_octahedron, 24, 36, 4, 6, "48", 2},
        {truncated_dodecahedron, 60, 90, 3, 10, "120", 3},
        {buckyball, 60, 90, 5, 9, "120", 0},
        {balaban_10_cage, 70, 105, 10, 6, "80", 2},
        {balaban_11_cage, 112, 168, 11, 8, "64", 3},
        {biggs_smith, 102, 153, 9, 7, "2448", 3},
        {bidiakis_cube, 12, 18, 4, 3, "8", 3},
        {coxeter, 28, 42, 7, 4, "336", 3},
        {desargues, 20, 30, 6, 5, "240", 2},
        {duerer, 12, 18, 3, 4, "12", 3},
        {dyck, 32, 48, 6, 5, "192", 2},
        {f26a, 26, 39, 6, 5, "78", 2},
        {foster, 90, 135, 10, 8, "4320", 2},
        {franklin, 12, 18, 4, 3, "48", 2},
        {frucht, 12, 18, 3, 4, "1", 3},
        {gray, 54, 81, 8, 6, "1296", 2},
        {harries, 70, 105, 10, 6, "120", 2},
        {heawood, 14, 21, 6, 3, "336", 2},
        {ljubljana, 112, 168, 10, 8, "168", 2},
        {mcgee, 24, 36, 7, 4, "32", 3},
        {moebius_kantor, 16, 24, 6, 4, "96", 2},
        {nauru, 24, 36, 6, 4, "144", 2},
        {pappus, 18, 27, 6, 4, "216", 2},
        {petersen, 10, 15, 5, 2, "120", 3},
        {tietze, 12, 18, 3, 3, "12", 3},
        {tutte, 46, 69, 4, 8, "3", 3},
        {tutte_12_cage, 126, 189, 12, 6, "12096", 2},
        {tutte_coxeter, 30, 45, 8, 4, "1440", 2},
        {brinkmann, 21, 42, 5, 3, "14", 4},
        {chvatal, 12, 24, 4, 2, "8", 4},
        {clebsch, 16, 40, 4, 2, "1920", 4},
        {folkman, 20, 40, 4, 4, "3840", 2},
        {gewirtz, 56, 280, 4, 2, "80640", 4},
        {higman_sims, 100, 1100, 4, 2, "88704000", 0},
        {hoffman, 16, 32, 4, 4, "48", 2},
        {hoffman_singleton, 50, 175, 5, 2, "252000", 4},
        {holt, 27, 54, 5, 3, "54", 3},
        {m22, 77, 616, 4, 2, "887040", 0},
        {mclaughlin, 275, 15400, 3, 2, "1796256000", 0},
        {meredith, 70, 140, 4, 8, "38698352640", 3},
        {perkel, 57, 171, 5, 3, "3420", 3},
        {robertson, 19, 38, 5, 3, "24", 3},
        {schlaefli, 27, 216, 3, 2, "51840", 9},
        {shrikhande, 16, 48, 3, 2, "192", 4},
        {sylvester, 36, 90, 5, 3, "1440", 4},
        {errera, 17, 45, 3, 4, "20", 4},
        {goldner_harary, 11, 27, 3, 2, "12", 4},
        {groetzsch, 11, 20, 4, 2, "10", 4},
        {herschel, 11, 18, 4, 4, "12", 2},
    };
    t.expect(all.size() == static_cast<std::size_t>(NamedGraph::herschel) + 1, "every name is in the table");
    for (std::size_t i = 0; i < all.size(); ++i) {
        const Published& p = all[i];
        const std::string name = std::format("graph {}", i);
        t.expect(static_cast<std::size_t>(p.which) == i, "the table is in the order of the names");
        t.with(named_graph(p.which), name, [&](const Graph& g) {
            t.expect(g.vertex_count() == p.vertices && g.edge_count() == p.edges, std::format("{}: {} vertices, {} edges", name, g.vertex_count(), g.edge_count()));
            t.expect(edges_in(graph_operations::simple_graph(g)) == p.edges, name + " is simple");
            t.expect(girth(g) == p.girth, std::format("{}: girth {}", name, shown(girth(g))));
            t.expect(width(g) == p.diameter, std::format("{}: diameter {}", name, shown(width(g))));
            const auto order = symmetries(g);
            t.expect(order == std::string{p.symmetries}, std::format("{}: {} automorphisms", name, shown(order)));
            if (p.colours != 0) {
                t.with(optimal_colouring(g), name + " has a colouring", [&](const Colouring& c) {
                    t.expect(c.chromatic_number() == p.colours, std::format("{}: {} to {} colours", name, c.lower_bound, c.colours));
                });
            }
        });
    }
    t.expect(named_graph(static_cast<NamedGraph>(200)) == kDomain, "no such name");
}

auto more_properties(TestContext& t) -> void {
    using enum NamedGraph;
    for (const NamedGraph which : {dodecahedron, icosahedron, cuboctahedron, icosidodecahedron, truncated_tetrahedron, truncated_cube, truncated_octahedron, truncated_dodecahedron, buckyball, tutte, frucht, duerer, herschel, errera, goldner_harary, golomb, moser_spindle}) {
        t.expect_that(named_graph(which).and_then(planarity), [](const Planarity& p) { return p.planar; }, std::format("graph {} is planar", static_cast<int>(which)));
    }
    // The faces of the truncated icosahedron.
    const Graph ball = built(named_graph(buckyball));
    // The search for a colouring does not settle this one: a homomorphism to a triangle does, and a pentagon needs three.
    const auto colours = [&](std::size_t k) {
        return complete_graph(k).and_then([&](const Graph& palette) { return subgraphs::find_embedding(ball, palette, {.kind = subgraphs::EmbeddingKind::homomorphic}); }).transform([](const auto& map) { return map.has_value(); });
    };
    t.expect(colours(3) == true && colours(2) == false, "three colours");
    t.expect_that(planarity(ball).and_then([&](const Planarity& p) { return planar_graphs::faces(ball, p.rotation); }), [](const std::vector<planar_graphs::FaceWalk>& faces) {
        std::map<std::size_t, std::size_t> sizes;
        for (const auto& f : faces) {
            ++sizes[f.edges.size()];
        }
        return sizes == std::map<std::size_t, std::size_t>{{5, 12}, {6, 20}};
    }, "12 pentagons and 20 hexagons");
    // Hoffman's graph has the spectrum of the cube of dimension 4, and is another graph: the same numbers of
    // closed walks of every length.
    const auto walks = [](const graph_operations::IntegerRows& a) {
        auto power = a;
        std::vector<std::int64_t> traces;
        for (int k = 0; k < 16; ++k) {
            std::int64_t trace = 0;
            auto next = power;
            for (std::size_t i = 0; i < a.size(); ++i) {
                trace += power[i][i];
                for (std::size_t j = 0; j < a.size(); ++j) {
                    next[i][j] = 0;
                    for (std::size_t l = 0; l < a.size(); ++l) {
                        next[i][j] += power[i][l] * a[l][j];
                    }
                }
            }
            traces.push_back(trace);
            power = std::move(next);
        }
        return traces;
    };
    const auto matrix = [](const Graph& g) { return graph_operations::adjacency_matrix(g); };
    const Graph tesseract = built(hypercube_graph(4));
    t.expect(zip_results(named_graph(hoffman).and_then(matrix), matrix(tesseract)).transform(unpacked([&](const auto& a, const auto& b) { return walks(a) == walks(b); })).value_or(false), "Hoffman and the cube: the same spectrum");
    t.expect(vertices_in(named_graph(hoffman)) == 16 && !alike(named_graph(hoffman), tesseract), "but not the same graph");
    t.expect(alike(named_graph(clebsch), folded_cube_graph(5)) && alike(named_graph(petersen), odd_graph(3)), "two ways");
    // Strongly regular with the parameters (275, 112, 30, 56) and (100, 22, 0, 6).
    for (const auto& [which, degree, joined, apart] : {std::tuple{mclaughlin, 112, 30, 56}, {higman_sims, 22, 0, 6}, {schlaefli, 16, 10, 8}, {gewirtz, 10, 0, 2}, {m22, 16, 0, 4}}) {
        const auto parameters = std::tuple{degree, joined, apart};
        t.expect_that(named_graph(which).and_then(matrix), [&](const graph_operations::IntegerRows& a) {
            const auto [k, lambda, mu] = parameters;
            bool regular = !a.empty();
            for (std::size_t u = 0; u < a.size(); ++u) {
                for (std::size_t v = 0; v < a.size(); ++v) {
                    const std::int64_t common = std::transform_reduce(a[u].begin(), a[u].end(), a[v].begin(), std::int64_t{0});
                    regular = regular && common == (u == v ? k : a[u][v] != 0 ? lambda : mu);
                }
            }
            return regular;
        }, std::format("graph {} is strongly regular", static_cast<int>(which)));
    }
}

auto families(TestContext& t) -> void {
    t.expect(empty_graph(3) == graph(3, {}) && star_graph(2) == graph(3, {{0, 1}, {0, 2}}) && fan_graph(1) == graph(2, {{0, 1}}) && alike(wheel_graph(3), complete_graph(4)), "stars and wheels");
    t.expect(edges_in(gear_graph(3)) == 9 && vertices_in(helm_graph(3)) == 7 && edges_in(sun_graph(3)) == 9 && edges_in(sunlet_graph(4)) == 8, "sizes");
    t.expect(complete_bipartite_graph(2, 2) == graph(4, {{0, 2}, {0, 3}, {1, 2}, {1, 3}}) && complete_multipartite_graph(Sizes{1, 0, 1, 1}) == complete_graph(3) && edges_in(crown_graph(3)) == 6 && alike(crown_graph(4), hypercube_graph(3)), "parts");
    t.expect(edges_in(windmill_graph(4, 2)) == 12 && book_graph(1) == graph(4, {{0, 1}, {0, 2}, {1, 3}, {2, 3}}) && lollipop_graph(3, 2) == graph(5, {{0, 1}, {0, 2}, {1, 2}, {2, 3}, {3, 4}}) && barbell_graph(3, 0) == graph(6, {{0, 1}, {0, 2}, {1, 2}, {2, 3}, {3, 4}, {3, 5}, {4, 5}}) && edges_in(tadpole_graph(4, 1)) == 5, "glued");
    t.expect(complete_tree(2, 2) == graph(7, {{0, 1}, {0, 2}, {1, 3}, {1, 4}, {2, 5}, {2, 6}}) && complete_tree(0, 5) == graph(1, {}) && complete_tree(1, 3) == path_graph(4) && binomial_tree(2) == graph(4, {{0, 1}, {0, 2}, {2, 3}}), "trees");
    t.expect(spider_graph(Sizes{2, 0, 1}) == graph(4, {{0, 1}, {0, 3}, {1, 2}}) && caterpillar_graph(Sizes{1, 0, 2}) == graph(6, {{0, 1}, {0, 3}, {1, 2}, {2, 4}, {2, 5}}), "more trees");
    t.expect(edges_in(ladder_graph(2)) == 4 && moebius_ladder_graph(2) == complete_graph(4) && alike(antiprism_graph(3), cocktail_party_graph(3)) && alike(prism_graph(4), hypercube_graph(3)), "rings");
    t.expect(edges_in(harary_graph(3, 5)) == 8 && edges_in(harary_graph(4, 7)) == 14 && andrasfai_graph(2) == cycle_graph(5).and_then([](const Graph& c) { return graph_operations::simple_graph(c); }).and_then([](const Graph& c) { return graph_operations::graph_union(c, c); }), "Harary, Andrasfai");
    t.expect(lattice_graph(Sizes{2, 3}) == graph(6, {{0, 1}, {0, 3}, {1, 2}, {1, 4}, {2, 5}, {3, 4}, {4, 5}}) && edges_in(lattice_graph(Sizes{3, 3}, true)) == 18 && lattice_graph(Sizes{2, 2, 2}) == hypercube_graph(3).and_then([](const Graph& c) { return graph_operations::graph_union(c, c); }) && lattice_graph({}) == kDomain, "lattices");
    t.expect(edges_in(triangular_grid_graph(2)) == 9 && alike(hexagonal_grid_graph(1, 1), cycle_graph(6)) && vertices_in(hexagonal_grid_graph(3, 4)) == 38, "grids");
    // The standard board has 210, 728, 448, 280 and 168 pairs of squares a move apart.
    const auto moves = [](ChessPiece p) { return edges_in(chess_graph(p, 8, 8)); };
    t.expect(moves(ChessPiece::king) == 210 && moves(ChessPiece::queen) == 728 && moves(ChessPiece::rook) == 448 && moves(ChessPiece::bishop) == 280 && moves(ChessPiece::knight) == 168, "chess");
    t.expect(vertices_in(fibonacci_cube_graph(5)) == 13 && fibonacci_cube_graph(2) == graph(3, {{0, 1}, {0, 2}}) && halved_cube_graph(3) == complete_graph(4) && folded_cube_graph(3) == complete_graph(4), "cubes");
    t.expect(de_bruijn_graph(2, 2) == Graph::make(4, {{0, 0}, {0, 1}, {1, 2}, {1, 3}, {2, 0}, {2, 1}, {3, 2}, {3, 3}}, Directedness::directed) && vertices_in(kautz_graph(2, 2)) == 6 && edges_in(kautz_graph(1, 5)) == 2, "words");
    t.expect(alike(johnson_graph(4, 2), cocktail_party_graph(3)) && subset_graph(5, 2, 0) == kneser_graph(5, 2) && vertices_in(odd_graph(4)) == 35, "sets");
    t.expect(vertices_in(hanoi_graph(3)) == 27 && edges_in(hanoi_graph(3)) == 39 && width(built(hanoi_graph(3))) == 7 && edges_in(hanoi_graph(2, 4)) == 36, "Hanoi");
    t.expect(edges_in(sudoku_graph(3)) == 810 && edges_in(sudoku_graph(2)) == 56, "sudoku");
    t.expect(alike(paley_graph(5), cycle_graph(5)) && edges_in(paley_graph(9)) == 18 && paley_graph(7).transform([](const Graph& g) { return g.is_directed(); }) == true && edges_in(paley_graph(7)) == 21 && paley_graph(15) == kDomain && paley_graph(4) == kDomain, "Paley");
    t.expect(transitive_tournament(3) == Graph::make(3, {{0, 1}, {0, 2}, {1, 2}}, Directedness::directed) && permutation_graph(Sizes{2, 0, 1}) == graph(3, {{0, 1}, {0, 2}}) && permutation_graph(Sizes{0, 0}) == kDomain, "orders");
    const std::vector<std::pair<std::int64_t, std::int64_t>> intervals{{5, 9}, {0, 5}, {6, 7}, {10, 12}};
    t.expect(interval_graph(intervals) == graph(4, {{0, 1}, {0, 2}}) && threshold_graph({false, true, false, true}) == graph(4, {{0, 1}, {0, 3}, {1, 3}, {2, 3}}), "intervals and thresholds");
    t.expect(dipole_graph(2) == graph(2, {{0, 1}, {0, 1}}) && bouquet_graph(1) == graph(1, {{0, 0}}), "with parallel edges and loops");
    t.expect_that(flower_snark_graph(5), [](const Graph& g) { return g.vertex_count() == 20 && g.edge_count() == 30 && girth(g) == 5 && symmetries(g) == std::string{"20"}; }, "a snark");
}

auto refused(TestContext& t) -> void {
    t.expect(wheel_graph(2) == kDomain && windmill_graph(1, 3) == kDomain && generalized_petersen_graph(5, 5) == kDomain && harary_graph(1, 4) == kDomain && subset_graph(4, 2, 2) == kDomain && johnson_graph(3, 0) == kDomain && flower_snark_graph(4) == kDomain && hanoi_graph(3, 2) == kDomain, "outside the range");
    t.expect(lcf_graph(12, std::vector<std::int64_t>{5, 13}) == kDomain && lcf_graph(12, {}) == kDomain && edges_in(lcf_graph(6, std::vector<std::int64_t>{3})) == 9, "LCF codes");
    t.expect(star_graph(kMost) == kLarge && complete_tree(kMost, kMost) == kLarge && complete_tree(1, kMost) == kLarge && lattice_graph(Sizes{kMost, kMost}) == kLarge && lattice_graph(Sizes{kMost, 0}) == Graph{} && hamming_graph(kMost, kMost) == kLarge && vertices_in(hamming_graph(kMost, 1)) == 1 && triangular_grid_graph(kMost) == kLarge, "far too large");
    t.expect(chess_graph(ChessPiece::queen, kMost, kMost) == kLarge && de_bruijn_graph(kMost, 2) == kLarge && kautz_graph(kMost, kMost) == kLarge && spider_graph(Sizes{kMost, kMost}) == kLarge && fibonacci_cube_graph(kMost) == kLarge && hanoi_graph(kMost, kMost) == kLarge && generalized_petersen_graph(kMost, 3) == kLarge && hexagonal_grid_graph(kMost, kMost) == kLarge, "and more");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.named_graphs")
        .test("published numbers", published)
        .test("more properties", more_properties)
        .test("families", families)
        .test("refused", refused)
        .run();
}
