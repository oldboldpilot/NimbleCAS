// NimbleCAS graphs with a name.
//
// Hamiltonian cubic graphs are given by their LCF codes, others by their usual constructions; lists of
// edges only where there is no other description. The tests compare each with its published
// numbers of vertices and edges, girth, diameter, chromatic number and automorphisms.
// @author Olumuyiwa Oluwasanmi

module nimblecas.named_graphs;

import std;
import nimblecas.coding_theory;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graph_algorithms;

namespace nimblecas::named_graphs {
namespace {

using Shifts = std::vector<std::int64_t>;
// The neighbours of 0, 1, ... with greater numbers.
using Later = std::vector<std::vector<Vertex>>;

auto from_later(std::size_t n, const Later& later) -> Result<Graph> {
    std::vector<Edge> edges;
    for (Vertex u = 0; u < later.size(); ++u) {
        for (const Vertex v : later[u]) {
            edges.push_back({u, v});
        }
    }
    return Graph::make(n, std::move(edges));
}

template <class F>
auto from_relation(std::size_t n, F joined) -> Result<Graph> {
    std::vector<Edge> edges;
    for (Vertex u = 0; u < n; ++u) {
        for (Vertex v = u + 1; v < n; ++v) {
            if (joined(u, v)) {
                edges.push_back({u, v});
            }
        }
    }
    return Graph::make(n, std::move(edges));
}

auto with_more(const Graph& g, std::size_t vertices, std::initializer_list<Edge> more) -> Result<Graph> {
    std::vector<Edge> edges(std::from_range, g.edges());
    edges.append_range(more);
    return Graph::make(g.vertex_count() + vertices, std::move(edges));
}

auto icosahedron() -> Result<Graph> {
    return antiprism_graph(5).and_then([](const Graph& ring) {
        return with_more(ring, 2, {{0, 10}, {1, 10}, {2, 10}, {3, 10}, {4, 10}, {5, 11}, {6, 11}, {7, 11}, {8, 11}, {9, 11}});
    });
}

// A vertex for each end of an edge, joined to the other end, and to the next ones around the vertex: two edges
// at a vertex of the icosahedron are next to each other if their other ends are joined.
auto buckyball() -> Result<Graph> {
    return icosahedron().and_then([](const Graph& solid) {
        std::set<std::pair<Vertex, Vertex>> ends;
        for (const Edge& e : solid.edges()) {
            ends.insert({{e.from, e.to}, {e.to, e.from}});
        }
        const std::vector<std::pair<Vertex, Vertex>> all(std::from_range, ends);
        return from_relation(all.size(), [&](Vertex a, Vertex b) {
            const auto [u, v] = all[a];
            const auto [x, y] = all[b];
            return (u == y && v == x) || (u == x && ends.contains({v, y}));
        });
    });
}

// The lines of the plane with seven points are {i, i + 1, i + 3}; the vertices are the other
// triples, joined if they are disjoint.
auto coxeter() -> Result<Graph> {
    std::set<std::uint32_t> lines;
    for (std::uint32_t i = 0; i < 7; ++i) {
        lines.insert(1U << i | 1U << (i + 1) % 7 | 1U << (i + 3) % 7);
    }
    std::vector<std::uint32_t> triples;
    for (std::uint32_t s = 0; s < 128; ++s) {
        if (std::popcount(s) == 3 && !lines.contains(s)) {
            triples.push_back(s);
        }
    }
    return from_relation(triples.size(), [&](Vertex a, Vertex b) { return (triples[a] & triples[b]) == 0; });
}

// Five pentagons and five pentagrams, vertex j of pentagon h joined to h i + j of pentagram i.
auto hoffman_singleton() -> Result<Graph> {
    std::vector<Edge> edges;
    for (std::size_t h = 0; h < 5; ++h) {
        for (std::size_t j = 0; j < 5; ++j) {
            edges.push_back({5 * h + j, 5 * h + (j + 1) % 5});
            edges.push_back({25 + 5 * h + j, 25 + 5 * h + (j + 2) % 5});
            for (std::size_t i = 0; i < 5; ++i) {
                edges.push_back({5 * h + j, 25 + 5 * i + (h * i + j) % 5});
            }
        }
    }
    return Graph::make(50, std::move(edges));
}
// What is left of it without two joined vertices and all their neighbours.
auto sylvester() -> Result<Graph> {
    return hoffman_singleton().and_then([](const Graph& whole) {
        std::set<Vertex> gone;
        const Edge& first = whole.edges().front();
        for (const Edge& e : whole.edges()) {
            if (e.from == first.from || e.from == first.to || e.to == first.from || e.to == first.to) {
                gone.insert({e.from, e.to});
            }
        }
        std::vector<Edge> edges;
        const auto name = [&](Vertex v) { return v - static_cast<std::size_t>(std::ranges::distance(gone.begin(), gone.lower_bound(v))); };
        for (const Edge& e : whole.edges()) {
            if (!gone.contains(e.from) && !gone.contains(e.to)) {
                edges.push_back({name(e.from), name(e.to)});
            }
        }
        return Graph::make(whole.vertex_count() - gone.size(), std::move(edges));
    });
}

// The 27 lines of a cubic surface, joined if they do not meet: a_i, b_i and c_ij, of which a_i and b_j meet for
// i != j, a_i and b_i meet c_ij, and c_ij meets c_kl if they have no index in common.
auto schlaefli() -> Result<Graph> {
    struct Line {
        int kind;
        std::uint32_t indices;
    };
    std::vector<Line> lines;
    for (std::uint32_t i = 0; i < 6; ++i) {
        lines.push_back({0, 1U << i});
        lines.push_back({1, 1U << i});
        for (std::uint32_t j = i + 1; j < 6; ++j) {
            lines.push_back({2, 1U << i | 1U << j});
        }
    }
    return from_relation(lines.size(), [&](Vertex a, Vertex b) {
        const Line& p = lines[a];
        const Line& q = lines[b];
        const bool apart = (p.indices & q.indices) == 0;
        if (p.kind == 2 || q.kind == 2) {
            return p.kind == q.kind ? !apart : apart;
        }
        return p.kind == q.kind || !apart;
    });
}

// The 253 words of weight 7 of the binary Golay code, as sets of 23 places: any four places are in
// exactly one of them.
auto heptads() -> Result<std::vector<std::uint32_t>> {
    return codes::golay_code_binary().transform([](const codes::LinearCode& code) {
        std::vector<std::uint32_t> words{0};
        for (const auto& row : code.generator()) {
            std::uint32_t bits = 0;
            for (const std::uint32_t symbol : row) {
                bits = bits << 1U | symbol;
            }
            const std::vector<std::uint32_t> old = words;
            words.append_range(old | std::views::transform([bits](std::uint32_t w) { return w ^ bits; }));
        }
        std::erase_if(words, [](std::uint32_t w) { return std::popcount(w) != 7; });
        std::ranges::sort(words);
        return words;
    });
}
// Of them the ones with place 0, less that place: 77 sets of six among 22 places.
auto hexads() -> Result<std::vector<std::uint32_t>> {
    return heptads().transform([](std::vector<std::uint32_t> words) {
        std::erase_if(words, [](std::uint32_t w) { return w % 2 == 0; });
        for (std::uint32_t& w : words) {
            w >>= 1U;
        }
        return words;
    });
}
auto disjoint(const std::vector<std::uint32_t>& sets) -> Result<Graph> {
    return from_relation(sets.size(), [&](Vertex a, Vertex b) { return (sets[a] & sets[b]) == 0; });
}
// One more vertex, the 22 places and the 77 sets.
auto higman_sims() -> Result<Graph> {
    return hexads().and_then([](const std::vector<std::uint32_t>& sets) {
        return from_relation(100, [&](Vertex a, Vertex b) {
            if (a == 0) {
                return b <= 22;
            }
            if (b <= 22) {
                return false;
            }
            const std::uint32_t second = std::span(sets).subspan(b - 23).front();
            return a <= 22 ? (second >> (a - 1) & 1U) != 0 : (std::span(sets).subspan(a - 23).front() & second) == 0;
        });
    });
}
// 22 places other than the first and the 253 sets of seven: a place is joined to the sets that have exactly
// one of it and the first place; two sets with the first place, or two without it, if they have one place in
// common, and one with and one without it if they have three.
auto mclaughlin() -> Result<Graph> {
    return heptads().and_then([](const std::vector<std::uint32_t>& sets) {
        return from_relation(275, [&](Vertex a, Vertex b) {
            if (b < 22) {
                return false;
            }
            const std::uint32_t second = std::span(sets).subspan(b - 22).front();
            if (a < 22) {
                return (second & 1U) != (second >> (a + 1) & 1U);
            }
            const std::uint32_t first = std::span(sets).subspan(a - 22).front();
            const int common = std::popcount(first & second);
            return (first & 1U) == (second & 1U) ? common == 1 : common == 3;
        });
    });
}

// Petersen's graph with doubled spokes, and K_(4,3) in the place of each vertex: its four vertices of
// degree 3 take the edges.
auto meredith() -> Result<Graph> {
    return petersen_graph().and_then([](const Graph& p) {
        std::vector<Edge> edges;
        std::vector<std::size_t> used(10, 0);
        for (Vertex v = 0; v < 10; ++v) {
            for (std::size_t i = 0; i < 4; ++i) {
                for (std::size_t j = 4; j < 7; ++j) {
                    edges.push_back({7 * v + i, 7 * v + j});
                }
            }
        }
        for (const Edge& e : p.edges()) {
            const bool spoke = e.from + 5 == e.to || e.to + 5 == e.from;
            for (int copy = 0; copy < (spoke ? 2 : 1); ++copy) {
                edges.push_back({7 * e.from + used[e.from]++, 7 * e.to + used[e.to]++});
            }
        }
        return Graph::make(70, std::move(edges));
    });
}

auto perkel() -> Result<Graph> {
    // (i, j) with i modulo 3 and j modulo 19, joined to (i + 1, k) if (k - j)^3 = 7^i.
    const std::vector<std::size_t> cubes{1, 7, 11};
    std::vector<Edge> edges;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 19; ++j) {
            for (std::size_t d = 1; d < 19; ++d) {
                if (d * d * d % 19 == cubes[i]) {
                    edges.push_back({19 * i + j, 19 * ((i + 1) % 3) + (j + d) % 19});
                }
            }
        }
    }
    return Graph::make(57, std::move(edges));
}
auto holt() -> Result<Graph> {
    std::vector<Edge> edges;
    for (std::size_t x = 0; x < 9; ++x) {
        for (std::size_t y = 0; y < 3; ++y) {
            for (const std::size_t d : {1, 8}) {
                edges.push_back({3 * x + y, 3 * ((4 * x + d) % 9) + (y + 2) % 3});
            }
        }
    }
    return Graph::make(27, std::move(edges));
}
auto shrikhande() -> Result<Graph> {
    return from_relation(16, [](Vertex a, Vertex b) {
        const std::size_t x = (a / 4 + 4 - b / 4) % 4;
        const std::size_t y = (a + 4 - b % 4) % 4;
        return (x == 0 && y % 2 == 1) || (y == 0 && x % 2 == 1) || (x == y && x % 2 == 1);
    });
}
// The only graph with 19 vertices of degree 4 and no cycle shorter than 5.
auto robertson() -> Result<Graph> {
    std::vector<Edge> edges;
    for (std::size_t i = 0; i < 19; ++i) {
        edges.push_back({i, (i + 1) % 19});
    }
    for (const auto& ring : {std::vector<Vertex>{0, 4, 9, 13, 17, 2, 6, 10, 15}, std::vector<Vertex>{1, 8, 16, 5, 12}, std::vector<Vertex>{3, 11, 18, 7, 14}}) {
        for (std::size_t i = 0; i < ring.size(); ++i) {
            const std::size_t j = (i + 1) % ring.size();
            edges.push_back({ring[i], ring[j]});
        }
    }
    return Graph::make(19, std::move(edges));
}
// Two pyramids on the triangle 0, 1, 2, and a vertex on each of the six faces.
auto goldner_harary() -> Result<Graph> {
    std::vector<Edge> edges;
    for (std::size_t i = 0; i < 3; ++i) {
        const std::size_t j = (i + 1) % 3;
        edges.push_back({i, j});
        for (const std::size_t apex : {3, 4}) {
            const std::size_t face = apex == 3 ? 5 + i : 8 + i;
            edges.append_range(std::array<Edge, 4>{{{i, apex}, {i, face}, {j, face}, {apex, face}}});
        }
    }
    return Graph::make(11, std::move(edges));
}
auto groetzsch() -> Result<Graph> {
    // A 5-cycle, a shadow of each vertex joined to its neighbours, and one vertex joined to the shadows.
    std::vector<Edge> edges;
    for (std::size_t i = 0; i < 5; ++i) {
        const std::size_t j = (i + 1) % 5;
        edges.append_range(std::array<Edge, 4>{{{i, j}, {i, 5 + j}, {j, 5 + i}, {5 + i, 10}}});
    }
    return Graph::make(11, std::move(edges));
}

}  // namespace

auto named_graph(NamedGraph which) -> Result<Graph> {
    using enum NamedGraph;
    switch (which) {
        case bull: return from_later(5, {{1, 2, 3}, {2, 4}});
        case butterfly: return windmill_graph(3, 2);
        case claw: return star_graph(3);
        case dart: return from_later(5, {{1, 2}, {2, 3, 4}, {3}});
        case diamond: return from_later(4, {{1, 2}, {2, 3}, {3}});
        case gem: return fan_graph(4);
        case house: return from_later(5, {{1, 3}, {2}, {3, 4}, {4}});
        case net: return sunlet_graph(3);
        case paw: return tadpole_graph(3, 1);
        case golomb: return wheel_graph(6).and_then([](const Graph& w) { return with_more(w, 3, {{7, 8}, {8, 9}, {7, 9}, {0, 7}, {2, 8}, {4, 9}}); });
        case moser_spindle: return from_later(7, {{1, 2, 4, 5}, {2, 3}, {3}, {6}, {5, 6}, {6}});
        case wagner: return moebius_ladder_graph(4);

        case tetrahedron: return complete_graph(4);
        case cube: return hypercube_graph(3);
        case octahedron: return cocktail_party_graph(3);
        case dodecahedron: return generalized_petersen_graph(10, 2);
        case icosahedron: return named_graphs::icosahedron();
        case cuboctahedron: return hypercube_graph(3).and_then(line_graph);
        case icosidodecahedron: return generalized_petersen_graph(10, 2).and_then(line_graph);
        case truncated_tetrahedron: return lcf_graph(12, Shifts{2, 6, -2});
        case truncated_cube: return lcf_graph(24, Shifts{2, 9, -2, 2, -9, -2});
        case truncated_octahedron: return lcf_graph(24, Shifts{3, -7, 7, -3});
        case truncated_dodecahedron:
            return lcf_graph(60, Shifts{30, -2, 2, 21, -2, 2, 12, -2, 2, -12, -2, 2, -21, -2, 2, 30, -2, 2, -12, -2, 2, 21, -2, 2, -21, -2, 2, 12, -2, 2});
        case buckyball: return named_graphs::buckyball();

        case balaban_10_cage:
            return lcf_graph(70, Shifts{-9, -25, -19, 29, 13, 35, -13, -29, 19, 25, 9, -29, 29, 17, 33, 21, 9, -13, -31, -9, 25, 17, 9, -31,
                                        27, -9, 17, -19, -29, 27, -17, -9, -29, 33, -25, 25, -21, 17, -17, 29, 35, -29, 17, -17, 21, -25, 25, -33,
                                        29, 9, 17, -27, 29, 19, -17, 9, -27, 31, -9, -17, -25, 9, 31, 13, -9, -21, -33, -17, -29, 29});
        case balaban_11_cage:
            return lcf_graph(112, Shifts{44, 26, -47, -15, 35, -39, 11, -27, 38, -37, 43, 14, 28, 51, -29, -16, 41, -11, -26, 15, 22, -51, -35, 36,
                                         52, -14, -33, -26, -46, 52, 26, 16, 43, 33, -15, 17, -53, 23, -42, -35, -28, 30, -22, 45, -44, 16, -38, -16,
                                         50, -55, 20, 28, -17, -43, 47, 34, -26, -41, 11, -36, -23, -16, 41, 17, -51, 26, -33, 47, 17, -11, -20, -30,
                                         21, 29, 36, -43, -52, 10, 39, -28, -17, -52, 51, 26, 37, -17, 10, -10, -45, -34, 17, -26, 27, -21, 46, 53,
                                         -10, 29, -50, 35, 15, -47, -29, -41, 26, 33, 55, -17, 42, -26, -36, 16});
        case biggs_smith:
            return lcf_graph(102, Shifts{16, 24, -38, 17, 34, 48, -19, 41, -35, 47, -20, 34, -36, 21, 14, 48, -16, -36, -43, 28, -17, 21, 29, -43, 46, -24,
                                         28, -38, -14, -50, -45, 21, 8, 27, -21, 20, -37, 39, -34, -44, -8, 38, -21, 25, 15, -34, 18, -28, -41, 36, 8, -29,
                                         -21, -48, -28, -20, -47, 14, -8, -15, -27, 38, 24, -48, -18, 25, 38, 31, -25, 24, -46, -14, 28, 11, 21, 35, -39, 43,
                                         36, -38, 14, 50, 43, 36, -11, -36, -24, 45, 8, 19, -25, 38, 20, -24, -14, -21, -8, 44, -31, -38, -28, 37});
        case bidiakis_cube: return lcf_graph(12, Shifts{6, 4, -4});
        case coxeter: return named_graphs::coxeter();
        case desargues: return generalized_petersen_graph(10, 3);
        case duerer: return generalized_petersen_graph(6, 2);
        case dyck: return lcf_graph(32, Shifts{5, -5, 13, -13});
        case f26a: return lcf_graph(26, Shifts{-7, 7});
        case foster: return lcf_graph(90, Shifts{17, -9, 37, -37, 9, -17});
        case franklin: return lcf_graph(12, Shifts{5, -5});
        case frucht: return lcf_graph(12, Shifts{-5, -2, -4, 2, 5, -2, 2, 5, -2, -5, 4, 2});
        case gray: return lcf_graph(54, Shifts{-25, 7, -7, 13, -13, 25});
        case harries: return lcf_graph(70, Shifts{-29, -19, -13, 13, 21, -27, 27, 33, -13, 13, 19, -21, -33, 29});
        case heawood: return lcf_graph(14, Shifts{5, -5});
        case ljubljana:
            return lcf_graph(112, Shifts{47, -23, -31, 39, 25, -21, -31, -41, 25, 15, 29, -41, -19, 15, -49, 33, 39, -35, -21, 17, -33, 49, 41, 31, -15, -29, 41, 31,
                                         -15, -25, 21, 31, -51, -25, 23, 9, -17, 51, 35, -29, 21, -51, -39, 33, -9, -51, 51, -47, -33, 19, 51, -21, 29, 21, -31, -39});
        case mcgee: return lcf_graph(24, Shifts{12, 7, -7});
        case moebius_kantor: return generalized_petersen_graph(8, 3);
        case nauru: return generalized_petersen_graph(12, 5);
        case pappus: return lcf_graph(18, Shifts{5, 7, -7, 7, -7, -5});
        case petersen: return petersen_graph();
        // Petersen's graph with a triangle in the place of vertex 0.
        case tietze: return from_later(12, {{1, 10, 11}, {2, 6}, {3, 7}, {4, 8}, {9, 10}, {7, 8, 11}, {8, 9}, {9}, {}, {}, {11}});
        case tutte:
            return from_later(46, {{1, 2, 3}, {4, 26}, {10, 11}, {18, 19}, {5, 33}, {6, 29}, {7, 27}, {8, 14}, {9, 38}, {10, 37}, {39}, {12, 39},
                                   {13, 35}, {14, 15}, {34}, {16, 22}, {17, 44}, {18, 43}, {45}, {20, 45}, {21, 41}, {22, 23}, {40}, {24, 27},
                                   {25, 32}, {26, 31}, {33}, {28}, {29, 32}, {30}, {31, 33}, {32}, {}, {}, {35, 38}, {36}, {37, 39}, {38},
                                   {}, {}, {41, 44}, {42}, {43, 45}, {44}});
        case tutte_12_cage: return lcf_graph(126, Shifts{17, 27, -13, -59, -35, 35, -11, 13, -53, 53, -27, 21, 57, 11, -21, -57, 59, -17});
        case tutte_coxeter: return lcf_graph(30, Shifts{-13, -9, 7, -7, 9, 13});

        case brinkmann:
            return from_later(21, {{2, 5, 7, 13}, {3, 6, 7, 8}, {4, 8, 9}, {5, 9, 10}, {6, 10, 11}, {11, 12}, {12, 13}, {15, 20}, {14, 16}, {15, 17}, {16, 18},
                                   {17, 19}, {18, 20}, {14, 19}, {17, 18}, {18, 19}, {19, 20}, {20}});
        case chvatal: return from_later(12, {{1, 4, 6, 9}, {2, 5, 7}, {3, 6, 8}, {4, 7, 9}, {5, 8}, {10, 11}, {10, 11}, {8, 11}, {10}, {10, 11}});
        case clebsch: return folded_cube_graph(5);
        case folkman: return lcf_graph(20, Shifts{5, -7, -7, 5});
        case gewirtz:
            return hexads().and_then([](std::vector<std::uint32_t> sets) {
                std::erase_if(sets, [](std::uint32_t s) { return s % 2 == 1; });
                return disjoint(sets);
            });
        case higman_sims: return named_graphs::higman_sims();
        case hoffman:
            return from_later(16, {{1, 7, 8, 13}, {2, 9, 14}, {3, 8, 10}, {4, 9, 15}, {5, 10, 11}, {6, 12, 14}, {7, 11, 13}, {12, 15}, {12, 14}, {11, 13}, {12, 15},
                                   {14}, {}, {15}});
        case hoffman_singleton: return named_graphs::hoffman_singleton();
        case holt: return named_graphs::holt();
        case m22: return hexads().and_then(disjoint);
        case mclaughlin: return named_graphs::mclaughlin();
        case meredith: return named_graphs::meredith();
        case perkel: return named_graphs::perkel();
        case robertson: return named_graphs::robertson();
        case schlaefli: return named_graphs::schlaefli();
        case shrikhande: return named_graphs::shrikhande();
        case sylvester: return named_graphs::sylvester();

        case errera:
            return from_later(17, {{1, 7, 14, 15, 16}, {2, 9, 14, 15}, {3, 8, 9, 10, 14}, {4, 9, 10, 11}, {5, 10, 11, 12}, {6, 11, 12, 13}, {7, 8, 12, 13, 16},
                                   {13, 15, 16}, {10, 12, 14, 16}, {11, 13, 15}, {12}, {13}, {}, {15}, {16}});
        case goldner_harary: return named_graphs::goldner_harary();
        case groetzsch: return named_graphs::groetzsch();
        case herschel: return from_later(11, {{1, 3, 4}, {2, 5, 6}, {3, 7}, {8, 9}, {5, 9}, {10}, {7, 10}, {8}, {10}, {10}});
    }
    return std::unexpected(MathError::domain_error);
}

}  // namespace nimblecas::named_graphs
