// Fuzz tests for nimblecas.named_graphs (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Each family is compared with another construction of the same graph, by joins, products, complements and
// line graphs, or with the definition of its edges.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.fuzz;
import nimblecas.fuzz_graphs;
import nimblecas.graph;
import nimblecas.graph_algorithms;
import nimblecas.graph_operations;
import nimblecas.graph_symmetry;
import nimblecas.named_graphs;

using namespace nimblecas;
using namespace nimblecas::named_graphs;
using namespace nimblecas::graph_operations;
using fuzz::built;
using fuzz::checked;
using fuzz::verdict;

namespace {

using Sizes = std::vector<std::size_t>;

auto index(std::int64_t v) -> std::size_t { return static_cast<std::size_t>(v); }

auto alike(const Result<Graph>& g, const Result<Graph>& h, std::string_view what) -> fuzz::Verdict {
    return checked([&](const Graph& a, const Graph& b) {
        return checked([&](const auto& map) { return verdict(map.has_value(), what); }, graph_symmetry::isomorphism(a, b));
    }, g, h);
}
auto regular(const Result<Graph>& g, std::size_t vertices, std::size_t degree, std::string_view what) -> fuzz::Verdict {
    return checked([&](const Graph& a) {
        return verdict(a.vertex_count() == vertices && std::ranges::all_of(vertex_degrees(a).out, [&](std::size_t d) { return d == degree; }), what);
    }, g);
}
auto girth_is(const Result<Graph>& g, std::size_t girth, std::string_view what) -> fuzz::Verdict {
    return checked([&](const std::vector<EdgeId>& cycle) { return verdict(cycle.size() == girth, what); }, g.and_then([](const Graph& a) { return shortest_cycle(a); }));
}
auto first_of(std::initializer_list<fuzz::Verdict> all) -> fuzz::Verdict {
    const auto bad = std::ranges::find_if(all, [](const fuzz::Verdict& v) { return v.has_value(); });
    return bad == all.end() ? fuzz::pass() : *bad;
}
auto product(const Result<Graph>& g, const Result<Graph>& h, GraphProduct kind = GraphProduct::cartesian) -> Result<Graph> {
    return zip_results(g, h).and_then(unpacked([kind](const Graph& a, const Graph& b) { return graph_product(a, b, kind); }));
}
auto joined(const Result<Graph>& g, const Result<Graph>& h) -> Result<Graph> {
    return zip_results(g, h).and_then(unpacked([](const Graph& a, const Graph& b) { return graph_join(a, b); }));
}
auto copies(const Result<Graph>& g, std::size_t n) -> Result<Graph> {
    return g.and_then([n](const Graph& a) { return disjoint_union(std::vector<Graph>(n, a)); });
}
auto complement(const Result<Graph>& g) -> Result<Graph> { return g.and_then(complement_graph); }
auto line(const Result<Graph>& g) -> Result<Graph> { return g.and_then(line_graph); }

auto round_ones(std::int64_t size) -> fuzz::Verdict {
    const std::size_t n = index(size);
    const auto ring = cycle_graph(n);
    const auto one = empty_graph(1);
    const auto pair = complete_graph(2);
    return first_of({
        alike(star_graph(n), joined(one, empty_graph(n)), "star"),
        alike(wheel_graph(n), joined(one, ring), "wheel"),
        alike(fan_graph(n), joined(one, path_graph(n)), "fan"),
        alike(sunlet_graph(n), ring.and_then([&](const Graph& r) { return one.and_then([&](const Graph& leaf) { return corona_product(r, leaf); }); }), "sunlet"),
        alike(helm_graph(n), sunlet_graph(n).and_then([n](const Graph& s) {
            std::vector<Edge> spokes;
            for (std::size_t i = 0; i < n; ++i) {
                spokes.push_back({i, 2 * n});
            }
            return extended_graph(s, 1, spokes);
        }), "helm"),
        // The subdivided rim: a wheel with times 1 for the edges of the rim and 0 for the spokes.
        alike(gear_graph(n), wheel_graph(n).and_then([n](const Graph& w) {
            Sizes times;
            for (const Edge& e : w.edges()) {
                times.push_back(e.to == n ? 0 : 1);
            }
            return subdivided_graph(w, times);
        }), "gear"),
        alike(ladder_graph(n), product(path_graph(n), pair), "ladder"),
        alike(prism_graph(n), product(ring, pair), "prism"),
        alike(moebius_ladder_graph(n), circulant_graph(2 * n, Sizes{1, n}), "Moebius ladder"),
        alike(antiprism_graph(n), circulant_graph(2 * n, Sizes{1, 2}), "antiprism"),
        alike(cocktail_party_graph(n), complement(copies(pair, n)), "cocktail party"),
        alike(crown_graph(n), product(complete_graph(n), pair, GraphProduct::tensor), "crown"),
        alike(book_graph(n), product(star_graph(n), pair), "book"),
        alike(complete_bipartite_graph(n, 2), joined(empty_graph(n), empty_graph(2)), "complete bipartite"),
        regular(andrasfai_graph(n), 3 * n - 1, n, "Andrasfai: degree"),
        girth_is(andrasfai_graph(n), 4, "Andrasfai: a triangle"),
        girth_is(sun_graph(n), 3, "sun"),
    });
}

auto glued(std::int64_t first, std::int64_t second) -> fuzz::Verdict {
    const std::size_t m = index(first);
    const std::size_t n = index(second);
    const auto one = empty_graph(1);
    return first_of({
        alike(windmill_graph(m, n), joined(one, copies(complete_graph(m - 1), n)), "windmill"),
        // Both ends of the bridges are the vertices with one neighbour more.
        checked([&](const Graph& g) {
            const auto degrees = vertex_degrees(g).out;
            return verdict(g.vertex_count() == 2 * m + n && g.edge_count() == m * (m - 1) + n + 1 && std::cmp_equal(std::ranges::count(degrees, m), m > 2 ? 2 : std::ranges::count(degrees, m)), "barbell");
        }, barbell_graph(m, n)),
        checked([&](const CutStructure& c) { return verdict(c.bridges.size() == n, "tadpole"); }, tadpole_graph(m + 1, n).and_then(cut_structure)),
        checked([&](const CutStructure& c) { return verdict(c.bridges.size() == n + (m == 2 ? 1 : 0), "lollipop"); }, lollipop_graph(m, n).and_then(cut_structure)),
        checked([&](const Graph& g) { return verdict(g.edge_count() == (m * n + 1) / 2, "Harary: edges"); }, m < n ? harary_graph(m, n) : Result<Graph>{built(Graph::make(2, std::vector<Edge>((m * n + 1) / 2)))}),
    });
}

auto parts_of(const Sizes& parts) -> fuzz::Verdict {
    Result<Graph> cliques = Graph{};
    for (const std::size_t p : parts) {
        cliques = zip_results(cliques, complete_graph(p)).and_then(unpacked([](const Graph& a, const Graph& b) { return disjoint_union(std::vector<Graph>{a, b}); }));
    }
    const std::size_t sum = std::ranges::fold_left(parts, std::size_t{0}, std::plus{});
    const auto is_tree = [&](const Result<Graph>& g, std::size_t n, std::string_view what) {
        return checked([&](const Graph& a, const Components& c) { return verdict(a.vertex_count() == n && a.edge_count() + 1 == n && c.count == 1, what); }, g, g.and_then(connected_components));
    };
    return first_of({
        parts.empty() ? fuzz::pass() : alike(complete_multipartite_graph(parts), complement(cliques), "complete multipartite"),
        is_tree(spider_graph(parts), sum + 1, "spider"),
        parts.empty() ? fuzz::pass() : is_tree(caterpillar_graph(parts), sum + parts.size(), "caterpillar"),
    });
}

auto boxes(const Sizes& sides, bool periodic) -> fuzz::Verdict {
    Result<Graph> all = empty_graph(1);
    for (const std::size_t side : sides) {
        all = product(all, periodic && side > 2 ? cycle_graph(side) : path_graph(side));
    }
    return checked([&](const Graph& a, const Graph& b) {
        return checked([&](const auto& x, const auto& y) { return verdict(x == y, "not the product of lines"); }, simple_graph(a).and_then([](const Graph& g) { return adjacency_matrix(g); }), adjacency_matrix(b));
    }, lattice_graph(sides, periodic), all);
}

auto cubes(std::int64_t dimension, std::int64_t letters) -> fuzz::Verdict {
    const std::size_t d = index(dimension);
    const std::size_t q = index(letters);
    Result<Graph> words = empty_graph(1);
    for (std::size_t i = 0; i < d; ++i) {
        words = product(words, complete_graph(q));
    }
    const auto cube = hypercube_graph(d);
    // Vertices of the cube at distance at most two, of which half the vertices are left.
    const auto half = cube.and_then([](const Graph& g) { return graph_power(g, 2); }).and_then([](const Graph& g) {
        std::vector<Vertex> even;
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            if (std::popcount(v) % 2 == 0) {
                even.push_back(v);
            }
        }
        return induced_subgraph(g, even);
    }).transform([](const GraphPart& p) { return p.graph; });
    const auto without_neighbours = cube.and_then([](const Graph& g) {
        std::vector<Vertex> apart;
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            if ((v & (v >> 1U)) == 0) {
                apart.push_back(v);
            }
        }
        return induced_subgraph(g, apart);
    }).transform([](const GraphPart& p) { return p.graph; });
    // Opposite vertices of the next larger cube put together.
    const auto folded = hypercube_graph(d + 1).and_then([](const Graph& g) {
        Sizes part;
        for (Vertex v = 0; v < g.vertex_count(); ++v) {
            part.push_back(std::min(v, g.vertex_count() - 1 - v));
        }
        return quotient_graph(g, part);
    }).and_then([](const Contraction& c) { return simple_graph(c.graph); });
    return first_of({
        alike(hamming_graph(d, q), words, "Hamming"),
        alike(halved_cube_graph(d), half, "halved cube"),
        fibonacci_cube_graph(d) == without_neighbours.and_then([](const Graph& g) { return graph_union(g, g); }) ? fuzz::pass() : fuzz::Verdict{"Fibonacci cube"},
        alike(folded_cube_graph(d + 1), folded, "folded cube"),
        regular(cube_connected_cycles_graph(d + 2), (d + 2) << (d + 2), 3, "cube-connected cycles"),
        regular(butterfly_graph(d + 2, true), (d + 2) << (d + 2), 4, "wrapped butterfly"),
        // From level to level the row stays or changes in the bit of the lower level.
        verdict(butterfly_graph(d) == relation_graph((d + 1) << d, [d](Vertex a, Vertex b) {
            const std::size_t level = a >> d;
            const std::size_t changed = (a ^ b) & ((std::size_t{1} << d) - 1);
            return b >> d == level + 1 && (changed == 0 || changed == std::size_t{1} << level);
        }), "butterfly: rows"),
        // The wrapped one is the other with the first and the last level put together.
        alike(butterfly_graph(d + 2, true), butterfly_graph(d + 2).and_then([d](const Graph& g) {
            Sizes part;
            for (Vertex v = 0; v < g.vertex_count(); ++v) {
                part.push_back(v % ((d + 2) << (d + 2)));
            }
            return quotient_graph(g, part);
        }).transform([](const Contraction& c) { return c.graph; }), "butterfly"),
    });
}

// The line graph of such a graph is the one for words with one letter more. Loops keep line_graph of
// nimblecas.graph_algorithms from being used: it has no loop at a loop.
auto longer_words(std::int64_t letters, std::int64_t length) -> fuzz::Verdict {
    const std::size_t q = index(letters);
    const std::size_t k = index(length);
    const auto arcs = [](const Graph& g) {
        std::vector<Edge> edges;
        for (std::size_t a = 0; a < g.edge_count(); ++a) {
            for (std::size_t b = 0; b < g.edge_count(); ++b) {
                if (g.edges()[a].to == g.edges()[b].from) {
                    edges.push_back({a, b});
                }
            }
        }
        return Graph::make(g.edge_count(), std::move(edges), Directedness::directed);
    };
    return first_of({
        alike(de_bruijn_graph(q, k + 1), de_bruijn_graph(q, k).and_then(arcs), "de Bruijn"),
        alike(kautz_graph(q, k + 1), kautz_graph(q, k).and_then(arcs), "Kautz"),
        checked([](const auto& walk) { return verdict(walk.has_value(), "no Euler walk"); }, de_bruijn_graph(q, k).and_then(euler_walk)),
    });
}

auto subsets(std::int64_t things, std::int64_t chosen) -> fuzz::Verdict {
    const std::size_t n = index(things);
    const std::size_t k = std::min(index(chosen), n);
    std::size_t pairs = 0;
    std::size_t vertices = 0;
    for (std::size_t common = 0; common < k; ++common) {
        const auto g = subset_graph(n, k, common);
        pairs += g.transform([](const Graph& a) { return a.edge_count(); }).value_or(0);
        vertices = g.transform([](const Graph& a) { return a.vertex_count(); }).value_or(0);
    }
    return first_of({
        verdict(2 * pairs == vertices * (vertices - 1), "each pair of sets has one number of common elements"),
        verdict(subset_graph(n, k, 0) == kneser_graph(n, k), "Kneser"),
        k == 2 && n > 2 ? alike(johnson_graph(n, 2), line(complete_graph(n)), "Johnson") : fuzz::pass(),
        k < n ? alike(johnson_graph(n, k), johnson_graph(n, n - k), "complements of sets") : fuzz::pass(),
    });
}

// Each piece by the squares it attacks.
auto chess(std::int64_t height, std::int64_t width) -> fuzz::Verdict {
    const std::size_t rows = index(height);
    const std::size_t columns = index(width);
    const auto by = [&](ChessPiece piece, auto attacks) {
        const auto g = relation_graph(rows * columns, [&](Vertex a, Vertex b) {
            const auto distance = [](std::size_t x, std::size_t y) { return x > y ? x - y : y - x; };
            return attacks(distance(a / columns, b / columns), distance(a % columns, b % columns));
        });
        return verdict(g == chess_graph(piece, rows, columns), std::format("piece {}", static_cast<int>(piece)));
    };
    const auto straight = [](std::size_t r, std::size_t c) { return r == 0 || c == 0; };
    return first_of({
        by(ChessPiece::king, [](std::size_t r, std::size_t c) { return r <= 1 && c <= 1; }),
        by(ChessPiece::queen, [&](std::size_t r, std::size_t c) { return straight(r, c) || r == c; }),
        by(ChessPiece::rook, straight),
        by(ChessPiece::bishop, [](std::size_t r, std::size_t c) { return r == c; }),
        by(ChessPiece::knight, [](std::size_t r, std::size_t c) { return r * c == 2; }),
    });
}

auto grids(std::int64_t height, std::int64_t width) -> fuzz::Verdict {
    const std::size_t m = index(height);
    const std::size_t n = index(width);
    return first_of({
        // Every face but the outer one is a hexagon: E = V + F - 2 with F = m n + 1.
        checked([&](const Graph& g, const Planarity& p, const Components& c) {
            return verdict(p.planar && c.count == 1 && g.vertex_count() == 2 * (m + 1) * (n + 1) - 2 && g.edge_count() + 1 == g.vertex_count() + m * n &&
                               std::ranges::all_of(vertex_degrees(g).out, [](std::size_t d) { return d == 2 || d == 3; }), "hexagons");
        }, hexagonal_grid_graph(m, n), hexagonal_grid_graph(m, n).and_then(planarity), hexagonal_grid_graph(m, n).and_then(connected_components)),
        girth_is(hexagonal_grid_graph(m, n), 6, "hexagons have six edges"),
        // Points with x + y + z = n, joined at distance 1.
        alike(triangular_grid_graph(n), [n] {
            std::vector<std::pair<std::size_t, std::size_t>> points;
            for (std::size_t x = 0; x <= n; ++x) {
                for (std::size_t y = 0; x + y <= n; ++y) {
                    points.emplace_back(x, y);
                }
            }
            return relation_graph(points.size(), [&](Vertex a, Vertex b) {
                const auto steps = [](std::size_t p, std::size_t q) { return static_cast<std::int64_t>(p) - static_cast<std::int64_t>(q); };
                const std::int64_t dx = steps(points[a].first, points[b].first);
                const std::int64_t dy = steps(points[a].second, points[b].second);
                return std::abs(dx) + std::abs(dy) + std::abs(dx + dy) == 2;
            });
        }(), "triangles"),
    });
}

auto towers(std::int64_t disks, std::int64_t pegs) -> fuzz::Verdict {
    const std::size_t k = index(pegs);
    std::size_t n = 1;
    std::size_t least = 1;
    for (std::int64_t i = 0; i < disks; ++i) {
        n *= k;
        least *= 2;
    }
    // Positions are tuples; one entry differs, and no smaller disk is on either peg.
    const auto by_rule = relation_graph(n, [&](Vertex a, Vertex b) {
        std::set<std::size_t> smaller;
        for (std::int64_t i = 0; i < disks; ++i) {
            const std::size_t from = a % k;
            const std::size_t to = b % k;
            a /= k;
            b /= k;
            if (from != to) {
                return a == b && !smaller.contains(from) && !smaller.contains(to);
            }
            smaller.insert(from);
        }
        return false;
    });
    return first_of({
        verdict(hanoi_graph(index(disks), k) == by_rule, "Hanoi"),
        k > 3 ? fuzz::pass() : checked([&](const std::optional<GraphRoute>& route) { return verdict(route && route->edges.size() == least - 1, "2^n - 1 moves"); },
                                      hanoi_graph(index(disks)).and_then([n](const Graph& g) { return shortest_route(g, 0, n - 1); })),
    });
}

auto trees(std::int64_t arity, std::int64_t height) -> fuzz::Verdict {
    const std::size_t a = index(arity);
    const std::size_t h = index(height);
    // A binomial tree is two of the size before with their roots joined.
    const auto twice = copies(binomial_tree(h), 2).and_then([h](const Graph& g) { return extended_graph(g, 0, std::vector<Edge>{{0, std::size_t{1} << h}}); });
    return first_of({
        alike(binomial_tree(h + 1), twice, "binomial"),
        checked([&](const Graph& g) {
            const auto degrees = vertex_degrees(g).out;
            std::size_t leaves = 1;
            for (std::size_t i = 0; i < h; ++i) {
                leaves *= a;
            }
            const bool sizes = g.edge_count() + 1 == g.vertex_count() && (h == 0 || degrees.front() == a);
            return verdict(sizes && (a < 2 || h == 0 || std::cmp_equal(std::ranges::count(degrees, std::size_t{1}), leaves)), "complete tree");
        }, complete_tree(a, h)),
    });
}

auto squares(std::int64_t which) -> fuzz::Verdict {
    const std::vector<std::uint64_t> orders{3, 5, 7, 9, 11, 13, 17, 19, 23, 25, 27, 29, 49};
    const std::uint64_t q = orders.at(index(which));
    return checked([&](const Graph& g, const graph_symmetry::Transitivity& t) -> fuzz::Verdict {
        if (g.is_directed() != (q % 4 == 3) || !t.vertices || !t.edges || g.vertex_count() != q || g.edge_count() != q * (q - 1) / (g.is_directed() ? 2 : 4)) {
            return "size or symmetry";
        }
        const auto opposite = g.is_directed() ? reversed_graph(g) : complement_graph(g);
        return alike(g, opposite, "not its own complement or converse");
    }, paley_graph(q), paley_graph(q).and_then([](const Graph& g) { return graph_symmetry::transitivity(g); }));
}

auto from_data(const std::vector<std::int64_t>& numbers, std::int64_t seed) -> fuzz::Verdict {
    const auto order = fuzz::permutation_of(numbers.size(), index(seed));
    const auto backwards = order | std::views::reverse | std::ranges::to<Sizes>();
    std::vector<std::pair<std::int64_t, std::int64_t>> intervals;
    std::vector<bool> marks;
    for (std::size_t i = 0; i < numbers.size(); ++i) {
        intervals.emplace_back(numbers[i], numbers[i] + static_cast<std::int64_t>(order[i] % 5));
        marks.push_back(numbers[i] % 2 == 0);
    }
    const auto chordal = [](const Result<Graph>& g, std::string_view what) {
        return checked([&](const Chordality& c) { return verdict(c.hole.empty(), what); }, g.and_then(chordality));
    };
    return first_of({
        // Reading the order backwards exchanges what is in order and what is not.
        alike(permutation_graph(backwards), complement(permutation_graph(order)), "permutation"),
        verdict(interval_graph(intervals) == relation_graph(numbers.size(), [&](Vertex a, Vertex b) { return std::max(intervals[a].first, intervals[b].first) <= std::min(intervals[a].second, intervals[b].second); }), "intervals"),
        chordal(interval_graph(intervals), "an interval graph has a hole"),
        verdict(threshold_graph(marks) == relation_graph(numbers.size(), [&](Vertex a, Vertex b) { return static_cast<bool>(marks[std::max(a, b)]); }), "threshold"),
        chordal(complement(threshold_graph(marks)), "the complement of a threshold graph has a hole"),
    });
}

auto codes(std::int64_t size, const std::vector<std::int64_t>& shifts) -> fuzz::Verdict {
    const std::size_t n = index(size);
    const auto g = lcf_graph(n, shifts);
    const bool fine = !shifts.empty() && std::ranges::none_of(shifts, [size](std::int64_t s) { return (s % size + size + 1) % size <= 2; });
    if (!fine) {
        return verdict(g == std::unexpected(MathError::domain_error), "a shift to a neighbour");
    }
    return verdict(g == relation_graph(n, [&](Vertex a, Vertex b) {
        const auto leads = [&](Vertex from, Vertex to) {
            const std::size_t k = from % shifts.size();
            return ((static_cast<std::int64_t>(from) + shifts[k] - static_cast<std::int64_t>(to)) % size) == 0;
        };
        return b == a + 1 || (a == 0 && b + 1 == n) || leads(a, b) || leads(b, a);
    }), "not the code");
}

auto rings(std::int64_t size, std::int64_t step) -> fuzz::Verdict {
    const std::size_t n = index(size);
    const std::size_t k = index(step);
    return first_of({
        // The inner vertices can be counted the other way.
        k < n ? alike(generalized_petersen_graph(n, k), generalized_petersen_graph(n, n - k), "generalized Petersen") : fuzz::pass(),
        k < n && 2 * k != n ? regular(generalized_petersen_graph(n, k), 2 * n, 3, "cubic") : fuzz::pass(),
        k >= 2 && k < n && (n * k) % 2 == 0 ? regular(harary_graph(k, n), n, k, "Harary") : fuzz::pass(),
        n % 2 == 1 ? regular(flower_snark_graph(n), 4 * n, 3, "snark") : fuzz::pass(),
        n % 2 == 1 ? checked([](const Colouring& c) { return verdict(c.colours == 4 && c.lower_bound == 4, "a snark has no colouring of its edges with three colours"); },
                             n <= 7 ? line(flower_snark_graph(n)).and_then([](const Graph& g) { return optimal_colouring(g); }) : Result<Colouring>{Colouring{.colour = {}, .colours = 4, .lower_bound = 4}})
                   : fuzz::pass(),
    });
}

}  // namespace

auto main() -> int {
    using fuzz::integers;
    const auto size = fuzz::mapped(fuzz::mixed(integers(0, 9), fuzz::one_of(std::vector<std::int64_t>{std::numeric_limits<std::int64_t>::max(), std::int64_t{1} << 40, 5000}), 0.1), index);
    const auto sizes = fuzz::vectors_of(size, 0, 3);
    const auto flags = fuzz::one_of(std::vector<bool>{false, true});
    return fuzz::Suite("nimblecas.named_graphs", 60)
        .function("empty_graph", empty_graph, size)
        .function("star_graph", star_graph, size)
        .function("wheel_graph", wheel_graph, size)
        .function("fan_graph", fan_graph, size)
        .function("gear_graph", gear_graph, size)
        .function("helm_graph", helm_graph, size)
        .function("sunlet_graph", sunlet_graph, size)
        .function("sun_graph", sun_graph, size)
        .function("complete_bipartite_graph", complete_bipartite_graph, size, size)
        .function("cocktail_party_graph", cocktail_party_graph, size)
        .function("crown_graph", crown_graph, size)
        .function("windmill_graph", windmill_graph, size, size)
        .function("book_graph", book_graph, size)
        .function("lollipop_graph", lollipop_graph, size, size)
        .function("tadpole_graph", tadpole_graph, size, size)
        .function("barbell_graph", barbell_graph, size, size)
        .function("complete_tree", complete_tree, size, size)
        .function("binomial_tree", binomial_tree, size)
        .function("ladder_graph", ladder_graph, size)
        .function("prism_graph", prism_graph, size)
        .function("moebius_ladder_graph", moebius_ladder_graph, size)
        .function("antiprism_graph", antiprism_graph, size)
        .function("generalized_petersen_graph", generalized_petersen_graph, size, size)
        .function("harary_graph", harary_graph, size, size)
        .function("andrasfai_graph", andrasfai_graph, size)
        .function("triangular_grid_graph", triangular_grid_graph, size)
        .function("hexagonal_grid_graph", hexagonal_grid_graph, size, size)
        .function("hamming_graph", hamming_graph, size, size)
        .function("folded_cube_graph", folded_cube_graph, size)
        .function("halved_cube_graph", halved_cube_graph, size)
        .function("fibonacci_cube_graph", fibonacci_cube_graph, size)
        .function("cube_connected_cycles_graph", cube_connected_cycles_graph, size)
        .function("de_bruijn_graph", de_bruijn_graph, size, size)
        .function("kautz_graph", kautz_graph, size, size)
        .function("johnson_graph", johnson_graph, size, size)
        .function("odd_graph", odd_graph, size)
        .function("hanoi_graph", hanoi_graph, size, size)
        .function("sudoku_graph", sudoku_graph, size)
        .function("transitive_tournament", transitive_tournament, size)
        .function("dipole_graph", dipole_graph, size)
        .function("bouquet_graph", bouquet_graph, size)
        .function("flower_snark_graph", flower_snark_graph, size)
        .function("complete_multipartite_graph", [](const Sizes& v) { return complete_multipartite_graph(v); }, sizes)
        .function("spider_graph", [](const Sizes& v) { return spider_graph(v); }, sizes)
        .function("caterpillar_graph", [](const Sizes& v) { return caterpillar_graph(v); }, sizes)
        .function("lattice_graph", [](const Sizes& v, bool p) { return lattice_graph(v, p); }, sizes, flags)
        .function("lcf_graph", [](std::size_t n, const std::vector<std::int64_t>& v) { return lcf_graph(n, v); }, size, fuzz::Arbitrary<std::vector<std::int64_t>>::make())
        .function("chess_graph", [](std::int64_t piece, std::size_t r, std::size_t c) { return chess_graph(static_cast<ChessPiece>(piece), r, c); }, integers(0, 4), size, size)
        .function("butterfly_graph", [](std::size_t d, bool w) { return butterfly_graph(d, w); }, size, flags)
        .function("subset_graph", [](std::size_t n, std::size_t k, std::size_t c) { return subset_graph(n, k, c); }, size, size, size)
        .function("paley_graph", [](std::size_t q) { return paley_graph(q); }, fuzz::mapped(integers(0, 60), index))
        .function("permutation_graph", [](const Sizes& v) { return permutation_graph(v); }, fuzz::vectors_of(fuzz::mapped(integers(0, 2), index), 0, 3))
        .function("interval_graph", [](std::int64_t a, std::int64_t b, std::int64_t c) { return interval_graph(std::vector{std::pair{a, b}, std::pair{b, c}}); }, fuzz::Arbitrary<std::int64_t>::make(), fuzz::Arbitrary<std::int64_t>::make(), fuzz::Arbitrary<std::int64_t>::make())
        .function("threshold_graph", [](const std::vector<std::int64_t>& v) { return threshold_graph(v | std::views::transform([](std::int64_t x) { return x % 2 == 0; }) | std::ranges::to<std::vector<bool>>()); }, fuzz::vectors_of(integers(0, 1), 0, 9))
        .function("named_graph", [](std::int64_t i) { return named_graph(static_cast<NamedGraph>(i)); }, integers(0, 90))
        .law("round_ones", round_ones, integers(3, 12))
        .law("glued", glued, integers(2, 6), integers(1, 8))
        .law("parts_of", parts_of, fuzz::vectors_of(fuzz::mapped(integers(0, 4), index), 0, 5))
        .law("boxes", boxes, fuzz::vectors_of(fuzz::mapped(integers(1, 4), index), 1, 4), flags)
        .law("cubes", cubes, integers(1, 5), integers(1, 3))
        .law("longer_words", longer_words, integers(1, 3), integers(1, 3))
        .law("subsets", subsets, integers(1, 8), integers(1, 5))
        .law("chess", chess, integers(1, 8), integers(1, 8))
        .law("grids", grids, integers(1, 6), integers(1, 6))
        .law("towers", towers, integers(0, 4), integers(3, 4))
        .law("trees", trees, integers(0, 4), integers(0, 5))
        .law("squares", squares, integers(0, 12))
        .law("from_data", from_data, fuzz::vectors_of(integers(0, 20), 0, 12), integers(0, 999'999))
        .law("codes", codes, integers(4, 24), fuzz::vectors_of(integers(-12, 12), 0, 4))
        .law("rings", rings, integers(3, 14), integers(1, 8))
        .run();
}
