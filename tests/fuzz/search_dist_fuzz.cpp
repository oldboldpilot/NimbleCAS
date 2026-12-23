// Fuzz tests for nimblecas.search_dist (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// On small random graphs every algorithm is compared with a definition evaluated by brute force. In the
// laws about corruption a payload is altered on the way to the workers or back: whatever arrives, the
// answer is a value or an error, and no access goes beyond the graph (the checks of the library stop the
// program otherwise).

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.search;
import nimblecas.search_dist;
import nimblecas.taskdag;

using namespace nimblecas;
using namespace nimblecas::search_dist;

namespace {

using i64 = std::int64_t;
using Table = std::vector<std::vector<std::optional<i64>>>;

constexpr i64 kNodes = 7;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto at(i64 v) -> std::size_t { return static_cast<std::size_t>(v); }
auto shards_of(i64 n) -> std::size_t { return static_cast<std::size_t>(n); }

// Each number is an edge: source, target and a cost from 0 to 9.
auto graph_of(const std::vector<i64>& edges, i64 nodes) -> WireGraph {
    WireGraph g{.adjacency = std::vector<std::vector<Edge>>(at(nodes)), .heuristic = {}, .landscape = {}};
    for (const i64 e : edges) {
        g.adjacency.at(at(e % nodes)).push_back({.target = e / 10 % nodes, .cost = e / 100 % 10});
    }
    for (i64 v = 0; v < nodes; ++v) {
        g.landscape.push_back(v * 5 % 7 - 3);
    }
    return g;
}
auto undirected(const WireGraph& g) -> WireGraph {
    WireGraph out = g;
    for (i64 u = 0; const auto& row : g.adjacency) {
        for (const Edge& e : row) {
            out.adjacency.at(at(e.target)).push_back({.target = u, .cost = e.cost});
        }
        ++u;
    }
    return out;
}
// Shortest distances by relaxing all edges as often as there are nodes.
auto distances(const WireGraph& g) -> Table {
    const std::size_t n = g.node_count();
    Table d(n, std::vector<std::optional<i64>>(n));
    for (std::size_t s = 0; s < n; ++s) {
        auto& row = d.at(s);
        row.at(s) = 0;
        for (std::size_t round = 0; round < n; ++round) {
            for (std::size_t u = 0; u < n; ++u) {
                for (const Edge& e : g.adjacency.at(u)) {
                    if (row.at(u) && (!row.at(at(e.target)) || *row.at(u) + e.cost < *row.at(at(e.target)))) {
                        row.at(at(e.target)) = *row.at(u) + e.cost;
                    }
                }
            }
        }
    }
    return d;
}
auto unit(WireGraph g) -> WireGraph {
    for (auto& row : g.adjacency) {
        std::ranges::for_each(row, [](Edge& e) { e.cost = 1; });
    }
    return g;
}
auto cheapest(const WireGraph& g, i64 u, i64 v) -> std::optional<i64> {
    std::optional<i64> out;
    for (const Edge& e : g.adjacency.at(at(u))) {
        if (e.target == v) {
            out = std::min(out.value_or(e.cost), e.cost);
        }
    }
    return out;
}
// The cost of a route from u to v along edges, if it is one.
auto cost_along(const WireGraph& g, const std::vector<i64>& path, i64 u, i64 v) -> std::optional<i64> {
    if (path.empty() || path.front() != u || path.back() != v) {
        return std::nullopt;
    }
    i64 sum = 0;
    for (const auto& [a, b] : path | std::views::adjacent<2>) {
        const auto c = cheapest(g, a, b);
        if (!c) {
            return std::nullopt;
        }
        sum += *c;
    }
    return sum;
}

// --- Laws ---

auto shortest(const std::vector<i64>& edges, i64 nodes, i64 ends, i64 shards) -> fuzz::Verdict {
    WireGraph g = graph_of(edges, nodes);
    const i64 s = ends % nodes;
    const i64 e = ends / 10 % nodes;
    const Table d = distances(g);
    const auto want = d.at(at(s)).at(at(e));
    for (std::size_t v = 0; v < g.node_count(); ++v) {
        g.heuristic.push_back(d.at(v).at(at(e)).value_or(0) / 2);  // never too large
    }
    const auto exec = serial_executor();
    const auto all = distributed_floyd_warshall(g, shards_of(shards), *exec);
    const auto one = distributed_sssp(g, s, shards_of(shards), *exec);
    if (!all || *all != d || !one || *one != d.at(at(s))) {
        return "wrong distances";
    }
    const auto good = [&](const auto& route, i64 factor) {
        return want ? route && route->second <= factor * *want && route->second >= *want && cost_along(g, route->first, s, e) == route->second
                    : route.error_or(MathError::overflow) == MathError::undefined_value;
    };
    return holds(good(distributed_shortest_path(g, s, e, shards_of(shards), *exec), 1) && good(distributed_a_star(g, s, e, shards_of(shards), *exec), 1) &&
                     good(distributed_weighted_a_star(g, s, e, 2, 1, shards_of(shards), *exec), 2),
                 "wrong route");
}
auto fewest_edges(const std::vector<i64>& edges, i64 nodes, i64 ends, i64 shards) -> fuzz::Verdict {
    const WireGraph g = graph_of(edges, nodes);
    const i64 s = ends % nodes;
    const std::array goals{ends / 10 % nodes, ends / 100 % nodes};
    const auto hops = distances(unit(g)).at(at(s));
    const auto exec = serial_executor();
    std::optional<i64> want;
    for (const i64 v : goals) {
        want = hops.at(at(v)) && (!want || *hops.at(at(v)) < *want) ? hops.at(at(v)) : want;
    }
    const auto good = [&](const auto& path) {
        return want ? path && std::ssize(*path) == *want + 1 && path->front() == s && std::ranges::contains(goals, path->back()) && cost_along(unit(g), *path, s, path->back()) == want
                    : path.error_or(MathError::overflow) == MathError::undefined_value;
    };
    std::vector<i64> reachable;
    for (i64 v = 0; v < nodes; ++v) {
        if (hops.at(at(v))) {
            reachable.push_back(v);
        }
    }
    const auto set = distributed_reachable_set(g, s, shards_of(shards), *exec);
    return holds(good(distributed_bfs(g, s, goals, shards_of(shards), *exec)) && good(distributed_iterative_deepening(g, s, goals, nodes + 1, shards_of(shards), *exec)) && set && *set == reachable,
                 "not the fewest edges");
}
auto components(const std::vector<i64>& edges, i64 nodes, i64 shards) -> fuzz::Verdict {
    const WireGraph g = graph_of(edges, nodes);
    const Table one_way = distances(g);
    const Table both = distances(undirected(g));
    const auto exec = serial_executor();
    const auto weak = distributed_connected_components(g, shards_of(shards), *exec);
    const auto strong = distributed_strongly_connected_components(g, shards_of(shards), *exec);
    if (!weak || !strong) {
        return "refused a graph";
    }
    for (std::size_t u = 0; u < g.node_count(); ++u) {
        for (std::size_t v = 0; v < g.node_count(); ++v) {
            if ((weak->at(u) == weak->at(v)) != both.at(u).at(v).has_value() || (strong->at(u) == strong->at(v)) != (one_way.at(u).at(v) && one_way.at(v).at(u))) {
                return "wrong components";
            }
        }
    }
    const auto order = distributed_topological_order(g, shards_of(shards), *exec);
    bool cyclic = false;
    std::vector<std::size_t> place(g.node_count());
    for (std::size_t i = 0; order && i < order->size(); ++i) {
        place.at(at(order->at(i))) = i;
    }
    for (std::size_t u = 0; u < g.node_count(); ++u) {
        for (const Edge& e : g.adjacency.at(u)) {
            cyclic = cyclic || one_way.at(at(e.target)).at(u).has_value();
            if (order && place.at(u) >= place.at(at(e.target))) {
                return "an edge that goes back";
            }
        }
    }
    return holds(order ? !cyclic && order->size() == g.node_count() : cyclic && order == std::unexpected(MathError::undefined_value), "wrong about a cycle");
}
auto structure(const std::vector<i64>& edges, i64 nodes, i64 k, i64 shards) -> fuzz::Verdict {
    const WireGraph g = graph_of(edges, nodes);
    const WireGraph both = undirected(g);
    const auto joined = [&](i64 u, i64 v) { return u != v && cheapest(both, u, v).has_value(); };
    const auto exec = serial_executor();
    const auto counts = distributed_triangle_counts(g, shards_of(shards), *exec);
    const auto core = distributed_k_core(g, k, shards_of(shards), *exec);
    if (!counts || !core) {
        return "refused a graph";
    }
    std::vector<i64> left(at(nodes));
    std::ranges::iota(left, i64{0});
    for (std::size_t before = left.size() + 1; before != left.size();) {
        before = left.size();
        const auto now = left;
        std::erase_if(left, [&](i64 u) { return std::ranges::count_if(now, [&](i64 v) { return joined(u, v); }) < k; });
    }
    for (i64 u = 0; u < nodes; ++u) {
        i64 want = 0;
        for (i64 v = 0; v < nodes; ++v) {
            for (i64 w = 0; w < v; ++w) {
                want += joined(u, v) && joined(u, w) && joined(v, w) ? 1 : 0;
            }
        }
        if (counts->at(at(u)) != want) {
            return "wrong number of triangles";
        }
    }
    return holds(*core == left, "wrong core");
}
auto forest(const std::vector<i64>& edges, i64 nodes, i64 shards) -> fuzz::Verdict {
    const WireGraph g = graph_of(edges, nodes);
    // Kruskal's algorithm.
    std::vector<std::array<i64, 3>> list;
    for (i64 u = 0; const auto& row : g.adjacency) {
        for (const Edge& e : row) {
            list.push_back({e.cost, u, e.target});
        }
        ++u;
    }
    std::ranges::sort(list);
    std::vector<i64> label(at(nodes));
    std::ranges::iota(label, i64{0});
    i64 weight = 0;
    std::size_t size = 0;
    for (const auto& [c, u, v] : list) {
        const i64 from = label.at(at(u));
        const i64 to = label.at(at(v));
        if (from != to) {
            std::ranges::replace(label, from, to);
            weight += c;
            ++size;
        }
    }
    const auto exec = serial_executor();
    const auto got = distributed_minimum_spanning_forest(g, shards_of(shards), *exec);
    return holds(got && got->second == weight && got->first.size() == size, "not a minimum spanning forest");
}
auto widest(const std::vector<i64>& edges, i64 nodes, i64 ends, i64 shards) -> fuzz::Verdict {
    const WireGraph g = graph_of(edges, nodes);
    const i64 s = ends % nodes;
    const i64 e = ends / 10 % nodes;
    const auto exec = serial_executor();
    const auto got = distributed_widest_path(g, s, e, shards_of(shards), *exec);
    // The largest width at which the edges at least as wide still join the ends.
    std::optional<i64> want;
    for (i64 width = 0; width < 10; ++width) {
        WireGraph wide = g;
        for (auto& row : wide.adjacency) {
            std::erase_if(row, [&](const Edge& edge) { return edge.cost < width; });
        }
        want = distances(wide).at(at(s)).at(at(e)) ? width : want;
    }
    if (s == e) {
        want = std::numeric_limits<i64>::max();
    }
    return holds(want ? got && got->second == *want : got.error_or(MathError::overflow) == MathError::undefined_value, "not the widest route");
}
auto tabu(const std::vector<i64>& edges, i64 nodes, i64 tenure, i64 iterations) -> fuzz::Verdict {
    const WireGraph g = graph_of(edges, nodes);
    std::vector<i64> starts(at(nodes));
    std::ranges::iota(starts, i64{0});
    const auto exec = serial_executor();
    const auto got = distributed_multistart_tabu(g, starts, tenure, iterations, *exec);
    return holds(got && got->first.size() == 1 && got->second == std::ranges::min(g.landscape) && g.landscape.at(at(got->first.front())) == got->second,
                 "every node was a start, and the best was missed");
}
auto views(const std::vector<i64>& edges, i64 nodes, i64 ends) -> fuzz::Verdict {
    WireGraph g = graph_of(edges, nodes);
    g.heuristic.assign(at(nodes), 4);
    const i64 u = ends % nodes;
    const i64 v = ends / 10 % nodes;
    std::vector<i64> targets;
    std::ranges::transform(g.adjacency.at(at(u)), std::back_inserter(targets), &Edge::target);
    const bool same = successors_of(g)(u) == targets && cost_of(g)(u, v) == cheapest(g, u, v).value_or(0) && heuristic_of(g)(v) == 4 && successors_of(g)(nodes).empty();
    const bool valid = validate(g).has_value();
    g.adjacency.front().push_back({.target = nodes, .cost = 0});
    return holds(same && valid && !validate(g) && g.node_count() == at(nodes), "a view differs from the graph");
}

// --- Corruption ---

// Writes other bits into a word of the payload, or cuts it off there.
auto damaged(Payload bytes, i64 place, i64 bits) -> Payload {
    const std::size_t words = bytes.size() / 8;
    if (words == 0) {
        return bytes;
    }
    const auto start = static_cast<std::ptrdiff_t>(8 * (at(place) % words));
    if (bits == 0) {
        bytes.resize(static_cast<std::size_t>(start));
        return bytes;
    }
    for (const auto& [b, raw] : std::views::zip(bytes | std::views::drop(start), std::bit_cast<std::array<std::byte, 8>>(bits))) {
        b ^= raw;
    }
    return bytes;
}
// Runs a graph and damages one of the results.
class Damaging final : public Executor {
public:
    Damaging(i64 place, i64 bits) : place_(place), bits_(bits) {}
    [[nodiscard]] auto name() const noexcept -> std::string_view override { return "damaging"; }
    [[nodiscard]] auto run(const TaskGraph& g) -> Result<TaskRunResult> override {
        return serial_executor()->run(g).transform([&](TaskRunResult out) {
            if (!out.outputs.empty()) {
                Result<Payload>& one = out.outputs.at(at(place_ / 100) % out.outputs.size());
                one = std::move(one).transform([&](Payload p) { return damaged(std::move(p), place_ % 100, bits_); });
            }
            return out;
        });
    }

private:
    i64 place_;
    i64 bits_;
};
auto lying_workers(const std::vector<i64>& edges, i64 nodes, i64 place, i64 bits) -> fuzz::Verdict {
    const WireGraph g = graph_of(edges, nodes);
    Damaging exec{place, bits};
    const i64 s = place % nodes;
    const std::array goals{nodes - 1};
    const auto sssp = distributed_sssp(g, s, 2, exec);
    const auto bfs = distributed_bfs(g, s, goals, 2, exec);
    const auto deep = distributed_iterative_deepening(g, s, goals, 4, 2, exec);
    const auto all = distributed_floyd_warshall(g, 2, exec);
    const auto order = distributed_topological_order(g, 2, exec);
    const auto core = distributed_k_core(g, 2, 2, exec);
    const auto counts = distributed_triangle_counts(g, 2, exec);
    const auto tree = distributed_minimum_spanning_forest(g, 2, exec);
    const auto best = distributed_multistart_tabu(g, goals, 1, 3, exec);
    const auto inside = [&](i64 v) { return v >= 0 && v < nodes; };
    return holds((!sssp || sssp->size() == at(nodes)) && (!bfs || std::ranges::all_of(*bfs, inside)) && (!deep || std::ranges::all_of(*deep, inside)) &&
                     (!all || all->size() == at(nodes)) && (!order || std::ranges::all_of(*order, inside)) && (!core || std::ranges::all_of(*core, inside)) &&
                     (!counts || counts->size() == at(nodes)) && (!best || inside(best->first.front())) &&
                     (!tree || std::ranges::all_of(tree->first, [&](const MstEdge& e) { return inside(e.u) && inside(e.v); })),
                 "a node that is not in the graph");
}
// Damaged arguments for every operation: a slice, and words that begin with the mark of the second argument.
auto damaged_arguments(const std::vector<i64>& edges, i64 nodes, const std::vector<i64>& words, i64 place, i64 bits) -> fuzz::Verdict {
    WireGraph g = graph_of(edges, nodes);
    g.heuristic.assign(at(nodes), 1);
    TaskRegistry reg;
    const std::array frontier{FrontierEntry{.node = place % nodes, .distance = 0}};
    if (!register_ops(reg)) {
        return "the operations were refused";
    }
    const auto run = [&](std::string_view op, Payload first, Payload second) -> Result<Payload> {
        TaskGraph graph;
        return graph.add_named_task(reg, OpId{op}, {std::move(first), std::move(second)}).and_then([&](const auto&) { return serial_executor()->run(graph); }).and_then([](const TaskRunResult& r) {
            return r.outputs.front();
        });
    };
    constexpr std::uint64_t kTabu = 0x4e43535f54425531ULL;
    // Many iterations of the tabu search are a long search, not an error: these numbers are kept small.
    const auto text = [&](std::uint64_t mark) {
        Payload out;
        const auto append = [&](std::uint64_t v) { out.append_range(std::bit_cast<std::array<std::byte, 8>>(v)); };
        append(mark);
        std::ranges::for_each(words, [&](i64 v) { append(static_cast<std::uint64_t>(mark == kTabu ? v % 1000 : v)); });
        return out;
    };
    constexpr std::uint64_t kProbe = 0x4e43535f444c5331ULL;
    constexpr std::uint64_t kFloyd = 0x4e43535f46574b31ULL;
    constexpr std::uint64_t kTriangles = 0x4e43535f54524931ULL;
    constexpr std::uint64_t kForest = 0x4e43535f4d535431ULL;
    return encode_slice(g, 0, at(nodes))
        .and_then([&](const Payload& whole) { return encode_frontier(frontier, 5).transform([&](const Payload& front) { return std::pair{whole, front}; }); })
        .transform([&](const auto& arguments) -> fuzz::Verdict {
            const auto& [whole, front] = arguments;
            const Payload slice = damaged(whole, place, bits);
            const auto relaxed = run(relax_op_id, slice, front);
            const auto proposals = relaxed.and_then([](const Payload& p) { return decode_proposals(p); });
            const auto other = run(relax_op_id, whole, damaged(front, place, bits));
            for (const Payload& graph : {slice, whole}) {
                for (const auto& [op, mark] : {std::pair{tabu_op_id, kTabu}, std::pair{dls_op_id, kProbe}, std::pair{tri_op_id, kTriangles}, std::pair{mst_op_id, kForest}}) {
                    if (const auto r = run(op, graph, text(mark)); !r && r.error() != MathError::syntax_error) {
                        return "another error than syntax_error";
                    }
                }
            }
            const auto rows = run(fw_op_id, text(kFloyd), text(kFloyd));
            return holds((!relaxed || proposals) && (!other || decode_proposals(*other)) && (rows || rows == std::unexpected(MathError::syntax_error) || rows == std::unexpected(MathError::overflow)), "the workers wrote what cannot be read");
        })
        .value_or(fuzz::Verdict{"a good graph was refused"});
}
auto rounds(const std::vector<i64>& edges, i64 nodes, i64 shards) -> fuzz::Verdict {
    const WireGraph g = graph_of(edges, nodes);
    TaskRegistry reg;
    const auto ready = register_ops(reg);
    const auto graph = build_round_graph(reg, g, {}, 0, shards_of(shards));
    return holds(ready && graph && graph->size() == at(std::min(shards, nodes)), "not one task for each shard");
}

}  // namespace

auto main() -> int {
    const auto edges = fuzz::vectors_of(fuzz::integers(0, 999'999), 0, 14);
    const auto nodes = fuzz::integers(1, kNodes);
    const auto ends = fuzz::integers(0, 999);
    const auto shards = fuzz::mixed(fuzz::integers(1, 9), fuzz::integers(std::numeric_limits<i64>::max() - 1, std::numeric_limits<i64>::max()), 0.1);
    const auto places = fuzz::integers(0, 9'999);
    const auto bits = fuzz::mixed(fuzz::integers(0, 15), fuzz::Arbitrary<i64>::make(), 0.4);
    return fuzz::Suite("fuzz: nimblecas.search_dist")
        .law("shortest", shortest, edges, nodes, ends, shards)
        .law("fewest_edges", fewest_edges, edges, nodes, ends, shards)
        .law("components", components, edges, nodes, shards)
        .law("structure", structure, edges, nodes, fuzz::integers(0, 4), shards)
        .law("forest", forest, edges, nodes, shards)
        .law("widest", widest, edges, nodes, ends, shards)
        .law("tabu", tabu, edges, nodes, fuzz::integers(0, 4), fuzz::integers(0, 9))
        .law("views", views, edges, nodes, ends)
        .law("rounds", rounds, edges, nodes, shards)
        .law("lying_workers", lying_workers, edges, nodes, places, bits)
        .law("damaged_arguments", damaged_arguments, edges, nodes, fuzz::vectors_of(bits, 0, 8), places, bits)
        .excluded("validate", "law views")
        .excluded("successors_of", "law views")
        .excluded("cost_of", "law views")
        .excluded("heuristic_of", "law views")
        .excluded("encode_slice", "law damaged_arguments")
        .excluded("encode_frontier", "law damaged_arguments")
        .excluded("decode_proposals", "law damaged_arguments")
        .excluded("register_ops", "law rounds")
        .excluded("build_round_graph", "law rounds")
        .excluded("distributed_sssp", "law shortest")
        .excluded("distributed_shortest_path", "law shortest")
        .excluded("distributed_a_star", "law shortest")
        .excluded("distributed_weighted_a_star", "law shortest")
        .excluded("distributed_floyd_warshall", "law shortest")
        .excluded("distributed_bfs", "law fewest_edges")
        .excluded("distributed_reachable_set", "law fewest_edges")
        .excluded("distributed_iterative_deepening", "law fewest_edges")
        .excluded("distributed_connected_components", "law components")
        .excluded("distributed_strongly_connected_components", "law components")
        .excluded("distributed_topological_order", "law components")
        .excluded("distributed_k_core", "law structure")
        .excluded("distributed_triangle_counts", "law structure")
        .excluded("distributed_widest_path", "law widest")
        .excluded("distributed_minimum_spanning_forest", "law forest")
        .excluded("distributed_multistart_tabu", "law tabu")
        .run();
}
