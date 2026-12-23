// NimbleCAS distributed graph search — shortest paths and tabu search as task graphs over SGEE.
// @author Olumuyiwa Oluwasanmi
//
// `nimblecas.search` fans A*, Dijkstra and tabu search across THREADS. This module fans the same
// searches across PROCESSES, by expressing each round as a `TaskGraph` of `nimblecas.taskdag`
// tasks that any `Executor` can run: the serial reference, the local parallel one, or
// `nimblecas.taskdag_sgee`'s distributed executor over a broker.
//
// WHY THE GRAPH HAS TO BE DATA.
//
// The in-process search API takes the graph as CALLBACKS — `SuccessorFn`, `CostFn`,
// `HeuristicFn`. A `std::function` cannot be serialised, and a `TaskFn` receives only bytes, so a
// callback-defined graph cannot cross a process boundary at all. Distributing search therefore
// requires the graph itself to have a wire representation, and that is what `WireGraph` is: a
// finite directed graph over dense node ids with explicit edge costs and an explicit per-node
// heuristic. This is not a limitation invented here; it is the shape a stored graph already has
// once it is loaded from a file, a database or a message.
//
// `successors_of` / `cost_of` / `heuristic_of` turn a `WireGraph` back into the callbacks the
// in-process algorithms take, so the SAME graph can drive both the distributed search and the
// serial oracle it must agree with. That is what makes the equivalence claims below testable
// rather than aspirational.
//
// HOW A ROUND IS DISTRIBUTED.
//
// Nodes are partitioned into contiguous SLICES, one per shard. A round hands each shard its own
// slice's adjacency together with the frontier nodes that fall in that slice, and the shard
// relaxes every out-edge of those nodes, returning PROPOSALS — (target, tentative distance,
// parent) triples. The coordinator merges the proposals, keeps the improvements, and the nodes
// that improved become the next round's frontier. The run ends when a round proposes no
// improvement.
//
// Each round is a fresh, static `TaskGraph` with no dependencies between its tasks — shards
// relax disjoint node sets, so they cannot interfere. This is the coordinator-loop-over-static-
// graphs shape that `nimblecas.logic_dist` describes as future work for SLD resolution; here it
// is the natural fit, because a search frontier is DATA that the coordinator already holds,
// whereas a suspended derivation is a continuation that would have to be captured first.
//
// WHY ROUND-BASED RELAXATION AND NOT DISTRIBUTED DIJKSTRA.
//
// Dijkstra settles one minimum-key node at a time; that serialisation is the whole algorithm and
// there is nothing in it to distribute. Relaxing by rounds — every node whose distance improved
// last round relaxes its out-edges this round — computes the SAME distances for non-negative
// edge weights, because a shortest path of k edges is fully relaxed after k rounds. It trades a
// larger total number of edge relaxations for rounds that are embarrassingly parallel, which is
// the right trade exactly when the graph is large enough to be worth distributing and the wrong
// one when it is not. `distributed_sssp` on a two-node graph is slower than `dijkstra`, and that
// is expected rather than a defect.
//
// WHAT IS GUARANTEED, AND WHAT IS NOT.
//
//   * COSTS ARE EXACT. `distributed_sssp` returns the same distances as `dijkstra`, and
//     `distributed_shortest_path` and `distributed_a_star` return the same total cost as
//     `dijkstra` and `a_star`. This is a provable consequence of round-based relaxation over
//     non-negative weights, not a hope, and the tests assert it against those functions directly.
//   * PATHS ARE EQUAL WHERE THE OPTIMUM IS UNIQUE. When several optimal paths exist, this module
//     breaks ties toward the LOWEST parent node id, which is the same rule `dijkstra` applies at
//     relaxation time — but the serial search visits nodes in settle order and this one visits
//     them in rounds, so the two can select different optimal parents. Rather than claim an
//     equivalence that has not been proved, the guarantee stated is cost equality always and path
//     equality when the optimal path is unique.
//   * THE HEURISTIC ONLY PRUNES. `distributed_a_star` uses an admissible heuristic to discard
//     proposals that cannot beat the best goal distance found so far. Pruning never changes the
//     goal's distance, but it does leave OTHER nodes' distances non-final, which is why
//     `distributed_a_star` returns a path and a cost and never a distance table.
//
// COST OF THE WIRE. Each round re-ships every shard's slice of the adjacency, so a run of R
// rounds moves roughly R times the graph. A locality-aware executor that kept a shard's slice
// resident between rounds would remove that, and doing so needs two additions to the SGEE C ABI
// rather than any change here. Until then the honest characterisation is that this module pays
// bandwidth to buy parallelism, and is worth it when expanding a node costs more than shipping
// its edges.

export module nimblecas.search_dist;

import std;
import nimblecas.core;
import nimblecas.search;
import nimblecas.taskdag;

export namespace nimblecas::search_dist {

// The registered operations. Versioned, because a wire format is part of the contract between a
// coordinator and a worker that may be running a different build: bumping the version is how an
// incompatible change announces itself instead of being discovered as a mis-parsed payload.
inline constexpr std::string_view relax_op_id = "nimblecas.search.relax_shard/v1";
inline constexpr std::string_view tabu_op_id = "nimblecas.search.tabu_run/v1";
// One depth-limited probe of a single root branch, for iterative deepening.
inline constexpr std::string_view dls_op_id = "nimblecas.search.depth_limited/v1";
// One pivot round's update of one row block, for Floyd-Warshall.
inline constexpr std::string_view fw_op_id = "nimblecas.search.floyd_block/v1";
// Triangles closed at the nodes of one shard.
inline constexpr std::string_view tri_op_id = "nimblecas.search.triangle_shard/v1";
// The cheapest edge leaving each component a shard touches, for Boruvka.
inline constexpr std::string_view mst_op_id = "nimblecas.search.boruvka_shard/v1";

// How a round combines a path value with an edge, as a SEMIRING -- which is what these searches
// actually have in common once the arithmetic is named honestly.
//
//   min_plus: value = sum of edge costs, best = smallest. Shortest paths.
//   max_min:  value = smallest edge on the route, best = largest. Widest (bottleneck) paths.
//
// The round loop, the sharding, the frontier and the merge are identical for both; only the two
// operations change. Writing it once and parameterising by semiring is not generality for its own
// sake -- it is why widest paths needed no new round machinery, and why a bug fixed in the loop is
// fixed for every search built on it.
enum class Semiring : std::uint8_t { min_plus, max_min };

// One directed, weighted edge. `cost` must be non-negative.
struct Edge {
    std::int64_t target{0};
    std::int64_t cost{0};

    [[nodiscard]] auto operator==(const Edge&) const noexcept -> bool = default;
};

// A finite directed graph over dense node ids 0 .. adjacency.size()-1.
//
// `heuristic` is either empty (meaning uniformly zero, so A* degenerates to Dijkstra) or exactly
// one non-negative value per node. `landscape` is the objective value used by the tabu search
// entry points and is likewise either empty or one value per node; it is separate from
// `heuristic` because a search landscape and a distance estimate are different quantities that
// happen to share a shape.
struct WireGraph {
    std::vector<std::vector<Edge>> adjacency;
    std::vector<std::int64_t> heuristic;
    std::vector<std::int64_t> landscape;

    [[nodiscard]] auto node_count() const noexcept -> std::size_t { return adjacency.size(); }
};

// ---------------------------------------------------------------------------
// Validation and adaptation.
// ---------------------------------------------------------------------------

// Checks the invariants every entry point relies on: every edge target in range, every edge cost
// non-negative, and `heuristic` / `landscape` either empty or one entry per node with no negative
// heuristic value. `domain_error` names the first violation found.
//
// Checking HERE means a malformed graph is refused by the coordinator rather than discovered by a
// worker that can only fail on arrival.
[[nodiscard]] auto validate(const WireGraph& g) -> Result<void>;

// The in-process callbacks for this graph, so the serial algorithms in `nimblecas.search` can be
// run over the very same graph as the distributed ones. A successor query for a node outside the
// graph yields no successors; a cost query for an edge that does not exist yields 0.
[[nodiscard]] auto successors_of(const WireGraph& g) -> SuccessorFn;
[[nodiscard]] auto cost_of(const WireGraph& g) -> CostFn;
[[nodiscard]] auto heuristic_of(const WireGraph& g) -> HeuristicFn;

// ---------------------------------------------------------------------------
// Wire format.
// ---------------------------------------------------------------------------
//
// Little-endian fixed-width integers throughout, matching the convention `nimblecas.taskdag_sgee`
// already uses for envelope framing. Signed values are carried as their two's-complement bit
// pattern, which C++20 onward defines exactly, so INT64_MIN survives a round trip unchanged.
//
// A payload is not trusted: bytes that do not describe a graph, a frontier or a result that fits the
// graph are a `syntax_error`, in the workers and in the coordinator.

// Encodes the slice of `g` covering nodes [first, first + count), together with the graph's node
// count and the heuristic values for that slice. `domain_error` if the slice is out of range.
[[nodiscard]] auto encode_slice(const WireGraph& g, std::size_t first, std::size_t count)
    -> Result<Payload>;

// One node of a frontier: the node and the distance it was reached at.
struct FrontierEntry {
    std::int64_t node{0};
    std::int64_t distance{0};

    [[nodiscard]] auto operator==(const FrontierEntry&) const noexcept -> bool = default;
};

// Encodes a frontier together with the pruning bound. `bound` is the best goal distance known so
// far, or INT64_MAX for "no bound yet"; a shard discards a proposal whose distance plus the
// target's heuristic exceeds it.
[[nodiscard]] auto encode_frontier(std::span<const FrontierEntry> frontier, std::int64_t bound)
    -> Result<Payload>;

// One relaxation result: reaching `target` at `distance` by way of `parent`.
struct Proposal {
    std::int64_t target{0};
    std::int64_t distance{0};
    std::int64_t parent{0};

    [[nodiscard]] auto operator==(const Proposal&) const noexcept -> bool = default;
};

[[nodiscard]] auto decode_proposals(std::span<const std::byte> bytes) -> Result<std::vector<Proposal>>;

// ---------------------------------------------------------------------------
// Running.
// ---------------------------------------------------------------------------

// Registers both operations. BOTH the coordinator and every worker must call this on their own
// registry at startup: the distributed executor ships an op id and arguments, never code, so a
// worker that has not registered an op cannot run the task it is handed.
[[nodiscard]] auto register_ops(TaskRegistry& reg) -> Result<void>;

// Builds one round's task graph: one task per shard, each carrying its slice and its share of the
// frontier as bound literals, with no dependencies between them.
//
// There are at most as many shards as nodes (one for an empty graph), here and in every function
// below: a larger `shard_count` counts as the number of nodes.
//
// Exposed because a round is the unit a scheduler or a profiler wants to see. `domain_error` if
// `shard_count` is zero or the graph is malformed.
[[nodiscard]] auto build_round_graph(const TaskRegistry& reg, const WireGraph& g,
                                     std::span<const FrontierEntry> frontier, std::int64_t bound,
                                     std::size_t shard_count) -> Result<TaskGraph>;

// Single-source shortest distances from `start`, computed by distributed round-based relaxation.
//
// Returns one entry per node: the exact distance, or `std::nullopt` for a node unreachable from
// `start`. These are the SAME distances `dijkstra` computes.
//
// `domain_error` for a malformed graph, a `start` out of range or a zero `shard_count`;
// `overflow` if a path cost exceeds std::int64_t; `not_converged` if the round budget (one round
// per node, which a correct run can never exhaust) is used up — a guard that says so honestly
// rather than assuming the bound holds.
[[nodiscard]] auto distributed_sssp(const WireGraph& g, std::int64_t start,
                                    std::size_t shard_count, Executor& exec)
    -> Result<std::vector<std::optional<std::int64_t>>>;

// Minimum-cost path from `start` to `goal_node` and its total cost, both endpoints included, and
// just `{start}` with cost 0 when they are the same node.
//
// The cost equals `dijkstra`'s cost exactly. The path equals `dijkstra`'s path when the optimal
// path is unique; where several optima exist, ties break toward the lowest parent node id.
// `undefined_value` when `goal_node` is not reachable.
[[nodiscard]] auto distributed_shortest_path(const WireGraph& g, std::int64_t start,
                                             std::int64_t goal_node, std::size_t shard_count,
                                             Executor& exec)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>>;

// As `distributed_shortest_path`, but the graph's heuristic prunes relaxations that cannot beat
// the best goal distance found so far. The heuristic must be admissible — never overestimating
// the true remaining distance — which `validate` cannot check and the caller must guarantee; an
// inadmissible heuristic makes the result wrong rather than merely slow.
//
// Returns the same cost as `a_star` over the same graph. No distance table is returned, because
// pruning leaves non-goal distances non-final.
[[nodiscard]] auto distributed_a_star(const WireGraph& g, std::int64_t start,
                                      std::int64_t goal_node, std::size_t shard_count,
                                      Executor& exec)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>>;

// Breadth-first search from `start` to the lowest-numbered goal in `goals`, level by level.
//
// This is the round loop with every edge weighted 1, so the round index IS the BFS level and no
// separate mechanism is needed. The returned path has the FEWEST EDGES, which is the property
// `bfs` guarantees; where several shortest-hop paths exist, ties break toward the lowest parent
// node id, so the path matches `bfs`'s where the shallowest path is unique.
//
// `undefined_value` when no goal is reachable; `domain_error` for an out-of-range node or a zero
// `shard_count`.
[[nodiscard]] auto distributed_bfs(const WireGraph& g, std::int64_t start,
                                   std::span<const std::int64_t> goals, std::size_t shard_count,
                                   Executor& exec) -> Result<std::vector<std::int64_t>>;

// Every node reachable from `start`, in ascending node order.
//
// THIS IS THE DISTRIBUTED FORM OF DEPTH-FIRST SEARCH, and the name says what is honestly on
// offer. DFS is defined by its VISIT ORDER: the leftmost branch is explored to exhaustion before
// its sibling, and that order is a strict sequence with no independent pieces to hand out. A
// worker cannot be given "the next node in depth-first order" without first being told the answer
// to the whole search. Parallel DFS in the literature relies on WORK STEALING, where an idle
// worker takes an unexplored branch from a busy one -- which needs a worker to enqueue work it
// discovers, and a `TaskFn` has no broker handle to do it with (the same limit
// `nimblecas.logic_dist` documents).
//
// What survives distribution is DFS's ANSWER rather than its route: the set of reachable nodes is
// the same whichever order they are visited in. That set is what this computes, by frontier
// rounds, and it equals the set of nodes `dfs_iterative` would visit given an unbounded depth.
// Offering it under a name that promises reachability rather than depth-first order is the honest
// way to ship this; a `distributed_dfs` returning nodes in some other order would be a different
// algorithm wearing DFS's name.
[[nodiscard]] auto distributed_reachable_set(const WireGraph& g, std::int64_t start,
                                             std::size_t shard_count, Executor& exec)
    -> Result<std::vector<std::int64_t>>;

// Iterative-deepening search for the goal reachable in the FEWEST EDGES, distributed by fanning
// each depth limit's ROOT BRANCHES across tasks: one task per successor of `start`, each running
// a bounded depth-first probe of its own subtree.
//
// The decomposition is the one `nimblecas.logic_dist` uses for OR-branches, and it inherits the
// same ONE-LEVEL FAN-OUT: parallelism is bounded by the root's out-degree, however deep the
// search below it runs. A root with a single successor distributes to exactly one worker.
//
// Returns the same HOP COUNT as `iterative_deepening_dfs` over the same graph, which is the
// property that algorithm guarantees. `not_converged` when `max_depth` is reached without a goal
// but deeper nodes remain; `undefined_value` when the reachable graph is exhausted first.
[[nodiscard]] auto distributed_iterative_deepening(const WireGraph& g, std::int64_t start,
                                                   std::span<const std::int64_t> goals,
                                                   std::int64_t max_depth,
                                                   std::size_t shard_count, Executor& exec)
    -> Result<std::vector<std::int64_t>>;

// Weighted A*: the graph's heuristic is scaled by the exact rational `weight_num / weight_den`
// before it prunes, so no floating point enters the decision.
//
// BOUNDED SUBOPTIMAL, and the bound is the only promise: the returned cost is at most w times the
// optimum. At w = 1 it is `distributed_a_star` and therefore optimal. A zero denominator, or a
// ratio below 1, is a `domain_error` -- a weight below 1 would prune paths that are actually
// better, which is not a speed/quality trade but a wrong answer.
[[nodiscard]] auto distributed_weighted_a_star(const WireGraph& g, std::int64_t start,
                                               std::int64_t goal_node, std::int64_t weight_num,
                                               std::int64_t weight_den, std::size_t shard_count,
                                               Executor& exec)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>>;

// All-pairs shortest distances by a distributed Floyd-Warshall.
//
// Row-block partitioned in the classical way: the algorithm's k-th iteration updates every entry
// from row k and column k alone, so with the matrix split into row blocks each block can be
// updated INDEPENDENTLY once row k is known. Every pivot k is therefore one round of a static
// task graph -- n rounds of `shard_count` independent tasks -- and this is the one algorithm here
// whose textbook form is already a wavefront rather than something reshaped to become one.
//
// `distances[i][j]` is the exact shortest distance, or `std::nullopt` when j is unreachable from
// i. `distances[i][i]` is 0 even where no self-loop exists. The values equal what `dijkstra`
// returns from each source, which is what the tests assert.
//
// `overflow` if any path cost exceeds std::int64_t; `domain_error` for a malformed graph or a
// zero `shard_count`.
[[nodiscard]] auto distributed_floyd_warshall(const WireGraph& g, std::size_t shard_count,
                                              Executor& exec)
    -> Result<std::vector<std::vector<std::optional<std::int64_t>>>>;

// ---------------------------------------------------------------------------
// Connectivity, ordering, structure.
// ---------------------------------------------------------------------------

// Connected components of the UNDIRECTED view, as one label per node: the smallest node id in
// that node's component. Two nodes are in the same component exactly when their labels match.
//
// This is min-label propagation, which is the standard parallel connectivity algorithm and needs
// no machinery of its own here: over a zero-weighted undirected graph, seeding every node with its
// own id and running the min_plus rounds propagates the smallest id through each component. Rounds
// are bounded by the graph's diameter.
//
// `domain_error` for a malformed graph or a zero `shard_count`.
[[nodiscard]] auto distributed_connected_components(const WireGraph& g, std::size_t shard_count,
                                                    Executor& exec)
    -> Result<std::vector<std::int64_t>>;

// Strongly connected components of the DIRECTED graph, as one label per node: the smallest node id
// in that node's component.
//
// u and v share a component exactly when each reaches the other, so this is computed from the
// all-pairs reachability `distributed_floyd_warshall` already produces. That is honest about what
// it costs: QUADRATIC in the number of nodes, in both memory and wire traffic, where a
// forward-backward decomposition would be near-linear on sparse graphs. The trade is deliberate --
// it reuses an algorithm that is already distributed and already tested rather than adding a
// second, subtler one -- but on a large sparse graph it is the wrong tool, and a caller sizing a
// run should know that before measuring it.
[[nodiscard]] auto distributed_strongly_connected_components(const WireGraph& g,
                                                             std::size_t shard_count,
                                                             Executor& exec)
    -> Result<std::vector<std::int64_t>>;

// A topological order of the directed graph: every edge runs from an earlier node to a later one.
//
// Kahn's algorithm by LEVELS, which is its naturally parallel form -- every node whose remaining
// in-degree has reached zero can be emitted at the same time, and one round per level counts the
// edges leaving that level. Within a level nodes are emitted in ascending id order, so the result
// is one specific topological order rather than an arbitrary one.
//
// `undefined_value` when the graph has a cycle, because then no topological order exists. That is
// a different thing from an error in the input, and a partial order covering only the acyclic part
// would be a plausible-looking wrong answer.
[[nodiscard]] auto distributed_topological_order(const WireGraph& g, std::size_t shard_count,
                                                 Executor& exec)
    -> Result<std::vector<std::int64_t>>;

// The k-core: the largest subgraph of the UNDIRECTED view in which every node has degree at least
// `k`, returned as its nodes in ascending order.
//
// Computed by peeling: every node whose degree has fallen below k is removed, its neighbours lose
// a degree, and the removal cascades. Each peeling wave is one round. An empty result is a real
// answer -- many graphs have no k-core at all for large k -- and not an error.
//
// Degrees are counted on the SIMPLE undirected view: parallel edges count once and self-loops not
// at all, which is the usual definition and the one that makes "degree at least k" mean what a
// reader expects.
//
// `domain_error` for a negative `k`, a malformed graph, or a zero `shard_count`.
[[nodiscard]] auto distributed_k_core(const WireGraph& g, std::int64_t k, std::size_t shard_count,
                                      Executor& exec) -> Result<std::vector<std::int64_t>>;

// The number of triangles through each node of the UNDIRECTED view.
//
// Every triangle is counted once at each of its three corners, which is the per-node definition
// clustering coefficients are built on; the total number of distinct triangles is the sum divided
// by three. Self-loops and parallel edges close nothing and are ignored.
//
// Each shard counts only at its own nodes but receives the whole graph, because closing a triangle
// at u needs the neighbourhoods of u's neighbours and those live anywhere.
[[nodiscard]] auto distributed_triangle_counts(const WireGraph& g, std::size_t shard_count,
                                               Executor& exec)
    -> Result<std::vector<std::int64_t>>;

// The widest (bottleneck) path from `start` to `goal_node`: the route whose NARROWEST edge is as
// wide as possible, returned with that width.
//
// This is the same round loop under the (max, min) semiring instead of (min, +) -- the value of a
// route is its smallest edge rather than its total, and the best route is the largest such value.
// It needed no new round machinery, which is the payoff for naming the semiring.
//
// `undefined_value` when `goal_node` is unreachable. A path from a node to itself is `{start}`
// with width INT64_MAX, since an empty route has no narrow edge to limit it.
[[nodiscard]] auto distributed_widest_path(const WireGraph& g, std::int64_t start,
                                           std::int64_t goal_node, std::size_t shard_count,
                                           Executor& exec)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>>;

// One edge of a minimum spanning forest.
struct MstEdge {
    std::int64_t u{0};
    std::int64_t v{0};
    std::int64_t weight{0};

    [[nodiscard]] auto operator==(const MstEdge&) const noexcept -> bool = default;
};

// A minimum spanning forest of the UNDIRECTED view, as its edges in ascending (u, v) order
// together with the total weight.
//
// Boruvka's algorithm, which is the one classical MST algorithm that is parallel by construction:
// every component finds its own cheapest outgoing edge simultaneously, all those edges are added,
// and the components merge. The number of components at least halves each round, so the whole run
// is a logarithmic number of rounds rather than one round per edge.
//
// A FOREST, not a tree: a disconnected graph has no spanning tree, and returning one component's
// tree while silently dropping the rest would be worse than saying so. The result spans each
// component separately, and `edges.size()` equals the node count minus the number of components.
//
// Ties are broken by the total order (weight, u, v). That is not cosmetic -- Boruvka can close a
// cycle when two components each pick a different edge of equal weight between them, and a strict
// total order on edges is what rules that out. It also makes the forest reproducible.
//
// `overflow` if the total weight exceeds std::int64_t.
[[nodiscard]] auto distributed_minimum_spanning_forest(const WireGraph& g, std::size_t shard_count,
                                                       Executor& exec)
    -> Result<std::pair<std::vector<MstEdge>, std::int64_t>>;

// Multi-start tabu search over the graph's `landscape`, one independent run per start, each
// distributed as its own task. A state is a single node; its neighbours are that node's
// successors; its objective is `landscape[node]`.
//
// Returns the best state and objective across the runs, reduced by the same deterministic rule
// `parallel_multistart_tabu` uses — lowest objective wins, ties broken by lexicographically
// smaller state — so the two agree exactly on the same inputs.
//
// `domain_error` for an empty `starts`, a start out of range, a negative tenure or iteration
// count, or a graph with no landscape.
[[nodiscard]] auto distributed_multistart_tabu(const WireGraph& g,
                                               std::span<const std::int64_t> starts,
                                               std::int64_t tabu_tenure, std::int64_t max_iters,
                                               Executor& exec)
    -> Result<std::pair<TabuState, std::int64_t>>;

}  // namespace nimblecas::search_dist
