// NimbleCAS graph & tree search and dynamic programming (parallel algorithmics).
// @author Olumuyiwa Oluwasanmi
//
// A deterministic toolkit of graph/tree traversal, shortest-path, metaheuristic, and
// dynamic-programming routines. Graphs are described abstractly: a node is a
// std::int64_t id and a `SuccessorFn` returns each node's out-neighbours in the exact
// order they should be expanded. Goals are predicates and edge weights are functions,
// so no adjacency structure is ever materialised by these routines.
//
// DETERMINISM CONTRACT: every function returns the SAME result regardless of how many
// worker threads the parallel backend uses. Frontiers, priority queues, and tie-breaks
// are all ordered (lowest node id / first-in-expansion-order wins), and the one parallel
// traversal here (`parallel_bfs_levels`) merges its per-node results through an ordered
// set before returning, so it reproduces a serial level-BFS bit-for-bit.
//
// The dynamic-programming section fills dense tables of exact integers. Those tables --
// and the anti-diagonal wavefront used by `edit_distance_parallel` -- are the regular,
// rectangular, data-parallel shapes a GPU backend would offload: each independent cell of
// an anti-diagonal is a pure function of already-settled cells, so a whole diagonal maps
// to one `parallel::transform_index` launch. There is no CUDA here; the structure is
// arranged so a device kernel could drop in unchanged. All integer accumulations are
// overflow-guarded and every failure travels the railway (Result<T> / MathError); nothing
// throws.

export module nimblecas.search;

import std;
import nimblecas.core;
import nimblecas.parallel;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Graph description callbacks. A node is an integer id; the successor function
// defines the expansion order; the goal predicate defines acceptance; the cost
// function returns a NON-NEGATIVE edge weight; the heuristic is an (admissible)
// lower bound on the remaining cost to a goal.
// ---------------------------------------------------------------------------
using SuccessorFn = std::function<std::vector<std::int64_t>(std::int64_t)>;
using GoalFn = std::function<bool(std::int64_t)>;
using CostFn = std::function<std::int64_t(std::int64_t, std::int64_t)>;
using HeuristicFn = std::function<std::int64_t(std::int64_t)>;

// Fewest-edges path from `start` to the first node satisfying `goal`, found by an
// iterative FIFO breadth-first search with a visited set. The returned path includes
// both `start` and the goal node. If `start` already satisfies `goal` the path is just
// {start}. Returns undefined_value when no goal node is reachable from `start`.
[[nodiscard]] auto bfs(std::int64_t start, const GoalFn& goal, const SuccessorFn& successors)
    -> Result<std::vector<std::int64_t>>;

// Depth-first search to the first goal within `max_depth` edges of `start`, expressed
// recursively. Depth of `start` is 0; a node at depth `max_depth` is tested for the goal
// but its successors are not expanded. Successors are explored in returned order and a
// persistent visited set prevents re-expansion. Returns the path (incl. start & goal),
// or undefined_value if no goal is found within the bound. domain_error if max_depth < 0.
[[nodiscard]] auto dfs_recursive(std::int64_t start, GoalFn goal, SuccessorFn successors,
                                 std::int64_t max_depth) -> Result<std::vector<std::int64_t>>;

// Iterative (explicit-stack) form of `dfs_recursive`. It pushes each node's successors in
// reverse so the leftmost is popped first and gates acceptance/expansion at pop time,
// which reproduces the recursive pre-order exactly: for any fixed expansion order the two
// return the identical first-goal path. Same bound semantics and errors as above.
[[nodiscard]] auto dfs_iterative(std::int64_t start, const GoalFn& goal,
                                 const SuccessorFn& successors, std::int64_t max_depth)
    -> Result<std::vector<std::int64_t>>;

// Iterative-deepening DFS: repeated depth-limited searches with the bound growing from 0
// up to `max_depth`, returning the SHALLOWEST goal (fewest edges), matching a BFS-style
// depth while keeping DFS's linear memory. Cycles are broken with an on-path (ancestor)
// check rather than a global visited set, so a goal reachable within the bound is never
// missed. Path includes start & goal; undefined_value if unreachable within the bound;
// domain_error if max_depth < 0.
[[nodiscard]] auto iterative_deepening_dfs(std::int64_t start, GoalFn goal,
                                           SuccessorFn successors, std::int64_t max_depth)
    -> Result<std::vector<std::int64_t>>;

// Minimum-cost path from `start` to the first goal under NON-NEGATIVE edge weights,
// returned as (path, total_cost). A binary-heap priority queue ordered by (distance,
// node id) makes the search deterministic; on equal tentative distances the predecessor
// with the lower node id wins. Returns domain_error if any traversed edge weight is
// negative, overflow if a cost sum exceeds std::int64_t, and undefined_value if no goal
// is reachable.
[[nodiscard]] auto dijkstra(std::int64_t start, const GoalFn& goal, const SuccessorFn& successors,
                            const CostFn& cost)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>>;

// A* search: Dijkstra guided by an admissible `heuristic` (a lower bound on the remaining
// cost to a goal). Nodes are ordered by f = g + h with ties broken by g then node id, and
// tentative costs are relaxed lazily so an admissible-but-inconsistent heuristic still
// yields the optimum. The returned total cost is the true path cost g and EQUALS the cost
// `dijkstra` reports for the same problem. Same error semantics as `dijkstra`.
[[nodiscard]] auto a_star(std::int64_t start, const GoalFn& goal, const SuccessorFn& successors,
                          const CostFn& cost, const HeuristicFn& heuristic)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>>;

// Breadth-first search that returns nodes grouped by level (level 0 is {start}), stopping
// after at most `max_levels` levels or when the frontier empties. Each frontier is
// expanded IN PARALLEL: `parallel::transform_index` maps every frontier node to its
// successor list concurrently, after which the newly discovered nodes are merged through
// an ordered set (each level sorted ascending). The result is therefore identical to a
// serial level-BFS regardless of thread count. Returns domain_error if max_levels < 0;
// an empty result when max_levels == 0.
[[nodiscard]] auto parallel_bfs_levels(std::int64_t start, SuccessorFn successors,
                                       std::int64_t max_levels)
    -> Result<std::vector<std::vector<std::int64_t>>>;

// ---------------------------------------------------------------------------
// Tabu search (metaheuristic local search).
// ---------------------------------------------------------------------------
using TabuState = std::vector<std::int64_t>;
using NeighborFn = std::function<std::vector<TabuState>(const TabuState&)>;
using ObjectiveFn = std::function<std::int64_t(const TabuState&)>;

// Minimise `objective` over the neighbourhood graph induced by `neighbors`, starting from
// `initial`. Each iteration moves to the best admissible neighbour -- the lowest objective
// value, ties broken by the lexicographically smallest state -- where a neighbour is
// forbidden while it sits in the tabu list (a recency memory of length `tabu_tenure`),
// unless it beats the incumbent best (aspiration). The overall best state and value ever
// seen are returned. Fully deterministic; terminates after at most `max_iters` iterations
// (or earlier if no admissible move exists). domain_error if tabu_tenure or max_iters < 0.
[[nodiscard]] auto tabu_search(TabuState initial, const NeighborFn& neighbors,
                               const ObjectiveFn& objective, std::int64_t tabu_tenure,
                               std::int64_t max_iters)
    -> Result<std::pair<TabuState, std::int64_t>>;


// ---------------------------------------------------------------------------
// A* variants and the best-first family.
//
// Each states its OPTIMALITY plainly, because that is the property a caller reasons with and
// the one most easily assumed: `ida_star` is optimal, `weighted_a_star` is optimal to within
// its stated factor, and the last two are neither optimal nor (for beam) even complete.
// ---------------------------------------------------------------------------

// Iterative-deepening A*: depth-first passes bounded by a rising f = g + h threshold. OPTIMAL
// for an admissible heuristic — the same cost `a_star` returns — but in memory linear in the
// DEPTH rather than in the number of expanded nodes, which is the whole reason to use it.
// Exhausting `max_iterations` threshold-raising passes is not_converged, never a best-so-far.
[[nodiscard]] auto ida_star(std::int64_t start, GoalFn goal, SuccessorFn successors,
                            CostFn cost, HeuristicFn heuristic, std::int64_t max_iterations)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>>;

// Weighted A*: orders by f = g + w*h, with w given as the exact rational
// `weight_numerator / weight_denominator` so no floating point enters the ordering.
// BOUNDED SUBOPTIMAL — the returned path costs at most w times the optimum. w = 1 behaves
// exactly like `a_star`. A denominator of 0, or a ratio below 1, is a domain_error.
[[nodiscard]] auto weighted_a_star(std::int64_t start, const GoalFn& goal,
                                   const SuccessorFn& successors, const CostFn& cost,
                                   HeuristicFn heuristic, std::int64_t weight_numerator,
                                   std::int64_t weight_denominator)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>>;

// Greedy best-first: expands the smallest h and ignores g entirely. NOT OPTIMAL — it finds a
// path quickly and makes no claim about its cost. Exhausting `max_expansions` is not_converged.
[[nodiscard]] auto greedy_best_first(std::int64_t start, const GoalFn& goal,
                                     const SuccessorFn& successors, const HeuristicFn& heuristic,
                                     std::int64_t max_expansions)
    -> Result<std::vector<std::int64_t>>;

// Beam search: a level sweep keeping only the `beam_width` best nodes per level. NOT OPTIMAL
// and INCOMPLETE — it can miss a reachable goal entirely, which is a stronger caveat than
// suboptimality and the reason to reach for it only when the alternative is not finishing.
// A width below 1 is a domain_error.
[[nodiscard]] auto beam_search(std::int64_t start, const GoalFn& goal,
                               const SuccessorFn& successors, const HeuristicFn& heuristic,
                               std::int64_t beam_width, std::int64_t max_levels)
    -> Result<std::vector<std::int64_t>>;

// Bidirectional Dijkstra: forward from `start`, backward from `goal_node`, meeting in the
// middle. Needs an explicit goal NODE and a PREDECESSOR function, because a backward search
// cannot be driven by a goal predicate alone — which is why this is a separate entry point
// rather than an option on `dijkstra`. Returns the same (path, cost) `dijkstra` does.
[[nodiscard]] auto bidirectional_dijkstra(std::int64_t start, std::int64_t goal_node,
                                          const SuccessorFn& successors, const SuccessorFn& predecessors,
                                          const CostFn& cost)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>>;

// ---------------------------------------------------------------------------
// Shared-memory parallel search.
//
// Every one of these returns EXACTLY what its serial counterpart returns — the same path and
// the same cost, on any thread count. The parallel part is a pure map (expand these nodes,
// score these states) and every DECISION stays in deterministic serial code consuming the
// map's index-ordered output. A search whose answer depended on scheduling could not be
// tested against anything, which would cost more than the speed is worth.
//
// The callbacks are invoked CONCURRENTLY and must therefore be pure: a heuristic that
// memoises into a shared cache would race.
// ---------------------------------------------------------------------------

// A* with each expansion wave evaluated concurrently. Identical results to `a_star`.
[[nodiscard]] auto parallel_a_star(std::int64_t start, const GoalFn& goal, SuccessorFn successors,
                                   CostFn cost, HeuristicFn heuristic)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>>;

// Dijkstra with the same wave structure. Identical results to `dijkstra`.
[[nodiscard]] auto parallel_dijkstra(std::int64_t start, const GoalFn& goal, SuccessorFn successors,
                                     CostFn cost)
    -> Result<std::pair<std::vector<std::int64_t>, std::int64_t>>;

// Multi-start tabu search: independent runs from each start, concurrently, best result wins
// (lowest objective, ties by the lexicographically smallest state). Independence is what makes
// this the honest way to parallelise a metaheuristic — a shared incumbent would explore
// differently on every run and could not be compared with anything. Empty starts is a
// domain_error; a single start equals `tabu_search` from it.
[[nodiscard]] auto parallel_multistart_tabu(std::vector<TabuState> starts, NeighborFn neighbors,
                                            ObjectiveFn objective, std::int64_t tabu_tenure,
                                            std::int64_t max_iters)
    -> Result<std::pair<TabuState, std::int64_t>>;

// Scores every neighbour of `state` concurrently, returned in neighbour order — the building
// block for a caller's own parallel local search, without re-deriving the determinism argument.
[[nodiscard]] auto parallel_neighbourhood_scan(const TabuState& state, const NeighborFn& neighbors,
                                               ObjectiveFn objective)
    -> Result<std::vector<std::pair<TabuState, std::int64_t>>>;
// ---------------------------------------------------------------------------
// Dynamic programming (exact integers; every accumulation overflow-guarded).
// Each problem is offered in a tabulated (bottom-up) and a memoised (top-down) form that
// return the identical value; `edit_distance` additionally has a parallel anti-diagonal
// form. Tabulated tables are the dense, rectangular, GPU-offloadable shape referenced in
// the module header.
// ---------------------------------------------------------------------------

// Levenshtein edit distance (insert/delete/substitute, unit cost) between `a` and `b`,
// bottom-up with a rolling two-row table. e.g. edit_distance("kitten","sitting") == 3.
[[nodiscard]] auto edit_distance(std::string_view a, std::string_view b) -> Result<std::int64_t>;

// Recursive memoised form of `edit_distance`; equal to the tabulated value.
[[nodiscard]] auto edit_distance_memo(std::string_view a, std::string_view b)
    -> Result<std::int64_t>;

// Anti-diagonal parallel form of `edit_distance`: the (n+1)x(m+1) table is filled one
// anti-diagonal at a time, and the independent interior cells of each diagonal are
// computed with `parallel::transform_index` (a device kernel would map one launch per
// diagonal). Equals `edit_distance` exactly for every input.
[[nodiscard]] auto edit_distance_parallel(std::string_view a, std::string_view b)
    -> Result<std::int64_t>;

// Length of the longest common subsequence of integer sequences `a` and `b` (bottom-up,
// rolling two-row table).
[[nodiscard]] auto longest_common_subsequence(std::span<const std::int64_t> a,
                                              std::span<const std::int64_t> b)
    -> Result<std::int64_t>;

// Recursive memoised form of `longest_common_subsequence`; equal to the tabulated length.
[[nodiscard]] auto longest_common_subsequence_memo(std::span<const std::int64_t> a,
                                                   std::span<const std::int64_t> b)
    -> Result<std::int64_t>;

// Maximum total value of a subset of items whose weights fit within `capacity`, each item
// used at most once (0/1 knapsack), computed with the standard 1-D capacity table.
// domain_error if the weight/value counts differ, capacity is negative, or a weight is
// negative; overflow if a value sum exceeds std::int64_t.
[[nodiscard]] auto knapsack_01(std::span<const std::int64_t> weights,
                               std::span<const std::int64_t> values, std::int64_t capacity)
    -> Result<std::int64_t>;

}  // namespace nimblecas
