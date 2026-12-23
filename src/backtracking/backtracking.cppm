// NimbleCAS backtracking: exhaustive search with pruning, branch and bound, exact cover, and
// the classical problems they solve.
// @author Olumuyiwa Oluwasanmi
//
// A result says why its search stopped. Only `exhausted` makes "no solution" or "best" a fact; a
// spent budget is reported as budget_spent and never as an absence. Searches are deterministic
// and, except where a limit is stated, iterative.
//
// Errors: domain_error for malformed input, overflow when a sum does not fit int64,
// not_implemented beyond a stated size. Callables must be pure and must not throw.

export module nimblecas.backtracking;

import std;
import nimblecas.core;
import nimblecas.graph;

export namespace nimblecas {

enum class SearchStop : std::uint8_t {
    exhausted,      // everything was searched: the result is the whole truth
    limit_reached,  // as many solutions as were asked for; there may be more
    budget_spent    // the node budget ran out; there may be more, or better ones
};

struct SearchLimits {
    std::uint64_t solutions{std::numeric_limits<std::uint64_t>::max()};  // stop after so many
    std::uint64_t nodes{10'000'000};
    bool keep{true};  // false: count the solutions without storing them
};

template <class T>
struct Enumeration {
    std::vector<T> solutions;
    std::uint64_t count{};
    SearchStop stop{SearchStop::exhausted};
    std::uint64_t nodes{};

    [[nodiscard]] auto operator==(const Enumeration&) const -> bool = default;
};

// --- General backtracking -------------------------------------------------------
using PartialSolution = std::vector<std::int64_t>;  // the choices made so far

struct BacktrackProblem {
    // What may be appended to a partial solution, in the order to try.
    std::function<std::vector<std::int64_t>(const PartialSolution&)> choices;
    // Whether it is a solution as it stands. Its extensions are searched too.
    std::function<bool(const PartialSolution&)> accepts;
    // false only if neither it nor any extension is a solution. Optional.
    std::function<bool(const PartialSolution&)> promising{};
};

// Depth first, in lexicographic order of the choices. The first solution, all of them or their
// number, as the limits say. domain_error for a missing callable.
[[nodiscard]] auto backtrack(const BacktrackProblem& problem, const SearchLimits& limits = {})
    -> Result<Enumeration<PartialSolution>>;

struct DiscrepancyResult {
    std::optional<PartialSolution> solution;
    std::size_t discrepancies{};  // of the solution, or the last number tried
    // exhausted with no solution: there is none. limit_reached with no solution: none within the
    // allowed discrepancies.
    SearchStop stop{SearchStop::exhausted};
    std::uint64_t nodes{};

    [[nodiscard]] auto operator==(const DiscrepancyResult&) const -> bool = default;
};

// Limited discrepancy search: first the branch of first choices, then those that depart from the
// first choice once, twice, ... up to max_discrepancies. For choices ordered by a good heuristic.
[[nodiscard]] auto limited_discrepancy_search(const BacktrackProblem& problem,
                                              std::size_t max_discrepancies,
                                              std::uint64_t node_budget = 10'000'000)
    -> Result<DiscrepancyResult>;

// --- Branch and bound: least cost --------------------------------------------------
struct BranchProblem {
    std::function<std::vector<std::int64_t>(const PartialSolution&)> choices;
    std::function<bool(const PartialSolution&)> accepts;
    std::function<std::int64_t(const PartialSolution&)> cost;  // of an accepted solution
    // At most the cost of every solution that is it or extends it. A larger value loses
    // solutions, and the search cannot notice.
    std::function<std::int64_t(const PartialSolution&)> bound;
};

struct BranchLimits {
    std::uint64_t nodes{10'000'000};
    std::optional<std::int64_t> below{};  // only solutions of smaller cost are of interest
};

struct Optimum {
    std::optional<PartialSolution> solution;
    std::int64_t cost{};  // of the solution, if there is one
    // No solution (below the limit, if one was given) costs less than this. Equal to the cost
    // when the search was exhausted; nullopt when that found nothing.
    std::optional<std::int64_t> lower_bound;
    SearchStop stop{SearchStop::exhausted};
    std::uint64_t nodes{};

    [[nodiscard]] auto operator==(const Optimum&) const -> bool = default;
};

// Depth first: little memory, and a solution early.
[[nodiscard]] auto branch_and_bound_depth_first(const BranchProblem& problem,
                                                const BranchLimits& limits = {})
    -> Result<Optimum>;
// The partial solution of least bound first: the fewest nodes, all kept in memory.
[[nodiscard]] auto branch_and_bound_best_first(const BranchProblem& problem,
                                               const BranchLimits& limits = {})
    -> Result<Optimum>;

// --- Memoised search over states ------------------------------------------------------
using SearchState = std::vector<std::int64_t>;

struct StateStep {
    SearchState next;
    std::int64_t label{};
    std::int64_t cost{};
};

struct StateProblem {
    // The value of a final state; nullopt if the state is not final.
    std::function<std::optional<std::int64_t>(const SearchState&)> final_cost;
    std::function<std::vector<StateStep>(const SearchState&)> steps;
};

struct StatePlan {
    std::int64_t cost{};
    std::vector<std::int64_t> labels;  // of the steps from the start to a final state

    [[nodiscard]] auto operator==(const StatePlan&) const -> bool = default;
};

// The least total cost from a state to a final one, each state being solved once; nullopt if no
// final state can be reached. Costs may be negative. domain_error if the steps form a cycle;
// not_converged above `state_budget` states; overflow.
[[nodiscard]] auto memoised_search(const StateProblem& problem, const SearchState& start,
                                   std::size_t state_budget = 1'000'000)
    -> Result<std::optional<StatePlan>>;

// The number of ways to reach a final state, counted by the steps taken. The same errors.
[[nodiscard]] auto memoised_path_count(const StateProblem& problem, const SearchState& start,
                                       std::size_t state_budget = 1'000'000)
    -> Result<std::uint64_t>;

// --- Exact cover -------------------------------------------------------------------------
struct ExactCoverProblem {
    std::size_t primary{};    // items 0 .. primary - 1 are covered exactly once
    std::size_t secondary{};  // the items after them at most once
    std::vector<std::vector<std::size_t>> options;  // the items of each option, all different
};

// Knuth's dancing links, on indices, branching on the item with fewest options left. A solution
// lists options in ascending order. An option without a primary item is never chosen.
// domain_error for an item out of range or twice in one option; not_implemented above 2^26 items
// in all options together.
[[nodiscard]] auto exact_cover(const ExactCoverProblem& problem, const SearchLimits& limits = {})
    -> Result<Enumeration<std::vector<std::size_t>>>;

// n queens, none attacking another: the column of the queen in each row. not_implemented above
// 1000.
[[nodiscard]] auto n_queens(std::size_t n, const SearchLimits& limits = {})
    -> Result<Enumeration<std::vector<std::size_t>>>;

// Completions of a grid with boxes of box_rows x box_columns cells and as many symbols as a box
// has cells, 1 upwards; the cells are given row by row, 0 for an empty one. Ordinary sudoku has
// boxes of 3 x 3. Contradicting clues have no solution. domain_error for a wrong number of cells,
// a symbol out of range or an empty box; not_implemented above 36 symbols.
[[nodiscard]] auto sudoku(std::span<const std::int64_t> cells, std::size_t box_rows = 3,
                          std::size_t box_columns = 3, const SearchLimits& limits = {})
    -> Result<Enumeration<std::vector<std::int64_t>>>;

struct LatticeCell {
    std::int64_t row{};
    std::int64_t column{};

    [[nodiscard]] auto operator==(const LatticeCell&) const -> bool = default;
    [[nodiscard]] auto operator<=>(const LatticeCell&) const = default;
};

enum class PieceUse : std::uint8_t { exactly_once, at_most_once, any_number };

struct TilingPiece {
    std::vector<LatticeCell> cells;  // need not be connected
    PieceUse use{PieceUse::exactly_once};
    bool rotations{true};    // by quarter turns
    bool reflections{true};  // left to right, before any rotation
};

struct PiecePlacement {
    std::size_t piece{};
    std::vector<LatticeCell> cells;  // ascending

    [[nodiscard]] auto operator==(const PiecePlacement&) const -> bool = default;
};

// Every way to cover each cell of the region exactly once with the pieces. Symmetries of the
// region are not removed; pieces of equal shape count as different. domain_error for an empty
// piece, a repeated cell, or coordinates beyond 2^30; not_implemented above 2^26 covered cells
// over all placements.
[[nodiscard]] auto polyomino_tilings(std::span<const LatticeCell> region,
                                     std::span<const TilingPiece> pieces,
                                     const SearchLimits& limits = {})
    -> Result<Enumeration<std::vector<PiecePlacement>>>;

// --- Subsets --------------------------------------------------------------------------------
// The subsets of the positions, ascending, whose values add up to the target. Values may be
// negative or repeated. overflow if the positive or the negative values alone do not fit int64.
[[nodiscard]] auto subset_sum(std::span<const std::int64_t> values, std::int64_t target,
                              const SearchLimits& limits = {})
    -> Result<Enumeration<std::vector<std::size_t>>>;

// The cheapest choice of sets whose union is 0 .. universe - 1; the solution lists them in
// ascending order. No solution and `exhausted`: some element is in no set. domain_error for an
// element out of range, a negative cost, or costs.size() != sets.size(); overflow if the costs
// do not add up in int64.
[[nodiscard]] auto minimum_set_cover(std::size_t universe,
                                     std::span<const std::vector<std::size_t>> sets,
                                     std::span<const std::int64_t> costs,
                                     std::uint64_t node_budget = 10'000'000) -> Result<Optimum>;

// --- Paths through every vertex ----------------------------------------------------------------
struct HamiltonianResult {
    std::vector<Vertex> order;  // every vertex once; empty if none was found
    SearchStop stop{SearchStop::exhausted};  // exhausted and empty: there is none
    std::uint64_t nodes{};

    [[nodiscard]] auto operator==(const HamiltonianResult&) const -> bool = default;
};

// A path through every vertex along the edges, with either end fixed if asked. domain_error for a
// graph without vertices or an end that is not one; not_implemented above 4096 vertices.
[[nodiscard]] auto hamiltonian_path(const Graph& g, std::optional<Vertex> from = std::nullopt,
                                    std::optional<Vertex> to = std::nullopt,
                                    std::uint64_t node_budget = 10'000'000)
    -> Result<HamiltonianResult>;

// The same with an edge from the last vertex to the first, vertex 0. A single vertex counts as a
// cycle; two vertices need two edges.
[[nodiscard]] auto hamiltonian_cycle(const Graph& g, std::uint64_t node_budget = 10'000'000)
    -> Result<HamiltonianResult>;

// The certificate of a lower bound on every tour, checkable without a search. Give the undirected
// edge ij the length scale * min(cost[i][j], cost[j][i]) + potential[i] + potential[j]. A least
// spanning tree of the vertices but 0, and the two shortest edges at 0, weigh W; every tour costs
// at least (W - 2 * sum of the potentials) / scale, rounded up: `bound`.
struct TourCertificate {
    static constexpr std::int64_t scale = 1024;
    std::vector<std::int64_t> potential;
    std::int64_t bound{};

    [[nodiscard]] auto operator==(const TourCertificate&) const -> bool = default;
};

struct TourResult {
    std::vector<std::size_t> tour;  // starts at 0; the return to 0 is implied
    std::int64_t cost{};
    std::int64_t lower_bound{};  // equal to the cost when the search was exhausted
    SearchStop stop{SearchStop::exhausted};
    std::uint64_t nodes{};
    std::optional<TourCertificate> certificate{};  // from 3 cities on, for branch and bound

    [[nodiscard]] auto operator==(const TourResult&) const -> bool = default;
};

// The cheapest closed tour through every city; cost[i][j] is the price of going from i to j, of
// either sign and not necessarily symmetric; the diagonal is not read. Both functions give a
// domain_error for no cities or a table that is not square.
//
// Held and Karp's dynamic program, time 2^n n^2. not_implemented above 20 cities; overflow if n
// times the largest magnitude does not fit int64.
[[nodiscard]] auto travelling_salesman_held_karp(std::span<const std::vector<std::int64_t>> cost)
    -> Result<TourResult>;
// Branch and bound with spanning trees under potentials. When the budget is spent the tour is
// the best one found and lower_bound still holds. not_implemented above 200 cities or for a
// magnitude above 2^40.
[[nodiscard]] auto travelling_salesman_branch_and_bound(
    std::span<const std::vector<std::int64_t>> cost, std::uint64_t node_budget = 1'000'000)
    -> Result<TourResult>;

}  // namespace nimblecas
