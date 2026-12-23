// Weighted partial maximum satisfiability.
// @author Olumuyiwa Oluwasanmi
//
// An instance has hard clauses, which must hold, and soft clauses with positive weights. The
// cost of an assignment is the total weight of the soft clauses that it violates. The problem is
// to satisfy every hard clause at the least cost. Plain MaxSAT is the case with no hard clauses
// and all weights 1.
//
// Three complete solvers work by different methods, so that they can check one another. The
// problem is NP-hard: each has a budget, and says `feasible` or `unknown` when it runs out.

export module nimblecas.maxsat;

import std;
import nimblecas.core;
import nimblecas.sat;

export namespace nimblecas {

// Literals are those of nimblecas.sat: +v and -v for variable v in 1..num_vars.
struct SoftClause {
    std::vector<std::int64_t> literals;  // empty: always violated
    std::int64_t weight;                 // positive
};

struct MaxSatInstance {
    std::size_t num_vars;
    std::vector<std::vector<std::int64_t>> hard;
    std::vector<SoftClause> soft;
};

enum class MaxSatVerdict : std::uint8_t {
    optimal,     // `model` has the least cost possible, and lower_bound == cost
    infeasible,  // the hard clauses cannot all hold
    feasible,    // budget spent: `model` satisfies the hard clauses, the optimum may be lower
    unknown,     // budget spent, and no model found
};

struct MaxSatResult {
    MaxSatVerdict verdict;
    std::vector<bool> model;   // model[v - 1] is variable v; empty for infeasible and unknown
    std::int64_t cost;         // the cost of `model`; 0 when there is none
    std::int64_t lower_bound;  // no assignment that satisfies the hard clauses costs less
};

// Every function below returns domain_error for num_vars == 0, a literal that is 0 or out of
// range, or a weight that is not positive, and overflow when the weights do not add up in int64.

// The cost of `model`. domain_error too when its size is not num_vars or it violates a hard clause.
[[nodiscard]] auto maxsat_cost(const MaxSatInstance& instance, const std::vector<bool>& model)
    -> Result<std::int64_t>;

// Core-guided search from below (the OLL algorithm): assumes that every soft clause holds, and
// each unsatisfiable core raises the lower bound and relaxes the clauses in it. Best when the
// optimum is small. The budget is the total number of conflicts.
[[nodiscard]] auto maxsat_core_guided(const MaxSatInstance& instance, std::uint64_t max_conflicts)
    -> Result<MaxSatResult>;

// Linear search from above: finds a model, then asks for a cheaper one until there is none. The
// cost is a binary adder circuit. Gives useful models early. The budget is as above.
[[nodiscard]] auto maxsat_linear_search(const MaxSatInstance& instance, std::uint64_t max_conflicts)
    -> Result<MaxSatResult>;

// Depth-first branch and bound on the assignments, with no SAT solver. For small instances, and
// as an independent check. The budget is the number of nodes.
[[nodiscard]] auto maxsat_branch_and_bound(const MaxSatInstance& instance, std::uint64_t max_nodes)
    -> Result<MaxSatResult>;

// Stochastic local search. Cannot prove anything: the verdict is `feasible` or `unknown`, unless
// the model found costs no more than the empty soft clauses, which is `optimal`. The result is a
// function of the instance, max_flips and seed.
[[nodiscard]] auto maxsat_local_search(const MaxSatInstance& instance, std::uint64_t max_flips,
                                       std::uint64_t seed) -> Result<MaxSatResult>;

// Reads the DIMACS WCNF format, both the current one (`h` marks a hard clause) and the older one
// with a `p wcnf variables clauses [top]` line. syntax_error for anything else.
[[nodiscard]] auto parse_wcnf(std::string_view text) -> Result<MaxSatInstance>;

// Writes the older format, which keeps the number of variables. The top weight is one more than
// the sum of the soft weights; overflow when that does not fit.
[[nodiscard]] auto to_wcnf(const MaxSatInstance& instance) -> Result<std::string>;

}  // namespace nimblecas
