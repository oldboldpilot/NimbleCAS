// NimbleCAS metaheuristics: randomized and local search for good solutions.
// @author Olumuyiwa Oluwasanmi
//
// None of these functions promises an optimum, or says how far its answer is from one. What they
// do promise: the answer is a point the problem allows, its cost is the one reported, and it is
// never worse than the start or than any point they evaluated. For a proven optimum use
// nimblecas.backtracking or nimblecas.maxsat.
//
// All minimize. Every run is deterministic for its seed, with the same bits on every platform
// (nimblecas.rng, nimblecas.portable_math) as far as the callables are. A cost of +infinity marks
// a point that is not allowed. Errors: domain_error for a missing callable, a parameter out of
// range, a start that is not allowed, or a cost that is NaN or -infinity. Callables must be pure
// apart from the generator they are handed, and must not throw.

export module nimblecas.metaheuristics;

import std;
import nimblecas.core;
import nimblecas.rng;

export namespace nimblecas {

// --- Points made of integers: permutations, selections, assignments --------------------
using CandidateState = std::vector<std::int64_t>;
using CandidateCost = std::function<double(const CandidateState&)>;
using CandidateMove = std::function<CandidateState(const CandidateState&, Rng&)>;
using CandidateNeighbours = std::function<std::vector<CandidateState>(const CandidateState&)>;

using CandidateCrossover =
    std::function<Result<CandidateState>(const CandidateState&, const CandidateState&, Rng&)>;

struct CandidateResult {
    CandidateState state;
    double cost{};
    std::uint64_t evaluations{};  // of the cost

    [[nodiscard]] auto operator==(const CandidateResult&) const -> bool = default;
};

struct AnnealingOptions {
    std::uint64_t steps{100'000};
    double hot{1.0};    // the temperature at the first step
    double cold{1e-3};  // and at the last; it falls geometrically
    std::uint64_t seed{1};
};

// Simulated annealing: a random neighbour is taken if it is no worse, otherwise with probability
// exp(-increase / temperature). domain_error unless 0 < cold <= hot.
[[nodiscard]] auto simulated_annealing(const CandidateCost& cost, const CandidateMove& neighbour,
                                       const CandidateState& start,
                                       const AnnealingOptions& options = {})
    -> Result<CandidateResult>;

// Steepest descent: to the best neighbour while that is an improvement. The result is a local
// optimum if fewer than max_steps steps were taken.
[[nodiscard]] auto local_descent(const CandidateCost& cost, const CandidateNeighbours& neighbours,
                                 const CandidateState& start, std::uint64_t max_steps = 10'000)
    -> Result<CandidateResult>;

// Iterated local search: descend, disturb the best local optimum, and descend again.
[[nodiscard]] auto iterated_local_search(const CandidateCost& cost,
                                         const CandidateNeighbours& neighbours,
                                         const CandidateMove& disturb, const CandidateState& start,
                                         std::uint64_t rounds = 100, std::uint64_t seed = 1)
    -> Result<CandidateResult>;

// Variable neighbourhood search: a random point of the k-th shaking neighbourhood of the best
// solution, then descent; k starts again at the first after an improvement.
[[nodiscard]] auto variable_neighbourhood_search(const CandidateCost& cost,
                                                 std::span<const CandidateMove> shakes,
                                                 const CandidateNeighbours& neighbours,
                                                 const CandidateState& start,
                                                 std::uint64_t rounds = 100, std::uint64_t seed = 1)
    -> Result<CandidateResult>;

// Greedy randomized adaptive search: build a solution at random, descend, keep the best.
// `construct` is where greed goes; it must always return an allowed state (domain_error).
[[nodiscard]] auto grasp(const CandidateCost& cost, const std::function<CandidateState(Rng&)>& construct,
                         const CandidateNeighbours& neighbours, std::uint64_t rounds = 100,
                         std::uint64_t seed = 1) -> Result<CandidateResult>;

struct GeneticOptions {
    std::size_t population{60};
    std::uint64_t generations{200};
    std::size_t tournament{3};      // parents are the best of so many random members
    std::size_t elite{2};           // the best members pass on unchanged
    double crossover_rate{0.9};
    double mutation_rate{0.2};      // for each child
    std::uint64_t seed{1};
};

// A genetic algorithm on any representation: the population is the start and mutations of it.
// domain_error unless elite < population and the other counts are positive.
[[nodiscard]] auto genetic_algorithm(
    const CandidateCost& cost,
    const CandidateCrossover& crossover, const CandidateMove& mutate, const CandidateState& start, const GeneticOptions& options = {})
    -> Result<CandidateResult>;

// Each position from one parent or the other. domain_error for parents of different length.
[[nodiscard]] auto uniform_crossover(const CandidateState& a, const CandidateState& b, Rng& rng)
    -> Result<CandidateState>;
// For permutations: a random stretch of `a`, the rest in the order of `b`. domain_error unless
// both hold the same values, all different.
[[nodiscard]] auto order_crossover(const CandidateState& a, const CandidateState& b, Rng& rng)
    -> Result<CandidateState>;

// --- Points in a box of real space ----------------------------------------------------------
using RealCost = std::function<double(std::span<const double>)>;

struct RealInterval {
    double low{};
    double high{};

    [[nodiscard]] auto operator==(const RealInterval&) const -> bool = default;
};

struct RealResult {
    std::vector<double> point;  // inside the box
    double cost{};
    std::uint64_t evaluations{};

    [[nodiscard]] auto operator==(const RealResult&) const -> bool = default;
};

// The three functions below start from `start` together with random points of the box.
// domain_error for an empty or unbounded box, or a start outside it.

struct EvolutionOptions {
    std::size_t population{40};  // at least 4
    std::uint64_t generations{500};
    double weight{0.7};     // of the difference of two members, in (0, 2]
    double crossover{0.9};  // probability that a coordinate comes from the mutant
    std::uint64_t seed{1};
};
// Storn and Price's differential evolution, variant rand/1/bin.
[[nodiscard]] auto differential_evolution(const RealCost& cost, std::span<const RealInterval> box,
                                          std::span<const double> start,
                                          const EvolutionOptions& options = {}) -> Result<RealResult>;

struct SwarmOptions {
    std::size_t particles{40};
    std::uint64_t rounds{500};
    double inertia{0.7298};  // Clerc and Kennedy's constriction values
    double own{1.49618};     // pull towards the particle's best point
    double social{1.49618};  // and towards the best point of all
    std::uint64_t seed{1};
};
[[nodiscard]] auto particle_swarm(const RealCost& cost, std::span<const RealInterval> box,
                                  std::span<const double> start, const SwarmOptions& options = {})
    -> Result<RealResult>;

struct CovarianceOptions {
    double step{0.3};           // the first standard deviation, as a fraction of each side
    std::size_t population{0};  // 0: 4 + 3 ln n, as Hansen recommends
    std::uint64_t generations{500};
    std::uint64_t seed{1};
};
// Covariance matrix adaptation evolution strategy (Hansen), sampling through the Cholesky
// factor. Points outside the box are moved to its boundary and ranked behind by their distance
// from it. It stops early when the steps become too small to matter. not_implemented above 200
// dimensions.
[[nodiscard]] auto cma_es(const RealCost& cost, std::span<const RealInterval> box,
                          std::span<const double> start, const CovarianceOptions& options = {})
    -> Result<RealResult>;

// --- Closed tours -----------------------------------------------------------------------------
// cost[i][j] is the price of going from i to j; it need not be symmetric. A tour lists every city
// once. domain_error for a table that is not square, no cities, or a start that is not a tour;
// overflow if the number of cities times twice the largest magnitude does not fit int64.
struct TourEstimate {
    std::vector<std::size_t> tour;
    std::int64_t cost{};
    bool local_optimum{};  // no move of the kind tried improves it

    [[nodiscard]] auto operator==(const TourEstimate&) const -> bool = default;
};

// From the given city always on to the nearest one left.
[[nodiscard]] auto nearest_neighbour(std::span<const std::vector<std::int64_t>> cost,
                                     std::size_t from = 0) -> Result<TourEstimate>;
// Reverses stretches of the tour, those that contain its first city too, while that helps.
[[nodiscard]] auto two_opt(std::span<const std::vector<std::int64_t>> cost,
                           std::span<const std::size_t> start, std::uint64_t max_moves = 100'000)
    -> Result<TourEstimate>;
// Moves stretches of up to three cities, either way round, while that helps.
[[nodiscard]] auto or_opt(std::span<const std::vector<std::int64_t>> cost,
                          std::span<const std::size_t> start, std::uint64_t max_moves = 100'000)
    -> Result<TourEstimate>;

struct AntOptions {
    std::size_t ants{20};
    std::uint64_t rounds{100};
    double trail_power{1.0};
    double nearness_power{3.0};  // of 1 / (1 + cost above the cheapest)
    double evaporation{0.1};     // in (0, 1]
    std::uint64_t seed{1};
};
// Ant colony optimization with the trail limits of Stuetzle and Hoos. The start is the nearest
// neighbour tour from city 0. local_optimum is false: nothing is claimed.
[[nodiscard]] auto ant_colony_tour(std::span<const std::vector<std::int64_t>> cost,
                                   const AntOptions& options = {}) -> Result<TourEstimate>;

}  // namespace nimblecas
