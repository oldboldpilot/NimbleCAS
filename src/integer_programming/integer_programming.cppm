// NimbleCAS integer programming: branch and cut in exact arithmetic, knapsacks, bins, coins.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.integer_programming;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;

export namespace nimblecas::integer_programming {

// ---- Linear programs with integers -------------------------------------------------------------

// Maximize objective * x where rows * x <= bounds and x >= 0. A rational program becomes one of these by
// multiplying each row with a common denominator; for >= turn the signs, for = give both rows.
struct IntegerProgram {
    std::vector<std::vector<std::int64_t>> rows;
    std::vector<std::int64_t> bounds;
    std::vector<std::int64_t> objective;
    std::vector<bool> continuous;  // true: this unknown need not be an integer. Empty: all must be integers
};
enum class Outcome : std::uint8_t {
    optimal,
    infeasible,  // nothing satisfies the rows
    unbounded,   // solutions of any value; x is one solution
    stopped      // the steps were used up; x is the best solution found, or empty
};
struct IntegerSolution {
    Outcome outcome = Outcome::stopped;
    std::vector<BigRational> x;
    BigRational value;        // of x; 0 if x is empty
    std::uint64_t nodes = 0;  // programs without the integer condition that were looked at
    std::uint64_t cuts = 0;
    std::uint64_t steps = 0;
    [[nodiscard]] auto operator==(const IntegerSolution&) const -> bool = default;
};
struct SearchLimits {
    std::uint64_t steps = 100000;    // nodes and exchanges of the simplex method together
    std::uint32_t rounds_first = 4;  // of cuts, before the first branching
    std::uint32_t rounds_later = 1;  // and in every later node
};
// Branch and cut: the program without the integer condition by the simplex method with rational numbers
// of any length, Gomory's cuts for mixed programs, then two halves for an unknown that is not an
// integer. The answer is exact. domain_error for lists that do not fit together; overflow above 200 rows
// or unknowns, 2^32 steps or 100 rounds.
[[nodiscard]] auto maximize_integer(const IntegerProgram& program, SearchLimits limits = {}) -> Result<IntegerSolution>;
// The same program with all unknowns continuous.
[[nodiscard]] auto maximize_relaxation(const IntegerProgram& program, SearchLimits limits = {}) -> Result<IntegerSolution>;

// ---- Knapsacks ---------------------------------------------------------------------------------

// How often each item is taken, and the sum of the values. See search for a table for 0 or 1 of each.
struct Load {
    std::vector<std::uint64_t> copies;
    std::int64_t value = 0;
    [[nodiscard]] auto operator==(const Load&) const -> bool = default;
};
// At most copies[i] of item i, or any number of each. Both take steps and memory in proportion to
// items times capacity. domain_error for different lengths, a negative number or, without a limit for
// the copies, a weight of 0; overflow if items * (capacity + 1) is above 2^26, or for values that add
// up to more than 2^63 - 1.
[[nodiscard]] auto bounded_knapsack(std::span<const std::int64_t> weights, std::span<const std::int64_t> values, std::span<const std::uint64_t> copies, std::int64_t capacity) -> Result<Load>;
[[nodiscard]] auto unbounded_knapsack(std::span<const std::int64_t> weights, std::span<const std::int64_t> values, std::int64_t capacity) -> Result<Load>;
// Each item at most once, for large numbers and few items: all choices of one half against those of
// the other (Horowitz and Sahni). domain_error for different lengths or a negative number; overflow
// above 40 items, or if the weights or the values add up to more than 2^63 - 1.
[[nodiscard]] auto knapsack_by_halves(std::span<const std::int64_t> weights, std::span<const std::int64_t> values, std::int64_t capacity) -> Result<Load>;
// The places of some of the numbers, of any sign, whose sum is the target; nullopt if there are none.
// overflow above 40 numbers, or if the absolute values add up to more than 2^63 - 1.
[[nodiscard]] auto subset_with_sum(std::span<const std::int64_t> numbers, std::int64_t target) -> Result<std::optional<std::vector<std::size_t>>>;

// ---- Bins --------------------------------------------------------------------------------------

struct Packing {
    std::vector<std::vector<std::size_t>> bins;  // the items in each; items ascend, bins by their first item
    bool is_optimal = false;                     // false if the steps were used up
    [[nodiscard]] auto operator==(const Packing&) const -> bool = default;
};
// As few bins as possible: best fit, large items first, then a search. domain_error for a size that is
// not from 1 to the capacity; overflow above 1000 items or a capacity above 2^50.
[[nodiscard]] auto pack_bins(std::span<const std::int64_t> sizes, std::int64_t capacity, std::uint64_t steps = 1000000) -> Result<Packing>;
// A bound from below for the number of bins, with the same errors (Martello and Toth): for each size
// k, the items that cannot share a bin, and what the smaller ones from k on need beyond their room.
[[nodiscard]] auto fewest_bins_bound(std::span<const std::int64_t> sizes, std::int64_t capacity) -> Result<std::size_t>;

// ---- Coins -------------------------------------------------------------------------------------

// How many of each coin, as few as possible together; nullopt if they cannot give the amount.
// domain_error for a coin below 1 or a negative amount; overflow if coins * (amount + 1) is above 2^26.
[[nodiscard]] auto fewest_coins(std::span<const std::int64_t> coins, std::int64_t amount) -> Result<std::optional<std::vector<std::uint64_t>>>;
// The largest amount that they cannot give; -1 if they give all. domain_error for a coin below 1 or
// if they have a common divisor (then there is no largest); overflow if the least is above 2^20, there
// are more than 1000, or one is above 2^40. This is frobenius_number of nimblecas.diophantine.
[[nodiscard]] auto largest_unpayable(std::span<const std::int64_t> coins) -> Result<std::int64_t>;

}  // namespace nimblecas::integer_programming
