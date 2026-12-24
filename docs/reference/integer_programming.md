# nimblecas.integer_programming

Integer programming, knapsacks, bins and coins, in `nimblecas::integer_programming`.
Answers are exact. A search that runs out of steps reports it in its result, not as an error.

### Linear programs with integers

| Name | Purpose |
| :--- | :--- |
| `maximize_integer` | Branch and cut for the largest solution, with integers where required. |
| `maximize_relaxation` | The same program with every unknown continuous. |

### Knapsacks

| Name | Purpose |
| :--- | :--- |
| `bounded_knapsack` | The best load with at most `copies[i]` of item `i`. |
| `unbounded_knapsack` | The best load with any number of each item. |
| `knapsack_by_halves` | The best load with each item at most once, for few, large items. |
| `subset_with_sum` | Places of numbers, of any sign, that sum to the target, or `nullopt`. |

### Bins and coins

| Name | Purpose |
| :--- | :--- |
| `pack_bins` | As few bins as possible: best fit, then a search. |
| `fewest_bins_bound` | A lower bound on the number of bins. |
| `fewest_coins` | The fewest coins that give the amount, or `nullopt`. |
| `largest_unpayable` | The largest amount the coins cannot give; `-1` if they give all. This is `frobenius_number` of [`diophantine`](diophantine.md). |

`IntegerProgram` maximizes `objective * x` with `rows * x <= bounds` and `x >= 0`.

| Type | Field | Meaning |
| :--- | :--- | :--- |
| `IntegerProgram` | `rows` | One row per constraint, one entry per unknown. |
| | `bounds` | The right side of each row. |
| | `objective` | The coefficients to maximize. |
| | `continuous` | `true` where an unknown need not be an integer. Empty: all integers. |
| `SearchLimits` | `steps` | Nodes and exchanges together. Default 100000. |
| | `rounds_first` | Cut rounds before the first branching. Default 4. |
| | `rounds_later` | Cut rounds in each later node. Default 1. |
| `IntegerSolution` | `outcome` | An `Outcome`. Default `stopped`. |
| | `x` | The unknowns. Empty if no solution was found. |
| | `value` | The objective at `x`. 0 if `x` is empty. |
| | `nodes` | Programs without the integer condition that were looked at. |
| | `cuts` | Cuts added. |
| | `steps` | Steps used. |
| `Outcome` | `optimal` | `x` and `value` are the best solution. |
| | `infeasible` | No solution satisfies the rows. |
| | `unbounded` | The value has no limit. `x` is one solution. |
| | `stopped` | The steps ran out. `x` is the best found, or empty. |
| `Load` | `copies` | How often each item is taken. |
| | `value` | The sum of the values taken. |
| `Packing` | `bins` | Items of each bin, ascending; bins ordered by first item. |
| | `is_optimal` | `false` if the steps ran out. |

## Signatures

The declarations from `src/integer_programming/integer_programming.cppm`, in the namespace `nimblecas::integer_programming`. The types are in the tables above.

```cpp declaration
auto maximize_integer(const IntegerProgram& program, SearchLimits limits = {}) -> Result<IntegerSolution>;
auto maximize_relaxation(const IntegerProgram& program, SearchLimits limits = {}) -> Result<IntegerSolution>;
auto bounded_knapsack(std::span<const std::int64_t> weights, std::span<const std::int64_t> values, std::span<const std::uint64_t> copies, std::int64_t capacity) -> Result<Load>;
auto unbounded_knapsack(std::span<const std::int64_t> weights, std::span<const std::int64_t> values, std::int64_t capacity) -> Result<Load>;
auto knapsack_by_halves(std::span<const std::int64_t> weights, std::span<const std::int64_t> values, std::int64_t capacity) -> Result<Load>;
auto subset_with_sum(std::span<const std::int64_t> numbers, std::int64_t target) -> Result<std::optional<std::vector<std::size_t>>>;
auto pack_bins(std::span<const std::int64_t> sizes, std::int64_t capacity, std::uint64_t steps = 1000000) -> Result<Packing>;
auto fewest_bins_bound(std::span<const std::int64_t> sizes, std::int64_t capacity) -> Result<std::size_t>;
auto fewest_coins(std::span<const std::int64_t> coins, std::int64_t amount) -> Result<std::optional<std::vector<std::uint64_t>>>;
auto largest_unpayable(std::span<const std::int64_t> coins) -> Result<std::int64_t>;
```

## Limits

- Results are exact: simplex uses rational numbers of any length.
- Running out of steps is not an error: outcome `stopped`, or `is_optimal == false`.
- Programs take at most 200 rows and 200 unknowns; `steps` at most 2^32, rounds at most 100.
- Knapsack tables take steps and memory in proportion to items times capacity.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `maximize_*`: row or bound count differs, or a row or `continuous` is wrong. |
| `overflow` | `maximize_*`: over 200 rows or unknowns, steps over 2^32, or rounds over 100. |
| `domain_error` | `bounded_knapsack`, `knapsack_by_halves`: lengths differ, or a negative number. |
| `domain_error` | `unbounded_knapsack`: lengths differ, a negative number, or a weight of 0. |
| `overflow` | `bounded_knapsack`, `unbounded_knapsack`: items * (capacity + 1) > 2^26. |
| `overflow` | `bounded_knapsack`, `unbounded_knapsack`: total value > 2^63 - 1. |
| `overflow` | `knapsack_by_halves`: above 40 items, or weights or values total > 2^63 - 1. |
| `overflow` | `subset_with_sum`: above 40 numbers, a least `int64`, or absolute sum > 2^63 - 1. |
| `domain_error` | `pack_bins`, `fewest_bins_bound`: a size below 1 or above the capacity. |
| `overflow` | `pack_bins`, `fewest_bins_bound`: above 1000 sizes, or capacity above 2^50. |
| `domain_error` | `fewest_coins`: a coin below 1, or a negative amount. |
| `overflow` | `fewest_coins`: coins * (amount + 1) > 2^26. |
| `domain_error` | `largest_unpayable`: a coin below 1, or the gcd of the coins is not 1. |
| `overflow` | `largest_unpayable`: over 1000 coins, a coin over 2^40, or least coin over 2^20. |

## Example

These two lines from `branch and cut` in `tests/integer_programming_tests.cpp` give the integer answer x = 4, y = 0 with value 20; the relaxation is x = 3, y = 3/2 with value 21.

```cpp
import nimblecas.bigint;
import nimblecas.bigrational;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto solve(IntegerProgram p) -> IntegerSolution { return maximize_integer(p).value_or(IntegerSolution{}); }

                  const IntegerProgram p{.rows = {{6, 4}, {1, 2}}, .bounds = {24, 6}, .objective = {5, 4}, .continuous = {}};
                  t.expect(solve(p).outcome == Outcome::optimal && solve(p).x == std::vector{q(4), q(0)} && solve(p).value == q(20), "integers");
```

## See also

- [lp.md](lp.md)
- [search.md](search.md)
- [matroids.md](matroids.md)
- [discrete-coverage.md](discrete-coverage.md)
- [Documentation hub](../Index.md)
