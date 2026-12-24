# nimblecas.extremal_combinatorics

Extremal combinatorics: how large a graph or family can be before a pattern must appear.
The functions are in `nimblecas::extremal_combinatorics`. A family is a list of sets, each a
list of different numbers in any order.

### Graphs

| Name | Purpose |
| :--- | :--- |
| `turan_graph` | The graph on n vertices with the most edges and no r + 1 all joined (Turan). |
| `turan_number` | The number of edges of that graph. |
| `ramsey_upper_bound` | An N such that each colouring of K_N has sizes[i] vertices in colour i. |

### Shadows

| Name | Purpose |
| :--- | :--- |
| `binomial_cascade` | The numbers a of the cascade m = C(a_k, k) + C(a_(k-1), k-1) + ... |
| `least_shadow` | The fewest (k - 1)-sets inside m k-sets (Kruskal and Katona). |
| `compressed_family` | The first m sets of k numbers, which have the least shadow. |
| `shadow` | All sets that come from a set of the family by leaving out one number. |

### Families

| Name | Purpose |
| :--- | :--- |
| `is_antichain` | Whether no set is inside another. |
| `lubell_sum` | The sum of `1 / C(n, \|A\|)` over the sets; at most 1 for an antichain. |
| `is_intersecting` | Whether each two sets have a common element. |
| `largest_intersecting` | The most k-sets below n that pairwise meet (Erdos, Ko and Rado). |
| `find_sunflower` | A sunflower with the given number of petals, or `nullopt` if none is found. |
| `sunflower_bound` | k! (petals - 1)^k, the bound of Erdos and Rado. |

### Types

| Name | Purpose |
| :--- | :--- |
| `Set` | `std::vector<std::size_t>`: the numbers of one set. |
| `Family` | `std::vector<Set>`. |
| `Sunflower` | `petals` (places in the family) and `kernel`. Compares with `==`. |

## Signatures

The declarations from `src/extremal_combinatorics/extremal_combinatorics.cppm`, in the namespace `nimblecas::extremal_combinatorics`. The types are in the tables above.

```cpp declaration
auto turan_graph(std::size_t n, std::size_t r) -> Result<Graph>;
auto turan_number(std::uint64_t n, std::uint64_t r) -> Result<BigInt>;
auto ramsey_upper_bound(std::span<const std::size_t> sizes) -> Result<BigInt>;
auto binomial_cascade(std::uint64_t m, std::uint64_t k) -> Result<std::vector<std::uint64_t>>;
auto least_shadow(std::uint64_t m, std::uint64_t k) -> Result<BigInt>;
auto compressed_family(std::uint64_t m, std::uint64_t k) -> Result<Family>;
auto shadow(const Family& family) -> Result<Family>;
auto is_antichain(const Family& family) -> Result<bool>;
auto lubell_sum(const Family& family, std::size_t n) -> Result<BigRational>;
auto is_intersecting(const Family& family) -> Result<bool>;
auto largest_intersecting(std::uint64_t n, std::uint64_t k) -> Result<BigInt>;
auto find_sunflower(const Family& family, std::size_t petals) -> Result<std::optional<Sunflower>>;
auto sunflower_bound(std::uint64_t k, std::uint64_t petals) -> Result<BigInt>;
```

## Limits

- A family has at most 20000 sets and 2^20 numbers in all.
- `is_antichain`, `is_intersecting` compare at most 5000 sets.
- `shadow` takes sets of at most 4096 numbers, with total work at most 2^26.
- `ramsey_upper_bound` takes sizes whose product is at most 2^18.
- `find_sunflower` surely finds one among more than `sunflower_bound(k, petals)` sets of k numbers.
  From fewer, it may return `nullopt` although a sunflower exists.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `turan_number`, `turan_graph`: `r` = 0. |
| `overflow` | `turan_graph`: more than 2^20 vertices or edges. |
| `domain_error` | `ramsey_upper_bound`: no sizes, or a size of 0. |
| `overflow` | `ramsey_upper_bound`: the product of the sizes above 2^18. |
| `domain_error` | `binomial_cascade`, `least_shadow`, `compressed_family`: `k` = 0. |
| `overflow` | `binomial_cascade`, `least_shadow`: `k` above 10000. |
| `overflow` | `compressed_family`: `m` above 20000, `k` above 2^20, or `m * k` above 2^20. |
| `domain_error` | Family functions: a set repeats a number, or two sets are equal. |
| `overflow` | Family functions: above 20000 sets or 2^20 numbers in all. |
| `overflow` | `shadow`: a set above 4096 numbers, or the total work above 2^26. |
| `overflow` | `is_antichain`, `is_intersecting`: more than 5000 sets. |
| `domain_error` | `lubell_sum`: a number is not below `n`. |
| `overflow` | `lubell_sum`, `largest_intersecting`: `n` above 10000. |
| `domain_error` | `largest_intersecting`: `k` = 0 or `k` > `n`. |
| `domain_error` | `find_sunflower`, `sunflower_bound`: `petals` < 2. |
| `overflow` | `sunflower_bound`: `k` above 1000. |

## Example

The first line below is from `graphs` and the second from `shadows` in `tests/extremal_combinatorics_tests.cpp`. They check that `ramsey_upper_bound({3, 4})` is 9 and that `least_shadow(28, 3)` is 20.

```cpp
import nimblecas.bigint;

using Sizes = std::vector<std::size_t>;

const auto r = [](Sizes s) { return ramsey_upper_bound(s).value_or(BigInt::from_i64(-987654321)); };

auto big(std::int64_t x) -> BigInt { return BigInt::from_i64(x); }
using Numbers = std::vector<std::uint64_t>;

                  t.expect(r({3, 3}) == big(6) && r({3, 4}) == big(9) && r({5, 3}) == big(14) && r({4, 4}) == big(18) && r({3, 3, 3}) == big(17) && r({2, 7}) == big(7) && r({1, 9}) == big(1) && r({5}) == big(5) && r({3, 2, 3}) == big(6), "Ramsey");
                  t.expect(binomial_cascade(28, 3) == Numbers{6, 4, 2} && least_shadow(28, 3) == big(20) && binomial_cascade(20, 3) == Numbers{6} && least_shadow(20, 3) == big(15) && binomial_cascade(0, 3)->empty(), "28 sets");
```

## See also

- [graph_realization.md](graph_realization.md)
- [graph.md](graph.md)
- [matroids.md](matroids.md)
- [posets.md](posets.md)
- [discrete-coverage.md](discrete-coverage.md)
- [Documentation hub](../Index.md)
