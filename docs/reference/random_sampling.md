# nimblecas.random_sampling

Samples, shuffles and draws from a list of weights. Namespace `nimblecas::sampling`. Every
function takes its random numbers from an `Rng`, so equal seeds give equal results.

Source: Knuth, *The Art of Computer Programming*, volume 2, section 3.4.2, for selection sampling
and shuffling. The other methods are named for their authors: Floyd, Sattolo, Waterman, Efraimidis
and Spirakis, and Walker and Vose.

## API

| Name | Purpose |
| :--- | :--- |
| `kMostItems` | 2^27. Longer results give `overflow`. |
| `Indices` | `std::vector<std::size_t>`. |
| `uniform_below` | A number from 0 to bound - 1, each with the same chance. |
| `shuffle_in_place` | Puts a random-access range in an order where every one of the n! has the same chance (Fisher and Yates). |
| `random_permutation` | A permutation of 0, ..., n-1, any one. |
| `random_cycle` | A permutation that is one cycle (Sattolo), any of the (n-1)!. |
| `random_derangement` | A permutation with no fixed point, by refusal: about e shuffles. |
| `selection_sample` | k of 0, ..., n-1, ascending, each set with the same chance. Time O(n). |
| `floyd_sample` | k of 0, ..., n-1 by Floyd's method. Time O(k lg k), whatever n is. |
| `Reservoir<T>` | A sample of `capacity` of the elements offered so far (Waterman). |
| `WeightedReservoir<T>` | The same with weights (Efraimidis and Spirakis). |
| `AliasTable` | Draws from n weights in constant time (Walker, in Vose's form). |

`Reservoir` has `make`, `offer`, `sample` and `offered`. `WeightedReservoir` has `make`, `offer`
and `sample`. `AliasTable` has `make`, `draw`, `size` and `probability`.

## Signatures

Declarations as in `src/random_sampling/random_sampling.cppm`, without their comments. `R` is a sized random-access range.

```cpp
inline constexpr std::size_t kMostItems = std::size_t{1} << 27;
using Indices = std::vector<std::size_t>;
Result<std::uint64_t> uniform_below(Rng& rng, std::uint64_t bound);
void shuffle_in_place(R&& range, Rng& rng);
Result<Indices> random_permutation(Rng& rng, std::size_t n);
Result<Indices> random_cycle(Rng& rng, std::size_t n);
Result<Indices> random_derangement(Rng& rng, std::size_t n);
Result<Indices> selection_sample(Rng& rng, std::size_t n, std::size_t k);
Result<Indices> floyd_sample(Rng& rng, std::size_t n, std::size_t k);
Reservoir<T>::make(std::size_t capacity, Rng rng) -> Result<Reservoir<T>>;
void Reservoir<T>::offer(T item);
const std::vector<T>& Reservoir<T>::sample() const;
std::uint64_t Reservoir<T>::offered() const;
WeightedReservoir<T>::make(std::size_t capacity, Rng rng) -> Result<WeightedReservoir<T>>;
Result<void> WeightedReservoir<T>::offer(T item, double weight);
std::vector<T> WeightedReservoir<T>::sample() const;
Result<AliasTable> AliasTable::make(std::span<const double> weights);
std::size_t AliasTable::draw(Rng& rng) const;
std::size_t AliasTable::size() const;
double AliasTable::probability(std::size_t i) const;
```

## Limits

- Results are at most `kMostItems` long. `selection_sample` also refuses n above 2^32.
- "The same chance" is exact only for a generator whose 64-bit numbers are uniform.
- The order of a reservoir sample means nothing.
- `WeightedReservoir` never takes an element of weight 0.
- `AliasTable::probability(i)` is weight / sum, except for rounding. It is 0 for an i above the last index.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `uniform_below` with bound 0. `random_derangement` with n = 1. `selection_sample` or `floyd_sample` with k > n. `Reservoir::make` or `WeightedReservoir::make` with capacity 0. `WeightedReservoir::offer` with a weight that is infinite, NaN or negative. `AliasTable::make` with a weight that is negative, infinite or NaN, or with a sum that is zero or not finite. |
| `overflow` | `random_permutation`, `random_cycle` or `random_derangement` with n above `kMostItems`. `selection_sample` with n above 2^32. `selection_sample` or `floyd_sample` with k above `kMostItems`. `Reservoir::make` or `WeightedReservoir::make` with capacity above `kMostItems`. `AliasTable::make` with more than `kMostItems` weights. |

## Example

From `tests/random_sampling_tests.cpp`, in the `weights` test: the four weights 1, 0, 2, 5 are drawn 80000 times. (Indentation is removed.)

```cpp
const auto table = AliasTable::make(std::vector<double>{1, 0, 2, 5}).value();
Rng rng = Rng::seeded(3);
std::array<double, 4> drawn{};
for (int i = 0; i < 80000; ++i) {
    drawn.at(table.draw(rng)) += 1.0 / 80000;
}
```

The shares come out near 0.125, 0, 0.25 and 0.625, and the test accepts each one within 0.007.

## See also

- [`nimblecas.rng`](rng.md): the generators these functions read.
- [`nimblecas.distributions`](distributions.md)
- [`nimblecas.random_tests`](random_tests.md)
- [Documentation hub](../Index.md)
