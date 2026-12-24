# nimblecas.designs

Block designs and their constructions, in `nimblecas::designs`. Blocks are ascending point lists.

### Properties

| Name | Purpose |
| :--- | :--- |
| `balance` | The number of blocks around each set of `t` points, if it is the same for all. |
| `block_size` | The size of all blocks, if they are the same. |
| `dual` | Blocks and points swapped. |
| `complement` | Each block replaced by the points it lacks. |
| `derived`, `residual` | Blocks around a point, without it; blocks that avoid it. |
| `symmetric_design_possible` | Whether `v`, `k`, `lambda` pass the known symmetric design tests. |

### Finite geometries

| Name | Purpose |
| :--- | :--- |
| `projective_geometry` | Flats of dimension `k` in projective `n`-space over `q` elements. |
| `affine_geometry` | Flats of dimension `k` in affine space. Parallel flats follow each other. |

### Difference sets

| Name | Purpose |
| :--- | :--- |
| `difference_count` | The number of ways each nonzero number is a difference, if it is the same. |
| `develop` | The translates modulo `v` of the base blocks. |
| `singer_difference_set` | A Singer difference set, for the hyperplanes of projective space. |
| `paley_difference_set` | The squares modulo a prime `p` with `p mod 4 = 3`. |
| `find_difference_set` | The first set with `k` elements and count `lambda`, or `nullopt`. |

### Systems of triples

| Name | Purpose |
| :--- | :--- |
| `steiner_triple_system` | Triples such that each pair of points is in exactly one. |

### Hadamard matrices

| Name | Purpose |
| :--- | :--- |
| `is_hadamard` | Whether a matrix is square, of 1 and -1, with orthogonal rows. |
| `hadamard_matrix` | A Hadamard matrix of order `n`, with first row and column all 1. |
| `hadamard_design` | The 2-design in a Hadamard matrix of order `n` at least 8. |

### Types

| Name | Purpose |
| :--- | :--- |
| `Design` | `points` and `blocks`. Compares with `==`. |
| `Block` | `std::vector<std::size_t>`: the points of one block. |
| `SignMatrix` | `std::vector<std::vector<std::int8_t>>` of 1 and -1. |

## Limits

- A design is valid when each block is strictly ascending and every point is below `points`.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `balance`: the design is not valid, or `t > points`. |
| `overflow` | `balance`: more than 2^22 sets of `t` points, overall or in the blocks. |
| `domain_error` | `dual`, `complement`: the design is not valid. |
| `domain_error` | `derived`, `residual`: the design is not valid, or `point` not below `points`. |
| `overflow` | `dual`: `points` above 2^20. `complement`: `points` times blocks above 2^26. |
| `domain_error` | `symmetric_design_possible`: not `v > k > lambda > 0`. |
| `overflow` | `symmetric_design_possible`: `v` above 2^31. |
| `not_converged` | `symmetric_design_possible`: `k - lambda` or `lambda` does not factor. |
| `domain_error` | `projective_geometry`, `affine_geometry`: `q` not a prime power, or `k > n`. |
| `overflow` | `projective_geometry`, `affine_geometry`: above 2^20 incidences, or `n` too large. |
| `domain_error` | `difference_count`, `develop`: `v` = 0, a repeat, or an element not below `v`. |
| `overflow` | `difference_count`: over 4096 elements. `develop`: above 2^20 incidences. |
| `domain_error` | `singer_difference_set`: `n` is 0, or `q` not a prime power. |
| `overflow` | `singer_difference_set`: `q^(n+1)` over 65536. |
| `overflow` | `paley_difference_set`: `p` above 2^20. |
| `domain_error` | `paley_difference_set`: `p` not a prime with `p mod 4 = 3`. |
| `domain_error` | `find_difference_set`: `k` is 0 or above `v`. |
| `overflow` | `find_difference_set`: `v` above 2^20, `k` above 4096, or `budget` runs out. |
| `domain_error` | `steiner_triple_system`: `v mod 6` is not 1 or 3. |
| `overflow` | `steiner_triple_system`: `v` above 1500. |
| `domain_error` | `hadamard_matrix`: `n` is 0, or above 2 and not a multiple of 4. |
| `overflow` | `hadamard_matrix`: `n` above 2048. |
| `not_implemented` | `hadamard_matrix`: no construction gives the order, for example 92. |
| `domain_error` | `hadamard_design`: under 8 rows, not Hadamard, or -1 in first row or column. |

## Example

From `tests/designs_tests.cpp`, in the `the plane of order 2` test:

```cpp
using Count = std::optional<std::uint64_t>;

const auto fano = projective_geometry(2, 2, 1).value();
t.expect(fano.points == 7 && fano.blocks.size() == 7 && block_size(fano) == 3U && balance(fano, 1).value() == Count{3} && balance(fano, 2).value() == Count{1} && balance(fano, 3).value() == Count{}, "2-(7, 3, 1)");
```

The plane of order 2 has 7 points and 7 lines of 3 points, and each pair of points is in exactly one line.

## See also

- [discrete-coverage.md](discrete-coverage.md)
- [coding_theory.md](coding_theory.md)
- [experiment.md](experiment.md)
- [classic_algorithms.md](classic_algorithms.md)
- [Documentation hub](../Index.md)
