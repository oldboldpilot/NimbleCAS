# `nimblecas.persistence` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/persistence/persistence.cppm`, `src/persistence/persistence.cpp`

Persistent homology over Z/p, distances between diagrams, discrete Morse theory and simplicial
maps. Filtration values, distances and coordinates are `BigRational`, so comparisons are exact.
Built on [`homology`](homology.md).

```cpp declaration
import nimblecas.persistence;
using namespace nimblecas::topology;
```

## Limits

- A filtration holds at most `kMaxFilteredSimplices` (20000) simplices; two diagrams together at
  most `kMaxDiagramPoints` (200).
- `cech_plane` is for points of the plane only.
- `wasserstein_power` returns W_q to the power q, which is rational; W_q itself usually is not.
- Simplicial approximation is provided for one kind of map: from a complex into a sphere,
  x -> g(x) / |g(x)| with g linear on each simplex. Approximation of general maps between two
  complexes is not implemented.

## API

| Name | Result |
| :--- | :--- |
| `Filtration::make(simplices)` | A filtration, refused when a face is missing or late; `simplices()`, `complex_at(value)`. |
| `vietoris_rips(distances, max_dimension, limit)` | The clique filtration of a distance matrix. |
| `squared_distances(points)` | Exact squared Euclidean distances. |
| `cech_plane(points, max_dimension, limit)` | The Cech filtration; values are squared radii. |
| `nerve(sets, max_dimension, appears)` | The nerve of a family of finite sets. |
| `persistent_homology(filtration, p)` | Pairs (birth, death) with a representative cycle. |
| `diagram(filtration, pairs, dimension)` | The barcode without intervals of length 0. |
| `bottleneck_distance(a, b)`, `wasserstein_power(a, b, q)` | Exact; no value for an infinite distance. |
| `morse_reduction(k)` | An acyclic matching, the critical simplices and the Morse complex over Z. |
| `chain_map(k, l, images, n)` | The matrix of a simplicial map in degree n. |
| `lefschetz_number(k, images)` | By the Hopf trace formula. |
| `simplicial_degree(k, l, images)` | Degree between closed oriented pseudomanifolds. |
| `sphere_approximation(k, points, n, max_subdivisions)` | A subdivision of k and a simplicial map to `sphere(n)`, by the star condition. |
| `sphere_map_degree(k, points, n, max_subdivisions)` | Its degree; the winding number for n = 1. |

## Types

| Name | Meaning |
| :--- | :--- |
| `FilteredSimplex` | A `simplex` and its filtration `value` (a `BigRational`). |
| `PlanePoint` | A point of the plane, `x` and `y` as `BigRational`. Input to `cech_plane`. |
| `Term` | One term of a chain: a `simplex` (its index in the filtration) and a `coefficient` (mod p). |
| `PersistencePair` | `dimension`, `birth` (the simplex that creates the class), `death` (the simplex that makes it a boundary; empty if the class never dies), and `representative` (a cycle of the class; its last simplex is `birth`). Returned by `persistent_homology`. |
| `DiagramPoint` | `birth`, and `death` (empty if the class never dies), both `BigRational`. A `Diagram` is a list of these. |
| `MorseReduction` | `matched` (the acyclic matching, as face and coface pairs), `critical` (the critical simplices in each dimension) and `complex` (the Morse complex on the critical simplices, over Z). Returned by `morse_reduction`. |
| `SphereApproximation` | `domain` (the complex k subdivided `subdivisions` times), `images` (a vertex map to `sphere(n)`) and `subdivisions`. Returned by `sphere_approximation`. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A bad filtration or distance matrix, a modulus that is not a prime, a point dying before birth, a map that is not simplicial, a map through the origin, no fundamental class. |
| `not_implemented` | Past the size limits; `n` or the dimension over 5 for the approximation. |
| `not_converged` | The star condition still fails after `max_subdivisions`. |

## Example

```cpp
import nimblecas.bigrational;
import nimblecas.bigint;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}

const auto d = squared_distances({{q(0), q(0)}, {q(1), q(0)}, {q(1), q(1)}, {q(0), q(1)}});
const auto f = vietoris_rips(*d, 3);
const auto pairs = persistent_homology(*f, 2);
diagram(*f, *pairs, 1);   // one loop: born at 1, dies at 2
```

`tests/persistence_tests.cpp` checks values derived by hand. `tests/fuzz/persistence_fuzz.cpp`
compares barcodes with the homology of every stage, Cech values with a search over all enclosing
circles, distances with every matching, the Morse complex with the original, the trace formula
with the trace on rational homology, and degrees with winding numbers and ray crossings.
