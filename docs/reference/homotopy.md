# `nimblecas.homotopy` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/homotopy/homotopy.cppm`, `src/homotopy/homotopy.cpp`

The computable cases of homotopy theory: finite simplicial sets, Steenrod squares, the long exact
sequence of a pair, Hurewicz, rational homotopy of formal spaces and a table for spheres.

```cpp declaration
import nimblecas.homotopy;
using namespace nimblecas::topology;
```

## Limits

- There is no general computation of homotopy groups. `hurewicz` gives only the first nonzero
  one, and only for a complex proved simply connected within the budget.
- `sullivan_model` builds the model of the cohomology algebra with zero differential. Its ranks
  are those of the rational homotopy groups **only for a formal space** (spheres, projective
  spaces, their products and wedges are formal). Massey products are not an input.
- `sphere_homotopy_group` is a table (Toda, 1962) for `i - n <= 7`, and all of `S^1`. Every entry was compared with the
  table in the Wikipedia article "Homotopy groups of spheres" (2026-12-22). It is not
  computed.
- Steenrod squares are over `Z/2` only; reduced powers at odd primes are not implemented.
- `pair_sequence` works over `Z/p`. The sequence over `Z`, with torsion, is not provided
  (relative homology over `Z` is in `nimblecas.homology`).
- `hopf_invariant` needs `H^n = H^2n = Z`; its sign is not fixed. A triangulated Hopf map
  `S^3 -> S^2` is not shipped: the tests use `CP^2`, which is its mapping cone.
- Simplicial sets have at most `kMaxCupDimension` (20) dimensions; models at most degree
  `kMaxModelDegree` (40) and `kMaxModelBasis` (600) monomials in a degree.

## API

| Name | Result |
| :--- | :--- |
| `SimplicialSet::make`, `from_complex`, `sphere`, `real_projective_space` | A simplicial set with the identities checked. |
| `face`, `degeneracy`, `chain_complex`, `count`, `top` | Its structure and normalized chains. |
| `coboundary`, `cup_i`, `steenrod_square`, `is_coboundary`, `cohomology_basis` | Cochains over `Z/2`. |
| `mapping_cone(from, to, images)`, `hopf_invariant(cone, n)` | Cones of simplicial maps. |
| `pair_sequence(x, a, p)`, `is_exact` | The maps of the long exact sequence as matrices. |
| `hurewicz(complex, budget)` | The first nonzero homotopy group, or no value if contractible. |
| `sullivan_model(presentation, up_to)` | Generators, differentials and ranks of the minimal model. |
| `sphere_homotopy_group(i, n)` | `pi_i(S^n)`. |

## Types

| Name | Meaning |
| :--- | :--- |
| `SimplexRef` | An n-simplex: the nondegenerate simplex `base` of dimension k, pulled back along the monotone surjection `collapse` (n + 1 values). `dimension()` is n. `degenerate()` says whether n exceeds k. `nondegenerate(dimension, index)` and `point(dimension, vertex)` build one; `point` is the degenerate simplex obtained by applying the degeneracy maps to a vertex. |
| `PairSequence` | For a pair (X, A) over Z/p: `dimensions[n]` (the dimensions of H_n(A), H_n(X), H_n(X, A)) and `maps[n]` (i, j, and the connecting map H_n(X, A) to H_{n-1}(A)). |
| `HurewiczGroup` | `degree` (the first n with pi_n nonzero) and `group` (pi_n = H_n). |
| `GradedTerm` | A `coefficient` (a `BigRational`) times the product of the generators in `factors`, in that order. `GradedPolynomial` is a list of these. |
| `CohomologyPresentation` | `degrees` of the generators of a graded-commutative Q-algebra, and its `relations`. |
| `ModelGenerator` | A generator of a minimal model: its `degree` and its `differential`, a `GradedPolynomial` in earlier generators. |
| `MinimalModel` | `generators` and `ranks` (`ranks[k]` is the number of generators of degree k). |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Failed identities, a bad cochain length or degree, a map that is not simplicial, not a subcomplex, `p` not prime, not simply connected, a generator of degree below 2 or an inhomogeneous relation. |
| `not_implemented` | Past the limits, outside the table, or simple connectivity undecided. |

## Example

```cpp
import nimblecas.homology;
import nimblecas.bigrational;

const auto rp = SimplicialSet::real_projective_space(6);
steenrod_square(*rp, Cochain{1}, 3, 2);                       // {1}: Sq^2 x^3 = x^5
hopf_invariant(complex_projective_plane(), 2);                // 1 or -1
sphere_homotopy_group(7, 4)->to_string();                     // "Z + Z/12"
// S^2 = Q[x]/x^2: one generator of degree 2 and one of degree 3.
sullivan_model({{2}, {{{BigRational::from_int(1), {0, 0}}}}}, 6)->ranks;  // {0,0,1,1,0,0,0}
```

`tests/homotopy_tests.cpp` takes its values from Hatcher, *Algebraic Topology*, Toda,
*Composition Methods in Homotopy Groups of Spheres*, and Félix, Halperin and Thomas, *Rational
Homotopy Theory*. `tests/fuzz/homotopy_fuzz.cpp` checks the simplicial identities, the
coboundary formula of the cup-i products, `cup_0` against the integral cup product, the Cartan
formula and Adem relations, exactness, additivity of models under products, the ranks of the
table against the models of spheres, and the splittings of `pi_i` of `S^2`, `S^4` and `S^8`.
