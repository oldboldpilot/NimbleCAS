# Geometry and topology

**Author:** Olumuyiwa Oluwasanmi

The symbolic geometry modules return exact expressions. The topology modules compute exact
integer invariants of finite complexes, knots and surfaces. Each module's reference page states its
budgets.

## Which module

| Problem | Module | Function |
| :--- | :--- | :--- |
| Gröbner basis, ideal membership, elimination | `groebner` | `groebner_basis`, `ideal_member`, `eliminate` |
| Solutions of a polynomial system | `groebner` | `solve_system` |
| Singular points and genus of a plane curve | `algebraic_geometry` | `singular_points`, `genus_of_smooth_curve` |
| Intersection multiplicity of two plane curves | `algebraic_geometry` | `intersection_multiplicity` |
| Christoffel symbols, Ricci and Riemann tensors, scalar curvature of a metric | `tensor` | `christoffel`, `ricci_tensor`, `riemann_tensor`, `scalar_curvature` |
| Geodesic equations of a metric | `tensor` | `geodesic_coefficients` |
| Curves and surfaces: regularity, curvature | `diffgeom` | `curve_at`, `surface_at`, `geodesic_curvature` |
| Tensor fields of any rank, Lie derivative | `tensor_algebra` | `lie_derivative`, `covariant_derivative` |
| Betti numbers, homology, cohomology of a complex | `homology` | `betti_numbers`, `homology`, `cohomology` |
| Persistent homology and barcodes of a filtration | `persistence` | `persistent_homology`, `vietoris_rips` |
| Bottleneck and Wasserstein distance between diagrams | `persistence` | `bottleneck_distance`, `wasserstein_power` |
| Knot invariants from a diagram or a braid | `knots` | `jones_polynomial`, `alexander_polynomial`, `homfly_polynomial` |
| Classification of a closed surface | `surfaces` | `classify_surface` |
| Homotopy groups of spheres, Hopf invariant, Hurewicz map | `homotopy` | `sphere_homotopy_group`, `hopf_invariant`, `hurewicz` |

## Example

Homology of the torus. From `tests/homology_tests.cpp`, test `constructions`, which asserts the
groups Z, Z^2, Z for the torus (the test's comment cites Example 2.3).

```cpp
const auto c = torus().chain_complex().value();
auto b = betti_numbers(c).value();
// b is {1, 2, 1}: the Betti numbers over Q are the ranks of the free parts of the groups.
```

## Limits

- `homology`: elimination is dense. A matrix with a side above 3000, a complex with more than 200000
  faces, or a simplex with more than 16 vertices returns `not_implemented`. The pseudomanifold test
  `examine_pseudomanifold` does not examine links, so it does not prove that a complex is a manifold.
- `persistence`: filtration values and distances are exact rationals. Homology is over Z/p.
- `groebner`: every computation has a work budget. A spent budget returns `not_converged`, and a
  partial basis is never returned. `solve_system` lists only the solutions whose coordinates are all
  rational. The others are counted and described by their eliminants.
- `algebraic_geometry`: only points with rational coordinates are listed. Where other points exist,
  the count over the algebraic closure says so.
- `tensor`: the dimension is limited to 5, and larger ones return `not_implemented`. A singular
  metric returns `domain_error`.
- `diffgeom`: a curve or surface that is regular nowhere is refused with `domain_error`. At a single
  point, use `curve_at` or `surface_at`, which refuse a point that cannot be shown to be regular.
- `surfaces`: deciding whether a finitely presented group is trivial is undecidable. The functions
  take a budget and answer yes, no, or undecided. A spent budget is never read as an answer.
- `homotopy`: homotopy groups are not computable by a general method here. Each function covers a
  case that a theorem covers, and refuses the rest.
