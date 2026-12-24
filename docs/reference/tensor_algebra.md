# `nimblecas.tensor_algebra`

Tensor fields of any rank over symbolic components, with an upper or lower position for each index,
and the zero test that the predicates rest on. The metric, the Christoffel symbols and the Riemann
tensor are those of [`nimblecas.tensor`](tensor.md). Indices are 0-based and components are stored
with the last index fastest.

The zero tests (`Proof`, `prove_zero`, `prove_all_zero`, `tidy`, `enclose`, `substitute_symbols`) are in the interface
`nimblecas.tensor_algebra.zero`, which knows no tensors: import only that one where no tensor is needed.

## Limits

- At most 6 indices (`kMaxTensorRank`), 8 coordinates (`kMaxTensorDimension`) and 4096 components
  (`kMaxTensorComponents`). Anything that needs the inverse metric or the determinant is limited
  to 5 coordinates by `nimblecas.tensor`.
- Curvature is symbolic and costly. A diagonal four-dimensional metric such as Schwarzschild's
  takes seconds; a non-diagonal metric of dimension 3 or more can take much longer.
- A metric must be symmetric as written.

## Zero testing

Whether an expression is identically zero is undecidable in general. `Proof` has three values:

| Value | Meaning |
| :--- | :--- |
| `yes` | The rational normal form is 0: the expression vanishes wherever it is defined, on every branch of its roots. |
| `no` | It is certainly nonzero, with an error bound, at one of a fixed set of sample points. Parameters take sample values too. |
| `undecided` | Neither. |

The normal form uses sin² + cos² = 1, cosh² − sinh² = 1, sqrt(q)² = q, abs(q)² = q² and
exp(a + b) = exp(a) exp(b). It does not know angle sum or multiple angle formulas, logarithm rules,
or the exponential form of the hyperbolic functions. It treats common denominators as nonzero. It
proves nothing about an expression that contains a floating-point constant, and it gives up
(`undecided`) on expressions past its size limits.

`to_string_view(Proof)` gives the name of a `Proof` value as text.

## API

| Function | Result |
| :--- | :--- |
| `prove_zero`, `prove_all_zero` | `Proof` |
| `tidy` | An equal expression in normal form where that is smaller, else the input simplified |
| `enclose` | The value at a point with a bound on its rounding error (`Enclosure`) |
| `substitute_symbols` | Simultaneous substitution |
| `Tensor::make`, `Tensor::zero`, `Tensor::at` | Construction and access; also `rank`, `dimension`, `coords`, `positions`, `components` |
| `add`, `subtract`, `scale`, `outer`, `contract` | Algebra |
| `raise_index`, `lower_index` | With a `Metric` |
| `symmetrize`, `antisymmetrize` | Average over the permutations of chosen indices |
| `metric_tensor`, `inverse_metric_tensor`, `kronecker_delta` | |
| `levi_civita_symbol`, `levi_civita_tensor` | The permutation symbol; the volume form, given the sign of det g (`DeterminantSign`) |
| `christoffel_symbols`, `riemann_curvature`, `ricci_curvature` | As arrays of rank 3, 4 (all lower) and 2 |
| `weyl_tensor`, `kretschmann_scalar` | |
| `covariant_derivative` | The new lower index comes first |
| `lie_derivative` | Along a contravariant field |
| `killing_residual`, `is_killing_field` | L_X g, and whether it is 0 |
| `parallel_transport` | dV/dt + Γ x' V along a curve (`TransportPath`) |
| `change_coordinates` | Of a `Tensor` or a `Metric`, by a `CoordinateMap` x(y) |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Mismatched coordinates, sizes or index positions; a new coordinate or path parameter that is already a constant; a bad index; a singular or non-symmetric metric; a Jacobian determinant proved 0; the Weyl tensor below dimension 3; `enclose` outside a domain |
| `not_implemented` | Past the rank, dimension or component limits; `enclose` of a function without an error bound |
| `division_by_zero` | `prove_zero` of an expression with an identically zero denominator |

## Example

From the tests: the Schwarzschild metric is Ricci-flat and its Kretschmann scalar is 48 M²/r⁶.

```cpp
const Metric g = schwarzschild();                      // diag(-f, 1/f, r^2, r^2 sin^2)
const auto ricci = ricci_curvature(g);
const auto flat = prove_all_zero(ricci->components());  // Proof::yes
const auto k = kretschmann_scalar(g);                  // equals 48 M^2 r^-6
```
