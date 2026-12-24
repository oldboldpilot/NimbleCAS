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
- Curvature is symbolic. The curvature scalar of a metric with no zero entry and entries of degree 1 takes 1 ms in dimension 2 and
  41 ms in dimension 3 (2026-12-24, one core of a Xeon server); higher degrees and dimensions cost more.
- A metric must be symmetric as written.

## Zero testing

Whether an expression is identically zero is undecidable in general. `Proof` has three values:

| Value | Meaning |
| :--- | :--- |
| `yes` | It is 0 at every real point at which it is defined. |
| `no` | It has another value at some point. |
| `undecided` | Neither. |

The answer is that of [zero_test](zero_test.md): `yes` comes from a field in which every relation of the exponentials,
logarithms, circular functions, arctangents and roots is known, so that sin(x + y) = sin(x) cos(y) + cos(x) sin(y) and
exp(x) = cosh(x) + sinh(x) are proved; `no` comes from a value at a rational point with a proved sign. It proves nothing about an
expression that contains a floating-point constant.

`tidy` works with a simpler normal form: sin² + cos² = 1, cosh² − sinh² = 1, sqrt(q)² = q, abs(q)² = q² and
exp(a + b) = exp(a) exp(b), without angle sums and logarithm rules.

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
import nimblecas.tensor.metric;
import nimblecas.symbolic;
import nimblecas.tensor_algebra.zero;

auto mul(std::vector<Expr> f) -> Expr { return Expr::product(std::move(f)); }
auto fn(std::string name, const Expr& a) -> Expr { return Expr::apply(std::move(name), {a}); }

auto sym(std::string n) -> Expr { return Expr::symbol(std::move(n)); }
auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto neg(const Expr& a) -> Expr { return mul({num(-1), a}); }

auto schwarzschild() -> Metric {
    const Expr r = sym("r");
    const Expr f = plus({num(1), mul({num(-2), sym("M"), pow(r, -1)})});
    return diagonal({"t", "r", "theta", "phi"},
                    {neg(f), pow(f, -1), pow(r, 2), mul({pow(r, 2), pow(fn("sin", sym("theta")), 2)})});
}

const Metric g = schwarzschild();                      // diag(-f, 1/f, r^2, r^2 sin^2)
const auto ricci = ricci_curvature(g);
const auto flat = prove_all_zero(ricci->components());  // Proof::yes
const auto k = kretschmann_scalar(g);                  // equals 48 M^2 r^-6
```
