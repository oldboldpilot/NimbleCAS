# `nimblecas.hypercomplex` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/hypercomplex/hypercomplex.cppm`, `src/hypercomplex/hypercomplex.cpp`

Dual numbers, split-complex numbers, multicomplex numbers `C_n` (bicomplex for `n = 2`) with
multicomplex-step differentiation, and Clifford algebras `Cl(p, q, r)`. Depends on
[`core`](core.md), [`bigrational`](bigrational.md), [`bigint`](bigint.md).

```cpp
import nimblecas.hypercomplex;
```

`Signature` is in the small interface `nimblecas.hypercomplex.signature`, which the Clifford algebras use without this module.

## What is exact and what is not

- `Dual<BigRational>`, `SplitComplex`, `Multicomplex<BigRational>` and `Multivector` are exact.
- `Dual<double>` and `Multicomplex<double>` are numerical and hold finite values only.
- `multicomplex_derivative` is numerical: no subtractive cancellation, truncation error
  `O(step^2)`, so the step (default `2^-30`) must be small against the scale on which `f` varies.
- `Multicomplex<double>::reciprocal` accepts a value only when no idempotent component is within
  `2^-20` of zero relative to the largest coefficient and the residual `|z w - 1|` is at most
  `1e-8`. The exact type refuses exactly when the inverse does not exist.
- From order 2, the multicomplex `exp sin cos sinh cosh` refuse non-real coefficients whose
  absolute values sum above 300.
- Not provided: logarithm, square root and non-integer powers of multicomplex numbers; a general
  Clifford inverse (only the cases below).

## Multicomplex numbers

`C_n = C_{n-1} + C_{n-1} i_n`, `i_n^2 = -1`, all units commuting. Coefficient `mask` belongs to
the product of the `i_k` whose bit `k-1` is set. For `n >= 1`, `C_n` is `2^(n-1)` copies of `C`
(`Q(i)` when exact): put `i_1 = i`, `i_k = +-i`. Component `m` takes the minus sign for `i_k`
when bit `k-2` of `m` is set, so for bicomplex `z1 + z2 i2` the components are `z1 + i z2` and
`z1 - i z2`. A value is a zero divisor exactly when a component is zero.

## API

| Type | Members |
| :--- | :--- |
| `Dual<S>` | `make constant variable value derivative add subtract multiply divide reciprocal negate pow == to_string`; for `double` also `exp log sqrt sin cos tan asin acos atan sinh cosh tanh` |
| `derivative(f, x)` | `f(x + eps)`: value and first derivative |
| `SplitComplex` | `make from_null_components real imag add subtract multiply negate conjugate modulus null_components reciprocal divide == to_string` |
| `Multicomplex<S>` | `make scalar unit join from_idempotent_components order coefficients coefficient split idempotent_components add subtract multiply scale negate conjugate reciprocal divide == to_string`; for `double` also `exp sin cos sinh cosh` |
| `ComplexPair<S>` | `re`, `im`: one of the `2^(n-1)` idempotent components of a `Multicomplex<S>` |
| `multicomplex_derivative(f, point, wrt, options)` | mixed partial of order `wrt.size() <= 10` |
| `Multivector` | `make scalar generator pseudoscalar signature terms coefficient is_zero add subtract geometric outer inner scale negate reverse grade_involution clifford_conjugate grade complement dual inverse == to_string` |

Clifford algebras have at most 16 generators: the first `p` square to `+1`, the next `q` to `-1`,
the last `r` to `0`. A basis blade is a bitmask. `inner` is the left contraction. `dual(A)` is
`A` contracted with `I^-1` and needs `r = 0`; `complement` works in every signature. `inverse`
takes `X` as the reverse, then the Clifford conjugate, and returns `X / (A X)` when `A X` is a
nonzero scalar. `Cl(0,1)` is `C`, `Cl(1,0)` the split-complex numbers, `Cl(0,2)` the quaternions
with `e1, e2, e12` as `i, j, k`.

## Step options

| Name | Meaning |
| :--- | :--- |
| `StepOptions` | `step` (default 2^-30): the size of the nilpotent step. It must be small against the scale on which f varies. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | NaN or infinity given; a function outside its domain; mismatched orders or signatures; bad size, unit, mask or step; `dual` with `r > 0` |
| `division_by_zero` | a dual number with value 0; a split-complex or exact multicomplex zero divisor; a multivector shown to have no inverse |
| `overflow` | a `double` result out of range |
| `not_implemented` | the limits above; a Clifford inverse that neither involution decides; more than `2^22` term pairs in a product |

## Example

```cpp
import nimblecas.hypercomplex.signature;

const MulticomplexFunction sixth = [](const std::vector<Multicomplex<double>>& a) {
    const auto cube = *a.front().multiply(a.front())->multiply(a.front());
    return cube.multiply(cube);
};
const auto d3 = multicomplex_derivative(sixth, {2.0}, {0, 0, 0});  // 960

const Signature space{.p = 3};
const auto e1 = *Multivector::generator(space, 1);
const auto e2 = *Multivector::generator(space, 2);
const auto e12 = e1.geometric(e2);                                  // e2 e1 == -e12
```
