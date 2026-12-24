# `nimblecas.hypercomplex_integers` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/hypercomplex_integers/hypercomplex_integers.cppm`, `src/hypercomplex_integers/hypercomplex_integers.cpp`

Gaussian integers, Lipschitz and Hurwitz quaternions, Gravesian and Octavian octonions. All computations are exact over the rationals. Includes division with remainder and factorization of Hurwitz integers. Also provides Hurwitz's formulas for products of sums of squares. Depends on [`cayley_dickson`](cayley_dickson.md), [`bigint`](bigint.md), [`bigmatrix`](bigmatrix.md), [`bigrational`](bigrational.md).

```cpp
import nimblecas.hypercomplex_integers;
```

## What is exact

All quantities are exact. Elements are those of `nimblecas.cayley_dickson` with every gamma = -1 and 1, 2, or 3 steps (complex, quaternion, or octonion). An element of an algebra other than that of the chosen ring causes `domain_error`. Right divisors satisfy a = q b + r; left divisors satisfy a = b q + r.

## The rings

| Ring | Dimension | Coefficients | Units | Division always works |
| :--- | :---: | :--- | :---: | :---: |
| `gaussian` | 2 | whole numbers | 4 | Yes |
| `lipschitz` | 4 | whole numbers | 8 | No |
| `hurwitz` | 4 | whole or four halves of odd numbers | 24 | Yes |
| `gravesian` | 8 | whole numbers | 16 | No |
| `octavian` | 8 | whole except halves of odd numbers at selected places | 240 | Yes |

## API

### IntegerRing

| Enumerator | Meaning |
| :--- | :--- |
| `gaussian` | Complex numbers with whole coefficients |
| `lipschitz` | Quaternions with whole coefficients |
| `hurwitz` | Quaternions with whole or half-odd coefficients |
| `gravesian` | Octonions with whole coefficients |
| `octavian` | Octonions with whole and half-odd coefficients at specific places |

### Membership and basis

| Function | Behavior |
| :--- | :--- |
| `is_integral(ring, x)` | Return true if x is in the ring; `domain_error` if x is from the wrong algebra |
| `integral_basis(ring)` | Return a basis of integer vectors whose integer linear combinations span the ring; each integer is a sum of basis elements in exactly one way |

### Enumerating integers by norm

| Function | Behavior |
| :--- | :--- |
| `integers_of_norm(ring, n)` | Return all integers x with norm squared equal to n; empty for n < 0; `not_implemented` for n > 10000 (gaussian), 200 (lipschitz, hurwitz), or 5 (gravesian, octavian) |

### Rounding

| Function | Behavior |
| :--- | :--- |
| `nearest_integer(ring, x)` | Return an integer of the ring closest to x; \|x - q\|² ≤ 1/2 for gaussian, hurwitz, octavian; ≤ 1 for lipschitz; ≤ 2 for gravesian |

### Division with remainder

| Enumeration | Meaning |
| :--- | :--- |
| `DivisorSide::left` | Left divisor: a = b q + r |
| `DivisorSide::right` | Right divisor: a = q b + r |

| Struct | Fields |
| :--- | :--- |
| `IntegerDivision` | `quotient`: the quotient q; `remainder`: the remainder r, with a norm below that of b, and at most half of it for gaussian, hurwitz and octavian integers |

| Function | Behavior |
| :--- | :--- |
| `divide_integers(ring, a, b, side)` | Quotient and remainder with the least norm of the remainder; `domain_error` if a or b is not in the ring, or if no q gives a remainder with a norm below that of b; `division_by_zero` if b = 0 |
| `greatest_common_divisor(ring, a, b, side)` | Return a common divisor on the given side; unique up to multiplication by a unit on the opposite side; return 0 if a = b = 0; `not_implemented` for lipschitz, gravesian, octavian; `domain_error` if either argument is not in the ring |

### Factorization

| Struct | Fields |
| :--- | :--- |
| `HurwitzFactors` | `primes`: vector of Hurwitz integers whose norms are prime, in increasing order of norm; `unit`: a unit of the ring |

| Function | Behavior |
| :--- | :--- |
| `factor_hurwitz(x)` | Compute x = f₁ f₂ ⋯ fₖ u as a product of Hurwitz integers and a unit; `domain_error` if x = 0 or x is not a Hurwitz integer; `not_converged` if the norm of x could not be factored |

### Products of sums of squares

| Function | Behavior |
| :--- | :--- |
| `is_square_formula(matrices)` | Return true if the matrices form a valid identity formula: n×n matrices Aᵢ satisfying AᵢᵀAⱼ + AⱼᵀAᵢ = 2δᵢⱼ; for such a formula, (x₁² + ⋯ + xᵣ²)(y₁² + ⋯ + yₙ²) = z₁² + ⋯ + zₙ² where z = (x₁A₁ + ⋯ + xᵣAᵣ)y |
| `hurwitz_radon_number(n)` | The largest r for which a sum of r squares times a sum of n squares is a sum of n squares by such a formula; equals 8d + 2^c where n = 2^(4d + c) with c ∈ {0, 1, 2, 3}; `domain_error` for n < 1 |
| `has_square_identity(n)` | Whether a product of two sums of n squares is one again by such a formula; true only for n = 1, 2, 4, 8 (Hurwitz's theorem) |
| `square_formula(n)` | Compute a formula with r = `hurwitz_radon_number(n)` using 0, 1, −1 entries; the first matrix is the identity; for n = 1, 2, 4, 8 it is the product formula for reals, complex numbers, quaternions, octonions; `not_implemented` for n > 128 |
| `apply_square_formula(matrices, x, y)` | Compute z for the formula applied to x and y; `domain_error` if sizes do not match the formula or one another |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | An element is from another algebra than that of the ring; an argument is not in the ring; no remainder is smaller than the divisor; `factor_hurwitz` of 0; n < 1; sizes that do not match |
| `division_by_zero` | The divisor b is zero in `divide_integers` |
| `not_implemented` | The norm is too large for `integers_of_norm`; `greatest_common_divisor` is called on lipschitz, gravesian, or octavian; `square_formula` is called with n > 128 |
| `not_converged` | The norm of x could not be factored in `factor_hurwitz` |

## Example

```cpp
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.railway;

using E = CayleyDickson<BigRational>;
const auto whole = [](std::int64_t v) { return BigRational::from_int(v); };
const auto division = CayleyDicksonAlgebra::standard(1).and_then([&](const CayleyDicksonAlgebra& complex) {
    return zip_results(E::make(complex, {whole(5), whole(3)}), E::make(complex, {whole(2), whole(1)})).and_then([](const auto& p) {
        return divide_integers(IntegerRing::gaussian, std::get<0>(p), std::get<1>(p), DivisorSide::right);
    });
});
// 5 + 3 i = 3 (2 + i) - 1: quotient 3, remainder -1.
```
