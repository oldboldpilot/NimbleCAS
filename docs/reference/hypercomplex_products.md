# `nimblecas.hypercomplex_products` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/hypercomplex_products/hypercomplex_products.cppm`, `src/hypercomplex_products/hypercomplex_products.cpp`

The products of lists of coefficients that [`quaternion`](quaternion.md) (octonions), [`cayley_dickson`](cayley_dickson.md),
[`hypercomplex`](hypercomplex.md) (multivectors) and [`clifford_algebra`](clifford_algebra.md) share. For elements with
names and laws use those modules. Depends on [`core`](core.md) and [`bigrational`](bigrational.md).

```cpp
import nimblecas.hypercomplex_products;
```

## What is exact

The products over `BigRational` are exact: denominators are cleared first, and the work is done in whole numbers. The
product of doubles is accurate to a few units in the last place of the product of the Euclidean lengths.

## API

| Name | Meaning |
| :--- | :--- |
| `subset_products(factors, one, times)` | For each set of indices, as bits, the product of the factors in it. Empty for more than 20 factors |
| `negative_doubling_product(i, j)` | Whether e_i e_j has a minus sign in the doubled algebra with every gamma +1. Each bit that i and j share multiplies by its gamma |
| `doubling_product(gammas, x, y)` | The coefficients of x y in the Cayley-Dickson algebra of these gammas, for `BigRational` or `double` |
| `odd_blade_order(a, b)` | Whether the generators of the blade a followed by those of b take an odd number of exchanges to come into order |
| `BladePairs` | Which pairs of blades a product takes: `all`, `disjoint` (the outer product), `contained` (the left contraction) |
| `takes_blades(pairs, a, b)` | Whether this pair is one of them |
| `BladeTerms` | A sum of blades: coefficients by bitmask, bit k - 1 for e_k |
| `blade_product(squares, a, b, pairs)` | The product of two sums of blades where e_k^2 = squares[k - 1]; only terms that are not 0 |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A gamma of 0, more than 12 gammas, or another number of coefficients than 2^n; more than 16 generators, or a mask with a bit beyond them |
| `overflow` | A product of doubles, or a gamma as a double, is out of range; a sum on the way can be, where the result is not |

## Example

```cpp
import nimblecas.bigrational;

const auto r = [](std::int64_t v) { return BigRational::from_int(v); };
const auto quaternion = doubling_product({r(-1), r(-1)}, std::vector{1.0, 2.0, 3.0, 4.0}, std::vector{5.0, 6.0, 7.0, 8.0});
// (1 + 2 i + 3 j + 4 k)(5 + 6 i + 7 j + 8 k) = -60 + 12 i + 30 j + 24 k
const auto square = blade_product({r(1), r(-1)}, {{3, r(1)}}, {{3, r(1)}}, BladePairs::all);
// (e1 e2)^2 = -e1^2 e2^2 = 1
```
