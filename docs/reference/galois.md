# nimblecas.galois

Galois groups over Q of irreducible polynomials of degree at most 5. Namespace `nimblecas::galois`.
Everything is exact: there is no numerical step, and each group is determined by facts the code
checks.

## Conventions

Coefficient lists hold the constant term first. A polynomial given as `BigRationalPoly` is made
monic with integer coefficients before anything else (`integral_form`), which has the same
splitting field. `GaloisGroup::polynomial` and `GaloisGroup::discriminant` refer to that monic
integer polynomial.

## Method

The polynomial is first made monic with integer coefficients. Irreducibility is tested by finding
the integer roots: a degree 4 or 5 polynomial with no linear factor is also tested for a quadratic
factor, using the pair sum and pair product resolvents.

The group is then settled by degree:

- Degrees 1 and 2 are `1` and `C2`.
- Degree 3: the discriminant is a square or not, giving `C3` or `S3`.
- Degree 4: the resolvent cubic is computed. Its rational roots decide the group. No root gives
  `A4` or `S4` by the discriminant. Three roots give `V4`. One root gives `C4` or `D4` by the
  criterion of Kappe and Warren, evaluated over Q(sqrt D).
- Degree 5: a sextic resolvent (Dummit's, after a Tschirnhaus transformation if needed) is
  computed. Without a rational root the group is `A5` or `S5` by the discriminant. With a rational
  root and a non-square discriminant it is `F20`. With a square discriminant the group is `C5` or
  `D5`. To decide between them, a prime that splits f completely is used: either it gives a
  polynomial b with f(b(x)) = 0 modulo f, computed from the roots modulo a high power of the
  prime and checked exactly, or no 5-cycle of the roots gives one. A prime with exactly one
  linear factor modulo p decides `D5` directly.

`resolvent` and the sextic are computed exactly in the universal splitting algebra, from the power
sums of the roots.

Each step adds a line to `GaloisGroup::proof`, for example the discriminant and whether it is a
square, or the number of rational roots of the resolvent. The group, its order and whether it is
solvable are read from the permutation group that the name denotes.

## Limits

- Degree: 1 to 5 for `galois_group`, `is_solvable_by_radicals` and `is_irreducible`. Degree 6 or
  more is `not_implemented`.
- Coefficients: a monic integer polynomial with a coefficient of more than 200 digits is
  `not_implemented`.
- `resolvent`: degree 1 to 5, at most 32 monomials in `theta`, and each exponent at most 4.
- `integer_roots`: the polynomial may have degree up to 120.
- `discriminant`: degree 1 to 5.

## API

| Name | Purpose |
| :--- | :--- |
| `kMaxDegree` | The degree limit, 5. |
| `kMaxCoefficientDigits` | The digit limit on the monic integer polynomial, 200. |
| `GaloisGroup` | The result: `name`, `group`, `order`, `solvable`, `discriminant`, `polynomial`, `proof`. |
| `is_irreducible` | Whether f is irreducible over Q. |
| `integral_form` | The monic integer polynomial c^(n-1) f(x / c) / lc used by the computation. |
| `discriminant` | The discriminant of a monic integer polynomial of degree 1 to 5. |
| `resolvent` | The monic polynomial with one root for each distinct image of theta, as a formal polynomial, under the permutations of the roots. |
| `integer_roots` | The distinct integer roots of a monic integer polynomial, ascending. |
| `galois_group` | The Galois group of an irreducible polynomial of degree at most 5. |
| `is_solvable_by_radicals` | Whether the Galois group is solvable. |

`GaloisGroup::name` is one of `"1"`, `"C2"`, `"C3"`, `"S3"`, `"C4"`, `"V4"`, `"D4"`, `"A4"`,
`"S4"`, `"C5"`, `"D5"`, `"F20"`, `"A5"`, `"S5"`. `D_n` has order `2n`.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `integral_form`: a zero or constant polynomial. `discriminant`, `resolvent`, `integer_roots`: not monic, or outside the degree or exponent rules above. `galois_group` and `is_solvable_by_radicals`: the polynomial is reducible. |
| `not_implemented` | Degree above 5 (or above 120 for `integer_roots`), a coefficient above 200 digits, or more than 32 monomials in `theta`. |
| `not_converged` | `galois_group` and `is_solvable_by_radicals`: the search for a prime or a Tschirnhaus transformation fails. `integer_roots` and `is_irreducible`: the search for a prime that settles the question fails. |

## Example

Consistent with the `quartics` test:

```cpp
import nimblecas.bigrational;
import nimblecas.bigratpoly;

const auto f = BigRationalPoly::from_coeffs({BigRational::from_int(-2), BigRational::from_int(0),
                                             BigRational::from_int(0), BigRational::from_int(0),
                                             BigRational::from_int(1)});  // x^4 - 2
const auto g = galois::galois_group(f).value();
g.name;      // "D4"
g.order;     // 8
g.solvable;  // true
```

## See also

- [`nimblecas.permutation_group`](permutation_group.md)
- [Documentation hub](../Index.md)
