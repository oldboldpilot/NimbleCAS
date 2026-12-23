# `nimblecas.normal_forms`

**Author:** Olumuyiwa Oluwasanmi

Canonical forms of polynomial matrices, rational matrices, constant matrices and pencils, exact
over Q and Q[x], each with the transforming matrices as a certificate. Integer Smith and Hermite
forms are in [`homology`](homology.md) and [`diophantine`](diophantine.md); Jordan and Frobenius
forms in [`jordan`](jordan.md), [`frobenius`](frobenius.md) and [`bigfrobenius`](bigfrobenius.md).

## Limits

| Subject | Contract |
| :--- | :--- |
| Size | Dimensions at most 64. Coefficients are unbounded and can grow quickly, so cost does too. |
| Factoring | Primary and Kronecker forms factor over Q. A budget overrun is `not_implemented`. |
| `weyr_form` | All eigenvalues rational; int64 arithmetic (`overflow`); characteristic coefficients above 10^9 are `not_implemented`. |
| `congruence_transform` | Skew-symmetric pairs are decided completely. Symmetric pairs are refuted by rank, inertia or determinant class, confirmed when the two diagonalizations match up to squares, and otherwise `not_implemented`. |
| Kronecker certificate | The transforms are solutions of a linear system, chosen pseudo-randomly with a fixed seed; they are not canonical, the form is. |

## API

| Name | Result |
| :--- | :--- |
| `polynomial_smith_form`, `polynomial_hermite_form`, `popov_form` | forms of a `PolyMatrix` with unimodular transforms |
| `smith_mcmillan_form` | the Smith-McMillan form of a rational matrix |
| `invariant_rational_form`, `primary_rational_form` | companion blocks of invariant factors or elementary divisors, with `P` |
| `similarity_transform`, `weyr_form` | a similarity decision with certificate; the Weyr form |
| `equivalence_transform`, `polynomial_equivalence` | `P A Q = B` over Q or Q[x] |
| `kronecker_form`, `weierstrass_form` | canonical pencil, minimal indices, elementary divisors |
| `congruence_diagonalization`, `congruence_transform` | Sylvester inertia; a congruence decision |
| `skew_normal_form`, `pfaffian` | symplectic normal form; Pfaffian |
| `nonnegative_frobenius_form` | block triangular form, irreducibility, periods |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | wrong shape or symmetry, a negative entry, a singular pencil in `weierstrass_form` |
| `division_by_zero` | a zero denominator in `smith_mcmillan_form` |
| `not_implemented` | factoring budget, an undecided congruence, irrational eigenvalues in `weyr_form` |
| `overflow` | `weyr_form` only |
| `not_converged` | no invertible Kronecker transform found |

## Example

From the tests: the Smith form of `diag(x, x - 1)` is `diag(1, x^2 - x)`.

```cpp
const PolyMatrix d = polys(2, 2, {{0, 1}, {}, {}, {-1, 1}});
const auto s = polynomial_smith_form(d);
```
