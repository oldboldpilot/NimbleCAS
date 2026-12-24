# `nimblecas.cayley_dickson_laws` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/cayley_dickson_laws/cayley_dickson_laws.cppm`, `src/cayley_dickson_laws/cayley_dickson_laws.cpp`

Exact classification of which algebraic laws hold in a Cayley-Dickson algebra: commutativity, associativity, composition, division, alternative, flexible, Moufang, power-associative, and ordering. Zero divisors, annihilators, centre, nucleus, and derivations of the algebra. All results over `BigRational` are exact. Depends on [`core`](core.md), [`bigmatrix`](bigmatrix.md), [`bigrational`](bigrational.md), [`cayley_dickson`](cayley_dickson.md).

```cpp
import nimblecas.cayley_dickson_laws;
```

## What is exact

Decisions on whether laws hold are made over the rational field when `CoefficientField::rational` is chosen, and over the real field when `CoefficientField::real` is chosen. The two may differ: `x^2 = 2` has a root in the reals but not in the rationals. When a law fails, `counterexample` lists the elements that break it; the vector is empty when the reason a law fails is an irrational root or other non-constructive argument that prevents exhibiting an explicit counterexample.

## The laws by dimension

Standard algebras `2^n` with `n = 0` to 4 and higher steps:

| Dimension | Steps | Ordered | Commutative | Associative | Alternative | Moufang | Composition | Division | Flexible | Power-Associative |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | 0 | yes | yes | yes | yes | yes | yes | yes | yes | yes |
| 2 | 1 | no | yes | yes | yes | yes | yes | yes | yes | yes |
| 4 | 2 | no | no | yes | yes | yes | yes | yes | yes | yes |
| 8 | 3 | no | no | no | yes | yes | yes | yes | yes | yes |
| 16 and more | 4 and more | no | no | no | no | no | no | no | yes | yes |

## API

### Constants

| Name | Value | Meaning |
| :--- | :--- | :--- |
| `kMaxLawDimension` | 64 | Maximum dimension for all functions except `algebra_law` |

### Enumerations

#### CoefficientField

| Value | Meaning |
| :--- | :--- |
| `rational` | Decide laws over the rational field |
| `real` | Decide laws over the real field |

#### AlgebraLaw

| Value | Meaning |
| :--- | :--- |
| `ordered` | An order exists such that addition and multiplication by positive elements preserve order |
| `commutative` | `x y = y x` |
| `associative` | `(x y) z = x (y z)` |
| `alternative` | `(x x) y = x (x y)` and `(y x) x = y (x x)` |
| `flexible` | `(x y) x = x (y x)` |
| `moufang` | `z (x (z y)) = ((z x) z) y` |
| `power_associative` | Powers of an element need no brackets |
| `composition` | `N(x y) = N(x) N(y)` where `N(x) = x conj(x)` |
| `division` | `x y = 0` only when `x = 0` or `y = 0` |

### Structures

#### LawReport

| Field | Type | Meaning |
| :--- | :--- | :--- |
| `law` | AlgebraLaw | Which law |
| `holds` | bool | Whether the law holds in the algebra |
| `counterexample` | vector\<CayleyDickson\<BigRational\>\> | Elements that break the law when it does not hold; for `ordered` one element whose square is a negative number, or two with product 0; empty if none was found |
| `reason` | string | Why the law holds (checked on the basis, which proves it, or a theorem) or fails |

#### ZeroProduct

| Field | Type | Meaning |
| :--- | :--- | :--- |
| `x` | CayleyDickson\<BigRational\> | First factor |
| `y` | CayleyDickson\<BigRational\> | Second factor with `x y = 0` |

### Functions

| Function | Behavior |
| :--- | :--- |
| `algebra_law(algebra, law, field)` | Test a single law; default field is rational |
| `algebra_laws(algebra, field)` | All 9 laws in order; default field is rational |
| `basis_zero_products(algebra)` | All `x = e_a + r e_b` and `y = e_c + s e_d` with `a < b`, `c < d`, rational `r`, `s` nonzero, and `x y = 0`; grouped by `a`, `b`, `c`, and `r` |
| `left_annihilator(x)` | Basis of elements `y` with `x y = 0` |
| `right_annihilator(x)` | Basis of elements `y` with `y x = 0` |
| `nucleus_units(algebra)` | Indices of basis elements that associate with all elements in every place |
| `centre_units(algebra)` | Indices of basis elements in the centre (associate and commute with all) |
| `derivations(algebra)` | Basis of derivations, the linear maps `D` with `D(x y) = D(x) y + x D(y)`, as matrices on coefficient columns |
| `is_derivation(algebra, map)` | Whether the matrix is a derivation |
| `is_automorphism(algebra, map)` | Whether the matrix is invertible and preserves products |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A matrix passed to `is_derivation` or `is_automorphism` has a size other than the algebra dimension |
| `not_implemented` | `basis_zero_products` at dimension 64 or above; `left_annihilator` or `right_annihilator` at dimension 128 or above; `centre_units` or `nucleus_units` at dimension 128 or above |
| `not_converged` | Deciding a law over the rationals requires factoring an integer that was not found |

## Counts

`basis_zero_products` gives 336 products for the sedenions: 84 elements `x`, each with 4 partners `y`; 5040 for dimension 32; none for the octonions. `derivations` gives dimension 0, 0, 3, 14, 14, 14 for 0 to 5 steps, for every choice of the gammas that was tried.

## Example

```cpp
import nimblecas.cayley_dickson;

const auto why_associativity_fails = CayleyDicksonAlgebra::standard(3)
    .and_then([](const auto& a) { return algebra_law(a, AlgebraLaw::associative); })
    .transform([](const LawReport& r) { return !r.holds && r.counterexample.size() == 3; });
// why_associativity_fails holds true; (e1 e2) e4 != e1 (e2 e4).
```
