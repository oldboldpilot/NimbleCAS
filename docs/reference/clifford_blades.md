# `nimblecas.clifford_blades` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/clifford_blades/clifford_blades.cppm`, `src/clifford_blades/clifford_blades.cpp`

Blades as subspaces of Clifford algebras: test, decompose into factors, compute join and meet, project and reject. Exact computation with BigRational. Depends on [`core`](core.md), [`bigrational`](bigrational.md), [`clifford_algebra`](clifford_algebra.md).

```cpp
import nimblecas.clifford_blades;
```

## What is exact

Everything: the coefficients are `BigRational`, and each question is answered by an exact null space.

## Conventions

A blade of grade k is an outer product of k vectors, not zero. It stands for the k-dimensional space of vectors v with v ∧ B = 0, the space those vectors span. Multiples of a blade represent the same space. The numbers other than zero are the blades of grade 0. The form of the algebra may be any form from `clifford_algebra`.

## API

| Function | Type and meaning |
| :--- | :--- |
| `is_blade(a)` | bool; whether a is a blade (an outer product of vectors or a nonzero number) |
| `blade_space(blade)` | Result\<vector\<vector\<BigRational\>\>\>; a basis of the space spanned by the blade, by component vectors |
| `blade_of_space(algebra, vectors)` | Result\<CliffordElement\<BigRational\>\>; the outer product of independent vectors spanning the space; the number 1 if no vectors are given or all are zero; domain_error if any vector has a component count that does not match the algebra |
| `blade_factors(blade)` | Result\<vector\<CliffordElement\<BigRational\>\>\>; vectors v_1 .. v_k such that v_1 ∧ .. ∧ v_k = blade; domain_error if blade has grade 0 |
| `orthogonal_blade_factors(blade)` | Result\<vector\<CliffordElement\<BigRational\>\>\>; vectors satisfying v_i v_j = −v_j v_i, so their product equals the blade |
| `blade_join(a, b)` | Result\<CliffordElement\<BigRational\>\>; the blade of the sum of the spaces of a and b, normalized so the first nonzero coefficient is 1 |
| `blade_meet(a, b)` | Result\<CliffordElement\<BigRational\>\>; the blade of the intersection of the spaces; the number 1 if the spaces intersect only at zero |
| `project_onto_blade(a, blade)` | Result\<CliffordElement\<BigRational\>\>; the orthogonal projection of a onto the space of blade; division_by_zero if blade is null (the form is degenerate on its space) |
| `reject_from_blade(a, blade)` | Result\<CliffordElement\<BigRational\>\>; a minus its projection onto the space of blade; for a vector, orthogonal to the space |
| `reflect_in_blade(a, blade)` | Result\<CliffordElement\<BigRational\>\>; the reflection of a across the space of blade: vectors in the space remain unchanged, vectors orthogonal to the space are negated |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | An argument required to be a blade is not; elements belong to different algebras; a vector with another number of components than generators; grade 0 passed to `blade_factors` or `orthogonal_blade_factors` |
| `division_by_zero` | Projection onto a blade whose square is zero (degenerate form) |

## Example

```cpp
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.railway;

using E = CliffordElement<BigRational>;
const auto one = BigRational::from_int(1);
const auto line = CliffordAlgebra::make({3, 0, 0}).and_then([&](const CliffordAlgebra& a) {
    return zip_results(E::from_terms(a, {{3, one}}), E::from_terms(a, {{6, one}})).and_then([](const auto& planes) {
        return blade_meet(std::get<0>(planes), std::get<1>(planes));
    });
});
// The planes e12 and e23 meet in the line of e2.
```
