# `nimblecas.clifford_versors` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/clifford_versors/clifford_versors.cppm`, `src/clifford_versors/versors.cpp`, `src/clifford_versors/motions.cpp`

Reflections, rotations and rotors of Clifford algebras; the groups Pin and Spin; matrices as products of reflections; logarithms of rotors and interpolation of motions. Depends on [`core`](core.md), [`bigrational`](bigrational.md), [`clifford_algebra`](clifford_algebra.md), [`quaternion`](quaternion.md).

```cpp
import nimblecas.clifford_versors;
```

## What is exact

Functions with the scalar type S are exact for `BigRational`, for any form. Those for `double` only (`rotor_between`, `commuting_blades`, `rotor_log`, `interpolate_rotors`) take diagonal forms with the squares 1, −1 and at most one 0: Euclidean space, space-time, projective and conformal geometric algebra. They check their results and give an error rather than a wrong one.

Tolerances: for `double`, a versor is recognized to about 1e-9 of its largest coefficient squared, and an orthogonal matrix to 1e-9 of its largest entry squared. `apply_versor` drops parts of grades that A has not where they are below 1e-12 of the largest coefficient. The parts of `commuting_blades` commute and are simple to 1e-7 of \|B\|². `rotor_log` gives B with exp(B) = R to 1e-9 of the largest coefficient of R.

## Conventions

A versor V is a product of vectors whose squares are not 0. It acts on vectors by x → (−1)^k V x V^−1 for k factors. A rotor is a versor with an even number of factors and V reverse(V) = 1. exp(B) for a bivector B is a rotor. The rotor exp(−(t/2) e1 e2) of Cl(2, 0) turns e1 towards e2 by angle t. Pin is the versors with V reverse(V) = 1 or −1. Spin is the even ones among them. Matrices are given by rows and act on columns.

## API

| Function | Type and meaning |
| :--- | :--- |
| `versor_norm(v)` | Result\<S\>; V reverse(V), the product of the squares of the factors; domain_error unless v is a versor |
| `is_versor(v)` | bool; whether v is a versor |
| `is_in_pin(v)` | bool; whether v is in Pin |
| `is_in_spin(v)` | bool; whether v is in Spin |
| `apply_versor(v, a)` | Result\<CliffordElement\<S\>\>; the action A → V A V^−1 for even v, V involution(A) V^−1 for odd v |
| `versor_matrix(v)` | Result\<vector\<vector\<S\>\>\>; the matrix of the action on column vectors of components, by rows |
| `ReflectionFactors<S>` | struct: `vectors`, the vectors of the reflections, and `versor`, their product |
| `versor_of_matrix(algebra, matrix)` | Result\<ReflectionFactors\<S\>\>; vectors whose reflections, the last one first, make the map; at most 2 for each dimension; the matrix must keep the form, and the vectors that are orthogonal to all; for double the vectors have the squares 1 or −1 |
| `rotor_of_quaternion(q)` | Result\<CliffordElement\<S\>\>; w + x i + y j + z k → w − x e23 + y e13 − z e12 in Cl(3, 0); products go to products, and rotations of vectors are the same |
| `quaternion_of_rotor(r)` | Result\<Quaternion\<S\>\>; the inverse mapping; domain_error for another algebra or non-even element |
| `rotor_between(u, v)` | Result\<CliffordElement\<double\>\>; the rotor that takes the direction of u to v in their plane, by the short way |
| `commuting_blades(bivector)` | Result\<vector\<CliffordElement\<double\>\>\>; the bivector as a sum of bivectors b with b ∧ b = 0 that commute, so that its exponential is the product of theirs; largest coefficients first; nothing for 0; not unique where two squares are equal |
| `rotor_log(rotor)` | Result\<CliffordElement\<double\>\>; bivector B with exp(B) = R, to 1e-9 of largest R coefficient |
| `interpolate_rotors(a, b, t)` | Result\<CliffordElement\<double\>\>; exp(t log(±B reverse(A))) A from A (t = 0) to B (t = 1) at constant speed along one screw, by the short way |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Elements of different algebras; `versor_norm` of an element that is no versor; `apply_versor` with a v that is neither even nor odd; `versor_of_matrix` for a matrix that does not keep the form; `quaternion_of_rotor` for another algebra or an element that is not even; `rotor_between` for squares that are 0 or of different signs, for opposite directions, and where the plane holds no such rotor; `rotor_log` for an R that is no rotor to 1e-6, and for one that is no exponential: minus a boost, or minus the exponential of a null bivector, where no rotation commutes with it, as in Cl(1, 1) |
| `division_by_zero` | `apply_versor` with a v without inverse |
| `not_implemented` | `commuting_blades` where there is no such sum with real coefficients or rounding hides it; `rotor_log` for a bivector too long for the exponential: coefficients of R above about 1e4 are at the limit |
| `not_converged` | `rotor_log` where rounding of R hides the bivector |
| `overflow` | For `double`: a result out of range |

## Example

```cpp
import nimblecas.clifford_algebra;
import nimblecas.railway;

const auto rotor = CliffordAlgebra::make({3, 0, 0})
    .and_then([](const CliffordAlgebra& a) {
        return zip_results(CliffordElement<double>::from_terms(a, {{1U, 2.0}}), CliffordElement<double>::from_terms(a, {{2U, 5.0}}));
    })
    .and_then([](const auto& v) { return rotor_between(std::get<0>(v), std::get<1>(v)); });
const auto log = rotor.and_then(rotor_log);
// The quarter turn of e1 towards e2: rotor is (1 - e1 e2) / sqrt(2), log is -(pi / 4) e1 e2.
```
