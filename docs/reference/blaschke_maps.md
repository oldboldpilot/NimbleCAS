# `nimblecas.blaschke_maps` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/blaschke_maps/blaschke_maps.cppm`, `src/blaschke_maps/blaschke_maps.cpp`

Finite Blaschke products: maps of the unit disc that preserve it and its boundary circle. Compute their value, degree, derivative, critical points and composition. Solve the Nevanlinna-Pick interpolation problem. Exact as double-precision complex numbers. Depends on [`core`](core.md).

```cpp
import nimblecas.blaschke_maps;
```

## What is exact

Values are double-precision complex numbers. Each zero of a Blaschke product must lie strictly inside the unit disc; each pole is computed from its zero and must not reach the circle. Rotations must have modulus exactly 1 (to within 1e-12). The Nevanlinna-Pick matrix is computed exactly in double precision.

## Conventions

A finite Blaschke product is B(z) = r ∏_k (z - a_k) / (1 - conj(a_k) z), where |a_k| < 1 for all zeros a_k and |r| = 1 is the rotation. The degree is the number of zeros (counting multiplicity). The product maps the open unit disc to itself and the unit circle to itself. The critical points are the zeros of the derivative B'(z), all inside the disc. Composition (B_outer ∘ B_inner)(z) = B_outer(B_inner(z)) gives a Blaschke product of degree deg(outer) × deg(inner). The Nevanlinna-Pick theorem determines whether a function of the disc into itself can interpolate given points to given values.

`nevanlinna_pick` decides within rounding whether there is a solution. [`schur_interpolation`](schur_interpolation.md) decides it exactly for rational data, and gives the functions themselves.

## API

| Name | Type and meaning |
| :--- | :--- |
| `FiniteBlaschke` | struct with fields `std::vector<std::complex<double>> zeros` and `std::complex<double> rotation` |
| `blaschke(zeros, rotation)` | Result\<FiniteBlaschke\>; constructs a Blaschke product from zeros and a unit rotation |
| `blaschke_degree(b)` | std::size_t; the number of zeros |
| `blaschke_value(b, z)` | Result\<std::complex<double>\>; B(z) |
| `blaschke_derivative(b, z)` | Result\<std::complex<double>\>; B'(z) |
| `blaschke_critical_points(b)` | Result\<std::vector\<std::complex<double>\>\>; zeros of B'(z), ascending by modulus |
| `blaschke_compose(outer, inner, z)` | Result\<std::complex<double>\>; B_outer(B_inner(z)) |
| `pick_matrix(points, values)` | Result\<std::vector\<std::vector\<std::complex<double>\>\>\>; the (i, j) entry is (1 − conj(w_i) w_j) / (1 − conj(z_i) z_j) |
| `NevanlinnaPick` | struct with fields `bool solvable`, `bool unique`, and `std::size_t degree` |
| `nevanlinna_pick(points, values)` | Result\<NevanlinnaPick\>; whether interpolation is solvable and unique |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A zero on or outside the unit circle, or a rotation not of modulus 1; a pole (z that is not finite or coincides with 1 / conj(a_k)); a point or value on or outside the circle in `pick_matrix` or `nevanlinna_pick`; two equal points in `pick_matrix`; different counts of points and values in `pick_matrix` or `nevanlinna_pick` |

## Example

```cpp
const auto zeros = std::vector<std::complex<double>>{{0.3, 0.0}};
const auto b = blaschke(zeros);  // Result<FiniteBlaschke>

const auto at_zero = b.and_then([](const auto& basis) {
    return blaschke_value(basis, std::complex<double>{0.0, 0.0});
}).transform([](const auto& value) {
    return std::abs(value);
});
// If successful, at_zero contains the modulus of B(0).
```
