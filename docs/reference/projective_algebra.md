# `nimblecas.projective_algebra` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/projective_algebra/projective_algebra.cppm`, `src/projective_algebra/projective_algebra.cpp`

Planes, lines, points and motors of projective geometric algebra of space, Cl(3, 0, 1). The plane-based model of C. Gunn: e1, e2, e3 with square 1 and e4 with square 0 (which some texts call e0). Motions are versors, by `apply_versor` of [`clifford_versors`](clifford_versors.md). Depends on [`core`](core.md), [`bigrational`](bigrational.md), [`clifford_algebra`](clifford_algebra.md), [`quaternion`](quaternion.md).

```cpp
import nimblecas.projective_algebra;
```

## What is exact

All is exact for `BigRational`. For `double`, the condition u · m = 0 of a line is not checked, and two lines count as parallel where the sine of their angle is below 1e-9. `pga_screw` and `pga_screw_of` are for `double` only; `pga_rotation_by_tangent` gives exact rotations.

## Conventions

The plane a x + b y + c z + d = 0 is a e1 + b e2 + c e3 + d e4. The line through p with direction u is u1 e23 − u2 e13 + u3 e12 − m1 e14 − m2 e24 − m3 e34, where m = p × u. The point (x, y, z) is e123 − x e234 + y e134 − z e124. The outer product is the intersection. Multiples stand for the same plane, line or point; the sign is the direction of a line and the side of a plane. A point at infinity has weight 0. The translation by t is 1 + (t1 e14 + t2 e24 + t3 e34) / 2.

## API

| Function | Type and meaning |
| :--- | :--- |
| `pga_algebra()` | CliffordAlgebra; Cl(3, 0, 1) |
| `pga_plane(equation)` | Result\<CliffordElement\<S\>\>; the plane a x + b y + c z + d = 0 from [a, b, c, d] |
| `pga_line(point, direction)` | Result\<CliffordElement\<S\>\>; the line through point with the given direction |
| `pga_point(coordinates)` | Result\<CliffordElement\<S\>\>; the point (x, y, z) |
| `pga_direction(direction)` | Result\<CliffordElement\<S\>\>; the point at infinity with the given direction, without e123 part |
| `pga_coordinates(point)` | Result\<array\<S, 3\>\>; the (x, y, z) of a point; domain_error for a point at infinity |
| `PgaLineParts<S>` | struct: `point`, `direction`; the direction of a line and its point nearest to the origin |
| `pga_line_parts(line)` | Result\<PgaLineParts\<S\>\>; decomposes a line into direction and point |
| `pga_line_through(p, q)` | Result\<CliffordElement\<S\>\>; the line from p to q; 0 if p = q |
| `pga_plane_through(point, line)` | Result\<CliffordElement\<S\>\>; the plane through a point and a line; 0 if the point is on the line |
| `pga_project(a, b)` | Result\<CliffordElement\<S\>\>; the orthogonal projection of a onto b: for a point the foot; for a line the shadow; for a plane or line on a point, the parallel one through it; 0 for a line at right angles to a plane |
| `pga_squared_distance(a, b)` | Result\<S\>; the square of distance: point and point, point and line, point and plane, two lines, also parallel ones |
| `pga_translator(step)` | Result\<CliffordElement\<S\>\>; the versor of translation by [x, y, z] |
| `pga_rotation_by_tangent(line, tangent)` | Result\<CliffordElement\<S\>\>; the versor of rotation about the line by angle 2 arctan(tangent \|u\|), u the direction; exact for rational coordinates |
| `pga_screw(line, angle, step)` | Result\<CliffordElement\<double\>\>; the versor of rotation about the line by angle with step along it; \|angle\| ≤ 2^20 |
| `PgaScrew` | struct: `point`, `direction`, `angle`, `step`; axis with direction of length 1, angle in [0, π], and step of a motor; for translation angle = 0 and line through origin along it; for identity direction = (0, 0, 1) |
| `pga_screw_of(motor)` | Result\<PgaScrew\>; extracts the axis, angle in [0, π] and step; domain_error for what is no motor |
| `pga_motion_matrix(versor)` | Result\<vector\<vector\<S\>\>\>; the 4 by 4 matrix by rows, with last row (0, 0, 0, 1), that takes (x, y, z, 1) to its image; domain_error for another algebra |
| `pga_versor_of_matrix(matrix)` | Result\<CliffordElement\<S\>\>; the versor for a 4 by 4 matrix of this form; domain_error for one that is not of this form or not orthogonal |
| `pga_motor_of_dual_quaternion(real, dual)` | Result\<CliffordElement\<S\>\>; the motor of dual quaternion real + ε dual, ε = e1234; 1 + ε (x i + y j + z k) / 2 is translation by (x, y, z) |
| `dual_quaternion_of_pga_motor(motor)` | Result\<pair\<Quaternion\<S\>, Quaternion\<S\>\>\>; the inverse mapping |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | An element that is no plane, line or point where one is asked for, or of another algebra; `pga_coordinates` of a point at infinity; `pga_line_parts` of a line at infinity; `pga_squared_distance` for other pairs and for elements at infinity; `pga_screw` for \|angle\| above 2^20 or a step that is not finite; `pga_screw_of` for what is no motor; `pga_versor_of_matrix` for a matrix that is not of the stated form or not orthogonal |
| `division_by_zero` | `pga_project` on an element at infinity |
| `overflow` | For `double`: a result out of range |

## Example

```cpp
import nimblecas.bigrational;
import nimblecas.railway;

const auto q = [](std::int64_t v) { return BigRational::from_int(v); };
const auto plane = pga_plane<BigRational>({q(1), q(1), q(1), q(-6)});
const auto point = pga_point<BigRational>({q(2), q(3), q(4)});
const auto foot = zip_results(point, plane)
    .and_then([](const auto& p) { return pga_project(std::get<0>(p), std::get<1>(p)); })
    .and_then(pga_coordinates<BigRational>);
// The foot of (2, 3, 4) on the plane x + y + z = 6 is (1, 2, 3).
```
