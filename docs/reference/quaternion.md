# `nimblecas.quaternion` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/quaternion/quaternion.cppm`, `src/quaternion/quaternion.cpp`

Quaternions over `BigRational` (exact) and over `double` (numerical), rotations of space, and exact
octonions. Depends on [`core`](core.md), [`bigrational`](bigrational.md), [`bigint`](bigint.md).

```cpp
import nimblecas.quaternion;
```

## What is exact and what is not

- `Quaternion<BigRational>` and `Octonion` are exact and unbounded. Norms are given squared,
  because `|q|` is irrational in general.
- `Quaternion<double>` is numerical. Every value has finite components. Sums, products,
  quotients and inverses are accurate to a few units in the last place of the norm of the result,
  not of each component. Intermediate overflow and underflow are avoided by rescaling.
- `exp` refuses a vector part with two or more nonzero components longer than 2^20; `power`
  refuses an angle above 2^20. Beyond that, rounding leaves no correct digit in the phase.
- `log` is the principal branch, angle in `[0, pi]`. A negative real quaternion takes the angle
  `pi` on `i`.

## API

`Quaternion<S>` with `S` = `BigRational` or `double`:

| Member | Behavior |
| :--- | :--- |
| `make(w, x, y, z)` | `w + xi + yj + zk` |
| `w x y z components is_zero` | accessors |
| `add subtract multiply scale negate conjugate dot norm_squared` | algebra; `multiply` is the Hamilton product |
| `inverse divide_left(d) divide_right(d)` | `d^-1 q` and `q d^-1` |
| `pow(n)` | integer power, `\|n\| <= 4096` exact, `<= 2^20` double |
| `== to_string` | exact equality; `"1 - 2i + 3/4k"` |

`double` only:

| Member | Behavior |
| :--- | :--- |
| `norm normalized exp log power(t)` | see above |
| `rotate(v) to_rotation_matrix` | any nonzero `q`; `v -> q v q^-1` |
| `from_rotation_matrix(R)` | `R^T R = I` within `1e-8` and `det R > 0`; returns `w >= 0` |
| `from_axis_angle(axis, angle) to_axis_angle` | angle in `[0, pi]`; identity has axis `(1,0,0)` |
| `from_euler to_euler` | intrinsic z-y'-x''; at the gimbal lock `roll = 0` and `gimbal_lock` is set |
| `slerp(a, b, t)` | free function; short arc, `t` in `[0, 1]` |

`Octonion`: `make basis coefficients is_zero add subtract multiply scale negate conjugate
norm_squared inverse divide_left divide_right == to_string`.

## Angle types

| Name | Meaning |
| :--- | :--- |
| `AxisAngle` | `axis` (a `Vector3`, `std::array<double, 3>`) and `angle` in radians. Returned by `to_axis_angle`. |
| `EulerAngles` | `yaw`, `pitch` and `roll` in radians, for the intrinsic z-y'-x'' sequence q = q_z(yaw) q_y(pitch) q_x(roll). `to_euler` returns yaw and roll in (-pi, pi] and pitch in [-pi/2, pi/2]. At pitch = +-pi/2 only yaw -+ roll is determined: roll is then 0 and `gimbal_lock` is set. `from_euler` and `to_euler` convert. |

## Octonion multiplication table

The product is Cayley-Dickson, `(a, b)(c, d) = (ac - conj(d) b, da + b conj(c))`, with
`e4..e7 = (0, 1), (0, i), (0, j), (0, k)`. Every `e_i^2 = -1`, and for each triple below
`e_a e_b = e_c` holds in cyclic order, with the sign reversed when the factors are swapped:
`123, 145, 176, 246, 257, 347, 365`. These are the seven lines of the Fano plane. The algebra is
alternative and not associative: `(e1 e2) e4 = e7`, `e1 (e2 e4) = -e7`.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | NaN or infinity given; `log` of zero; not a rotation matrix; zero axis; `t` outside `[0, 1]`; `basis(i > 7)` |
| `division_by_zero` | inverse, division or rotation by zero; zero to a negative power |
| `overflow` | a `double` result out of range |
| `not_implemented` | exponent or phase beyond the limits above |

## Example

```cpp
using Q = Quaternion<double>;
const auto quarter = Q::from_axis_angle({0, 0, 1}, std::numbers::pi / 2);
const auto y = quarter->rotate({1, 0, 0});   // (0, 1, 0)

// Quaternion<BigRational>: (1+2i+3j+4k)(5+6i+7j+8k) = -60 + 12i + 30j + 24k
```
