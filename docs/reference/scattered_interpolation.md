# `nimblecas.scattered_interpolation` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/scattered_interpolation/scattered_interpolation.cppm`,
`src/scattered_interpolation/scattered_interpolation.cpp`

Interpolation and smoothing of values at scattered points in any number of variables, by radial
functions. The interpolant gives values and gradients. Leaving out one datum at a time estimates its error.

```cpp
import nimblecas.scattered_interpolation;
```

Depends on [`core`](core.md), [`dense_solvers`](dense_solvers.md) and [`spatial_index`](spatial_index.md)
in the interface. Inside, it uses [`statbase`](statbase.md).

For data on a rectangular grid, use [`grid_interpolation`](grid_interpolation.md).

## Kernels

The interpolant is a sum of `c_i K(|x - x_i|)` and a polynomial of the degree given.

| `RadialKernel` | Form | Degree | Note |
|---|---|---|---|
| `thin_plate` | r^2 log r | 1 | The smoothest surface through data in the plane. The default. |
| `cubic` | r^3 | 1 | The natural cubic spline in one variable. |
| `linear` | -r | 0 | No gradient at the data. |
| `multiquadric` | -sqrt(1 + (r / scale)^2) | 0 | Uses `scale`. |
| `inverse_multiquadric` | 1 / sqrt(1 + (r / scale)^2) | 0 | Uses `scale`. |
| `gaussian` | exp(-(r / scale)^2) | 0 | Uses `scale`. |

The kernels of degree 1 need points that are not all on a line, or on a plane for more variables.

## Options

`RadialOptions` has four fields.

| Field | Default | Meaning |
|---|---|---|
| `kernel` | `thin_plate` | The kernel. |
| `scale` | 1.0 | The length of the last three kernels. The larger, the flatter. |
| `smoothing` | 0.0 | Added to the diagonal. 0 meets the data. Larger values smooth them. |
| `neighbours` | 0 | 0: one interpolant through all points, at most 2000. k > 0: each evaluation solves its own system through the k nearest data, at most 200. |

## Functions

| Function | Use it for |
|---|---|
| `RadialInterpolant::make` | Building an interpolant from points, values and `RadialOptions`. |
| `evaluate` | The value at a point. |
| `gradient` | The first partial derivative for each variable at a point. |
| `rounding` | About how much rounding can change a value among the data. |
| `leave_one_out` | For each datum, its value less that of the interpolant through the others. |

## Cost

- `make` without `neighbours` solves one dense symmetric system. Memory grows with the square, and work
  with the cube, of the number of points.
- `evaluate` costs one kernel for each point.
- With `neighbours`, each evaluation solves its own small system.
- `leave_one_out` costs about as much as `make`.

## Errors

| Error | When |
|---|---|
| `domain_error` | No points, or no variables. Points of different dimensions. More than 20 variables. Numbers that are not finite. Options outside their range. Too many points. Data that do not determine the interpolant to working precision: two equal points without smoothing, points on a line for the kernels of degree 1, or a scale much larger than the distances. |
| `domain_error` | `evaluate` with a point of another number of coordinates, or one that is not finite. |
| `undefined_value` | `gradient` at a data point with the kernel `linear`. |
| `domain_error` | `leave_one_out` when the other points do not determine an interpolant. |
| `not_implemented` | `leave_one_out` with `neighbours`. |
| `overflow` | A result that is too large for a double. |

## Limits

- No more than 2000 points in one interpolant.
- The kernels with a scale need a scale that fits the distances of the data. `leave_one_out` helps to choose it.
- Far from the data the value is an extrapolation. No error says so.
- The error against the function behind the data is not known. `leave_one_out` only estimates it.
- `rounding` is 0 with `neighbours`, where it is not known in advance.

## Example

The tests use these eight points and the values sin(x) + y^2 at them. The kernel is `thin_plate`
with the default options.

```cpp
const std::vector<std::vector<double>> points{{0, 0},     {1, 0},   {0, 1},     {1, 1},
                                              {0.4, 0.7}, {2, 0.5}, {0.6, 1.8}, {-1, 0.3}};
std::vector<double> values;
for (const auto& p : points) {
    values.push_back(std::sin(p[0]) + p[1] * p[1]);
}
const auto s = RadialInterpolant::make(points, values, {});
s->evaluate(std::vector{0.3, 0.4});  // 0.536128674433901
s->leave_one_out()->at(4);           // -0.11204834020960652
```

## Tests

`tests/scattered_interpolation_tests.cpp` compares all six kernels, with and without smoothing, with
SciPy's `RBFInterpolator`. It also checks the gradient against differences, `leave_one_out`, the
`neighbours` option, many points, and the refusals listed above.

`tests/fuzz/scattered_interpolation_fuzz.cpp` checks five things. The data are met within `rounding`.
Planes are reproduced. Another unit of length gives the same values. Gradients agree with differences.
`leave_one_out` agrees with interpolants that leave the point out.
