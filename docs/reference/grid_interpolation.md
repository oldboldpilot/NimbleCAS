# `nimblecas.grid_interpolation` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/grid_interpolation/grid_interpolation.cppm`, `src/grid_interpolation/grid_interpolation.cpp`

Interpolation of values on a rectangular grid in one to six variables. The interpolant gives values,
partial derivatives and integrals. Nothing is extrapolated.

```cpp
import nimblecas.grid_interpolation;
```

Depends on [`core`](core.md) in the interface. Inside, it uses [`sparse_solvers`](sparse_solvers.md) and
[`stationary`](stationary.md).

## Choosing a method

| `GridMethod` | Meaning |
|---|---|
| `linear` | Continuous. Straight lines between neighbouring nodes. |
| `cubic` | A cubic spline with no knot next to either end. It has two continuous derivatives. |
| `monotone` | Cubic pieces that rise and fall only where the data do (Fritsch and Carlson). One variable only. |

The interpolant is a tensor product of one-variable interpolants.

## Functions

| Function | Use it for |
|---|---|
| `GridInterpolant::make` | Building an interpolant from `GridAxes`, the values and a `GridMethod`. |
| `axes` | Reading back the nodes. |
| `evaluate` | The value at a point. |
| `derivative` | The partial derivative with the given order for each variable. |
| `gradient` | The first partial derivative for each variable. |
| `integral` | The integral over the box between two points. Each variable with `from` above `to` flips the sign. |

## Types and layout

| Name | Meaning |
|---|---|
| `GridAxes` | `std::vector<std::vector<double>>`. The nodes along each variable: at least two, ascending. |
| `GridMethod` | `linear`, `cubic` or `monotone`. |

The values come in the order in which the last variable changes fastest. There are as many values as
the product of the numbers of nodes, and at most 2^24 of them.

A point must give one coordinate for each variable.
A `derivative` takes one order for each variable, and the orders are not negative.
At a node where the derivative jumps, it is that of the cell after the node, or of the last cell.

## Cost

- `make` with `cubic` keeps one table of derivatives for each subset of the variables. With d variables
  that is 2^d times the memory of the values.
- `evaluate` costs up to 4^d products for `cubic` and 2^d products for `linear`.

## Errors

| Error | When |
|---|---|
| `domain_error` | Wrong numbers of values or variables. Nodes that do not ascend or repeat. Numbers that are not finite. `monotone` with several variables. A point outside the grid. A negative order. An integral that leaves the grid. |
| `overflow` | A slope that is too large for a double, or a result that is too large. |

## Limits

- Nothing is extrapolated. A point outside the grid is refused.
- There is no error estimate. The module does not know the function behind the data.
- `cubic` overshoots near jumps in the data. `monotone` does not.
- `monotone` is for one variable only.
- With `cubic`, two nodes give a line and three nodes give a parabola.
- The module is for data on a rectangular grid. Other data are outside its scope.
- For exact splines of rational data in one variable, see [`splines`](splines.md).

## Example

The one-variable test uses these nodes and values. Its spline gives the values below.

```cpp
const std::vector<double> nodes{0.0, 1.0, 2.5, 3.0, 5.0};
const std::vector<double> values{1.0, 2.0, 0.5, 0.25, 4.0};
const auto spline = GridInterpolant::make({nodes}, values, GridMethod::cubic);
spline->evaluate(std::vector{0.5});                  // 1.8803846153846153
spline->derivative(std::vector{2.7}, std::vector{1});  // -0.577607692307692
spline->integral(std::vector{0.5}, std::vector{4.5});  // 4.395897435897436
```

The two-variable test takes the values of sin(x) exp(y) + x y^2 on the nodes. The last variable,
y, changes fastest in the list. At (1.7, 0.8) the cubic gives 3.1589541354188584.

## Tests

`tests/grid_interpolation_tests.cpp` compares with SciPy: `CubicSpline`, `PchipInterpolator`,
`RectBivariateSpline` and `RegularGridInterpolator`. It also checks polynomials and the refusals listed
above.

`tests/fuzz/grid_interpolation_fuzz.cpp` draws nodes and checks three things. Polynomials of the right
degree are reproduced, with their derivatives and integrals. Derivatives are continuous at the nodes.
Monotone data give a monotone curve.
