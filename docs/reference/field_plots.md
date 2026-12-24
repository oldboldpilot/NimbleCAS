# nimblecas.field_plots

Plots of vector fields in the plane and of functions of a complex variable, with the axes of `nimblecas.plot`. The same input gives the same scene on every platform, as far as the functions plotted do. With `Options::true_shape` directions and angles are seen as they are.

## What is drawn and what is sampled

| | |
| :--- | :--- |
| Guaranteed | A value where the function is not finite is a hole. |
| Heuristic | Arrows stand on a grid of places; stream lines are integrated with steps of 3 pixels. Contour lines are those of a grid of 121 x 121 places. Features between the samples can be missed. |
| Heuristic | Near a pole a scalar field is shown as the largest value of the rest. |

## Limits

| Function | Limit |
| :--- | :--- |
| `convolution_plot` | 16 to 720 columns, streaks of 1 to 100 cells each way |
| `displacement_plot` | 2 to 100 places a side |
| `plane_mesh_plot` | 100000 triangles; the sides are drawn up to 3000 |
| `complex_list_plot` | 64 series, 100000 numbers |
| `complex_array_plot` | 1000 cells a side |
| `conformal_net_plot`, `conformal_map_plot` | 60 lines of each kind |
| `mandelbrot_plot`, `julia_plot` | columns x rows x iterations of 2e8 |

## Types

| Name | Purpose |
| :--- | :--- |
| `Area` | A rectangle: `x0`, `x1`, `y0`, `y1` (default -1 to 1 on each axis). |
| `PlaneField` | A vector field: `u` (to the right) and `v` (up). |
| `FieldLook` | How a field is drawn: `streams` (stream lines, else arrows), `density` (the scalar as colours below them), `coloured` (the scalar as the colour of the arrows or lines), `scalar` (what the colours show; none: `\|f\|`). |
| `ConvolutionOptions` | Noise convolution: `length` (of the streaks each way, in cells of the picture, 1 to 100), `columns` (16 to 720), `seed`, `coloured` (by the scalar, else grey), `scalar`. |
| `PlaneMesh` | Triangles in the plane: `points`, `triangles` (each a list of three point indices), optional `values` (one to a point), optional `displacements` (one to a point). At most 100000 triangles; sides drawn up to 3000. |
| `ComplexSeries` | A label, a list of complex `values` and whether they are `joined`. |
| `ComplexPart` | `real`, `imaginary`, `modulus`, `argument` or `log_modulus`. |
| `IterationOptions` | Settings for iteration plots: `iterations` (1 to 10000), `columns` (16 to 1000). |

## Functions

### Vector fields

| Name | Purpose |
| :--- | :--- |
| `sampled_field2(grid)` | The values of a grid between its points: linear along each axis, NaN outside of it. |
| `sampled_plane_field(u, v)` | A field whose parts are given on two grids. For the plots of lists of vectors. |
| `plane_field_of(f)` | (Re f(z), Im f(z)) at z = x + i y. |
| `field_plot(f, area, look, options)` | A plot of a vector field: arrows or stream lines, with optional density and colours. |
| `convolution_plot(f, area, how, options)` | Noise drawn out along the lines of the field (Cabral and Leedom, 1993): the streaks show the direction everywhere, not its sense. Grey levels are stretched; they have no meaning of their own. |
| `displacement_plot(f, area, scale, n, options)` | The area as a net of n x n places (2 to 100) moved by scale times f, coloured by `\|f\|`, and its border as it was. |
| `plane_mesh_plot(mesh, scale, options)` | Triangles with a value at each corner: each triangle in the colour of the mean of its values. Corners move by scale times their displacement when there are any. |

### Functions of a complex variable

| Name | Purpose |
| :--- | :--- |
| `complex_list_plot(series, unit_circle, options)` | Numbers as points of the plane, with the axes through 0 and, on request, the unit circle. |
| `complex_array_plot(rows, options)` | A cell to each number, the first row at the top, in the colours of `Plot::domain_colouring`. At most 1000 a side. |
| `complex_contour_plot(f, area, part, levels, filled, options)` | Lines or bands of equal real part, modulus, etc. No levels: chosen as ticks. The lines of an argument leave out the jump from -π to π. |
| `conformal_net_plot(f, area, lines, options)` | The lines of equal real and of equal imaginary part, which cross at right angles where f is analytic and f' is not 0: the picture of f as a map. |
| `conformal_map_plot(f, area, n, options)` | The images of the lines Re z = c and Im z = c of the area, n (2 to 60) of each. |
| `complex_region_plot(inside, area, options)` | A plot of the region where `inside(z)` is true. |
| `re_im_plot(f, a, b, options)` | The real and the imaginary part of a complex curve over a real variable. |
| `abs_arg_plot(f, a, b, options)` | The modulus over a real variable, the area below in the colour of the argument. |

### Iterated maps

| Name | Purpose |
| :--- | :--- |
| `mandelbrot_plot(area, how, options)` | The colour tells after how many steps of z -> z^2 + c a point is shown to leave, black that it was not (within the given steps; near the border that is no proof). By the verdicts of `nimblecas.fractals`. columns x rows x iterations is at most 2e8. |
| `julia_plot(c, area, how, options)` | The same for the Julia set of z -> z^2 + c. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | An empty function or data, a range that is empty or beyond 1e300, data of mismatched count, or an unknown colour map. |
| `not_implemented` | Beyond the limits given above. |

## Examples

This example plots a vector field with stream lines:

```cpp
import nimblecas.plot;

using namespace nimblecas::field_plots;
const PlaneField vortex{
    [](double x, double y) { return -y / (0.2 + x * x + y * y); },
    [](double x, double y) { return x / (0.2 + x * x + y * y); }
};
plot::Options options;
options.title = "Vortex";
const auto scene = field_plot(vortex, {-3, 3, -2, 2}, {.streams = true}, options);
```

This example plots the Mandelbrot set:

```cpp
using namespace nimblecas::field_plots;
plot::Options options;
options.title = "Mandelbrot set";
const auto scene = mandelbrot_plot(
    {-2.2, 0.8, -1.25, 1.25},
    {.iterations = 256},
    options
);
```

## See also

- [`nimblecas.plot`](plot.md)
- [`nimblecas.charts`](charts.md)
- [`nimblecas.graphics`](graphics.md)
- [Documentation hub](../Index.md)
