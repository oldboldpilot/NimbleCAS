# nimblecas.plot

Charts and function plots, made as `graphics::Scene` values and so available as SVG, PNG, PDF and
TikZ through [`nimblecas.graphics`](graphics.md). The same input gives the same scene on every
platform, and every label of a plot lies inside the page.

A `Plot` collects layers over one pair of axes; pie, polar, surface and isosurface plots have
functions of their own.

## What is guaranteed and what is not

| | |
| :--- | :--- |
| Guaranteed | A value that is not finite is a gap. A listed exclusion is never joined across. |
| Heuristic | Poles and jumps that are not listed are found by sampling: a step that does not shrink when its interval is halved is a break. A jump under 2% of the visible range is joined; a feature narrower than the first sampling step can be missed. |
| Heuristic | The automatic y range of a function leaves out extreme values near poles; set `y_min` and `y_max` to choose. |
| Of the grid | Contours, filled bands, implicit curves and surfaces show the sampled grid, not the function behind it. An implicit curve drops a sign change where the function is larger than at the grid points, as at a pole. |
| Surfaces | Drawn back to front: exact for a height field; within one cube of an isosurface a heuristic. |
| Colour | `viridis`, `magma`, `inferno` and `plasma` are perceptually uniform; the hue circle of domain colouring is not. |

## API

| Name | Purpose |
| :--- | :--- |
| `Plot::line`, `scatter`, `area`, `stem`, `step`, `error_bars` | Data series. |
| `Plot::bars`, `histogram`, `box`, `violin` | Statistical charts. |
| `Plot::function`, `parametric`, `implicit`, `region` | Curves and regions. |
| `Plot::heat_map`, `contour`, `filled_contour` | A `Grid` of values. A density plot of a function is its heat map. |
| `Plot::vector_field`, `streamlines` | Vector fields; streamlines with a field of a differential equation are its phase portrait. |
| `Plot::domain_colouring`, `annotate`, `render` | Complex functions, notes, the scene. |
| `pie_chart`, `polar_plot`, `surface_plot`, `isosurface_plot`, `plot_grid` | Plots with their own axes, and grids of plots. |
| `linear_ticks`, `log_ticks`, `date_ticks` | Tick positions and labels. Linear ticks cover the range, are evenly spaced and read back as their values. |
| `colormap`, `series_color` | Colours. |
| `histogram_bins`, `box_stats` | The statistics behind the charts, with their rules. |
| `sample_function`, `sample_grid`, `contour_lines` | Sampling and marching squares. |

Binning rules (`BinRule`): Sturges `ceil(log2 n) + 1` bins; Scott width `3.49 s n^(-1/3)`;
Freedman-Diaconis width `2 IQR n^(-1/3)`; square root `ceil(sqrt n)`; or a count. Bins hold their
lower edge, the last also its upper.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Data of mismatched or empty length, a magnitude above 1e300, a datum that is not positive on a logarithmic axis, an empty range, an unknown colour map, a page too small for its labels. |
| `not_implemented` | More than `kMaxData` points, `kMaxLayers` layers, a grid over `kMaxGrid` (201 for filled contours, `kMaxSurfaceGrid` for surfaces), over 64 cubes a side, or a curve that sampling breaks into more than `kMaxPieces` pieces (it oscillates too fast to be drawn). |

## Example

```cpp
const auto scene = Plot({.title = "poles and jumps are breaks"})
                       .function([](double x) { return 1.0 / (x - 1.0); }, -3, 4, "1/(x-1)")
                       .function([](double x) { return std::floor(x); }, -3, 4, "floor")
                       .render();
const auto png = graphics::to_png(*scene);
```

Not implemented: animation.

## See also

- [`nimblecas.graphics`](graphics.md)
- [Documentation hub](../Index.md)
