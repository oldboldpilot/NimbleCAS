# nimblecas.plot

Charts and function plots, made as `graphics::Scene` values and so available as SVG, PNG, PDF and
TikZ through [`nimblecas.graphics`](graphics.md). The same input gives the same scene on every
platform, and every label of a plot lies inside the page.

A `Plot` collects layers over one pair of axes. Pie and polar plots have functions of their own. Plots
in space are in [`nimblecas.space_plot`](space_plot.md). A `Grid` is a table of values sampled on a rectangle.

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

### Constants and types

| Name | Purpose |
| :--- | :--- |
| `kMaxData` | 200000: the most points in one series or one histogram or box data set. |
| `kMaxGrid` | 401: the most points along a side of a `Grid` in a plot, and in `sample_grid` and `contour_lines`. |
| `kMaxLayers` | 64: the most layers in one `Plot`. |
| `kMaxPieces` | 2000: the most pieces one curve may break into. |
| `Function`, `Field`, `ComplexFunction` | `std::function` of one real variable, of two real variables, and of one complex variable. |
| `Points` | A list of `graphics::Point`. |
| `Tick` | A tick: its `value` and its `label` text. |
| `ScaleKind` | An axis scale: `linear`, `logarithmic` or `date` (days since 1970-01-01). |
| `Bins` | The `edges` (one more than the counts) and the `counts` of a histogram. |
| `BinRule` | How many bins a histogram gets: `sturges`, `scott`, `freedman_diaconis`, `square_root` or `count`. |
| `BoxStats` | The `low`, `first_quartile`, `median`, `third_quartile` and `high` values, and the sorted `outliers`. |
| `SampleOptions` | `initial` (intervals, 2 to 5000, default 200), `depth` (halvings of one interval, at most 16, default 9) and `exclusions` (points never joined across, at most 1000). |
| `Grid` | A table with the range `x0`..`x1`, `y0`..`y1`, the `columns` and `rows` of points, and `values` read row by row from `y0`. Its methods `at(column, row)`, `x(column)` and `y(row)` read it. |
| `Segment` | Two points, the ends of one line piece of a contour. |
| `Options` | The page `width` and `height` (default 640 by 480), `title`, `x_label`, `y_label`, `x_scale`, `y_scale`, optional limits `x_min`, `x_max`, `y_min`, `y_max`, `dark`, `grid` (default true), `colormap` (default `viridis`), `x_ticks`, `y_ticks` (none: chosen from the range, or the names of the bars; those given here have no grid lines), `axes` (false: neither frame nor ticks nor grid, default true), `true_shape` (false: default; true: a unit is equally long on both axes, which must then be linear), `left_margin` (at least so many pixels to the left of the axes, so that several plots align). |
| `Mark` | The shape of a series: `line`, `scatter`, `area`, `stem` or `step`. |
| `XyLayer`, `BarLayer`, `HistogramLayer`, `SpreadLayer`, `ErrorLayer` | Layers of data: points, bars, a histogram, box or violin plots, error bars. |
| `FunctionLayer`, `CurveLayer`, `ImplicitLayer`, `RegionLayer` | Layers of functions: a graph, a parametric curve, an implicit curve, a region. |
| `HeatLayer`, `ContourLayer`, `FieldLayer`, `DomainLayer` | Layers of grids and fields: a heat map, contours, vector or stream fields, domain colouring. |
| `FieldLayer` | Fields `u` and `v`, range `x0`, `x1`, `y0`, `y1`, `stream` (stream lines or arrows), optional `color`, `color_by` (what the colour map shows; none: one colour). |
| `DataPolygon`, `DataDisc`, `DataText`, `DataImage` | Shapes at places in the coordinates of the data: a polygon or line, a disc, a text, an image on linear axes. Sizes, widths and shifts are in pixels. |
| `DataCross` | Two diagonal strokes at a point in the coordinates of the data. |
| `DataShape` | A variant of `DataPolygon`, `DataDisc`, `DataCross`, `DataText` or `DataImage`. |
| `ShapeLayer` | A list of `shapes`, drawn in their order, with texts above all layers; the entries of the `legend`, optional `values` (the range of a colour bar), `tight` (the axes end where the shapes do). For charts that have no layer here. |
| `Note` | A text note at `(x, y)`. |
| `Layer` | A variant of the layer types above. |
| `Plot` | Collects layers and renders them. |
| `Plot(options)` | A plot with the given `Options`. |
| `Plot::line`, `scatter`, `area`, `stem`, `step` | Each adds a series of points `xs`, `ys`, with an optional `label`. Each returns the plot, so calls can be chained. |
| `Plot::bars(values, names, label)` | Bars at 1, 2, and so on, named by `names`, or by their numbers when `names` is empty. |
| `Plot::histogram(values, rule, bins, label)` | A histogram of `values` with the given bin rule and bin count. |
| `Plot::box(groups, names)` | Box plots, one per group. |
| `Plot::violin(groups, names)` | Violin plots, one per group. |
| `Plot::error_bars(xs, ys, errors, label)` | Points `(xs[i], ys[i])`, each with its error value `errors[i]`. |
| `Plot::function(f, a, b, label, exclusions)` | The graph of `f` over `[a, b]`, not joined across the listed `exclusions`. |
| `Plot::parametric(x, y, t0, t1, label)` | The curve (x(t), y(t)) for `t` from `t0` to `t1`. |
| `Plot::implicit(f, x0, x1, y0, y1, label, points)` | The curve `f(x, y) = 0` on a grid of `points` a side (default 161). |
| `Plot::region(inside, x0, x1, y0, y1)` | Shades the points for which `inside(x, y)` is true. |
| `Plot::heat_map(grid)` | Colours a `Grid` by value. A density plot of a function is its heat map. |
| `Plot::contour(grid, levels)` | Contour lines of a `Grid`, at `levels` or at chosen ticks when `levels` is empty. |
| `Plot::filled_contour(grid, levels)` | Like `contour`, with the bands between levels filled. |
| `Plot::vector_field(u, v, x0, x1, y0, y1)` | Arrows of the field `(u, v)` on a rectangle. |
| `Plot::streamlines(u, v, x0, x1, y0, y1)` | Curves that follow the field `(u, v)`. |
| `Plot::domain_colouring(f, x0, x1, y0, y1)` | Colours each point of the rectangle by the complex value of `f` there. |
| `Plot::field(layer)` | A field layer with optional colour, or colours for values of `color_by`. |
| `Plot::shapes(layer)` | A shape layer for custom drawing. |
| `Plot::annotate(x, y, text)` | A text note at `(x, y)`. |
| `Plot::render()` | The `Scene` of the plot, or an error. |
| `pie_chart(values, names, options)` | A pie chart. Slices run clockwise from the top, with percentages and a legend. |
| `polar_plot(r, t0, t1, options)` | The curve `r = f(theta)` for `theta` from `t0` to `t1`. A negative `r` points the other way. |
| `blank_page(options)` | An empty page with its title. domain_error for a side outside of 80 to 4096, or 60 to 4096 in height. |
| `PolarPage` | A circular grid: `scene`, `centre` (point), `radius` (of the rim in pixels), `outer` (the value at the rim, a round number at least `reach`). Method: `at(angle, r)` returns where a point projects to on the page. |
| `polar_page(reach, options)` | A circular grid with angles on a page. The angle turns counterclockwise from the right. domain_error unless 0 < reach <= 1e280, and for a page that is too small. |
| `Theme` | A colour scheme: `background`, `ink` and `faint` colours. |
| `theme(dark)` | A theme for a dark or light background. |
| `put_label(scene, text)` | Adds a label to a scene, cut to fit the page. |
| `short_number(v, digits)` | A number for a label with 1 to 17 significant digits (default 4). |
| `LegendEntry` | A legend entry with a `label` and a `color`. |
| `legend_width(entries, page)` | The width a legend takes on a page of the given width. |
| `draw_legend(scene, entries, room, ink)` | A column of names with their colours, as many as there is room for. |
| `color_bar_ticks(lo, hi, height)` | The ticks of a colour bar from lo < hi for a height in pixels. |
| `color_bar_width(ticks, page)` | The width the bar takes with the given ticks. |
| `draw_color_bar(scene, map, lo, hi, ticks, corner, height, ink)` | A colour bar 12 pixels wide. |
| `plot_grid(scenes, columns)` | Puts scenes in rows of `columns`, each cell as large as the largest scene. |
| `linear_ticks(lo, hi, target)` | Tick values with steps of 1, 2, 2.5 or 5 times a power of ten. The first tick is at or below `lo`, the last at or above `hi`. `target` (default 6) is the about number of ticks, from 2 to 100. Refused unless `lo < hi`, both are at most 1e300 in magnitude, and they differ by at least 1e-9 of the larger magnitude (and by at least 1e-300). |
| `log_ticks(lo, hi, target)` | Powers of ten covering `[lo, hi]`, thinned to about `target` (2 to 100). Within less than one decade the ticks are the positive linear ones. Refused unless `lo < hi` and both lie in [1e-300, 1e300]. |
| `date_ticks(lo, hi, target)` | Calendar ticks inside `[lo, hi]` for values in days since 1970-01-01: years, months, days, hours or minutes. Refused for a span under one minute, or for dates outside the years -9999 to 9999. |
| `day_number(date)` | The days since 1970-01-01 at `"2026-12-23"`, `"2026-12-23 18:30"` or `"2026-12-23 18:30:15"`, for an axis of dates. `domain_error` for a day that is none, `syntax_error` for other text. |
| `day_numbers(dates)` | The same for a list of dates. |
| `colormap(name, t)` | The colour at `t` (clamped to 0 to 1) of the named map: `viridis`, `magma`, `inferno`, `plasma`, `rdbu` (diverging), `gray` or `hsv` (cyclic). |
| `domain_color(value)` | The colour for domain colouring: hue for the argument, brightness rising through each doubling of the modulus, dark near 0 and pale for large values; grey for what is not finite. |
| `series_color(index)` | The colour of the series with that index, from the Okabe-Ito palette, repeating. |
| `histogram_bins(values, rule, bins)` | Bins of equal width from the least to the greatest finite value. Each bin holds its lower edge; the last also its upper. |
| `box_stats(values)` | Quartiles by linear interpolation between order statistics, and the outliers. |
| `sample_function(f, a, b, options)` | The graph of `f` over `[a, b]` as pieces that may be drawn as polylines. |
| `sample_grid(f, x0, x1, y0, y1, columns, rows)` | The values of `f` at `columns` by `rows` points of a rectangle. |
| `contour_lines(grid, level)` | Marching squares: the line pieces where the grid crosses `level`. A value that differs from the level by rounding alone (1e-12 of the differences to the points around it) counts as on it, so the lines do not depend on the last bits. A piece without length is left out. |

Binning rules: Sturges gives `ceil(log2 n) + 1` bins. Scott gives a width of `3.49 s n^(-1/3)`.
Freedman-Diaconis gives a width of `2 IQR n^(-1/3)`, where IQR is the interquartile range (the
distance between the first and third quartiles). The square-root rule gives `ceil(sqrt n)` bins.
`count` gives the number you pass. A width of zero gives Sturges' number. At most 1000 bins.

Box plot rule: `low` is the lowest value within 1.5 IQR below the first quartile; `high` is the
highest value within 1.5 IQR above the third quartile. Values beyond them are outliers.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Data of mismatched or empty length. A value that is not finite or has a magnitude above 1e300. A datum that is not positive on a logarithmic axis. An empty range. An unknown colour map name. A page too small for its labels. A second bar layer in one plot, or bars on a logarithmic axis. A value of a pie that is negative or not finite, or a total of zero. An interval `a` not below `b`. A `Grid` with fewer than 2 points a side. |
| `not_implemented` | More than `kMaxData` points; more than `kMaxLayers` layers; more than 2000 categories; a grid over `kMaxGrid` in a plot, `sample_grid` or `contour_lines`; a `plot_grid` wider or taller than 4096 pixels; more than 1000 pie slices; or a curve that sampling breaks into more than `kMaxPieces` pieces (it oscillates too fast to be drawn). |

`histogram_bins` with `BinRule::count` refuses 0 bins or more than 1000 with `domain_error`. A
`pie_chart` with more than 1000 slices is `not_implemented`.

## Example

This is the test `poles_jumps_and_exclusions_are_breaks` in `tests/plot_tests.cpp`. Sampling `1/x`
over `[-1, 1]` gives pieces that never cross the pole at 0, so every piece has one sign.

```cpp
const auto pole = sample_function([](double x) { return 1.0 / x; }, -1, 1);
// pole is a list of pieces. Every piece of 1/x has the same sign, so none crosses x = 0.
```

## See also

- [`nimblecas.charts`](charts.md)
- [`nimblecas.field_plots`](field_plots.md)
- [`nimblecas.space_plot`](space_plot.md)
- [`nimblecas.graphics`](graphics.md)
- [Documentation hub](../Index.md)
