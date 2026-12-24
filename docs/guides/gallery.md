# A gallery of figures

Every plot, chart and diagram of NimbleCAS can be called from text: from the cells of an executable document such as this
one, from the tool `evaluate` of the [MCP server](../reference/mcp.md), and with `standard_library().evaluate(...)`. This page is itself
such a document. The test `gallery_tests` runs it, looks at each figure, and fails when a figure function is not in it.

## How to call them

A function is called as `module.name(arguments)`. After the arguments in their order come those by name:

```nimblecas
plot.function(sin(x)/x, -20, 20, title = "sin(x)/x", x_label = "x", y_range = [-0.5, 1.2])
```

- Every parameter with a default can be given by its name: `bins = 12`. So can the options of the page: `title`, `x_label`, `width`,
  `height`, `dark = true`, `colormap = plasma`, `x_scale = logarithmic`, `x_ticks = [[0, "low"], [1, "high"]]`, `true_shape = true` and the others of
  [`plot::Options`](../reference/plot.md), [`space_plot::Options3`](../reference/space_plot.md) and `diagram::Options`.
- `x_range = [a, b]` stands for `x_min = a, x_max = b`; `y_range`, `z_range`, `color_range` and `omega_range` likewise.
- A choice is a word: `layout = stacked`. A colour is a name, `"#1f77b4"` or `[31, 119, 180]`.
- A point is `[x, y]` or `[x, y, z]`. A struct is a list of its members in their order, or a record: `{label: "north", values: [3, 5]}`.
- The options of a part that is a struct can be given as a record: `camera = {azimuth: 30, elevation: 60}`, `look = {width: 3}`.
- A function is an expression. One variable may have any name; two are `x, y` (or `u, v`, `theta, phi`, `s, t`), three are `x, y, z`, and a complex
  one is `z`, with `i` for the imaginary unit. A curve or a surface in space is a list of three expressions. A condition is text:
  `"x^2 + y^2 < 1 and x > 0"`.
- A wrong name or a wrong argument gives an error that says what is needed.
- A line that leaves a bracket open goes on in the next ones.

The figures of `plot` and `space_plot` are layers: each can stand alone, and `draw.overlay` puts several on one page. Options given to it count
before those of the figures.

```nimblecas
points = plot.scatter([0, 1, 2, 3, 4], [0.1, 0.8, 0.95, 0.2, -0.7], label = "measured")
curve = plot.function(sin(x), 0, 4.5, label = "sin(x)")
draw.overlay([points, curve], title = "one page, two layers")
```

Some data for the figures below:

```nimblecas
a = [-0.26, 0.51, -0.23, -0.32, -0.93, -0.21, 1.11, 0.42, 1.04, 0.25, 0.39, 0.19, -1.67, 0.86, 0.51, 0.5, -1.69, -1.74, -0.89, -0.47, 0.31, -0.05, 0.52, -0.64, 0.31, 0.39, -0.66, 1.72, 0.56, 1.2, -0.62, -0.74, -0.34, -0.11, 0.63, 0.25, -0.45, -0.96, -0.52, 1.22, -0.81, 0.24, 0.43, -1.49, 0.05, 1.31, -2.01, -0.32, -0.11, -0.82, 0.5, -0.06, -1.46, 0.83, 0.67, 0.95, 1.44, 0.36, 0.12, -1.3]
b = [1.28, 0.88, 0.55, -0.07, -0.24, 0.5, 2.57, -0.17, 0.6, 1.32, 2.25, 1.52, -1.33, -0.25, 1.55, 0.78, -0.8, 0.64, 1.24, 0.83, 1.36, 1.28, 2.43, 1.05, 1.55, 1.62, -0.49, 2.93, 2, 2.09, -0.75, 0.11, 1.38, -0.33, 1.25, 1.86, -0.19, 1.55, 1.07, 1.63, 0.74, 1.6, 1.34, 0.91, 0.57, 1.49, 0.52, 0.83, 0.32, 1.17, 2.32, 0.65, -0.84, 1.4, 1.3, 1.36, 2.85, 0.5, 1.95, -0.67]
wave = [-0.28, 0.7, 1.24, 1.3, 1.03, 0.65, 0.19, -0.15, -0.82, -0.88, -0.76, -0.71, -0.01, 0.41, 1.36, 1.05, 0.84, 0.67, 0.41, 0.25, -0.66, -0.74, -0.36, -1.77, -0.93, 0.02, 0.56, 0.89, 0.84, 1.16, 0.75, 0.02, 0.56, -0.59, -1.16, -1.01, -0.83, -0.36, -0.8, 0.44, 1.27, 0.59, 0.81, 0.81, 0.29, 0.03, -1.44, -1.12, -1.02, -0.37, 0.25, -0.58, 1.14, 0.47, 1.2, 0.18, 0.33, 0.19, -0.72, -0.87]
cloud = [[-1.89, -0.88, -0.21], [-0.96, 0.77, -0.83], [1.83, -0.21, 0.79], [1.75, 1.95, 0.98], [1.82, -0.54, 0.91], [-1.12, -1.09, 0.18], [-1.21, -1.18, -0.2], [0.5, 1.6, -0.04], [1.36, -0.08, 0.53], [0.61, 1.2, -0.04], [-1.66, 0.64, -1.07], [1.64, 1.13, 0.86], [1, -0.09, 0.55], [-1.29, 1.16, -1.13], [-0.67, 1.2, -0.61], [1.89, -0.42, 0.88], [-0.39, 1.79, -0.81], [0.9, -1.32, 0.61], [-1.49, -1.4, 0.1], [1.62, 1.23, 0.95], [-1.42, 1.31, -1.5], [1.92, 0.63, 1.03], [-0.6, 0.19, -0.39], [-1.48, -1.94, 0.68], [1.88, 0.6, 1.11], [0.11, 1.73, -0.2], [-0.26, 1.49, -0.39], [1.3, -1.16, 0.55], [-0.99, -0.83, -0.05], [-1.04, 0.35, -0.43], [-0.96, -0.32, -0.12], [-1.48, 1.64, -1.93], [-0.58, -0.17, -0.45], [0.33, 1.62, -0.25], [-0.32, 1.67, -1.02], [0.01, 0.13, -0.19], [0.09, -1.93, 0.33], [-0.24, -1.27, 0.42], [-1.98, 1.2, -1.66], [-1.31, -0.11, -0.36]]
```

## Curves and points

```nimblecas
draw.plot(exp(-x^2), x, -3, 3, title = "one function")
```

```nimblecas
draw.plot([sin(x), cos(x), sin(x)*cos(x)], x, 0, 2*pi, title = "several functions")
```

```nimblecas
draw.log_log_plot(x^2/(1 + x^3), x, 0.01, 100, title = "logarithmic axes")
```

```nimblecas
draw.parametric_plot(cos(3*t), sin(2*t), t, 0, 2*pi, title = "a curve of Lissajous", true_shape = true)
```

```nimblecas
draw.polar_curve_plot(1 + cos(t), t, 0, 2*pi, title = "a cardioid")
```

```nimblecas
draw.line_plot([1, 2, 3, 4], [1, 4, 2, 5], title = "a line")
```

```nimblecas
draw.scatter_plot(a, b, title = "points")
```

```nimblecas
plot.line([1, 2, 3, 4, 5], [2, 3, 5, 4, 6], label = "price", title = "a line with a name", y_label = "euro")
```

```nimblecas
plot.scatter(a, b, title = "points", grid = false)
```

```nimblecas
plot.area([0, 1, 2, 3, 4], [1, 3, 2, 4, 3], title = "an area")
```

```nimblecas
plot.stem([0, 1, 2, 3, 4, 5], [1, -0.7, 0.5, -0.35, 0.25, -0.17], title = "stems")
```

```nimblecas
plot.step([0, 1, 2, 3, 4], [1, 3, 2, 4, 3], title = "steps")
```

```nimblecas
plot.error_bars([1, 2, 3, 4], [2.1, 3.9, 6.2, 7.8], [0.3, 0.4, 0.3, 0.5], title = "errors")
```

```nimblecas
plot.parametric(t*cos(t), t*sin(t), 0, 20, title = "a spiral", true_shape = true)
```

```nimblecas
plot.polar_plot(sin(4*t), 0, 2*pi, title = "a rose")
```

```nimblecas
plot.implicit(x^3 - 3*x - y^2 + 1, -3, 3, -4, 4, label = "y^2 = x^3 - 3x + 1", title = "an implicit curve")
```

```nimblecas
draw.implicit_plot(x^4 + y^4 - 4*x*y, x, -2, 2, y, -2, 2, title = "f(x, y) = 0")
```

```nimblecas
plot.region("x^2 + y^2 < 4 and y > x or (x - 1)^2 + (y + 1)^2 < 0.3", -2.5, 2.5, -2.5, 2.5, title = "a region")
```

```nimblecas
draw.overlay([plot.function(x^2, -2, 2), plot.annotate(0, 0, "the lowest point")], title = "a note")
```

```nimblecas
draw.overlay([plot.shapes(charts.band_layer([0, 1, 2, 3], [0, 0.5, 0.2, 0.8], [1, 1.6, 1.4, 2], lightblue, label = "between")),
              plot.line([0, 1, 2, 3], [0.5, 1, 0.9, 1.5], label = "middle")], title = "a band")
```

## Fields in the plane

```nimblecas
draw.contour_plot(sin(x)*cos(y), x, 0, 6, y, 0, 6, title = "contours")
```

```nimblecas
draw.filled_contour_plot(sin(x)*cos(y), x, 0, 6, y, 0, 6, title = "bands")
```

```nimblecas
draw.density_plot(sin(x*y), x, -3, 3, y, -3, 3, title = "a density", colormap = magma)
```

```nimblecas
table = plot.sample_grid(x^2 - y^2, -1, 1, -1, 1, columns = 41, rows = 41)
draw.overlay([plot.filled_contour(table), plot.contour(table, levels = [0])], title = "a saddle and its level 0")
```

```nimblecas
plot.heat_map(plot.sample_grid(exp(-x^2 - y^2), -2, 2, -2, 2, columns = 30, rows = 30), title = "a table of values")
```

```nimblecas
draw.vector_field_plot(-y, x, x, -2, 2, y, -2, 2, title = "a rotation")
```

```nimblecas
draw.phase_portrait(y, -sin(x) - y/5, x, -7, 7, y, -3, 3, title = "a pendulum with friction")
```

```nimblecas
plot.vector_field(1, sin(x), 0, 6, -2, 2, title = "arrows")
```

```nimblecas
plot.streamlines(y, x - x^3, -2, 2, -1.5, 1.5, title = "stream lines")
```

```nimblecas
plot.field({u: -y, v: x, x0: -2, x1: 2, y0: -2, y1: 2, stream: true, color_by: x^2 + y^2}, title = "colours along the lines")
```

```nimblecas
field_plots.field_plot([y, -x], [-2, 2, -2, 2], streams = true, density = true, title = "stream lines on the speed")
```

```nimblecas
field_plots.convolution_plot([x, -y], [-1, 1, -1, 1], columns = 200, title = "streaks")
```

```nimblecas
field_plots.displacement_plot([y^2/3, sin(2*x)/5], [0, 3, -1, 1], title = "a moved net")
```

```nimblecas
field_plots.plane_mesh_plot({points: [[0, 0], [2, 0], [2, 1], [0, 1], [1, 0.5]], triangles: [[0, 1, 4], [1, 2, 4], [2, 3, 4], [3, 0, 4]],
                             values: [0, 1, 2, 1, 3]}, title = "values on triangles", true_shape = true)
```

## Complex numbers

```nimblecas
draw.domain_plot((z^2 - 1)/(z^2 + 1), z, -2, 2, -2, 2, title = "domain colouring")
```

```nimblecas
plot.domain_colouring(sin(z), -4, 4, -3, 3, title = "sin z")
```

```nimblecas
field_plots.complex_list_plot([{label: "z^5 = 1", values: [1, [0.309, 0.951], [-0.809, 0.588], [-0.809, -0.588], [0.309, -0.951]], joined: true}],
                              unit_circle = true, title = "roots of unity", true_shape = true)
```

```nimblecas
field_plots.complex_array_plot([[[-1, 1], [0, 1], [1, 1]], [-1, 0, 1], [[-1, -1], [0, -1], [1, -1]]], title = "a table of complex numbers")
```

```nimblecas
field_plots.complex_contour_plot(z^3 - 1, [-2, 2, -2, 2], part = argument, levels = [-3, -2, -1, 0, 1, 2, 3], title = "lines of the argument")
```

```nimblecas
field_plots.conformal_net_plot(z + 1/z, [-3, 3, -3, 3], title = "flow round a cylinder")
```

```nimblecas
field_plots.conformal_map_plot(exp(z), [-1, 1, -2.5, 2.5], title = "a net under exp", true_shape = true)
```

```nimblecas
field_plots.complex_region_plot("abs(z^2 - 1) < 1", [-2, 2, -1, 1], title = "a lemniscate")
```

```nimblecas
field_plots.re_im_plot(exp(i*x), 0, 10, title = "real and imaginary part")
```

```nimblecas
field_plots.abs_arg_plot(exp(-x/10 + 2*i*x) + 0.3, 0, 12, title = "modulus, coloured by the argument")
```

```nimblecas
field_plots.mandelbrot_plot(iterations = 150, title = "Mandelbrot's set", true_shape = true)
```

```nimblecas
field_plots.julia_plot([-0.8, 0.156], iterations = 150, title = "a set of Julia", colormap = magma, true_shape = true)
```

## Charts

```nimblecas
sales = [["north", [3, 5, 2, 4]], ["south", [4, 1, 3, 2]], ["east", [1, 2, 2.5, 3]]]
seasons = ["spring", "summer", "autumn", "winter"]
charts.bar_groups(sales, seasons, layout = stacked, numbers = true, title = "bars upon each other")
```

```nimblecas
draw.bar_chart([3, 7, 5], ["a", "b", "c"], title = "bars")
```

```nimblecas
plot.bars([3, 7, 5], names = ["a", "b", "c"], label = "count", title = "bars as a layer")
```

```nimblecas
charts.paired_bars(["women", [5, 7, 6, 3]], ["men", [6, 7, 4, 2]], ["0-19", "20-39", "40-64", "65+"], title = "pairs of bars")
```

```nimblecas
charts.rectangle_chart([[2, 3], [1, 5], [3, 2]], ["a", "b", "c"], title = "widths and heights")
```

```nimblecas
charts.waterfall_chart([5, 3, -4, 2, -7], ["sales", "rent", "tax", "gift", "loss"], title = "how a sum comes about")
```

```nimblecas
charts.pareto_chart([8, 40, 22, 5, 15], ["dents", "cracks", "dust", "other", "colour"], title = "shares and their sums")
```

```nimblecas
charts.funnel_chart([1000, 640, 310, 120], ["visits", "carts", "orders", "returns"], title = "stages")
```

```nimblecas
charts.bubble_chart([["first", [[1, 2], [3, 1], [4, 4]], [3, 9, 5]], ["second", [[2, 3], [5, 2]], [7, 2]]], title = "bubbles")
```

```nimblecas
draw.pie_plot([40, 25, 20, 15], ["rent", "food", "travel", "books"], title = "shares")
```

```nimblecas
plot.pie_chart([40, 25, 20, 15], names = ["rent", "food", "travel", "books"], title = "a pie", dark = true)
```

```nimblecas
charts.sector_chart([[3, 1], [2, 1.4], [4, 0.8]], ["a", "b", "c"], inner = 0.4, title = "angles and radii")
```

```nimblecas
charts.rose_chart(a, sectors = 12, title = "directions")
```

```nimblecas
charts.radar_chart([["Ada", [4, 2, 5, 5, 1]], ["Bo", [2, 5, 3, 1, 4]]], ["speed", "strength", "patience", "wit", "luck"], title = "over axes from a centre")
```

```nimblecas
charts.parallel_axes_plot([[1, 5, 2], [2, 3, 4], [3, 1, 3], [1.5, 4, 5]], ["length", "width", "mass"], groups = [0, 0, 1, 1], title = "parallel axes")
```

```nimblecas
charts.ternary_plot([{label: "samples", parts: [[1, 1, 1], [3, 1, 1], [1, 4, 2], [1, 1, 5]]}], ["sand", "silt", "clay"], title = "three parts of a whole")
```

```nimblecas
charts.stacked_areas([0, 1, 2, 3, 4], [["a", [1, 2, 3, 2, 1]], ["b", [2, 1, 1, 2, 3]], ["c", [1, 1, 2, 1, 1]]], base = centred, title = "about a middle line")
```

```nimblecas
charts.word_cloud([["matrix", 10], ["integral", 8], ["series", 7], ["group", 6], ["limit", 5], ["prime", 4], ["graph", 4], ["field", 3], ["knot", 2]], title = "words by their weight")
```

```nimblecas
draw.treemap_plot([6, 4, 3, 2, 1], ["a", "b", "c", "d", "e"], title = "areas as values")
```

## Samples

```nimblecas
draw.histogram_plot(a, title = "a histogram")
```

```nimblecas
plot.histogram(a, bins = 12, rule = count, label = "a", title = "twelve bins")
```

```nimblecas
draw.box_plot([a, b, wave], title = "boxes")
```

```nimblecas
plot.box([a, b], names = ["first", "second"], title = "boxes with names")
```

```nimblecas
plot.violin([a, b], names = ["first", "second"], title = "violins")
```

```nimblecas
charts.paired_histogram(["first", a], ["second", b], bins = 12, title = "two samples back to back")
```

```nimblecas
charts.paired_smooth_histogram(["first", a], ["second", b], title = "two densities back to back")
```

```nimblecas
charts.smooth_histogram([["first", a], ["second", b]], title = "smooth densities")
```

```nimblecas
charts.scatter_matrix([["a", a], ["b", b], ["wave", wave]], title = "every pair")
```

```nimblecas
charts.fit_chart(a, b, degree = 1, title = "points and their least squares")
```

```nimblecas
charts.quantile_plot(a, title = "quantiles against the normal ones")
```

```nimblecas
charts.probability_plot(a, title = "probabilities")
```

```nimblecas
charts.cumulative_plot(a, confidence = 0.9, title = "parts of the sample, with their band")
```

```nimblecas
charts.density_histogram(a, b, columns = 12, rows = 10, title = "counts in cells")
```

```nimblecas
charts.hexagon_histogram(a, b, across = 10, title = "counts in hexagons")
```

```nimblecas
charts.lag_plot(wave, lag = 1, title = "each value against the next")
```

```nimblecas
charts.correlogram(wave, lags = 24, title = "autocorrelation")
```

```nimblecas
merges = multivariate.hierarchical_clustering([[0, 0], [0.2, 0.1], [2, 2], [2.1, 1.8], [4, 0], [4.2, 0.3]], average)
charts.dendrogram_chart(merges, ["a", "b", "c", "d", "e", "f"], title = "a tree of clusters")
```

```nimblecas
charts.matrix_plot([[1, 0.6, -0.2], [0.6, 1, 0.1], [-0.2, 0.1, 1]], numbers = true, title = "correlations", colormap = rdbu)
```

## Time and prices

Times are days since 1970-01-01; `plot.day_number("2026-12-23")` and `plot.day_numbers([...])` give them.

```nimblecas
plot.line(plot.day_numbers(["2026-01-01", "2026-03-15", "2026-06-01", "2026-12-23"]), [3, 5, 4, 8], x_scale = date, title = "an axis of dates")
```

```nimblecas
charts.date_histogram([20160.2, 20243.8, 20181.8, 20184.2, 20095.4, 20035.1, 20072.6, 20119.5, 20064.5, 20223.3, 20155.1, 20169.4, 20169.1, 20181.2, 20141.9, 20011.5, 20211.6, 20197.9, 20144.4, 20150.5, 20176.3, 20051.1, 20194.9, 20099.9, 20054.3, 20102.5, 20193, 20090.1, 20195.7, 20289, 20142.7, 20123.1, 20140, 20181.9, 20202.9, 20167.1, 20172.7, 20055.4, 20076.4, 20100.3, 20196.6, 20109.8, 20156.9, 20022.2, 20049, 20103.2, 20179.2, 20183.9, 20180.1, 20107.3, 20147, 20137.4, 20137.7, 20068.5, 20244.2, 20088.8, 20291.1, 20263.5, 20026.3, 20136.4, 20218.3, 20283, 20134.7, 20103.1, 20091.2, 20268.6, 20091.3, 20159.7, 20074.9, 20148.4, 20272.8, 20072.5, 20218.4, 20145.5, 20241.5, 20186.6, 20095.7, 20245.8, 20141.3, 20031.4], bin = month, title = "dates by months")
```

```nimblecas
charts.timeline_chart([["Newton", plot.day_number("1643-01-04"), plot.day_number("1727-03-31")], ["Euler", plot.day_number("1707-04-15"), plot.day_number("1783-09-18")],
                       ["Gauss", plot.day_number("1777-04-30"), plot.day_number("1855-02-23")], ["first theorem", plot.day_number("1796-03-30")]], title = "lives")
```

```nimblecas
charts.calendar_chart([20100, 20103, 20106, 20106, 20109, 20112, 20112, 20115, 20118, 20118, 20121, 20124, 20124, 20127, 20130, 20130, 20133, 20136, 20136, 20139, 20142, 20142, 20145, 20148, 20148, 20151, 20154, 20154, 20157, 20160, 20160, 20163, 20166, 20166, 20169, 20172, 20172, 20175, 20178, 20178, 20181, 20184, 20184, 20187, 20190], [5, 5.8, 6.6, 7.3, 7.9, 8.4, 8.7, 8.9, 9, 8.9, 8.6, 8.2, 7.7, 7.1, 6.3, 5.6, 4.8, 4, 3.2, 2.6, 2, 1.5, 1.2, 1, 1, 1.2, 1.5, 1.9, 2.5, 3.1, 3.9, 4.7, 5.5, 6.2, 7, 7.6, 8.2, 8.6, 8.9, 9, 9, 8.8, 8.4, 7.9, 7.3], title = "days of some months")
```

```nimblecas
candles = [[20000, 100, 102.16, 99.86, 101.49, 806.27], [20001, 101.49, 104.58, 101.28, 103.61, 862], [20002, 103.61, 104.6, 101.54, 102.37, 229.17], [20003, 102.37, 103.98, 101.85, 103.55, 371.29], [20004, 103.55, 104.86, 103.53, 104.14, 543.24], [20005, 104.14, 105.97, 104.12, 105.53, 365.2], [20006, 105.53, 105.59, 103.41, 104.4, 730.69], [20007, 104.4, 105.37, 103.18, 103.29, 312.45], [20008, 103.29, 106.23, 103.16, 105.96, 437.8], [20009, 105.96, 107.67, 105.14, 106.76, 306.89], [20010, 106.76, 109.46, 106.05, 108.89, 171.57], [20011, 108.89, 111.81, 108.21, 111.76, 440.25], [20012, 111.76, 115.72, 110.96, 115.09, 166.99], [20013, 115.09, 117.65, 115.02, 116.79, 790.22], [20014, 116.79, 117.35, 114.71, 115.64, 314.29], [20015, 115.64, 116.31, 115.11, 116.18, 290.75], [20016, 116.18, 117.07, 115.98, 117.01, 349.59], [20017, 117.01, 118.03, 116.26, 117.73, 331.97], [20018, 117.73, 118.08, 116.92, 116.94, 300.36], [20019, 116.94, 117.11, 116.21, 117.09, 540.84], [20020, 117.09, 118.81, 116.98, 117.87, 755.14], [20021, 117.87, 120.04, 117.38, 119.6, 767.69], [20022, 119.6, 120.29, 117.37, 118.36, 374.16], [20023, 118.36, 120.45, 117.65, 119.62, 608.78], [20024, 119.62, 119.67, 118.49, 118.62, 156.58], [20025, 118.62, 120.29, 118.37, 119.55, 230.6], [20026, 119.55, 123.06, 118.88, 122.19, 325.55], [20027, 122.19, 124.03, 121.89, 123.79, 467.56], [20028, 123.79, 125.1, 122.83, 124.84, 878.1], [20029, 124.84, 126.9, 124.59, 126.35, 872.53], [20030, 126.35, 126.35, 125.6, 125.98, 479.71], [20031, 125.98, 127.95, 125.78, 127.45, 503.79], [20032, 127.45, 128.86, 127.05, 128.77, 133.33], [20033, 128.77, 128.98, 128.47, 128.96, 286.25], [20034, 128.96, 129.71, 126.87, 127.53, 672.79], [20035, 127.53, 128.4, 126.34, 126.73, 360.91], [20036, 126.73, 128.46, 126.09, 127.73, 135.03], [20037, 127.73, 128.64, 126.84, 127.8, 601.87], [20038, 127.8, 127.94, 127.15, 127.67, 503.5], [20039, 127.67, 128.51, 124.29, 125.09, 761.13]]
charts.trading_chart(candles, volume = true, averages = [5, 15], title = "prices, volume and means")
```

```nimblecas
charts.renko_chart([101.49, 103.61, 102.37, 103.55, 104.14, 105.53, 104.4, 103.29, 105.96, 106.76, 108.89, 111.76, 115.09, 116.79, 115.64, 116.18, 117.01, 117.73, 116.94, 117.09, 117.87, 119.6, 118.36, 119.62, 118.62, 119.55, 122.19, 123.79, 124.84, 126.35, 125.98, 127.45, 128.77, 128.96, 127.53, 126.73, 127.73, 127.8, 127.67, 125.09], 1.5, title = "bricks")
```

## Numbers and colours

```nimblecas
charts.number_line([["x < -1 or x >= 2", [], [[-infinity, -1, false, false], [2, infinity]]], ["(0, 3]", [], [[0, 3, false, true]]], ["primes", [2, 3, 5, 7]]], title = "sets of numbers")
```

```nimblecas
charts.chromaticity_plot([["orange", charts.chromaticity_of([255, 165, 0])]], title = "what the eye can see")
```

## Space

```nimblecas
draw.surface_graph(sin(x)*cos(y), x, -3, 3, y, -3, 3, title = "a surface")
```

```nimblecas
saddle = space_plot.surface(x^2 - y^2, -1, 1, -1, 1, points = 21)
pane = space_plot.plane([0.3, 0.2, 1], 0.1, [[-1, -1, -1], [1, 1, 1]], color = orange, opacity = 0.5)
draw.overlay([saddle, pane], title = "two surfaces that cross", camera = {azimuth: -50, elevation: 25})
```

```nimblecas
space_plot.parametric([(1 + v*cos(u/2))*cos(u), (1 + v*cos(u/2))*sin(u), v*sin(u/2)], 0, 2*pi, -0.4, 0.4, nv = 9, title = "a strip of Moebius", true_shape = true)
```

```nimblecas
space_plot.spherical(abs(sin(theta)^2*cos(2*phi)), 0, pi, 0, 2*pi, title = "a spherical harmonic", true_shape = true)
```

```nimblecas
space_plot.revolution(1 + sin(2*t)/3, t, 0, 5, angle1 = 4.7, title = "a surface of revolution")
```

```nimblecas
space_plot.complex_surface((z^2 - 1)/(z^2 + 1), -2, 2, -2, 2, title = "modulus, coloured by the argument", z_max = 6)
```

```nimblecas
space_plot.isosurface(x^2 + y^2 + z^2 + sin(4*x)/3, [[-1.3, -1.3, -1.3], [1.3, 1.3, 1.3]], level = 1, title = "a level set")
```

```nimblecas
space_plot.region("x^2 + y^2 + z^2 < 1 and (x < 0 or y > 0 or z < 0)", [[-1.1, -1.1, -1.1], [1.1, 1.1, 1.1]], title = "a ball without an octant")
```

```nimblecas
box = [[-1, -1, -1], [1, 1, 1]]
space_plot.slice_density(sin(3*x)*cos(2*y) + z^2, box, [{axis: x, at: 0}, {axis: z, at: -0.5}], title = "values on slices")
```

```nimblecas
space_plot.slice_contour(x*y + z^2, box, [{normal: [1, 1, 1], offset: 0}, {at: [cos(u)*sin(v)/2, sin(u)*sin(v)/2, cos(v)/2], u0: 0, u1: 2*pi, v0: 0, v1: pi}],
                         title = "contours on a plane and a ball")
```

```nimblecas
space_plot.density(space_plot.sample_volume(exp(-5*(x^2 + y^2 + z^2)), box, 15, 15, 15), opacity = 0.2, title = "a mist")
```

```nimblecas
space_plot.voxels({box: [[0, 0, 0], [3, 3, 2]], counts: [3, 3, 2], values: [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 0, 0, 11, 0, 0, 12, 0, 0]}, title = "blocks")
```

```nimblecas
hill = plot.sample_grid(exp(-x^2 - y^2), -2, 2, -2, 2, columns = 31, rows = 31)
draw.overlay([space_plot.surface(hill, look = {mesh: 0}), space_plot.contour(hill, color = white), space_plot.floor_map(hill)],
             title = "contours, and the values below", z_min = -0.5)
```

```nimblecas
space_plot.vector_field([-y, x, z/2], box, n = 5, title = "a field in space")
```

```nimblecas
space_plot.vectors([[0, 0, 0], [1, 0, 0], [0, 1, 0]], [[0, 0, 1], [0.5, 0.5, 0], [-0.5, 0, 0.5]], title = "arrows")
```

```nimblecas
space_plot.slice_vectors([-y, x, 0.3], box, [{axis: z, at: 0}], title = "arrows on a slice")
```

```nimblecas
space_plot.streamlines([-y, x, 0.3], box, per_side = 3, title = "stream lines in space")
```

```nimblecas
space_plot.displacement([z^2/3, 0, x/5], box, title = "a box that is bent")
```

```nimblecas
draw.overlay([space_plot.fitted(cloud, degree = 2, color = lightblue, opacity = 0.7), space_plot.scatter(cloud, label = "points")], title = "points and their least squares")
```

```nimblecas
space_plot.line([[0, 0, 0], [1, 0, 1], [1, 1, 0], [0, 1, 1], [0, 0, 2]], title = "a line")
```

```nimblecas
space_plot.curve([cos(t), sin(t), t/6], 0, 20, title = "a helix", look = {width: 2.5})
```

```nimblecas
space_plot.bubbles([[0, 0, 0], [1, 1, 1], [1, 0, 0.5]], [3, 1, 2], color = teal, title = "bubbles in space")
```

```nimblecas
space_plot.stems([[0, 0, 1], [1, 0, 2], [0, 1, 1.5], [1, 1, 0.5]], title = "stems in space")
```

```nimblecas
space_plot.error_bars([[0, 0, 1], [1, 0, 2], [0, 1, 1.5]], [[0.1, 0.1, 0.3], [0.2, 0.1, 0.2], [0.1, 0.2, 0.4]], title = "errors in space")
```

```nimblecas
draw.overlay([space_plot.arrow([0, 0, 0], [1, 1, 1]), space_plot.label([1, 1, 1], "(1, 1, 1)")], title = "an arrow and a name")
```

```nimblecas
space_plot.triangulated(cloud, title = "scattered data as a surface")
```

```nimblecas
space_plot.ribbons([0, 1, 2, 3, 4], [[1, 2, 1, 2, 1], [2, 1, 2, 1, 2], [1, 1, 2, 2, 1]], names = ["a", "b", "c"], title = "lines with their areas")
```

```nimblecas
space_plot.bars([[3, 5, 2], [4, 6, 5]], x_names = ["a", "b", "c"], y_names = ["2025", "2026"], title = "bars in space")
```

```nimblecas
space_plot.histogram(a, b, x_bins = 7, y_bins = 7, title = "a histogram in space")
```

```nimblecas
space_plot.smooth_histogram(a, b, title = "a density in space")
```

```nimblecas
space_plot.rectangles([[1, 2, 3], [2, 1, 2], [0.5, 3, 4]], names = ["a", "b", "c"], title = "blocks side by side")
```

```nimblecas
space_plot.pie([40, 25, 20, 15], names = ["rent", "food", "travel", "books"], inner = 0.5, axes = false, true_shape = true, title = "a ring in space")
```

```nimblecas
space_plot.sectors([[3, 1, 1], [2, 1.4, 0.6], [4, 0.8, 1.5]], names = ["a", "b", "c"], title = "angle, radius and height")
```

```nimblecas
draw.overlay([space_plot.mesh(space_plot.polyhedron_mesh(icosahedron), color = teal),
              space_plot.mesh(space_plot.torus_mesh([4, 0, 0], 1.2, 0.5), color = gold),
              space_plot.mesh(space_plot.tube_mesh([[-3, -2, -1], [-3, 0, 1], [-3, 2, -1]], 0.4))], title = "solids", true_shape = true)
```

## Graphs and diagrams

A graph is a matrix of weights, a record of edges, or the result of a function of the graph modules.

```nimblecas
draw.graph_plot(petersen_graph(), title = "the graph of Petersen")
```

```nimblecas
draw.graph_plot({edges: [[0, 1, 4], [1, 2, 3], [0, 2, 5], [2, 3]], directed: true}, title = "edges with weights")
```

```nimblecas
diagram.draw(diagram.network_of(cycle_graph(8)), layout = circular, title = "eight in a ring")
```

```nimblecas
diagram.draw({nodes: ["read", "check", ["store", ellipse], ["refuse", diamond]], edges: [[0, 1], [1, 2, "good"], [1, 3, "bad", dashed]]}, title = "steps")
```

```nimblecas
draw.tree_plot(sin(x)^2 + 3*x, title = "an expression")
```

```nimblecas
diagram.state_machine(["even", "odd"], [[0, 1, "1"], [1, 0, "1"], [0, 0, "0"], [1, 1, "0"]], 0, [0], title = "an even number of ones")
```

```nimblecas
diagram.commutative_diagram([["A", 0, 0], ["B", 0, 1], ["C", 1, 0], ["D", 1, 1]], [[0, 1, "f"], [0, 2, "g"], [1, 3, "h"], [2, 3, "k"]], title = "a square")
```

```nimblecas
diagram.block_diagram([["sum", 2, 1], ["controller"], ["plant"]], [[0, 0, 1, 0], [1, 0, 2, 0], [2, 0, 0, 1]], title = "a closed loop")
```

```nimblecas
diagram.feynman_diagram([[0, 0], [1, 1], [0, 2], [3, 1], [4, 0], [4, 2]], [[0, 1, fermion, "e"], [1, 2, fermion], [1, 3, photon], [3, 4, fermion], [5, 3, fermion]], title = "two to two")
```

```nimblecas
diagram.circuit_diagram([[voltage_source, [0, 0], [0, 2], "U"], [resistor, [0, 2], [2, 2], "R"], [capacitor, [2, 2], [2, 0], "C"], [wire, [2, 0], [0, 0]], [ground, [0, 0], [0, 0]]], title = "a circuit")
```

```nimblecas
diagram.venn(["A", "B"], ["only A", "only B", "both"], title = "two sets")
```

```nimblecas
diagram.gantt([["plan", 0, 2], ["build", 2, 5], ["test", 5, 3]], title = "tasks")
```

```nimblecas
diagram.treemap([6, 4, 3, 2, 1], ["a", "b", "c", "d", "e"], title = "a tree map")
```

```nimblecas
diagram.sankey(["coal", "gas", "power", "heat"], [[0, 2, 5], [1, 2, 3], [1, 3, 2]], title = "flows")
```

## Control

A transfer function is an expression in `s`, or a record of its coefficients with the constant terms first.

```nimblecas
g = 4/(s*(s + 1)*(s + 2))
control_plots.bode_plot(g, title = "Bode")
```

```nimblecas
control_plots.bode_plot(100/(s^2 + 2*s + 100), asymptotes = true, margins = false, omega_range = [1, 200], title = "a resonance")
```

```nimblecas
control_plots.nyquist_plot(g, title = "Nyquist")
```

```nimblecas
control_plots.nichols_plot(g, title = "Nichols")
```

```nimblecas
control_plots.root_locus_plot((s + 3)/(s*(s + 5)*(s^2 + s + 2)), title = "root locus")
```

```nimblecas
control_plots.pole_zero_plot({num: [5, 2, 1], den: [13, 17, 5, 1]}, title = "poles and zeros")
```

```nimblecas
control_plots.singular_value_plot({a: [[-1, 0], [0, -10]], b: [[1, 0], [0, 10]], c: [[1, 1], [0, 1]], d: [[0, 0], [0, 0]]}, title = "singular values")
```

## Knots, phases and models

A knot is a name such as `trefoil`, a planar diagram code or a braid:

```nimblecas
knot_diagrams.knot_diagram(borromean_rings, title = "Borromean rings")
```

```nimblecas
knot_diagrams.knot_diagram({braid: [1, -2, 1, -2], strands: 3}, crossings = true, title = "figure eight")
```

```nimblecas
phase_diagrams.substance_diagram({name: "water", triple_temperature: 273.16, triple_pressure: 611.657, critical_temperature: 647.096, critical_pressure: 22064000, sublimation_heat: 51059, melting_slope: -13500000, boiling_temperature: 373.124})
```

```nimblecas
phase_diagrams.mixture_diagram([{name: "solid", interaction: 15000}, {name: "liquid", temperature: [600.6, 505.1], heat: [4770, 7030]}], ["Pb", "Sn"], title = "a eutectic system")
```

```nimblecas
model_diagrams.model_diagram("source r time\ngain k 4\nintegrator y\nconnect r.y k.u\nconnect k.y y.u", title = "signals")
```

```nimblecas
diagram.draw(diagram.network_of(cycle_graph(6)), planar, title = "a planar layout")
```

## Figures that move

`draw.animate(figure, variable, from, to)` draws the figure for 24 values of the variable, or for `frames` of them. The figure is written as it
is, with the variable in it, and evaluated anew for each frame. In a document it moves; the MCP server shows a sheet of nine of its frames. Give
the figure fixed ranges, or the axes follow what is drawn. The variable is not found within quotes, so a condition that depends on it is written as
an expression that is positive where it holds.

```nimblecas
draw.animate(plot.function(sin(x - t), 0, 10, y_range = [-1.2, 1.2], title = "a travelling wave"), t, 0, 2*pi, periodic = true)
```

```nimblecas
draw.animate(space_plot.surface(sin(x)*cos(y), -3, 3, -3, 3, camera = {azimuth: a}, title = "a camera that goes round"), a, 0, 360, frames = 12, periodic = true)
```

```nimblecas
draw.animate(plot.region(r - x^2 - y^2, -2, 2, -2, 2, title = "there and back"), r, 0.5, 3, frames = 8, seconds = 1, back_and_forth = true)
```

Figures of a list make an animation too, and the frames of any can stand on one page:

```nimblecas
animation.sheet(animation.of_frames([plot.function(x, 0, 1, y_range = [0, 1], title = "x"), plot.function(x^2, 0, 1, y_range = [0, 1], title = "x^2"), plot.function(x^3, 0, 1, y_range = [0, 1], title = "x^3")], seconds = 3))
```

## Several figures on one page

```nimblecas
plot.plot_grid([plot.function(sin(x), 0, 6, title = "sin"), plot.function(cos(x), 0, 6, title = "cos")], 2)
```

## Quantities, contracts and tensors

The arguments that are no numbers are given in the same way to every function that takes them.

```nimblecas
quantities.convert_quantity("90 km/h", "m/s")
```

```nimblecas
pricing.black_scholes_price({spot: 100, strike: 105, rate: 0.02, volatility: 0.25, time_to_expiry: 0.5, type: put})
```

```nimblecas
tensor_algebra.contract({coordinates: [t, x], positions: [up, down], components: [[1, 2], [3, 4]]}, 0, 1)
```

```nimblecas
graph.minimum_spanning_forest({edges: [[0, 1, 4], [1, 2, 3], [0, 2, 5]]})
```

## See also

- [`plot`](../reference/plot.md), [`charts`](../reference/charts.md), [`field_plots`](../reference/field_plots.md), [`space_plot`](../reference/space_plot.md),
  [`diagram`](../reference/diagram.md), [`animation`](../reference/animation.md), [`control_plots`](../reference/control_plots.md), [`draw`](../reference/draw.md)
- [`library`](../reference/library.md): the syntax of the text; [`standard_library`](../reference/standard_library.md): what can be called
- [Documentation hub](../Index.md)
