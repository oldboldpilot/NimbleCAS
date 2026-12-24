# nimblecas.charts

Data charts made as scenes of `nimblecas.graphics`, with the axes and parts of `nimblecas.plot`. Each function takes data, names and the options of a plot, and gives a scene. Every label lies inside the page; one that is too long is cut. The same input gives the same scene on every platform.

## What is guaranteed and what is not

- A chart shows all of its data or is refused. Values that are not finite are refused, except in `matrix_plot`, where they are holes, and as ends of an `Interval`.
- `word_cloud` is the exception: a word that finds no room is left out.
- No two words of a cloud lie over each other, and a heavier word never has smaller letters than a lighter one.
- `timeline_chart` keeps names apart by an estimate of their widths, which can fail when the limits of the axis are set by the caller.
- `quantile_plot` leaves out the points where the quantile function is not finite.
- The volume bars of `trading_chart` have no axis of their own, and a volume is refused on a logarithmic axis.
- The titles, colours, limits and scales of `plot::Options` hold where a chart has such axes. `sector_chart`, `rose_chart`, `radar_chart`, `ternary_plot`, `funnel_chart`, `word_cloud` and `scatter_matrix` use the size, the title and the dark page only.

## Limits

| Limit | Value |
| :--- | :--- |
| `kMaxChartSeries` | 64: series of a chart, and axes of `radar_chart` and `parallel_axes_plot` |
| `kMaxChartCategories` | 2000: bars side by side |
| `kMaxWords` | 400: words of a cloud |
| `scatter_matrix` | 2 to 12 columns, and 200000 points in all of its cells together |
| `bubble_chart` | 20000 bubbles |
| `parallel_axes_plot` | 5000 rows |
| `ternary_plot` | 50000 points |
| `fit_chart` | 20000 points |
| `trading_chart` | 5000 candles, 8 means |
| `chromaticity_plot` | 1000 points |
| Other samples | 200000 values, `plot::kMaxData` |

## Types

| Name | Purpose |
| :--- | :--- |
| `Series` | A label and a list of values. |
| `BubbleSeries` | A label, a list of points and their sizes at least 0. |
| `TernarySeries` | A label and compositions as three non-negative parts with positive sum, taken as 1. |
| `BarLayout` | `grouped` (side by side), `stacked` (upon each other, negatives downwards from 0), or `percent` (parts of 100 for non-negative values). |
| `BarOptions` | How bars are laid out: `layout`, `horizontal` (the first category at the top), `numbers` (each value at its bar). |
| `StackBase` | `zero`, `percent` (parts of 100), or `centred` (the same height above and below 0). |
| `DateBin` | `day`, `week` (Mondays), `month`, `quarter` or `year`. |
| `CandleStyle` | `candles` (a box from open to close, and a line from low to high) or `bars` (lines from low to high with open to the left and close to the right). |
| `Candle` | A trading candle: `time`, `open`, `high`, `low`, `close` and `volume`. |
| `TradingOptions` | How candles are drawn: `style`, `volume` (bars in the lowest fifth), `averages` (lines of the mean of so many closes). |
| `MatrixNames` | Row and column names for a matrix plot, and `numbers` (each value in its cell, up to 40 columns and 60 rows). |
| `Event` | A label, `start` and optional `end` (days since 1970-01-01). |
| `Interval` | From `low` to `high`, which may be infinite; `with_low` and `with_high` say whether the ends belong to it. |
| `NumberSet` | A label, a list of `points` and `intervals`. |
| `Word` | A word and its positive weight. |
| `ColorPoint` | A label and the coordinates x and y of a colour. |
| `AxisRanges` | `common` (one range for all axes) or `own` (each from least to greatest). |

## Functions

### Bars

| Name | Purpose |
| :--- | :--- |
| `bar_groups(series, categories, how, options)` | One value of each series to a category. No names: 1, 2, ... A category of `percent` has a positive sum. |
| `paired_bars(left, right, categories, options)` | Bars to the left and to the right of one line. Values are not negative. |
| `paired_histogram(left, right, bins, options)` | The counts of two samples in the same bins (1 to 200), the first to the left. |
| `paired_smooth_histogram(left, right, options)` | The densities of two samples by Gaussian kernels with Silverman's widths, to the left and to the right of one line. At most 20000 values to a sample. |
| `rectangle_chart(sizes, names, options)` | Bars of the widths x > 0 and heights y side by side. |
| `waterfall_chart(changes, names, options)` | Each bar goes from the sum before to the sum after a change; the last is the total. |
| `pareto_chart(values, names, options)` | Shares of the total in descending order, with a line of their sums, in percent. Values are not negative. |
| `funnel_chart(values, names, options)` | Stages below each other, each as wide as its value; values are not negative. At most 60. |

### Circles and polygons

| Name | Purpose |
| :--- | :--- |
| `bubble_chart(series, options)` | Discs whose areas are as their sizes; the largest of all has a radius of 1/16 of the smaller side of the page. |
| `sector_chart(slices, names, inner, options)` | Slices clockwise from the top with angles as x >= 0 and radii as y > 0; a ring when 0 < inner < 1. At most 200. |
| `rose_chart(angles, sectors, options)` | How many angles (radians, any turn) fall into each of 1 to 180 equal sectors. The area of a sector is as its count. |
| `radar_chart(series, axes, ranges, options)` | One polygon to a series over 3 to 64 axes from a centre. With a common range the centre is 0 or the least value when negative; with own ranges the centre is a tenth of the range below the least value. |
| `parallel_axes_plot(rows, axes, groups, options)` | One line to a row over 2 to 64 parallel axes, each from its least to its greatest value. The colour of a row is that of its group (0 for all when there are none). |
| `ternary_plot(series, names, options)` | Compositions in a triangle: a corner stands for one part alone, the names stand at the corners. |

### Lines and areas

| Name | Purpose |
| :--- | :--- |
| `stacked_areas(xs, series, base, options)` | The areas of the series upon each other over ascending places, at least 2. Values are not negative. |
| `band_layer(xs, low, high, color, label)` | The area between two lines, as a layer for `Plot::shapes`. |
| `fit_chart(xs, ys, degree, options)` | Points and the polynomial of degree 0 to 20 with the least squares of the distances in y. |

### Statistics

| Name | Purpose |
| :--- | :--- |
| `scatter_matrix(columns, options)` | Every column against every other, with histograms on the diagonal. 2 to 12 columns. |
| `quantile_plot(sample, options)` | The order statistics against quantiles; with the line through the quartiles. |
| `quantile_plot(sample, quantile, options)` | The same with custom quantile function. Points where the quantile is not finite are left out. |
| `probability_plot(sample, options)` | F(x(i)) against (i - 1/2) / n, with the diagonal. Uses the normal distribution with the mean and standard deviation of the sample, which must be positive. |
| `probability_plot(sample, distribution, options)` | The same with a custom distribution function. |
| `cumulative_plot(sample, confidence, options)` | The part of the sample up to each value, and the band of Dvoretzky, Kiefer and Wolfowitz at the given confidence in (0, 1). |
| `smooth_histogram(samples, options)` | Densities by Gaussian kernels with Silverman's widths. At most 20000 values to a sample. |
| `density_histogram(xs, ys, columns, rows, options)` | The number of points in each cell as a colour; empty cells stay empty. 1 to 200 cells a side. |
| `hexagon_histogram(xs, ys, across, options)` | The same with hexagons, `across` (2 to 100) of them in a row. |
| `lag_plot(values, lag, options)` | x(t + lag) against x(t); lag from 1 to one less than the count. |
| `correlogram(values, lags, options)` | The autocorrelation r(0) to r(lags), with the lines ±1.96 / sqrt n that 95 of 100 values of white noise stay within. The sample is not constant; 1 <= lags < count, lags at most 1000. |
| `dendrogram_chart(merges, names, options)` | The merges of a hierarchical clustering: n - 1 of them for n observations, 2 to 500. |
| `matrix_plot(rows, names, options)` | The values as colours, the first row at the top; one that is not finite is a hole. At most 400 a side. |

### Time

Times are days since 1970-01-01, with fractions, between the years -9999 and 9999.

| Name | Purpose |
| :--- | :--- |
| `date_histogram(days, bin, options)` | How many dates fall into each unit. At most 2000 units. |
| `timeline_chart(events, options)` | Events over one line of time, in as few rows as keep their names apart. At most 200. |
| `calendar_chart(days, values, options)` | A cell for each day, a column for each week, the colour for the sum of the values of the day. At most 3700 days from the first to the last. |

### Trading

| Name | Purpose |
| :--- | :--- |
| `trading_chart(candles, how, options)` | Prices over ascending times: green where the close is at least the open, else red. domain_error unless low <= open, close <= high in each. At most 5000. |
| `renko_chart(prices, brick, options)` | A brick for each move of the price by `brick` > 0 from the edge of the last one, by two bricks for a turn. not_implemented beyond 5000 bricks. |

### Numbers, words and colours

| Name | Purpose |
| :--- | :--- |
| `number_line(sets, options)` | A row to each set: points and intervals, an end that belongs to it as a full disc and one that does not as an empty one, an arrow where it does not end. At most 40 sets of 1000 parts. |
| `word_cloud(words, options)` | The words with letters as high as their weights, the heaviest in the middle, no two over each other. A word that finds no room is left out. |
| `chromaticity_plot(points, options)` | The colours that the standard observer of 1931 (CIE 15) sees, over their coordinates x and y, with the triangle of the colours that sRGB can show. Colours outside of it are drawn as the nearest towards white. |
| `chromaticity_of(color)` | x and y of an sRGB colour (IEC 61966-2-1). domain_error for black, which has none. |
| `spectral_chromaticities()` | The points of the spectral colours from 380 to 700 nm in steps of 5 nm. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | No data, data or names of mismatched count, a value that is not finite or beyond 1e300, one that has the wrong sign, or a page too small for its labels. |
| `not_implemented` | Beyond the size limits above. |

## Examples

This example plots bars side by side, with each value at its bar:

```cpp
import nimblecas.plot;

using namespace nimblecas::charts;
const std::vector<Series> sales{
    {"north", {3, 5, 2, 4}},
    {"south", {4, 1, 3, 2}},
    {"east", {1, 2, 2.5, 3}}
};
const std::vector<std::string> quarters{"spring", "summer", "autumn", "winter"};
plot::Options options;
options.width = 400;
options.height = 300;
options.title = "Sales by quarter";
const auto scene = bar_groups(sales, quarters, {.numbers = true}, options);
```

This example plots a dendrogram of hierarchical clustering:

```cpp
import nimblecas.multivariate;

using namespace nimblecas::charts;
// Observations 0 to 3; the merge i makes the cluster 4 + i.
const std::vector<ClusterMerge> merges{{0, 1, 1.5, 2}, {2, 3, 2.1, 2}, {4, 5, 3.4, 4}};
const std::vector<std::string> names{"a", "b", "c", "d"};
const auto scene = dendrogram_chart(merges, names);
```

## See also

- [`nimblecas.plot`](plot.md)
- [`nimblecas.field_plots`](field_plots.md)
- [`nimblecas.graphics`](graphics.md)
- [Documentation hub](../Index.md)
