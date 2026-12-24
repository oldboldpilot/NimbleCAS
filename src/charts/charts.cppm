// Charts of data as scenes of nimblecas.graphics, made with the axes and parts of nimblecas.plot.
// @author Olumuyiwa Oluwasanmi
//
// Each function takes the data, names and the options of a plot, and gives a scene. Every label lies
// inside the page: one that is too long is cut. The same input gives the same scene on every platform.
//
// The titles, colours, limits and scales of plot::Options hold where a chart has such axes; ticks of the
// caller take the place of those of the chart. Charts without axes (sector_chart, radar_chart, ternary_plot,
// funnel_chart, word_cloud, scatter_matrix) use the size, the title and the dark page only.
//
// Errors, unless a function says more: domain_error for no data, data or names of mismatched count, a value
// that is not finite or beyond 1e300, one that has the wrong sign, and a page too small for its labels;
// not_implemented beyond the size limits below.

export module nimblecas.charts;

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.multivariate;
import nimblecas.plot;

export namespace nimblecas::charts {

using graphics::Scene;
using plot::Options;

inline constexpr std::size_t kMaxChartSeries = 64;       // series, axes of a chart, columns of a matrix of plots: 12
inline constexpr std::size_t kMaxChartCategories = 2000;  // bars side by side
inline constexpr std::size_t kMaxWords = 400;             // of a word cloud

struct Series {
    std::string label;
    std::vector<double> values;
    [[nodiscard]] auto operator==(const Series&) const -> bool = default;
};

// --- Bars ------------------------------------------------------------------------------------------------

enum class BarLayout : std::uint8_t {
    grouped,  // side by side
    stacked,  // upon each other, negative values downwards from 0
    percent   // parts of 100, for values that are not negative
};
struct BarOptions {
    BarLayout layout{BarLayout::grouped};
    bool horizontal{false};  // the first category at the top
    bool numbers{false};     // each value at its bar
};
// One value of each series to a category. No names: 1, 2, ... A category of `percent` has a positive sum.
[[nodiscard]] auto bar_groups(std::span<const Series> series, std::span<const std::string> categories = {},
                              const BarOptions& how = {}, const Options& options = {}) -> Result<Scene>;
// Bars to the left and to the right of one line. Values are not negative.
[[nodiscard]] auto paired_bars(const Series& left, const Series& right, std::span<const std::string> categories = {},
                               const Options& options = {}) -> Result<Scene>;
// The counts of two samples in the same bins (1 to 200), the first to the left.
[[nodiscard]] auto paired_histogram(const Series& left, const Series& right, std::size_t bins = 16,
                                    const Options& options = {}) -> Result<Scene>;
// The densities of two samples by Gaussian kernels with Silverman's widths, to the left and to the right of one line. At most
// 20000 values to a sample.
[[nodiscard]] auto paired_smooth_histogram(const Series& left, const Series& right, const Options& options = {}) -> Result<Scene>;
// Bars of the widths x > 0 and the heights y side by side.
[[nodiscard]] auto rectangle_chart(std::span<const graphics::Point> sizes, std::span<const std::string> names = {},
                                   const Options& options = {}) -> Result<Scene>;
// How a sum comes about: each bar goes from the sum before to the sum after a change; the last is the total.
[[nodiscard]] auto waterfall_chart(std::span<const double> changes, std::span<const std::string> names = {},
                                   const Options& options = {}) -> Result<Scene>;
// Shares of the total in descending order, with a line of their sums, in percent. Values are not negative.
[[nodiscard]] auto pareto_chart(std::span<const double> values, std::span<const std::string> names = {},
                                const Options& options = {}) -> Result<Scene>;
// Stages below each other, each as wide as its value; values are not negative. At most 60.
[[nodiscard]] auto funnel_chart(std::span<const double> values, std::span<const std::string> names = {},
                                const Options& options = {}) -> Result<Scene>;

// --- Circles and polygons -----------------------------------------------------------------------------------

struct BubbleSeries {
    std::string label;
    std::vector<graphics::Point> at;
    std::vector<double> sizes;  // at least 0
};
// Discs whose areas are as their sizes; the largest of all has a radius of 1/16 of the smaller side of the page.
[[nodiscard]] auto bubble_chart(std::span<const BubbleSeries> series, const Options& options = {}) -> Result<Scene>;
// Slices clockwise from the top with angles as x >= 0 and radii as y > 0; a ring when 0 < inner < 1, the part
// of each radius that is left out. At most 200.
[[nodiscard]] auto sector_chart(std::span<const graphics::Point> slices, std::span<const std::string> names = {},
                                double inner = 0.0, const Options& options = {}) -> Result<Scene>;
// How many of the angles (radians, any turn) fall into each of 1 to 180 equal sectors, the first starting at 0.
// The area of a sector is as its count.
[[nodiscard]] auto rose_chart(std::span<const double> angles, std::size_t sectors = 16, const Options& options = {})
    -> Result<Scene>;

enum class AxisRanges : std::uint8_t { common, own };  // one range for all axes, or each from least to greatest
// One polygon to a series over 3 to 64 axes from a centre. With a common range the centre is 0, or the least
// value when one is negative; with own ranges the centre is a tenth of the range below the least value.
[[nodiscard]] auto radar_chart(std::span<const Series> series, std::span<const std::string> axes,
                               AxisRanges ranges = AxisRanges::common, const Options& options = {}) -> Result<Scene>;
// One line to a row over parallel axes, 2 to 64, each from its least to its greatest value. The colour of a
// row is that of its group (0 for all when there are none).
[[nodiscard]] auto parallel_axes_plot(std::span<const std::vector<double>> rows, std::span<const std::string> axes,
                                      std::span<const std::size_t> groups = {}, const Options& options = {})
    -> Result<Scene>;

struct TernarySeries {
    std::string label;
    std::vector<std::array<double, 3>> parts;  // at least 0, with a positive sum, which is taken as 1
    bool joined{false};                        // with lines
};
// Compositions in a triangle: a corner stands for one part alone, the names stand at the corners.
[[nodiscard]] auto ternary_plot(std::span<const TernarySeries> series, const std::array<std::string, 3>& names,
                                const Options& options = {}) -> Result<Scene>;

// --- Lines and areas ------------------------------------------------------------------------------------------

enum class StackBase : std::uint8_t {
    zero,
    percent,  // parts of 100
    centred   // the same height above and below 0
};
// The areas of the series upon each other over ascending places, at least 2. Values are not negative.
[[nodiscard]] auto stacked_areas(std::span<const double> xs, std::span<const Series> series,
                                 StackBase base = StackBase::zero, const Options& options = {}) -> Result<Scene>;
// The area between two lines, as a layer for Plot::shapes.
[[nodiscard]] auto band_layer(std::span<const double> xs, std::span<const double> low, std::span<const double> high,
                              graphics::Color color, std::string label = {}) -> Result<plot::ShapeLayer>;
// Points and the polynomial of a degree from 0 to 20 with the least squares of the distances in y.
[[nodiscard]] auto fit_chart(std::span<const double> xs, std::span<const double> ys, std::size_t degree = 1,
                             const Options& options = {}) -> Result<Scene>;

// --- Statistics -----------------------------------------------------------------------------------------------

// Every column against every other, with histograms on the diagonal. 2 to 12 columns.
[[nodiscard]] auto scatter_matrix(std::span<const Series> columns, const Options& options = {}) -> Result<Scene>;
// The order statistics x(i) of a sample against q((i - 1/2) / n), with the line through the quartiles. Points
// where q is not finite are left out. The first form takes the quantiles of the standard normal distribution.
[[nodiscard]] auto quantile_plot(std::span<const double> sample, const Options& options = {}) -> Result<Scene>;
[[nodiscard]] auto quantile_plot(std::span<const double> sample, const std::function<double(double)>& quantile,
                                 const Options& options = {}) -> Result<Scene>;
// F(x(i)) against (i - 1/2) / n, with the diagonal. The first form takes the normal distribution with the mean
// and standard deviation of the sample, which must be positive.
[[nodiscard]] auto probability_plot(std::span<const double> sample, const Options& options = {}) -> Result<Scene>;
[[nodiscard]] auto probability_plot(std::span<const double> sample, const std::function<double(double)>& distribution,
                                    const Options& options = {}) -> Result<Scene>;
// The part of the sample up to each value, and the band of Dvoretzky, Kiefer and Wolfowitz that holds the
// distribution function as a whole with the given confidence in (0, 1).
[[nodiscard]] auto cumulative_plot(std::span<const double> sample, double confidence = 0.95,
                                   const Options& options = {}) -> Result<Scene>;
// Densities by Gaussian kernels with Silverman's widths. At most 20000 values to a sample.
[[nodiscard]] auto smooth_histogram(std::span<const Series> samples, const Options& options = {}) -> Result<Scene>;
// The number of points in each cell as a colour; empty cells stay empty. 1 to 200 cells a side.
[[nodiscard]] auto density_histogram(std::span<const double> xs, std::span<const double> ys, std::size_t columns = 24,
                                     std::size_t rows = 24, const Options& options = {}) -> Result<Scene>;
// The same with hexagons, `across` (2 to 100) of them in a row.
[[nodiscard]] auto hexagon_histogram(std::span<const double> xs, std::span<const double> ys, std::size_t across = 20,
                                     const Options& options = {}) -> Result<Scene>;
// x(t + lag) against x(t); lag from 1 to one less than the count.
[[nodiscard]] auto lag_plot(std::span<const double> values, std::size_t lag = 1, const Options& options = {})
    -> Result<Scene>;
// The autocorrelation r(0) to r(lags) of a sample about its mean, with the lines +-1.96 / sqrt n that 95 of 100
// values of white noise stay within. The sample is not constant; 1 <= lags < count, lags at most 1000.
[[nodiscard]] auto correlogram(std::span<const double> values, std::size_t lags = 20, const Options& options = {})
    -> Result<Scene>;
// The merges of a hierarchical clustering: n - 1 of them for n observations, 2 to 500, whose names stand below.
[[nodiscard]] auto dendrogram_chart(std::span<const ClusterMerge> merges, std::span<const std::string> names = {},
                                    const Options& options = {}) -> Result<Scene>;
// The values as colours, the first row at the top; one that is not finite is a hole. At most 400 a side.
struct MatrixNames {
    std::vector<std::string> rows{};  // none: their numbers
    std::vector<std::string> columns{};
    bool numbers{false};  // each value in its cell, up to 40 columns and 60 rows
};
[[nodiscard]] auto matrix_plot(std::span<const std::vector<double>> rows, const MatrixNames& names = {},
                               const Options& options = {}) -> Result<Scene>;

// --- Time -------------------------------------------------------------------------------------------------------
// Times are days since 1970-01-01, with fractions, between the years -9999 and 9999.

enum class DateBin : std::uint8_t { day, week, month, quarter, year };  // weeks begin on Mondays
// How many dates fall into each unit. At most 2000 units.
[[nodiscard]] auto date_histogram(std::span<const double> days, DateBin bin = DateBin::month,
                                  const Options& options = {}) -> Result<Scene>;
struct Event {
    std::string label;
    double start{0.0};
    std::optional<double> end{};
};
// Events over one line of time, in as few rows as keep their names apart. At most 200.
[[nodiscard]] auto timeline_chart(std::span<const Event> events, const Options& options = {}) -> Result<Scene>;
// A cell for each day, a column for each week, the colour for the sum of the values of the day. At most 3700 days
// from the first to the last.
[[nodiscard]] auto calendar_chart(std::span<const double> days, std::span<const double> values,
                                  const Options& options = {}) -> Result<Scene>;

struct Candle {
    double time{0.0};
    double open{0.0};
    double high{0.0};
    double low{0.0};
    double close{0.0};
    double volume{0.0};
};
enum class CandleStyle : std::uint8_t {
    candles,  // a box from open to close, and a line from low to high
    bars      // a line from low to high with the open to the left and the close to the right
};
struct TradingOptions {
    CandleStyle style{CandleStyle::candles};
    bool volume{false};                       // bars in the lowest fifth, the largest as high as that
    std::vector<std::size_t> averages{};      // lines of the mean of so many closes
};
// Prices over ascending times: green where the close is at least the open, else red. domain_error unless
// low <= open, close <= high in each. At most 5000.
[[nodiscard]] auto trading_chart(std::span<const Candle> candles, const TradingOptions& how = {},
                                 const Options& options = {}) -> Result<Scene>;
// A brick for each move of the price by `brick` > 0 from the edge of the last one, by two bricks for a turn.
// not_implemented beyond 5000 bricks.
[[nodiscard]] auto renko_chart(std::span<const double> prices, double brick, const Options& options = {})
    -> Result<Scene>;

// --- Numbers, words and colours -----------------------------------------------------------------------------------

struct Interval {
    double low{0.0};   // may be -infinity
    double high{0.0};  // may be infinity
    bool with_low{true};
    bool with_high{true};
};
struct NumberSet {
    std::string label;
    std::vector<double> points{};
    std::vector<Interval> intervals{};
};
// A row to each set: points and intervals, an end that belongs to it as a full disc and one that does not as an
// empty one, an arrow where it does not end. At most 40 sets of 1000 parts.
[[nodiscard]] auto number_line(std::span<const NumberSet> sets, const Options& options = {}) -> Result<Scene>;

struct Word {
    std::string text;
    double weight{1.0};  // positive
};
// The words with letters as high as their weights, the heaviest in the middle, no two over each other. A word
// that finds no room is left out.
[[nodiscard]] auto word_cloud(std::span<const Word> words, const Options& options = {}) -> Result<Scene>;

// The colours that the standard observer of 1931 (CIE 15) sees, over their coordinates x and y, with the
// triangle of the colours that sRGB can show. Colours outside of it are drawn as the nearest towards white.
struct ColorPoint {
    std::string label;
    graphics::Point at;
};
[[nodiscard]] auto chromaticity_plot(std::span<const ColorPoint> points = {}, const Options& options = {})
    -> Result<Scene>;
// x and y of an sRGB colour (IEC 61966-2-1). domain_error for black, which has none.
[[nodiscard]] auto chromaticity_of(graphics::Color color) -> Result<graphics::Point>;
// Of the spectral colours from 380 to 700 nm in steps of 5 nm.
[[nodiscard]] auto spectral_chromaticities() -> std::vector<graphics::Point>;

}  // namespace nimblecas::charts

namespace nimblecas::charts {

// --- For the implementation units --------------------------------------------------------------------------------

inline constexpr graphics::Color kRise{0, 158, 115, 255};
inline constexpr graphics::Color kFall{213, 94, 0, 255};
inline constexpr double kLabel = 11.0;

[[nodiscard]] auto finite(double v) -> bool;  // and at most 1e300
[[nodiscard]] auto finite(std::span<const double> values) -> bool;
// Nothing when `right`, else the error.
[[nodiscard]] auto demand(bool right, MathError error = MathError::domain_error) -> Result<void>;
[[nodiscard]] auto name_of(std::span<const std::string> names, std::size_t i) -> std::string;
[[nodiscard]] auto faded(graphics::Color c, std::uint8_t alpha) -> graphics::Color;
// Black or white, whichever is read better on the colour.
[[nodiscard]] auto ink_on(graphics::Color c) -> graphics::Color;
[[nodiscard]] auto range_of(std::span<const double> values) -> std::array<double, 2>;  // of at least one value
[[nodiscard]] auto mapped(const Options& options, double t) -> graphics::Color;        // of the colour map

// Sets a limit or ticks that the caller left open.
auto preset(std::optional<double>& limit, double value) -> void;
auto preset(std::vector<plot::Tick>& ticks, std::vector<plot::Tick> chosen) -> void;

// The density of a sample from three widths of the kernel below its least value to three above the greatest, as points (value, density).
[[nodiscard]] auto density_line(std::span<const double> sample) -> Result<plot::Points>;
// Ticks on both sides of 0 that count from there, and the limits, for an axis that reaches to `most` at least.
auto set_two_sides(Options& options, double most) -> void;
// Shapes in the coordinates of the data, and what a chart wants of its axes.
struct Board {
    Options options;
    plot::ShapeLayer layer;

    auto polygon(plot::Points points, graphics::Style style, bool closed = true) -> void;
    auto line(graphics::Point a, graphics::Point b, const graphics::Style& style) -> void;
    auto box(double x0, double x1, double y0, double y1, graphics::Color fill) -> void;  // with a thin border
    auto disc(graphics::Point at, double radius, graphics::Style style) -> void;
    auto words(plot::DataText text) -> void;
    auto name(std::string label, graphics::Color color) -> void;  // in the legend
    [[nodiscard]] auto render() -> Result<Scene>;
    [[nodiscard]] auto page() const -> plot::Theme { return plot::theme(options.dark); }
};

// The place for a drawing without axes: below the title, and beside the legend.
struct Sheet {
    Scene scene;
    plot::Theme theme;
    graphics::Rect room;
};
[[nodiscard]] auto sheet(const Options& options, const std::vector<plot::LegendEntry>& legend = {}) -> Result<Sheet>;

}  // namespace nimblecas::charts
