// Charts and function plots as scenes of nimblecas.graphics.
// @author Olumuyiwa Oluwasanmi
//
// A Plot collects layers over one pair of axes and renders them to a Scene. Pie and polar plots have
// functions of their own; plots in space are in nimblecas.space_plot. Every label of a rendered plot lies inside the page:
// one that is too long is cut and ended with "...", and tick labels that would run into each other
// are thinned. The same input gives the same scene on every platform.
//
// What is guaranteed and what is a heuristic:
//  * A point where a function or a datum is not finite is a gap. A listed exclusion is never joined
//    across. Guaranteed.
//  * Poles and jumps that are not listed are found by sampling: a function is sampled, refined where
//    it bends, and a step that does not shrink when the interval is halved is a break. A jump smaller
//    than 2% of the visible range is joined, and a feature narrower than the first sampling step can
//    be missed altogether. Heuristic.
//  * Contour lines and bands are those of the sampled grid, not of the function behind it. An
//    implicit curve drops a sign change at which the function is larger than at both grid points,
//    which is how a pole looks. Heuristic.
//  * The automatic y range of a function plot leaves out extreme values near poles. Heuristic.
//  * Domain colouring uses the hue circle, which is not perceptually uniform.
//
// Errors: domain_error for data of mismatched or empty length, a value of magnitude above 1e300, a
// datum that is not positive on a logarithmic axis, an empty range, or a page too small for its
// labels; not_implemented beyond the size limits below.

export module nimblecas.plot;

import std;
import nimblecas.core;
import nimblecas.graphics;

export namespace nimblecas::plot {

inline constexpr std::size_t kMaxData = 200'000;    // points of one series
inline constexpr std::size_t kMaxGrid = 401;        // grid points along a side
inline constexpr std::size_t kMaxLayers = 64;
// Pieces of one curve. A function that sampling breaks into more oscillates faster than it can be
// resolved, and its picture would be noise: the plot is refused with not_implemented.
inline constexpr std::size_t kMaxPieces = 2000;

using Function = std::function<double(double)>;
using Field = std::function<double(double, double)>;
using ComplexFunction = std::function<std::complex<double>(std::complex<double>)>;
using Points = std::vector<graphics::Point>;

// --- Ticks and scales --------------------------------------------------------

struct Tick {
    double value{0.0};
    std::string label;
    [[nodiscard]] auto operator==(const Tick&) const -> bool = default;
};

enum class ScaleKind : std::uint8_t { linear, logarithmic, date };

// Heckbert's "nice numbers" with steps of 1, 2, 2.5 or 5 times a power of ten, choosing the step
// whose number of ticks is closest to `target`. The first tick is at or below lo, the last at or
// above hi (within 1e-6 of a step), the steps are equal, and each value is the number its label
// reads. domain_error unless lo < hi, both at most 1e300 in magnitude and apart by at least 1e-9
// of the larger magnitude and by 1e-300, and 2 <= target <= 100.
[[nodiscard]] auto linear_ticks(double lo, double hi, std::size_t target = 6) -> Result<std::vector<Tick>>;
// Powers of ten covering [lo, hi], thinned to about `target`; within less than one decade, the
// positive linear ticks. domain_error unless 0 < lo < hi, 1e-300 <= lo, hi <= 1e300 and
// 2 <= target <= 100.
[[nodiscard]] auto log_ticks(double lo, double hi, std::size_t target = 6) -> Result<std::vector<Tick>>;
// Calendar ticks inside [lo, hi], values in days since 1970-01-01: years, months, days, hours or
// minutes. domain_error for a span under one minute or dates beyond the years -9999 to 9999.
[[nodiscard]] auto date_ticks(double lo, double hi, std::size_t target = 6) -> Result<std::vector<Tick>>;

// The days since 1970-01-01 at "2026-12-23", "2026-12-23 18:30" or "2026-12-23 18:30:15": what an axis of dates and the
// charts over time take. domain_error for a day that is none, and syntax_error for other text. A year has four digits.
[[nodiscard]] auto day_number(std::string_view date) -> Result<double>;
[[nodiscard]] auto day_numbers(std::span<const std::string> dates) -> Result<std::vector<double>>;

// --- Colour maps -------------------------------------------------------------

// "viridis", "magma", "inferno", "plasma" (perceptually uniform, from the control points published
// with matplotlib), "rdbu" (ColorBrewer, diverging), "gray" and "hsv" (cyclic). t is clamped to
// [0, 1]; domain_error for a NaN or an unknown name.
[[nodiscard]] auto colormap(std::string_view name, double t) -> Result<graphics::Color>;
// The colour that domain colouring gives to a value: hue for the argument, brightness rising through each doubling
// of the modulus, dark near 0 and pale for large values; grey for what is not finite.
[[nodiscard]] auto domain_color(std::complex<double> value) -> graphics::Color;
// The colour of the n-th series: the Okabe-Ito palette, repeating.
[[nodiscard]] auto series_color(std::size_t index) -> graphics::Color;

// --- Statistics of the statistical charts ------------------------------------

enum class BinRule : std::uint8_t { sturges, scott, freedman_diaconis, square_root, count };

struct Bins {
    std::vector<double> edges;  // one more than counts
    std::vector<std::size_t> counts;
    [[nodiscard]] auto operator==(const Bins&) const -> bool = default;
};

// Bins of equal width from the least to the greatest finite value; each holds its lower edge and
// the last also its upper. Sturges: ceil(log2 n) + 1 bins. Scott: width 3.49 s n^(-1/3).
// Freedman-Diaconis: width 2 IQR n^(-1/3). Square root: ceil(sqrt n). count: `bins` of them. A
// width of zero gives Sturges' number; at most 1000 bins. domain_error without a finite value.
[[nodiscard]] auto histogram_bins(std::span<const double> values, BinRule rule = BinRule::sturges,
                                  std::size_t bins = 10) -> Result<Bins>;

struct BoxStats {
    double low{0.0};  // the lowest value within 1.5 IQR below the first quartile
    double first_quartile{0.0};
    double median{0.0};
    double third_quartile{0.0};
    double high{0.0};
    std::vector<double> outliers;  // ascending
    [[nodiscard]] auto operator==(const BoxStats&) const -> bool = default;
};

// Quartiles by linear interpolation between order statistics, of the finite values.
[[nodiscard]] auto box_stats(std::span<const double> values) -> Result<BoxStats>;

// --- Sampling ----------------------------------------------------------------

struct SampleOptions {
    std::size_t initial{200};  // intervals, 2 to 5000
    std::size_t depth{9};      // halvings of one interval, at most 16
    std::vector<double> exclusions;
};

// The graph of f over [a, b] as pieces that may be drawn as polylines. domain_error unless a < b,
// both finite and at most 1e300.
[[nodiscard]] auto sample_function(const Function& f, double a, double b, const SampleOptions& options = {})
    -> Result<std::vector<Points>>;

struct Grid {
    double x0{0.0};
    double x1{1.0};
    double y0{0.0};
    double y1{1.0};
    std::size_t columns{0};  // points along x
    std::size_t rows{0};     // points along y
    std::vector<double> values;  // row by row, from y0
    [[nodiscard]] auto at(std::size_t column, std::size_t row) const -> double;
    [[nodiscard]] auto x(std::size_t column) const -> double;
    [[nodiscard]] auto y(std::size_t row) const -> double;
    [[nodiscard]] auto operator==(const Grid&) const -> bool = default;
};

// f at columns x rows points. domain_error for an empty range or fewer than 2 points a side;
// not_implemented when a side has more than kMaxGrid (401) points.
[[nodiscard]] auto sample_grid(const Field& f, double x0, double x1, double y0, double y1, std::size_t columns = 101,
                               std::size_t rows = 101) -> Result<Grid>;
using Segment = std::array<graphics::Point, 2>;
// Marching squares, the two crossings of a saddle cell chosen by the value of the bilinear
// interpolant at its saddle point. A point counts as above when its value is at least the level, and a
// value that differs from the level by rounding alone, 1e-12 of the differences to the points around it, as equal to it:
// so the lines do not depend on the last bits of the values. A piece without length is left out.
// Cells with a corner that is not finite are skipped. domain_error for a grid with a side outside
// 2 to kMaxGrid (401) or with values of the wrong count.
[[nodiscard]] auto contour_lines(const Grid& grid, double level) -> Result<std::vector<Segment>>;

// --- Plots -------------------------------------------------------------------

struct Options {
    double width{640.0};
    double height{480.0};
    std::string title;
    std::string x_label;
    std::string y_label;
    ScaleKind x_scale{ScaleKind::linear};
    ScaleKind y_scale{ScaleKind::linear};
    std::optional<double> x_min;
    std::optional<double> x_max;
    std::optional<double> y_min;
    std::optional<double> y_max;
    bool dark{false};
    bool grid{true};
    std::string colormap{"viridis"};
    // None: chosen from the range, or the names of the bars. Those given here have no grid lines.
    std::vector<Tick> x_ticks;
    std::vector<Tick> y_ticks;
    bool axes{true};         // false: neither frame nor ticks nor grid
    bool true_shape{false};  // a unit is equally long on both axes, which must then be linear
    double left_margin{0.0};  // at least so many pixels to the left of the axes, so that several plots align
};

enum class Mark : std::uint8_t { line, scatter, area, stem, step };

struct XyLayer {
    Mark mark;
    std::vector<double> xs;
    std::vector<double> ys;
    std::string label;
};
struct BarLayer {
    std::vector<double> values;
    std::vector<std::string> names;
    std::string label;
};
struct HistogramLayer {
    std::vector<double> values;
    BinRule rule;
    std::size_t bins;
    std::string label;
};
struct SpreadLayer {  // box or violin
    bool violin;
    std::vector<std::vector<double>> groups;
    std::vector<std::string> names;
};
struct ErrorLayer {
    std::vector<double> xs;
    std::vector<double> ys;
    std::vector<double> errors;
    std::string label;
};
struct FunctionLayer {
    Function f;
    double a;
    double b;
    std::string label;
    std::vector<double> exclusions;
};
struct CurveLayer {
    Function x;
    Function y;
    double t0;
    double t1;
    std::string label;
};
struct ImplicitLayer {
    Grid grid;
    Field f;
    std::string label;
};
struct RegionLayer {
    std::function<bool(double, double)> inside;
    double x0, x1, y0, y1;
};
struct HeatLayer {
    Grid grid;
};
struct ContourLayer {
    Grid grid;
    std::vector<double> levels;  // empty: chosen as ticks
    bool filled;
};
struct FieldLayer {
    Field u;
    Field v;
    double x0, x1, y0, y1;
    bool stream;
    std::optional<graphics::Color> color{};  // none: the first colour of the series
    Field color_by{};                        // what the colour map shows along the arrows; none: one colour
};
struct DomainLayer {
    ComplexFunction f;
    double x0, x1, y0, y1;
};
struct Note {
    double x;
    double y;
    std::string text;
};
// Shapes at places in the coordinates of the data; their sizes, widths and shifts are in pixels.
struct DataPolygon {
    Points at;
    graphics::Style style;
    bool closed{true};
};
struct DataDisc {
    graphics::Point at;
    double radius{3.0};
    graphics::Style style;
};
struct DataCross {  // two diagonal strokes
    graphics::Point at;
    double radius{4.0};
    graphics::Style style;
};
struct DataText {
    graphics::Point at;
    std::string text;
    double size{11.0};
    graphics::Anchor anchor{graphics::Anchor::middle};
    std::optional<graphics::Color> color;  // none: the ink of the page
    double angle{0.0};
    graphics::Point shift;  // to the right and down
};
struct DataImage {  // on linear axes only
    double x0{0.0};
    double x1{1.0};
    double y0{0.0};
    double y1{1.0};
    std::size_t columns{0};
    std::size_t rows{0};
    std::vector<graphics::Color> pixels;  // row by row from the top, which is y1
};
using DataShape = std::variant<DataPolygon, DataDisc, DataCross, DataText, DataImage>;
struct LegendEntry {
    std::string label;
    graphics::Color color;
    [[nodiscard]] auto operator==(const LegendEntry&) const -> bool = default;
};
// Drawn in their order; texts lie above all layers, cut to the page. For charts that have no layer here.
struct ShapeLayer {
    std::vector<DataShape> shapes;
    std::vector<LegendEntry> legend;
    std::optional<std::array<double, 2>> values;  // the range of the colour bar, if there is to be one
    bool tight{false};                            // the axes end where the shapes do
};
using Layer = std::variant<XyLayer, BarLayer, HistogramLayer, SpreadLayer, ErrorLayer, FunctionLayer, CurveLayer,
                           ImplicitLayer, RegionLayer, HeatLayer, ContourLayer, FieldLayer, DomainLayer, Note, ShapeLayer>;

class Plot {
public:
    explicit Plot(Options options = {}) : options_(std::move(options)) {}

    auto line(std::vector<double> xs, std::vector<double> ys, std::string label = {}) -> Plot&;
    auto scatter(std::vector<double> xs, std::vector<double> ys, std::string label = {}) -> Plot&;
    auto area(std::vector<double> xs, std::vector<double> ys, std::string label = {}) -> Plot&;
    auto stem(std::vector<double> xs, std::vector<double> ys, std::string label = {}) -> Plot&;
    auto step(std::vector<double> xs, std::vector<double> ys, std::string label = {}) -> Plot&;
    // Bars at 1, 2, ... named by `names` (empty: their numbers). One bar layer to a plot.
    auto bars(std::vector<double> values, std::vector<std::string> names = {}, std::string label = {}) -> Plot&;
    auto histogram(std::vector<double> values, BinRule rule = BinRule::sturges, std::size_t bins = 10,
                   std::string label = {}) -> Plot&;
    auto box(std::vector<std::vector<double>> groups, std::vector<std::string> names = {}) -> Plot&;
    auto violin(std::vector<std::vector<double>> groups, std::vector<std::string> names = {}) -> Plot&;
    auto error_bars(std::vector<double> xs, std::vector<double> ys, std::vector<double> errors, std::string label = {})
        -> Plot&;
    auto function(Function f, double a, double b, std::string label = {}, std::vector<double> exclusions = {})
        -> Plot&;
    auto parametric(Function x, Function y, double t0, double t1, std::string label = {}) -> Plot&;
    // The curve f(x, y) = 0 on a grid of `points` a side.
    auto implicit(Field f, double x0, double x1, double y0, double y1, std::string label = {},
                  std::size_t points = 161) -> Plot&;
    auto region(std::function<bool(double, double)> inside, double x0, double x1, double y0, double y1) -> Plot&;
    auto heat_map(Grid grid) -> Plot&;  // also the density plot of a sampled function
    auto contour(Grid grid, std::vector<double> levels = {}) -> Plot&;
    auto filled_contour(Grid grid, std::vector<double> levels = {}) -> Plot&;
    auto vector_field(Field u, Field v, double x0, double x1, double y0, double y1) -> Plot&;
    auto streamlines(Field u, Field v, double x0, double x1, double y0, double y1) -> Plot&;
    auto domain_colouring(ComplexFunction f, double x0, double x1, double y0, double y1) -> Plot&;
    // The same with a colour, or with colours for the values of color_by.
    auto field(FieldLayer layer) -> Plot&;
    auto shapes(ShapeLayer layer) -> Plot&;
    auto annotate(double x, double y, std::string text) -> Plot&;

    [[nodiscard]] auto render() const -> Result<graphics::Scene>;

private:
    auto xy(Mark mark, std::vector<double> xs, std::vector<double> ys, std::string label) -> Plot&;
    Options options_;
    std::vector<Layer> layers_;
};

// Slices in order clockwise from the top, with percentages and a legend. domain_error for a value
// that is negative or not finite, or a total of zero.
[[nodiscard]] auto pie_chart(std::span<const double> values, std::span<const std::string> names = {},
                             const Options& options = {}) -> Result<graphics::Scene>;
// r = f(theta) for theta in [t0, t1] on a circular grid; a negative r points the other way.
[[nodiscard]] auto polar_plot(const Function& r, double t0, double t1, const Options& options = {})
    -> Result<graphics::Scene>;

// The scenes in rows of `columns`, each cell as large as the largest scene.
[[nodiscard]] auto plot_grid(std::span<const graphics::Scene> scenes, std::size_t columns)
    -> Result<graphics::Scene>;

// --- Parts of a page, for the modules that draw other plots ------------------------------------------

struct Theme {
    graphics::Color background;
    graphics::Color ink;
    graphics::Color faint;
};
[[nodiscard]] auto theme(bool dark) -> Theme;
// Adds a label, cut to the room of the page and moved so that all of it is on the page.
auto put_label(graphics::Scene& scene, graphics::Text text) -> void;
// A number for a label, with 1 to 17 significant digits.
[[nodiscard]] auto short_number(double v, int digits = 4) -> std::string;

// An empty page with its title. domain_error for a side outside of 80 to 4096, or 60 to 4096 in height.
[[nodiscard]] auto blank_page(const Options& options) -> Result<graphics::Scene>;
// A circular grid with angles on a page. The angle turns counterclockwise from the right.
struct PolarPage {
    graphics::Scene scene;
    graphics::Point centre;
    double radius{0.0};  // of the rim, in pixels
    double outer{1.0};   // the value at the rim, a round number of at least `reach`
    [[nodiscard]] auto at(double angle, double r) const -> graphics::Point;
};
// domain_error unless 0 < reach <= 1e280, and for a page that is too small.
[[nodiscard]] auto polar_page(double reach, const Options& options) -> Result<PolarPage>;
// The width that a legend takes on a page of the given width: 0 without entries.
[[nodiscard]] auto legend_width(const std::vector<LegendEntry>& entries, double page) -> double;
// A column of names with their colours, as many as there is room for.
auto draw_legend(graphics::Scene& scene, const std::vector<LegendEntry>& entries, const graphics::Rect& room,
                 graphics::Color ink) -> void;
// The ticks of a colour bar from lo < hi for a height in pixels, and the width that the bar takes with
// them; then the bar itself, 12 pixels wide at the left of its room.
[[nodiscard]] auto color_bar_ticks(double lo, double hi, double height) -> std::vector<Tick>;
[[nodiscard]] auto color_bar_width(const std::vector<Tick>& ticks, double page) -> double;
auto draw_color_bar(graphics::Scene& scene, std::string_view map, double lo, double hi, const std::vector<Tick>& ticks,
                    graphics::Point corner, double height, graphics::Color ink) -> void;

}  // namespace nimblecas::plot

namespace nimblecas::plot {

// Shared by the implementation units.
[[nodiscard]] auto usable(double v) -> bool;  // finite and at most 1e300 in magnitude
// The grid with the values that differ from one of the levels, which ascend, by rounding alone put on it. For a sound grid.
[[nodiscard]] auto settled(Grid grid, std::span<const double> levels) -> Grid;

}  // namespace nimblecas::plot
