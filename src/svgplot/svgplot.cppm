// NimbleCAS in-core SVG plotter — standalone SVG-string generation (no GUI).
// @author Olumuyiwa Oluwasanmi
//
// Emits a self-contained <svg> string for plotting data series and sampled
// functions. There is NO interactivity, animation, GPU, browser, or WASM here: this
// is deterministic static SVG-string generation only. It is the drawing substrate a
// future WebGPU/WASM interactive front-end or a notebook exporter would render or
// extend. All arithmetic is IEEE double — the pixel coordinates are for RENDERING,
// not exact symbolic math.
//
// Data-space -> pixel mapping (the crux; the tests pin it exactly). The data box
// [xmin,xmax] x [ymin,ymax] maps onto the inner plot rectangle
// [margin, width-margin] x [height-margin, margin]. SVG's y-axis grows DOWNWARD, so
// the data y-axis is FLIPPED (data ymin sits at the bottom, ymax at the top):
//
//   px = margin        + (x - xmin) / (xmax - xmin) * (width  - 2*margin)
//   py = (height-margin) - (y - ymin) / (ymax - ymin) * (height - 2*margin)
//
// Coordinates are formatted with a FIXED 3-decimal precision and a stable attribute
// order so the output string is reproducible and directly assertable. std::format is
// locale-independent, so numbers never acquire locale group separators (no commas).
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return
// types, no owning raw pointers, std::expected error handling (no exceptions).

export module nimblecas.svgplot;

import std;
import nimblecas.core;

export namespace nimblecas {

// More points or samples than this is not_implemented.
inline constexpr std::size_t kMaxPlotPoints = 100'000;

// Rendering options for a single plot. Defaults give a 640x480 canvas with a 40px
// margin, a black stroke, axes drawn, and no title. `title` (if non-empty) is
// XML-escaped before emission.
struct PlotOptions {
    int width = 640;
    int height = 480;
    int margin = 40;
    std::string stroke = "black";
    std::string title;
    bool axes = true;
};

// Render a polyline through (xs[i], ys[i]). The data range is auto-scaled from the
// data; a degenerate axis (all xs equal, or all ys equal) is padded symmetrically so
// a flat series renders at mid-height instead of dividing by zero.
//
// Errors (MathError::domain_error): xs/ys length mismatch, empty data, non-positive
// width/height, or a margin that leaves no room for the inner plot rect
// (2*margin >= width or 2*margin >= height).
[[nodiscard]] auto plot_line(std::span<const double> xs, std::span<const double> ys,
                             const PlotOptions& opt) -> Result<std::string>;

// Render one <circle> per (xs[i], ys[i]) at its mapped pixel centre. Same auto-scale,
// padding, and error conditions as plot_line.
[[nodiscard]] auto plot_scatter(std::span<const double> xs, std::span<const double> ys,
                                const PlotOptions& opt) -> Result<std::string>;

// Sample f at `samples` evenly spaced x in [xmin,xmax] (inclusive of both ends),
// dropping any x whose f(x) is non-finite (NaN/±inf), then delegate to plot_line.
//
// Errors (MathError::domain_error): samples < 2, xmin >= xmax, plus any error
// plot_line raises on the surviving samples (e.g. every f(x) dropped -> empty data).
[[nodiscard]] auto plot_function(const std::function<double(double)>& f, double xmin, double xmax,
                                 int samples, const PlotOptions& opt) -> Result<std::string>;

}  // namespace nimblecas
