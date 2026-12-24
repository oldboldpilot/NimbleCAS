// NimbleCAS JSON export bridge — serialize CAS plot data and documents to a fixed
// JSON contract a browser front-end will render.
// @author Olumuyiwa Oluwasanmi
//
// This is the DATA BRIDGE for the WebGPU/WASM front-end. There is NO rendering,
// interactivity, GPU, or WASM here: this module hand-rolls a deterministic JSON
// string (no external JSON library) that a front-end later renders. It is the JSON
// analogue of nimblecas.svgplot.
//
// Honesty (Rule 32 & project policy): this is a lossless data bridge. Plot points are
// the exact doubles the CAS produced — each number is emitted as its SHORTEST
// round-trippable decimal (std::format's default float form == std::to_chars), so it
// parses back to the identical IEEE double (no precision is discarded, and values are
// NOT pixel-mapped — unlike svgplot, which maps to pixels for drawing). Math blocks
// carry the LaTeX the nimblecas.latex module emits. No rendering claims are made here;
// rendering is the front-end's job.
//
// Emitted JSON contract:
//   PlotSpec:
//     {"type":"plot","title":<str>,"xLabel":<str>,"yLabel":<str>,
//      "xRange":[<num>,<num>]|null,"yRange":[<num>,<num>]|null,
//      "series":[{"kind":"line"|"scatter","label":<str>,"color":"#rrggbb",
//                 "points":[[x,y],...]}]}
//   Document:
//     {"type":"document","title":<str>,"blocks":[
//        {"kind":"prose","text":<str>} | {"kind":"math","latex":<str>}
//        | {"kind":"plot","plot":<PlotSpec>} ]}
//
// Numbers are emitted as their shortest round-trippable decimal via std::format, so
// output is byte-reproducible, locale-independent (no group separators), and lossless.
// Strings are JSON-escaped ("\"", "\\", control chars, and '<'/'>' as </> so
// the payload is safe to inline inside an HTML <script> block). Non-finite x/y (NaN/
// ±inf) are rejected with MathError::domain_error exactly as svgplot does.
//
// Conforms to config/cpp_details.txt: C++23 modules, `import std`, trailing return
// types, no owning raw pointers, std::expected error handling (no exceptions),
// [[nodiscard]].

export module nimblecas.webexport;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.latex;

export namespace nimblecas {

// The two series shapes the front-end can render.
enum class SeriesKind : std::uint8_t { line, scatter };

// Options common to a whole PlotSpec (analogous to svgplot's PlotOptions). `color`
// and `label` seed the single series produced by plot_spec_line/scatter/function; the
// multi-series builder takes per-series colour/label from each Series instead. The
// optional ranges emit `[lo,hi]` when set and `null` when absent; when present they
// must be finite (domain_error otherwise).
struct PlotSpecOptions {
    std::string title;
    std::string xLabel;
    std::string yLabel;
    std::string color = "#1f77b4";  // default series colour (a valid #rrggbb)
    std::string label;
    std::optional<std::pair<double, double>> xRange = std::nullopt;
    std::optional<std::pair<double, double>> yRange = std::nullopt;
};

// One data series: its kind, front-end label/colour, and the raw (xs, ys) the CAS
// produced. xs.size() must equal ys.size() and all values must be finite.
struct Series {
    SeriesKind kind = SeriesKind::line;
    std::string label;
    std::string color = "#1f77b4";
    std::vector<double> xs;
    std::vector<double> ys;
};

// Single-series line PlotSpec JSON. Errors (MathError::domain_error): xs/ys length
// mismatch, empty data, any non-finite x/y, or a non-finite option range.
[[nodiscard]] auto plot_spec_line(std::span<const double> xs, std::span<const double> ys,
                                  const PlotSpecOptions& opt) -> Result<std::string>;

// Single-series scatter PlotSpec JSON. Same validation as plot_spec_line.
[[nodiscard]] auto plot_spec_scatter(std::span<const double> xs, std::span<const double> ys,
                                     const PlotSpecOptions& opt) -> Result<std::string>;

// Sample f at `samples` evenly spaced x in [xmin,xmax] (both ends inclusive), dropping
// any x whose f(x) is non-finite (mirrors svgplot::plot_function), then delegate to
// plot_spec_line. Errors (domain_error): samples < 2, xmin >= xmax, plus any error
// plot_spec_line raises on the surviving samples (e.g. every f(x) dropped -> empty).
[[nodiscard]] auto plot_spec_function(const std::function<double(double)>& f, double xmin,
                                      double xmax, std::size_t samples,
                                      const PlotSpecOptions& opt) -> Result<std::string>;

// Combine several series into one multi-series PlotSpec JSON (svgplot has no
// multi-series entry point). Each series is validated as in plot_spec_line; the shared
// title/labels/ranges come from `opt` (its color/label are ignored — series carry
// their own). Errors (domain_error): no series, or any series failing validation.
[[nodiscard]] auto plot_spec_multi(std::span<const Series> series,
                                   const PlotSpecOptions& opt) -> Result<std::string>;

// ---------------------------------------------------------------------------
// Document blocks (a type-safe union of the three block kinds).
// ---------------------------------------------------------------------------
struct ProseBlock {
    std::string text;
};
struct MathBlock {
    std::string latex;  // a LaTeX math string (as nimblecas.latex emits, no $ delims)
};
struct PlotBlock {
    std::string plot;  // an already-serialized PlotSpec JSON (from a plot_spec_* call)
};
using Block = std::variant<ProseBlock, MathBlock, PlotBlock>;

// Block constructors. math_block has two spellings: a raw LaTeX string, or an Expr
// wired through nimblecas.latex::to_latex.
[[nodiscard]] auto prose_block(std::string_view text) -> Block;
[[nodiscard]] auto math_block(std::string_view latex) -> Block;
[[nodiscard]] auto math_block(const Expr& e) -> Block;
[[nodiscard]] auto plot_block(std::string plot_json) -> Block;

// Assemble a Document JSON from a title and an ordered list of blocks. Errors
// (domain_error): a PlotBlock whose payload is not a JSON object (empty or not
// starting with '{').
[[nodiscard]] auto document_to_json(std::string_view title,
                                    const std::vector<Block>& blocks) -> Result<std::string>;

}  // namespace nimblecas
