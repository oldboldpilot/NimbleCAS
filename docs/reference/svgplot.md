# `nimblecas.svgplot` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/svgplot/svgplot.cppm`

In-core, standalone SVG-string plotter (ROADMAP §7.11). Given a data series or a
sampled function, it emits a **self-contained `<svg>` string** — line plots,
scatter plots, and function plots — and nothing else. There is **no
interactivity, animation, GPU path, browser, or WASM** here: this is
deterministic static SVG-string generation. It is the drawing substrate a future
WebGPU/WASM interactive front-end or a notebook exporter (the rest of §7.11)
would render or extend. The exact-vs-numerical boundary is sharp and deliberate:
**all arithmetic is IEEE `double`**, because pixel coordinates are for
*rendering*, not exact symbolic math. What *is* pinned exactly is the
data-space → pixel **mapping** and the output *text*: coordinates are formatted
with a fixed 3-decimal precision (`{:.3f}`) in a stable attribute order via
locale-independent `std::format`, so the emitted string is byte-reproducible and
directly assertable — no locale group separators ever appear. This module does
not build on the `Expr` tower; it consumes plain `double` spans and callbacks.

```cpp
import nimblecas.svgplot;
```

Depends on [`core`](core.md) (for `Result<T>` and `MathError`).

## The data-space → pixel mapping

The data box `[xmin,xmax] × [ymin,ymax]` maps onto the inner plot rectangle
`[margin, width−margin] × [height−margin, margin]`. SVG's y-axis grows
**downward**, so the data y-axis is **flipped** — data `ymin` sits at the bottom,
`ymax` at the top:

```
px = margin        + (x − xmin) / (xmax − xmin) * (width  − 2·margin)
py = (height−margin) − (y − ymin) / (ymax − ymin) * (height − 2·margin)
```

The data range is **auto-scaled** from the input (`minmax` over the series). A
**degenerate axis** — all `xs` equal, or all `ys` equal — is padded symmetrically
about the common value (pad = `|value|·0.5`, or `1.0` when that is not above the smallest normal double), so
a flat series renders at the axis centre (e.g. mid-height) instead of dividing by
zero. This padding is internal; there is no public knob for it.

## Rendering options

### `struct PlotOptions`

Plain aggregate of rendering knobs, passed by `const&` to every entry point.
Defaults give a 640×480 canvas with a 40 px margin, a black stroke, axes drawn,
and no title.

| Field | Type | Default | Meaning |
| :--- | :--- | :--- | :--- |
| `width` | `int` | `640` | Canvas width in pixels. Must be `> 0` and satisfy `2·margin < width`. |
| `height` | `int` | `480` | Canvas height in pixels. Must be `> 0` and satisfy `2·margin < height`. |
| `margin` | `int` | `40` | Border between canvas edge and inner plot rect. Must be `≥ 0` and leave a non-empty inner rectangle. |
| `stroke` | `std::string` | `"black"` | Stroke colour for the polyline / scatter dots. XML-escaped on emission. |
| `title` | `std::string` | `""` | If non-empty, emitted as an accessible `<title>` plus a centred `<text>` caption; XML-escaped first. |
| `axes` | `bool` | `true` | When `true`, emit a `#888888` framing `<rect>` plus a bottom (x) and a left (y) axis `<line>`. |

## Plotting functions

All three are free functions in namespace `nimblecas`, `[[nodiscard]]`, and
return `Result<std::string>` (the complete `<svg>…</svg>` document on success).
`plot_scatter` and `plot_line` share identical validation (via an internal
`Mapper`); `plot_function` samples first, then delegates to `plot_line`.

| Function | Signature | Behavior |
| :--- | :--- | :--- |
| `plot_line` | `auto plot_line(std::span<const double> xs, std::span<const double> ys, const PlotOptions& opt) -> Result<std::string>` | Render a single `<polyline>` through the mapped `(xs[i], ys[i])`. Range auto-scaled and degenerate-padded. |
| `plot_scatter` | `auto plot_scatter(std::span<const double> xs, std::span<const double> ys, const PlotOptions& opt) -> Result<std::string>` | Render one `<circle r="3.000">` per point at its mapped pixel centre. Same auto-scale, padding, and error conditions as `plot_line`. |
| `plot_function` | `auto plot_function(const std::function<double(double)>& f, double xmin, double xmax, int samples, const PlotOptions& opt) -> Result<std::string>` | Sample `f` at `samples` evenly spaced `x` in `[xmin, xmax]` (both ends inclusive; the final sample is anchored exactly at `xmax` to avoid step drift), **drop** any `x` whose `f(x)` is non-finite (NaN/±inf, e.g. `1/x` at `x = 0`), then delegate to `plot_line` on the survivors. |

### Emitted document shape

Every successful call yields a document that starts with
`<svg xmlns="http://www.w3.org/2000/svg" width="…" height="…" viewBox="0 0 W H">`
and ends with `</svg>`. Between them, in fixed order: the optional
`<title>`/`<text>`; then (when `axes` is `true`) the framing `<rect>` and two axis
`<line>`s; then the data mark — a single `<polyline fill="none" stroke="…">` for
`plot_line`/`plot_function`, or a run of `<circle>` elements for `plot_scatter`.
`stroke` and `title` text are XML-escaped (`&`, `<`, `>`, `"`, `'`), with `&`
escaped first so introduced entities are not re-escaped.

## Error model

Failures return `MathError::domain_error`, except the size limit, which is
`MathError::not_implemented`. This module raises no other error. Non-finite input is **rejected**, not emitted — a NaN/inf would defeat the
range scan (NaN comparisons are all false) and leak a literal `"nan"`/`"inf"` into
the SVG.

| Condition | Error |
| :--- | :--- |
| `xs.size() != ys.size()` (length mismatch) | `MathError::domain_error` |
| `xs.empty()` (nothing to plot) | `MathError::domain_error` |
| `opt.width <= 0` or `opt.height <= 0` | `MathError::domain_error` |
| `opt.margin < 0` (negative margin) | `MathError::domain_error` |
| `2·margin >= width` or `2·margin >= height` (no inner plot area) | `MathError::domain_error` |
| Any non-finite value in `xs` or `ys` (direct `plot_line`/`plot_scatter` input) | `MathError::domain_error` |
| `plot_function`: `samples < 2` | `MathError::domain_error` |
| `plot_function`: `xmin >= xmax` (empty/inverted domain), or a non-finite `xmin` or `xmax` | `MathError::domain_error` |
| `plot_line` / `plot_scatter` with more than 100 000 points; `plot_function` with more than 100 000 samples | `MathError::not_implemented` |
| `plot_function`: every `f(x)` non-finite → empty surviving data → `plot_line` | `MathError::domain_error` |

There is no floating-point overflow contract here: this is `double` rendering
arithmetic, not the overflow-checked `int64`/`Rational` exact core.

## Worked examples

The block below is copied from the `line_coordinate_mapping_is_exact` test in `tests/svgplot_tests.cpp`. The test expects the polyline `points` attribute to be `10.000,90.000 50.000,10.000 90.000,90.000`.

```cpp
[[nodiscard]] auto tiny() -> PlotOptions {
    PlotOptions o;
    o.width = 100;
    o.height = 100;
    o.margin = 10;
    return o;
}

        .test("line_coordinate_mapping_is_exact",
              [](TestContext& t) {
                  // xs={0,1,2}, ys={0,1,0}: xmin=0,xmax=2,ymin=0,ymax=1.
                  //   x=0 -> px=10, x=1 -> px=50, x=2 -> px=90.
                  //   y=0 -> py=90 (bottom, flipped), y=1 -> py=10 (top).
                  std::vector<double> xs{0.0, 1.0, 2.0};
                  std::vector<double> ys{0.0, 1.0, 0.0};
                  auto r = plot_line(xs, ys, tiny());
                  t.expect(r.has_value(), "plot_line succeeds on valid tiny series");
                  const std::string& s = r.value();
                  t.expect(has(s, "points=\"10.000,90.000 50.000,10.000 90.000,90.000\""),
                           "polyline points carry the exact hand-computed pixels");
              })
```

## See also

- [`nimblecas.core`](core.md) — the `Result<T>` / `MathError` error model this
  module reports through.
- [`nimblecas.latex`](latex.md) — the sibling static exporter (ROADMAP §7.12):
  AST → LaTeX, as this is data → SVG.
- [`nimblecas.gpu`](gpu.md) — the batch numeric offload module. It has no rendering path,
  so the §7.11 interactive front-end would not get one from it.
- [Documentation hub](../Index.md)
