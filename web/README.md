# NimbleCAS Viewer

A self-contained WebGPU document + plotting viewer for [NimbleCAS](../README.md).
It renders documents produced by the C++ `webexport` module: prose (Markdown
subset), math (LaTeX → native MathML), and plots (real WebGPU pipeline with a
Canvas2D fallback). **No build toolchain, no network, no external files.**

## How to open

- **Simplest:** double-click `web/index.html` (or open it in Chrome via
  `File → Open`). It is fully standalone — inline CSS/JS/WGSL and an embedded
  sample document, so it renders immediately.
- **As a claude.ai Artifact:** paste the contents of `index.html`. Everything is
  inline, so it satisfies the strict Artifact CSP (no external hosts).
- **Module version with the live CAS:** open **`app.html`** — the ready-made shell
  that loads the split ES modules (`app.js` + `renderer.js`) **and** the real
  in-browser CAS engine (see below). It renders the WebGPU/Canvas2D plots *and*
  evaluates executable `nimblecas` cells and the live CAS box. Because the ES
  modules and the `.wasm` are fetched, serve it over `http(s)://` (e.g.
  `python -m http.server`); `index.html`, by contrast, needs no server.

`index.html` is the authoritative zero-dependency viewer and always works on its
own (no CAS engine, to keep it `file://`-openable). `app.html` is the fuller
served build that adds the live WASM CAS.

## In-browser CAS engine (WebAssembly)

Beyond the viewer, the **real exact engine** runs in the browser via WebAssembly — not
just the freestanding numeric kernel. `nimblecas.js` + `nimblecas.wasm` (~434 KB) are the
symbolic core **plus** the exact linear-algebra chain — `core, parallel, simd,
polynomial, ratpoly, matrix, symbolic, cache, simplify, latex, reader, evalnum` — compiled with Emscripten (see
[`docs/architecture/wasm-build.md`](../docs/architecture/wasm-build.md); rebuild with
[`scripts/build-wasm-slice.sh`](../scripts/build-wasm-slice.sh)).

- **`cas-repl.html`** is a minimal in-browser REPL over the engine: type an
  expression → it is parsed, simplified, and rendered as LaTeX (MathJax). Because it
  fetches `nimblecas.wasm`, serve it over `http(s)://` (e.g. `python -m http.server`),
  not `file://`.
- **API:** three functions, registered with embind:
  - `nimblecas_eval_latex(text) -> string` — text → parse → simplify →
    LaTeX, exact over ℚ. `2/4 + 1/4` yields `\frac{3}{4}`, not a float.
  - `nimblecas_matrix_det_latex(text) -> string` — `"a,b;c,d"` (semicolon
    rows, comma cells) → the exact determinant → LaTeX, exercising the linear-algebra
    chain (`matrix → ratpoly → polynomial → simd`). `1,2;3,4` yields `-2`;
    `1/2,1;1,1` yields `-\frac{1}{2}`.
  - `nimblecas_sample_function_json(expr, x0, x1, n) -> string` — sample `y = f(x)` at `n` points evenly spanning `[x0, x1]`, each
    evaluated through the exact engine's numeric evaluator (`evalnum`: exact ℚ collapsed
    to an IEEE double only at the leaves), returning `{"points":[[x,y],...]}` — the
    `points` array a `PlotSpec` series consumes. The independent variable is `"x"`. A
    sample that cannot be evaluated (unbound symbol, domain error, non-finite) is
    **omitted, never fabricated**; a parse failure, `n < 1`, a non-finite range, or a
    function with no finite sample returns `{"error":"…"}`.

  Call them as methods of the module, `Module.nimblecas_eval_latex(text)`. All
  are total — a parse/eval failure or a non-square/non-numeric matrix returns a LaTeX
  `\text{…}` marker (or a JSON `{"error":…}` for the sampler) rather than throwing or
  guessing.

The served `app.html` build wires this engine into the document front-end (the
[`execdoc`](../docs/reference/execdoc.md) engine's browser counterpart): executable
`nimblecas` / `nimblecas-det` cells, a live CAS box, **`plot-fn` cells** that sample
`f(x)` through `nimblecas_sample_function_json` and draw it via the WebGPU/Canvas2D
renderer, and **cell CRUD** — per-block move-up/down/delete tools plus an add-cell
toolbar (prose / math / CAS / determinant / plot-f(x)). Edits are live in the browser;
`index.html` remains the zero-dependency static viewer (no engine, no editing).

## The whole library

**`library.html`** loads the entire `standard_library` — `2219` functions from `322` modules, plus
documents and graphics — built with `scripts/build-wasm-slice.sh <repository> <output> library`.
The slice engine loads at once; the library loads in a Web Worker and takes over. Put
`nimblecas_library.js` and `nimblecas_library.wasm` (8.6 MB total, 2.4 MB gzip) next to it.
Needs Emscripten 7.0.0 or later.

**API:** `new Library()`, `ready`, `evaluate(text)` → `{kind, text, latex, picture}`,
`document(markdown)`, `functions()`, `forget()`, `cancel()`, `close()`.
See `web/library.js` for the client and `src/wasm/library_entry.cpp` for the engine.

```js
import { Library } from './library.js';
const library = new Library();
const { kind, picture } = await library.evaluate('plot(sin(x), x, 0, 6)');   // SVG
```

`cancel()` ends the worker and starts another, because a calculation cannot be interrupted: the
names that `evaluate` bound are lost. The same happens when the engine breaks down, and the calls
that wait are rejected. Serve `.wasm` as `application/wasm`, and compressed.

Tests, under node: `node tests/wasm/library_test.mjs <output directory>` and
`node tests/wasm/latex_test.mjs`.

## Browser requirements

- **WebGPU path:** Chrome/Edge 113+ (desktop) with WebGPU enabled (default on
  recent versions). The viewer feature-detects `navigator.gpu` and requests an
  adapter/device.
- **Canvas2D fallback:** if `navigator.gpu` is absent, no adapter/device can be
  acquired, or a per-plot GPU render throws, the viewer automatically renders
  the identical plot with Canvas2D. Any modern browser (including Firefox and
  Safari) therefore works. A badge in the header shows **"WebGPU"** or
  **"Canvas2D fallback"** so you always know which backend is live.
- **MathML:** rendered natively (Chrome/Edge 109+, Firefox, Safari all support
  MathML Core). Unsupported LaTeX degrades to the raw source in a styled `code`
  span, so nothing breaks on older engines.

## JSON contract (consumed)

```jsonc
// PlotSpec
{
  "type": "plot",
  "title": "string",
  "xLabel": "string",
  "yLabel": "string",
  "xRange": [min, max],        // or null -> auto-fit from points
  "yRange": [min, max],        // or null -> auto-fit from points
  "series": [
    {
      "kind": "line" | "scatter",
      "label": "string",
      "color": "#rrggbb",       // optional; falls back to a categorical palette
      "points": [[x, y], ...]
    }
  ]
}

// Document
{
  "type": "document",
  "title": "string",
  "blocks": [
    { "kind": "prose", "text": "markdown-subset string" },
    { "kind": "math",  "latex": "latex-subset string" },
    { "kind": "plot",  "plot": PlotSpec }
  ]
}
```

Use **Load document…** in the header to load any JSON matching this contract; it
re-renders in place. The embedded sample remains the default. A ready-made
`sample-document.json` is included to try the loader.

### Prose (Markdown subset)

Headings `#`, `##`, `###`; `**bold**`; `` `code` ``; blank-line-separated
paragraphs; and `-`/`*` unordered lists. All text is HTML-escaped first.

### Math (LaTeX → MathML subset)

**Supported:** `\frac{}{}`, superscript `^`, subscript `_` (and combined
`^`+`_` → `msubsup`), `\sqrt{}`, `{}` grouping, Greek letters (`\pi \alpha
\beta \gamma \delta \theta \lambda \mu \sigma \phi \omega`, upper- and
lowercase, plus more), common operators (`\cdot \times \div \pm \le \ge \neq
\approx \int \sum \prod \infty \partial \to \in \cup \cap …`), function names
(`\sin \cos \tan \arcsin \arccos \arctan \log \ln \exp \det \lim …` as upright identifiers),
`\operatorname{name}` for custom function names, numbers, identifiers, and basic operators
`+ - = ( )`. `\left`/`\right` delimiters are accepted (rendered as plain operators).

**Falls back to source:** any **unknown command** (e.g. `\begin{matrix}`,
`\overline`, `\hat`, environments/matrices, `\text`, alignment) causes the whole
block to display the original LaTeX in a styled `code` span. The converter is
intentionally small and correct for the common inline cases, not a full LaTeX
engine.

## Rendering backends

| Backend  | When it runs | What it draws |
|----------|--------------|---------------|
| WebGPU   | `navigator.gpu` present **and** adapter+device acquired | One triangle-list pipeline (WGSL in `shaders.wgsl`). Panel, gridlines, axis border, line series as triangulated quad strips (width honored), scatter as point quads. Axis/tick/title/legend **text** is drawn by a Canvas2D overlay on top (WebGPU cannot draw text). |
| Canvas2D | WebGPU absent/unavailable, or a GPU render throws | Identical geometry + text via the 2D context. Fully independent code path. |

Data→clip-space mapping honors `xRange`/`yRange`, auto-fitting (with 5% padding)
when either is `null`. Colors, ticks, and layout are shared so the two backends
match pixel-for-pixel in layout.

## Optional live-compute WASM hook

The **"Sample a polynomial live"** control evaluates a cubic across `x ∈ [−4, 4]`
and plots it through the active renderer.

**Assumed contract:** a same-directory `kernel.wasm` — a freestanding module
exporting:

- `memory` — a `WebAssembly.Memory`
- `coeff_buffer() -> i32` — the byte offset in `memory` of the coefficient buffer.
- `poly_eval_buffer(n: i32, x: f64) -> f64` — Horner evaluation of the first `n`
  little-endian `f64` coefficients `c0..c_{n-1}` in that buffer (so `p(x) = Σ c_k·x^k`).

The viewer writes the coefficients into `memory` at `coeff_buffer()`, then
calls `poly_eval_buffer` per sample. If `kernel.wasm` is absent, lacks these exports,
or fails to instantiate (e.g. wrong MIME under `file://`), the **identical**
polynomial is evaluated in plain JavaScript instead. A tag shows whether the
WASM kernel or the JS kernel produced the samples.

The kernel in this repository is [`src/webkernel/kernel.cpp`](../src/webkernel/kernel.cpp); see
[`docs/reference/webkernel.md`](../docs/reference/webkernel.md).

## Browser-compatibility caveats

- **WebGPU** is desktop-first. On browsers/OSes without it (Safari <18, older
  Firefox, most mobile) the badge reads "Canvas2D fallback" and everything still
  works.
- **`fetch()` under `file://`** is blocked by browsers, so the WASM hook and the
  module-version WGSL fetch will silently fall back when `index.html` is opened
  directly from disk. This is by design — `index.html` embeds its WGSL and works
  regardless; only the optional WASM path needs `http(s)://` to load a real
  kernel. Serve the folder (`python -m http.server`) to exercise WASM.
- **Line joins** in the WebGPU path use simple per-segment quads (no miter
  joins); at very sharp angles with thick lines you may see tiny gaps. The
  Canvas2D path uses rounded joins. Both are fine for typical data curves.
- **devicePixelRatio** is capped at 2 for the canvas backing store to bound
  memory on high-DPI displays.
