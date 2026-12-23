# `nimblecas.execdoc` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/execdoc/execdoc.cppm` · namespace `nimblecas::execdoc`

The **Executable Document Engine** (ROADMAP §7.13 / PRD §2.17 "Live Notebooks") —
turns a Markdown document with embedded CAS code cells into an executed, rendered
document. It was long blocked for want of a text→`Expr` eval surface; the
[`reader`](reader.md) parser unblocks it.

## What it is (and is not)

The engine **emits an HTML/data string** — it is a data bridge, like
[`webexport`](../reference/webexport.md) and [`svgplot`](../reference/svgplot.md).
It does **no** rendering, interactivity, GPU, or WASM; MathJax / KaTeX in the host
page renders the `\( … \)` LaTeX it emits. It executes **exact** CAS operations —
no floating point is introduced by the engine.

## Markdown & cell subset

- An **executable cell** is a fence whose opening line is exactly ` ```nimblecas `,
  closed by a line that is exactly ` ``` ` (an unterminated fence consumes to EOF).
- Any **other** ` ``` ` fence passes through verbatim inside an escaped
  `<pre><code>`.
- Everything else is prose, emitted **HTML-escaped** (no inline Markdown is
  interpreted — this is not a CommonMark parser).

Within a cell, statements are one per line (blanks ignored), each either an
**assignment** `name = <expr>` (single `=`, identifier LHS) or a bare
**expression**. The RHS is parsed, all current bindings are substituted (in order,
so dependencies are transitive), evaluated, and stored/recorded. A statement error
stops that cell but keeps prior bindings.

## Builtins

Only the **outermost** function-call head is treated as a builtin (everything else,
e.g. `sin(x)`, stays a symbolic `apply`):

- `diff(<expr>, <symbol>)` → `differentiate` (the 2nd argument must be a bare
  symbol, taken literally, not substituted; wrong arity / non-symbol → `domain_error`).
- `simplify(<expr>)` → `simplify` (wrong arity → `domain_error`).

## With a library

A caller may pass a [`Library`](library.md), such as `standard_library()`; the module does not
depend on any particular one. Then a cell can call its functions, names stand for values of every
kind, and a plot or diagram (see [`draw`](draw.md)) is put in the HTML as inline SVG. Other values
that are not numbers or expressions are shown as text. The message of a `CallError` is shown.

````markdown
```nimblecas
data = [1, 2, 6]
stats.mean(data)
bar_chart(data)
```
````

`diff` and `simplify` keep their meaning at the root of a statement; inside another call they are
not builtins, so give the derivative a name first. A value that is no expression, such as a list,
used inside one is a `domain_error`. Without a library everything is as described above.

## Public API (namespace `nimblecas::execdoc`)

- `struct CellResult { source, value, latex, error, from_cache, output, message }`: `value` and
  `latex` for numbers and expressions, `output` for a value of any kind.
- `class Session` — `Session()` or `Session(library)`, `execute_cell(src) -> Result<CellResult>`,
  `binding` (as an expression), `value`; bindings are an ordered `vector<pair<string, Value>>`.
- `class DocumentCache` — incremental-execution cache.
- `run_cells(md)` / `run_cells(md, cache) -> Result<vector<CellResult>>` — per-cell
  introspection (exposes `from_cache` / `value` / `error`).
- `run_document(md)` / `run_document(md, cache) -> Result<std::string>` — the HTML.
- Both also take a library as their last argument.

## Incremental caching — soundness first

A cell's key is the hash of its exact source text folded with, for every referenced
bound name, a hash of its value, and with the library's revision. The functions of a library are
assumed to depend only on their arguments. Two defences ensure a cache hit never
surfaces a **stale** result:

1. folding the binding **values** means any upstream change perturbs every
   dependent key; and
2. a key hit is accepted only after a `matches()` re-check of the stored source
   text, library revision and read-set values — a bare hash collision is a
   miss and re-executes.

The read-set (identifier tokens ∩ bound names) is a **sound over-approximation**;
when in doubt the engine re-executes rather than risk a stale value.

## Honesty & safety

- Exact CAS results; no float introduced by the engine.
- A cell error (parse error, unbound symbol as a value, overflow, bad builtin
  arity) is captured into `CellResult.error` and rendered as an inline error box —
  it never aborts the document and is never silently dropped.
- Prose and cell **source** text are HTML-escaped; LaTeX output is intentionally
  not escaped (it is math for MathJax).

## Verified in the tests

`x = 2` then `x^2 + 1` → `5`; cross-cell bindings persist; `diff(x^3, x) → 3x²`;
wrong-arity builtin captured; incremental re-run marks unchanged cells `from_cache`
while a changed cell **and its downstream dependents** re-execute and independent
cells stay cached; a malformed middle cell is captured without aborting neighbours;
prose `<`/`&`/`<b>` is escaped.

Two full worked documents, `docs/examples/pde-multimethod.md` and
`docs/examples/inteq-multimethod.md`, are run end-to-end (and their rendered `\( … \)`
LaTeX fragments asserted verbatim) by `tests/execdoc_multimethod_tests.cpp` — a fuller,
multi-statement, multi-cell exercise of the same session/cache/render pipeline against
manufactured [`pde`](pde.md) and [`inteq`](inteq.md) identities. They double as a live
demonstration of the **builtin-dispatch-at-outermost-call-only** rule above: each
document differentiates a spatial derivative in two separate statements
(`ux = diff(u, x)` then `uxx = diff(ux, x)`) rather than nesting
`diff(diff(u, x), x)`, which would leave the inner call an unevaluated `apply` node.

## See also

- [`reader.md`](reader.md) — the parser that is the cell eval surface.
- [`latex.md`](latex.md) — the `Expr → LaTeX` renderer used for results.
- [`webexport.md`](webexport.md) · [`svgplot.md`](svgplot.md) — sibling data bridges to the web front-end.
- `docs/examples/pde-multimethod.md` · `docs/examples/inteq-multimethod.md` — worked
  executable documents cross-validating [`pde`](pde.md)/[`pdenum`](pdenum.md) and
  [`inteq`](inteq.md) methods through this engine.
