# `nimblecas.execdoc` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/execdoc/execdoc.cppm` · namespace `nimblecas::execdoc`

The **executable document engine** turns a Markdown document with embedded CAS code cells into an
executed, rendered document. Each cell is read with the [`reader`](reader.md) parser, which turns
text into an `Expr`.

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
**expression**. A line that leaves a bracket open continues on the next lines.
The RHS is parsed, all current bindings are substituted (in order,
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

This example is the test `a_library_runs_calls_and_binds_every_kind_of_value` in
`tests/execdoc_tests.cpp`. The cell is run with `standard_library()`:

```cpp
Session s{nimblecas::standard_library()};
const auto r = s.execute_cell("data = [1, 2, 6]\nm = stats.mean(data)\nm * 2");
// r->value is 6. data stays a list. "data + 1" is an error: a list is not a number.
```

`diff` and `simplify` keep their meaning at the root of a statement; inside another call they are
not builtins, so give the derivative a name first. A value that is no expression, such as a list,
used inside one is a `domain_error`. Without a library everything is as described above.

## Public API (namespace `nimblecas::execdoc`)

- `struct CellResult { source, value, latex, error, from_cache, output, message }`: `source` is the
  cell text. `value` (an `Expr`) and `latex` are set for a number or an expression. `output` is the
  value of any kind. `error` is the captured `MathError` when the cell failed; then `value`,
  `latex` and `output` are empty. `message` is the text the library gave for the error, if any.
  `from_cache` is set when the result was reused from a cache.
- `using Bindings = std::vector<std::pair<std::string, Value>>` — bound names and their values, in
  binding order.
- `struct CachedCell { source, read_bindings, delta, result, library_revision }` — a stored cell.
  `read_bindings` is the snapshot of the names the cell reads, in the order of the session. `delta` is the
  bindings the cell made, replayed on a cache hit. `library_revision` is 0 without a library.
  `matches(src, snap, revision)` is true only when the source, the revision and the read-set
  values are all equal, so a hash collision is caught.
- `class Session` — the bindings and the evaluator. `Session()` runs without a library;
  `Session(library)` takes a `const Library&` that must outlive the session.
  - `execute_cell(src) -> Result<CellResult>`: runs the cell. A cell error is inside the result, not
    the error branch, so the outer result is always a value.
  - `execute_cell_tracked(src)`: the same, and also returns the bindings the cell made.
  - `referenced_bindings(src)`: the bound names that the cell's text uses, in the order of the session.
  - `apply_bindings(delta)`: puts bindings back without running the cell.
  - `binding(name)`: the bound value as an `Expr`, or nothing.
  - `value(name)`: the bound value as a `Value`, or nothing.
  - `bindings()`: all the bindings, in order.
  - `clear()`: removes all the bindings.
- `class DocumentCache` — stores executed cells for a later run.
  - `lookup(key, src, snap, revision)`: the stored cell when it matches exactly, otherwise nothing.
  - `store(key, entry)`: keeps a cell under its key.
  - `size()`, `clear()`.
- `run_cells(md)` / `run_cells(md, cache)` -> `Result<vector<CellResult>>`: each cell's result, in
  order. Exposes `from_cache`, `value` and `error` for each cell.
- `run_document(md)` / `run_document(md, cache)` -> `Result<std::string>`: the HTML of the document.
- `run_cells` and `run_document` also have overloads that take a `const Library&` as their last
  argument.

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
- [`../guides/gallery.md`](../guides/gallery.md) — an example of every figure function.
- `docs/examples/pde-multimethod.md` · `docs/examples/inteq-multimethod.md` — worked
  executable documents cross-validating [`pde`](pde.md)/[`pdenum`](pdenum.md) and
  [`inteq`](inteq.md) methods through this engine.
