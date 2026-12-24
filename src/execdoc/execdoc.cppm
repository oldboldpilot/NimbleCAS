// NimbleCAS executable document engine — "Live Notebooks" (ROADMAP 7.13 / PRD 2.17).
// @author Olumuyiwa Oluwasanmi
//
// Turns a Markdown document with embedded CAS code cells into an EXECUTED, rendered
// HTML document. Previously blocked, this feature is now unblocked because a text ->
// Expr reader (nimblecas.reader) exists: cells are parsed with `parse`, evaluated
// against a running session of symbolic bindings, and rendered to LaTeX for a
// MathJax/KaTeX-equipped host page.
//
// ---------------------------------------------------------------------------
// DATA-BRIDGE HONESTY BOUNDARY (project core discipline; cf. nimblecas.webexport
// and nimblecas.svgplot).
// ---------------------------------------------------------------------------
// This module EMITS an HTML/data string. It performs NO rendering, layout,
// interactivity, GPU, or WASM work, and it does NOT bundle a math typesetter: each
// cell result is emitted as a LaTeX fragment wrapped in the MathJax inline
// delimiters `\( ... \)`. Loading MathJax/KaTeX and actually typesetting is the HOST
// PAGE's responsibility. The engine executes EXACT CAS operations: a cell's value is
// the exact Expr the symbolic core produced, rendered by nimblecas.latex. No floating
// point is introduced by the engine itself (a cell may still contain a double leaf if
// the user wrote one — that is the user's number, not ours).
//
// A cell error (reader syntax error, overflow surfaced by simplify, a builtin used
// with the wrong arity/argument shape) is CAPTURED into CellResult.error and rendered
// as an inline error box. It never aborts the whole document and is never silently
// dropped: the document still renders, and cells before/after an errored cell are
// unaffected (Rule 32 — railway errors, no exceptions).
//
// ---------------------------------------------------------------------------
// SUPPORTED MARKDOWN SUBSET (deliberately small — this is NOT a CommonMark parser).
// ---------------------------------------------------------------------------
// The document is split, line by line, into an ordered list of blocks:
//   * An EXECUTABLE CODE CELL is opened by a line whose trimmed text is exactly
//     "```nimblecas" and closed by a line whose trimmed text is exactly "```". Only
//     this fence language is executed. The lines in between are the cell source.
//   * Any OTHER fenced block (a line starting with "```" that is not "```nimblecas")
//     passes through VERBATIM: its fence lines and body are emitted, HTML-escaped,
//     inside a <pre><code> block and are NOT executed.
//   * Everything else is PROSE: consecutive non-fence lines are gathered into a prose
//     block and emitted HTML-escaped (no Markdown inline formatting is interpreted —
//     prose text is passed through, only made HTML-safe).
// An unterminated "```nimblecas" fence consumes the remainder of the document as one
// cell (no exception; the trailing cell is still executed).
//
// ---------------------------------------------------------------------------
// CELL / SESSION SEMANTICS.
// ---------------------------------------------------------------------------
// A Session holds an ORDERED list of bindings (name -> Expr). A cell is a sequence of
// statements, one per line; blank lines are ignored. A line that leaves a bracket open goes on
// in the next ones. Each statement is either:
//   * an ASSIGNMENT `name = <expr>` where `name` is an identifier
//     ([A-Za-z_][A-Za-z0-9_]*) and `=` is a single '=' (not '=='/'<='/'>='/'!='):
//     the RHS is parsed, all currently-bound names are substituted into it, the
//     result is evaluated (see below), the binding name -> value is stored (updated in
//     place if it already exists), and the value becomes the statement result; or
//   * a bare EXPRESSION: parsed, bound names substituted, evaluated, value recorded.
// The CellResult carries the LAST statement's value/LaTeX. If a statement errors, the
// cell stops at that statement, records the error, and keeps any bindings earlier
// statements already made.
//
// Substitution applies every current binding, in binding order, via
// nimblecas::substitute; because later bindings are applied after earlier ones, a
// binding that refers to an earlier symbol resolves transitively.
//
// BUILTINS (mapped from the ROOT FunctionNode head to an engine call BEFORE the
// generic simplify; only the outermost call is a builtin — nested calls stay
// symbolic):
//   * diff(<expr>, <symbol>)  -> nimblecas::differentiate(subst(<expr>), <symbol>).
//                                The 2nd argument must be a bare symbol and is taken
//                                literally (NOT substituted); wrong arity or a
//                                non-symbol 2nd argument -> MathError::domain_error.
//   * simplify(<expr>)        -> nimblecas::simplify(subst(<expr>)); wrong arity ->
//                                MathError::domain_error.
// Any other function head (e.g. f(x), sin(x)) is NOT a builtin: it is evaluated
// generically (substitute + simplify) and therefore remains a symbolic apply(...).
//
// ---------------------------------------------------------------------------
// WITH A LIBRARY.
// ---------------------------------------------------------------------------
// A caller may pass a nimblecas::Library (nimblecas.standard_library, or one of its own). Then
// each statement is evaluated by it: calls of its functions run, names stand for values of every
// kind (numbers, lists, text, graphics), and a plot or a diagram is put in the HTML as inline
// SVG. diff and simplify at the root keep their meaning above; they are not builtins inside
// another call. A value that is no expression cannot be used inside one (domain_error).
// Without a library nothing of this applies.
//
// ---------------------------------------------------------------------------
// INCREMENTAL EXECUTION & CACHE-SOUNDNESS RULE.
// ---------------------------------------------------------------------------
// A DocumentCache memoises executed cells. A cell's cache key folds a hash of its
// exact source text with, for each currently-bound name the cell REFERENCES (the
// read-set), that binding's structural_hash. On a cache hit the stored result is
// reused (marked from_cache) and the bindings the cell produced are replayed into the
// session so downstream cells see them. A changed cell gets a different source hash ->
// re-executes; a cell whose read-set binding values changed (because an upstream cell
// changed) gets a different key -> re-executes; cells that read nothing that changed
// keep their key -> stay cached.
//
// SOUNDNESS: the cache MUST NEVER surface a stale value. Two defences:
//   (1) the read-set folds the actual binding *values* (structural_hash), so any
//       upstream change perturbs every dependent key; and
//   (2) a key hit is only accepted after VERIFYING the stored source text and the
//       stored read-set bindings are equal/equivalent to the current ones — a mere
//       structural_hash collision is treated as a miss and re-executed.
// The order of the bindings counts too, because they are substituted one after the other.
// With a library the key also holds its revision, so that results of one library are never
// given for another; the functions of a library are assumed to depend only on their arguments.
// The read-set is a sound over-approximation (every currently-bound name that appears
// as an identifier token in the source is included); when in doubt we re-execute, we
// never show an old result.
//
// Conforms to config/cpp_details.txt: C++23 named modules, `import std`, trailing
// return types, no owning raw pointers, std::expected error handling (no exceptions),
// [[nodiscard]].

export module nimblecas.execdoc;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.diff;
import nimblecas.latex;
import nimblecas.reader;
import nimblecas.graphics;
import nimblecas.library;

export namespace nimblecas::execdoc {

// ---------------------------------------------------------------------------
// Result of executing one code cell.
// ---------------------------------------------------------------------------
// `value`/`latex` are the last statement's exact value and its LaTeX rendering when
// the cell succeeded and the value is a number or an expression; `output` is the value of any
// kind; `error` holds the captured MathError when it did not succeed (in which case `value`,
// `latex` and `output` are empty), and `message` what the library said of it, if anything. `from_cache` is set by the document
// driver when the result was reused from a DocumentCache.
struct CellResult {
    std::string source;
    std::optional<Expr> value;
    std::string latex;
    std::optional<MathError> error;
    bool from_cache{false};
    std::optional<Value> output{};
    std::string message{};
};

// Bound names and their values.
using Bindings = std::vector<std::pair<std::string, Value>>;

// ---------------------------------------------------------------------------
// A cached, previously-executed cell (public because it appears in DocumentCache's
// interface). `read_bindings` is the verified read-set snapshot (in the order of the session);
// `delta` is the set of bindings the cell produced, replayed on a cache hit.
// ---------------------------------------------------------------------------
struct CachedCell {
    std::string source;
    Bindings read_bindings;
    Bindings delta;
    CellResult result;
    std::uint64_t library_revision{0};  // 0 when run without a library

    // Exact-match guard against hash collisions: same source text, library and read-set (names
    // and values equal, in the same order, since a value can depend on the order of substitution).
    [[nodiscard]] auto matches(std::string_view src, const Bindings& snap, std::uint64_t revision = 0) const
        -> bool;
};

// ---------------------------------------------------------------------------
// A running notebook session: an ordered list of name -> Expr bindings and the cell
// evaluator that reads and extends them.
// ---------------------------------------------------------------------------
class Session {
public:
    Session() = default;
    // `library` must outlive the session.
    explicit Session(const Library& library) : library_(library) {}

    // Execute one cell's source, mutating the session bindings. The outer Result is
    // always a value: a cell error is captured inside CellResult.error (honesty rule),
    // never returned as the error branch.
    [[nodiscard]] auto execute_cell(std::string_view src) -> Result<CellResult>;

    // Execute one cell and also report the bindings it created/updated (for the
    // document cache to replay on a later hit).
    [[nodiscard]] auto execute_cell_tracked(std::string_view src)
        -> std::pair<CellResult, Bindings>;

    // The currently-bound names the given cell source references, in the order of the session —
    // the read-set used to key the incremental cache.
    [[nodiscard]] auto referenced_bindings(std::string_view src) const -> Bindings;

    // Replay a set of bindings (used on a cache hit instead of re-executing).
    auto apply_bindings(const Bindings& delta) -> void;

    // The value of a name as an expression, and as it is.
    [[nodiscard]] auto binding(std::string_view name) const -> std::optional<Expr>;
    [[nodiscard]] auto value(std::string_view name) const -> std::optional<Value>;
    [[nodiscard]] auto bindings() const -> std::span<const std::pair<std::string, Value>> {
        return bindings_;
    }
    auto clear() -> void { bindings_.clear(); }

private:
    [[nodiscard]] auto run_cell(std::string_view src, Bindings& delta) -> CellResult;
    [[nodiscard]] auto evaluate(std::string_view text) const -> CallResult<Value>;
    [[nodiscard]] auto eval_expr(const Expr& e) const -> Result<Expr>;
    [[nodiscard]] auto substitute_bindings(const Expr& e) const -> Expr;
    [[nodiscard]] auto not_an_expression(const Expr& e) const -> std::optional<CallError>;
    auto set_binding(std::string name, Value value, Bindings& delta) -> void;

    Bindings bindings_;
    std::optional<std::reference_wrapper<const Library>> library_;
};

// ---------------------------------------------------------------------------
// Incremental cache across whole-document runs. Keyed by the cell key (source hash +
// read-set value hashes); a hit is only accepted after CachedCell::matches verifies.
// ---------------------------------------------------------------------------
class DocumentCache {
public:
    // Return the cached cell for `key` iff it exactly matches `src` + `snap`; a mere
    // hash collision (matches() == false) reports a miss so the driver re-executes.
    [[nodiscard]] auto lookup(std::size_t key, std::string_view src, const Bindings& snap,
                              std::uint64_t revision = 0) const -> std::optional<CachedCell> {
        const auto it = entries_.find(key);
        if (it == entries_.end() || !it->second.matches(src, snap, revision)) {
            return std::nullopt;
        }
        return it->second;
    }

    auto store(std::size_t key, CachedCell entry) -> void {
        entries_.insert_or_assign(key, std::move(entry));
    }

    [[nodiscard]] auto size() const noexcept -> std::size_t { return entries_.size(); }
    auto clear() -> void { entries_.clear(); }

private:
    std::unordered_map<std::size_t, CachedCell> entries_;
};

// Execute the cells of `markdown` in order, returning each cell's result. The
// no-cache overload always re-executes; the cached overload consults/updates `cache`.
[[nodiscard]] auto run_cells(std::string_view markdown) -> Result<std::vector<CellResult>>;
[[nodiscard]] auto run_cells(std::string_view markdown, DocumentCache& cache)
    -> Result<std::vector<CellResult>>;

// Execute `markdown` and render it to a single HTML string (prose passed through
// escaped, each cell as its input <pre> plus its LaTeX output in `\( ... \)` or an
// inline error box). MathJax/KaTeX is the host page's responsibility.
[[nodiscard]] auto run_document(std::string_view markdown) -> Result<std::string>;
[[nodiscard]] auto run_document(std::string_view markdown, DocumentCache& cache)
    -> Result<std::string>;

// The same with a library.
[[nodiscard]] auto run_cells(std::string_view markdown, const Library& library)
    -> Result<std::vector<CellResult>>;
[[nodiscard]] auto run_cells(std::string_view markdown, DocumentCache& cache, const Library& library)
    -> Result<std::vector<CellResult>>;
[[nodiscard]] auto run_document(std::string_view markdown, const Library& library) -> Result<std::string>;
[[nodiscard]] auto run_document(std::string_view markdown, DocumentCache& cache, const Library& library)
    -> Result<std::string>;

}  // namespace nimblecas::execdoc
