// NimbleCAS Prolog reader and writer — source text to terms, and terms back to source text.
// @author Olumuyiwa Oluwasanmi
//
// A complete Prolog READER for the term language of `nimblecas.logic`: a tokenizer, a
// user-extensible operator table, an operator-precedence parser, and a writer that emits source
// text which reads back as the same term. Together they turn the engine from something you
// build terms for with C++ factory calls into something you hand a program to.
//
// WHAT "COMPLETE" MEANS HERE, precisely, because the word is easy to overclaim:
//
//  * Tokens: names, quoted atoms with the full escape set, symbolic atoms by maximal munch,
//    variables, `_` as the anonymous variable, integers in decimal / `0x` / `0o` / `0b` /
//    `0'c` character-code form, all bracket and solo tokens, `%` and `/* */` comments, and the
//    end token (a `.` followed by layout, which is what separates `'.'(H,T)` and `=..` from a
//    clause terminator).
//  * Operators: the ISO table, and `op/3` directives in the source can add to it or remove
//    from it mid-file, so a program that defines its own notation reads correctly.
//  * Parsing: full precedence and associativity (xfx, xfy, yfx, fy, fx, xf, yf), lists with
//    `|` tails, curly terms, and the prefix-operator disambiguation rules that decide between
//    `- 1` the negative integer, `-(1)` the compound, and `-` the bare atom.
//  * Writing: `to_source` re-reads as the same term. That is a stronger property than "looks
//    right", it is the one worth testing, and it is what the round-trip tests check.
//
// WHAT IS DELIBERATELY ABSENT. There are no FLOATS: the engine's only numeric term is a
// 64-bit integer, so `3.14` is a `not_implemented` error rather than a silently truncated `3`.
// There are no strings, no `0.0e10` syntax, and no character-escape output beyond what
// round-trips. `{a}` is read as `'{}'(a)` exactly as ISO requires.
//
// HONESTY (Code Policy Rule 32). Every entry point returns `Result<T>`; a malformed input is a
// `syntax_error`, an integer that does not fit 64 bits is an `overflow`, and a float literal is
// `not_implemented`. Nothing is guessed, nothing is skipped silently, and no partially parsed
// term is ever returned as though it were the whole one.

export module nimblecas.logic_parser;

import std;
import nimblecas.core;
import nimblecas.logic;

export namespace nimblecas::logic_parser {

// ---------------------------------------------------------------------------
// The operator table.
// ---------------------------------------------------------------------------

// Operator classes, in ISO notation: `f` is the operator, `x` an argument whose priority must
// be strictly lower, `y` one that may equal the operator's own. So `yfx` is left-associative
// and `xfy` right-associative.
enum class OpType : std::uint8_t { xfx, xfy, yfx, fy, fx, xf, yf };

struct OpDef {
    std::string name;
    std::uint32_t priority;  // 1..1200
    OpType type;
};

// An immutable operator table with a fluent builder. `with_op` returns a modified COPY, so a
// table can be shared and specialised without any caller observing another's changes.
class OperatorTable {
public:
    // The ISO standard operator set.
    [[nodiscard]] static auto standard() -> OperatorTable;
    // No operators at all: every term must then be written in canonical `f(a,b)` form.
    [[nodiscard]] static auto empty() -> OperatorTable;

    // A copy with this operator added, replacing any existing definition of the same name in
    // the same CLASS (prefix, infix or postfix) — which is how `-` can be both a yfx 500 infix
    // and an fy 200 prefix at the same time.
    [[nodiscard]] auto with_op(std::uint32_t priority, OpType type, std::string name) const
        -> OperatorTable;
    // A copy with the definition of `name` in the class of `type` removed. Priority 0 in an
    // `op/3` directive means the same thing, and that is how a program un-defines an operator.
    [[nodiscard]] auto without_op(std::string_view name, OpType type) const -> OperatorTable;

    [[nodiscard]] auto definitions() const -> const std::vector<OpDef>&;

private:
    std::vector<OpDef> defs_;
};

// ---------------------------------------------------------------------------
// Reading.
// ---------------------------------------------------------------------------

// One term, which must be followed by an end token (`.`) or end of input. Trailing text after
// the term is a syntax_error rather than being ignored.
[[nodiscard]] auto parse_term(std::string_view source, const OperatorTable& ops) -> Result<Term>;
[[nodiscard]] auto parse_term(std::string_view source) -> Result<Term>;

// One clause: `Head.` or `Head :- Body.`, with the body split on `,/2` into the goal list that
// `Clause` holds. A body goal that is a control construct (`;`, `->`) stays one goal.
[[nodiscard]] auto parse_clause(std::string_view source, const OperatorTable& ops)
    -> Result<Clause>;
[[nodiscard]] auto parse_clause(std::string_view source) -> Result<Clause>;

// A whole program: every clause in the text, in order.
//
// A `:- op(Priority, Type, Name).` directive is HONOURED: it updates the table used for the
// REST of the file, which is what makes a program that defines its own notation readable. Any
// other `:- Directive.` is a syntax_error rather than being skipped — silently ignoring a
// directive would mean reading a program that is not the one that was written.
[[nodiscard]] auto parse_program(std::string_view source, const OperatorTable& ops)
    -> Result<Program>;
[[nodiscard]] auto parse_program(std::string_view source) -> Result<Program>;

// A query: `Goal1, Goal2, ... .`, with an optional leading `?-`, split into the goal list that
// `solve` takes.
[[nodiscard]] auto parse_query(std::string_view source, const OperatorTable& ops)
    -> Result<std::vector<Term>>;
[[nodiscard]] auto parse_query(std::string_view source) -> Result<std::vector<Term>>;

// ---------------------------------------------------------------------------
// Writing.
// ---------------------------------------------------------------------------

// `t` as Prolog source text, using `ops` for operator notation and quoting atoms as needed.
// The guarantee is a ROUND TRIP: parse_term(to_source(t, ops), ops) == t.
[[nodiscard]] auto to_source(const Term& t, const OperatorTable& ops) -> std::string;
[[nodiscard]] auto to_source(const Term& t) -> std::string;

// A clause as source text, terminated by `.` — `head :- g1, g2.` or `head.` for a fact.
[[nodiscard]] auto to_source(const Clause& c, const OperatorTable& ops) -> std::string;
[[nodiscard]] auto to_source(const Clause& c) -> std::string;

// Whether `name` can be written without quotes and read back as the same atom.
[[nodiscard]] auto atom_needs_quotes(std::string_view name) -> bool;
// `name` as an atom literal: bare when it can be, single-quoted and escaped otherwise.
[[nodiscard]] auto quote_atom(std::string_view name) -> std::string;

}  // namespace nimblecas::logic_parser
