// NimbleCAS expression reader: the text -> Expr eval surface.
// @author Olumuyiwa Oluwasanmi
//
// Conforms to config/cpp_details.txt: C++23 named module, `import std`, railway
// error handling (Result<T> = std::expected<T, MathError>, no exceptions), trailing
// return types, [[nodiscard]], no owning raw pointers.
//
// This module turns a single expression string into the *literal* structural Expr it
// denotes. It performs NO simplification, evaluation, or constant folding beyond what
// is required to name a leaf (a decimal literal becomes an exact rational leaf; a
// unary minus on a numeric literal becomes the negated numeric leaf). Simplification
// is deliberately the caller's choice (keep concerns separate), so `parse` is a pure
// front-end: every accepted string maps to exactly one Expr tree, and anything it
// cannot denote soundly is returned as a MathError rather than a guessed tree.
//
// ---------------------------------------------------------------------------
// GRAMMAR (Pratt / precedence-climbing recursive descent)
// ---------------------------------------------------------------------------
//   expr    := <precedence-climbing over the operator table below>
//   primary := NUMBER
//            | IDENT                      -> Expr::symbol(ident)
//            | IDENT '(' args? ')'        -> Expr::apply(ident, args)
//            | '(' expr ')'               -> grouping
//            | '-' expr                   -> unary minus (see below)
//   args    := expr (',' expr)*
//   NUMBER  := DIGIT+                     -> Expr::integer
//            | DIGIT* '.' DIGIT+          -> exact Expr::rational (see DECIMALS)
//   IDENT   := [A-Za-z_][A-Za-z0-9_]*
//
// PRECEDENCE / ASSOCIATIVITY (lowest binding first, highest last):
//   level  operators     arity   assoc     lowering
//   -----  ------------  ------  --------   ----------------------------------
//     1     +  -         binary  left       a-b  ->  a + (-1)*b
//     2     *  /         binary  left       a/b  ->  a * b^(-1)  (or rational)
//     3     -            prefix  right      -x   ->  (-1)*x      (looser than ^)
//     4     ^            binary  right      a^b  ->  Expr::power(a, b)   (highest)
//   Atoms (literals, symbols, calls, parenthesised groups) bind tighter than any
//   operator. `-x^2` parses as `-(x^2)` because unary minus (level 3) is looser than
//   `^` (level 4). `2^3^2` parses as `2^(3^2)` (right associative). `a-b-c` parses as
//   `(a-b)-c` (left associative). Past 1000 such levels in one text, a further chain of
//   operators of one level becomes a single flat sum or product of the same value.
//
// DIVISION: `a / b` becomes `a * b^(-1)`, EXCEPT when both operands are integer
//   literals, in which case it becomes an exact `Expr::rational(a, b)` (NOT a division
//   node). A zero denominator in that exact case is reported as
//   MathError::division_by_zero (honest: `3/0` denotes division by zero).
//
// DECIMALS: `1.5` becomes the exact rational 3/2 (15/10 reduced). The reader is
//   deliberately EXACT and never produces an Expr::real leaf: decimals are converted
//   to exact rationals, and an integer/decimal literal too large for std::int64_t is
//   an honest MathError::overflow rather than a lossy double. (Consequence: an Expr
//   built from Expr::real(...) does not round-trip through parse(to_string(...)); see
//   the round-trip note in reader_tests.cpp.)
//
// UNARY MINUS: applied to a numeric literal it folds into the negated literal
//   (`-5` -> Expr::integer(-5), `-3/4` -> Expr::rational(-3,4)); applied to anything
//   else it lowers to `(-1) * operand`. The fold is what lets the printer's `-5` /
//   `(-1 * x)` output re-parse to the identical tree.
//
// REJECTED (each returns MathError::syntax_error, never a partial tree):
//   empty input, an unknown character (e.g. '@'), unbalanced parentheses (`(1+2`),
//   a trailing token after a complete expression (`1 2`), an operator with a missing
//   operand (`1 +`, `*x`), a call with an unterminated argument list (`sin(`).

export module nimblecas.reader;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// Parse a single expression string into its literal structural Expr, or a MathError
// describing why the text could not be denoted soundly. No simplification is applied.
[[nodiscard]] auto parse(std::string_view text) -> Result<Expr>;

}  // namespace nimblecas
