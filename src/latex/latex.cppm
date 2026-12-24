// NimbleCAS LaTeX math exporter (ROADMAP 7.12).
// @author Olumuyiwa Oluwasanmi
//
// to_latex(u) walks an immutable symbolic Expr recursively and renders it as a
// LaTeX math string (no surrounding $ delimiters). Parenthesisation is driven by a
// four-level precedence lattice (sum < product < power < atom): a sub-expression is
// wrapped in \left( ... \right) exactly when its outermost operator binds more
// loosely than the position it sits in. The walk is total (Rule 32 — no exceptions):
// every ExprNode alternative is handled and a non-exhaustive visitor fails to compile.

export module nimblecas.latex;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// Render an expression as a LaTeX math string (without $...$ delimiters).
[[nodiscard]] auto to_latex(const Expr& u) -> std::string;

// Render an expression as a C++ (double) expression, for generating reference code from a
// closed form: sums and products are fully parenthesised, integers and rationals become
// exact-looking double literals ((p.0 / q.0)), x^(1/2) is std::sqrt, other powers std::pow,
// and the elementary functions map to their <cmath> counterparts (ln -> std::log). Symbol
// names must be C++ identifiers other than keywords and `std` (else domain_error); a function
// with no <cmath> counterpart, or given the wrong number of arguments, is not_implemented. HONESTY: the emitted code evaluates in IEEE double -- it is a faithful
// transcription of the exact expression, not an exact evaluator.
[[nodiscard]] auto to_cpp(const Expr& u) -> Result<std::string>;
}  // namespace nimblecas
