// NimbleCAS symbolic mathematical constants — pi, e, Euler-Mascheroni gamma, and the
// golden ratio phi as expression-tree leaves (the long-open "pi/e as Expr leaves" item).
// @author Olumuyiwa Oluwasanmi
//
// The numeric layer (nimblecas.constants) already computes each of these to arbitrary
// precision as a correctly-rounded BigFloat; what was missing is a way to carry one
// *inside* a symbolic Expr so an expression such as 2*pi + e stays exact and structural
// until the user explicitly asks for a number. This module supplies that symbolic leaf
// plus the bridge back to the numeric layer.
//
// DESIGN — reserved-name symbols, not a new core node kind.
//   A mathematical constant here is simply an ordinary SymbolNode carrying a canonical
//   reserved name ("pi", "e", "gamma", "phi"). We deliberately do NOT add a new
//   alternative to the ExprNode variant: every existing visitor (structural equality,
//   FreeOf, Substitute, differentiate, simplify, to_latex, ...) already handles
//   SymbolNode exhaustively, so a constant leaf inherits all of that machinery for free
//   and the "dependent-false" exhaustiveness guards in those visitors stay satisfied.
//   The reserved spellings were chosen to render well through nimblecas.latex, whose
//   Greek-letter table maps "pi" -> \pi, "gamma" -> \gamma and "phi" -> \phi; "e"
//   renders verbatim as the upright letter e.
//
// WHAT "CONSTANT" MEANS HERE (the honest boundary).
//   * SYMBOLICALLY these leaves are constants only in the sense that they are free of
//     every variable. That is the whole reason differentiation already does the right
//     thing: d/dx of a SymbolNode whose name is not the differentiation variable is 0
//     (see nimblecas.diff), and simplify treats an unknown symbol as an opaque atom, so
//     pi, e, gamma and phi need no special-casing in either engine.
//   * NUMERICALLY their value is a transcendental (pi, e, gamma) or irrational-algebraic
//     (phi) real with NO exact rational representation — evaluate_constant therefore
//     returns a rounded BigFloat, never an exact Rational. This mirrors the discipline
//     documented in nimblecas.constants: a high-precision, correctly-rounded float.
//
// RESERVED-NAME CAVEAT (the deliberate trade-off).
//   Because a constant is just a named symbol, a user variable literally named "pi"
//   (Expr::symbol("pi")) ALIASES the constant: is_named_constant reports it as pi and
//   evaluate_constant will hand back 3.14159.... This collision is the accepted cost of
//   not growing the core variant; the four reserved spellings are documented so callers
//   can avoid them for free variables. (The elementary-function derivative table in
//   nimblecas.diff already uses Expr::symbol("pi") for exactly this constant, so the
//   reservation is consistent with the rest of the engine.)

export module nimblecas.symconst;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.constants;
import nimblecas.bigfloat;

export namespace nimblecas {

// --- constant-leaf factories ---------------------------------------------------------
// Each returns the constant as an immutable SymbolNode with its canonical reserved name.
// They are free of every variable, so they differentiate to 0 and simplify as atoms via
// the existing engines with no further support code.
[[nodiscard]] auto pi() -> Expr;            // the circle constant, symbol "pi"
[[nodiscard]] auto e() -> Expr;             // Euler's number, symbol "e"
[[nodiscard]] auto euler_gamma() -> Expr;   // Euler-Mascheroni constant, symbol "gamma"
[[nodiscard]] auto golden_ratio() -> Expr;  // (1 + sqrt5)/2, symbol "phi"

// --- recognition ---------------------------------------------------------------------
// True iff u is one of the four reserved constant leaves. Note the aliasing caveat in the
// module header: any symbol spelled "pi"/"e"/"gamma"/"phi" satisfies this predicate.
[[nodiscard]] auto is_named_constant(const Expr& u) -> bool;

// The canonical reserved name of u if it is a named constant, else std::nullopt. The
// returned view points at static storage (not into u's node), so it never dangles.
[[nodiscard]] auto named_constant_name(const Expr& u) -> std::optional<std::string_view>;

// --- numeric bridge ------------------------------------------------------------------
// Evaluate u to a correctly-rounded BigFloat of ~`prec` significant bits.
//   * A single reserved constant leaf dispatches straight to nimblecas.constants.
//   * A compound expression built ONLY from constant leaves, integer/rational/real
//     literals and the operators +, -, *, / and integer powers ^ is evaluated
//     recursively at an elevated working precision and rounded once to `prec`. Being a
//     tree of rounded floats, the compound result is an approximation, not an exact
//     number (consistent with the constants module's precision discipline).
// Returns MathError::domain_error when prec <= 0, and MathError::not_implemented for any
// node this bridge cannot evaluate numerically: a non-reserved (free) symbol, a
// function application, or a non-integer exponent.
[[nodiscard]] auto evaluate_constant(const Expr& u, std::int64_t prec) -> Result<BigFloat>;

// Convenience: evaluate u to a native double. Internally computes at a precision well
// beyond a double's 53-bit mantissa so the returned value is faithful to double rounding.
[[nodiscard]] auto evaluate_constant_double(const Expr& u) -> Result<double>;

}  // namespace nimblecas
