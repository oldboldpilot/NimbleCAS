// NimbleCAS numerical evaluator: samples a symbolic Expr to an IEEE-754 double at a
// point (or a map of variable bindings).
// @author Olumuyiwa Oluwasanmi
//
// HONESTY BOUNDARY: this module is NUMERICAL, not exact. It is the numeric-sampling
// counterpart to the exact symbolic engine (nimblecas.symbolic) — every leaf and
// intermediate result is an IEEE-754 double, so results carry ordinary floating-point
// rounding error, unlike the exact rational/exact-per-term arithmetic elsewhere in
// this codebase. The symbols "pi" and "e" are given their numeric std::numbers
// mappings here purely for evaluation purposes; that is a rendering-time convenience,
// not a claim that they are exact constants in this module. An unbound symbol or an
// unrecognised function head is never guessed at (never silently 0) — it is an honest
// MathError::domain_error (Rule 32). A non-finite intermediate (NaN/Inf, e.g. from
// log of a negative number or division producing Inf) is likewise never propagated
// silently: it is caught immediately after the node that produced it and converted to
// MathError::domain_error, so a caller never receives a NaN/Inf dressed up as a valid
// double.

export module nimblecas.evalnum;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// Evaluate expression `e` to a double, substituting `x` for every occurrence of the
// symbol named `var`. Delegates to the map overload with a single binding so the
// evaluation logic exists in exactly one place.
[[nodiscard]] auto eval_double(const Expr& e, std::string_view var, double x) -> Result<double>;

// Evaluate expression `e` to a double using `bindings` to resolve symbols. Symbols
// "pi" and "e" resolve to std::numbers::pi / std::numbers::e when not shadowed by an
// explicit binding of the same name. Any other unbound symbol, or a function whose
// name is not known (the trigonometric and hyperbolic ones and their inverses, exp, log,
// ln, log10, log2, sqrt, abs, sign, erf, erfc, gamma, lgamma, and atan2 of two), yields MathError::domain_error. Any
// non-finite intermediate result also yields MathError::domain_error.
[[nodiscard]] auto eval_double(const Expr& e, const std::unordered_map<std::string, double>& bindings)
    -> Result<double>;

// The same for many points: a function of the values of the variables, in their order, that returns what
// eval_double does, and a NaN where that has no value or the count is wrong. domain_error for a symbol that is
// no variable and neither pi nor e, and for an unknown function.
[[nodiscard]] auto compile_double(const Expr& e, std::span<const std::string_view> variables)
    -> Result<std::function<double(std::span<const double>)>>;

}  // namespace nimblecas
