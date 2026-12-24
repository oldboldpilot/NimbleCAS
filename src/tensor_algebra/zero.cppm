// Is an expression identically zero? The answer of nimblecas.zero_test in three words, a normal form and values with a bound on their error.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.tensor_algebra.zero;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

enum class Proof : std::uint8_t { yes, no, undecided };

[[nodiscard]] auto to_string_view(Proof p) -> std::string_view;

// A value with a bound on its error: the true value lies within value +- radius.
struct Enclosure {
    double value;
    double radius;
};

using Bindings = std::unordered_map<std::string, double>;

// e at a point, with a bound on the rounding error (assumes libm is within 1e-15 relative).
// domain_error outside the domain, or where the bound cannot separate the point from a pole or
// a branch point; not_implemented for a function without a bound (only + * ^ sin cos tan cot
// sec csc sinh cosh tanh sech exp log ln sqrt abs are covered).
[[nodiscard]] auto enclose(const Expr& e, const Bindings& bindings) -> Result<Enclosure>;

// An equal expression in a rational normal form over its symbols and function applications,
// reduced by sin^2 + cos^2 = 1, cosh^2 - sinh^2 = 1, sqrt(q)^2 = q and abs(q)^2 = q^2.
// Exponentials multiply, but are not related to the hyperbolic functions. Returns the input unchanged when the normal form is out
// of reach or not smaller, so it never loses a value. Common denominators are assumed nonzero.
[[nodiscard]] auto tidy(const Expr& e) -> Result<Expr>;

// Is e identically zero? The answer of nimblecas.zero_test: yes and no are proofs, for the real points at which e is defined;
// otherwise undecided. division_by_zero when a denominator of e is identically zero.
[[nodiscard]] auto prove_zero(const Expr& e) -> Result<Proof>;

// The same for all of them: no as soon as one is nonzero, yes only if each is proved zero.
[[nodiscard]] auto prove_all_zero(std::span<const Expr> es) -> Result<Proof>;

// Replaces symbols by expressions, all at once: {x -> y, y -> x} swaps them.
[[nodiscard]] auto substitute_symbols(const Expr& e,
                                      std::span<const std::pair<std::string, Expr>> values)
    -> Expr;

}  // namespace nimblecas
