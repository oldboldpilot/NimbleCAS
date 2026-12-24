// NimbleCAS algebraic expansion (distributes products over sums; the multinomial
// expansion of integer powers of sums).
// @author Olumuyiwa Oluwasanmi
//
// expand(u) is the counterpart to simplify(u): where Cohen's automatic
// simplification deliberately never distributes (x*(y+z) stays factored, so like
// terms can be grouped by structural identity), expand(u) multiplies everything
// out into a flat sum of monomials and then runs simplify to collect like terms.
//
//   (a + b)*(c + d)  ->  a*c + a*d + b*c + b*d
//   (a + b)^n        ->  sum_k C(n,k) a^k b^(n-k)         (binomial / multinomial)
//
// Honesty (Rule 32): expansion is exact — it only ever rewrites an expression into
// an equal one. A power is expanded ONLY when its exponent is a literal non-negative
// integer no greater than `max_expand_exponent`; anything else (symbolic, negative,
// rational, or over the cap) is left intact — that is not an error, it is the honest
// unexpanded-but-exact answer. Blow-up is bounded two ways: the exponent cap, and a
// term cap (`max_expand_terms`) on how many monomials a single distribution/power may
// produce. Exceeding either leaves the relevant subtree undistributed (still exact).
// The only error channels are the ones simplify already owns (integer overflow while
// folding a genuinely huge coefficient/constant, an undefined form such as 0^0).

export module nimblecas.expand;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simplify;
import nimblecas.combinatorics;

export namespace nimblecas {

// Distribute products over sums and expand integer non-negative powers of sums, then
// simplify. Exact and total: an unexpandable power is returned intact rather than as
// an error (see the file header for the honesty boundary).
[[nodiscard]] auto expand(const Expr& u) -> Result<Expr>;

// ---------------------------------------------------------------------------
// Expansion modulo quadratic relations (algebraic normal form).
//
// A SquareRelation names a symbol s together with the value of its square: s^2 = square.
// It models a square root adjoined to the polynomial ring -- r = sqrt(x^2 + y^2 + z^2) is
// {"r", x^2 + y^2 + z^2}, and sin(i) beside cos(i) is {"s", 1 - c^2}. `square` must be free
// of EVERY relation symbol (domain_error otherwise), and a symbol may be named only once.
// ---------------------------------------------------------------------------
struct SquareRelation {
    std::string symbol;  // the adjoined root s
    Expr square;         // s^2, free of every relation symbol
};

// expand(u), then rewrite every literal power s^n with n >= 2 of a relation symbol as
// s^(n mod 2) * square^(n div 2) and expand again, so the result has degree <= 1 in each
// relation symbol. Integer powers of products are distributed first ((a b)^n = a^n b^n), so
// a relation symbol inside a product under a power is reached. Exact: each rewrite uses only s^2 = square. A NEGATIVE power of a
// relation symbol is left intact (it is exact, just not reduced).
[[nodiscard]] auto expand_modulo(const Expr& u, std::span<const SquareRelation> relations)
    -> Result<Expr>;

// Replace every power radicand^(k/2) (k an integer; the radicand matched structurally,
// before or after simplify) by symbol^k. Pair it with SquareRelation{symbol, radicand}
// to treat sqrt(radicand) as an adjoined root. Exact and total.
[[nodiscard]] auto substitute_radical(const Expr& u, const Expr& radicand,
                                      const std::string& symbol) -> Expr;

// Decide whether u is ZERO in the ring Q[symbols][relation symbols] / (s_i^2 - square_i):
// u is expanded, its denominators (negative integer powers of a symbol or of a polynomial
// base) are cleared by multiplying by the matching powers -- every denominator is assumed
// nonzero, as it must be for u to be defined -- and the result is reduced by expand_modulo. With every square free of the relation symbols, the reduced
// form (degree <= 1 in each relation symbol) is a unique normal form, so:
//   true  -- u vanishes identically on every branch of the adjoined roots (a proof);
//   false -- u is a nonzero element of that ring (exact as a ring statement).
// If the cleared form still holds something outside that polynomial ring -- a function
// application, a non-integer power, or a negative power of a sum -- the normal form is not
// unique and the answer is MathError::not_implemented rather than a guess. A denominator
// that survives clearing (one hidden inside a nested expression) lands in that case too.
[[nodiscard]] auto is_zero_modulo(const Expr& u, std::span<const SquareRelation> relations)
    -> Result<bool>;

}  // namespace nimblecas
