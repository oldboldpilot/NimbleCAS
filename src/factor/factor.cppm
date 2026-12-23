// NimbleCAS exact polynomial factorization over the rationals (ROADMAP 7.21).
// @author Olumuyiwa Oluwasanmi
//
// Where nimblecas.roots recovers only the RATIONAL roots of a polynomial (linear
// factors), and Yun's square_free_factorization splits off repeated factors, NEITHER
// breaks a square-free polynomial into its irreducible pieces. A reducible high-degree
// polynomial with no rational roots — e.g. (x^2 - 2)(x^3 - 2) = x^5 - 2x^3 - 2x^2 + 4,
// already square-free — is exactly the input that stalls a radical solver: it has no
// rational root to peel, yet it is NOT irreducible. This module supplies the missing
// step, factoring p in Q[x] all the way to irreducibles, so a downstream solver can then
// dispatch each irreducible factor (a quadratic and a cubic, above) to its radical form
// instead of falling back to numerics.
//
// The work is nimblecas.bigfactor's (Yun, then Kronecker, over unbounded integers), so no
// intermediate value can overflow; this module narrows the factors back to int64.
//
// HONESTY (Rule 32). Every operation returns Result<T>; nothing throws. A search beyond
// bigfactor's budgets is MathError::not_implemented, and a returned factorization is always
// complete. The zero polynomial (every value a root) is MathError::domain_error; a nonzero
// constant has no non-unit factors and returns an empty list.

export module nimblecas.factor;

import std;
import nimblecas.core;
import nimblecas.ratpoly;

export namespace nimblecas {

// Factor p into irreducible factors over Q. Returns (irreducible_factor, multiplicity)
// pairs whose product, each factor raised to its multiplicity, equals the PRIMITIVE PART
// of the integer polynomial obtained from p by clearing denominators — i.e. p up to a
// nonzero rational constant (the content and the leading rational scale are folded out).
// Each returned factor is a primitive integer polynomial (content 1) with a positive
// leading coefficient, lifted into Q[x], and irreducible over Q. Factors are returned in
// no particular order.
//
// The zero polynomial is MathError::domain_error (every value is a root); a nonzero
// constant yields an empty list (no non-unit factors). An input whose factorization would
// exceed the internal divisor-tuple budget returns MathError::not_implemented; an int64
// overflow in the exact arithmetic returns MathError::overflow.
[[nodiscard]] auto factor_over_Q_int64(const RationalPoly& p)
    -> Result<std::vector<std::pair<RationalPoly, std::int64_t>>>;

}  // namespace nimblecas
