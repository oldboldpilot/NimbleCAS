// NimbleCAS rational-function integration — Hermite reduction (ROADMAP 7.19).
// @author Olumuyiwa Oluwasanmi
//
// Hermite reduction splits the integral of a rational function A(x)/B(x) over Q into an
// already-integrated *rational part* g(x) and a leftover integrand whose denominator is
// square-free, WITHOUT fully factoring B:
//
//     int A/B dx = g  +  int h dx,   h = numerator/denominator, denominator square-free.
//
// The rational part is elementary and computed exactly here; the remaining int h dx is
// the logarithmic/transcendental part, later handled by Rothstein-Trager (which needs a
// square-free denominator, precisely what this pass leaves behind).
//
// Method. Using the square-free partial-fraction towers from nimblecas.pfd, the proper
// part becomes a sum of M(x)/V(x)^k with V monic square-free and deg M < k*deg V. For
// k >= 2, since gcd(V, V') = 1 (V square-free), solve V*S + V'*T = M with deg T < deg V,
// and integrate by parts:
//
//     int M/V^k dx = -T/((k-1) V^{k-1})  +  int (S + T'/(k-1)) / V^{k-1} dx.
//
// The new numerator S + T'/(k-1) again has degree < (k-1)*deg V, so each step lowers the
// pole order by one while staying proper. At k = 1 the term joins the square-free
// integrand h. The polynomial part of A/B integrates directly into g. Every operation is
// exact and overflow-checked (Result / MathError, Rule 32).

export module nimblecas.ratint;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.pfd;

export namespace nimblecas {

// The result of Hermite reduction:
//     int numerator/denominator dx
//         == rational_num/rational_den  +  int integrand_num/integrand_den dx,
// where integrand_den is square-free and deg integrand_num < deg integrand_den. When the
// whole integral is elementary-rational (a square-free-denominator remainder that is the
// zero function) integrand_num is zero.
struct HermiteReduction {
    RationalPoly rational_num;   // g = rational_num / rational_den (already integrated)
    RationalPoly rational_den;   // monic-ish; never zero (the constant 1 when g == 0)
    RationalPoly integrand_num;  // remaining integrand numerator (deg < deg integrand_den)
    RationalPoly integrand_den;  // square-free; the input to the logarithmic part
};

// Hermite-reduce numerator/denominator over Q(x). Fails with division_by_zero (a zero
// denominator), overflow, or not_implemented (a degree above pfd's budget). The reduction
// itself runs over the unbounded rationals, so overflow means that a coefficient of the
// square-free decomposition or of the result does not fit an int64 rational.
[[nodiscard]] auto hermite_reduce(const RationalPoly& numerator,
                                  const RationalPoly& denominator)
    -> Result<HermiteReduction>;

}  // namespace nimblecas
