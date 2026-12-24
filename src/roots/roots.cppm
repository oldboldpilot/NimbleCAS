// NimbleCAS analytical equation solving: rational roots of a polynomial (ROADMAP 7.21).
// @author Olumuyiwa Oluwasanmi
//
// A first slice of analytical equation solving. Given p in Q[x], rational_roots()
// returns every RATIONAL root of p together with its multiplicity, via the rational
// root theorem: clear denominators to an integer polynomial a_n x^n + ... + a_0, and
// note that any rational root written p/q in lowest terms must have p dividing the
// lowest nonzero coefficient and q dividing the leading coefficient a_n. Each candidate
// +/-(divisor of a_0)/(divisor of a_n) is tested by exact evaluation (Horner), and a
// confirmed root r is deflated out by dividing (x - r) repeatedly to recover its
// multiplicity.
//
// SCOPE: only RATIONAL roots are returned. Irrational and complex roots are not produced
// here, so x^2 + 1 and x^2 - 2 report no roots.
//
// The rational roots are the linear factors of the factorization over Q (nimblecas.bigfactor),
// so no intermediate value can overflow and no divisors are enumerated. Polynomials above
// kMaxRootDegree, or above the budgets of the factorization, are refused.

export module nimblecas.roots;

import std;
import nimblecas.core;
import nimblecas.ratpoly;

export namespace nimblecas {

// p(x) exactly (the zero polynomial evaluates to 0). MathError::overflow only when the VALUE
// does not fit an int64 rational. A polynomial of degree above 4096 whose int64 Horner
// recursion overflows is not_implemented.
[[nodiscard]] auto evaluate(const RationalPoly& p, const Rational& x) -> Result<Rational>;

// All distinct rational roots of p, each paired with its multiplicity (>= 1). The zero
// polynomial has every value as a root and so is rejected with MathError::domain_error;
// a nonzero constant has no roots and yields an empty vector. Roots are returned in
// ascending order. Only rational roots are found (see the module header on scope). A root that
// does not fit an int64 rational is MathError::overflow.
[[nodiscard]] auto rational_roots(const RationalPoly& p)
    -> Result<std::vector<std::pair<Rational, std::int64_t>>>;

}  // namespace nimblecas
