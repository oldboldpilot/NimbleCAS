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
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

export namespace nimblecas {

// The degree and the total number of coefficient bits the Sturm-based functions accept;
// beyond either they return MathError::not_implemented instead of running for minutes.
inline constexpr std::int64_t kMaxRootDegree = 64;
inline constexpr std::size_t kMaxRootBits = 20000;
// The number of bisections refine_root makes at most (not_implemented beyond).
inline constexpr std::uint64_t kMaxRefineSteps = 4096;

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

// ---------------------------------------------------------------------------
// Real-root isolation (Sturm), over the UNBOUNDED rationals.
//
// Irrational real roots are identified EXACTLY by a polynomial and an isolating interval
// with rational endpoints that contains exactly one of its distinct real roots: that pair
// is the exact real algebraic number (pair it with algnum's NumberField for arithmetic in
// Q(alpha)). Counting uses the Sturm sequence of the square-free part, so it is exact; no
// floating point is involved anywhere, and refinement can shrink the interval to any
// rational width. BigRational arithmetic cannot overflow. A polynomial over the degree or bit
// budget above is not_implemented.
// ---------------------------------------------------------------------------

// (lo, hi] holding exactly one distinct real root; lo == hi means the root IS lo (rational).
struct RootInterval {
    BigRational lo;
    BigRational hi;
    [[nodiscard]] auto operator==(const RootInterval&) const -> bool = default;
};

// A Sturm sequence of the square-free part of p: p_0 has its distinct roots, p_1 is a positive
// multiple of p_0', and p_{k+1} a positive multiple of -rem(p_{k-1}, p_k). Every member has
// integer coefficients with no common factor (p_0' and the remainders would otherwise grow
// exponentially), so only the signs and the degrees are those of the textbook sequence. The
// zero polynomial or a constant is domain_error.
[[nodiscard]] auto sturm_sequence(const BigRationalPoly& p)
    -> Result<std::vector<BigRationalPoly>>;

// Number of distinct real roots of p in (a, b] (requires a < b, p non-constant).
[[nodiscard]] auto count_real_roots(const BigRationalPoly& p, const BigRational& a,
                                    const BigRational& b) -> Result<std::size_t>;

// Isolating intervals for every distinct real root of p, in increasing order.
[[nodiscard]] auto isolate_real_roots(const BigRationalPoly& p)
    -> Result<std::vector<RootInterval>>;

// Bisect an isolating interval of p until hi - lo <= width (width > 0), keeping exactly
// one root inside; an exact rational root collapses the interval to a point. domain_error when
// iv does not isolate exactly one root (lo == hi must itself be a root).
[[nodiscard]] auto refine_root(const BigRationalPoly& p, const RootInterval& iv,
                               const BigRational& width) -> Result<RootInterval>;

}  // namespace nimblecas
