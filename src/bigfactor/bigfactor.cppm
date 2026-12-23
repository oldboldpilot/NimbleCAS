// NimbleCAS exact polynomial factorization over Q on the UNBOUNDED BigRational.
// @author Olumuyiwa Oluwasanmi
//
// This is the arbitrary-precision analogue of nimblecas.factor. Where factor_over_Q there
// runs the Yun -> Kronecker pipeline on the int64 RationalPoly and reports overflow the
// moment a numerator or denominator saturates the int64 ring, this module runs the SAME
// pipeline on BigRationalPoly and has no such ceiling: the exact arithmetic NEVER produces
// MathError::overflow. It is the factorization step a bignum Trager splitting-field path
// needs, so it can factor large-coefficient field norms that overrun the int64 tier.
//
// PIPELINE. Given p in Q[x]:
//   1. clear denominators and take the primitive integer part;
//   2. Yun's square-free factorization, skipped when a modular image is already square-free;
//   3. factor each square-free part by Zassenhaus: factor it modulo a prime (distinct degrees,
//      then Cantor-Zassenhaus), Hensel-lift the factors past the Mignotte bound, and test the
//      products of subsets of them for divisibility over Z;
//   4. combine multiplicities.
//
// BUDGETS. A polynomial above degree kMaxFactorDegree or kMaxFactorBits coefficient bits is
// refused before any work, and the search of subsets is bounded (it is exponential only for
// polynomials that split far more modulo every prime than over Q). Both are not_implemented.
//
// HONESTY (Rule 32). Every fallible operation returns Result<T>; nothing throws. The
// arithmetic is exact and unbounded, so MathError::overflow is never produced. The zero
// polynomial is MathError::domain_error; a nonzero constant returns an empty list.
// factor_over_Q returns a fully irreducible factorization or an error.

export module nimblecas.bigfactor;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

export namespace nimblecas {

inline constexpr std::int64_t kMaxFactorDegree = 64;
inline constexpr std::size_t kMaxFactorBits = 8000;

// Factor p into irreducible factors over Q. Returns (irreducible_factor, multiplicity)
// pairs whose product, each factor raised to its multiplicity, equals the PRIMITIVE PART
// of the integer polynomial obtained from p by clearing denominators -- i.e. p up to a
// nonzero rational constant. Each returned factor is a primitive integer polynomial
// (content 1) with a positive leading coefficient, lifted into Q[x], and irreducible over
// Q. Factors are returned in no particular order.
//
// The zero polynomial is MathError::domain_error (every value is a root); a nonzero constant
// yields an empty list (no non-unit factors). An input whose factorization would exceed the
// budgets above returns MathError::not_implemented.
[[nodiscard]] auto factor_over_Q(const BigRationalPoly& p)
    -> Result<std::vector<std::pair<BigRationalPoly, std::int64_t>>>;

}  // namespace nimblecas
