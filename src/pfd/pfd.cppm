// NimbleCAS partial-fraction decomposition over the rationals Q[x] (ROADMAP 7.17).
// @author Olumuyiwa Oluwasanmi
//
// Given a rational function A(x)/B(x) over Q, partial_fractions produces the exact
// decomposition
//
//     A(x)/B(x) = P(x) + sum_i sum_{j=1}^{e_i}  C_{i,j}(x) / b_i(x)^j ,
//                 deg C_{i,j} < deg b_i,
//
// where B = prod_i b_i^{e_i} is the square-free factorization of the (monic-normalised)
// denominator, the b_i are monic, square-free and pairwise coprime, and P is the
// polynomial part (zero iff A/B is already proper). The pipeline is three exact,
// overflow-checked stages built on nimblecas.ratpoly:
//
//   1. Yun's algorithm gives the square-free factorization of B over Q (§7.17).
//   2. A Bezout / extended-Euclid "distinct-factor split" writes the proper part
//      R/B = sum_i N_i / b_i^{e_i} with deg N_i < deg(b_i^{e_i}) — each prime power
//      is separated by solving s*p + t*(B/p) = 1 for the coprime pair (p, B/p).
//   3. A base-b expansion of each N_i (repeated division by b_i) splits it across the
//      ascending powers b_i^1 .. b_i^{e_i}, yielding the numerators C_{i,j}.
//
// Everything returns Result (Rule 32): a zero denominator is MathError::division_by_zero
// and an int64 coefficient overflow surfaces as MathError::overflow, exactly as in the
// underlying Q[x] arithmetic.

export module nimblecas.pfd;

import std;
import nimblecas.core;
import nimblecas.ratpoly;

export namespace nimblecas {

// The highest degree of a numerator or denominator decomposed; beyond it, not_implemented.
// The work is done over the unbounded rationals, so in all three functions below
// MathError::overflow means that a coefficient of the RESULT does not fit an int64 rational.
inline constexpr std::int64_t kMaxPartialFractionDegree = 64;

// One summand C(x) / factor(x)^power of the proper part, with `factor` monic and
// square-free and deg C < deg factor.
struct PartialFractionTerm {
    RationalPoly factor;     // b_i — a monic, square-free base
    std::int64_t power;      // j >= 1 — the power of b_i in this summand's denominator
    RationalPoly numerator;  // C_{i,j} — deg < deg factor
};

// A(x)/B(x) = polynomial_part + sum over terms.
struct PartialFraction {
    RationalPoly polynomial_part;            // P(x); zero when A/B is proper
    std::vector<PartialFractionTerm> terms;  // the proper part, split per prime power
};

// One square-free "tower": numerator(x) / base(x)^exponent, with base monic and
// square-free and deg numerator < exponent * deg base. This is the proper part grouped
// by square-free factor -- one summand per distinct multiplicity -- BEFORE spreading
// each numerator across the individual powers base^1 .. base^exponent. It is the form
// Hermite reduction consumes (nimblecas.ratint) and the intermediate partial_fractions
// itself expands.
struct SquareFreeTerm {
    RationalPoly base;        // b_i — a monic, square-free base
    std::int64_t exponent;    // e_i >= 1 — the multiplicity of b_i in the denominator
    RationalPoly numerator;   // N_i — deg < e_i * deg b_i
};

// A(x)/B(x) = polynomial_part + sum_i numerator_i / base_i^{exponent_i}.
struct SquareFreePartialFraction {
    RationalPoly polynomial_part;
    std::vector<SquareFreeTerm> towers;  // one per pairwise-coprime prime power
};

// Square-free factorization of f over Q via Yun's algorithm. Returns pairs (a_i, i)
// with each a_i monic, square-free, of degree >= 1, the a_i pairwise coprime, and
//     leading_coefficient(f) * prod_i a_i^i == f.
// A zero or constant f has no factors of positive degree and yields an empty list.
[[nodiscard]] auto square_free_factorization(const RationalPoly& f)
    -> Result<std::vector<std::pair<RationalPoly, std::int64_t>>>;

// Square-free (per-prime-power) partial-fraction decomposition of numerator/denominator
// over Q[x]: the proper part is grouped by square-free factor, one tower per distinct
// multiplicity. Fails with division_by_zero (denominator == 0) or overflow.
[[nodiscard]] auto square_free_partial_fractions(const RationalPoly& numerator,
                                                 const RationalPoly& denominator)
    -> Result<SquareFreePartialFraction>;

// Partial-fraction decomposition of numerator/denominator over Q[x], spread across the
// individual powers. Fails with division_by_zero (denominator == 0) or overflow.
[[nodiscard]] auto partial_fractions(const RationalPoly& numerator,
                                     const RationalPoly& denominator)
    -> Result<PartialFraction>;

// Human-readable rendering, e.g. "x + (1/2)/(x - 1) + (-1)/(x)^2" — for diagnostics.
[[nodiscard]] auto to_string(const PartialFraction& pf, std::string_view var = "x")
    -> std::string;

}  // namespace nimblecas
