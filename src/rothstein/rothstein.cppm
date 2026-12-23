// NimbleCAS Rothstein-Trager logarithmic integration over Q(x) (ROADMAP 7.19).
// @author Olumuyiwa Oluwasanmi
//
// The Rothstein-Trager theorem computes the logarithmic part of the integral of a
// rational function A(x)/D(x) with D square-free and deg A < deg D:
//
//     int A/D dx = sum_{c : R(c) = 0}  c * log( gcd_x(A - c*D', D) ),
//
// where R(t) = res_x(D, A - t*D') is the Rothstein-Trager resultant. Its distinct roots
// c are the residues (the constant multipliers of the logarithms), and each residue's
// logarithm argument is the gcd of D with A - c*D'.
//
// This module computes R(t) exactly over Q by evaluating the scalar resultant
// (nimblecas.resultant) at deg D + 1 integer points and Lagrange-interpolating, then
// finds R's rational roots by the rational-root theorem. When every residue is rational
// the logarithmic part is returned in full; when a residue is irrational or complex
// (R has a non-rational factor) log_part returns MathError::not_implemented, since it
// answers purely in terms of rational LogTerms.
//
// log_part_extended lifts that restriction: it factors R(t) completely over Q
// (nimblecas.factor) and, for each irreducible factor of degree >= 2, builds the number
// field K = Q(alpha) that irreducible factor generates (nimblecas.algnum) and computes the
// logarithm argument as a gcd of A - alpha*D' and D over K[x] (nimblecas.algpoly). The
// result is a conjugate-sum block: alpha ranges implicitly over every root (conjugate) of
// that irreducible factor, alpha's canonical representative being field.generator(). A
// completeness identity (sum of field-degree * argument-degree over every term equals
// deg D) is checked before returning, so log_part_extended never emits a partial answer.
//
// Every operation is exact and overflow-checked (Result / MathError, Rule 32).

export module nimblecas.rothstein;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.algnum;
import nimblecas.algpoly;

export namespace nimblecas {

// The largest degree of the denominator integrated: R(t) takes deg D + 1 resultants.
inline constexpr std::int64_t kMaxLogDegree = 24;

// One logarithmic summand coefficient * log(argument), with argument monic of degree >= 1.
struct LogTerm {
    Rational coefficient;    // c — a rational residue
    RationalPoly argument;   // gcd(A - c*D', D), monic, deg >= 1
};

// int A/D dx = sum over terms of coefficient * log(argument).
struct LogarithmicPart {
    std::vector<LogTerm> terms;
};

// A conjugate-sum block of the logarithmic part contributed by an irreducible factor of
// the Rothstein-Trager resultant R(t) of degree >= 2: the residues are the FULL set of
// conjugates beta of `residue` (the roots of field.modulus()), and the block stands for
//     sum over conjugates beta of R_i  of  beta * log( argument with alpha -> beta ),
// where `argument` is a single monic polynomial in x over field == Q(alpha), deg >= 1.
// `residue` is always field.generator() (alpha itself, the canonical representative).
struct AlgebraicLogTerm {
    NumberField field;
    AlgebraicNumber residue;
    AlgebraicPoly argument;
};

// The logarithmic part with irrational/complex residues expressed exactly via algebraic
// extension fields instead of being punted to not_implemented: a rational-residue term
// for every degree-1 irreducible factor of R(t), and a conjugate-sum block for every
// irreducible factor of degree >= 2.
struct ExtendedLogarithmicPart {
    std::vector<LogTerm> rational_terms;
    std::vector<AlgebraicLogTerm> algebraic_terms;
};

// Rothstein-Trager logarithmic integration of A/D over Q, with D square-free and
// deg A < deg D. Fails with division_by_zero (D == 0), not_implemented (an improper
// input, a residue that is not rational, or deg D above kMaxLogDegree), or overflow. The
// resultant and the gcds run over the unbounded rationals, so overflow means that a residue
// or a coefficient of an argument does not fit an int64 rational, or, for algebraic
// residues, that the number-field gcd overflowed.
[[nodiscard]] auto log_part(const RationalPoly& numerator, const RationalPoly& denominator)
    -> Result<LogarithmicPart>;

// Rothstein-Trager logarithmic integration of A/D over Q, expressing every residue
// exactly: rational residues become `rational_terms` (identical to log_part's output when
// every residue happens to be rational) and irrational/complex residues become conjugate-
// sum blocks in `algebraic_terms` over the number field each one generates. Fails with
// division_by_zero (D == 0), not_implemented (an improper input, or the internal
// factorization exhausting its search budget), domain_error (an internal completeness
// check failed — never returned alongside a partial result), or overflow.
[[nodiscard]] auto log_part_extended(const RationalPoly& numerator,
                                      const RationalPoly& denominator)
    -> Result<ExtendedLogarithmicPart>;

}  // namespace nimblecas
