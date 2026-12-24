// NimbleCAS splitting-field construction over a number field: Trager's norm-based
// factorization of AlgebraicPoly over a NumberField, adjunction of a single root of an
// irreducible extension polynomial via a primitive-element search, and iterated
// adjunction to build the splitting field of a batch of Q-irreducible polynomials
// (§7 algebra substrate; builds on nimblecas.algnum / nimblecas.algpoly).
// @author Olumuyiwa Oluwasanmi
//
// FACTOR_OVER_FIELD (Trager's norm algorithm). Given L = Q(gamma) = Q[t]/(h(t)) and a
// squarefree f in L[x], pick an integer shift s from the deterministic sequence
// 0, 1, -1, 2, -2, ... and set g(x) = f(x - s*gamma). The norm N(x) = Norm_{L/Q}(g) is a
// polynomial in Q[x] of degree [L:Q]*deg(f); since h is monic, Norm_{L/Q}(b) for a field
// element b (represented as a degree-<[L:Q] residue polynomial in t) is exactly the plain
// resultant Res_t(h(t), b(t)) -- no leading-coefficient normalisation is needed. N(x) is
// recovered by evaluation-interpolation: sample g at deg(N)+1 rational points x0 (writing
// g(x0, t) as a Q[t] polynomial via the field elements' own residues), take the resultant
// against h at each sample, and Lagrange-interpolate. If N is not squarefree the shift was
// unlucky; the search retries the next s up to the bound |s| <= 2*[L:Q]*deg(f). Once N is
// squarefree, factor_over_Q_int64(N) gives its Q-irreducible pieces N_i, and the corresponding
// L-factor of g is gcd_L(g, embed_L(N_i)); shifting back by x -> x + s*gamma and
// normalising monic recovers the L-factors of f. The reconstruction f == lc(f) * prod(f_i)
// is re-verified before returning (Rule 32): a mismatch is an embedding bug, not a
// mathematical possibility, and is reported as domain_error rather than presented as fact.
//
// ADJOIN_ROOT (simple-extension primitive-element search). Given g irreducible over L of
// degree e >= 2, the Q-algebra M0 = L[y]/(g(y)) has Q-basis {alpha^i * beta^j : 0<=i<[L:Q],
// 0<=j<e} (alpha = L's generator, beta = the class of y), dimension n = [L:Q]*e. A
// candidate primitive element gamma' = beta + c*alpha (c = 1, -1, 2, -2, ... in a bounded
// search) has its Q-linear multiplication matrix built on that basis; gamma' is primitive
// iff that matrix's minimal polynomial (via nimblecas.frobenius) has degree exactly n. The
// minimal polynomial h' is then automatically irreducible when M0 truly is a field -- and
// conversely, if g were NOT actually irreducible over L, M0 is a product of smaller fields,
// and any degree-n minimal polynomial found there is necessarily REDUCIBLE (Q[z]/(minpoly)
// would be isomorphic to the non-field M0), so NumberField::create(h') honestly rejects it.
// M = Q[z]/(h') is built, then alpha and beta are recovered as Q-polynomials in gamma' by
// solving the (invertible, since gamma' is primitive) linear system expressing the powers
// gamma'^0..gamma'^(n-1) against the targets "alpha" and "beta" in the same coordinates.
// Before returning, both g(root) == 0 and L.modulus()(old_generator) == 0 are indepedently
// re-verified in M (Rule 32): an embedding bug is caught at the source, not downstream.
//
// SPLITTING_FIELD. Input factors are sorted into a canonical order (degree ascending, then
// coefficient-lexicographic) purely to make the field-growth sequence deterministic; results
// are reported back in the CALLER's original order. The starting field is Q[x]/(first
// non-linear factor in canonical order), or the trivial degree-1 field Q[t]/(t) (representing
// Q itself) when every input factor is already linear. Each outer pass re-embeds and
// re-factors EVERY input factor over the current field via factor_over_field_int64 (a fresh
// recomputation each pass rather than incremental bookkeeping -- simpler and no less
// correct at the small scale this module targets) and picks the first non-linear
// irreducible piece encountered as the next adjunction target; adjoin_root_int64 extends the
// field and the pass repeats. The loop stops when every factor splits into exactly deg_i
// distinct linear pieces, which is re-verified (Rule 32) before the roots are reported.
//
// HONESTY (Rule 32). Nothing throws; nothing returns a plausible-but-wrong field or root.
// [L:Q] exceeding max_degree at any point -- the initial field, or a subsequent
// adjunction -- is MathError::not_implemented (a quartic with Galois group S4 needs degree
// 24; this module refuses rather than guess). Exhausting the shift bound in Trager's
// algorithm (no squarefree norm found) or the primitive-element search bound in adjoin_root_int64
// is MathError::not_implemented. factor_over_Q_int64's own internal budget and any int64 Rational
// overflow propagate as not_implemented / overflow respectively. The practical envelope, in
// line with factor_over_Q_int64 and NumberField, is roughly degree <= 6 with small coefficients;
// beyond that, an honest not_implemented is preferred over a wrong answer.

export module nimblecas.splitfield;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.algnum;
import nimblecas.algpoly;

export namespace nimblecas {

// Factor a SQUAREFREE f in L[x] into its monic L-irreducible factors, via Trager's norm
// algorithm. f must live in `l` (else domain_error); the zero polynomial is domain_error.
// A nonzero constant f yields an empty list (no non-unit factors); a linear f yields itself
// (monic). Fails with MathError::not_implemented when no shift in the bounded search
// |s| <= 2*[L:Q]*deg(f) yields a squarefree norm, or when factor_over_Q_int64(N) exceeds its own
// budget; with MathError::overflow on an int64 arithmetic boundary. The reconstruction
// f == lc(f) * prod(factors) is verified before returning (domain_error on mismatch).
[[nodiscard]] auto factor_over_field_int64(const NumberField& l, const AlgebraicPoly& f)
    -> Result<std::vector<AlgebraicPoly>>;

// The roots of f that lie in L, read off the degree-1 factors of factor_over_field_int64(l, f)
// as lambda = -c0/c1. Order matches factor_over_field_int64's (unspecified but deterministic)
// factor order. Errors propagate from factor_over_field_int64.
[[nodiscard]] auto roots_in_field_int64(const NumberField& l, const AlgebraicPoly& f)
    -> Result<std::vector<AlgebraicNumber>>;

// A simple extension M >= L containing a root of g, plus the images in M of L's generator
// (`old_generator`, needed to re-embed any other element of L into M) and of the adjoined
// root itself (`root`).
struct AdjoinedRoot {
    NumberField field;
    AlgebraicNumber old_generator;
    AlgebraicNumber root;
};

// Adjoin a root of g (irreducible over L, deg g = e >= 2) to L, building M = Q(gamma') as a
// SIMPLE extension via a primitive-element search gamma' = beta + c*alpha over
// c = 1, -1, 2, -2, .... Fails with domain_error when g does not live in `l` or has degree
// < 2; with MathError::not_implemented when no primitive element is found within the
// bounded search (this is also the honest signal if g was not actually irreducible over L
// -- see the module header); with overflow on an int64 arithmetic boundary; with
// domain_error if the mandatory post-construction verification (g(root) == 0 and
// L.modulus()(old_generator) == 0, both checked in M) fails.
[[nodiscard]] auto adjoin_root_int64(const NumberField& l, const AlgebraicPoly& g)
    -> Result<AdjoinedRoot>;

// The splitting field of a batch of Q-irreducible polynomials, together with each
// polynomial's full set of roots in that field (in the SAME order as `irreducibles`).
struct SplittingField {
    NumberField field;
    std::vector<std::pair<RationalPoly, std::vector<AlgebraicNumber>>> roots;
};

// Build the splitting field of `irreducibles` (each assumed Q-irreducible; a non-positive
// degree entry is domain_error), refusing to build a field of degree exceeding
// `max_degree` at any point (the initial field or any subsequent adjunction) with
// MathError::not_implemented -- the honest boundary, since e.g. a quartic with Galois
// group S4 needs degree 24. Errors from factor_over_field_int64 / adjoin_root_int64 propagate
// (not_implemented / overflow / domain_error). A defensive completeness guard (every
// factor contributes exactly deg_i pairwise-distinct roots) is re-verified before
// returning; a violation is domain_error (an embedding bug, not a mathematical
// possibility for a genuinely Q-irreducible, hence separable, input).
[[nodiscard]] auto splitting_field_int64(std::span<const RationalPoly> irreducibles,
                                    std::int64_t max_degree) -> Result<SplittingField>;

}  // namespace nimblecas
