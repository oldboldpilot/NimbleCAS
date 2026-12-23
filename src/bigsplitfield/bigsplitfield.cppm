// NimbleCAS splitting-field construction over a number field on the UNBOUNDED rationals:
// Trager's norm-based factorization of BigAlgebraicPoly over a BigNumberField, adjunction of
// a single root of an irreducible extension polynomial via a primitive-element search, and
// iterated adjunction to build the splitting field of a batch of Q-irreducible polynomials
// (§7 algebra substrate; the bignum mirror of nimblecas.splitfield, built on
// nimblecas.bigalgnum / nimblecas.bigalgpoly).
// @author Olumuyiwa Oluwasanmi
//
// This is the arbitrary-precision analogue of nimblecas.splitfield. Where that module carries
// int64 Rational / RationalPoly coefficients and surfaces MathError::overflow the moment an
// intermediate numerator or denominator saturates, this one carries BigRational /
// BigRationalPoly coefficients and has NO such ceiling. That is the whole point of this tier:
// the int64 splitfield OVERFLOWS while building the degree-6 splitting field of x^3 - 2 (its
// Trager norms and primitive-element multiplication matrices dwarf the ~9.22e18 int64
// envelope), whereas here every intermediate is the exact element of Q it mathematically is,
// so the construction runs to completion. MathError::overflow can NEVER occur on this tier.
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
// squarefree, factor_over_Q(N) gives its Q-irreducible pieces N_i, and the corresponding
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
// iff that matrix's minimal polynomial (via nimblecas.bigfrobenius) has degree exactly n.
//
// HONESTY DIVERGENCE FROM the int64 splitfield (documented, load-bearing). In the int64 tier
// the degree-n minimal polynomial h' is automatically irreducible when M0 truly is a field,
// and NumberField::create(h') honestly REJECTS a reducible h' (the signal that g was not
// actually irreducible over L, so M0 is a product of smaller fields). But BigNumberField at
// this tier has NO polynomial-factoring layer: BigNumberField::create does NOT prove
// irreducibility -- it only normalises to monic. So the primitivity criterion "minimal-
// polynomial degree == n" is INSUFFICIENT on its own here. To preserve the exact honesty
// invariant, this module additionally verifies h' is Q-IRREDUCIBLE via
// bigfactor::factor_over_Q(h'), confirming a single irreducible factor of multiplicity 1 and
// degree n; a nontrivial factorization means gamma' is NOT primitive (g was not actually
// irreducible over L), so the bounded search continues, and an exhausted search returns
// MathError::not_implemented -- exactly the honest signal the int64 path emits. Once h' is
// proven irreducible, M = Q[z]/(h') is built, then alpha and beta are recovered as
// Q-polynomials in gamma' by solving the (invertible, since gamma' is primitive) linear
// system expressing the powers gamma'^0..gamma'^(n-1) against the targets "alpha" and "beta"
// in the same coordinates. Before returning, both g(root) == 0 and L.modulus()(old_generator)
// == 0 are independently re-verified in M (Rule 32): an embedding bug is caught at the source.
//
// SPLITTING_FIELD. Input factors are sorted into a canonical order (degree ascending, then
// coefficient-lexicographic) purely to make the field-growth sequence deterministic; results
// are reported back in the CALLER's original order. The starting field is always the trivial
// degree-1 field Q[t]/(t) (representing Q itself), grown one adjoined root at a time. The
// LOAD-BEARING design choice is INCREMENTAL ROOT-DIVISION: rather than re-factor the FULL
// input p_i over each enlarged field (which for x^3 - 2 over its degree-6 splitting field
// would demand a Trager norm of degree [L:Q]*deg = 6*3 = 18, far beyond factor_over_Q's
// Kronecker budget), the driver keeps, per input, only the not-yet-split COFACTOR: each pass
// pulls out every linear factor cheaply, notes the first non-linear irreducible piece as the
// next adjunction target, then -- after adjoin_root extends the field -- re-embeds every
// cofactor and found root forward and DIVIDES the freshly adjoined root out of its cofactor.
// Every polynomial ever handed to factor_over_field is therefore the reduced cofactor, whose
// Trager norm stays low (<= 6 for x^3 - 2), so the construction the int64 tier cannot even
// reach by overflow runs to completion here. The loop stops when every cofactor is fully
// split into linear factors; the completeness invariant (each input contributes exactly deg_i
// pairwise-distinct roots) is re-verified (Rule 32) before the roots are reported.
//
// HONESTY (Rule 32). Nothing throws; nothing returns a plausible-but-wrong field or root.
// Because BigRational / BigRationalPoly arithmetic only combines magnitudes, it CANNOT
// overflow -- MathError::overflow can NEVER arise on this tier, which is exactly the int64
// splitfield's overflow boundary that this module removes. [L:Q] exceeding max_degree at any
// point -- the initial field, or a subsequent adjunction -- is MathError::not_implemented (a
// quartic with Galois group S4 needs degree 24; this module refuses rather than guess).
// Exhausting the shift bound in Trager's algorithm (no squarefree norm found) or the
// primitive-element search bound in adjoin_root is MathError::not_implemented, and
// factor_over_Q's own internal budget propagates as not_implemented. Field-mismatch,
// degree < 2 in adjoin_root, and any embedding-verification failure are domain_error. The
// practical envelope, in line with factor_over_Q and BigNumberField, is roughly degree <= 6
// with small coefficients; beyond that, an honest not_implemented is preferred over a wrong
// answer -- but within it, this tier completes cases (like x^3 - 2's degree-6 splitting
// field) that the int64 tier cannot, because its intermediate arithmetic overflows.

export module nimblecas.bigsplitfield;

import std;
import nimblecas.core;
import nimblecas.bigratpoly;
import nimblecas.bigrational;
import nimblecas.bigalgnum;
import nimblecas.bigalgpoly;

export namespace nimblecas {

// The work budget. Trager's algorithm factors a norm of degree [L:Q] * deg f and then takes
// gcds in L[x], whose cost grows without bound with that degree and with the size of the
// coefficients. With n that norm degree and b the total size in bits of the nonzero
// coefficients of f and of L's modulus, n above kMaxNormDegree or n * n * b above
// kMaxFieldWork is MathError::not_implemented before any work.
inline constexpr std::int64_t kMaxNormDegree = 12;
inline constexpr std::size_t kMaxFieldWork = 4000;

// Factor a SQUAREFREE f in L[x] into its monic L-irreducible factors, via Trager's norm
// algorithm. f must live in `l` (else domain_error); the zero polynomial is domain_error.
// A nonzero constant f yields an empty list (no non-unit factors); a linear f yields itself
// (monic). Fails with MathError::not_implemented when no shift in the bounded search
// |s| <= 2*[L:Q]*deg(f) yields a squarefree norm, or when factor_over_Q(N) exceeds its own
// budget, or the work budget above is exceeded. The exact bignum arithmetic never overflows. The
// reconstruction
// f == lc(f) * prod(factors) is verified before returning (domain_error on mismatch).
[[nodiscard]] auto factor_over_field(const BigNumberField& l, const BigAlgebraicPoly& f)
    -> Result<std::vector<BigAlgebraicPoly>>;

// The roots of f that lie in L, read off the degree-1 factors of factor_over_field(l, f)
// as lambda = -c0/c1. Order matches factor_over_field's (unspecified but deterministic)
// factor order. Errors propagate from factor_over_field.
[[nodiscard]] auto roots_in_field(const BigNumberField& l, const BigAlgebraicPoly& f)
    -> Result<std::vector<BigAlgebraicNumber>>;

// A simple extension M >= L containing a root of g, plus the images in M of L's generator
// (`old_generator`, needed to re-embed any other element of L into M) and of the adjoined
// root itself (`root`).
struct BigAdjoinedRoot {
    BigNumberField field;
    BigAlgebraicNumber old_generator;
    BigAlgebraicNumber root;
};

// Adjoin a root of g (irreducible over L, deg g = e >= 2) to L, building M = Q(gamma') as a
// SIMPLE extension via a primitive-element search gamma' = beta + c*alpha over
// c = 1, -1, 2, -2, .... Fails with domain_error when g does not live in `l` or has degree
// < 2; with MathError::not_implemented when the work budget above is exceeded, or no primitive element is found within the bounded
// search (this is also the honest signal if g was not actually irreducible over L, since this
// tier proves primitivity by verifying h' is Q-irreducible via factor_over_Q -- see the module
// header), or when factor_over_Q exceeds its own budget; with domain_error if the mandatory
// post-construction verification (g(root) == 0 and L.modulus()(old_generator) == 0, both
// checked in M) fails. The exact bignum arithmetic never overflows.
[[nodiscard]] auto adjoin_root(const BigNumberField& l, const BigAlgebraicPoly& g)
    -> Result<BigAdjoinedRoot>;

// The splitting field of a batch of Q-irreducible polynomials, together with each
// polynomial's full set of roots in that field (in the SAME order as `irreducibles`).
struct BigSplittingField {
    BigNumberField field;
    std::vector<std::pair<BigRationalPoly, std::vector<BigAlgebraicNumber>>> roots;
};

// Build the splitting field of `irreducibles` (each assumed Q-irreducible; a non-positive
// degree entry is domain_error), refusing to build a field of degree exceeding
// `max_degree` at any point (the initial field or any subsequent adjunction) with
// MathError::not_implemented -- the honest boundary, since e.g. a quartic with Galois
// group S4 needs degree 24. The work budget above applies to every step, so a max_degree
// above what it allows does not buy a longer run. Errors from factor_over_field / adjoin_root propagate
// (not_implemented / domain_error; overflow is impossible on this tier). A defensive
// completeness guard (every factor contributes exactly deg_i pairwise-distinct roots) is
// re-verified before returning; a violation is domain_error (an embedding bug, not a
// mathematical possibility for a genuinely Q-irreducible, hence separable, input).
[[nodiscard]] auto splitting_field(std::span<const BigRationalPoly> irreducibles,
                                    std::int64_t max_degree) -> Result<BigSplittingField>;

}  // namespace nimblecas
