// NimbleCAS Jordan canonical form WITH the transforming matrix P (A = P*J*P^{-1}),
// exact over Q, over a simple quadratic extension field Q(alpha), and over the general
// splitting field of the characteristic polynomial's non-linear irreducible factors
// (ROADMAP §7.10).
// @author Olumuyiwa Oluwasanmi
//
// The Jordan canonical form J of a square matrix A is block-diagonal, one Jordan block
//
//        [ l 1 0 ... 0 ]
//        [ 0 l 1 ... 0 ]
//   J_k =[ ...         ]      (eigenvalue l on the diagonal, 1 on the superdiagonal)
//        [ 0 0 0 ... 1 ]
//        [ 0 0 0 ... l ]
//
// per Jordan chain, together with an invertible P whose columns are the generalized
// eigenvectors so that A*P == P*J exactly. Unlike the Frobenius / rational canonical form
// (nimblecas.frobenius, which is always exact over Q because it never needs the
// eigenvalues), the Jordan form is built FROM the eigenvalues, so it can only be exact
// where the eigenvalues can be represented exactly. This module delivers three honest
// tiers (Rule 32 throughout — an EXACT verified result or an honest MathError; never a
// wrong P and never a decimalized eigenvalue):
//
//   TIER 1  rational_jordan_form(A) — when the characteristic polynomial SPLITS over Q
//           (every eigenvalue is rational). J and P are computed exactly over Q. The
//           generalized eigenspaces are the null spaces of (A - l*I)^k; Jordan chains are
//           read off by the standard top-down nullity construction; A*P == P*J and the
//           invertibility of P are VERIFIED exactly before returning. This is the primary,
//           must-have tier. A matrix whose char poly does not split over Q is a
//           domain_error here (there is no Jordan form over Q) — use jordan_form instead.
//
//   TIER 2  jordan_form(A) — when the char poly does NOT split over Q but its only
//           non-linear irreducible factor is a SINGLE quadratic q(x) = x^2 + b x + c
//           (possibly repeated), whose two conjugate roots (-b +/- alpha)/... both live in
//           the quadratic extension Q(alpha) = Q[x]/(q). Every eigenvalue — the rational
//           ones and the conjugate pair alpha, (-b - alpha) — is embedded in Q(alpha), and
//           the entire generalized-eigenvector linear algebra (RREF / null space / chains)
//           is carried out exactly over the AlgebraicNumber field. A*P == P*J over Q(alpha)
//           and the invertibility of P are VERIFIED exactly. J and P are returned as
//           matrices of AlgebraicNumber that carry their NumberField (see AlgebraicJordan).
//
//   TIER 3  jordan_form(A) / jordan_form(A, max_field_degree) — when the char poly's
//           non-linear irreducible factors do NOT fit the single-quadratic Tier 2 case (an
//           irreducible factor of degree >= 3 is present, OR two or more DISTINCT
//           irreducible quadratic factors appear), the GENERAL splitting field of every
//           non-linear factor is built via nimblecas.splitfield::splitting_field, capped at
//           `max_field_degree` (default kDefaultMaxSplittingFieldDegree = 12; e.g. a quartic
//           with Galois group S4 needs degree 24 and is refused). Every eigenvalue -- the
//           rational ones and every harvested root of every non-linear factor -- is rebuilt
//           in that ONE common field, and the SAME compute_groups -> assemble -> verify
//           pipeline as Tier 2 produces J and P. Fails honestly with
//           MathError::not_implemented when splitting_field's own envelope is exceeded (a
//           possibility for large or high-Galois-group factors); jordan_structure remains
//           the exact-over-Q fallback in that case -- never a wrong or decimalized answer.
//
// The tier boundary is documented precisely in docs/reference/jordan.md.

export module nimblecas.jordan;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.algnum;
import nimblecas.bigalgnum;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// TIER 1 result — Jordan form and transform over Q.
// ---------------------------------------------------------------------------
// jordan is the block-diagonal Jordan matrix J; transform is the invertible P with
// A*transform == transform*jordan exactly (equivalently transform^{-1}*A*transform == J).
// Both are exact Rational matrices. For the 0x0 matrix both are the empty 0x0 matrix.
struct RationalJordan {
    Matrix jordan;     // J
    Matrix transform;  // P  (A*P == P*J, P invertible)
};

// ---------------------------------------------------------------------------
// TIER 2 result — Jordan form and transform over a quadratic extension Q(alpha).
// ---------------------------------------------------------------------------
// field is the simple extension Q(alpha) = Q[x]/(q) the eigenvalues live in. jordan (J)
// and transform (P) are dense row-major matrices of AlgebraicNumber over that field, with
// A*P == P*J over Q(alpha) exactly and P invertible. Every entry is an exact element of
// the field (a rational-coefficient residue), never a floating-point approximation.
struct AlgebraicJordan {
    NumberField field;
    std::vector<std::vector<AlgebraicNumber>> jordan;     // J, n x n over Q(alpha)
    std::vector<std::vector<AlgebraicNumber>> transform;  // P, n x n over Q(alpha)
};

// TIER 1. The Jordan canonical form J and transforming matrix P of A over Q, valid when
// the characteristic polynomial splits over Q (all eigenvalues rational). Returns {J, P}
// with A*P == P*J and P invertible, both verified exactly. Fails with:
//   * domain_error — A is not square, OR the characteristic polynomial does NOT split
//     over Q (some eigenvalue is irrational/complex — there is no Jordan form over Q; try
//     jordan_form for the single-quadratic-extension case);
//   * overflow — an int64 numerator/denominator overflow in the exact arithmetic.
[[nodiscard]] auto rational_jordan_form(const Matrix& a) -> Result<RationalJordan>;

// The default cap on the degree of the splitting field the TIER 3 general path is willing
// to build (see jordan_form(a, max_field_degree) below). 12 comfortably covers e.g. two or
// three independent quadratics (degree <= 8) or a cubic with an S3 Galois group (degree 6);
// a quartic with Galois group S4 (degree 24) is out of this default's reach.
inline constexpr std::int64_t kDefaultMaxSplittingFieldDegree = 12;

// The work budget: every function here refuses a square matrix of order above kMaxJordanSize
// with not_implemented, and jordan_form_bignum also refuses an order times field degree above
// kMaxFieldDimension.
inline constexpr std::size_t kMaxJordanSize = 8;
inline constexpr std::int64_t kMaxFieldDimension = 24;

// TIER 2 / TIER 3. The Jordan canonical form J and transforming matrix P of A over the field
// its eigenvalues live in: the simple quadratic extension Q(alpha) when the char poly's only
// non-linear irreducible factor is a single quadratic (possibly repeated) -- TIER 2 -- or
// else the GENERAL splitting field of every non-linear irreducible factor, built via
// nimblecas.splitfield and capped at `max_field_degree` -- TIER 3. Returns {field, J, P}
// with A*P == P*J over `field` and P invertible, verified exactly. The single-argument
// overload uses kDefaultMaxSplittingFieldDegree. Fails with:
//   * domain_error — A is not square or is 0x0, OR the char poly splits over Q (no
//     extension is needed — use rational_jordan_form instead);
//   * not_implemented — building the splitting field of the non-linear factors would exceed
//     `max_field_degree` at some point, or any of splitting_field's own internal budgets is
//     exceeded (an honest refusal — jordan_structure remains the exact-over-Q fallback);
//   * overflow — an int64 overflow in the exact arithmetic.
[[nodiscard]] auto jordan_form(const Matrix& a) -> Result<AlgebraicJordan>;
[[nodiscard]] auto jordan_form(const Matrix& a, std::int64_t max_field_degree)
    -> Result<AlgebraicJordan>;

// ---------------------------------------------------------------------------
// TIER 3 (bignum) result — Jordan form and transform over the UNBOUNDED splitting field.
// ---------------------------------------------------------------------------
// The arbitrary-precision mirror of AlgebraicJordan: field is a BigNumberField (BigRational
// coefficients, no int64 ceiling), and jordan (J) / transform (P) are dense row-major
// matrices of BigAlgebraicNumber with A*P == P*J over `field` exactly and P invertible. This
// tier exists so that splitting fields whose construction OVERFLOWS the int64 AlgebraicJordan
// tier -- the headline case being the degree-6 splitting field of x^3 - 2 -- still yield an
// exact Jordan form. Every entry is an exact element of the field, never a float.
struct BigAlgebraicJordan {
    BigNumberField field;
    std::vector<std::vector<BigAlgebraicNumber>> jordan;     // J, n x n over `field`
    std::vector<std::vector<BigAlgebraicNumber>> transform;  // P, n x n over `field`
};

// TIER 3 over the UNBOUNDED rationals. The bignum mirror of jordan_form's general splitting-
// field path: it builds the splitting field of the characteristic polynomial's non-linear
// irreducible factors on BigRational via nimblecas.bigsplitfield, so it NEVER fails with
// overflow. A matrix whose eigenvalue splitting field the int64 jordan_form cannot construct
// without saturating int64 -- e.g. the companion matrix of x^3 - 2, whose splitting field has
// degree 6 -- is handled exactly here. The characteristic polynomial and its Q-factorization
// are computed on the int64 tier (their coefficients are small, bounded by the entries of A --
// overflow strikes only later, inside the splitting-field arithmetic), and only the non-linear
// factors are lifted to BigRationalPoly for the bignum splitting_field; A and the rational
// eigenvalues are then embedded into that one common field and the SAME
// compute_groups -> assemble -> verify pipeline (S = BigAlgebraicNumber) produces J and P.
// The single-argument overload uses kDefaultMaxSplittingFieldDegree. Fails with:
//   * domain_error — A is not square or is 0x0, OR the char poly splits over Q (no extension
//     is needed — use rational_jordan_form);
//   * not_implemented — the bignum splitting field would exceed `max_field_degree` at some
//     point, or one of bigsplitfield's own internal budgets (Trager's shift search, the
//     primitive-element search, factor_over_Q_int64's budget) is exceeded;
// No step overflows: the characteristic polynomial and its factors are exact numbers of any size too.
[[nodiscard]] auto jordan_form_bignum(const Matrix& a) -> Result<BigAlgebraicJordan>;
[[nodiscard]] auto jordan_form_bignum(const Matrix& a, std::int64_t max_field_degree)
    -> Result<BigAlgebraicJordan>;

// ---------------------------------------------------------------------------
// jordan_structure — the exact-over-Q Jordan block STRUCTURE (Segre characteristic),
// without constructing any extension field.
// ---------------------------------------------------------------------------
// For each irreducible factor m_i(x) of the characteristic polynomial (degree d_i,
// multiplicity e_i in the characteristic polynomial), EVERY one of the d_i conjugate
// roots of m_i has the SAME Jordan block-size partition of e_i (by Galois symmetry --
// A is rational, so its char poly's irreducible factors are exactly the minimal
// polynomials of Galois orbits, and conjugate roots are indistinguishable to any
// rational invariant such as rank). block_sizes holds that shared partition,
// descending, summing to e_i.
struct JordanFactorStructure {
    RationalPoly factor;   // the irreducible factor m_i(x), as returned by
                            // factor_over_Q_int64 (a primitive integer polynomial lifted
                            // into Q[x]; not necessarily monic)
    std::int64_t degree;      // d_i = deg(m_i) -- the number of conjugate roots
    std::int64_t multiplicity;  // e_i -- the multiplicity of m_i in the char poly
    std::vector<std::int64_t> block_sizes;  // descending; sum == multiplicity
};

// The full Jordan block structure of A: one JordanFactorStructure per distinct
// irreducible factor of the characteristic polynomial, in canonical order (factor
// degree ascending, then coefficient-lexicographic -- comparing coefficient(d),
// coefficient(d-1), ..., coefficient(0) in that order -- among equal-degree factors).
// Deterministic regardless of factor_over_Q_int64's unordered return order.
struct JordanStructure {
    std::vector<JordanFactorStructure> factors;
};

// The exact-over-Q Jordan block structure (Segre characteristic) of A, valid for ANY
// square rational matrix -- including one whose eigenvalues are irrational or complex
// -- WITHOUT constructing the splitting field they live in. Complements jordan_form
// (Tiers 1-3 above), which additionally builds a transforming matrix P and therefore
// needs the eigenvalues to be representable (rational, or in a single quadratic
// extension). jordan_structure needs neither: rank is invariant under field
// extension, so the block-size partition shared by an irreducible factor's conjugate
// roots is computable entirely over Q from the ranks of powers of m_i(A).
//
// ALGORITHM. p = characteristic_polynomial_int64(A); factor p over Q via factor_over_Q_int64 into
// (m_i, e_i) pairs. For each factor of degree d_i: with M = m_i(A) (Horner
// evaluation over the Matrix ring), nu_k = (n - rank(M^k)) / d_i is the total
// dimension -- shared out evenly over the d_i conjugate roots -- of the generalized
// eigenspace at level k; the standard nullity identity
// #blocks_of_size_k = 2*nu_k - nu_{k-1} - nu_{k+1} (nu_0 = 0) then recovers the Segre
// characteristic common to every conjugate root of m_i.
//
// Fails with:
//   * domain_error -- A is not square; OR (n - rank(M^k)) is not evenly divisible by
//     d_i for some computed power (an honest guard -- Rule 32 -- against ever
//     truncating to a plausible-looking but wrong Segre characteristic; unreachable
//     for a correct characteristic polynomial and exact arithmetic); OR the recovered
//     block sizes do not sum to the factor's multiplicity (the same honesty guard,
//     symmetric case).
//   * overflow -- an int64 numerator/denominator overflow in the exact arithmetic
//     (e.g. matrix powers of m_i(A) growing large on big inputs).
//   * whatever error characteristic_polynomial_int64 / factor_over_Q_int64 propagate (e.g.
//     not_implemented if factor_over_Q_int64's Kronecker search exceeds its internal
//     divisor-tuple budget).
[[nodiscard]] auto jordan_structure(const Matrix& a) -> Result<JordanStructure>;

}  // namespace nimblecas
