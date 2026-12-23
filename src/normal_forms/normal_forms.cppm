// NimbleCAS normal forms: canonical forms of polynomial matrices, rational matrices and pencils,
// exact over Q and Q[x], each with the transforming matrices as a certificate.
// @author Olumuyiwa Oluwasanmi
//
// Constant matrices are BigMatrix and polynomials BigRationalPoly, so no operation overflows
// (the Weyr form, built on nimblecas.jordan, is the exception). Cost grows with coefficient
// size; dimensions above kMaxFormDimension are refused.

export module nimblecas.normal_forms;

import std;
import nimblecas.core;
import nimblecas.matrix;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.bigratpoly;

export namespace nimblecas {

inline constexpr std::size_t kMaxFormDimension = 64;

// A dense row-major matrix over Q[x]. data.size() == rows * cols.
struct PolyMatrix {
    std::size_t rows{};
    std::size_t cols{};
    std::vector<BigRationalPoly> data;

    [[nodiscard]] static auto zero(std::size_t rows, std::size_t cols) -> PolyMatrix;
    [[nodiscard]] static auto identity(std::size_t n) -> PolyMatrix;
    // x I - A for a square A.
    [[nodiscard]] static auto characteristic(const BigMatrix& a) -> Result<PolyMatrix>;

    // Precondition: i < rows and j < cols.
    [[nodiscard]] auto at(std::size_t i, std::size_t j) const -> const BigRationalPoly& {
        return data.at(i * cols + j);
    }
    [[nodiscard]] auto at(std::size_t i, std::size_t j) -> BigRationalPoly& {
        return data.at(i * cols + j);
    }
    [[nodiscard]] auto times(const PolyMatrix& o) const -> Result<PolyMatrix>;
    // Square with a nonzero constant determinant.
    [[nodiscard]] auto is_unimodular() const -> Result<bool>;
    [[nodiscard]] auto operator==(const PolyMatrix& o) const -> bool {
        return rows == o.rows && cols == o.cols &&
               std::ranges::equal(data, o.data, [](const auto& p, const auto& q) {
                   return p.is_equal(q);
               });
    }
};

// --- Polynomial matrices -------------------------------------------------------

// left M right = form, with left and right unimodular and form diagonal with monic entries, each
// dividing the next, followed by zeros.
struct PolynomialSmith {
    PolyMatrix left;
    PolyMatrix form;
    PolyMatrix right;
};
[[nodiscard]] auto polynomial_smith_form(const PolyMatrix& m) -> Result<PolynomialSmith>;

// transform M = form, transform unimodular.
struct RowForm {
    PolyMatrix transform;
    PolyMatrix form;
};
// Row echelon form with monic pivots and, above each pivot, entries of lower degree. Unique.
[[nodiscard]] auto polynomial_hermite_form(const PolyMatrix& m) -> Result<RowForm>;
// Popov form, unique. The pivot of a row is its rightmost entry of largest degree. Pivots are
// monic, in distinct columns, and of larger degree than every other entry of their column; rows
// are ordered by (pivot degree, pivot column), and zero rows come last.
[[nodiscard]] auto popov_form(const PolyMatrix& m) -> Result<RowForm>;

// A rational function, denominator monic and nonzero, coprime to the numerator.
struct PolynomialRatio {
    BigRationalPoly numerator;
    BigRationalPoly denominator;
};
// left G right = diag(numerators[i] / denominators[i]) padded with zeros: each numerator divides
// the next and each denominator is divided by the next. `entries` is G in row-major order; a zero
// denominator is division_by_zero.
struct SmithMcMillan {
    PolyMatrix left;
    PolyMatrix right;
    std::vector<PolynomialRatio> diagonal;  // the nonzero entries: their count is the normal rank
};
[[nodiscard]] auto smith_mcmillan_form(std::size_t rows, std::size_t cols,
                                       const std::vector<PolynomialRatio>& entries)
    -> Result<SmithMcMillan>;

// --- Similarity ----------------------------------------------------------------

// transform^-1 A transform = form.
struct SimilarityForm {
    BigMatrix form;
    BigMatrix transform;
    std::vector<BigRationalPoly> blocks;  // the polynomial of each companion block, in order
};
// The rational canonical form: companion blocks of the invariant factors, each dividing the next.
[[nodiscard]] auto invariant_rational_form(const BigMatrix& a) -> Result<SimilarityForm>;
// The primary rational canonical form: companion blocks of the elementary divisors p^e, ordered
// by (degree of p, coefficients of p, e). not_implemented if factoring passes its budget.
[[nodiscard]] auto primary_rational_form(const BigMatrix& a) -> Result<SimilarityForm>;

// An invertible S with S^-1 A S = B, or nothing when A and B are not similar over Q.
[[nodiscard]] auto similarity_transform(const BigMatrix& a, const BigMatrix& b)
    -> Result<std::optional<BigMatrix>>;

// The Weyr form of a rational matrix whose eigenvalues are all rational (domain of
// rational_jordan_form): eigenvalue blocks in the Jordan form's order, each with lambda I_w(k) on
// the diagonal and [I; 0] above it, w the Weyr characteristic. A transform = transform form.
// not_implemented if the characteristic polynomial's coefficients, cleared of denominators, pass
// 10^9 (the eigenvalue search would not end in reasonable time).
struct WeyrForm {
    Matrix form;
    Matrix transform;
    std::vector<std::vector<std::size_t>> characteristics;  // one non-increasing list per block
};
[[nodiscard]] auto weyr_form(const Matrix& a) -> Result<WeyrForm>;

// --- Equivalence ----------------------------------------------------------------

struct EquivalencePair {
    BigMatrix left;
    BigMatrix right;
};
// Invertible P, Q with P A Q = B, or nothing when the shapes or ranks differ.
[[nodiscard]] auto equivalence_transform(const BigMatrix& a, const BigMatrix& b)
    -> Result<std::optional<EquivalencePair>>;

struct PolyEquivalencePair {
    PolyMatrix left;
    PolyMatrix right;
};
// Unimodular P, Q with P A Q = B, or nothing when the Smith forms differ.
[[nodiscard]] auto polynomial_equivalence(const PolyMatrix& a, const PolyMatrix& b)
    -> Result<std::optional<PolyEquivalencePair>>;

// --- Pencils A - x B -----------------------------------------------------------

// The Kronecker structure of the pencil A - x B and the form itself. left (A - x B) right is the
// block diagonal of, in this order:
//   L_e      e x (e+1), rows -x in column i and 1 in column i+1, for each right minimal index e;
//   L_h^T    (h+1) x h, the transpose, for each left minimal index h;
//   I - x N  for each infinite elementary divisor of degree k, N the k x k nilpotent Jordan block;
//   C - x I  for each finite elementary divisor p^e, C its companion matrix.
struct KroneckerForm {
    BigMatrix a;      // left A right
    BigMatrix b;      // left B right
    BigMatrix left;
    BigMatrix right;
    std::vector<std::size_t> right_indices;           // ascending
    std::vector<std::size_t> left_indices;            // ascending
    std::vector<std::size_t> infinite_degrees;        // ascending
    std::vector<BigRationalPoly> finite_divisors;     // as primary_rational_form orders them
};
// domain_error for matrices of different sizes; undefined_value when the blocks found do not add up
// to the full size (an internal consistency check).
[[nodiscard]] auto kronecker_form(const BigMatrix& a, const BigMatrix& b) -> Result<KroneckerForm>;
// The same for a regular pencil (square, det(A - x B) not identically zero); domain_error
// otherwise. There are then no minimal indices.
[[nodiscard]] auto weierstrass_form(const BigMatrix& a, const BigMatrix& b)
    -> Result<KroneckerForm>;

// --- Congruence -----------------------------------------------------------------

// transform^T A transform = diagonal, A symmetric. The counts are Sylvester's inertia.
struct CongruenceDiagonal {
    BigMatrix diagonal;
    BigMatrix transform;
    std::size_t positive{};
    std::size_t negative{};
    std::size_t zero{};
};
[[nodiscard]] auto congruence_diagonalization(const BigMatrix& a) -> Result<CongruenceDiagonal>;

// transform^T A transform = diag([[0,1],[-1,0]], ..., 0, ...) for a skew-symmetric A.
struct SkewForm {
    BigMatrix form;
    BigMatrix transform;
    std::size_t rank{};
};
[[nodiscard]] auto skew_normal_form(const BigMatrix& a) -> Result<SkewForm>;
// The Pfaffian of a skew-symmetric matrix; pf(A)^2 = det A.
[[nodiscard]] auto pfaffian(const BigMatrix& a) -> Result<BigRational>;

// Whether two matrices, both symmetric or both skew-symmetric, are congruent over Q: S with
// S^T A S = B, or nothing when they are not. Skew-symmetric matrices are decided completely (by
// rank). Symmetric ones are refuted by rank, inertia or the square class of the determinant of
// the nondegenerate part, and confirmed when the two diagonalizations match term by term up to
// squares; any other pair is not_implemented.
[[nodiscard]] auto congruence_transform(const BigMatrix& a, const BigMatrix& b)
    -> Result<std::optional<BigMatrix>>;

// --- Nonnegative matrices --------------------------------------------------------

// The Frobenius normal form: a permutation making A block upper triangular with irreducible (or
// 1 x 1 zero) diagonal blocks. form(i, j) = A(order[i], order[j]).
struct NonnegativeForm {
    BigMatrix form;
    std::vector<std::size_t> order;
    std::vector<std::size_t> block_sizes;
    std::vector<std::size_t> periods;  // of each block; 0 for a 1 x 1 zero block
    bool irreducible{};                // one block, not 1 x 1 zero
    bool primitive{};                  // irreducible with period 1
};
[[nodiscard]] auto nonnegative_frobenius_form(const BigMatrix& a) -> Result<NonnegativeForm>;

}  // namespace nimblecas
