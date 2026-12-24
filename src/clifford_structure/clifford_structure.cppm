// NimbleCAS: real and complex Clifford algebras as matrix algebras over R, C and H, with the isomorphism in both
// directions, from minimal left ideals of primitive idempotents; the even subalgebra; Bott periodicity. Exact.
// @author Olumuyiwa Oluwasanmi
//
// Cl(p, q) has p generators with the square +1, then q with -1. Physicists' books that take v^2 = -|v|^2 have p and q
// exchanged. Elements are those of nimblecas.clifford_algebra for CliffordAlgebra::make({p, q, r}).

export module nimblecas.clifford_structure;

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.hypercomplex;
import nimblecas.hypercomplex.signature;
import nimblecas.quaternion;

export namespace nimblecas {

// --- Classification -------------------------------------------------------------------------------

enum class DivisionRing : std::uint8_t { real, complex, quaternion };

// The product of `copies` (1 or 2) algebras of square matrices of order `size` over the ring.
struct MatrixAlgebraType {
    DivisionRing ring = DivisionRing::real;
    std::size_t size = 1;
    std::size_t copies = 1;
    [[nodiscard]] auto operator==(const MatrixAlgebraType&) const -> bool = default;
    // The dimension over R.
    [[nodiscard]] auto dimension() const -> std::size_t;
    // "M(4, R)", "M(2, H) + M(2, H)".
    [[nodiscard]] auto to_string() const -> std::string;
};

// The type of Cl(p, q), which depends on p - q modulo 8. For r > 0 that of the quotient by the ideal of the null
// generators, the largest nilpotent one. domain_error for more than 60 generators.
[[nodiscard]] auto clifford_type(Signature signature) -> Result<MatrixAlgebraType>;
// Of the complex algebra with n generators: M(2^(n/2), C), or two copies of M(2^((n-1)/2), C) for odd n.
[[nodiscard]] auto complex_clifford_type(std::size_t generators) -> Result<MatrixAlgebraType>;
// Of the products of an even number of vectors; domain_error for no generators with a square other than 0.
[[nodiscard]] auto even_clifford_type(Signature signature) -> Result<MatrixAlgebraType>;

// --- Matrices over the quaternions ------------------------------------------------------------------

// A matrix over R, C or H, with complex numbers a + b i as quaternions.
template <QuaternionScalar S>
class QuaternionMatrix {
public:
    QuaternionMatrix() = default;  // without rows
    // domain_error for rows of different lengths.
    [[nodiscard]] static auto from_rows(std::vector<std::vector<Quaternion<S>>> rows) -> Result<QuaternionMatrix>;

    [[nodiscard]] auto rows() const -> std::size_t { return rows_.size(); }
    [[nodiscard]] auto cols() const -> std::size_t { return rows_.empty() ? 0 : rows_.front().size(); }
    // domain_error for an index out of range.
    [[nodiscard]] auto entry(std::size_t i, std::size_t j) const -> Result<Quaternion<S>>;
    [[nodiscard]] auto row_list() const -> const std::vector<std::vector<Quaternion<S>>>& { return rows_; }
    // domain_error for sizes that do not match.
    [[nodiscard]] auto add(const QuaternionMatrix& o) const -> Result<QuaternionMatrix>;
    [[nodiscard]] auto multiply(const QuaternionMatrix& o) const -> Result<QuaternionMatrix>;
    // The transpose with conjugate entries: (A B)* = B* A*.
    [[nodiscard]] auto conjugate_transpose() const -> QuaternionMatrix;
    // Whether every entry lies in the ring.
    [[nodiscard]] auto is_over(DivisionRing ring) const -> bool;
    [[nodiscard]] auto operator==(const QuaternionMatrix&) const -> bool = default;

private:
    std::vector<std::vector<Quaternion<S>>> rows_;
};

// --- Spinor modules --------------------------------------------------------------------------------

// The minimal left ideal S = Cl(p, q) f of a primitive idempotent f = (1 + T_1)/2 ... (1 + T_k)/2, where the T_i are blades
// that commute and have the square 1, none of them a product of others, as many as possible: k = q - r(q - p) with the numbers
// r of Radon and Hurwitz. S is a right vector space over the ring f Cl f, with the basis b_1 f, ..., b_m f of blades b_j.
struct SpinorModule {
    CliffordElement<BigRational> idempotent;
    std::vector<CliffordElement<BigRational>> commuting;   // T_1 .. T_k
    DivisionRing ring = DivisionRing::real;                // f Cl f
    std::vector<CliffordElement<BigRational>> ring_units;  // blades c with c f = 1, i, j, k of the ring
    std::vector<CliffordElement<BigRational>> basis;       // b_1 .. b_m
};
// domain_error for r > 0 and for more than 12 generators.
[[nodiscard]] auto spinor_module(Signature signature) -> Result<SpinorModule>;
// The 2^k primitive idempotents (1 +- T_1)/2 ... (1 +- T_k)/2: the product of two of them is 0, and their sum is 1.
[[nodiscard]] auto primitive_idempotents(Signature signature) -> Result<std::vector<CliffordElement<BigRational>>>;

// --- The isomorphism -------------------------------------------------------------------------------

// Cl(p, q) as matrices: column j of the matrix of A holds the coordinates of A b_j f. For two copies the second matrix is that
// of the grade involution of A. Every blade goes to a matrix with one entry 1, -1, +-i, +-j or +-k in each row and column.
class CliffordRepresentation {
public:
    // domain_error for r > 0 and for more than 12 generators.
    [[nodiscard]] static auto make(Signature signature) -> Result<CliffordRepresentation>;

    [[nodiscard]] auto signature() const -> Signature { return signature_; }
    [[nodiscard]] auto type() const -> const MatrixAlgebraType& { return type_; }

    // The matrices of A, one for each copy: sums go to sums and products to products. domain_error for an element of
    // another algebra.
    template <QuaternionScalar S>
    [[nodiscard]] auto to_matrices(const CliffordElement<S>& a) const -> Result<std::vector<QuaternionMatrix<S>>>;
    // The inverse map. domain_error for matrices of another number, size or ring.
    template <QuaternionScalar S>
    [[nodiscard]] auto from_matrices(const std::vector<QuaternionMatrix<S>>& matrices) const -> Result<CliffordElement<S>>;
    // The same with real matrices, of order size times 1, 2 or 4: x -> A x on the ideal as a real space.
    template <QuaternionScalar S>
    [[nodiscard]] auto to_real_matrices(const CliffordElement<S>& a) const -> Result<std::vector<std::vector<std::vector<S>>>>;

private:
    struct Place {
        std::uint32_t row = 0;
        std::uint8_t unit = 0;  // 0 .. 3 for 1, i, j, k
        bool negative = false;
    };
    CliffordRepresentation() = default;
    // e_mask b_j f = b_row f (+- unit).
    [[nodiscard]] auto image_of(std::uint32_t mask, std::size_t column) const -> Place;

    Signature signature_;
    MatrixAlgebraType type_;
    std::vector<std::uint32_t> basis_;  // the masks of b_j
    std::vector<Place> ideal_;          // e_mask f = b_row f (+- unit), for each mask
};

// --- Isomorphisms between Clifford algebras ----------------------------------------------------------

// Generators of an algebra Cl(source) inside of another one: images[k-1] is that of e_k. Products and sums of the images are
// the images of products and sums.
struct CliffordEmbedding {
    Signature source;
    Signature target;
    std::vector<CliffordElement<BigRational>> images;
};
// The even subalgebra of Cl(p, q, r) as Cl(p, q-1, r) with e_i -> e_i e_m, e_m the last generator with the square -1; for q = 0 as
// Cl(0, p-1, r) with e_m the last one with the square 1. domain_error for p = q = 0 and more than 12 generators.
[[nodiscard]] auto even_subalgebra(Signature signature) -> Result<CliffordEmbedding>;
// Cl(p, q, r) inside of Cl(p+r, q+r): a null generator is the sum of a generator with the square 1 and one with -1, divided by 2.
// So every Clifford algebra has a faithful representation by matrices. domain_error for more than 12 generators.
[[nodiscard]] auto nondegenerate_extension(Signature signature) -> Result<CliffordEmbedding>;
// Bott: Cl(p+8, q) = Cl(p, q) (x) M(16, R). The first embedding is that of Cl(p, q), the second that of Cl(8, 0); each image
// of one commutes with each of the other, and together they generate Cl(p+8, q). domain_error for p + q > 4.
[[nodiscard]] auto bott_factors(Signature signature) -> Result<std::pair<CliffordEmbedding, CliffordEmbedding>>;
// The image of an element of Cl(source); domain_error for an element of another algebra.
[[nodiscard]] auto embed_element(const CliffordEmbedding& embedding, const CliffordElement<BigRational>& a) -> Result<CliffordElement<BigRational>>;

}  // namespace nimblecas
