// NimbleCAS finitely generated abelian groups and finitely generated Q[x]-modules.
// @author Olumuyiwa Oluwasanmi
//
// A group is Z^n modulo the subgroup spanned by its relations; an element is a vector of n
// integers, one coefficient for each generator. The reduction is the Smith normal form of
// nimblecas.homology (topology::smith_normal_form). More than kMaxGenerators generators, or
// kMaxRelations relations, is not_implemented.

export module nimblecas.abelian_group;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;

export namespace nimblecas::abelian {

using Vector = std::vector<BigInt>;

inline constexpr std::size_t kMaxGenerators = 500;
inline constexpr std::size_t kMaxRelations = 1000;

class AbelianGroup {
public:
    AbelianGroup() = default;  // the trivial group on no generators

    // domain_error when a relation does not have `generators` entries.
    [[nodiscard]] static auto from_relations(std::size_t generators, std::vector<Vector> relations)
        -> Result<AbelianGroup>;
    // Z/d_1 + ... + Z/d_k + Z^rank on k + rank generators; every d_i >= 1 (domain_error).
    [[nodiscard]] static auto from_orders(const std::vector<BigInt>& orders, std::size_t rank = 0)
        -> Result<AbelianGroup>;

    [[nodiscard]] auto generators() const -> std::size_t { return generators_; }
    [[nodiscard]] auto relations() const -> const std::vector<Vector>& { return relations_; }

    // d_1 | d_2 | ..., each above 1.
    [[nodiscard]] auto invariant_factors() const -> const std::vector<BigInt>& { return torsion_; }
    [[nodiscard]] auto rank() const -> std::size_t { return rank_; }  // the number of summands Z
    [[nodiscard]] auto is_finite() const -> bool { return rank_ == 0; }
    [[nodiscard]] auto is_trivial() const -> bool { return rank_ == 0 && torsion_.empty(); }
    [[nodiscard]] auto order() const -> Result<BigInt>;     // domain_error when infinite
    [[nodiscard]] auto exponent() const -> Result<BigInt>;  // domain_error when infinite
    // The prime powers of the torsion part, ascending; not_converged when an invariant factor does
    // not factor into proved primes.
    [[nodiscard]] auto elementary_divisors() const -> Result<std::vector<BigInt>>;
    [[nodiscard]] auto is_isomorphic_to(const AbelianGroup& other) const -> bool;
    [[nodiscard]] auto to_string() const -> std::string;  // "0", "Z/2 + Z/12 + Z^2", ...

    // The coordinates of x in the decomposition: one residue in [0, d_i) for each invariant
    // factor, then rank() integers. Equal elements have equal coordinates. domain_error for a
    // wrong length, here and below.
    [[nodiscard]] auto coordinates(const Vector& x) const -> Result<Vector>;
    // An element with the given coordinates.
    [[nodiscard]] auto element(const Vector& coordinates) const -> Result<Vector>;
    [[nodiscard]] auto is_zero(const Vector& x) const -> Result<bool>;
    [[nodiscard]] auto equal(const Vector& x, const Vector& y) const -> Result<bool>;
    // nullopt: infinite order.
    [[nodiscard]] auto element_order(const Vector& x) const -> Result<std::optional<BigInt>>;

    // The group modulo the subgroup the elements generate, on the same generators.
    [[nodiscard]] auto quotient(const std::vector<Vector>& elements) const -> Result<AbelianGroup>;
    // The subgroup the elements generate, as a group on one generator for each of them.
    [[nodiscard]] auto subgroup(const std::vector<Vector>& elements) const -> Result<AbelianGroup>;

private:
    std::size_t generators_{};
    std::vector<Vector> relations_;
    std::vector<BigInt> torsion_;
    std::size_t rank_{};
    // Row vectors: the Smith coordinates of x are x v, and x = y v^-1. The first `units_` of them
    // belong to factors 1 and are dropped.
    std::vector<Vector> v_;
    std::vector<Vector> v_inverse_;
    std::size_t units_{};
};

[[nodiscard]] auto direct_sum(const AbelianGroup& g, const AbelianGroup& h) -> Result<AbelianGroup>;

class Homomorphism {
public:
    // images[i] is the image in target of the i-th generator of source. domain_error when the
    // shapes are wrong or a relation of the source does not map to 0.
    [[nodiscard]] static auto make(AbelianGroup source, AbelianGroup target,
                                   std::vector<Vector> images) -> Result<Homomorphism>;

    [[nodiscard]] auto source() const -> const AbelianGroup& { return source_; }
    [[nodiscard]] auto target() const -> const AbelianGroup& { return target_; }
    [[nodiscard]] auto apply(const Vector& x) const -> Result<Vector>;
    // An x with apply(x) equal to y in the target; nullopt when y is not in the image.
    [[nodiscard]] auto preimage(const Vector& y) const -> Result<std::optional<Vector>>;
    // Elements of the source that generate the kernel.
    [[nodiscard]] auto kernel_generators() const -> Result<std::vector<Vector>>;
    [[nodiscard]] auto kernel() const -> Result<AbelianGroup>;    // on kernel_generators()
    [[nodiscard]] auto image() const -> Result<AbelianGroup>;     // on the images
    [[nodiscard]] auto cokernel() const -> Result<AbelianGroup>;  // on the target's generators
    [[nodiscard]] auto is_injective() const -> Result<bool>;
    [[nodiscard]] auto is_surjective() const -> Result<bool>;
    [[nodiscard]] auto is_isomorphism() const -> Result<bool>;

private:
    Homomorphism(AbelianGroup source, AbelianGroup target, std::vector<Vector> images)
        : source_(std::move(source)), target_(std::move(target)), images_(std::move(images)) {}
    AbelianGroup source_;
    AbelianGroup target_;
    std::vector<Vector> images_;
};

// ---- Modules over Q[x] ------------------------------------------------------------------------

inline constexpr std::size_t kMaxModuleSize = 24;  // generators, and relations
inline constexpr std::size_t kMaxModuleDegree = 32;  // of an entry of a relation

struct ElementaryDivisor {
    BigRationalPoly prime;  // monic irreducible
    std::size_t exponent{};
    [[nodiscard]] auto is_equal(const ElementaryDivisor& o) const -> bool {
        return exponent == o.exponent && prime.is_equal(o.prime);
    }
};

// Q[x]^n modulo the submodule spanned by the relations.
class PolynomialModule {
public:
    PolynomialModule() = default;

    // domain_error for a relation of the wrong length; not_implemented above the limits.
    [[nodiscard]] static auto from_relations(
        std::size_t generators, const std::vector<std::vector<BigRationalPoly>>& relations)
        -> Result<PolynomialModule>;
    // Q^n with x acting as the square matrix a: the presentation x I - a.
    [[nodiscard]] static auto from_matrix(const BigMatrix& a) -> Result<PolynomialModule>;

    // f_1 | f_2 | ..., monic and not constant.
    [[nodiscard]] auto invariant_factors() const -> const std::vector<BigRationalPoly>& {
        return factors_;
    }
    [[nodiscard]] auto rank() const -> std::size_t { return rank_; }  // summands Q[x]
    // The dimension over Q; domain_error when rank() > 0.
    [[nodiscard]] auto dimension() const -> Result<std::size_t>;
    // The monic generator of the annihilator: 0 when rank() > 0, 1 for the zero module.
    [[nodiscard]] auto annihilator() const -> BigRationalPoly;
    [[nodiscard]] auto elementary_divisors() const -> Result<std::vector<ElementaryDivisor>>;
    [[nodiscard]] auto is_isomorphic_to(const PolynomialModule& other) const -> bool;

private:
    std::vector<BigRationalPoly> factors_;
    std::size_t rank_{};
};

// The block diagonal matrix of the companion matrices (ones below the diagonal) of the invariant
// factors of a square matrix. For the transformation too: invariant_rational_form of
// nimblecas.normal_forms, which takes ten times as long.
[[nodiscard]] auto rational_canonical(const BigMatrix& a) -> Result<BigMatrix>;
[[nodiscard]] auto are_similar(const BigMatrix& a, const BigMatrix& b) -> Result<bool>;

}  // namespace nimblecas::abelian
