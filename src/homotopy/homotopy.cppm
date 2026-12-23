// NimbleCAS computable homotopy theory: simplicial sets, Steenrod squares, the long exact
// sequence of a pair, the Hurewicz degree, minimal models and homotopy groups of spheres.
// @author Olumuyiwa Oluwasanmi
//
// Homotopy groups are not computable by a general method here. Each function answers a case that
// a theorem covers and refuses the rest.

export module nimblecas.homotopy;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.homology;
import nimblecas.surfaces;

export namespace nimblecas::topology {

// --- Simplicial sets ---------------------------------------------------------

// An n-simplex: the nondegenerate simplex `base` of dimension k pulled back along the monotone
// surjection [n] -> [k] listed in `collapse` (n + 1 values). It is nondegenerate when n = k.
struct SimplexRef {
    std::vector<std::size_t> collapse;
    std::size_t base{};
    [[nodiscard]] auto operator==(const SimplexRef&) const -> bool = default;
    [[nodiscard]] auto dimension() const -> std::size_t { return collapse.size() - 1; }
    [[nodiscard]] auto degenerate() const -> bool { return collapse.back() + 1 != collapse.size(); }
    [[nodiscard]] static auto nondegenerate(std::size_t dimension, std::size_t index) -> SimplexRef;
    // s_j applied `times` times to a vertex: the degenerate simplex of dimension `times`.
    [[nodiscard]] static auto point(std::size_t dimension, std::size_t vertex) -> SimplexRef;
};

// faces[n - 1][s] lists d_0 .. d_n of the nondegenerate n-simplex s.
using FaceTable = std::vector<std::vector<std::vector<SimplexRef>>>;

class SimplicialSet {
public:
    SimplicialSet() = default;
    // domain_error for a wrong shape or when d_i d_j = d_{j-1} d_i (i < j) fails.
    [[nodiscard]] static auto make(std::size_t vertices, FaceTable faces) -> Result<SimplicialSet>;
    [[nodiscard]] static auto from_complex(const SimplicialComplex& k) -> Result<SimplicialSet>;
    // One vertex and one n-simplex with its boundary collapsed, n >= 1.
    [[nodiscard]] static auto sphere(std::size_t n) -> Result<SimplicialSet>;
    // The n-skeleton of the classifying space of Z/2: real projective n-space.
    [[nodiscard]] static auto real_projective_space(std::size_t n) -> Result<SimplicialSet>;

    [[nodiscard]] auto top() const -> int;
    [[nodiscard]] auto count(std::size_t n) const -> std::size_t;
    // d_i and s_j of any simplex. domain_error when the simplex or the index does not exist.
    [[nodiscard]] auto face(const SimplexRef& x, std::size_t i) const -> Result<SimplexRef>;
    [[nodiscard]] auto degeneracy(const SimplexRef& x, std::size_t j) const -> Result<SimplexRef>;
    // The normalized chain complex over Z.
    [[nodiscard]] auto chain_complex() const -> Result<ChainComplex>;

private:
    [[nodiscard]] auto valid(const SimplexRef& x) const -> bool;
    std::size_t vertices_{};
    FaceTable faces_;
};

// --- Cochains over Z/2 -------------------------------------------------------

// A value 0 or 1 on each nondegenerate simplex of one dimension.
using Cochain = std::vector<std::uint8_t>;

inline constexpr std::size_t kMaxCupDimension = 20;

// domain_error when the length is not count(p); the same for the functions below.
[[nodiscard]] auto coboundary(const SimplicialSet& x, const Cochain& u, std::size_t p)
    -> Result<Cochain>;
// Steenrod's u cup_i v of degree p + q - i, by the formula of Medina-Mardones (2021); cup_0 is
// the cup product. domain_error when i > min(p, q).
[[nodiscard]] auto cup_i(const SimplicialSet& x, const Cochain& u, std::size_t p, const Cochain& v,
                         std::size_t q, std::size_t i) -> Result<Cochain>;
// Sq^k u = u cup_{p-k} u of degree p + k, zero for k > p. u must be a cocycle.
[[nodiscard]] auto steenrod_square(const SimplicialSet& x, const Cochain& u, std::size_t p,
                                   std::size_t k) -> Result<Cochain>;
[[nodiscard]] auto is_coboundary(const SimplicialSet& x, const Cochain& u, std::size_t p)
    -> Result<bool>;
// Cocycles representing a basis of H^p(x; Z/2).
[[nodiscard]] auto cohomology_basis(const SimplicialSet& x, std::size_t p)
    -> Result<std::vector<Cochain>>;

// --- Maps, cones and the Hopf invariant --------------------------------------

// The mapping cone of the simplicial map sending the i-th vertex of `from` to images[i]. The
// vertices of `to` keep their labels. domain_error when the images are not a simplicial map.
[[nodiscard]] auto mapping_cone(const SimplicialComplex& from, const SimplicialComplex& to,
                                const std::vector<std::size_t>& images)
    -> Result<SimplicialComplex>;
// For a complex with H^n = H^2n = Z, such as the cone of a map S^{2n-1} -> S^n: the integer h
// with a cup a = h b for generators a, b. The sign of b is not fixed, so h is up to sign.
// domain_error when the two groups are not Z.
[[nodiscard]] auto hopf_invariant(const SimplicialComplex& cone, std::size_t n) -> Result<BigInt>;

// --- Pairs and Hurewicz ------------------------------------------------------

// A matrix over Z/p: one row for each generator of the target.
using ModMatrix = std::vector<std::vector<std::uint32_t>>;

struct PairSequence {
    std::uint32_t p{};
    // dimensions[n] of H_n(A), H_n(X), H_n(X, A).
    std::vector<std::array<std::size_t, 3>> dimensions;
    // maps[n]: i : H_n(A) -> H_n(X), j : H_n(X) -> H_n(X, A), and the connecting map
    // H_n(X, A) -> H_{n-1}(A) (with no rows for n = 0).
    std::vector<std::array<ModMatrix, 3>> maps;
};
// Over Z/p, p a prime. domain_error when A is not a subcomplex.
[[nodiscard]] auto pair_sequence(const SimplicialComplex& x, const SimplicialComplex& a,
                                 std::uint32_t p) -> Result<PairSequence>;
// Every composition is zero and image equals kernel at every term.
[[nodiscard]] auto is_exact(const PairSequence& s) -> bool;

struct HurewiczGroup {
    std::size_t degree{};  // the first n with pi_n != 0
    AbelianGroup group;    // pi_n = H_n
    [[nodiscard]] auto operator==(const HurewiczGroup&) const -> bool = default;
};
// For a complex proved simply connected: no value when all reduced homology vanishes (the space
// is then contractible). domain_error when it is not simply connected, not_implemented when the
// budget does not decide that.
[[nodiscard]] auto hurewicz(const SimplicialComplex& k, std::size_t budget = 20000)
    -> Result<std::optional<HurewiczGroup>>;

// --- Minimal models ----------------------------------------------------------

// coefficient times the product of the generators listed in `factors`, in that order.
struct GradedTerm {
    BigRational coefficient;
    std::vector<std::size_t> factors;
};
using GradedPolynomial = std::vector<GradedTerm>;

// The graded-commutative Q-algebra on generators of the given degrees modulo the relations.
struct CohomologyPresentation {
    std::vector<std::size_t> degrees;
    std::vector<GradedPolynomial> relations;
};

struct ModelGenerator {
    std::size_t degree{};
    GradedPolynomial differential;  // in earlier generators
};
struct MinimalModel {
    std::vector<ModelGenerator> generators;
    std::vector<std::size_t> ranks;  // ranks[k] = number of generators of degree k, k <= up_to
};

inline constexpr std::size_t kMaxModelDegree = 40;
inline constexpr std::size_t kMaxModelBasis = 600;
// The Sullivan minimal model of the algebra with zero differential, up to degree up_to. For a
// simply connected formal space with that rational cohomology, ranks[k] is the rank of
// pi_k tensor Q; for a space that is not formal the answer does not apply. domain_error for a
// generator of degree below 2, a relation that is not homogeneous or a bad index.
[[nodiscard]] auto sullivan_model(const CohomologyPresentation& h, std::size_t up_to)
    -> Result<MinimalModel>;

// --- Homotopy groups of spheres ----------------------------------------------

inline constexpr std::size_t kMaxStem = 7;
// pi_i(S^n) for i, n >= 1, from H. Toda, Composition Methods in Homotopy Groups of Spheres
// (1962): all i for n = 1, and i - n <= kMaxStem otherwise; not_implemented beyond.
[[nodiscard]] auto sphere_homotopy_group(std::size_t i, std::size_t n) -> Result<AbelianGroup>;

}  // namespace nimblecas::topology
