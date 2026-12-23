// NimbleCAS exact persistent homology, diagram distances, discrete Morse theory and simplicial maps.
// @author Olumuyiwa Oluwasanmi
//
// Filtration values, distances and coordinates are BigRational, so every comparison is exact.
// Homology is over Z/p. Built on nimblecas.homology, whose limits also apply.

export module nimblecas.persistence;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.homology;

export namespace nimblecas::topology {

inline constexpr std::size_t kMaxFilteredSimplices = 20000;
inline constexpr std::size_t kMaxDiagramPoints = 200;  // of the two diagrams together

// --- Filtrations -------------------------------------------------------------

struct FilteredSimplex {
    Simplex simplex;
    BigRational value;
};

// Simplices in the order they appear: by value, then dimension, then vertex labels.
class Filtration {
public:
    Filtration() = default;
    // domain_error when a simplex is empty, has a repeated vertex, is given twice, lacks a face,
    // or appears before one of its faces.
    [[nodiscard]] static auto make(std::vector<FilteredSimplex> simplices) -> Result<Filtration>;
    [[nodiscard]] auto simplices() const -> std::span<const FilteredSimplex>;
    // The subcomplex of the simplices with value at most `value`.
    [[nodiscard]] auto complex_at(const BigRational& value) const -> Result<SimplicialComplex>;

private:
    std::vector<FilteredSimplex> simplices_;
};

using DistanceMatrix = std::vector<std::vector<BigRational>>;

// The squared Euclidean distances. domain_error when the points differ in dimension.
[[nodiscard]] auto squared_distances(const std::vector<std::vector<BigRational>>& points)
    -> Result<DistanceMatrix>;

// The cliques of at most max_dimension + 1 vertices, each with its largest distance, kept when
// that is at most `limit`. Vertex i is row i. domain_error unless the matrix is square,
// symmetric, not negative and zero on the diagonal. Squared distances give the same complexes
// with squared values.
[[nodiscard]] auto vietoris_rips(const DistanceMatrix& distances, std::size_t max_dimension,
                                 const std::optional<BigRational>& limit = std::nullopt)
    -> Result<Filtration>;

struct PlanePoint {
    BigRational x;
    BigRational y;
};
// The Cech complex of the closed disks of one radius about points of the plane. The value of a
// simplex is the SQUARE of the radius of the smallest circle enclosing its points (by Helly's
// theorem, the largest of the values of its triples). `limit` is a squared radius.
[[nodiscard]] auto cech_plane(const std::vector<PlanePoint>& points, std::size_t max_dimension,
                              const std::optional<BigRational>& limit = std::nullopt)
    -> Result<Filtration>;

// The nerve of a family of finite sets: vertex i is set i, and sets span a simplex when they have
// a common member. Members are indices into `appears`, the time each appears; a simplex gets the
// earliest time of a common member. With `appears` empty every member appears at 0.
[[nodiscard]] auto nerve(const std::vector<std::vector<std::size_t>>& sets,
                         std::size_t max_dimension, const std::vector<BigRational>& appears = {})
    -> Result<Filtration>;

// --- Persistent homology -----------------------------------------------------

struct Term {
    std::size_t simplex;  // index into the filtration
    std::uint32_t coefficient;
    [[nodiscard]] auto operator==(const Term&) const -> bool = default;
};
struct PersistencePair {
    int dimension{};
    std::size_t birth{};                // the simplex that creates the class
    std::optional<std::size_t> death;   // the simplex that makes it a boundary
    std::vector<Term> representative;   // a cycle of the class, whose last simplex is `birth`
};

// All pairs, those of equal value included, in the order of their births. domain_error when p is
// not a prime below 2^31.
[[nodiscard]] auto persistent_homology(const Filtration& filtration, std::uint32_t p = 2)
    -> Result<std::vector<PersistencePair>>;

struct DiagramPoint {
    BigRational birth;
    std::optional<BigRational> death;  // none: the class never dies
    [[nodiscard]] auto operator==(const DiagramPoint&) const -> bool = default;
};
using Diagram = std::vector<DiagramPoint>;

// The barcode of one dimension, without the intervals of length 0.
[[nodiscard]] auto diagram(const Filtration& filtration, const std::vector<PersistencePair>& pairs,
                           int dimension) -> Result<Diagram>;

// --- Distances ---------------------------------------------------------------
// Points may be matched to the diagonal; the ground distance is the maximum norm. Classes that
// never die are matched among themselves. No value (an infinite distance) when the two diagrams
// have different numbers of them. domain_error for a point that dies before it is born,
// not_implemented past kMaxDiagramPoints.

[[nodiscard]] auto bottleneck_distance(const Diagram& a, const Diagram& b)
    -> Result<std::optional<BigRational>>;
// The q-th POWER of the q-Wasserstein distance, which is rational; 1 <= q <= 8.
[[nodiscard]] auto wasserstein_power(const Diagram& a, const Diagram& b, std::uint32_t q)
    -> Result<std::optional<BigRational>>;

// --- Discrete Morse theory ---------------------------------------------------

struct MorseReduction {
    std::vector<std::pair<Simplex, Simplex>> matched;  // (face, coface), acyclic
    std::vector<std::vector<Simplex>> critical;        // for each dimension
    ChainComplex complex;  // the Morse complex on the critical simplices, over Z
};
// An acyclic matching found by coreduction. It need not have the fewest critical cells.
[[nodiscard]] auto morse_reduction(const SimplicialComplex& k) -> Result<MorseReduction>;

// --- Simplicial maps ---------------------------------------------------------

// A vertex map K -> L: images[i] is the label in L of the i-th vertex of k.vertices().
using VertexMap = std::vector<std::size_t>;

// The matrix of f in degree n, by the faces of l and of k. A simplex with a repeated image goes
// to 0. domain_error when the map is not simplicial.
[[nodiscard]] auto chain_map(const SimplicialComplex& k, const SimplicialComplex& l,
                             const VertexMap& images, int n) -> Result<IntMatrix>;
// The alternating sum of the traces of a self map (Hopf's trace formula).
[[nodiscard]] auto lefschetz_number(const SimplicialComplex& k, const VertexMap& images)
    -> Result<BigInt>;
// f_*[K] = degree [L], the fundamental classes being those of examine_pseudomanifold.
// domain_error unless both are closed orientable pseudomanifolds of one dimension >= 1.
[[nodiscard]] auto simplicial_degree(const SimplicialComplex& k, const SimplicialComplex& l,
                                     const VertexMap& images) -> Result<BigInt>;

struct SphereApproximation {
    SimplicialComplex domain;  // k subdivided `subdivisions` times
    VertexMap images;          // to sphere(n)
    std::size_t subdivisions{};
};
// A simplicial approximation of the map |k| -> S^n that is x -> g(x) / |g(x)|, g being linear on
// each simplex with g(vertex i) = points[i] in R^(n+1) (in the order of k.vertices()). S^n is
// sphere(n), its vertex w at the direction e_w for w <= n and -(e_0 + .. + e_n) for w = n + 1.
// k is subdivided barycentrically until every open star maps into the open star of a vertex,
// which is decided exactly. domain_error when g vanishes somewhere, not_converged after
// max_subdivisions, not_implemented when n > 5 or the dimension of k exceeds 5.
[[nodiscard]] auto sphere_approximation(const SimplicialComplex& k,
                                        const std::vector<std::vector<BigRational>>& points,
                                        std::size_t n, std::size_t max_subdivisions = 4)
    -> Result<SphereApproximation>;
// The degree of that map, k being a closed orientable n-pseudomanifold oriented as by
// examine_pseudomanifold, and R^(n+1) by its usual basis: the winding number when n = 1.
[[nodiscard]] auto sphere_map_degree(const SimplicialComplex& k,
                                     const std::vector<std::vector<BigRational>>& points,
                                     std::size_t n, std::size_t max_subdivisions = 4)
    -> Result<BigInt>;

}  // namespace nimblecas::topology
