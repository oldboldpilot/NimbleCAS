// NimbleCAS exact homology of chain, simplicial and cubical complexes.
// @author Olumuyiwa Oluwasanmi
//
// Everything is exact: integer matrices over BigInt, Smith normal form with the transforming
// matrices, homology and cohomology over Z (with torsion), over Q and over Z/p. An input that is
// not what it claims to be (a boundary whose square is not zero, a subcomplex that is not one) is
// a domain_error. A matrix larger than kMaxMatrixSize, or a complex with more than kMaxSimplices
// faces, is not_implemented: the dense elimination used here was not meant for them.

export module nimblecas.homology;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas::topology {

// The coefficient of each cell of one dimension, in the order of the complex's cells.
using Chain = std::vector<BigInt>;

inline constexpr std::size_t kMaxMatrixSize = 3000;
inline constexpr std::size_t kMaxSimplices = 200000;
inline constexpr std::size_t kMaxSimplexSize = 16;

struct IntMatrix {
    std::size_t rows{};
    std::size_t cols{};
    std::vector<Chain> data;  // `rows` rows of `cols` entries

    [[nodiscard]] static auto zero(std::size_t rows, std::size_t cols) -> IntMatrix;
    [[nodiscard]] static auto identity(std::size_t n) -> IntMatrix;
    // domain_error when a row does not have `cols` entries.
    [[nodiscard]] static auto from_rows(const std::vector<std::vector<std::int64_t>>& rows,
                                        std::size_t cols) -> Result<IntMatrix>;
    [[nodiscard]] auto column(std::size_t c) const -> Chain;
    [[nodiscard]] auto transposed() const -> IntMatrix;
    [[nodiscard]] auto is_zero() const -> bool;
    [[nodiscard]] auto operator==(const IntMatrix&) const -> bool = default;
};

// domain_error when the shapes do not fit.
[[nodiscard]] auto multiply(const IntMatrix& a, const IntMatrix& b) -> Result<IntMatrix>;
[[nodiscard]] auto multiply(const IntMatrix& a, const Chain& v) -> Result<Chain>;

// u a v = d, with u and v unimodular (their inverses are given), d zero off the diagonal, and
// the diagonal d_1 | d_2 | ... | d_rank positive followed by zeros.
struct SmithForm {
    IntMatrix u;
    IntMatrix d;
    IntMatrix v;
    IntMatrix u_inverse;
    IntMatrix v_inverse;
    std::size_t rank{};
    std::vector<BigInt> invariant_factors;  // d_1 .. d_rank
};
[[nodiscard]] auto smith_normal_form(const IntMatrix& a) -> Result<SmithForm>;

// The determinant of a square matrix, by fraction-free elimination. domain_error when not square.
// For rational entries: BigMatrix::determinant of nimblecas.bigmatrix, slower for integers.
[[nodiscard]] auto determinant(const IntMatrix& a) -> Result<BigInt>;

// The numbers of positive, negative and zero eigenvalues of a symmetric matrix (Sylvester).
struct Inertia {
    std::size_t positive{};
    std::size_t negative{};
    std::size_t zero{};
    [[nodiscard]] auto signature() const -> std::int64_t;
    [[nodiscard]] auto operator==(const Inertia&) const -> bool = default;
};
// domain_error when the matrix is not symmetric.
[[nodiscard]] auto inertia(const IntMatrix& a) -> Result<Inertia>;

// A finite chain complex of free abelian groups: cells[k] generators in degree k, and
// boundaries[k - 1] the matrix of d_k : C_k -> C_{k-1}, cells[k - 1] by cells[k].
class ChainComplex {
public:
    ChainComplex() = default;
    // domain_error when a shape is wrong or two consecutive boundaries do not compose to 0.
    [[nodiscard]] static auto make(std::vector<std::size_t> cells, std::vector<IntMatrix> boundaries)
        -> Result<ChainComplex>;
    // The highest degree, -1 for the complex with no degrees.
    [[nodiscard]] auto top() const -> int;
    // 0 outside 0..top().
    [[nodiscard]] auto cells(int k) const -> std::size_t;
    // d_k with the shape cells(k - 1) by cells(k); zero outside 1..top().
    [[nodiscard]] auto boundary(int k) const -> IntMatrix;

private:
    std::vector<std::size_t> cells_;
    std::vector<IntMatrix> boundaries_;
};

// H_k or H^k over Z: one generator for each summand, the torsion ones first.
struct HomologyGroup {
    std::vector<BigInt> orders;     // d_1 | d_2 | ... (each > 1), then 0 for each summand Z
    std::vector<Chain> generators;  // a representative (co)cycle of each summand
    IntMatrix coordinates;          // generators by cells: a cycle's coefficients
    IntMatrix closing;              // the map whose kernel the cycles are

    [[nodiscard]] auto rank() const -> std::size_t;       // number of summands Z
    [[nodiscard]] auto torsion() const -> std::vector<BigInt>;
    [[nodiscard]] auto to_string() const -> std::string;  // "0", "Z^2 + Z/2", ...
};

// The class of a cycle as one coefficient for each generator, reduced into [0, order) where the
// order is finite. domain_error when the chain is not a cycle of the right length.
[[nodiscard]] auto class_of(const HomologyGroup& group, const Chain& cycle) -> Result<Chain>;

[[nodiscard]] auto homology(const ChainComplex& c, int k) -> Result<HomologyGroup>;
[[nodiscard]] auto cohomology(const ChainComplex& c, int k) -> Result<HomologyGroup>;
// Homology of the complex augmented by the sum of the coefficients of the vertices.
// domain_error when an edge does not have coefficient sum 0, or there is no vertex.
[[nodiscard]] auto reduced_homology(const ChainComplex& c, int k) -> Result<HomologyGroup>;

// H_k or H^k over Z/p. Generator entries are in [0, p).
struct ModGroup {
    std::uint32_t p{};
    std::vector<Chain> generators;
    // An echelon basis of the cycles; tags[i] writes rows[i] in the generators, modulo the
    // boundaries.
    std::vector<std::vector<std::uint64_t>> rows;
    std::vector<std::vector<std::uint64_t>> tags;
    std::vector<std::size_t> pivots;

    [[nodiscard]] auto rank() const -> std::size_t { return generators.size(); }
};
// domain_error when p is not a prime below 2^31.
[[nodiscard]] auto homology_mod(const ChainComplex& c, int k, std::uint32_t p) -> Result<ModGroup>;
[[nodiscard]] auto cohomology_mod(const ChainComplex& c, int k, std::uint32_t p) -> Result<ModGroup>;
[[nodiscard]] auto class_of_mod(const ModGroup& group, const Chain& cycle) -> Result<Chain>;

// b_0 .. b_top over Z/p, or over Q when p is 0.
[[nodiscard]] auto betti_numbers(const ChainComplex& c, std::uint32_t p = 0)
    -> Result<std::vector<std::size_t>>;
// Sum of (-1)^k cells(k).
[[nodiscard]] auto euler_characteristic(const ChainComplex& c) -> std::int64_t;
// The product complex, degree n being the sum of C_i x D_{n-i} in increasing i.
[[nodiscard]] auto tensor_product(const ChainComplex& c, const ChainComplex& d)
    -> Result<ChainComplex>;

// Vertex labels in increasing order.
using Simplex = std::vector<std::size_t>;

// A finite simplicial complex, closed under taking faces; the faces of one dimension are sorted
// lexicographically, and that order numbers the cells of chain_complex().
class SimplicialComplex {
public:
    SimplicialComplex() = default;
    // The complex generated by the given simplices. domain_error for an empty simplex or a
    // repeated vertex; not_implemented past the size limits.
    [[nodiscard]] static auto from_facets(std::vector<Simplex> facets) -> Result<SimplicialComplex>;

    [[nodiscard]] auto dimension() const -> int;  // -1 when empty
    [[nodiscard]] auto faces(int k) const -> std::span<const Simplex>;
    [[nodiscard]] auto index_of(const Simplex& s) const -> std::optional<std::size_t>;
    [[nodiscard]] auto facets() const -> std::vector<Simplex>;  // the maximal faces
    [[nodiscard]] auto vertices() const -> std::vector<std::size_t>;
    [[nodiscard]] auto size() const -> std::size_t;  // faces of all dimensions
    // Oriented by increasing vertex labels. not_implemented when a
    // dimension has more than kMaxMatrixSize faces.
    [[nodiscard]] auto chain_complex() const -> Result<ChainComplex>;
    [[nodiscard]] auto operator==(const SimplicialComplex&) const -> bool = default;

private:
    std::vector<std::vector<Simplex>> faces_;
};

// C(K) / C(L). domain_error when a simplex of L is not in K.
[[nodiscard]] auto relative_chain_complex(const SimplicialComplex& k, const SimplicialComplex& l)
    -> Result<ChainComplex>;

// (a u b)[v0..v(p+q)] = a[v0..vp] b[vp..v(p+q)], for cochains of degrees p and q.
[[nodiscard]] auto cup_product(const SimplicialComplex& k, const Chain& a, int p, const Chain& b,
                               int q) -> Result<Chain>;

// The vertices of the second complex are renumbered above those of the first.
[[nodiscard]] auto disjoint_union(const SimplicialComplex& a, const SimplicialComplex& b)
    -> Result<SimplicialComplex>;
[[nodiscard]] auto join(const SimplicialComplex& a, const SimplicialComplex& b)
    -> Result<SimplicialComplex>;
// The join with two new points.
[[nodiscard]] auto suspension(const SimplicialComplex& a) -> Result<SimplicialComplex>;
// One vertex of each identified. domain_error when a vertex is not in its complex.
[[nodiscard]] auto wedge(const SimplicialComplex& a, std::size_t vertex_a,
                         const SimplicialComplex& b, std::size_t vertex_b)
    -> Result<SimplicialComplex>;
// The staircase triangulation of the product of the two spaces.
[[nodiscard]] auto product(const SimplicialComplex& a, const SimplicialComplex& b)
    -> Result<SimplicialComplex>;

struct Subdivision {
    SimplicialComplex complex;
    std::vector<Simplex> carrier;  // carrier[v]: the simplex whose barycentre is the new vertex v
};
// Vertices are numbered by dimension of the carrier, then in the order of faces().
[[nodiscard]] auto barycentric_subdivision(const SimplicialComplex& k) -> Result<Subdivision>;

// The boundary of the (n + 1)-simplex, n >= 0.
[[nodiscard]] auto sphere(std::size_t n) -> Result<SimplicialComplex>;
[[nodiscard]] auto circle(std::size_t vertices) -> Result<SimplicialComplex>;  // at least 3
[[nodiscard]] auto torus() -> SimplicialComplex;             // Moebius's 7 vertices
[[nodiscard]] auto klein_bottle() -> SimplicialComplex;      // a 4 x 4 grid, one side reversed
[[nodiscard]] auto projective_plane() -> SimplicialComplex;  // 6 vertices
// The 9-vertex triangulation of Kuehnel and Banchoff (1983).
[[nodiscard]] auto complex_projective_plane() -> SimplicialComplex;

struct PseudomanifoldReport {
    bool pure{};
    bool pseudomanifold{};  // pure, strongly connected, each ridge in at most two facets
    bool closed{};          // a pseudomanifold with each ridge in exactly two facets
    bool orientable{};      // a pseudomanifold whose facets can be oriented compatibly
    // +1 or -1 for each top face when orientable: for a closed one, the fundamental cycle.
    std::vector<int> orientation;
};
// Dimension 0 counts as pseudomanifold only for a single point or two points (the 0-sphere).
[[nodiscard]] auto examine_pseudomanifold(const SimplicialComplex& k) -> PseudomanifoldReport;

// The unit cube of the integer lattice with lowest corner `corner`, spanning the axes marked
// in `extends`.
struct Cube {
    std::vector<std::int64_t> corner;
    std::vector<bool> extends;
    [[nodiscard]] auto operator==(const Cube&) const -> bool = default;
    [[nodiscard]] auto operator<=>(const Cube&) const = default;
};
// The complex of the given cubes and all their faces. domain_error when the cubes do not live in
// the same space.
[[nodiscard]] auto cubical_complex(const std::vector<Cube>& cubes) -> Result<ChainComplex>;

}  // namespace nimblecas::topology
