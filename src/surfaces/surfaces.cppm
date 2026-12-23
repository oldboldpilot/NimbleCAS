// NimbleCAS surfaces, group presentations and the integer invariants of 3- and 4-manifolds.
// @author Olumuyiwa Oluwasanmi
//
// Whether a finitely presented group is trivial is undecidable, so the questions about groups here
// take a budget and have three answers. Nothing is concluded from running out of budget.

export module nimblecas.surfaces;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.homology;
import nimblecas.knots;

export namespace nimblecas::topology {

// --- Closed surfaces ---------------------------------------------------------

struct SurfaceType {
    bool orientable{};
    std::size_t genus{};  // handles when orientable, crosscaps when not
    std::int64_t euler_characteristic{};
    [[nodiscard]] auto operator==(const SurfaceType&) const -> bool = default;
    // "sphere", "torus", "orientable surface of genus 3", "projective plane", ...
    [[nodiscard]] auto to_string() const -> std::string;
};

// domain_error unless the complex triangulates a connected closed surface: two triangles on each
// edge, and the triangles about each vertex forming one disc.
[[nodiscard]] auto classify_surface(const SimplicialComplex& k) -> Result<SurfaceType>;

// A word spelled around the boundary of a polygon: +i an edge labelled i, -i the same edge
// traversed backwards; i >= 1.
using EdgeWord = std::vector<int>;
// domain_error unless the word is not empty and each label occurs exactly twice.
[[nodiscard]] auto classify_edge_word(const EdgeWord& word) -> Result<SurfaceType>;

// --- Presentations -----------------------------------------------------------

// Generators 1 .. generators; a relator is a word, a negative letter being an inverse.
struct Presentation {
    std::size_t generators{};
    std::vector<std::vector<int>> relators;
    [[nodiscard]] auto operator==(const Presentation&) const -> bool = default;
};

struct AbelianGroup {
    std::size_t rank{};
    std::vector<BigInt> torsion;  // invariant factors, each dividing the next
    [[nodiscard]] auto operator==(const AbelianGroup&) const -> bool = default;
    [[nodiscard]] auto is_trivial() const -> bool { return rank == 0 && torsion.empty(); }
    [[nodiscard]] auto to_string() const -> std::string;
};

// domain_error for a letter 0 or out of range, not_implemented past kMaxMatrixSize.
[[nodiscard]] auto abelianization(const Presentation& g) -> Result<AbelianGroup>;

// The group of the polygon's surface: the labels as generators, the word as a relator, and one
// relator for each edge of a spanning tree of the graph the polygon's boundary becomes.
[[nodiscard]] auto edge_word_group(const EdgeWord& word) -> Result<Presentation>;

struct EdgePathGroup {
    Presentation presentation;
    std::vector<Simplex> generator_edges;  // edge i goes with generator i + 1, lower vertex first
    std::vector<Simplex> tree;             // a spanning tree of the 1-skeleton
};
// The fundamental group of a connected complex. The tree takes the edges of `preferred` first,
// as far as they make no cycle. domain_error when the complex is empty or not connected, or a
// preferred edge is missing.
[[nodiscard]] auto edge_path_group(const SimplicialComplex& k,
                                   const std::vector<Simplex>& preferred = {})
    -> Result<EdgePathGroup>;

// The amalgam <a, b | relators of both, images_a[c] = images_b[c]> of Seifert and van Kampen,
// the generators of b following those of a. domain_error when the two image lists differ in
// length or a letter is out of range.
[[nodiscard]] auto van_kampen(const Presentation& a, const Presentation& b,
                              const std::vector<std::vector<int>>& images_a,
                              const std::vector<std::vector<int>>& images_b)
    -> Result<Presentation>;

// Tietze transformations: reduce the relators, drop repeated ones, and remove a generator that
// some relator expresses in the others, at most `budget` times and while the total length stays
// within kMaxRelatorLength.
inline constexpr std::size_t kMaxRelatorLength = 100000;
[[nodiscard]] auto tietze_simplify(const Presentation& g, std::size_t budget = 1000)
    -> Result<Presentation>;

// The order of the group by coset enumeration (Todd and Coxeter) with at most `budget` cosets:
// no value when that is not enough, which an infinite group never is.
[[nodiscard]] auto group_order(const Presentation& g, std::size_t budget = 20000)
    -> Result<std::optional<std::size_t>>;

enum class Triviality : std::uint8_t { trivial, nontrivial, undecided };
[[nodiscard]] auto triviality(const Presentation& g, std::size_t budget = 20000)
    -> Result<Triviality>;
// trivial: the connected complex is proved simply connected.
[[nodiscard]] auto simply_connected(const SimplicialComplex& k, std::size_t budget = 20000)
    -> Result<Triviality>;

// --- Three- and four-manifolds -----------------------------------------------

// The cells of the lens space of dimension 2n - 1 (odd) with fundamental group Z/p, p >= 1. Its
// homology does not depend on the rotation numbers. domain_error for an even dimension or p = 0.
[[nodiscard]] auto lens_space_complex(std::uint64_t p, std::size_t dimension)
    -> Result<ChainComplex>;

// The matrix of a framed link: linking numbers off the diagonal, framings on it.
[[nodiscard]] auto linking_matrix(const Link& link, const std::vector<std::int64_t>& framings)
    -> Result<IntMatrix>;
// H_0 .. H_3 of the closed 3-manifold obtained by integral surgery with that matrix. domain_error
// when it is not symmetric.
[[nodiscard]] auto surgery_homology(const IntMatrix& linking) -> Result<std::array<AbelianGroup, 4>>;

struct FormInvariants {
    std::size_t rank{};  // the size of the matrix
    std::size_t positive{};
    std::size_t negative{};
    std::int64_t signature{};
    bool even{};  // every x.x is even
    bool unimodular{};
    BigInt determinant;
    [[nodiscard]] auto definite() const -> bool { return positive == rank || negative == rank; }
    [[nodiscard]] auto operator==(const FormInvariants&) const -> bool = default;
};
// domain_error when the matrix is not symmetric.
[[nodiscard]] auto form_invariants(const IntMatrix& form) -> Result<FormInvariants>;
// The standard form of an indefinite unimodular form (Serre): "a<1> + b<-1>" when odd,
// "a E8 + b H" (E8 negated when the signature is negative) when even. Definite and degenerate or
// non-unimodular forms are not classified by these invariants: not_implemented, except the zero
// size, "0".
[[nodiscard]] auto classify_form(const IntMatrix& form) -> Result<std::string>;
[[nodiscard]] auto e8_form() -> IntMatrix;
[[nodiscard]] auto hyperbolic_form() -> IntMatrix;
// The block diagonal sum. domain_error when one is not square.
[[nodiscard]] auto direct_sum(const IntMatrix& a, const IntMatrix& b) -> Result<IntMatrix>;

}  // namespace nimblecas::topology
