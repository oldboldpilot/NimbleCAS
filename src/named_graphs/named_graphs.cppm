// NimbleCAS families of graphs and graphs with a name.
// @author Olumuyiwa Oluwasanmi
//
// Every graph is undirected and simple with weights 1, and its edges ascend, unless a function says more.
// complete_graph, cycle_graph, path_graph, petersen_graph and grid_graph are in nimblecas.graph;
// hypercube_graph, kneser_graph and circulant_graph in nimblecas.graph_algorithms; turan_graph in
// nimblecas.extremal_combinatorics. Below, m n means that rows of n vertices follow each other.
//
// Errors: domain_error for parameters outside the range that is given; not_implemented if the graph
// would exceed the limits of Graph, or where a smaller limit is given.

export module nimblecas.named_graphs;

import std;
import nimblecas.core;
import nimblecas.graph;

export namespace nimblecas::named_graphs {

// ---- Stars, wheels and what is made of complete graphs -----------------------------------------

[[nodiscard]] auto empty_graph(std::size_t n) -> Result<Graph>;                 // n vertices, no edges
[[nodiscard]] auto star_graph(std::size_t leaves) -> Result<Graph>;             // the centre is vertex 0
[[nodiscard]] auto wheel_graph(std::size_t rim) -> Result<Graph>;               // rim >= 3; the hub is the last vertex
[[nodiscard]] auto fan_graph(std::size_t n) -> Result<Graph>;                   // a path of n >= 1 vertices and one joined to all
[[nodiscard]] auto gear_graph(std::size_t rim) -> Result<Graph>;                // a wheel with a new vertex on each edge of the rim
[[nodiscard]] auto helm_graph(std::size_t rim) -> Result<Graph>;                // a wheel with a leaf at each vertex of the rim
[[nodiscard]] auto sunlet_graph(std::size_t n) -> Result<Graph>;                // a cycle with a leaf at each vertex, n >= 3
[[nodiscard]] auto sun_graph(std::size_t n) -> Result<Graph>;                   // K_n with a triangle on each edge of a cycle in it, n >= 3
[[nodiscard]] auto complete_bipartite_graph(std::size_t a, std::size_t b) -> Result<Graph>;
// The vertices of each part follow those of the part before.
[[nodiscard]] auto complete_multipartite_graph(std::span<const std::size_t> parts) -> Result<Graph>;
[[nodiscard]] auto cocktail_party_graph(std::size_t pairs) -> Result<Graph>;    // K_2n without the edges {2i, 2i + 1}
[[nodiscard]] auto crown_graph(std::size_t n) -> Result<Graph>;                 // K_(n,n) without the edges {i, n + i}
[[nodiscard]] auto windmill_graph(std::size_t k, std::size_t n) -> Result<Graph>;  // n copies of K_k with vertex 0 in common, k >= 2
[[nodiscard]] auto book_graph(std::size_t pages) -> Result<Graph>;              // squares with the edge {0, 1} in common
[[nodiscard]] auto lollipop_graph(std::size_t m, std::size_t n) -> Result<Graph>;  // K_m, m >= 1, with a path of n more vertices
[[nodiscard]] auto tadpole_graph(std::size_t m, std::size_t n) -> Result<Graph>;   // the same with a cycle, m >= 3
[[nodiscard]] auto barbell_graph(std::size_t m, std::size_t n) -> Result<Graph>;   // two K_m, m >= 1, joined by a path of n more vertices

// ---- Trees -------------------------------------------------------------------------------------

// Every vertex less than `height` edges away from the root 0 has `arity` children; numbered by levels.
[[nodiscard]] auto complete_tree(std::size_t arity, std::size_t height) -> Result<Graph>;
[[nodiscard]] auto binomial_tree(std::size_t k) -> Result<Graph>;  // 2^k vertices; the parent of v is v without its last 1 bit
[[nodiscard]] auto spider_graph(std::span<const std::size_t> legs) -> Result<Graph>;  // paths of so many edges from vertex 0
// A path with so many leaves at each of its vertices.
[[nodiscard]] auto caterpillar_graph(std::span<const std::size_t> leaves) -> Result<Graph>;

// ---- Rings and grids ---------------------------------------------------------------------------

[[nodiscard]] auto ladder_graph(std::size_t n) -> Result<Graph>;         // two paths of n vertices; rungs {i, n + i}
[[nodiscard]] auto prism_graph(std::size_t n) -> Result<Graph>;          // the same with cycles, n >= 3
[[nodiscard]] auto moebius_ladder_graph(std::size_t n) -> Result<Graph>;  // a cycle of 2n vertices and its n diameters, n >= 2
[[nodiscard]] auto antiprism_graph(std::size_t n) -> Result<Graph>;      // two cycles, i joined to n + i and n + i + 1; n >= 3
// The cycle 0, ..., n-1, spokes {i, n + i}, and n + i joined to n + i + k. n >= 3 and 0 < k < n; for
// 2k = n the inner vertices have degree 2.
[[nodiscard]] auto generalized_petersen_graph(std::size_t n, std::size_t k) -> Result<Graph>;
// The fewest edges, ceil(k n / 2), so that no k - 1 vertices separate it. 2 <= k < n.
[[nodiscard]] auto harary_graph(std::size_t k, std::size_t n) -> Result<Graph>;
[[nodiscard]] auto andrasfai_graph(std::size_t n) -> Result<Graph>;      // 3n - 1 vertices, regular of degree n, without triangles; n >= 1
// The cycle 0, ..., n-1 and an edge from each i to i + shifts[i mod k], modulo n, in the notation of
// Lederberg, Coxeter and Frucht. domain_error for no shifts, or a shift that is 0, 1 or -1 modulo n. n >= 3.
[[nodiscard]] auto lcf_graph(std::size_t n, std::span<const std::int64_t> shifts) -> Result<Graph>;
// The integer points of a box with these numbers of points along the axes, the last one running fastest, joined
// at distance 1; `periodic` joins the ends of each line of more than two points. domain_error for no sides.
[[nodiscard]] auto lattice_graph(std::span<const std::size_t> sides, bool periodic = false) -> Result<Graph>;
// The points of a triangle with n edges on each side: (n + 1)(n + 2) / 2, by rows.
[[nodiscard]] auto triangular_grid_graph(std::size_t n) -> Result<Graph>;
// A parallelogram of hexagons: rows, columns >= 1; 2 (rows + 1)(columns + 1) - 2 vertices.
[[nodiscard]] auto hexagonal_grid_graph(std::size_t rows, std::size_t columns) -> Result<Graph>;
enum class ChessPiece : std::uint8_t { king, queen, rook, bishop, knight };
// Squares joined by a move on the empty board.
[[nodiscard]] auto chess_graph(ChessPiece piece, std::size_t rows, std::size_t columns) -> Result<Graph>;

// ---- Words and sets ----------------------------------------------------------------------------

// Words of `length` letters below `letters`, joined if they differ in one place. letters, length >= 1.
[[nodiscard]] auto hamming_graph(std::size_t length, std::size_t letters) -> Result<Graph>;
// The cube of dimension d - 1 with opposite vertices joined, too; d >= 2.
[[nodiscard]] auto folded_cube_graph(std::size_t d) -> Result<Graph>;
// The vertices of the cube of dimension d with an even sum, joined at distance 2; numbered without the last bit. d >= 1.
[[nodiscard]] auto halved_cube_graph(std::size_t d) -> Result<Graph>;
// The part of the cube without two 1 bits side by side, by value. not_implemented for d above 28.
[[nodiscard]] auto fibonacci_cube_graph(std::size_t d) -> Result<Graph>;
// The cube of dimension d with a cycle of d vertices for each vertex; (v, i) is v d + i. d >= 3.
[[nodiscard]] auto cube_connected_cycles_graph(std::size_t d) -> Result<Graph>;
// (level, row) with rows below 2^d is level 2^d + row, joined to (level + 1, row) and to (level + 1, row with bit
// `level` changed); d + 1 levels, or d with the last joined to the first if `wrapped`. d >= 1, or 3 if wrapped.
[[nodiscard]] auto butterfly_graph(std::size_t d, bool wrapped = false) -> Result<Graph>;
// Directed, with loops: the words of `length` letters, x to y if y is x without the first letter and
// with another at the end. letters, length >= 1.
[[nodiscard]] auto de_bruijn_graph(std::size_t letters, std::size_t length) -> Result<Graph>;
// The same for the words over degree + 1 letters without two equal ones side by side, in lexicographic
// order. degree, length >= 1.
[[nodiscard]] auto kautz_graph(std::size_t degree, std::size_t length) -> Result<Graph>;
// The k-subsets of n things in the order of their bit masks, joined if they have `common` elements in common.
// 1 <= k <= n and common < k; not_implemented above 4096 subsets.
[[nodiscard]] auto subset_graph(std::size_t n, std::size_t k, std::size_t common) -> Result<Graph>;
[[nodiscard]] auto johnson_graph(std::size_t n, std::size_t k) -> Result<Graph>;  // subset_graph(n, k, k - 1)
[[nodiscard]] auto odd_graph(std::size_t n) -> Result<Graph>;                     // subset_graph(2n - 1, n - 1, 0), n >= 2
// The positions of disks on pegs, disk 0 the smallest: position p has disk i on peg (p / pegs^i) mod pegs. Joined by a
// legal move. pegs >= 3.
[[nodiscard]] auto hanoi_graph(std::size_t disks, std::size_t pegs = 3) -> Result<Graph>;
// The n^4 cells of a sudoku with boxes of n x n, joined if they must differ. n >= 1; not_implemented above 8.
[[nodiscard]] auto sudoku_graph(std::size_t n) -> Result<Graph>;

// ---- From other data ---------------------------------------------------------------------------

// The elements of the field with q elements, joined if the difference is a square other than 0. For q = 3 modulo 4 this is a
// tournament, directed from a to a + square. q odd and a power of a prime; not_implemented above 1024.
[[nodiscard]] auto paley_graph(std::uint64_t q) -> Result<Graph>;
[[nodiscard]] auto transitive_tournament(std::size_t n) -> Result<Graph>;  // directed: u to v for u < v
// i < j are joined if order[i] > order[j]. domain_error unless the order is 0, ..., n-1 in some way; not_implemented
// above 65536 entries.
[[nodiscard]] auto permutation_graph(std::span<const std::size_t> order) -> Result<Graph>;
// Closed intervals joined if they meet. domain_error for one that ends before it begins.
[[nodiscard]] auto interval_graph(std::span<const std::pair<std::int64_t, std::int64_t>> intervals) -> Result<Graph>;
// Vertices one after the other, each joined to all before it or to none.
[[nodiscard]] auto threshold_graph(const std::vector<bool>& joined) -> Result<Graph>;
// Two vertices with n edges between them, and one with n loops.
[[nodiscard]] auto dipole_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto bouquet_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto flower_snark_graph(std::size_t n) -> Result<Graph>;  // 4n vertices, cubic; n odd, n >= 3

// ---- One graph each ----------------------------------------------------------------------------

enum class NamedGraph : std::uint8_t {
    // Small ones.
    bull, butterfly, claw, dart, diamond, gem, house, net, paw, golomb, moser_spindle, wagner,
    // The solids, and some derived from them.
    tetrahedron, cube, octahedron, dodecahedron, icosahedron, cuboctahedron, icosidodecahedron,
    truncated_tetrahedron, truncated_cube, truncated_octahedron, truncated_dodecahedron, buckyball,
    // Cubic graphs.
    balaban_10_cage, balaban_11_cage, biggs_smith, bidiakis_cube, coxeter, desargues, duerer, dyck, f26a, foster, franklin, frucht,
    gray, harries, heawood, ljubljana, mcgee, moebius_kantor, nauru, pappus, petersen, tietze, tutte, tutte_12_cage, tutte_coxeter,
    // Others that are regular.
    brinkmann, chvatal, clebsch, folkman, gewirtz, higman_sims, hoffman, hoffman_singleton, holt, m22, mclaughlin, meredith,
    perkel, robertson, schlaefli, shrikhande, sylvester,
    // Others.
    errera, goldner_harary, groetzsch, herschel,
};
// The graph; the numbers of the vertices have no meaning.
[[nodiscard]] auto named_graph(NamedGraph which) -> Result<Graph>;

}  // namespace nimblecas::named_graphs
