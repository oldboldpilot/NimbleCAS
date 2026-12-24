# nimblecas.named_graphs

Families of graphs and graphs with a name. The functions are in `nimblecas::named_graphs`.
Every graph is undirected and simple with weights 1, and its edges ascend, unless a function says
more. complete_graph, cycle_graph, path_graph, petersen_graph and grid_graph are in
nimblecas.graph; hypercube_graph, kneser_graph and circulant_graph in nimblecas.graph_algorithms;
turan_graph in nimblecas.extremal_combinatorics. `m n` in a description means that rows of n vertices
follow each other.

### Stars, wheels and complete graph variants

| Name | Purpose |
| :--- | :--- |
| `empty_graph` | n vertices, no edges. |
| `star_graph` | The centre is vertex 0. |
| `wheel_graph` | rim >= 3; the hub is the last vertex. |
| `fan_graph` | A path of n >= 1 vertices and one joined to all. |
| `gear_graph` | A wheel with a new vertex on each edge of the rim. |
| `helm_graph` | A wheel with a leaf at each vertex of the rim. |
| `sunlet_graph` | A cycle with a leaf at each vertex, n >= 3. |
| `sun_graph` | K_n with a triangle on each edge of a cycle in it, n >= 3. |
| `complete_bipartite_graph` | K_(a, b). The vertices of each part follow those of the part before. |
| `complete_multipartite_graph` | The complete graph on parts given as a list. The vertices of each part follow those of the part before. |
| `cocktail_party_graph` | K_(2n) without the edges {2i, 2i + 1}. |
| `crown_graph` | K_(n, n) without the edges {i, n + i}. |
| `windmill_graph` | n copies of K_k with vertex 0 in common, k >= 2. |
| `book_graph` | Squares with the edge {0, 1} in common. |
| `lollipop_graph` | K_m, m >= 1, with a path of n more vertices. |
| `tadpole_graph` | K_m, m >= 3, with a cycle of n more vertices. |
| `barbell_graph` | Two K_m, m >= 1, joined by a path of n more vertices. |

### Trees

| Name | Purpose |
| :--- | :--- |
| `complete_tree` | Every vertex less than `height` edges away from the root 0 has `arity` children; numbered by levels. |
| `binomial_tree` | 2^k vertices; the parent of v is v without its last 1 bit. |
| `spider_graph` | Paths of so many edges from vertex 0. |
| `caterpillar_graph` | A path with so many leaves at each of its vertices. |

### Rings and grids

| Name | Purpose |
| :--- | :--- |
| `ladder_graph` | Two paths of n vertices; rungs {i, n + i}. |
| `prism_graph` | The same with cycles, n >= 3. |
| `moebius_ladder_graph` | A cycle of 2n vertices and its n diameters, n >= 2. |
| `antiprism_graph` | Two cycles, i joined to n + i and n + i + 1; n >= 3. |
| `generalized_petersen_graph` | The cycle 0, ..., n-1, spokes {i, n + i}, and n + i joined to n + i + k. n >= 3, 0 < k < n; for 2k = n the inner vertices have degree 2. |
| `harary_graph` | The fewest edges, ceil(k n / 2), so that no k - 1 vertices separate it. 2 <= k < n. |
| `andrasfai_graph` | 3n - 1 vertices, regular of degree n, without triangles; n >= 1. |
| `lcf_graph` | The cycle 0, ..., n-1 and an edge from each i to i + shifts[i mod k], modulo n, in the notation of Lederberg, Coxeter and Frucht. domain_error for no shifts, or a shift that is 0, 1 or -1 modulo n. n >= 3. |
| `lattice_graph` | The integer points of a box with these numbers of points along the axes, the last one running fastest, joined at distance 1; `periodic` joins the ends of each line of more than two points. domain_error for no sides. |
| `triangular_grid_graph` | The points of a triangle with n edges on each side: (n + 1)(n + 2) / 2, by rows. |
| `hexagonal_grid_graph` | A parallelogram of hexagons: rows, columns >= 1; 2(rows + 1)(columns + 1) - 2 vertices. |
| `chess_graph` | Squares joined by a move on the empty board. |

### Chess pieces

| Name | Purpose |
| :--- | :--- |
| `king` | Moves one square in any direction. |
| `queen` | Moves any number of squares in any direction. |
| `rook` | Moves any number of squares horizontally or vertically. |
| `bishop` | Moves any number of squares diagonally. |
| `knight` | Moves in an L-shape: two squares in one direction and one square perpendicular. |

### Words and sets

| Name | Purpose |
| :--- | :--- |
| `hamming_graph` | Words of `length` letters below `letters`, joined if they differ in one place. letters, length >= 1. |
| `folded_cube_graph` | The cube of dimension d - 1 with opposite vertices joined, too; d >= 2. |
| `halved_cube_graph` | The vertices of the cube of dimension d with an even sum, joined at distance 2; numbered without the last bit. d >= 1. |
| `fibonacci_cube_graph` | The part of the cube without two 1 bits side by side, by value. |
| `cube_connected_cycles_graph` | The cube of dimension d with a cycle of d vertices for each vertex; (v, i) is v d + i. d >= 3. |
| `butterfly_graph` | (level, row) with rows below 2^d is level 2^d + row, joined to (level + 1, row) and to (level + 1, row with bit `level` changed); d + 1 levels, or d with the last joined to the first if `wrapped`. d >= 1, or 3 if wrapped. |
| `de_bruijn_graph` | Directed, with loops: the words of `length` letters, x to y if y is x without the first letter and with another at the end. letters, length >= 1. |
| `kautz_graph` | The same for the words over degree + 1 letters without two equal ones side by side, in lexicographic order. degree, length >= 1. |
| `subset_graph` | The k-subsets of n things in the order of their bit masks, joined if they have `common` elements in common. 1 <= k <= n and common < k; not_implemented above 4096 subsets. |
| `johnson_graph` | subset_graph(n, k, k - 1). |
| `odd_graph` | subset_graph(2n - 1, n - 1, 0), n >= 2. |
| `hanoi_graph` | The positions of disks on pegs, disk 0 the smallest: position p has disk i on peg (p / pegs^i) mod pegs. Joined by a legal move. pegs >= 3. |
| `sudoku_graph` | The n^4 cells of a sudoku with boxes of n x n, joined if they must differ. 1 <= n. |

### From other data

| Name | Purpose |
| :--- | :--- |
| `paley_graph` | The elements of the field with q elements, joined if the difference is a square other than 0. For q = 3 modulo 4 this is a tournament, directed from a to a + square. q odd and a power of a prime; not_implemented above 1024. |
| `transitive_tournament` | Directed: u to v for u < v. |
| `permutation_graph` | i < j are joined if order[i] > order[j]. domain_error unless the order is 0, ..., n-1 in some way. |
| `interval_graph` | Closed intervals joined if they meet. domain_error for one that ends before it begins. |
| `threshold_graph` | Vertices one after the other, each joined to all before it or to none. |
| `dipole_graph` | Two vertices with n edges between them, and one with n loops. |
| `bouquet_graph` | A vertex with n loops. |
| `flower_snark_graph` | 4n vertices, cubic; n odd, n >= 3. |

### Named graphs

| Enumerator | Purpose |
| :--- | :--- |
| `bull` | 5 vertices, 5 edges. |
| `butterfly` | 5 vertices, 6 edges. |
| `claw` | 4 vertices, 3 edges. |
| `dart` | 5 vertices, 6 edges. |
| `diamond` | 4 vertices, 5 edges. |
| `gem` | 5 vertices, 7 edges. |
| `house` | 5 vertices, 6 edges. |
| `net` | 6 vertices, 6 edges. |
| `paw` | 4 vertices, 4 edges. |
| `golomb` | 10 vertices, 18 edges. |
| `moser_spindle` | 7 vertices, 11 edges. |
| `wagner` | 8 vertices, 12 edges. |
| `tetrahedron` | 4 vertices, 6 edges. |
| `cube` | 8 vertices, 12 edges. |
| `octahedron` | 6 vertices, 12 edges. |
| `dodecahedron` | 20 vertices, 30 edges. |
| `icosahedron` | 12 vertices, 30 edges. |
| `cuboctahedron` | 12 vertices, 24 edges. |
| `icosidodecahedron` | 30 vertices, 60 edges. |
| `truncated_tetrahedron` | 12 vertices, 18 edges. |
| `truncated_cube` | 24 vertices, 36 edges. |
| `truncated_octahedron` | 24 vertices, 36 edges. |
| `truncated_dodecahedron` | 60 vertices, 90 edges. |
| `buckyball` | 60 vertices, 90 edges (truncated icosahedron). |
| `balaban_10_cage` | 70 vertices, 105 edges. |
| `balaban_11_cage` | 112 vertices, 168 edges. |
| `biggs_smith` | 102 vertices, 153 edges. |
| `bidiakis_cube` | 12 vertices, 18 edges. |
| `coxeter` | 28 vertices, 42 edges. |
| `desargues` | 20 vertices, 30 edges. |
| `duerer` | 12 vertices, 18 edges. |
| `dyck` | 32 vertices, 48 edges. |
| `f26a` | 26 vertices, 39 edges. |
| `foster` | 90 vertices, 135 edges. |
| `franklin` | 12 vertices, 18 edges. |
| `frucht` | 12 vertices, 18 edges. |
| `gray` | 54 vertices, 81 edges. |
| `harries` | 70 vertices, 105 edges. |
| `heawood` | 14 vertices, 21 edges. |
| `ljubljana` | 112 vertices, 168 edges. |
| `mcgee` | 24 vertices, 36 edges. |
| `moebius_kantor` | 16 vertices, 24 edges. |
| `nauru` | 24 vertices, 36 edges. |
| `pappus` | 18 vertices, 27 edges. |
| `petersen` | 10 vertices, 15 edges. |
| `tietze` | 12 vertices, 18 edges. |
| `tutte` | 46 vertices, 69 edges. |
| `tutte_12_cage` | 126 vertices, 189 edges. |
| `tutte_coxeter` | 30 vertices, 45 edges. |
| `brinkmann` | 21 vertices, 42 edges. |
| `chvatal` | 12 vertices, 24 edges. |
| `clebsch` | 16 vertices, 40 edges. |
| `folkman` | 20 vertices, 40 edges. |
| `gewirtz` | 56 vertices, 280 edges. |
| `higman_sims` | 100 vertices, 1100 edges. |
| `hoffman` | 16 vertices, 32 edges. |
| `hoffman_singleton` | 50 vertices, 175 edges. |
| `holt` | 27 vertices, 54 edges. |
| `m22` | 77 vertices, 616 edges. |
| `mclaughlin` | 275 vertices, 15400 edges. |
| `meredith` | 70 vertices, 140 edges. |
| `perkel` | 57 vertices, 171 edges. |
| `robertson` | 19 vertices, 38 edges. |
| `schlaefli` | 27 vertices, 216 edges. |
| `shrikhande` | 16 vertices, 48 edges. |
| `sylvester` | 36 vertices, 90 edges. |
| `errera` | 17 vertices, 45 edges. |
| `goldner_harary` | 11 vertices, 27 edges. |
| `groetzsch` | 11 vertices, 20 edges. |
| `herschel` | 11 vertices, 18 edges. |

## Signatures

The declarations from `src/named_graphs/named_graphs.cppm`, in the namespace `nimblecas::named_graphs`. The types are in the tables above.

```cpp declaration
[[nodiscard]] auto empty_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto star_graph(std::size_t leaves) -> Result<Graph>;
[[nodiscard]] auto wheel_graph(std::size_t rim) -> Result<Graph>;
[[nodiscard]] auto fan_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto gear_graph(std::size_t rim) -> Result<Graph>;
[[nodiscard]] auto helm_graph(std::size_t rim) -> Result<Graph>;
[[nodiscard]] auto sunlet_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto sun_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto complete_bipartite_graph(std::size_t a, std::size_t b) -> Result<Graph>;
[[nodiscard]] auto complete_multipartite_graph(std::span<const std::size_t> parts) -> Result<Graph>;
[[nodiscard]] auto cocktail_party_graph(std::size_t pairs) -> Result<Graph>;
[[nodiscard]] auto crown_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto windmill_graph(std::size_t k, std::size_t n) -> Result<Graph>;
[[nodiscard]] auto book_graph(std::size_t pages) -> Result<Graph>;
[[nodiscard]] auto lollipop_graph(std::size_t m, std::size_t n) -> Result<Graph>;
[[nodiscard]] auto tadpole_graph(std::size_t m, std::size_t n) -> Result<Graph>;
[[nodiscard]] auto barbell_graph(std::size_t m, std::size_t n) -> Result<Graph>;

[[nodiscard]] auto complete_tree(std::size_t arity, std::size_t height) -> Result<Graph>;
[[nodiscard]] auto binomial_tree(std::size_t k) -> Result<Graph>;
[[nodiscard]] auto spider_graph(std::span<const std::size_t> legs) -> Result<Graph>;
[[nodiscard]] auto caterpillar_graph(std::span<const std::size_t> leaves) -> Result<Graph>;

[[nodiscard]] auto ladder_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto prism_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto moebius_ladder_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto antiprism_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto generalized_petersen_graph(std::size_t n, std::size_t k) -> Result<Graph>;
[[nodiscard]] auto harary_graph(std::size_t k, std::size_t n) -> Result<Graph>;
[[nodiscard]] auto andrasfai_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto lcf_graph(std::size_t n, std::span<const std::int64_t> shifts) -> Result<Graph>;
[[nodiscard]] auto lattice_graph(std::span<const std::size_t> sides, bool periodic = false) -> Result<Graph>;
[[nodiscard]] auto triangular_grid_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto hexagonal_grid_graph(std::size_t rows, std::size_t columns) -> Result<Graph>;

enum class ChessPiece : std::uint8_t { king, queen, rook, bishop, knight };
[[nodiscard]] auto chess_graph(ChessPiece piece, std::size_t rows, std::size_t columns) -> Result<Graph>;

[[nodiscard]] auto hamming_graph(std::size_t length, std::size_t letters) -> Result<Graph>;
[[nodiscard]] auto folded_cube_graph(std::size_t d) -> Result<Graph>;
[[nodiscard]] auto halved_cube_graph(std::size_t d) -> Result<Graph>;
[[nodiscard]] auto fibonacci_cube_graph(std::size_t d) -> Result<Graph>;
[[nodiscard]] auto cube_connected_cycles_graph(std::size_t d) -> Result<Graph>;
[[nodiscard]] auto butterfly_graph(std::size_t d, bool wrapped = false) -> Result<Graph>;
[[nodiscard]] auto de_bruijn_graph(std::size_t letters, std::size_t length) -> Result<Graph>;
[[nodiscard]] auto kautz_graph(std::size_t degree, std::size_t length) -> Result<Graph>;
[[nodiscard]] auto subset_graph(std::size_t n, std::size_t k, std::size_t common) -> Result<Graph>;
[[nodiscard]] auto johnson_graph(std::size_t n, std::size_t k) -> Result<Graph>;
[[nodiscard]] auto odd_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto hanoi_graph(std::size_t disks, std::size_t pegs = 3) -> Result<Graph>;
[[nodiscard]] auto sudoku_graph(std::size_t n) -> Result<Graph>;

[[nodiscard]] auto paley_graph(std::uint64_t q) -> Result<Graph>;
[[nodiscard]] auto transitive_tournament(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto permutation_graph(std::span<const std::size_t> order) -> Result<Graph>;
[[nodiscard]] auto interval_graph(std::span<const std::pair<std::int64_t, std::int64_t>> intervals) -> Result<Graph>;
[[nodiscard]] auto threshold_graph(const std::vector<bool>& joined) -> Result<Graph>;
[[nodiscard]] auto dipole_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto bouquet_graph(std::size_t n) -> Result<Graph>;
[[nodiscard]] auto flower_snark_graph(std::size_t n) -> Result<Graph>;

enum class NamedGraph : std::uint8_t {
    bull, butterfly, claw, dart, diamond, gem, house, net, paw, golomb, moser_spindle, wagner,
    tetrahedron, cube, octahedron, dodecahedron, icosahedron, cuboctahedron, icosidodecahedron,
    truncated_tetrahedron, truncated_cube, truncated_octahedron, truncated_dodecahedron, buckyball,
    balaban_10_cage, balaban_11_cage, biggs_smith, bidiakis_cube, coxeter, desargues, duerer, dyck, f26a, foster, franklin, frucht,
    gray, harries, heawood, ljubljana, mcgee, moebius_kantor, nauru, pappus, petersen, tietze, tutte, tutte_12_cage, tutte_coxeter,
    brinkmann, chvatal, clebsch, folkman, gewirtz, higman_sims, hoffman, hoffman_singleton, holt, m22, mclaughlin, meredith,
    perkel, robertson, schlaefli, shrikhande, sylvester,
    errera, goldner_harary, groetzsch, herschel,
};
[[nodiscard]] auto named_graph(NamedGraph which) -> Result<Graph>;
```

## Limits

- A graph has at most 2^20 vertices and 2^20 edges, the limits of `Graph`.
- `subset_graph`, `johnson_graph` and `odd_graph` have at most 4096 subsets, `paley_graph` at most 1024 elements, `permutation_graph` at most 65536 entries; `sudoku_graph` takes n up to 8 and `fibonacci_cube_graph` d up to 28.
- The numbers of the vertices of a `named_graph` have no meaning. The tests compare each of these graphs with its published numbers of vertices and edges, girth, diameter, order of the automorphism group and, for most, chromatic number.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A parameter is outside the range that the tables give, for example fewer than 3 vertices on the rim of a wheel. |
| `domain_error` | `lcf_graph`: no shifts, or a shift that is 0, 1 or -1 modulo n. |
| `domain_error` | `lattice_graph`: no sides. |
| `domain_error` | `paley_graph`: q is even, or not a power of a prime. |
| `domain_error` | `permutation_graph`: the order is not 0, ..., n-1 in some way. |
| `domain_error` | `interval_graph`: an interval ends before it begins. |
| `domain_error` | `named_graph`: a value that is no enumerator. |
| `not_implemented` | The graph would exceed the limits above. |

## Example

The lines are from the test `families` in `tests/named_graphs_tests.cpp`. They count the pairs of squares of the standard board that are a move apart: 168 for the knight.

```cpp
import nimblecas.graph;

auto edges_in(const Result<Graph>& g) -> Result<std::size_t> { return g.transform([](const Graph& h) { return h.edge_count(); }); }

    const auto moves = [](ChessPiece p) { return edges_in(chess_graph(p, 8, 8)); };
    t.expect(moves(ChessPiece::king) == 210 && moves(ChessPiece::queen) == 728 && moves(ChessPiece::rook) == 448 && moves(ChessPiece::bishop) == 280 && moves(ChessPiece::knight) == 168, "chess");
```

## See also

- [graph.md](graph.md)
- [graph_algorithms.md](graph_algorithms.md)
- [subgraphs.md](subgraphs.md)
- [Documentation hub](../Index.md)
