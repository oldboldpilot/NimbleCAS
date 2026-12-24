// NimbleCAS planar graphs: faces, duals, straight-line drawings, and surfaces of higher genus.
// @author Olumuyiwa Oluwasanmi
//
// planarity() of nimblecas.graph_algorithms decides whether a graph is planar and gives a rotation:
// the edges around each vertex in clockwise order. Here a rotation becomes faces, a dual graph and
// coordinates. Any rotation is accepted where it makes sense: it is a drawing without crossings on some
// orientable surface, and rotation_genus tells on which.
//
// Undirected graphs only: a directed one is a domain_error, and so is a rotation in which the edges
// at a vertex are not exactly those of the graph, a loop twice.

export module nimblecas.planar_graphs;

import std;
import nimblecas.core;
import nimblecas.graph;

export namespace nimblecas::planar_graphs {

// One list for each vertex, as in Planarity::rotation.
using Rotation = std::vector<std::vector<EdgeId>>;

// The walk around a face: edges[i] leads from vertices[i] to vertices[i + 1], the last one back to
// vertices[0], with the face on the left if the rotation is clockwise. An edge with the face on both sides is
// in the walk twice. The face around an isolated vertex has that vertex and no edges.
struct FaceWalk {
    std::vector<Vertex> vertices;
    std::vector<EdgeId> edges;

    [[nodiscard]] auto operator==(const FaceWalk&) const -> bool = default;
};

// The faces of every component by itself, in the order of their first edges. A plane drawing of C
// components has C - 1 faces fewer, because the components share the outer one.
[[nodiscard]] auto faces(const Graph& g, const Rotation& rotation) -> Result<std::vector<FaceWalk>>;

// The number of handles of the orientable surface that the rotation draws the graph on, from
// Euler's formula, summed over the components. 0: the rotation is a plane drawing.
[[nodiscard]] auto rotation_genus(const Graph& g, const Rotation& rotation) -> Result<std::size_t>;

// Vertex i of the graph is face i; edge e joins the faces on both sides of edge e, and keeps its
// weight. `rotation` belongs to it: the dual of the dual is the first graph again up to the names of its vertices.
struct DualGraph {
    Graph graph;
    Rotation rotation;
    std::vector<FaceWalk> faces;
};
// domain_error for a graph that is not connected.
[[nodiscard]] auto dual_graph(const Graph& g, const Rotation& rotation) -> Result<DualGraph>;

struct GridPoint {
    std::int64_t x{};
    std::int64_t y{};

    [[nodiscard]] auto operator<=>(const GridPoint&) const = default;
};

// Places for the vertices such that straight edges do not cross, and touch no other vertex. The
// edges leave each vertex in the clockwise order of planarity(), if y points up. The places are
// integers 0 <= x <= 2n - 4 and 0 <= y <= n - 2 for n > 2 vertices (de Fraysseix, Pach and Pollack,
// by the method of Chrobak and Payne). Loops are not drawn and parallel edges coincide.
// domain_error if the graph is not planar.
[[nodiscard]] auto planar_drawing(const Graph& g) -> Result<std::vector<GridPoint>>;

// A drawing in which every face is strictly convex (Tutte): the outer face is a regular polygon in
// the unit circle, and each other vertex is at the mean of its neighbours. `outer` is one of the faces of
// planarity(); without it, the first of the longest is taken. It exists for every planar graph that stays
// connected without any two vertices; the drawing is checked, and one with a face that is not
// convex by a margin of 1e-9 is refused as not_implemented. domain_error if the graph is not planar and
// connected with three vertices or more, has loops or parallel edges, or for an outer face that does
// not exist. not_implemented above 4096 vertices.
[[nodiscard]] auto convex_drawing(const Graph& g, std::optional<std::size_t> outer = std::nullopt)
    -> Result<std::vector<std::pair<double, double>>>;

using Places = std::vector<std::pair<double, double>>;
struct Relaxation {
    double length{80.0};  // that the edges tend to
    int rounds{400};      // fewer for large graphs: at most 2e8 pairs of a vertex and an edge or a vertex are looked at, but 20 rounds are made
    // Adds forces of one's own to those on the vertices, from their places. A force of `length` moves a vertex by that much, or as far
    // as it may go.
    std::function<void(const Places& at, Places& force)> more{};
};
// A drawing with straight edges, evened out by forces: vertices push each other apart and away from the edges, edges pull their ends
// together. No step is long enough to make a crossing (Bertault, 1999), so a drawing without crossings stays one, with the same order
// of the edges around each vertex. Loops are left out of account. domain_error for a number of places that is not that of the vertices,
// a place that is not finite or beyond 1e9 in magnitude, and a length outside 1e-6 to 1e6.
[[nodiscard]] auto relaxed_drawing(const Graph& g, const Places& places, const Relaxation& how = {}) -> Result<Places>;

// The graph without loops and parallel edges, with edges of weight 1 added at the end until every face of
// a plane drawing is a triangle: 3n - 6 edges. domain_error if it is not planar or has fewer than three
// vertices.
[[nodiscard]] auto triangulated(const Graph& g) -> Result<Graph>;

// An order of the vertices such that no two edges cross if they are placed in it around a circle;
// nullopt if there is none, that is if the graph is not outerplanar.
[[nodiscard]] auto outerplanar_order(const Graph& g) -> Result<std::optional<std::vector<Vertex>>>;

}  // namespace nimblecas::planar_graphs
