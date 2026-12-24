# nimblecas.planar_graphs

Faces, duals and straight-line drawings of undirected graphs. `planarity` in `nimblecas.graph_algorithms` decides whether a graph is planar and gives a rotation: the edges around each vertex in clockwise order. Here a rotation becomes faces, a dual graph, and coordinates. Any rotation is accepted where it makes sense: it is a drawing without crossings on some orientable surface, and `rotation_genus` tells on which. `planar_drawing` gives integer coordinates for a layout. A directed graph is a `domain_error`.

### Rotations and faces

| Name | Purpose |
| :--- | :--- |
| `Rotation` | One list of edges for each vertex, in clockwise order. |
| `FaceWalk` | The walk around a face: vertices and edges forming a cycle. |
| `faces` | The faces of every component, in the order of their first edges. |
| `rotation_genus` | The number of handles of the orientable surface on which the rotation draws the graph. |

### Duals

| Name | Purpose |
| :--- | :--- |
| `DualGraph` | The dual graph with its rotation and faces. |
| `dual_graph` | The dual of a connected graph for a rotation: vertex i is face i, edge e joins the faces on both sides of edge e. |

### Drawings

| Name | Purpose |
| :--- | :--- |
| `GridPoint` | Integer coordinates on a grid. |
| `planar_drawing` | A straight-line drawing with no edge crossings on an integer grid. |
| `convex_drawing` | A drawing in which every face is strictly convex. |
| `relaxed_drawing` | A drawing evened out by forces that never make a crossing. |
| `Relaxation` | How: the `length` that edges tend to, the number of `rounds`, and `more` forces of one's own. |
| `Places` | A pair of coordinates for each vertex. |

### Triangulation and outerplanarity

| Name | Purpose |
| :--- | :--- |
| `triangulated` | The graph with every face a triangle, by adding edges of weight 1. |
| `outerplanar_order` | An order of vertices such that no edges cross when placed around a circle. |

## Signatures

The declarations from `src/planar_graphs/planar_graphs.cppm`, in the namespace `nimblecas::planar_graphs`. The types are in the tables above.

```cpp declaration
using Rotation = std::vector<std::vector<EdgeId>>;

struct FaceWalk {
    std::vector<Vertex> vertices;
    std::vector<EdgeId> edges;
    [[nodiscard]] auto operator==(const FaceWalk&) const -> bool = default;
};

[[nodiscard]] auto faces(const Graph& g, const Rotation& rotation) -> Result<std::vector<FaceWalk>>;
[[nodiscard]] auto rotation_genus(const Graph& g, const Rotation& rotation) -> Result<std::size_t>;

struct DualGraph {
    Graph graph;
    Rotation rotation;
    std::vector<FaceWalk> faces;
};
[[nodiscard]] auto dual_graph(const Graph& g, const Rotation& rotation) -> Result<DualGraph>;

struct GridPoint {
    std::int64_t x{};
    std::int64_t y{};
    [[nodiscard]] auto operator<=>(const GridPoint&) const = default;
};

[[nodiscard]] auto planar_drawing(const Graph& g) -> Result<std::vector<GridPoint>>;
[[nodiscard]] auto convex_drawing(const Graph& g, std::optional<std::size_t> outer = std::nullopt) -> Result<std::vector<std::pair<double, double>>>;
using Places = std::vector<std::pair<double, double>>;
struct Relaxation {
    double length{80.0};
    int rounds{400};
    std::function<void(const Places& at, Places& force)> more{};
};
[[nodiscard]] auto relaxed_drawing(const Graph& g, const Places& places, const Relaxation& how = {}) -> Result<Places>;
[[nodiscard]] auto triangulated(const Graph& g) -> Result<Graph>;
[[nodiscard]] auto outerplanar_order(const Graph& g) -> Result<std::optional<std::vector<Vertex>>>;
```

## Limits

- `planar_drawing` places vertices at integer coordinates 0 <= x <= 2n - 4 and 0 <= y <= n - 2 for n > 2 vertices (de Fraysseix, Pach and Pollack).
- `convex_drawing` takes 3 to 4096 vertices.
- `relaxed_drawing` keeps a drawing without crossings free of them, because no step of a vertex or an edge is longer than a third of the distance
  between them (Bertault, 1999). It makes at most `rounds` rounds, and fewer for a large graph, so that at most about 2e8 pairs are looked at.
- `triangulated` adds edges until every face is a triangle, producing 3n - 6 edges in the result.
- `planar_drawing` does not draw loops, and parallel edges coincide.
- `faces` counts the faces of every component by itself: a plane drawing of C components has C - 1 faces fewer.
- `convex_drawing` exists for every planar graph that stays connected without any two vertices; others are drawn only if every face turns out convex.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | All functions: the graph is directed. |
| `domain_error` | `relaxed_drawing`: another number of places than vertices, a place beyond 1e9, or a length outside 1e-6 to 1e6. |
| `domain_error` | `faces`, `rotation_genus`, `dual_graph`: the edges in the rotation at a vertex are not exactly those of the graph, a loop twice. |
| `domain_error` | `dual_graph`: the graph is not connected. |
| `domain_error` | `planar_drawing`: the graph is not planar. |
| `domain_error` | `convex_drawing`: the graph is not planar, not connected, has fewer than three vertices, has loops, has parallel edges, or the outer face does not exist. |
| `not_implemented` | `convex_drawing`: above 4096 vertices, or a face is not strictly convex by a margin of 1e-9. |
| `domain_error` | `triangulated`: the graph is not planar or has fewer than three vertices. |

## Example

The code below is from `faces and duals` in `tests/planar_graphs_tests.cpp`. It computes the two faces of a triangle (one on each side) and verifies their structure.

```cpp
import nimblecas.graph;
import nimblecas.graph_algorithms;

auto rotation_of(const Graph& g) -> Rotation { return planarity(g).transform([&](const auto& value) -> Rotation { return value.rotation; }).value_or(Rotation{}); }

const Graph triangle = cycle_graph(3).value();
const auto two = faces(triangle, rotation_of(triangle)).value();
t.expect(two.size() == 2 && two.front().vertices == std::vector<Vertex>{0, 1, 2} && two.front().edges == std::vector<EdgeId>{0, 1, 2}, "a triangle has two sides");
```

## See also

- [graph.md](graph.md)
- [graph_algorithms.md](graph_algorithms.md)
- [diagram.md](diagram.md)
- [Documentation hub](../Index.md)
