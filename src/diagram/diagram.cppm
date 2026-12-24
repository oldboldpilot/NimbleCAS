// @author Olumuyiwa Oluwasanmi
//
// Diagrams as graphics::Scene values: graphs under six layouts, expression trees, state
// machines, commutative, block, Feynman and circuit diagrams, Venn, Gantt, tree map and Sankey
// charts, and graphs written as Graphviz DOT or Mermaid text.
//
// GUARANTEED: in every layout of a network no two node boxes overlap; every route of an edge
// starts on the outline of its first node and ends on the outline of its second; the wires of a
// block diagram never pass through a block; in the planar layout no two edges cross and none touches a node that is not
// its end; the same input gives the same scene.
// HEURISTIC: the number of crossings; edges may pass behind nodes that are not their ends (force,
// circular and grid layouts, and curved edges); edge labels may touch each other.

export module nimblecas.diagram;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.graph;
import nimblecas.graphics;

export namespace nimblecas::diagram {

inline constexpr std::size_t kMaxNodes = 2000;
inline constexpr std::size_t kMaxEdges = 4000;

enum class Shape : std::uint8_t { box, rounded, ellipse, circle, double_circle, diamond, plain };
enum class Dash : std::uint8_t { solid, dashed, dotted };
struct Node {
    std::string label;
    Shape shape{Shape::rounded};
    [[nodiscard]] auto operator==(const Node&) const -> bool = default;
};
struct Edge {
    std::size_t from{};
    std::size_t to{};
    std::string label{};
    Dash dash{Dash::solid};
    bool arrow{true};  // of a directed network; false for a line that has no direction
    [[nodiscard]] auto operator==(const Edge&) const -> bool = default;
};
struct Network {
    std::vector<Node> nodes;
    std::vector<Edge> edges;
    bool directed{true};
    [[nodiscard]] auto operator==(const Network&) const -> bool = default;
};

enum class Layout : std::uint8_t { layered, force, tree, circular, grid, planar };
// Where everything goes, in pixels from the top left.
struct Placement {
    std::vector<graphics::Point> centres;
    std::vector<graphics::Point> sizes;                // width and height of each node
    std::vector<std::vector<graphics::Point>> routes;  // a polyline for each edge
    double width{0};
    double height{0};
};
struct Options {
    std::string title{};
    bool dark{false};
};

// layered: Sugiyama's steps (cycles reversed, longest-path layers, dummy vertices, barycentre
// ordering). force: Fruchterman-Reingold from a fixed start, then spread until nothing overlaps.
// tree: the Reingold-Tilford tidy tree; domain_error unless the edges form a forest. circular and
// grid: in node order. planar: from the drawing of de Fraysseix, Pach and Pollack, by forces whose steps are too short to make a
// crossing (Bertault); parallel edges and loops have bends; domain_error for a graph that is not planar. domain_error for an edge to a
// missing node; not_implemented over the limits, which are 400 nodes for force, and 1000 nodes and bends for planar.
[[nodiscard]] auto place(const Network& network, Layout layout) -> Result<Placement>;
// The drawing. A drawing larger than 4096 pixels is scaled down to fit.
[[nodiscard]] auto draw(const Network& network, Layout layout = Layout::layered, const Options& options = {})
    -> Result<graphics::Scene>;

// The vertices 0 .. n-1 as circles; weights as labels where some weight is not 1.
[[nodiscard]] auto network_of(const Graph& g) -> Result<Network>;
// The tree of an expression, children in order. not_implemented over kMaxNodes nodes.
[[nodiscard]] auto expression_tree(const Expr& e) -> Result<Network>;

[[nodiscard]] auto to_dot(const Network& network) -> Result<std::string>;
[[nodiscard]] auto to_mermaid(const Network& network) -> Result<std::string>;

struct Transition {
    std::size_t from{};
    std::size_t to{};
    std::string label{};
};
// States as circles, accepting ones doubled, an arrow into the start state.
[[nodiscard]] auto state_machine(std::span<const std::string> states, std::span<const Transition> transitions,
                                 std::size_t start, std::span<const std::size_t> accepting,
                                 const Options& options = {}) -> Result<graphics::Scene>;

struct Object {
    std::string label;
    std::size_t row{};
    std::size_t column{};
};
// Objects on a lattice (at most 12 by 12, one to a place), arrows between distinct objects.
[[nodiscard]] auto commutative_diagram(std::span<const Object> objects, std::span<const Edge> arrows,
                                       const Options& options = {}) -> Result<graphics::Scene>;

struct Block {
    std::string label;
    std::size_t inputs{1};
    std::size_t outputs{1};
};
struct Wire {
    std::size_t from{};
    std::size_t output{};
    std::size_t to{};
    std::size_t input{};
};
// Blocks in columns along the signal; feedback and long wires run below the blocks. At most 100
// blocks, 16 ports a side and 300 wires.
[[nodiscard]] auto block_diagram(std::span<const Block> blocks, std::span<const Wire> wires,
                                 const Options& options = {}) -> Result<graphics::Scene>;

enum class Propagator : std::uint8_t { fermion, antifermion, photon, gluon, scalar, ghost };
struct Line {
    std::size_t from{};
    std::size_t to{};
    Propagator kind{Propagator::fermion};
    std::string label{};
    double bend{0};  // sideways bow as a part of the length, in [-2, 2]
};
// Vertices at given positions (x right, y up, in any unit) joined by particle lines.
[[nodiscard]] auto feynman_diagram(std::span<const graphics::Point> vertices, std::span<const Line> lines,
                                   const Options& options = {}) -> Result<graphics::Scene>;

enum class Component : std::uint8_t {
    wire, resistor, capacitor, inductor, voltage_source, current_source, diode, toggle, ground
};
struct Part {
    Component kind{Component::wire};
    graphics::Point a{};  // grid units, y up
    graphics::Point b{};  // ignored by ground
    std::string label{};
};
// Parts between grid points, a dot where three or more ends meet. domain_error for a part of
// length 0 other than ground.
[[nodiscard]] auto circuit_diagram(std::span<const Part> parts, const Options& options = {})
    -> Result<graphics::Scene>;

// Two or three sets. regions holds the text of each part, indexed by membership bits minus one
// (A = 1, B = 2, C = 4): 3 texts for two sets, 7 for three. Areas are not to scale.
[[nodiscard]] auto venn(std::span<const std::string> names, std::span<const std::string> regions,
                        const Options& options = {}) -> Result<graphics::Scene>;

struct Task {
    std::string name;
    double start{};
    double duration{};
};
[[nodiscard]] auto gantt(std::span<const Task> tasks, const Options& options = {}) -> Result<graphics::Scene>;

// The squarified tree map: areas in proportion to the values, which must not be negative.
[[nodiscard]] auto treemap(std::span<const double> values, std::span<const std::string> names,
                           const Options& options = {}) -> Result<graphics::Scene>;

struct Flow {
    std::size_t from{};
    std::size_t to{};
    double value{};
};
// Flows with widths in proportion to their values. domain_error when they form a cycle.
[[nodiscard]] auto sankey(std::span<const std::string> names, std::span<const Flow> flows,
                          const Options& options = {}) -> Result<graphics::Scene>;

}  // namespace nimblecas::diagram

// --- Shared by the implementation units ----------------------------------------
namespace nimblecas::diagram {

struct Theme {
    graphics::Color background;
    graphics::Color ink;
    graphics::Color fill;
    graphics::Color edge;
};
[[nodiscard]] auto theme(bool dark) -> Theme;
// A label cut to the page and moved so that all of it lies on the page.
auto put_label(graphics::Scene& scene, graphics::Text text) -> void;
[[nodiscard]] auto series(std::size_t index) -> graphics::Color;
// A page of the given drawing size with its title above; the returned offset is where the
// drawing begins. Sizes over the page limit are scaled by `scale`.
struct Page {
    graphics::Scene scene;
    double scale{1};
    double top{0};
    double left{0};
    [[nodiscard]] auto at(graphics::Point p) const -> graphics::Point {
        return {left + p.x * scale, top + p.y * scale};
    }
};
[[nodiscard]] auto page(double width, double height, const Options& options) -> Page;
// Centres for the nodes such that no two edges cross and no box meets another or an edge that does not end there. `bends` gets the
// bends of parallel edges and loops.
[[nodiscard]] auto planar_centres(const Network& network, std::span<const graphics::Point> sizes, std::vector<std::vector<graphics::Point>>& bends)
    -> Result<std::vector<graphics::Point>>;
// Layers along the arrows, cycles broken: 0 for sources.
[[nodiscard]] auto layers_of(std::size_t nodes, std::span<const std::pair<std::size_t, std::size_t>> arrows)
    -> std::vector<std::size_t>;

}  // namespace nimblecas::diagram
