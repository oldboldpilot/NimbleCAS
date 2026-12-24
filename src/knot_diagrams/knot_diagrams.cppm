// Drawings of knots and links from their diagrams.
// @author Olumuyiwa Oluwasanmi
//
// The crossings, the edges and the faces of the diagram become circles that touch when their parts do (a circle packing, computed by
// the angles around each circle), and the strands run through these circles. Each piece of a strand stays in its own circle and the circles
// have no common points inside, so the drawing has exactly the crossings of the diagram and can be read back.
//
// Errors: not_implemented above kMaxDrawnCrossings crossings; not_converged when the circles do not close.

export module nimblecas.knot_diagrams;

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.knots;

export namespace nimblecas::knot_diagrams {

inline constexpr std::size_t kMaxDrawnCrossings = 60;

// Lines in pixels from the top left. Seen with y upwards the picture is the diagram as it is, not its mirror image.
struct LinkDrawing {
    // Each component as a closed line in the direction of the link, the last point next to the first: those with crossings, by their
    // least edge label, then the free loops.
    std::vector<std::vector<graphics::Point>> components;
    std::vector<graphics::Point> crossings;  // in the order of Link::pd()
    // What is drawn: a piece of a component from one place where it passes below to the next, or the whole of it. The first
    // number is that of the component.
    std::vector<std::pair<std::size_t, std::vector<graphics::Point>>> arcs;
    double width{0.0};
    double height{0.0};
};
[[nodiscard]] auto place_link(const topology::Link& link) -> Result<LinkDrawing>;

struct LinkOptions {
    std::string title{};
    bool dark{false};
    bool arrows{true};     // the direction of each component
    bool crossings{false};  // the number of each crossing, from 1 in the order of the code
};
// Each component has its colour.
[[nodiscard]] auto knot_diagram(const topology::Link& link, const LinkOptions& options = {}) -> Result<graphics::Scene>;

}  // namespace nimblecas::knot_diagrams
