// The planar layout of networks.
// @author Olumuyiwa Oluwasanmi

module nimblecas.diagram;

import std;
import nimblecas.core;
import nimblecas.graph;
import nimblecas.graphics;
import nimblecas.planar_graphs;

namespace nimblecas::diagram {

namespace {

using graphics::Point;
using Pair = std::pair<std::size_t, std::size_t>;

constexpr std::size_t kMaxPlanar = 1000;  // nodes and bends
constexpr double kIdeal = 80.0;           // the length that edges tend to
constexpr double kClear = 6.0;            // pixels between a box and what it must not touch

auto minus(Point a, Point b) -> Point { return {a.x - b.x, a.y - b.y}; }
auto plus(Point a, Point b, double t) -> Point { return {a.x + t * b.x, a.y + t * b.y}; }
auto length(Point a) -> double { return std::sqrt(a.x * a.x + a.y * a.y); }

// The point of the segment from a to b that is nearest to p.
auto nearest(Point p, Point a, Point b) -> Point {
    const Point d = minus(b, a);
    const Point q = minus(p, a);
    const double square = d.x * d.x + d.y * d.y;
    const double t = square > 0.0 ? (q.x * d.x + q.y * d.y) / square : 0.0;
    return plus(a, d, std::clamp(t, 0.0, 1.0));
}

// How far a box reaches from its centre along a direction of length 1.
auto reach(Point size, Point along) -> double { return (std::abs(along.x) * size.x + std::abs(along.y) * size.y) / 2.0; }

// The factor by which all places are spread so that the boxes are clear of each other and of the edges.
auto spread(std::span<const Point> at, std::span<const Point> sizes, std::span<const Pair> edges) -> double {
    double factor = 0.0;
    for (std::size_t i = 0; i < at.size(); ++i) {
        for (std::size_t j = i + 1; j < at.size(); ++j) {
            const Point d = minus(at[i], at[j]);
            const double across = ((sizes[i].x + sizes[j].x) / 2.0 + kClear) / std::abs(d.x);
            const double along = ((sizes[i].y + sizes[j].y) / 2.0 + kClear) / std::abs(d.y);
            factor = std::max(factor, std::min(across, along));
        }
        for (const auto& [a, b] : edges) {
            if (i != a && i != b) {
                // The line through the nearest point, across the way there, has the whole edge on its other side.
                const Point d = minus(nearest(at[i], at[a], at[b]), at[i]);
                const double far = length(d);
                factor = std::max(factor, (reach(sizes[i], {d.x / far, d.y / far}) + kClear) / far);
            }
        }
    }
    return factor;
}

}  // namespace

auto planar_centres(const Network& n, std::span<const Point> sizes, std::vector<std::vector<Point>>& bends) -> Result<std::vector<Point>> {
    const std::size_t count = n.nodes.size();
    std::map<Pair, std::size_t> joined;
    for (const Edge& e : n.edges) {
        ++joined[std::minmax(e.from, e.to)];
    }
    // Edges that would lie on each other go through a point of their own, a loop through three; so all lines of the drawing are
    // straight edges of a graph without loops and parallel edges.
    std::vector<Point> boxes(sizes.begin(), sizes.end());
    std::vector<Pair> lines;
    std::vector<std::vector<std::size_t>> through(n.edges.size());
    for (std::size_t i = 0; i < n.edges.size(); ++i) {
        const Edge& e = n.edges[i];
        const std::size_t extra = e.from == e.to ? 3 : joined[std::minmax(e.from, e.to)] > 1 ? 1 : 0;
        std::size_t last = e.from;
        for (std::size_t k = 0; k < extra; ++k) {
            through[i].push_back(boxes.size());
            lines.emplace_back(last, boxes.size());
            last = boxes.size();
            boxes.push_back({8.0, 8.0});
        }
        lines.emplace_back(last, e.to);
    }
    if (boxes.size() > kMaxPlanar) {
        return make_error<std::vector<Point>>(MathError::not_implemented);
    }
    std::vector<nimblecas::Edge> edges;
    std::ranges::transform(lines, std::back_inserter(edges), [](const Pair& p) { return nimblecas::Edge{p.first, p.second, 1}; });
    return Graph::make(boxes.size(), std::move(edges), Directedness::undirected)
        .and_then([](const Graph& g) {
            return planar_graphs::planar_drawing(g).and_then([&](const std::vector<planar_graphs::GridPoint>& grid) {
                planar_graphs::Places places;
                std::ranges::transform(grid, std::back_inserter(places), [](const planar_graphs::GridPoint& p) { return std::pair{30.0 * static_cast<double>(p.x), -30.0 * static_cast<double>(p.y)}; });
                return planar_graphs::relaxed_drawing(g, places, {.length = kIdeal});
            });
        })
        .and_then([&](const planar_graphs::Places& places) -> Result<std::vector<Point>> {
            std::vector<Point> at;
            std::ranges::transform(places, std::back_inserter(at), [](const auto& p) { return Point{p.first, p.second}; });
            // Whole pixels, so that the last digits do not count. The room of kClear is more than the rounding takes.
            const double factor = spread(at, boxes, lines);
            if (!(factor < 1e6)) {
                return make_error<std::vector<Point>>(MathError::not_implemented);
            }
            const double wide = std::max(factor, 1e-3);
            std::ranges::for_each(at, [wide](Point& p) { p = {std::floor(p.x * wide + 0.50003), std::floor(p.y * wide + 0.50003)}; });
            for (std::size_t i = 0; i < n.edges.size(); ++i) {
                std::ranges::transform(through[i], std::back_inserter(bends[i]), [&](std::size_t k) { return at[k]; });
            }
            at.resize(count);
            return at;
        });
}

}  // namespace nimblecas::diagram
