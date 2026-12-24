// Implementation of nimblecas.knot_diagrams.
// @author Olumuyiwa Oluwasanmi

module nimblecas.knot_diagrams;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.graph;
import nimblecas.graphics;
import nimblecas.knots;
import nimblecas.planar_graphs;

namespace nimblecas::knot_diagrams {

namespace {

using graphics::Point;
using topology::Link;
using topology::PdCrossing;

constexpr double kPi = std::numbers::pi;
constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();
constexpr std::size_t kSteps = 12;  // of a curve through a circle

auto plus(Point a, Point b, double t = 1.0) -> Point { return {a.x + t * b.x, a.y + t * b.y}; }
auto minus(Point a, Point b) -> Point { return {a.x - b.x, a.y - b.y}; }
auto length(Point a) -> double { return std::sqrt(a.x * a.x + a.y * a.y); }
// A place in a closed list, counted on past its end.
template <class T>
auto around(const std::vector<T>& list, std::size_t i) -> const T& {
    return list.at(i % list.size());
}

// --- The diagram --------------------------------------------------------------------------------------------------------

// An end of an edge at a crossing: 4 crossing + place, the places counterclockwise from the incoming lower one.
using End = std::size_t;

struct Diagram {
    std::vector<End> mate;               // the other end of the edge
    std::vector<int> sign;               // of each crossing
    std::vector<std::size_t> label;      // of each end
    [[nodiscard]] auto crossings() const -> std::size_t { return sign.size(); }
    // Whether the strand comes in here. The lower one runs from 0 to 2, the upper one from 3 to 1 at a positive crossing.
    [[nodiscard]] auto comes_in(End e) const -> bool {
        const std::size_t place = e % 4;
        return place == 0 || (place != 2 && (place == 3) == (sign.at(e / 4) > 0));
    }
};

auto diagram_of(const Link& link) -> Result<Diagram> {
    const std::vector<PdCrossing> pd = link.pd();
    Diagram out;
    out.mate.assign(4 * pd.size(), kNone);
    std::map<std::size_t, End> open;
    for (std::size_t c = 0; c < pd.size(); ++c) {
        for (std::size_t place = 0; place < 4; ++place) {
            const End e = 4 * c + place;
            const std::size_t label = pd[c].at(place);
            out.label.push_back(label);
            if (const auto found = open.find(label); found != open.end()) {
                out.mate[e] = found->second;
                out.mate[found->second] = e;
            } else {
                open.emplace(label, e);
            }
        }
    }
    return try_transform(std::views::iota(std::size_t{0}, pd.size()), [&](std::size_t c) { return link.sign(c); }).transform([&](std::vector<int> signs) {
        out.sign = std::move(signs);
        return std::move(out);
    });
}

// The crossings that hang together, each part in ascending order.
auto parts_of(const Diagram& d) -> std::vector<std::vector<std::size_t>> {
    std::vector<bool> seen(d.crossings(), false);
    std::vector<std::vector<std::size_t>> out;
    for (std::size_t first = 0; first < d.crossings(); ++first) {
        if (seen[first]) {
            continue;
        }
        std::vector<std::size_t> part{first};
        seen[first] = true;
        for (std::size_t i = 0; i < part.size(); ++i) {
            const std::size_t c = part[i];
            for (std::size_t place = 0; place < 4; ++place) {
                const std::size_t next = d.mate.at(4 * c + place) / 4;
                if (!seen[next]) {
                    seen[next] = true;
                    part.push_back(next);
                }
            }
        }
        std::ranges::sort(part);
        out.push_back(std::move(part));
    }
    return out;
}

// --- The circles --------------------------------------------------------------------------------------------------------------

// A circle for each crossing and for each end of an edge. A face with k of these around it gets a ring of k more, and within the ring
// one in the middle; the outer face has only the ring, which is the rim of the picture. Then no two circles touch twice.
struct Complex {
    std::vector<std::array<std::size_t, 3>> triangles;  // counterclockwise
    std::vector<bool> rim;
    std::size_t rim_size{0};
};

struct Numbering {
    std::map<std::size_t, std::size_t> crossing;  // the circle of a crossing
    std::map<End, std::size_t> end;               // the circle of an end
};

auto complex_of(const Diagram& d, std::span<const std::size_t> part, Numbering& number) -> Complex {
    Complex out;
    const auto fresh = [&](bool rim) {
        out.rim.push_back(rim);
        return out.rim.size() - 1;
    };
    for (const std::size_t c : part) {
        number.crossing.emplace(c, fresh(false));
        for (std::size_t place = 0; place < 4; ++place) {
            number.end.emplace(4 * c + place, fresh(false));
        }
    }
    // A face is to the left of an edge on the way out of a crossing; at the next crossing the way goes on along the end that is the
    // next one clockwise.
    std::vector<std::vector<End>> faces;
    std::set<End> walked;
    for (const auto& [start, ignored] : number.end) {
        if (walked.contains(start)) {
            continue;
        }
        std::vector<End> face;
        for (End e = start; walked.insert(e).second;) {
            face.push_back(e);
            const End there = d.mate[e];
            e = there - there % 4 + (there + 3) % 4;
        }
        faces.push_back(std::move(face));
    }
    // The outer face is a longest one, and of these the one from which the farthest face is nearest, across the edges: then curls within
    // curls go into each other as little as they can.
    std::map<End, std::size_t> face_of;
    for (std::size_t f = 0; f < faces.size(); ++f) {
        for (const End e : faces[f]) {
            face_of.emplace(e, f);
        }
    }
    const auto depth = [&](std::size_t from) {
        std::vector<std::size_t> steps(faces.size(), kNone);
        std::vector<std::size_t> reached{from};
        steps[from] = 0;
        for (std::size_t i = 0; i < reached.size(); ++i) {
            for (const End e : faces[reached[i]]) {
                const std::size_t next = face_of.at(d.mate[e]);
                if (steps[next] == kNone) {
                    steps[next] = steps[reached[i]] + 1;
                    reached.push_back(next);
                }
            }
        }
        return steps[reached.back()];
    };
    std::size_t longest = 0;
    std::ranges::for_each(faces, [&](const auto& f) { longest = std::max(longest, f.size()); });
    std::size_t chosen = 0;
    std::size_t shallowest = kNone;
    for (std::size_t f = 0; f < faces.size(); ++f) {
        if (faces[f].size() == longest) {
            if (const std::size_t deep = depth(f); deep < shallowest) {
                shallowest = deep;
                chosen = f;
            }
        }
    }
    const auto outer = faces.begin() + static_cast<std::ptrdiff_t>(chosen);
    for (auto face = faces.begin(); face != faces.end(); ++face) {
        std::vector<std::size_t> around;
        for (const End e : *face) {
            around.insert(around.end(), {number.crossing.at(e / 4), number.end.at(e), number.end.at(d.mate[e])});
        }
        const std::size_t k = around.size();
        const bool rim = face == outer;
        std::vector<std::size_t> ring(k);
        std::ranges::generate(ring, [&] { return fresh(rim); });
        const std::size_t middle = rim ? kNone : fresh(false);
        for (std::size_t i = 0; i < k; ++i) {
            const std::size_t next = (i + 1) % k;
            out.triangles.push_back({around[i], around[next], ring[i]});
            out.triangles.push_back({around[next], ring[next], ring[i]});
            if (!rim) {
                out.triangles.push_back({ring[i], ring[next], middle});
            }
        }
        out.rim_size = rim ? k : out.rim_size;
    }
    return out;
}

// The angle at the first of three circles that touch each other.
auto angle_at(double r, double a, double b) -> double {
    const double left = a / (r + a);
    const double right = b / (r + b);
    return 2.0 * std::asin(std::sqrt(left * right));
}

// Radii for which the angles around each circle make a full turn, and those at the rim the angle of a regular polygon. Each circle in
// turn gets the radius that would be right if all its neighbours had one size (Collins and Stephenson, 2003).
auto packed(const Complex& c) -> Result<std::vector<double>> {
    const std::size_t count = c.rim.size();
    std::vector<std::vector<std::pair<std::size_t, std::size_t>>> flower(count);  // the other two of each triangle
    for (const auto& [i, j, k] : c.triangles) {
        flower[i].emplace_back(j, k);
        flower[j].emplace_back(k, i);
        flower[k].emplace_back(i, j);
    }
    const double at_rim = kPi * (1.0 - 2.0 / static_cast<double>(c.rim_size));
    std::vector<double> radius(count, 1.0);
    std::vector<double> before = radius;
    double error_before = 1.0;
    for (int round = 0; round < 40000; ++round) {
        double error = 0.0;
        for (std::size_t v = 0; v < count; ++v) {
            double sum = 0.0;
            for (const auto& [a, b] : flower[v]) {
                sum += angle_at(radius[v], radius[a], radius[b]);
            }
            const double target = c.rim[v] ? at_rim : 2.0 * kPi;
            const double petals = 2.0 * static_cast<double>(flower[v].size());
            const double beta = std::sin(sum / petals);
            const double delta = std::sin(target / petals);
            radius[v] = beta * radius[v] / (1.0 - beta) * (1.0 - delta) / delta;
            error = std::max(error, std::abs(sum - target));
        }
        if (error < 1e-10) {
            return radius;
        }
        // The error shrinks by one factor in each round, so now and then the rest of the way is taken at once.
        const double rate = error / error_before;
        if (round % 8 == 7 && rate < 1.0) {
            double step = 0.9 * rate / (1.0 - rate);
            for (std::size_t v = 0; v < count; ++v) {
                const double change = radius[v] - before[v];
                step = change < 0.0 ? std::min(step, 0.5 * radius[v] / -change) : step;
            }
            for (std::size_t v = 0; v < count; ++v) {
                radius[v] += step * (radius[v] - before[v]);
            }
        }
        error_before = error;
        before = radius;
        const double scale = static_cast<double>(count) / std::reduce(radius.begin(), radius.end());
        std::ranges::for_each(radius, [scale](double& r) { r *= scale; });
        std::ranges::for_each(before, [scale](double& r) { r *= scale; });
    }
    return make_error<std::vector<double>>(MathError::not_converged);
}

// The centres, triangle by triangle from the first one.
auto centres_of(const Complex& c, const std::vector<double>& radius) -> Result<std::vector<Point>> {
    std::vector<std::optional<Point>> at(radius.size());
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> beyond;  // the third corner to the left of a side
    for (const auto& [i, j, k] : c.triangles) {
        beyond[{i, j}] = k;
        beyond[{j, k}] = i;
        beyond[{k, i}] = j;
    }
    const auto [first, second, third] = c.triangles.front();
    at[first] = Point{0.0, 0.0};
    at[second] = Point{radius[first] + radius[second], 0.0};
    std::deque<std::pair<std::size_t, std::size_t>> sides{{first, second}};
    std::set<std::pair<std::size_t, std::size_t>> done;
    while (!sides.empty()) {
        const auto [a, b] = sides.front();
        sides.pop_front();
        const auto found = beyond.find({a, b});
        if (found == beyond.end() || !done.insert({a, b}).second) {
            continue;
        }
        const std::size_t k = found->second;
        const Point from = at[a].value_or(Point{});
        const Point way = minus(at[b].value_or(Point{}), from);
        const double turn = angle_at(radius[a], radius[b], radius[k]);
        const double cosine = std::cos(turn);
        const double sine = std::sin(turn);
        const double grow = (radius[a] + radius[k]) / (radius[a] + radius[b]);
        const Point there = plus(from, {way.x * cosine - way.y * sine, way.x * sine + way.y * cosine}, grow);
        if (!at[k]) {
            at[k] = there;
        } else if (length(minus(*at[k], there)) > 1e-4 * radius[k]) {
            return make_error<std::vector<Point>>(MathError::not_converged);
        }
        done.insert({b, k});
        done.insert({k, a});
        sides.emplace_back(k, b);
        sides.emplace_back(a, k);
    }
    if (!std::ranges::all_of(at, [](const auto& p) { return p.has_value(); })) {
        return make_error<std::vector<Point>>(MathError::not_converged);
    }
    return at | std::views::transform([](const std::optional<Point>& p) { return p.value_or(Point{}); }) | std::ranges::to<std::vector>();
}

// --- The strands ---------------------------------------------------------------------------------------------------------------

struct Circles {
    Numbering number;
    std::vector<double> radius;
    std::vector<Point> centre;
    // After the forces there are no circles any more: a strand goes from the middle of one side of its line to the middle of the next.
    bool evened{false};
    [[nodiscard]] auto touch(std::size_t k, std::size_t other) const -> double { return evened ? 0.5 : radius[k] / (radius[k] + radius[other]); }
};

auto circles_of(const Complex& c, const Numbering& number) -> Result<Circles> {
    return packed(c).and_then([&](const std::vector<double>& radius) {
        return centres_of(c, radius).transform([&](std::vector<Point> centre) { return Circles{number, radius, std::move(centre)}; });
    });
}

// How large the picture is for a smallest circle of a strand of size 1.
auto unevenness(const Circles& c) -> double {
    double least = std::numeric_limits<double>::infinity();
    Point low{least, least};
    Point high{-least, -least};
    for (const auto& numbers : {c.number.crossing, c.number.end}) {
        for (const auto& [ignored, k] : numbers) {
            least = std::min(least, c.radius[k]);
            low = {std::min(low.x, c.centre[k].x), std::min(low.y, c.centre[k].y)};
            high = {std::max(high.x, c.centre[k].x), std::max(high.y, c.centre[k].y)};
        }
    }
    return std::max(high.x - low.x, high.y - low.y) / least;
}

// Places without circles, from the drawing of the triangles on a grid of whole numbers. A triangulation without double edges has one
// drawing on the sphere and its mirror image, so only the side has to be looked at.
auto on_a_grid(const Complex& c, const Numbering& number) -> Result<Circles> {
    std::set<std::pair<std::size_t, std::size_t>> sides;
    for (const auto& [i, j, k] : c.triangles) {
        sides.insert({std::minmax(i, j), std::minmax(j, k), std::minmax(k, i)});
    }
    std::vector<Edge> edges;
    std::ranges::transform(sides, std::back_inserter(edges), [](const auto& s) { return Edge{s.first, s.second, 1}; });
    // The rim is closed by one more vertex.
    for (std::size_t v = 0; v < c.rim.size(); ++v) {
        if (c.rim[v]) {
            edges.push_back({v, c.rim.size(), 1});
        }
    }
    return Graph::make(c.rim.size() + 1, std::move(edges), Directedness::undirected)
        .and_then([](const Graph& g) { return planar_graphs::planar_drawing(g); })
        .transform([&](const std::vector<planar_graphs::GridPoint>& grid) {
            // The three outermost places are a triangle that is seen from its back, so all triangles are asked.
            std::ptrdiff_t left = 0;
            for (const auto& [i, j, k] : c.triangles) {
                const std::int64_t first = (grid[j].x - grid[i].x) * (grid[k].y - grid[i].y);
                const std::int64_t second = (grid[j].y - grid[i].y) * (grid[k].x - grid[i].x);
                left += first > second ? 1 : -1;
            }
            Circles out;
            out.number = number;
            std::ranges::transform(grid, std::back_inserter(out.centre), [&](const planar_graphs::GridPoint& p) { return Point{(left > 0 ? 1.0 : -1.0) * static_cast<double>(p.x), static_cast<double>(p.y)}; });
            return out;
        });
}

// The lines of the strands: from the circle of each end to that of its crossing and to that of the other end of the edge.
auto lines_of(const Diagram& d, const Numbering& number) -> std::vector<Edge> {
    std::vector<Edge> out;
    for (const auto& [e, k] : number.end) {
        out.push_back({number.crossing.at(e / 4), k, 1});
        if (e < d.mate[e]) {
            out.push_back({k, number.end.at(d.mate[e]), 1});
        }
    }
    return out;
}

// The places of the strands without the circles, moved by forces until all parts have room.
auto evened_out(const Diagram& d, const Circles& c) -> Result<Circles> {
    planar_graphs::Places places;
    // The circles of the strands have the first numbers.
    const std::size_t count = c.number.crossing.size() + c.number.end.size();
    double low = std::numeric_limits<double>::infinity();
    double high = -low;
    for (std::size_t k = 0; k < count; ++k) {
        low = std::min(low, c.centre[k].x);
        high = std::max(high, c.centre[k].x);
    }
    const double scale = 30.0 * std::sqrt(static_cast<double>(count)) / (high - low);
    for (std::size_t k = 0; k < count; ++k) {
        places.emplace_back(scale * c.centre[k].x, scale * c.centre[k].y);
    }
    // The four ends at a crossing are drawn towards the corners of a square around it, turned as they are on average, and each end
    // towards the line on which it lies.
    const auto crosswise = [&](const planar_graphs::Places& at, planar_graphs::Places& force) {
        const auto pull = [&](std::size_t k, Point to, double strength) {
            force[k].first += strength * (to.x - at[k].first);
            force[k].second += strength * (to.y - at[k].second);
        };
        const auto place = [&](std::size_t k) { return Point{at[k].first, at[k].second}; };
        for (const auto& [crossing, k] : c.number.crossing) {
            const Point middle = place(k);
            Point turned{};
            double reach = 0.0;
            for (std::size_t i = 0; i < 4; ++i) {
                Point way = minus(place(c.number.end.at(4 * crossing + i)), middle);
                reach += 0.25 * length(way);
                for (std::size_t quarter = 0; quarter < i; ++quarter) {
                    way = {way.y, -way.x};
                }
                turned = plus(turned, way, 1.0 / std::max(length(way), 1e-300));
            }
            Point corner{turned.x * reach / std::max(length(turned), 1e-300), turned.y * reach / std::max(length(turned), 1e-300)};
            for (std::size_t i = 0; i < 4; ++i) {
                pull(c.number.end.at(4 * crossing + i), plus(middle, corner), 8.0);
                corner = {-corner.y, corner.x};
            }
        }
        for (const auto& [e, k] : c.number.end) {
            const Point one = place(c.number.crossing.at(e / 4));
            const Point other = place(c.number.end.at(d.mate[e]));
            pull(k, {0.5 * (one.x + other.x), 0.5 * (one.y + other.y)}, 2.0);
        }
    };
    const planar_graphs::Relaxation how{.length = 30.0, .rounds = 8000, .more = crosswise};
    return Graph::make(count, lines_of(d, c.number), Directedness::undirected)
        .and_then([&](const Graph& g) { return planar_graphs::relaxed_drawing(g, places, how); })
        .transform([&](const planar_graphs::Places& moved) {
            Circles out = c;
            out.evened = true;
            // Rounded, so that the last digits of so many rounds do not count.
            std::ranges::transform(moved, out.centre.begin(), [](const auto& p) { return Point{std::floor(p.first * 64.0 + 0.5) / 64.0, std::floor(p.second * 64.0 + 0.5) / 64.0}; });
            return out;
        });
}

// Where the segments from a to b and from c to d meet, as a part of the first.
auto meeting(Point a, Point b, Point c, Point d) -> std::optional<double> {
    const Point u = minus(b, a);
    const Point v = minus(d, c);
    const Point w = minus(c, a);
    const double cross = u.x * v.y - u.y * v.x;
    const double s = (w.x * v.y - w.y * v.x) / cross;
    const double t = (w.x * u.y - w.y * u.x) / cross;
    return s >= 0.0 && s < 1.0 && t >= 0.0 && t < 1.0 ? std::optional{s} : std::nullopt;
}

// A component on its way: the points, and for each crossing where the points of its circle begin.
struct Way {
    std::vector<Point> points;
    std::vector<std::pair<End, std::size_t>> entries;  // the end where the way comes in
};

// A drawing of one part: the ways of its components, without their place on the page.
struct Piece {
    std::vector<std::pair<std::size_t, Way>> ways;  // with the least edge label of the component
    std::map<std::size_t, Point> crossings;
};

// The size of a circle of a strand is at least this many pixels.
constexpr double kLeast = 9.0;
constexpr double kMargin = 16.0;
constexpr double kUneven = 90.0;  // a picture of 10 crossings without curls has about 60

auto piece_of(const Diagram& d, std::span<const std::size_t> part, const Circles& all) -> Piece {
    // Drawn so large that the smallest circle of a strand has room, and turned so that the first crossing is at the top.
    double smallest = std::numeric_limits<double>::infinity();
    Point middle{};
    for (const auto& numbers : {all.number.crossing, all.number.end}) {
        for (const auto& [ignored, k] : numbers) {
            smallest = std::min(smallest, all.evened ? smallest : all.radius[k]);
        }
    }
    if (all.evened) {
        // Half the shortest line; the crossings are looked at later.
        for (const Edge& e : lines_of(d, all.number)) {
            smallest = std::min(smallest, 0.5 * length(minus(all.centre[e.from], all.centre[e.to])));
        }
    }
    for (const std::size_t c : part) {
        middle = plus(middle, all.centre[all.number.crossing.at(c)], 1.0 / static_cast<double>(part.size()));
    }
    const Point up = minus(all.centre[all.number.crossing.at(part.front())], middle);
    const double far = length(up);
    const Point turn = far > 1e-6 ? Point{up.x / far, up.y / far} : Point{0.0, 1.0};
    const double scale = std::max(kLeast / smallest, 1e-9);
    const auto place = [&](std::size_t k) {
        const Point p = minus(all.centre[k], middle);
        // The direction `turn` becomes (0, 1).
        return Point{scale * (p.x * turn.y - p.y * turn.x), scale * (p.x * turn.x + p.y * turn.y)};
    };
    Piece out;
    std::set<End> walked;
    // By ascending labels, so that the components come in the order of Link::components().
    std::vector<End> starts;
    for (const auto& [e, ignored] : all.number.end) {
        if (d.comes_in(e)) {
            starts.push_back(e);
        }
    }
    std::ranges::sort(starts, {}, [&](End e) { return d.label[e]; });
    for (const End start : starts) {
        if (walked.contains(start)) {
            continue;
        }
        // The circles on the way: into a crossing, through it, and out along the opposite end.
        std::vector<std::size_t> circles;
        std::vector<std::pair<End, std::size_t>> entries;
        for (End e = start; walked.insert(e).second;) {
            const End out_of = e - e % 4 + (e + 2) % 4;
            entries.emplace_back(e, circles.size() + 1);
            circles.insert(circles.end(), {all.number.end.at(e), all.number.crossing.at(e / 4), all.number.end.at(out_of)});
            e = d.mate[out_of];
        }
        Way way;
        const std::size_t count = circles.size();
        for (std::size_t i = 0; i < count; ++i) {
            // From the point where the circle before touches to the one where the next does, bent towards the centre.
            const std::size_t k = circles[i];
            const Point c = place(k);
            const auto touch = [&](std::size_t other) {
                const Point way_there = minus(place(other), c);
                return plus(c, way_there, all.touch(k, other));
            };
            const Point a = touch(around(circles, i + count - 1));
            const Point b = touch(around(circles, i + 1));
            for (std::size_t s = 0; s < kSteps; ++s) {
                const double t = static_cast<double>(s) / static_cast<double>(kSteps);
                const double one = (1.0 - t) * (1.0 - t);
                const double two = 2.0 * t * (1.0 - t);
                const double three = t * t;
                way.points.push_back({one * a.x + two * c.x + three * b.x, one * a.y + two * c.y + three * b.y});
            }
        }
        for (const auto& [e, i] : entries) {
            way.entries.emplace_back(e, i * kSteps);
        }
        out.ways.emplace_back(d.label[start], std::move(way));
    }
    return out;
}

// The places where the lines of a piece meet, and the sine of the smallest angle at which they do.
struct Meetings {
    std::vector<Point> places;
    double sine{1.0};
};
auto meetings_of(const Piece& piece) -> Meetings {
    Meetings out;
    for (std::size_t w = 0; w < piece.ways.size(); ++w) {
        const std::vector<Point>& a = piece.ways[w].second.points;
        for (std::size_t v = w; v < piece.ways.size(); ++v) {
            const std::vector<Point>& b = piece.ways[v].second.points;
            for (std::size_t i = 0; i < a.size(); ++i) {
                for (std::size_t j = v == w ? i + 2 : 0; j < b.size(); ++j) {
                    if (v == w && i == 0 && j + 1 == b.size()) {
                        continue;
                    }
                    if (const auto t = meeting(a[i], around(a, i + 1), b[j], around(b, j + 1))) {
                        const Point u = minus(around(a, i + 1), a[i]);
                        const Point v = minus(around(b, j + 1), b[j]);
                        const double left = u.x * v.y;
                        const double right = u.y * v.x;
                        out.places.push_back(plus(a[i], u, *t));
                        out.sine = std::min(out.sine, std::abs(left - right) / (length(u) * length(v)));
                    }
                }
            }
        }
    }
    return out;
}

auto extent_of(const Piece& piece) -> double {
    double out = 0.0;
    for (const auto& [ignored, way] : piece.ways) {
        for (const Point& p : way.points) {
            out = std::max({out, std::abs(p.x), std::abs(p.y)});
        }
    }
    return out;
}

// The piece, if its lines meet once at each crossing, by more than 25 degrees, and nowhere else, so large that the crossings are apart.
auto faithful(Piece piece, std::size_t crossings) -> Result<Piece> {
    const auto [found, sine] = meetings_of(piece);
    if (found.size() != crossings || sine < 0.42) {
        return make_error<Piece>(MathError::not_converged);
    }
    double nearest = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < found.size(); ++i) {
        for (std::size_t j = i + 1; j < found.size(); ++j) {
            nearest = std::min(nearest, length(minus(found[i], found[j])));
        }
    }
    const double grow = std::max(1.0, 24.0 / nearest);
    for (auto& [ignored, way] : piece.ways) {
        std::ranges::for_each(way.points, [grow](Point& p) { p = {grow * p.x, grow * p.y}; });
    }
    return grow < 1e6 ? Result<Piece>{std::move(piece)} : make_error<Piece>(MathError::not_converged);
}

// The point at a place along a closed line: 2.5 is between its points 2 and 3.
auto at_place(const std::vector<Point>& line, double place) -> Point {
    const std::size_t count = line.size();
    const double whole = std::floor(place);
    const auto i = static_cast<std::size_t>(whole) % count;
    return plus(line[i], minus(around(line, i + 1), line[i]), place - whole);
}

}  // namespace

auto place_link(const Link& link) -> Result<LinkDrawing> {
    if (link.crossings() > kMaxDrawnCrossings || link.free_loops() > kMaxDrawnCrossings) {
        return make_error<LinkDrawing>(MathError::not_implemented);
    }
    return diagram_of(link).and_then([&](const Diagram& d) {
        const std::vector<std::vector<std::size_t>> parts = parts_of(d);
        return try_transform(parts, [&](const std::vector<std::size_t>& part) -> Result<Piece> {
                   Numbering number;
                   const Complex c = complex_of(d, part, number);
                   const auto circles = circles_of(c, number);
                   const auto round = circles.and_then([&](const Circles& all) { return faithful(piece_of(d, part, all), part.size()); });
                   if (circles.transform([](const Circles& all) { return unevenness(all) <= kUneven; }).value_or(false)) {
                       return round;
                   }
                   // In a curl within a curl the circles get smaller and smaller, until they do not close. Then forces make the
                   // picture even, from the circles and from a drawing on a grid, and the smallest one that shows the diagram is taken.
                   const auto evened = [&](const Circles& start) { return evened_out(d, start).and_then([&](const Circles& e) { return faithful(piece_of(d, part, e), part.size()); }); };
                   auto best = round;
                   for (auto& other : {circles.and_then(evened), on_a_grid(c, number).and_then(evened)}) {
                       const auto size = [](const Result<Piece>& p) { return p.transform(extent_of).value_or(std::numeric_limits<double>::infinity()); };
                       best = size(other) < 0.9 * size(best) ? other : best;
                   }
                   return best;
               })
            .transform([&](std::vector<Piece> pieces) {
                // Side by side, with y downwards now, and the free loops at the end.
                for (std::size_t k = 0; k < link.free_loops(); ++k) {
                    Way loop;
                    for (int i = 0; i < 72; ++i) {
                        const double a = 2.0 * kPi * i / 72.0;
                        loop.points.push_back({34.0 * std::cos(a), 34.0 * std::sin(a)});
                    }
                    Piece one;
                    one.ways.emplace_back(kNone, std::move(loop));
                    pieces.push_back(std::move(one));
                }
                LinkDrawing out;
                out.crossings.resize(d.crossings());
                std::vector<std::pair<std::size_t, Way>> ways;
                double left = 0.0;
                for (Piece& piece : pieces) {
                    double low_x = std::numeric_limits<double>::infinity();
                    double high_x = -low_x;
                    double low_y = low_x;
                    double high_y = -low_x;
                    for (const auto& [ignored, way] : piece.ways) {
                        for (const Point& p : way.points) {
                            low_x = std::min(low_x, p.x);
                            high_x = std::max(high_x, p.x);
                            low_y = std::min(low_y, p.y);
                            high_y = std::max(high_y, p.y);
                        }
                    }
                    for (auto& [label, way] : piece.ways) {
                        std::ranges::for_each(way.points, [&](Point& p) { p = {left + kMargin + p.x - low_x, kMargin + high_y - p.y}; });
                        ways.emplace_back(label, std::move(way));
                    }
                    left += high_x - low_x + 2.0 * kMargin;
                    out.height = std::max(out.height, high_y - low_y + 2.0 * kMargin);
                }
                out.width = left;
                std::ranges::stable_sort(ways, {}, [](const auto& w) { return w.first; });
                // Both ways through each crossing, and where they meet.
                struct Pass {
                    std::size_t way{0};
                    std::size_t first{0};  // of the points in the circle
                };
                std::vector<Pass> below(d.crossings());
                std::vector<Pass> above(d.crossings());
                for (std::size_t w = 0; w < ways.size(); ++w) {
                    for (const auto& [e, first] : ways[w].second.entries) {
                        (e % 4 == 0 ? below : above).at(e / 4) = {w, first};
                    }
                }
                std::vector<std::vector<std::pair<double, double>>> gaps(ways.size());
                for (std::size_t c = 0; c < d.crossings(); ++c) {
                    const std::vector<Point>& low = ways[below[c].way].second.points;
                    const std::vector<Point>& high = ways[above[c].way].second.points;
                    for (std::size_t i = 0; i < kSteps; ++i) {
                        for (std::size_t j = 0; j < kSteps; ++j) {
                            const std::size_t p = below[c].first + i;
                            const std::size_t q = above[c].first + j;
                            const auto t = meeting(low[p], around(low, p + 1), high[q], around(high, q + 1));
                            if (!t) {
                                continue;
                            }
                            out.crossings[c] = plus(low[p], minus(around(low, p + 1), low[p]), *t);
                            // 6 pixels of the lower one are left out on both sides.
                            const double middle = static_cast<double>(p) + *t;
                            const auto cut = [&](double way) {
                                double reach = 0.0;
                                while (reach < 1.5 * static_cast<double>(kSteps) && length(minus(at_place(low, middle + static_cast<double>(low.size()) + way * reach), out.crossings[c])) < 6.0) {
                                    reach += 0.125;
                                }
                                return reach;
                            };
                            gaps[below[c].way].emplace_back(middle - cut(-1.0), middle + cut(1.0));
                        }
                    }
                }
                for (std::size_t w = 0; w < ways.size(); ++w) {
                    const std::vector<Point>& line = ways[w].second.points;
                    const auto whole = static_cast<double>(line.size());
                    std::ranges::sort(gaps[w]);
                    for (std::size_t g = 0; g < gaps[w].size(); ++g) {
                        const double from = gaps[w][g].second;
                        const double to = g + 1 < gaps[w].size() ? gaps[w].at(g + 1).first : gaps[w].front().first + whole;
                        std::vector<Point> arc{at_place(line, from + whole)};
                        for (double i = std::floor(from) + 1.0; i < to; i += 1.0) {
                            arc.push_back(at_place(line, i + whole));
                        }
                        arc.push_back(at_place(line, to + whole));
                        out.arcs.emplace_back(w, std::move(arc));
                    }
                    if (gaps[w].empty()) {
                        std::vector<Point> round = line;
                        round.push_back(line.front());
                        out.arcs.emplace_back(w, std::move(round));
                    }
                    out.components.push_back(line);
                }
                return out;
            });
    });
}

auto knot_diagram(const Link& link, const LinkOptions& options) -> Result<graphics::Scene> {
    return place_link(link).transform([&](const LinkDrawing& drawing) {
        constexpr std::array<graphics::Color, 7> colors{{{0, 114, 178, 255}, {213, 94, 0, 255}, {0, 158, 115, 255}, {204, 121, 167, 255}, {230, 159, 0, 255}, {86, 180, 233, 255}, {153, 153, 153, 255}}};
        const graphics::Color ink = options.dark ? graphics::Color{228, 228, 231, 255} : graphics::Color{39, 39, 42, 255};
        const double head = options.title.empty() ? 0.0 : 26.0;
        const double scale = std::min({1.0, 4096.0 / std::max(drawing.width, 1.0), (4096.0 - head) / std::max(drawing.height, 1.0)});
        graphics::Scene scene;
        scene.width = std::clamp(std::max(drawing.width * scale, std::min(graphics::text_width(options.title, 14.0) + 24.0, 600.0)), 60.0, 4096.0);
        scene.height = std::clamp(drawing.height * scale + head, 40.0, 4096.0);
        scene.background = options.dark ? graphics::Color{24, 24, 27, 255} : graphics::kWhite;
        scene.title = options.title;
        const double left = (scene.width - drawing.width * scale) / 2.0;
        const auto at = [&](Point p) { return Point{left + p.x * scale, head + p.y * scale}; };
        for (const auto& [component, arc] : drawing.arcs) {
            graphics::Polygon line{.points = {}, .style = graphics::Style::stroked(colors.at(component % colors.size()), 3.0 * scale), .closed = false};
            std::ranges::transform(arc, std::back_inserter(line.points), at);
            scene.add(std::move(line));
        }
        const auto clearance = [](Point p, std::span<const Point> from) {
            double out = std::numeric_limits<double>::infinity();
            for (const Point& q : from) {
                out = std::min(out, length(minus(p, q)));
            }
            return out;
        };
        for (std::size_t c = 0; options.arrows && c < drawing.components.size(); ++c) {
            // Where the component is farthest from all crossings; of places that are equal up to rounding the first.
            const std::vector<Point>& line = drawing.components[c];
            std::size_t best = 0;
            double most = -1.0;
            for (std::size_t i = 0; i < line.size(); ++i) {
                const double far = std::min(clearance(line[i], drawing.crossings), 1e6);
                if (far > most * (1.0 + 1e-6)) {
                    most = far;
                    best = i;
                }
            }
            const Point tip = at(line[best]);
            const Point way = minus(around(line, best + 1), around(line, best + line.size() - 1));
            const double size = length(way);
            const Point u{way.x / size, way.y / size};
            const double s = 6.0 * scale;
            scene.add(graphics::Polygon{.points = {plus(tip, u, s), plus(plus(tip, u, -s), {-u.y, u.x}, s), plus(plus(tip, u, -s), {-u.y, u.x}, -s)},
                                        .style = graphics::Style::filled(colors.at(c % colors.size()))});
        }
        std::size_t number = 0;
        for (const Point& crossing : drawing.crossings) {
            ++number;
            if (!options.crossings) {
                continue;
            }
            // Beside the crossing, on the side with the most room.
            Point place{};
            double most = -1.0;
            for (int k = 0; k < 8; ++k) {
                const double a = kPi * k / 4.0 + kPi / 8.0;
                const Point p = plus(crossing, {std::cos(a), std::sin(a)}, 12.0);
                const bool on_page = p.x >= 8.0 && p.x <= drawing.width - 8.0 && p.y >= 8.0 && p.y <= drawing.height - 8.0;
                double room = on_page ? std::numeric_limits<double>::infinity() : 0.0;
                for (const auto& line : drawing.components) {
                    room = std::min(room, clearance(p, line));
                }
                if (room > most * (1.0 + 1e-6)) {
                    most = room;
                    place = p;
                }
            }
            const Point p = at(place);
            scene.add(graphics::Text{.at = {p.x, p.y + 3.5 * scale}, .text = std::format("{}", number), .size = 10.0 * scale, .color = ink, .anchor = graphics::Anchor::middle});
        }
        if (!options.title.empty()) {
            const std::string title = graphics::fit_text(options.title, 14.0, scene.width - 8.0);
            scene.add(graphics::Text{.at = {scene.width / 2.0, 18.0}, .text = title, .size = 14.0, .color = ink, .anchor = graphics::Anchor::middle});
        }
        return scene;
    });
}

}  // namespace nimblecas::knot_diagrams
