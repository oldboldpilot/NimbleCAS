// Plane geometry with integer points: hulls, closest pairs, triangulations, Voronoi diagrams.
// @author Olumuyiwa Oluwasanmi

module nimblecas.computational_geometry;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.int128;
import nimblecas.computational_geometry.place;

namespace nimblecas::geometry {

namespace {

using i64 = std::int64_t;
constexpr i64 kFarthest = i64{1} << 29;
constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();

auto fits(Point p) -> bool { return std::max(p.x, p.y) <= kFarthest && std::min(p.x, p.y) >= -kFarthest; }
auto fit(std::span<const Point> points, std::size_t most) -> bool { return points.size() <= most && std::ranges::all_of(points, fits); }
auto sign(auto x) -> int { return x > 0 ? 1 : x < 0 ? -1 : 0; }

// For points that fit all of this stays below 2^62: differences are at most 2^30.
auto turn(Point a, Point b, Point c) -> i64 { return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x); }
auto squared(Point a, Point b) -> i64 { return (a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y); }
// Above 0 if d is inside of the circle through a, b, c in the positive sense; below 2^126.
auto circle(Point a, Point b, Point c, Point d) -> Int128 {
    const auto term = [&](Point p, Point q, Point r) { return static_cast<Int128>(squared(p, d)) * turn(d, q, r); };
    return term(a, b, c) + term(b, c, a) + term(c, a, b);
}
// For a point on the line through a and b.
auto between(Point a, Point b, Point p) -> bool {
    return std::min(a.x, b.x) <= p.x && p.x <= std::max(a.x, b.x) && std::min(a.y, b.y) <= p.y && p.y <= std::max(a.y, b.y);
}
auto on_segment(Point a, Point b, Point p) -> bool { return turn(a, b, p) == 0 && between(a, b, p); }
auto meet(Point a, Point b, Point c, Point d) -> bool {
    const bool cross = sign(turn(a, b, c)) * sign(turn(a, b, d)) < 0 && sign(turn(c, d, a)) * sign(turn(c, d, b)) < 0;
    return cross || on_segment(a, b, c) || on_segment(a, b, d) || on_segment(c, d, a) || on_segment(c, d, b);
}

// The names in the order of their points, of equal ones the first name first.
auto sorted_names(std::span<const Point> points) -> std::vector<std::size_t> {
    std::vector<std::size_t> names(points.size());
    std::ranges::iota(names, std::size_t{0});
    std::ranges::sort(names, {}, [&](std::size_t i) { return std::pair{points[i], i}; });
    return names;
}
auto pair_of(std::span<const Point> points, std::size_t i, std::size_t j) -> PointPair {
    return {.first = std::min(i, j), .second = std::max(i, j), .squared_distance = static_cast<std::uint64_t>(squared(points[i], points[j]))};
}

}  // namespace

// ---- Signs -------------------------------------------------------------------------------------

auto orientation(Point a, Point b, Point c) -> Result<int> {
    return fit(std::array{a, b, c}, 3) ? Result<int>{sign(turn(a, b, c))} : make_error<int>(MathError::overflow);
}
auto in_circle(Point a, Point b, Point c, Point d) -> Result<int> {
    if (!fit(std::array{a, b, c, d}, 4)) {
        return make_error<int>(MathError::overflow);
    }
    const int sense = sign(turn(a, b, c));
    return sense == 0 ? make_error<int>(MathError::domain_error) : Result<int>{sense * sign(circle(a, b, c, d))};
}
auto segments_meet(Point a, Point b, Point c, Point d) -> Result<bool> {
    return fit(std::array{a, b, c, d}, 4) ? Result<bool>{meet(a, b, c, d)} : make_error<bool>(MathError::overflow);
}

// ---- Points ------------------------------------------------------------------------------------

auto convex_hull(std::span<const Point> points) -> Result<std::vector<std::size_t>> {
    if (!fit(points, std::size_t{1} << 20)) {
        return make_error<std::vector<std::size_t>>(MathError::overflow);
    }
    auto names = sorted_names(points);
    const auto same = std::ranges::unique(names, {}, [&](std::size_t i) { return points[i]; });
    names.erase(same.begin(), same.end());
    if (names.size() < 3) {
        return names;
    }
    // The lower side from left to right, then the upper one back (Andrew).
    std::vector<std::size_t> hull;
    const auto side = [&](auto&& way) {
        const std::size_t start = hull.size();
        for (const std::size_t i : way) {
            while (hull.size() >= start + 2 && turn(points[*std::prev(hull.end(), 2)], points[hull.back()], points[i]) <= 0) {
                hull.pop_back();
            }
            hull.push_back(i);
        }
        hull.pop_back();  // the first of the other side
    };
    side(names);
    side(names | std::views::reverse);
    return hull;
}
auto closest_pair(std::span<const Point> points) -> Result<PointPair> {
    if (!fit(points, std::size_t{1} << 20)) {
        return make_error<PointPair>(MathError::overflow);
    }
    if (points.size() < 2) {
        return make_error<PointPair>(MathError::domain_error);
    }
    // From left to right. The points that are near enough in x are kept by their y: few of them
    // are also near enough in y, because no two are closer than the best pair so far.
    const auto names = sorted_names(points);
    PointPair best = pair_of(points, names[0], names[1]);
    std::set<std::pair<i64, std::size_t>> strip;
    std::size_t gone = 0;
    for (const std::size_t i : names) {
        const Point p = points[i];
        const auto far = [&](i64 d) { return static_cast<std::uint64_t>(d * d) >= best.squared_distance; };
        for (; far(p.x - points[names[gone]].x) && names[gone] != i; ++gone) {
            strip.erase({points[names[gone]].y, names[gone]});
        }
        const auto start = strip.lower_bound({p.y, 0});
        for (auto up = start; up != strip.end() && !far(up->first - p.y); ++up) {
            const PointPair q = pair_of(points, i, up->second);
            best = q.squared_distance < best.squared_distance ? q : best;
        }
        for (auto down = start; down != strip.begin() && !far(p.y - std::prev(down)->first); --down) {
            const PointPair q = pair_of(points, i, std::prev(down)->second);
            best = q.squared_distance < best.squared_distance ? q : best;
        }
        strip.emplace(p.y, i);
    }
    return best;
}
auto farthest_pair(std::span<const Point> points) -> Result<PointPair> {
    if (points.size() < 2 && fit(points, 2)) {
        return make_error<PointPair>(MathError::domain_error);
    }
    return convex_hull(points).transform([&](const std::vector<std::size_t>& hull) {
        const std::size_t n = hull.size();
        if (n == 1) {
            return pair_of(points, 0, 1);  // all are equal
        }
        PointPair best = pair_of(points, hull[0], hull[1]);
        const auto corner = [&](std::size_t i) { const std::size_t name = hull.at(i % n); return points[name]; };
        // For each side the corner that is farthest from its line goes round with it.
        std::size_t far = 1;
        for (std::size_t i = 0; n > 2 && i < n; ++i) {
            while (turn(corner(i), corner(i + 1), corner(far + 1)) > turn(corner(i), corner(i + 1), corner(far))) {
                ++far;
            }
            // On a parallel side both ends count.
            for (const std::size_t j : {i, i + 1}) {
                for (const std::size_t k : {far, far + 1}) {
                    const PointPair q = pair_of(points, hull.at(j % n), hull.at(k % n));
                    best = q.squared_distance > best.squared_distance ? q : best;
                }
            }
        }
        return best;
    });
}

// ---- Triangulations ----------------------------------------------------------------------------

namespace {

// For each edge of a triangle, in its sense, the third corner.
class Mesh {
public:
    explicit Mesh(std::span<const Point> points) : points_(points) {}
    auto add(std::size_t a, std::size_t b, std::size_t c) -> void {
        third_[{a, b}] = c;
        third_[{b, c}] = a;
        third_[{c, a}] = b;
    }
    [[nodiscard]] auto third(std::size_t a, std::size_t b) const -> std::size_t {
        const auto found = third_.find({a, b});
        return found == third_.end() ? kNone : found->second;
    }
    [[nodiscard]] auto edges() const -> const std::map<std::pair<std::size_t, std::size_t>, std::size_t>& { return third_; }
    // Two triangles on one edge change to the other diagonal, as long as a corner of one is inside of the
    // circle of the other (Lawson). Each change makes the surface over a paraboloid lower, so it ends.
    auto relax() -> void {
        std::vector<std::pair<std::size_t, std::size_t>> open;
        std::ranges::copy(third_ | std::views::keys, std::back_inserter(open));
        while (!open.empty()) {
            const auto [a, b] = open.back();
            open.pop_back();
            const std::size_t c = third(a, b);
            const std::size_t d = third(b, a);
            if (c == kNone || d == kNone || circle(points_[a], points_[b], points_[c], points_[d]) <= 0) {
                continue;
            }
            third_.erase({a, b});
            third_.erase({b, a});
            add(a, d, c);
            add(d, b, c);
            open.insert(open.end(), {{a, d}, {d, b}, {b, c}, {c, a}});
        }
    }

private:
    std::span<const Point> points_;
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> third_;
};

auto neighbours(std::span<const std::size_t> names) -> std::vector<std::pair<std::size_t, std::size_t>> {
    return names.empty() ? std::vector<std::pair<std::size_t, std::size_t>>{} : std::views::zip(names, names.subspan(1)) | std::ranges::to<std::vector<std::pair<std::size_t, std::size_t>>>();
}
// The points from left to right; each is joined with what it sees of the hull of those before.
auto sweep(std::span<const Point> points, std::span<const std::size_t> names) -> Mesh {
    Mesh mesh(points);
    const auto point = [&](std::size_t place) { return points[names[place]]; };
    std::size_t line = 2;  // so many at the start are on a line
    while (line < names.size() && turn(point(0), point(1), point(line)) == 0) {
        ++line;
    }
    if (line >= names.size()) {
        return mesh;
    }
    std::vector<std::size_t> hull(names.begin(), names.begin() + static_cast<std::ptrdiff_t>(line));
    if (turn(point(0), point(1), point(line)) < 0) {
        std::ranges::reverse(hull);
    }
    for (const auto& [a, b] : neighbours(hull)) {
        mesh.add(a, b, names[line]);
    }
    hull.push_back(names[line]);
    std::vector<std::size_t> next(points.size());
    std::vector<std::size_t> before(points.size());
    const auto join = [&](std::size_t a, std::size_t b) {
        next[a] = b;
        before[b] = a;
    };
    for (const auto& [a, b] : neighbours(hull)) {
        join(a, b);
    }
    join(hull.back(), hull.front());
    for (std::size_t last = names[line]; const std::size_t p : names.subspan(line + 1)) {
        std::size_t right = last;
        while (turn(points[right], points[next[right]], points[p]) < 0) {
            mesh.add(next[right], right, p);
            right = next[right];
        }
        std::size_t left = last;
        while (turn(points[before[left]], points[left], points[p]) < 0) {
            mesh.add(left, before[left], p);
            left = before[left];
        }
        join(left, p);
        join(p, right);
        last = p;
    }
    return mesh;
}
struct Net {
    std::vector<std::size_t> names;
    Mesh mesh;
};
auto net_of(std::span<const Point> points) -> Result<Net> {
    if (!fit(points, 20000)) {
        return make_error<Net>(MathError::overflow);
    }
    auto names = sorted_names(points);
    if (std::ranges::adjacent_find(names, {}, [&](std::size_t i) { return points[i]; }) != names.end()) {
        return make_error<Net>(MathError::domain_error);
    }
    Mesh mesh = sweep(points, names);
    mesh.relax();
    return Net{.names = std::move(names), .mesh = std::move(mesh)};
}
// The centre of the circle through three points that are not on a line.
auto centre(Point a, Point b, Point c) -> ExactPoint {
    const auto big = [](i64 x) { return BigInt::from_i64(x); };
    const BigInt u = big(squared(b, a));
    const BigInt v = big(squared(c, a));
    const BigInt twice = big(2) * big(turn(a, b, c));
    const auto at = [&](i64 start, const BigInt& way) { return BigRational::make(big(start) * twice + way, twice).value_or(BigRational::from_int(start)); };
    return {.x = at(a.x, u * big(c.y - a.y) - v * big(b.y - a.y)), .y = at(a.y, v * big(b.x - a.x) - u * big(c.x - a.x))};
}

}  // namespace

auto delaunay_triangulation(std::span<const Point> points) -> Result<std::vector<Triangle>> {
    return net_of(points).transform([](const Net& net) {
        std::vector<Triangle> out;
        for (const auto& [edge, c] : net.mesh.edges()) {
            if (edge.first < edge.second && edge.first < c) {
                out.push_back({edge.first, edge.second, c});
            }
        }
        return out;
    });
}
auto voronoi_edges(std::span<const Point> points) -> Result<std::vector<VoronoiEdge>> {
    return net_of(points).transform([&](const Net& net) {
        std::vector<VoronoiEdge> out;
        if (net.mesh.edges().empty()) {
            // On a line only neighbours have an edge.
            for (const auto& [a, b] : neighbours(net.names)) {
                out.push_back({.first = std::min(a, b), .second = std::max(a, b), .left = std::nullopt, .right = std::nullopt});
            }
        }
        const auto end = [&](std::size_t a, std::size_t b) {
            const std::size_t c = net.mesh.third(a, b);
            return c == kNone ? std::nullopt : std::optional{centre(points[a], points[b], points[c])};
        };
        for (const auto& edge : net.mesh.edges() | std::views::keys) {
            const auto [a, b] = edge;
            if (a > b && net.mesh.third(b, a) != kNone) {
                continue;  // it comes the other way too
            }
            VoronoiEdge e{.first = std::min(a, b), .second = std::max(a, b), .left = std::nullopt, .right = std::nullopt};
            e.left = end(e.first, e.second);
            e.right = end(e.second, e.first);
            if (!e.left || e.left != e.right) {
                out.push_back(std::move(e));
            }
        }
        std::ranges::sort(out, {}, [](const VoronoiEdge& e) { return std::pair{e.first, e.second}; });
        return out;
    });
}

// ---- Polygons ----------------------------------------------------------------------------------

namespace {

auto check(std::span<const Point> polygon) -> Result<void> {
    if (!fit(polygon, 2000)) {
        return make_error<void>(MathError::overflow);
    }
    return polygon.size() < 3 ? make_error<void>(MathError::domain_error) : Result<void>{};
}
// The sides as pairs of points; side i begins at corner i.
auto sides(std::span<const Point> polygon) -> std::vector<std::pair<Point, Point>> {
    std::vector<std::pair<Point, Point>> out;
    for (std::size_t i = 0; i < polygon.size(); ++i) {
        out.emplace_back(polygon[i], i + 1 == polygon.size() ? polygon.front() : *std::next(polygon.begin(), static_cast<std::ptrdiff_t>(i) + 1));
    }
    return out;
}

}  // namespace

auto twice_area(std::span<const Point> polygon) -> Result<i64> {
    return check(polygon).and_then([&]() -> Result<i64> {
        // Each term is below 2^62, but 2000 of them may wind up to more.
        Int128 sum = 0;
        for (const auto& [a, b] : sides(polygon)) {
            sum += turn(polygon.front(), a, b);
        }
        const auto small = static_cast<i64>(sum);
        return small == sum ? Result<i64>{small} : make_error<i64>(MathError::overflow);
    });
}
auto is_simple_polygon(std::span<const Point> polygon) -> Result<bool> {
    return check(polygon).transform([&] {
        const auto all = sides(polygon);
        const std::size_t n = all.size();
        for (std::size_t i = 0; i < n; ++i) {
            const auto& [a, b] = all[i];
            if (turn(a, b, all.at((i + 1) % n).second) == 0) {
                return false;
            }
            for (std::size_t j = i + 2; j < n; ++j) {
                if ((i > 0 || j + 1 < n) && meet(a, b, all[j].first, all[j].second)) {
                    return false;
                }
            }
        }
        return true;
    });
}
auto locate(std::span<const Point> polygon, Point p) -> Result<Place> {
    return check(polygon).and_then([&]() -> Result<Place> {
        if (!fits(p)) {
            return make_error<Place>(MathError::overflow);
        }
        bool inside = false;
        for (const auto& [a, b] : sides(polygon)) {
            if (on_segment(a, b, p)) {
                return Place::boundary;
            }
            // Sides that cross the way from p to the right; of its two ends the lower one counts.
            if ((a.y > p.y) != (b.y > p.y) && (turn(a, b, p) > 0) == (b.y > a.y)) {
                inside = !inside;
            }
        }
        return inside ? Place::inside : Place::outside;
    });
}
auto triangulate_polygon(std::span<const Point> polygon) -> Result<std::vector<Triangle>> {
    return is_simple_polygon(polygon).and_then([&](bool simple) {
        return simple ? twice_area(polygon) : make_error<i64>(MathError::domain_error);
    }).transform([&](i64 area) {
        std::vector<std::size_t> left(polygon.size());
        std::ranges::iota(left, std::size_t{0});
        if (area < 0) {
            std::ranges::reverse(left);
        }
        std::vector<Triangle> out;
        std::size_t at = 0;
        std::size_t misses = 0;
        // Each polygon has two ears: corners whose triangle has no other corner in it.
        while (left.size() > 2 && misses < left.size()) {
            const std::size_t n = left.size();
            at %= n;
            const std::size_t i = left.at((at + n - 1) % n);
            const std::size_t j = left[at];
            const std::size_t k = left.at((at + 1) % n);
            const Point a = polygon[i];
            const Point b = polygon[j];
            const Point c = polygon[k];
            const bool ear = turn(a, b, c) > 0 && std::ranges::none_of(left, [&](std::size_t q) {
                const Point p = polygon[q];
                return q != i && q != j && q != k && turn(a, b, p) >= 0 && turn(b, c, p) >= 0 && turn(c, a, p) >= 0;
            });
            if (!ear) {
                ++at;
                ++misses;
                continue;
            }
            Triangle t{i, j, k};
            std::ranges::rotate(t, std::ranges::min_element(t));
            out.push_back(t);
            left.erase(left.begin() + static_cast<std::ptrdiff_t>(at));
            at = at == 0 ? 0 : at - 1;
            misses = 0;
        }
        std::ranges::sort(out);
        return out;
    });
}
auto count_lattice_points(std::span<const Point> polygon) -> Result<LatticePoints> {
    return is_simple_polygon(polygon).and_then([&](bool simple) {
        return simple ? twice_area(polygon) : make_error<i64>(MathError::domain_error);
    }).transform([&](i64 area) {
        // Twice the area is twice the points inside and those on the sides, less 2.
        const i64 boundary = std::ranges::fold_left(sides(polygon), i64{0}, [](i64 sum, const auto& side) { return sum + std::gcd(side.second.x - side.first.x, side.second.y - side.first.y); });
        return LatticePoints{.inside = (std::abs(area) - boundary) / 2 + 1, .boundary = boundary};
    });
}

}  // namespace nimblecas::geometry
