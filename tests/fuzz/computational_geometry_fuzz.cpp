// Fuzz tests for nimblecas.computational_geometry (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Points on small grids, where equal points, lines and circles are frequent, and points far apart.

import std;
import nimblecas.core;
import nimblecas.computational_geometry;
import nimblecas.computational_geometry.place;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::geometry;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;
using Points = std::vector<Point>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(i64 n) -> BigRational { return BigRational::from_int(n); }
auto big(i64 x) -> BigInt { return BigInt::from_i64(x); }
// The numbers in pairs; `wide` spreads them over all of the plane that is allowed.
auto points_of(const Numbers& raw, i64 wide) -> Points {
    Points out;
    const i64 unit = wide == 0 ? 1 : (i64{1} << 29) / 8;
    for (std::size_t i = 0; i + 1 < raw.size(); i += 2) {
        const auto at = [&](i64 r) { return (r % 9 - 4) * unit * (wide == 0 ? 1 : 2) + (wide == 2 ? (r / 9 % 7 - 3) * (r % 9 == 0 || r % 9 == 8 ? 0 : 1) : 0); };
        out.push_back({at(raw[i]), at(raw.at(i + 1))});
    }
    return out;
}
auto distinct(const Points& all) -> Points {
    Points out;
    for (const Point p : all) {
        if (!std::ranges::contains(out, p)) {
            out.push_back(p);
        }
    }
    return out;
}
auto turn(Point a, Point b, Point c) -> int { return *orientation(a, b, c); }
auto square_of(Point a, Point b) -> std::uint64_t { return static_cast<std::uint64_t>((a.x - b.x) * (a.x - b.x) + (a.y - b.y) * (a.y - b.y)); }
auto exact_square(const ExactPoint& a, Point b) -> BigRational {
    const BigRational x = a.x.subtract(q(b.x));
    const BigRational y = a.y.subtract(q(b.y));
    return x.multiply(x).add(y.multiply(y));
}

auto signs(const Numbers& raw, i64 wide) -> fuzz::Verdict {
    const Points p = points_of(raw, wide);
    const auto product = [&](std::size_t a, std::size_t b, std::size_t c) { return big(p[b].x - p[a].x) * big(p[c].y - p[a].y) - big(p[b].y - p[a].y) * big(p[c].x - p[a].x); };
    const BigInt t = product(0, 1, 2);
    if (turn(p[0], p[1], p[2]) != t.sign()) {
        return "orientation";
    }
    if (t.is_zero()) {
        return holds(!in_circle(p[0], p[1], p[2], p[3]), "a line");
    }
    // The centre from two equations, and the distances from it.
    const auto length = [&](std::size_t i) { return big(p[i].x) * big(p[i].x) + big(p[i].y) * big(p[i].y); };
    const BigInt u = length(1) - length(0);
    const BigInt v = length(2) - length(0);
    const BigInt twice = big(2) * t;
    const ExactPoint c{.x = *BigRational::make(u * big(p[2].y - p[0].y) - v * big(p[1].y - p[0].y), twice), .y = *BigRational::make(v * big(p[1].x - p[0].x) - u * big(p[2].x - p[0].x), twice)};
    if (exact_square(c, p[0]) != exact_square(c, p[1]) || exact_square(c, p[0]) != exact_square(c, p[2])) {
        return "the test itself";
    }
    const auto order = exact_square(c, p[0]) <=> exact_square(c, p[3]);
    return holds(*in_circle(p[0], p[1], p[2], p[3]) == (order > 0 ? 1 : order < 0 ? -1 : 0), "in_circle");
}
// By the parameters of the common point.
auto segments(const Numbers& raw) -> fuzz::Verdict {
    const Points p = points_of(raw, 0);
    // All points of both with a denominator that is enough: |cross| <= 128.
    const i64 dx = p[1].x - p[0].x;
    const i64 dy = p[1].y - p[0].y;
    const i64 ex = p[3].x - p[2].x;
    const i64 ey = p[3].y - p[2].y;
    const i64 cross = dx * ey - dy * ex;
    const i64 fx = p[2].x - p[0].x;
    const i64 fy = p[2].y - p[0].y;
    bool want = false;
    if (cross != 0) {
        const i64 s = (fx * ey - fy * ex) * (cross > 0 ? 1 : -1);
        const i64 t = (fx * dy - fy * dx) * (cross > 0 ? 1 : -1);
        want = s >= 0 && t >= 0 && s <= std::abs(cross) && t <= std::abs(cross);
    } else {
        // Parallel, or a point: a common end, or an end inside of the other.
        const auto on = [](Point a, Point b, Point c) { return (b.x - a.x) * (c.y - a.y) == (b.y - a.y) * (c.x - a.x) && (c.x - a.x) * (c.x - b.x) <= 0 && (c.y - a.y) * (c.y - b.y) <= 0; };
        want = on(p[0], p[1], p[2]) || on(p[0], p[1], p[3]) || on(p[2], p[3], p[0]) || on(p[2], p[3], p[1]);
    }
    return holds(segments_meet(p[0], p[1], p[2], p[3]) == want && segments_meet(p[3], p[2], p[0], p[1]) == want, "segments");
}
auto hull(const Numbers& raw, i64 wide) -> fuzz::Verdict {
    const Points p = points_of(raw, wide);
    const auto h = convex_hull(p);
    const Points different = distinct(p);
    const auto point = [&](std::size_t i) { return p.at(h->at(i % h->size())); };
    if (h->size() < 3) {
        const bool line = std::ranges::all_of(p, [&](Point x) { return turn(point(0), point(1), x) == 0 && std::min(point(0), point(1)) <= x && x <= std::max(point(0), point(1)); });
        return holds(h->size() == std::min<std::size_t>(different.size(), 2) && line, "line");
    }
    for (std::size_t i = 0; i < h->size(); ++i) {
        if (turn(point(i), point(i + 1), point(i + 2)) != 1 || std::ranges::any_of(p, [&](Point x) { return turn(point(i), point(i + 1), x) < 0; })) {
            return "corner";
        }
    }
    return holds(point(0) == std::ranges::min(p) && std::ranges::all_of(*h, [&](std::size_t i) { return static_cast<std::size_t>(std::ranges::find(p, p[i]) - p.begin()) == i; }) && std::set<std::size_t>(h->begin(), h->end()).size() == h->size(), "names");
}
auto pairs(const Numbers& raw, i64 wide) -> fuzz::Verdict {
    const Points p = points_of(raw, wide);
    if (p.size() < 2) {
        return holds(!closest_pair(p) && !farthest_pair(p), "no pair");
    }
    std::uint64_t least = std::numeric_limits<std::uint64_t>::max();
    std::uint64_t most = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            least = std::min(least, square_of(p[i], p[j]));
            most = std::max(most, square_of(p[i], p[j]));
        }
    }
    const auto good = [&](const PointPair& x, std::uint64_t d) { return x.first < x.second && x.second < p.size() && x.squared_distance == d && square_of(p[x.first], p[x.second]) == d; };
    return holds(good(*closest_pair(p), least) && good(*farthest_pair(p), most), "pairs");
}
auto delaunay(const Numbers& raw, i64 wide) -> fuzz::Verdict {
    const Points all = points_of(raw, wide);
    const Points p = distinct(all);
    if (p.size() != all.size() && (delaunay_triangulation(all) || voronoi_edges(all))) {
        return "equal points";
    }
    const auto got = delaunay_triangulation(p);
    const auto h = convex_hull(p);
    BigInt area = big(0);
    std::set<std::size_t> used;
    std::map<std::pair<std::size_t, std::size_t>, std::size_t> sides;
    for (const auto& [a, b, c] : *got) {
        if (turn(p[a], p[b], p[c]) != 1 || a > b || a > c || std::ranges::any_of(p, [&](Point x) { return *in_circle(p[a], p[b], p[c], x) > 0; })) {
            return "not empty";
        }
        area = area + big(*twice_area(Points{p[a], p[b], p[c]}));
        used.insert({a, b, c});
        for (const auto& side : {std::pair{a, b}, std::pair{b, c}, std::pair{c, a}}) {
            if (++sides[side] > 1) {
                return "a side twice";
            }
        }
    }
    if (h->size() < 3) {
        return holds(got->empty(), "a line");
    }
    Points corners;
    std::ranges::for_each(*h, [&](std::size_t i) { corners.push_back(p[i]); });
    return holds(area == big(*twice_area(corners)) && used.size() == p.size() && std::ranges::is_sorted(*got), "it does not fill the hull");
}
auto voronoi(const Numbers& raw, i64 wide) -> fuzz::Verdict {
    const Points p = distinct(points_of(raw, wide));
    const auto edges = voronoi_edges(p);
    std::set<std::pair<std::size_t, std::size_t>> found;
    for (const VoronoiEdge& e : *edges) {
        const Point a = p.at(e.first);
        const Point b = p.at(e.second);
        found.emplace(e.first, e.second);
        for (const auto& end : {e.left, e.right}) {
            // The end is as far from both, and nothing is nearer.
            if (end && (exact_square(*end, a) != exact_square(*end, b) || std::ranges::any_of(p, [&](Point x) { return exact_square(*end, x) < exact_square(*end, a); }))) {
                return "an end";
            }
        }
        if (e.first >= e.second || (e.left && e.left == e.right)) {
            return "form";
        }
        if (e.left && e.right) {
            // From right to left is the way from first to second, turned to the left.
            const BigRational way = e.left->x.subtract(e.right->x).multiply(q(-(b.y - a.y))).add(e.left->y.subtract(e.right->y).multiply(q(b.x - a.x)));
            if (way.sign() <= 0) {
                return "sides";
            }
        }
    }
    // Two regions touch if a part of the middle line has both as the nearest: with m + t d on it, each
    // other point gives a bound for t.
    for (std::size_t i = 0; i < p.size(); ++i) {
        for (std::size_t j = i + 1; j < p.size(); ++j) {
            std::optional<BigRational> low;
            std::optional<BigRational> high;
            bool open = true;
            const Point d{-(p[j].y - p[i].y), p[j].x - p[i].x};
            for (std::size_t k = 0; k < p.size(); ++k) {
                if (k == i || k == j) {
                    continue;
                }
                // |c - p_k|^2 >= |c - p_i|^2 for 2c = p_i + p_j + 2 t d.
                const Point w{p[k].x - p[i].x, p[k].y - p[i].y};
                const BigInt slope = big(2) * (big(w.x) * big(d.x) + big(w.y) * big(d.y));
                const BigInt room = big(w.x) * big(p[k].x - p[j].x) + big(w.y) * big(p[k].y - p[j].y);
                if (slope.is_zero()) {
                    open = open && room.sign() >= 0;
                    continue;
                }
                const BigRational t = *BigRational::make(room, slope);
                if (slope.sign() > 0) {
                    high = high ? std::min(*high, t) : t;
                } else {
                    low = low ? std::max(*low, t) : t;
                }
            }
            open = open && (!low || !high || *low < *high);
            if (open != found.contains({i, j})) {
                return std::format("the edge of {} and {}", i, j);
            }
            const auto e = std::ranges::find_if(*edges, [&](const VoronoiEdge& x) { return x.first == i && x.second == j; });
            if (open && (e->left.has_value() != high.has_value() || e->right.has_value() != low.has_value())) {
                return "how far";
            }
        }
    }
    return holds(std::ranges::is_sorted(*edges, {}, [](const VoronoiEdge& e) { return std::pair{e.first, e.second}; }), "order");
}

// ---- Polygons ----

auto simple(const Points& p) -> bool {
    const std::size_t n = p.size();
    const auto at = [&](std::size_t i) { return p.at(i % n); };
    for (std::size_t i = 0; i < n; ++i) {
        if (turn(at(i), at(i + 1), at(i + 2)) == 0) {
            return false;
        }
        for (std::size_t j = 0; j < n; ++j) {
            if (j != i && j != (i + 1) % n && i != (j + 1) % n && *segments_meet(at(i), at(i + 1), at(j), at(j + 1))) {
                return false;
            }
        }
    }
    return true;
}
auto check_polygon(const Points& p) -> fuzz::Verdict {
    if (p.size() < 3) {
        return holds(!is_simple_polygon(p) && !twice_area(p) && !locate(p, {0, 0}) && !triangulate_polygon(p) && !count_lattice_points(p), "too few");
    }
    const bool good = simple(p);
    BigInt area = big(0);
    for (std::size_t i = 0; i < p.size(); ++i) {
        const Point b = p.at((i + 1) % p.size());
        area = area + big(p[i].x) * big(b.y) - big(p[i].y) * big(b.x);
    }
    if (is_simple_polygon(p) != good || big(*twice_area(p)) != area) {
        return "simple or area";
    }
    const auto triangles = triangulate_polygon(p);
    const auto lattice = count_lattice_points(p);
    if (!good) {
        return holds(!triangles && !lattice, "accepted");
    }
    BigInt sum = big(0);
    for (const auto& [a, b, c] : *triangles) {
        const i64 part = *twice_area(Points{p[a], p[b], p[c]});
        if (part <= 0 || a > b || a > c) {
            return "a triangle";
        }
        sum = sum + big(part);
    }
    if (triangles->size() + 2 != p.size() || sum != (area.sign() < 0 ? big(0) - area : area)) {
        return "triangles";
    }
    // Where each point of the grid is: in some triangle, or on a side.
    LatticePoints count;
    for (i64 x = -4; x <= 4; ++x) {
        for (i64 y = -4; y <= 4; ++y) {
            const Point c{x, y};
            bool side = false;
            for (std::size_t i = 0; i < p.size(); ++i) {
                side = side || *segments_meet(p[i], p.at((i + 1) % p.size()), c, c);
            }
            const bool in = std::ranges::any_of(*triangles, [&](const Triangle& t) { return turn(p[t[0]], p[t[1]], c) >= 0 && turn(p[t[1]], p[t[2]], c) >= 0 && turn(p[t[2]], p[t[0]], c) >= 0; });
            count.boundary += side ? 1 : 0;
            count.inside += in && !side ? 1 : 0;
            if (locate(p, c) != (side ? Place::boundary : in ? Place::inside : Place::outside)) {
                return "locate";
            }
        }
    }
    return holds(*lattice == count, "lattice points");
}
auto any_polygon(const Numbers& raw) -> fuzz::Verdict { return check_polygon(points_of(raw, 0)); }
// Points round a centre in the order of their directions make a simple polygon, if no two agree.
auto star(const Numbers& raw, i64 back) -> fuzz::Verdict {
    Points p = distinct(points_of(raw, 0));
    std::erase(p, Point{0, 0});
    const auto upper = [](Point a) { return a.y > 0 || (a.y == 0 && a.x > 0); };
    std::ranges::sort(p, [&](Point a, Point b) { return upper(a) != upper(b) ? upper(a) : a.x * b.y - a.y * b.x != 0 ? a.x * b.y - a.y * b.x > 0 : square_of(a, {}) < square_of(b, {}); });
    const auto same = std::ranges::unique(p, [&](Point a, Point b) { return upper(a) == upper(b) && a.x * b.y == a.y * b.x; });
    p.erase(same.begin(), same.end());
    if (back != 0) {
        std::ranges::reverse(p);
    }
    return check_polygon(p);
}
auto winding(const Numbers& raw, i64 x, i64 y) -> fuzz::Verdict {
    // Any closed line: how often it crosses a way that meets no corner, from (x, y) just below the row.
    const Points p = points_of(raw, 0);
    const Point c{x, y};
    if (p.size() < 3) {
        return fuzz::skip();
    }
    bool side = false;
    bool inside = false;
    for (std::size_t i = 0; i < p.size(); ++i) {
        Point a = p[i];
        Point b = p.at((i + 1) % p.size());
        side = side || *segments_meet(a, b, c, c);
        if (a.y > b.y) {
            std::swap(a, b);
        }
        // The line y = c.y + 1/2 of the shifted figure is met by sides from at most c.y to above it.
        inside = (a.y <= c.y && b.y > c.y && turn(a, b, c) > 0) != inside;
    }
    return holds(locate(p, c) == (side ? Place::boundary : inside ? Place::inside : Place::outside), "winding");
}
auto many(const Numbers& raw, i64 factor, i64 rows) -> fuzz::Verdict {
    // Hundreds of points: against the plain search for pairs, and by the number of triangles (Euler).
    Points p;
    for (i64 k = 0; k < 300; ++k) {
        const auto i = static_cast<std::size_t>(k) % raw.size();
        p.push_back({(k * factor + raw[i] * k) % 1009, (k * k * 31 + raw[i]) % rows});
    }
    p = distinct(p);
    std::uint64_t least = std::numeric_limits<std::uint64_t>::max();
    std::uint64_t most = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            least = std::min(least, square_of(p[i], p[j]));
            most = std::max(most, square_of(p[i], p[j]));
        }
    }
    const auto h = convex_hull(p);
    const auto triangles = delaunay_triangulation(p);
    const auto border = static_cast<std::size_t>(std::ranges::count_if(p, [&](Point x) {
        return std::ranges::any_of(std::views::iota(std::size_t{0}, h->size()), [&](std::size_t i) { return *segments_meet(p[h->at(i)], p.at(h->at((i + 1) % h->size())), x, x); });
    }));
    return holds(closest_pair(p)->squared_distance == least && farthest_pair(p)->squared_distance == most && (h->size() < 3 || triangles->size() == 2 * p.size() - 2 - border), "many points");
}
auto any_size(i64 a, i64 b, i64 c) -> fuzz::Verdict {
    const Points p{{a, b}, {b, c}, {c, a}, {a, a}};
    const bool good = std::ranges::all_of(std::array{a, b, c}, [](i64 x) { return x >= -(i64{1} << 29) && x <= i64{1} << 29; });
    const bool ok = std::ranges::max({orientation(p[0], p[1], p[2]).has_value(), segments_meet(p[0], p[1], p[2], p[3]).has_value(), convex_hull(p).has_value(), closest_pair(p).has_value(), farthest_pair(p).has_value(), is_simple_polygon(p).has_value(), twice_area(p).has_value(), locate(p, p[1]).has_value()});
    const bool least = std::ranges::min({orientation(p[0], p[1], p[2]).has_value(), segments_meet(p[0], p[1], p[2], p[3]).has_value(), convex_hull(p).has_value(), closest_pair(p).has_value(), farthest_pair(p).has_value(), is_simple_polygon(p).has_value(), twice_area(p).has_value(), locate(p, p[1]).has_value()});
    if (ok != good || least != good) {
        return "limits";
    }
    if (!good) {
        return holds(!in_circle(p[0], p[1], p[2], p[3]) && !delaunay_triangulation(p) && !voronoi_edges(p) && !triangulate_polygon(p) && !count_lattice_points(p), "too far");
    }
    (void)in_circle(p[0], p[1], p[2], p[3]);
    (void)delaunay_triangulation(p);
    (void)voronoi_edges(p);
    (void)triangulate_polygon(p);
    (void)count_lattice_points(p);
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto numbers = [](std::size_t least, std::size_t most) { return fuzz::vectors_of(fuzz::integers(0, 62), least, most); };
    const auto wide = fuzz::integers(0, 2);
    const auto far = fuzz::mixed(fuzz::mixed(fuzz::integers(-9, 9), fuzz::integers(-(i64{1} << 29) - 1, (i64{1} << 29) + 1), 0.5), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.1);
    return fuzz::Suite("fuzz: nimblecas.computational_geometry", 500)
        .function("orientation", signs, numbers(8, 8), wide)
        .function("in_circle", signs, numbers(8, 8), wide)
        .function("segments_meet", segments, numbers(8, 8))
        .function("convex_hull", hull, numbers(0, 24), wide)
        .function("closest_pair", pairs, numbers(0, 24), wide)
        .function("farthest_pair", pairs, numbers(0, 16), wide)
        .function("delaunay_triangulation", delaunay, numbers(0, 40), wide)
        .function("voronoi_edges", voronoi, numbers(0, 14), wide)
        .function("is_simple_polygon", any_polygon, numbers(0, 12))
        .function("twice_area", any_polygon, numbers(6, 8))
        .function("triangulate_polygon", star, numbers(6, 40), fuzz::integers(0, 1))
        .function("count_lattice_points", star, numbers(6, 16), fuzz::integers(0, 1))
        .function("locate", winding, numbers(6, 20), fuzz::integers(-5, 5), fuzz::integers(-5, 5))
        .law("many", many, numbers(1, 40), fuzz::integers(1, 999), fuzz::integers(1, 999))
        .law("any_size", any_size, far, far, far)
        .run();
}
