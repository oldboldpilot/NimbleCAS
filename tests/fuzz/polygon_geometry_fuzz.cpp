// Fuzz tests for nimblecas.polygon_geometry (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// For integer corners nimblecas.computational_geometry is an independent implementation of the area, of
// being simple and of the place of a point, and gives triangles whose moments are added up.

import std;
import nimblecas.core;
import nimblecas.polygon_geometry;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.computational_geometry;
import nimblecas.computational_geometry.place;
import nimblecas.plane_geometry;
import nimblecas.root_sums;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::geometry;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;
using Points = std::vector<PlanePoint>;
using Grid = std::vector<Point>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(i64 n, i64 d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(i64 n) -> RootSum { return RootSum::from_int(n); }
auto grid_of(const Numbers& raw) -> Grid {
    Grid out;
    for (std::size_t i = 0; i + 1 < raw.size(); i += 2) {
        out.push_back({raw[i] % 9 - 4, raw.at(i + 1) % 9 - 4});
    }
    return out;
}
// Corners in the order of their directions from the origin: a simple polygon if it goes round it.
auto star_of(const Numbers& raw) -> Grid {
    Grid p = grid_of(raw);
    std::erase(p, Point{0, 0});
    const auto upper = [](Point a) { return a.y > 0 || (a.y == 0 && a.x > 0); };
    const auto turn = [](Point a, Point b) { return a.x * b.y - a.y * b.x; };
    std::ranges::sort(p, [&](Point a, Point b) { return upper(a) != upper(b) ? upper(a) : turn(a, b) != 0 ? turn(a, b) > 0 : a < b; });
    const auto same = std::ranges::unique(p, [&](Point a, Point b) { return upper(a) == upper(b) && turn(a, b) == 0; });
    p.erase(same.begin(), same.end());
    return p;
}
auto exact(const Grid& p) -> Points {
    Points out;
    std::ranges::transform(p, std::back_inserter(out), [](Point a) { return plane_point(q(a.x), q(a.y)); });
    return out;
}
constexpr auto kDomain = std::unexpected(MathError::domain_error);

auto shape(const Grid& grid) -> fuzz::Verdict {
    const Points p = exact(grid);
    if (p.size() < 3) {
        return holds(is_simple_outline(p) == kDomain && is_convex_outline(p) == kDomain && polygon_area(p) == kDomain && polygon_perimeter(p) == kDomain && polygon_centroid(p) == kDomain && tidy_outline(p) == kDomain && inner_angles(p) == kDomain && winding_counts(p, {}) == kDomain && polygon_moment(p, 0, 0) == kDomain && second_moments(p, {}) == kDomain, "too few corners");
    }
    const auto simple = is_simple_polygon(grid);
    const auto area = polygon_area(p);
    if (!simple || !area) { return "is_simple_polygon or polygon_area gives an error"; }
    if (is_simple_outline(p) != *simple) {
        return "simple, or the area";
    }
    const auto twice_area_result = twice_area(grid);
    if (!twice_area_result) { return "twice_area gives an error"; }
    if (area->scale(q(2)) != z(*twice_area_result)) {
        return "simple, or the area";
    }
    const auto convex_hull_result = convex_hull(grid);
    if (!convex_hull_result) { return "convex_hull gives an error"; }
    const std::size_t hull = convex_hull_result->size();
    if (is_convex_outline(p) != (*simple && hull == p.size())) {
        return "convex";
    }
    double length = 0;
    for (std::size_t i = 0; i < grid.size(); ++i) {
        const Point a = grid[i];
        const Point b = grid.at((i + 1) % grid.size());
        length += std::hypot(static_cast<double>(a.x - b.x), static_cast<double>(a.y - b.y));
    }
    const auto polygon_perimeter_result = polygon_perimeter(p).and_then([&](const auto& value) { return value.approximate(); });
    if (!polygon_perimeter_result) { return "polygon_perimeter gives an error"; }
    if (std::abs(*polygon_perimeter_result - length) > 1e-12 * length) {
        return "perimeter";
    }
    const auto angles = inner_angles(p);
    if (angles.has_value() != *simple) {
        return "angles of a polygon that crosses itself";
    }
    if (*simple) {
        // Their sum is n - 2 half turns.
        double sum = 0;
        for (const PlaneAngle& v : *angles) {
            const auto angle_in_radians_result = angle_in_radians(v);
            if (!angle_in_radians_result) { return "angle_in_radians gives an error"; }
            sum += *angle_in_radians_result;
        }
        if (std::abs(sum - std::numbers::pi * static_cast<double>(p.size() - 2)) > 1e-11) {
            return "sum of the angles";
        }
    }
    const auto tidy = tidy_outline(p);
    if (area->is_zero()) {
        return holds(tidy == kDomain && polygon_centroid(p) == kDomain && polygon_moment(p, 1, 0) == kDomain && second_moments(p, {}) == kDomain, "no area");
    }
    const RootSum positive = area->sign() > 0 ? *area : -*area;
    return holds(polygon_area(*tidy) == positive && tidy_outline(*tidy) == *tidy && polygon_centroid(*tidy) == polygon_centroid(p) && polygon_moment(p, 0, 0) == positive && std::ranges::all_of(*tidy, [&](const PlanePoint& c) { return std::ranges::contains(p, c); }), "tidy");
}
auto any_shape(const Numbers& raw) -> fuzz::Verdict { return shape(grid_of(raw)); }
auto star_shape(const Numbers& raw) -> fuzz::Verdict { return shape(star_of(raw)); }
auto tidied(const Numbers& raw) -> fuzz::Verdict {
    // The middles of the sides and a repeated corner do not matter for a simple polygon.
    const Grid grid = star_of(raw);
    if (grid.size() < 3) {
        return fuzz::skip();
    }
    const auto is_simple_polygon_result = is_simple_polygon(grid);
    if (!is_simple_polygon_result) { return "is_simple_polygon gives an error"; }
    if (!*is_simple_polygon_result) {
        return fuzz::skip();
    }
    const Points p = exact(grid);
    Points more;
    for (std::size_t i = 0; i < p.size(); ++i) {
        more.push_back(p[i]);
        more.push_back(midpoint(p[i], p.at((i + 1) % p.size())));
        more.push_back(more.back());
    }
    return tidy_outline(p).transform([&](const auto& value) -> fuzz::Verdict { return holds(tidy_outline(more) == tidy_outline(p) && value.size() == p.size() && value.front() == *std::ranges::min_element(p, [](const PlanePoint& a, const PlanePoint& b) { return a.x < b.x || (a.x == b.x && a.y < b.y); }), "tidied"); }).value_or(fuzz::Verdict{"tidy_outline gives an error"});
}
auto winding(const Numbers& raw, i64 x, i64 y) -> fuzz::Verdict {
    const Grid grid = grid_of(raw);
    const Points p = exact(grid);
    const PlanePoint c = plane_point(q(x), q(y));
    const auto place = locate(grid, {x, y});
    if (!place) { return "locate gives an error"; }
    const auto counts = winding_counts(p, c);
    if (*place == Place::boundary) {
        return holds(counts == kDomain, "on a side");
    }
    double angle = 0;
    for (std::size_t i = 0; i < grid.size(); ++i) {
        const Point a = grid[i];
        const Point b = grid.at((i + 1) % grid.size());
        angle += std::atan2(static_cast<double>((a.x - x) * (b.y - y) - (a.y - y) * (b.x - x)), static_cast<double>((a.x - x) * (b.x - x) + (a.y - y) * (b.y - y)));
    }
    return holds(counts && counts->turns == std::llround(angle / (2 * std::numbers::pi)) && (counts->crossings % 2 == 1) == (*place == Place::inside), "winding");
}
// The integral over a triangle from the values at the middles of its sides: exact up to degree 2.
auto triangle_integral(const Points& t, const auto& f) -> RootSum {
    return polygon_area(t).transform([&](const RootSum& area) -> RootSum {
        return (f(midpoint(t[0], t[1])) + f(midpoint(t[1], t[2])) + f(midpoint(t[2], t[0]))) * area.scale(q(1, 3));
    }).value_or(RootSum::from_int(-987654321));
}
auto moments(const Numbers& raw, i64 a, i64 b, i64 m, i64 n) -> fuzz::Verdict {
    const Grid grid = star_of(raw);
    if (grid.size() < 3) {
        return fuzz::skip();
    }
    const auto is_simple_polygon_result = is_simple_polygon(grid);
    if (!is_simple_polygon_result) { return "is_simple_polygon gives an error"; }
    if (!*is_simple_polygon_result) {
        return fuzz::skip();
    }
    const Points p = exact(grid);
    const PlanePoint c = plane_point(q(a, 2), q(b, 3));
    std::array<RootSum, 5> sums;  // x, y, and the second moments about c
    const auto triangulate_polygon_result = triangulate_polygon(grid);
    if (!triangulate_polygon_result) { return "triangulate_polygon gives an error"; }
    for (const Triangle& corners : *triangulate_polygon_result) {
        const Points t{p[corners[0]], p[corners[1]], p[corners[2]]};
        sums[0] = sums[0] + triangle_integral(t, [](const PlanePoint& v) { return v.x; });
        sums[1] = sums[1] + triangle_integral(t, [](const PlanePoint& v) { return v.y; });
        sums[2] = sums[2] + triangle_integral(t, [&](const PlanePoint& v) { return (v.y - c.y) * (v.y - c.y); });
        sums[3] = sums[3] + triangle_integral(t, [&](const PlanePoint& v) { return (v.x - c.x) * (v.x - c.x); });
        sums[4] = sums[4] + triangle_integral(t, [&](const PlanePoint& v) { return (v.x - c.x) * (v.y - c.y); });
    }
    const auto area = polygon_moment(p, 0, 0);
    const auto centroid = polygon_centroid(p);
    if (!area || !centroid) { return "polygon_moment or polygon_centroid gives an error"; }
    if (centroid->x * *area != sums[0] || centroid->y * *area != sums[1] || polygon_moment(p, 1, 0) != sums[0] || second_moments(p, c) != SecondMoments{.about_x = sums[2], .about_y = sums[3], .product = sums[4]}) {
        return "centroid or second moments";
    }
    // For any degree: the map (x, y) -> (x + y, 2 y) doubles areas, and (x + y)^m expands.
    const auto i = static_cast<std::size_t>(m);
    const auto j = static_cast<std::size_t>(n);
    Points image;
    std::ranges::transform(p, std::back_inserter(image), [](const PlanePoint& v) { return PlanePoint{.x = v.x + v.y, .y = v.y + v.y}; });
    RootSum want;
    i64 choose = 1;
    for (std::size_t k = 0; k <= i; ++k) {
        const auto polygon_moment_result = polygon_moment(p, i - k, j + k);
        if (!polygon_moment_result) { return "polygon_moment gives an error"; }
        want = want + polygon_moment_result->scale(q(choose));
        choose = choose * static_cast<i64>(i - k) / static_cast<i64>(k + 1);
    }
    return holds(polygon_moment(image, i, j) == want.scale(q(i64{2} << j)), "moments of an image");
}
auto regular(i64 n, i64 x, i64 y, i64 u, i64 v) -> fuzz::Verdict {
    const PlanePoint centre = plane_point(q(x), q(y));
    const PlanePoint corner = plane_point(q(u), q(v));
    const auto p = regular_outline(centre, corner, static_cast<std::size_t>(n));
    if (n < 3 || centre == corner) {
        return holds(p == kDomain, "no polygon");
    }
    if (24 % n != 0) {
        return holds(p == std::unexpected(MathError::not_implemented), "other numbers");
    }
    const RootSum side = squared_distance(p->at(0), p->at(1));
    for (std::size_t i = 0; i < p->size(); ++i) {
        if (squared_distance(p->at(i), centre) != squared_distance(centre, corner) || squared_distance(p->at(i), p->at((i + 1) % p->size())) != side) {
            return "a side or a radius";
        }
    }
    return polygon_area(*p).transform([&](const auto& value) -> fuzz::Verdict { return holds(p->front() == corner && p->size() == static_cast<std::size_t>(n) && is_convex_outline(*p) == true && value.sign() > 0, "regular"); }).value_or(fuzz::Verdict{"polygon_area gives an error"});
}
auto enclosing(const Numbers& raw, i64 roots) -> fuzz::Verdict {
    Points p = exact(grid_of(raw));
    if (roots == 0 && !p.empty()) {
        const auto root_of_result = RootSum::root_of(q(2));
        if (!root_of_result) { return "root_of gives an error"; }
        p.front().x = p.front().x + *root_of_result;
    }
    const auto k = smallest_circle(p);
    const auto box = plane_bounds(p);
    if (p.empty()) {
        return holds(k == kDomain && box == kDomain, "no points");
    }
    // The least circle is the one that holds all points and whose points on it are not all on one side
    // of a line through the centre: some two are opposite, or some three have the centre inside.
    Points on;
    for (const PlanePoint& a : p) {
        const auto power_of_point_result = power_of_point(*k, a);
        if (!power_of_point_result) { return "power_of_point gives an error"; }
        const auto power = power_of_point_result->sign();
        if (power > 0 || a.x < box->low.x || a.y < box->low.y || a.x > box->high.x || a.y > box->high.y) {
            return "a point outside";
        }
        if (power == 0) {
            on.push_back(a);
        }
    }
    bool least = k->squared_radius.is_zero() && !on.empty();
    for (const PlanePoint& a : on) {
        for (const PlanePoint& b : on) {
            least = least || midpoint(a, b) == k->centre;
            for (const PlanePoint& c : on) {
                least = least || (turn_of(a, b, k->centre) > 0 && turn_of(b, c, k->centre) > 0 && turn_of(c, a, k->centre) > 0);
            }
        }
    }
    // Each side of the rectangle has a point on it.
    const auto some = [&](const auto& test) { return std::ranges::any_of(p, test); };
    const bool tight = some([&](const PlanePoint& a) { return a.x == box->low.x; }) && some([&](const PlanePoint& a) { return a.y == box->low.y; }) && some([&](const PlanePoint& a) { return a.x == box->high.x; }) && some([&](const PlanePoint& a) { return a.y == box->high.y; });
    return holds(least && tight, "not the least");
}

}  // namespace

auto main() -> int {
    const auto numbers = [](std::size_t least, std::size_t most) { return fuzz::vectors_of(fuzz::integers(0, 80), least, most); };
    const auto small = fuzz::integers(-5, 5);
    const auto degree = fuzz::integers(0, 5);
    return fuzz::Suite("fuzz: nimblecas.polygon_geometry", 200)
        .function("is_simple_outline", any_shape, numbers(0, 16))
        .function("is_convex_outline", star_shape, numbers(6, 14))
        .function("polygon_area", any_shape, numbers(6, 16))
        .function("polygon_perimeter", any_shape, numbers(6, 12))
        .function("inner_angles", star_shape, numbers(6, 24))
        .function("tidy_outline", tidied, numbers(8, 24))
        .function("winding_counts", winding, numbers(6, 24), small, small)
        .function("polygon_centroid", moments, numbers(8, 20), small, small, degree, degree)
        .function("polygon_moment", moments, numbers(8, 20), small, small, degree, degree)
        .function("second_moments", moments, numbers(8, 20), small, small, degree, degree)
        .function("regular_outline", regular, fuzz::integers(0, 25), small, small, small, small)
        .function("plane_bounds", enclosing, numbers(0, 24), fuzz::integers(0, 3))
        .function("smallest_circle", enclosing, numbers(0, 24), fuzz::integers(0, 3))
        .run();
}
