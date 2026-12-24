// Fuzz tests for nimblecas.polyhedra (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Hulls of few points of a small grid, where many are on one plane, and prisms and pyramids over simple
// polygons, whose measures, places and angles are known from nimblecas.polygon_geometry.

import std;
import nimblecas.core;
import nimblecas.polyhedra;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.computational_geometry;
import nimblecas.computational_geometry.place;
import nimblecas.plane_geometry;
import nimblecas.polygon_geometry;
import nimblecas.root_sums;
import nimblecas.space_geometry;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::geometry;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(i64 n, i64 d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(i64 n, i64 d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);

auto space(const Numbers& raw) -> std::vector<SpacePoint> {
    std::vector<SpacePoint> out;
    for (const i64 n : raw) {
        out.push_back(space_point(q(n % 5 - 2), q(n / 5 % 5 - 2), q(n / 25 - 2)));
    }
    return out;
}
// Corners in the order of their directions from the origin, or nothing if it is not simple.
auto star(const Numbers& raw) -> std::vector<PlanePoint> {
    std::vector<Point> p;
    for (const i64 n : raw) {
        p.push_back({n % 9 - 4, n / 9 - 4});
    }
    std::erase(p, Point{0, 0});
    const auto upper = [](Point a) { return a.y > 0 || (a.y == 0 && a.x > 0); };
    const auto turn = [](Point a, Point b) { return a.x * b.y - a.y * b.x; };
    std::ranges::sort(p, [&](Point a, Point b) { return upper(a) != upper(b) ? upper(a) : turn(a, b) != 0 ? turn(a, b) > 0 : a < b; });
    const auto same = std::ranges::unique(p, [&](Point a, Point b) { return upper(a) == upper(b) && turn(a, b) == 0; });
    p.erase(same.begin(), same.end());
    std::vector<PlanePoint> out;
    if (p.size() >= 3 && is_simple_polygon(p).value_or(false)) {
        std::ranges::transform(p, std::back_inserter(out), [](Point a) { return plane_point(q(a.x), q(a.y)); });
    }
    return out;
}
auto centre_of(const Polyhedron& p) -> SpacePoint {
    SpacePoint sum;
    for (const SpacePoint& c : p.corners) {
        sum = {.x = sum.x + c.x, .y = sum.y + c.y, .z = sum.z + c.z};
    }
    return space_point_between({}, sum, z(1, static_cast<i64>(p.corners.size())));
}
// Where a point is for a convex polyhedron: on which side of the faces.
auto side_in(const Polyhedron& p, const SpacePoint& at) -> Place {
    int most = -1;
    for (const auto& face : p.faces) {
        most = std::max(most, plane_through(p.corners.at(face.at(0)), p.corners.at(face.at(1)), p.corners.at(face.at(2))).and_then([&](const auto& value) { return side_of_plane(value, at); }).value_or(std::numeric_limits<int>::max()));
    }
    return most < 0 ? Place::inside : most == 0 ? Place::boundary : Place::outside;
}

auto hull(const Numbers& raw, i64 probe) -> fuzz::Verdict {
    const auto points = space(raw);
    const auto p = convex_polyhedron(points);
    if (on_one_plane(points)) {
        return holds(p == kDomain, "points on a plane");
    }
    // A convex polyhedron with corners from the points that holds them all is their hull.
    if (!p || is_convex_polyhedron(*p) != true || !std::ranges::all_of(p->corners, [&](const SpacePoint& c) { return std::ranges::contains(points, c); }) || !std::ranges::all_of(points, [&](const SpacePoint& c) { return side_in(*p, c) != Place::outside; })) {
        return "hull";
    }
    const auto edges = polyhedron_edges(*p);
    if (!edges) { return "polyhedron_edges gives an error"; }
    if (p->corners.size() + p->faces.size() != edges->size() + 2) {
        return "Euler";
    }
    const auto polyhedron_volume_result = polyhedron_volume(*p);
    if (!polyhedron_volume_result) { return "polyhedron_volume gives an error"; }
    if (polyhedron_volume_result->sign() <= 0) {
        return "Euler";
    }
    const SpacePoint at = space(Numbers{probe}).front();
    const SpacePoint near = space_point_between(points.front(), at, z(1, 2));
    if (place_in_polyhedron(*p, at) != side_in(*p, at) || place_in_polyhedron(*p, near) != side_in(*p, near)) {
        return "place";
    }
    // Gram: the parts of a turn at the corners less those at the edges and half the faces make 1.
    double sum = -1;
    for (std::size_t c = 0; c < p->corners.size(); ++c) {
        const auto corner_angle_result = corner_angle(*p, c);
        if (!corner_angle_result) { return "corner_angle gives an error"; }
        sum += *corner_angle_result / (4 * std::numbers::pi);
    }
    for (const PolyhedronEdge& e : *edges) {
        const auto angle = edge_angle(*p, e.corners[0], e.corners[1]);
        if (!angle) { return "edge_angle gives an error"; }
        const auto other = [&](std::size_t f) { return p->corners.at(*std::ranges::find_if(p->faces.at(e.faces.at(f)), [&](std::size_t c) { return c != e.corners[0] && c != e.corners[1]; })); };
        if (angle->sine.sign() <= 0 || angle->cosine != dihedral_cosine(p->corners.at(e.corners[0]), p->corners.at(e.corners[1]), other(0), other(1))) {
            return "angle at an edge";
        }
        const auto angle_in_radians_result = angle_in_radians(*angle);
        if (!angle_in_radians_result) { return "angle_in_radians gives an error"; }
        sum -= *angle_in_radians_result / (2 * std::numbers::pi);
    }
    return holds(std::abs(sum + static_cast<double>(p->faces.size()) / 2) < 1e-11, "Gram");
}
auto derived(const Numbers& raw, i64 n) -> fuzz::Verdict {
    const auto p = convex_polyhedron(space(raw));
    if (!p) {
        return fuzz::skip();
    }
    const SpacePoint centre = centre_of(*p);
    const auto dual = dual_polyhedron(*p, centre);
    if (!dual) {
        return "dual";
    }
    if (is_convex_polyhedron(*dual) != true || dual->corners.size() != p->faces.size() || dual->faces.size() != p->corners.size()) {
        return "dual";
    }
    const auto dual_polyhedron_result = dual_polyhedron(*dual, centre);
    if (!dual_polyhedron_result) { return "dual_polyhedron gives an error"; }
    if (dual_polyhedron_result->corners != p->corners || dual_polyhedron(*p, p->corners.front()) != kDomain) {
        return "dual";
    }
    const auto polyhedron_edges_result = polyhedron_edges(*p);
    if (!polyhedron_edges_result) { return "polyhedron_edges gives an error"; }
    const std::size_t edges = polyhedron_edges_result->size();
    const auto cut = truncated_polyhedron(*p, z(n, 10));
    if (n < 1 || n > 5) {
        return holds(cut == kDomain, "no truncation");
    }
    if (!cut || cut->corners.size() != (n == 5 ? edges : 2 * edges) || cut->faces.size() < p->faces.size() + p->corners.size()) {
        return "truncated";
    }
    const std::array t{p->corners.at(0), p->corners.at(1), p->corners.at(2), p->corners.at(3)};
    const auto small = convex_polyhedron(t);
    if (!small) {
        return fuzz::pass();
    }
    const auto left = truncated_polyhedron(*small, z(n, 10)).and_then([](const auto& solid) { return polyhedron_volume(solid); });
    return holds(left && left == polyhedron_volume(*small).transform([&](const auto& volume) { return volume.scale(q(1000 - 4 * n * n * n, 1000)); }), "a truncated tetrahedron");
}
auto prisms(const Numbers& raw, i64 h, i64 probe, i64 up, i64 power) -> fuzz::Verdict {
    const auto base = star(raw);
    if (base.empty() || h == 0) {
        return holds(prism_over(base, z(h)) == kDomain, "no prism");
    }
    const auto p = prism_over(base, z(h));
    if (!p) { return "prism_over gives an error"; }
    const RootSum tall = z(std::abs(h));
    const auto area = polygon_moment(base, 0, 0);
    if (!area) { return "polygon_moment gives an error"; }
    if (polyhedron_volume(*p) != *area * tall) {
        return "volume or surface";
    }
    const auto polygon_perimeter_result = polygon_perimeter(base);
    if (!polygon_perimeter_result) { return "polygon_perimeter gives an error"; }
    if (polyhedron_surface(*p) != *area + *area + *polygon_perimeter_result * tall || is_convex_polyhedron(*p) != is_convex_outline(base)) {
        return "volume or surface";
    }
    const auto flat = polygon_centroid(base);
    if (!flat) { return "polygon_centroid gives an error"; }
    if (polyhedron_centroid(*p) != SpacePoint{.x = flat->x, .y = flat->y, .z = z(h, 2)}) {
        return "centroid";
    }
    // The integral of x^2 y z^k is a product.
    const auto k = static_cast<std::size_t>(power);
    i64 top = 1;
    for (i64 i = 0; i <= power; ++i) {
        top *= h;
    }
    const auto polygon_moment_result = polygon_moment(base, 2, 1);
    if (!polygon_moment_result) { return "polygon_moment gives an error"; }
    if (polyhedron_moment(*p, 2, 1, k) != *polygon_moment_result * z(h > 0 ? top : -top, power + 1)) {
        return "moment";
    }
    // Places from the plane, and from the height in halves.
    const i64 x = probe % 9 - 4;
    const i64 y = probe / 9 - 4;
    const PlanePoint foot = plane_point(q(x), q(y));
    const auto counts = winding_counts(base, foot);
    const i64 low = std::min<i64>(0, 2 * h);
    const i64 high = std::max<i64>(0, 2 * h);
    const bool out = up < low || up > high || (counts && counts->turns == 0);
    const Place want = out ? Place::outside : !counts || up == low || up == high ? Place::boundary : Place::inside;
    if (place_in_polyhedron(*p, {.x = foot.x, .y = foot.y, .z = z(up, 2)}) != want) {
        return "place";
    }
    // Angles from the plane at the upright edges, and at the corners.
    auto outline = base;
    const auto polygon_area_result = polygon_area(base);
    if (!polygon_area_result) { return "polygon_area gives an error"; }
    if (polygon_area_result->sign() < 0) {
        std::ranges::reverse(outline);
    }
    const auto angles = inner_angles(outline);
    if (!angles) { return "inner_angles gives an error"; }
    for (std::size_t i = 0; i < angles->size(); ++i) {
        if (edge_angle(*p, i, i + angles->size()) != angles->at(i) || edge_angle(*p, i, (i + 1) % angles->size()) != angle_of_steps(6)) {
            return "angles";
        }
        const auto corner_angle_result = corner_angle(*p, i);
        const auto angle_in_radians_result = angle_in_radians(angles->at(i));
        if (!corner_angle_result || !angle_in_radians_result) { return "corner_angle or angle_in_radians gives an error"; }
        if (std::abs(*corner_angle_result - *angle_in_radians_result) > 1e-12) {
            return "angles";
        }
    }
    return fuzz::pass();
}
auto pyramids(const Numbers& raw, i64 x, i64 y, i64 h, i64 cut) -> fuzz::Verdict {
    const auto base = star(raw);
    const SpacePoint apex = space_point(q(x), q(y), q(h));
    const auto p = pyramid_over(base, apex);
    if (base.empty() || h == 0) {
        return holds(p == kDomain, "no pyramid");
    }
    const auto polygon_moment_result = polygon_moment(base, 0, 0);
    if (!polygon_moment_result) { return "polygon_moment gives an error"; }
    const RootSum volume = polygon_moment_result->scale(q(std::abs(h), 3));
    const auto flat = polygon_centroid(base);
    if (!flat) { return "polygon_centroid gives an error"; }
    const SpacePoint centroid = space_point_between({.x = flat->x, .y = flat->y, .z = {}}, apex, z(1, 4));
    if (polyhedron_volume(*p) != volume || polyhedron_centroid(*p) != centroid || polyhedron_moment(*p, 0, 0, 0) != volume) {
        return "volume or centroid";
    }
    // Steiner: about another point the tensor grows by that of the mass in the centroid. Its trace is
    // twice the integral of the squared distance.
    const auto own = polyhedron_inertia(*p, centroid);
    const auto about = polyhedron_inertia(*p, apex);
    if (!own || !about) { return "polyhedron_inertia gives an error"; }
    const SpacePoint d{.x = centroid.x - apex.x, .y = centroid.y - apex.y, .z = centroid.z - apex.z};
    if ((*about)[0].x != (*own)[0].x + volume * (d.y * d.y + d.z * d.z) || (*about)[0].y != (*own)[0].y - volume * d.x * d.y || (*about)[1].z != (*own)[1].z - volume * d.y * d.z || (*about)[2].x != (*about)[0].z || (*about)[1].x != (*about)[0].y || (*about)[2].y != (*about)[1].z || (*about)[2].z != (*own)[2].z + volume * (d.x * d.x + d.y * d.y)) {
        return "inertia";
    }
    const auto at_origin = polyhedron_inertia(*p, {});
    if (!at_origin) { return "polyhedron_inertia gives an error"; }
    const auto polyhedron_moment_result = polyhedron_moment(*p, 2, 0, 0);
    const auto polyhedron_moment_result_2 = polyhedron_moment(*p, 0, 0, 2);
    if (!polyhedron_moment_result || !polyhedron_moment_result_2) { return "polyhedron_moment gives an error"; }
    if ((*at_origin)[1].y != *polyhedron_moment_result + *polyhedron_moment_result_2) {
        return "inertia and moments";
    }
    const auto polyhedron_moment_result_3 = polyhedron_moment(*p, 1, 0, 1);
    if (!polyhedron_moment_result_3) { return "polyhedron_moment gives an error"; }
    if ((*at_origin)[0].z != -*polyhedron_moment_result_3) {
        return "inertia and moments";
    }
    // A surface with a face less, or one turned, is not closed.
    Polyhedron open = *p;
    const auto which = static_cast<std::ptrdiff_t>(cut) % static_cast<std::ptrdiff_t>(open.faces.size());
    Polyhedron turned = *p;
    std::ranges::reverse(turned.faces.at(static_cast<std::size_t>(which)));
    open.faces.erase(std::next(open.faces.begin(), which));
    return holds(polyhedron_volume(open) == kDomain && polyhedron_surface(turned) == kDomain && polyhedron_centroid(open) == kDomain && polyhedron_edges(turned) == kDomain && is_convex_polyhedron(open) == kDomain && place_in_polyhedron(open, {}) == kDomain && edge_angle(turned, 0, 1) == kDomain && corner_angle(open, 0) == kDomain && polyhedron_moment(turned, 0, 0, 0) == kDomain && dual_polyhedron(open, centroid) == kDomain && truncated_polyhedron(turned, z(1, 3)) == kDomain && !polyhedron_inertia(open, {}), "an open surface");
}
auto boxes(const Numbers& raw) -> fuzz::Verdict {
    const auto v = space(raw);
    const RootSum six = six_volumes({}, v.at(1), v.at(2), v.at(3));
    const auto p = parallelepiped(v[0], v[1], v[2], v[3]);
    if (six.is_zero()) {
        return holds(p == kDomain, "vectors on a plane");
    }
    const SpacePoint far = p->corners.back();
    return holds(is_convex_polyhedron(*p) == true && polyhedron_volume(*p) == (six.sign() > 0 ? six : -six) && polyhedron_centroid(*p) == space_point_between(v[0], far, z(1, 2)) && far.x == v[0].x + v[1].x + v[2].x + v[3].x, "parallelepiped");
}
auto solids(i64 index) -> fuzz::Verdict {
    // All corners are at the same distance from the centre, and all edges are equal.
    const auto p = uniform_solid(static_cast<UniformSolid>(index));
    if (!p) { return "uniform_solid gives an error"; }
    const auto edges = polyhedron_edges(*p);
    if (!edges) { return "polyhedron_edges gives an error"; }
    const auto length = [&](const PolyhedronEdge& e) { return squared_space_distance(p->corners.at(e.corners[0]), p->corners.at(e.corners[1])); };
    return holds(std::ranges::all_of(p->corners, [&](const SpacePoint& c) { return space_dot(c, c) == space_dot(p->corners.front(), p->corners.front()); }) && std::ranges::all_of(*edges, [&](const PolyhedronEdge& e) { return length(e) == length(edges->front()); }) && p->corners.size() + p->faces.size() == edges->size() + 2 && polyhedron_centroid(*p) == SpacePoint{}, "uniform");
}

}  // namespace

auto main() -> int {
    const auto numbers = [](std::size_t least, std::size_t most) { return fuzz::vectors_of(fuzz::integers(0, 124), least, most); };
    const auto outline = fuzz::vectors_of(fuzz::integers(0, 80), 3, 9);
    const auto probe = fuzz::integers(0, 124);
    const auto cell = fuzz::integers(0, 80);
    const auto small = fuzz::integers(-4, 4);
    const auto half = fuzz::integers(-3, 7);
    const auto power = fuzz::integers(0, 4);
    const auto tenth = fuzz::integers(0, 6);
    return fuzz::Suite("fuzz: nimblecas.polyhedra", 40)
        .function("convex_polyhedron", hull, numbers(0, 10), probe)
        .function("is_convex_polyhedron", hull, numbers(4, 8), probe)
        .function("polyhedron_edges", hull, numbers(4, 8), probe)
        .function("place_in_polyhedron", prisms, outline, small, cell, half, power)
        .function("edge_angle", prisms, outline, small, cell, half, power)
        .function("corner_angle", hull, numbers(4, 8), probe)
        .function("dual_polyhedron", derived, numbers(4, 8), tenth)
        .function("truncated_polyhedron", derived, numbers(4, 6), tenth)
        .function("prism_over", prisms, outline, small, cell, half, power)
        .function("pyramid_over", pyramids, outline, small, small, small, cell)
        .function("polyhedron_volume", pyramids, outline, small, small, small, cell)
        .function("polyhedron_surface", prisms, outline, small, cell, half, power)
        .function("polyhedron_centroid", pyramids, outline, small, small, small, cell)
        .function("polyhedron_moment", prisms, outline, small, cell, half, power)
        .function("polyhedron_inertia", pyramids, outline, small, small, small, cell)
        .function("parallelepiped", boxes, numbers(4, 4))
        .function("uniform_solid", solids, fuzz::integers(0, 6))
        .run();
}
