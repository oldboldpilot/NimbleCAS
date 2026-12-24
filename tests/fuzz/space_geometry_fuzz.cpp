// Fuzz tests for nimblecas.space_geometry (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Points have small integer coordinates, so that determinants in std::int64_t are a second way; every
// construction is checked by the incidences and distances that define it.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.space_geometry;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.root_sums;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::geometry;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;
using Whole = std::array<i64, 3>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(i64 n, i64 d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(i64 n) -> RootSum { return RootSum::from_int(n); }
auto whole(const Numbers& n, std::size_t i) -> Whole { return {n.at(3 * i), n.at(3 * i + 1), n.at(3 * i + 2)}; }
auto exact(const Whole& p) -> SpacePoint { return space_point(q(p[0]), q(p[1]), q(p[2])); }
auto point(const Numbers& n, std::size_t i) -> SpacePoint { return exact(whole(n, i)); }
auto less(const Whole& p, const Whole& o) -> Whole { return {p[0] - o[0], p[1] - o[1], p[2] - o[2]}; }
auto turn(const Whole& u, const Whole& v) -> Whole { return {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]}; }
auto dot(const Whole& u, const Whole& v) -> i64 { return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]; }
auto det(const Whole& a, const Whole& b, const Whole& c, const Whole& d) -> i64 { return dot(turn(less(b, a), less(c, a)), less(d, a)); }
constexpr Whole kNone{0, 0, 0};
constexpr auto kDomain = std::unexpected(MathError::domain_error);
auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }
auto sign(i64 n) -> int { return (n > 0) - (n < 0); }

auto minus(const SpacePoint& p, const SpacePoint& r) -> SpacePoint { return {.x = p.x - r.x, .y = p.y - r.y, .z = p.z - r.z}; }
auto parallel(const SpacePoint& u, const SpacePoint& v) -> bool { return space_cross(u, v) == SpacePoint{}; }
auto on(const SpaceLine& l, const SpacePoint& p) -> bool { return parallel(minus(p, l.origin), l.direction); }
auto on(const SpacePlane& e, const SpacePoint& p) -> bool { return (space_dot(e.normal, p) + e.d).is_zero(); }

auto products(const Numbers& n, i64 a, i64 b) -> fuzz::Verdict {
    const Whole u = whole(n, 0);
    const Whole v = whole(n, 1);
    const SpacePoint p = exact(u);
    const SpacePoint r = exact(v);
    const RootSum t = RootSum::from_rational(q(a, b));
    const SpacePoint m = space_point_between(p, r, t);
    return holds(space_dot(p, r) == z(dot(u, v)) && space_cross(p, r) == exact(turn(u, v)) && squared_space_distance(p, r) == z(dot(less(u, v), less(u, v))) && six_volumes(p, r, point(n, 2), point(n, 3)) == z(det(u, v, whole(n, 2), whole(n, 3))) && squared_space_distance(p, m) == t * t * squared_space_distance(p, r) && squared_space_distance(m, r) == (z(1) - t) * (z(1) - t) * squared_space_distance(p, r), "products");
}
auto spheres(const Numbers& n) -> fuzz::Verdict {
    const std::array p{point(n, 0), point(n, 1), point(n, 2), point(n, 3), point(n, 4)};
    const auto s = sphere_through(p[0], p[1], p[2], p[3]);
    const auto side = side_of_sphere(p[0], p[1], p[2], p[3], p[4]);
    if (det(whole(n, 0), whole(n, 1), whole(n, 2), whole(n, 3)) == 0) {
        return holds(s == kDomain && side == kDomain, "four points on a plane");
    }
    const auto rest = [&](const SpacePoint& a) { return (s->squared_radius - squared_space_distance(a, s->centre)).sign(); };
    return holds(s && rest(p[0]) == 0 && rest(p[1]) == 0 && rest(p[2]) == 0 && rest(p[3]) == 0 && side == rest(p[4]), "sphere through points");
}
auto together(const Numbers& n, const Numbers& steps, i64 what) -> fuzz::Verdict {
    // Points of a line or a plane, and sometimes one more.
    const Whole a = whole(n, 0);
    const Whole u = whole(n, 1);
    const Whole v = whole(n, 2);
    std::vector<Whole> w;
    for (const i64 step : steps) {
        const i64 k = step % 5 - 2;
        const i64 l = what % 2 == 0 ? 0 : step / 5 - 2;
        w.push_back({a[0] + k * u[0] + l * v[0], a[1] + k * u[1] + l * v[1], a[2] + k * u[2] + l * v[2]});
    }
    if (what > 1) {
        w.push_back(whole(n, 3));
    }
    std::vector<SpacePoint> p;
    std::ranges::transform(w, std::back_inserter(p), exact);
    bool line = true;
    bool plane = true;
    for (const Whole& b : w) {
        for (const Whole& c : w) {
            line = line && turn(less(b, w.front()), less(c, w.front())) == kNone;
            plane = plane && std::ranges::all_of(w, [&](const Whole& d) { return det(w.front(), b, c, d) == 0; });
        }
    }
    return holds(on_one_space_line(p) == line && on_one_plane(p) == plane, "on a line or a plane");
}
auto planes(const Numbers& n) -> fuzz::Verdict {
    const std::array p{point(n, 0), point(n, 1), point(n, 2), point(n, 3)};
    const auto e = plane_through(p[0], p[1], p[2]);
    if (turn(less(whole(n, 1), whole(n, 0)), less(whole(n, 2), whole(n, 0))) == kNone) {
        return holds(refused(e), "a plane through points of a line");
    }
    const auto foot = foot_on_plane(*e, p[3]);
    const auto image = mirror_in_plane(*e, p[3]);
    if (!foot || !image) { return "foot_on_plane or mirror_in_plane gives an error"; }
    return side_of_plane(*e, p[3]).transform([&](const auto& value) -> fuzz::Verdict { return holds(on(*e, p[0]) && on(*e, p[1]) && on(*e, p[2]) && side_of_plane(*e, p[3]) == sign(det(whole(n, 0), whole(n, 1), whole(n, 2), whole(n, 3))) && on(*e, *foot) && parallel(minus(*foot, p[3]), e->normal) && squared_space_distance(*image, p[0]) == squared_space_distance(p[3], p[0]) && squared_space_distance(*image, p[1]) == squared_space_distance(p[3], p[1]) && side_of_plane(*e, *image) == -value && mirror_in_plane(*e, *image) == p[3], "a plane"); }).value_or(fuzz::Verdict{"side_of_plane gives an error"});
}
auto two_planes(const Numbers& n, i64 k) -> fuzz::Verdict {
    const SpacePoint a = point(n, 0);
    const SpacePoint b = k == 0 ? point(n, 0) : point(n, 1);
    const bool near = whole(n, 3)[0] > 0;  // often parallel
    const Whole u = whole(n, 2);
    const Whole v = near ? Whole{-2 * u[0], -2 * u[1], -2 * u[2]} : whole(n, 3);
    const auto e = plane_across(exact(u), a);
    const auto f = plane_across(exact(v), b);
    if (u == kNone || v == kNone) {
        return holds(refused(u == kNone ? e : f) && refused(plane_meets_plane({.normal = exact(u), .d = z(1)}, {.normal = exact(v), .d = z(1)})) && refused(side_of_plane({.normal = {}, .d = z(1)}, a)) && refused(foot_on_plane({.normal = {}, .d = z(1)}, a)) && refused(mirror_in_plane({}, a)), "no plane");
    }
    const auto l = plane_meets_plane(*e, *f);
    if (turn(u, v) == kNone) {
        return holds(on(*f, a) ? refused(l) : l && !l->has_value(), "parallel planes");
    }
    return holds(on(*e, a) && on(*f, b) && l && l->has_value() && on(*e, (*l)->origin) && on(*f, (*l)->origin) && (*l)->direction != SpacePoint{} && space_dot((*l)->direction, e->normal).is_zero() && space_dot((*l)->direction, f->normal).is_zero(), "the common line");
}
auto lines(const Numbers& n, i64 k) -> fuzz::Verdict {
    // k = 0: a common point, 1: parallel, else any two lines.
    const std::array p{point(n, 0), point(n, 1), k == 0 ? point(n, 0) : point(n, 2), point(n, 3)};
    const SpacePoint end = k == 1 ? minus(p[2], minus(minus(p[1], p[0]), minus(p[0], p[1]))) : p[3];
    const auto l = space_line_through(p[0], p[1]);
    const auto m = space_line_through(p[2], end);
    const SpaceLine no{.origin = p[0], .direction = {}};
    if (p[0] == p[1] || p[2] == end) {
        const SpaceLine any{.origin = p[0], .direction = exact({1, 0, 0})};
        return holds(refused(p[0] == p[1] ? l : m) && refused(space_line_meets_line(no, any)) && refused(space_line_meets_line(any, no)) && refused(nearest_points_of_lines(any, no)) && refused(foot_on_space_line(no, p[1])) && refused(line_meets_plane(no, {.normal = exact({1, 0, 0}), .d = {}})) && refused(line_meets_plane(any, {})), "no line");
    }
    const auto near = nearest_points_of_lines(*l, *m);
    if (!near) { return "nearest_points_of_lines gives an error"; }
    const SpacePoint gap = minus((*near)[1], (*near)[0]);
    if (!on(*l, p[0]) || !on(*l, p[1]) || !on(*l, (*near)[0]) || !on(*m, (*near)[1]) || !space_dot(gap, l->direction).is_zero() || !space_dot(gap, m->direction).is_zero()) {
        return "nearest points";
    }
    const auto meet = space_line_meets_line(*l, *m);
    const bool touch = (*near)[0] == (*near)[1];
    if (parallel(l->direction, m->direction) ? !(touch ? refused(meet) : meet && !meet->has_value()) : !(meet && meet->has_value() == touch && (!touch || (*meet)->x == (*near)[0].x))) {
        return "common point";
    }
    const auto foot = foot_on_space_line(*l, p[3]);
    if (!foot) { return "foot_on_space_line gives an error"; }
    if (!on(*l, *foot) || !space_dot(minus(p[3], *foot), l->direction).is_zero()) {
        return "foot on a line";
    }
    const SpacePlane e{.normal = m->direction, .d = -space_dot(m->direction, p[3])};
    const auto hit = line_meets_plane(*l, e);
    if (space_dot(l->direction, e.normal).is_zero()) {
        return holds(on(e, p[0]) ? refused(hit) : hit && !hit->has_value(), "a line beside a plane");
    }
    return holds(hit && hit->has_value() && on(*l, **hit) && on(e, **hit), "a line through a plane");
}
auto angles(const Numbers& n) -> fuzz::Verdict {
    const std::array p{point(n, 0), point(n, 1), point(n, 2), point(n, 3)};
    const auto cosine = cosine_between(p[0], p[1]);
    if (p[0] == SpacePoint{} || p[1] == SpacePoint{}) {
        return holds(cosine == kDomain, "no vector");
    }
    const RootSum product = space_dot(p[0], p[1]);
    if (!cosine || *cosine * *cosine * space_dot(p[0], p[0]) * space_dot(p[1], p[1]) != product * product || cosine->sign() != product.sign()) {
        return "cosine";
    }
    const auto edge = dihedral_cosine(p[0], p[1], p[2], p[3]);
    const auto solid = solid_angle_at(p[0], p[1], p[2], p[3]);
    if (on_one_space_line(std::array{p[0], p[1], p[2]}) || on_one_space_line(std::array{p[0], p[1], p[3]})) {
        return holds(edge == kDomain && solid == kDomain, "no half plane");
    }
    // The angle between the perpendiculars to the edge.
    const SpaceLine l{.origin = p[0], .direction = minus(p[1], p[0])};
    const auto foot_on_space_line_result = foot_on_space_line(l, p[2]);
    const auto foot_on_space_line_result_2 = foot_on_space_line(l, p[3]);
    if (!foot_on_space_line_result || !foot_on_space_line_result_2) { return "foot_on_space_line gives an error"; }
    if (edge != cosine_between(minus(p[2], *foot_on_space_line_result), minus(p[3], *foot_on_space_line_result_2))) {
        return "dihedral angle";
    }
    if (on_one_plane(p)) {
        return holds(solid == kDomain, "a flat corner");
    }
    // Girard: the solid angle is the sum of the three dihedral angles less pi.
    const auto at = [&](std::size_t i, std::size_t j, std::size_t k) { return dihedral_cosine(p[0], p.at(i), p.at(j), p.at(k)).and_then([&](const auto& value) { return value.approximate(); }).transform([&](const auto& got) { return std::acos(got); }); };
    return zip_results(at(1, 2, 3), at(2, 1, 3), at(3, 1, 2)).transform(unpacked([&](const auto& first, const auto& second, const auto& third) -> fuzz::Verdict { return holds(std::abs(first + second + third - std::numbers::pi - *solid) < 1e-11, "solid angle"); })).value_or(fuzz::Verdict{"at gives an error"});
}
auto cuts(const Numbers& n, i64 r, i64 t) -> fuzz::Verdict {
    const SpaceSphere s{.centre = point(n, 0), .squared_radius = z(r * r)};
    const SpaceSphere other{.centre = point(n, 1), .squared_radius = z(t * t)};
    const Whole u = whole(n, 2);
    if (u == kNone) {
        return holds(refused(line_meets_sphere({.origin = {}, .direction = {}}, s)) && refused(plane_meets_sphere({}, s)) && refused(plane_meets_sphere({.normal = exact({1, 0, 0}), .d = {}}, {.centre = {}, .squared_radius = z(-1)})), "no line and no plane");
    }
    const SpaceLine l{.origin = point(n, 3), .direction = exact(u)};
    const auto points = line_meets_sphere(l, s);
    const auto foot_on_space_line_result = foot_on_space_line(l, s.centre);
    if (!foot_on_space_line_result) { return "foot_on_space_line gives an error"; }
    const int near = (squared_space_distance(*foot_on_space_line_result, s.centre) - s.squared_radius).sign();
    if (!points || points->size() != static_cast<std::size_t>(1 - near) || !std::ranges::all_of(*points, [&](const SpacePoint& p) { return on(l, p) && squared_space_distance(p, s.centre) == s.squared_radius; }) || (near < 0 && space_dot(minus(points->at(1), points->at(0)), l.direction).sign() <= 0)) {
        return "a line and a sphere";
    }
    const auto e = plane_across(exact(u), point(n, 3));
    if (!e) { return "plane_across gives an error"; }
    const auto k = plane_meets_sphere(*e, s);
    const auto foot_on_plane_result = foot_on_plane(*e, s.centre);
    if (!foot_on_plane_result) { return "foot_on_plane gives an error"; }
    const RootSum gap = squared_space_distance(*foot_on_plane_result, s.centre);
    if (!k || k->has_value() != (gap <= s.squared_radius) || (k->has_value() && ((*k)->squared_radius + gap != s.squared_radius || !on(*e, (*k)->centre) || !parallel((*k)->normal, e->normal)))) {
        return "a plane and a sphere";
    }
    const auto c = sphere_meets_sphere(s, other);
    if (s == other) {
        return holds(refused(c), "the same sphere");
    }
    // They meet if the distance of the centres is from |r - t| to r + t.
    const RootSum far = squared_space_distance(s.centre, other.centre);
    const bool meet = far <= z((r + t) * (r + t)) && far >= z((r - t) * (r - t)) && !far.is_zero();
    if (!c || c->has_value() != meet || (meet && ((*c)->squared_radius + squared_space_distance((*c)->centre, s.centre) != s.squared_radius || (*c)->squared_radius + squared_space_distance((*c)->centre, other.centre) != other.squared_radius || !parallel((*c)->normal, minus(s.centre, other.centre)) || !parallel(minus((*c)->centre, s.centre), minus(s.centre, other.centre))))) {
        return "two spheres";
    }
    const SpacePoint p = point(n, 3);
    const auto polar = polar_plane(s, p);
    if (r == 0 || p == s.centre) {
        return holds(refused(polar), "no polar plane");
    }
    // Its distance from the centre times that of p is the squared radius, on the same side.
    const auto foot = foot_on_plane(*polar, s.centre);
    if (!foot) { return "foot_on_plane gives an error"; }
    return holds(space_dot(minus(*foot, s.centre), minus(p, s.centre)) == s.squared_radius && parallel(minus(*foot, s.centre), minus(p, s.centre)), "polar plane");
}
auto tetrahedra(const Numbers& n) -> fuzz::Verdict {
    const SpaceTetrahedron t{point(n, 0), point(n, 1), point(n, 2), point(n, 3)};
    const auto m = tetrahedron_measures(t);
    const auto in = tetrahedron_insphere(t);
    const i64 six = det(whole(n, 0), whole(n, 1), whole(n, 2), whole(n, 3));
    const auto edge = [&](std::size_t i, std::size_t j) { return squared_space_distance(t.at(i), t.at(j)); };
    if (squared_volume_from_edges({edge(0, 1), edge(0, 2), edge(0, 3), edge(1, 2), edge(1, 3), edge(2, 3)}).scale(q(36)) != z(six * six)) {
        return "volume from the edges";
    }
    if (six == 0) {
        return holds(refused(m) && in == kDomain, "flat");
    }
    if (!m || !in || m->volume.scale(q(6)) != z(std::abs(six))) {
        return "measures";
    }
    const auto sphere_through_result = sphere_through(t[0], t[1], t[2], t[3]);
    if (!sphere_through_result) { return "sphere_through gives an error"; }
    if (m->squared_circumradius != sphere_through_result->squared_radius || m->inradius * m->inradius != in->squared_radius) {
        return "measures";
    }
    // The centre is inside, at the inradius from each face, whose area is 3 V / height.
    RootSum surface;
    for (std::size_t i = 0; i < 4; ++i) {
        const auto face = plane_through(t.at((i + 1) % 4), t.at((i + 2) % 4), t.at((i + 3) % 4));
        if (!face) { return "plane_through gives an error"; }
        const auto foot_on_plane_result = foot_on_plane(*face, t.at(i));
        if (!foot_on_plane_result) { return "foot_on_plane gives an error"; }
        const RootSum height = squared_space_distance(t.at(i), *foot_on_plane_result);
        const RootSum area = m->faces.at(i);
        surface = surface + area;
        if (area.sign() <= 0 || area * area * height != (m->volume * m->volume).scale(q(9)) || side_of_plane(*face, in->centre) != side_of_plane(*face, t.at(i))) {
            return "a face";
        }
        const auto foot_on_plane_result_2 = foot_on_plane(*face, in->centre);
        if (!foot_on_plane_result_2) { return "foot_on_plane gives an error"; }
        if (squared_space_distance(in->centre, *foot_on_plane_result_2) != in->squared_radius) {
            return "a face";
        }
    }
    return holds(surface == m->surface, "surface");
}

}  // namespace

auto main() -> int {
    const auto points = [](std::size_t count) { return fuzz::vectors_of(fuzz::integers(-3, 3), 3 * count, 3 * count); };
    const auto small = fuzz::integers(-5, 5);
    const auto kind = fuzz::integers(0, 3);
    const auto steps = fuzz::vectors_of(fuzz::integers(0, 24), 1, 5);
    const auto radius = fuzz::integers(0, 5);
    return fuzz::Suite("fuzz: nimblecas.space_geometry", 200)
        .function("space_point", products, points(4), small, fuzz::integers(1, 6))
        .function("space_dot", products, points(4), small, fuzz::integers(1, 6))
        .function("space_cross", products, points(4), small, fuzz::integers(1, 6))
        .function("space_point_between", products, points(4), small, fuzz::integers(1, 6))
        .function("squared_space_distance", products, points(4), small, fuzz::integers(1, 6))
        .function("six_volumes", products, points(4), small, fuzz::integers(1, 6))
        .function("side_of_sphere", spheres, points(5))
        .function("sphere_through", spheres, points(5))
        .function("on_one_space_line", together, points(4), steps, kind)
        .function("on_one_plane", together, points(4), steps, kind)
        .function("plane_through", planes, points(4))
        .function("side_of_plane", planes, points(4))
        .function("foot_on_plane", planes, points(4))
        .function("mirror_in_plane", planes, points(4))
        .function("plane_across", two_planes, points(4), kind)
        .function("plane_meets_plane", two_planes, points(4), kind)
        .function("space_line_through", lines, points(4), kind)
        .function("foot_on_space_line", lines, points(4), kind)
        .function("line_meets_plane", lines, points(4), kind)
        .function("space_line_meets_line", lines, points(4), kind)
        .function("nearest_points_of_lines", lines, points(4), kind)
        .function("cosine_between", angles, points(4))
        .function("dihedral_cosine", angles, points(4))
        .function("solid_angle_at", angles, points(4))
        .function("line_meets_sphere", cuts, points(4), radius, radius)
        .function("plane_meets_sphere", cuts, points(4), radius, radius)
        .function("sphere_meets_sphere", cuts, points(4), radius, radius)
        .function("polar_plane", cuts, points(4), radius, radius)
        .function("tetrahedron_measures", tetrahedra, points(4))
        .function("tetrahedron_insphere", tetrahedra, points(4))
        .function("squared_volume_from_edges", tetrahedra, points(4))
        .run();
}
