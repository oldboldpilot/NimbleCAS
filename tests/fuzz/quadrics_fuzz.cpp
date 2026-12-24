// Fuzz tests for nimblecas.quadrics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Images of simple quadrics under maps keep their kind, and under motions their axes; the rank for nine
// points is from nimblecas.bigmatrix; the rest by incidence.

import std;
import nimblecas.core;
import nimblecas.quadrics;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.conics;
import nimblecas.plane_geometry;
import nimblecas.root_sums;
import nimblecas.space_geometry;
import nimblecas.space_maps;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::geometry;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(i64 n, i64 d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(i64 n, i64 d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto point(const Numbers& n, std::size_t i) -> SpacePoint { return space_point(q(n.at(3 * i)), q(n.at(3 * i + 1)), q(n.at(3 * i + 2))); }
auto plus(const SpacePoint& p, const SpacePoint& r) -> SpacePoint { return {.x = p.x + r.x, .y = p.y + r.y, .z = p.z + r.z}; }
auto minus(const SpacePoint& p, const SpacePoint& r) -> SpacePoint { return {.x = p.x - r.x, .y = p.y - r.y, .z = p.z - r.z}; }
auto times(const SpacePoint& p, const RootSum& s) -> SpacePoint { return {.x = p.x * s, .y = p.y * s, .z = p.z * s}; }
auto quadric(const Numbers& n) -> SpaceQuadric {
    return {.xx = z(n.at(0)), .yy = z(n.at(1)), .zz = z(n.at(2)), .xy = z(n.at(3)), .xz = z(n.at(4)), .yz = z(n.at(5)), .x = z(n.at(6)), .y = z(n.at(7)), .z = z(n.at(8)), .one = z(n.at(9))};
}
constexpr auto kDomain = std::unexpected(MathError::domain_error);
auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }
auto on(const SpaceQuadric& k, const SpacePoint& p) -> bool { return quadric_value(k, p).is_zero(); }

auto nine_points(const Numbers& n, i64 a, i64 b) -> fuzz::Verdict {
    std::array<SpacePoint, 9> p;
    std::vector<std::vector<BigRational>> rows;
    for (std::size_t i = 0; i < 9; ++i) {
        p.at(i) = point(n, i);
        const i64 x = n.at(3 * i);
        const i64 y = n.at(3 * i + 1);
        const i64 w = n.at(3 * i + 2);
        rows.push_back({q(x * x), q(y * y), q(w * w), q(x * y), q(x * w), q(y * w), q(x), q(y), q(w), q(1)});
    }
    const auto k = quadric_through(p);
    const auto from_rows_result = BigMatrix::from_rows(rows);
    if (!from_rows_result) { return "from_rows gives an error"; }
    if (from_rows_result->rank() != 9) {
        return holds(refused(k), "more than one quadric");
    }
    if (!k) {
        return holds(refused(k) && on_one_plane(p), "a plane");
    }
    if (!std::ranges::all_of(p, [&](const SpacePoint& r) { return on(*k, r); })) {
        return "a point is not on it";
    }
    // On the line of two of the points there are no others, or it is on the quadric.
    const SpacePoint third = space_point_between(p[0], p[1], z(a, b));
    const auto space_line_through_result = space_line_through(p[0], p[1]);
    if (!space_line_through_result) { return "space_line_through gives an error"; }
    const auto common = line_meets_quadric(*space_line_through_result, *k);
    return holds(common ? common->size() == 2 && common->at(0) == p[0] && common->at(1) == p[1] : on(*k, third), "a line through two");
}
struct Simple {
    QuadricKind kind;
    Numbers n;
};
auto simple_forms() -> std::vector<Simple> {
    using enum QuadricKind;
    return {{ellipsoid, {1, 1, 1, 0, 0, 0, 0, 0, 0, -1}},
            {one_sheet_hyperboloid, {1, 1, -1, 0, 0, 0, 0, 0, 0, -1}},
            {two_sheet_hyperboloid, {1, 1, -1, 0, 0, 0, 0, 0, 0, 1}},
            {elliptic_paraboloid, {1, 1, 0, 0, 0, 0, 0, 0, 1, 0}},
            {hyperbolic_paraboloid, {1, -1, 0, 0, 0, 0, 0, 0, 1, 0}},
            {cone, {1, 1, -1, 0, 0, 0, 0, 0, 0, 0}},
            {elliptic_cylinder, {1, 1, 0, 0, 0, 0, 0, 0, 0, -1}},
            {hyperbolic_cylinder, {1, -1, 0, 0, 0, 0, 0, 0, 0, -1}},
            {parabolic_cylinder, {1, 0, 0, 0, 0, 0, 0, 1, 0, 0}},
            {crossing_planes, {1, -1, 0, 0, 0, 0, 0, 0, 0, 0}},
            {parallel_planes, {1, 0, 0, 0, 0, 0, 0, 0, 0, -1}},
            {double_plane, {1, 0, 0, 0, 0, 0, 0, 0, 0, 0}},
            {line, {1, 1, 0, 0, 0, 0, 0, 0, 0, 0}},
            {QuadricKind::point, {1, 1, 1, 0, 0, 0, 0, 0, 0, 0}},
            {no_real_point, {1, 1, 1, 0, 0, 0, 0, 0, 0, 1}},
            {no_real_point, {1, 1, 0, 0, 0, 0, 0, 0, 0, 1}},
            {no_real_point, {1, 0, 0, 0, 0, 0, 0, 0, 0, 1}}};
}
auto kinds(const Numbers& n, i64 which, i64 scale) -> fuzz::Verdict {
    static const auto forms = simple_forms();
    const Simple& form = forms.at(static_cast<std::size_t>(which));
    Numbers scaled = form.n;
    std::ranges::for_each(scaled, [&](i64& x) { x *= scale; });
    const SpaceQuadric first = quadric(scaled);
    const SpaceMap f{.rows = {{point(n, 0), point(n, 1), point(n, 2)}}, .shift = point(n, 3)};
    const auto k = map_quadric(f, first);
    if (!inverse_space_map(f) || scale == 0) {
        return holds(refused(k), "no map");
    }
    const SpacePoint p = point(n, 4);
    const auto map_space_point_result = map_space_point(f, p);
    if (!map_space_point_result) { return "map_space_point gives an error"; }
    if (quadric_value(*k, *map_space_point_result) != quadric_value(first, p)) {
        return "value";
    }
    const auto kind = quadric_kind(*k);
    if (!kind) { return "quadric_kind gives an error"; }
    if (*kind != form.kind && !(form.kind == QuadricKind::ellipsoid && *kind == QuadricKind::sphere)) {
        return "kind";
    }
    const bool centred = which < 3 || which == 5 || which == 13;
    if (centred ? quadric_centre(*k) != f.shift : quadric_centre(*k) != kDomain) {
        return "centre";
    }
    if (which > 2 && !refused(quadric_axes(*k))) {
        return "axes";
    }
    // The volume of the image of the ball.
    const auto volume_factor_result = volume_factor(f);
    if (!volume_factor_result) { return "volume_factor gives an error"; }
    const RootSum grown = volume_factor_result->scale(q(4, 3));
    return holds(which == 0 ? ellipsoid_volume_over_pi(*k) == (grown.sign() > 0 ? grown : -grown) : ellipsoid_volume_over_pi(*k) == kDomain, "volume");
}
auto axes(const Numbers& n, i64 a, i64 b, i64 c, i64 steps) -> fuzz::Verdict {
    // x^2 / a + y^2 / b + z^2 / c = 1, turned.
    if (a == 0 || b == 0 || c == 0 || (a < 0 && b < 0 && c < 0)) {
        return fuzz::skip();
    }
    const SpaceQuadric first{.xx = z(1, a), .yy = z(1, b), .zz = z(1, c), .xy = {}, .xz = {}, .yz = {}, .x = {}, .y = {}, .z = {}, .one = z(-1)};
    const SpacePoint u = point(n, 0);
    const auto turn = space_rotation({.origin = point(n, 1), .direction = u}, steps % 2 == 0 ? angle_of_steps(12) : PlaneAngle{.cosine = z(3, 5), .sine = z(4, 5)});
    if (!turn) {
        return fuzz::skip();
    }
    const auto k = map_quadric(*turn, first);
    if (!k) { return "map_quadric gives an error"; }
    const auto found = quadric_axes(*k);
    if (!found) {
        // The matrix has roots if the length of the axis is one.
        return holds(found.transform([](const auto&) { return 0; }) == std::unexpected(MathError::not_implemented) && steps % 2 != 0 && !space_dot(u, u).root()->rational(), "axes");
    }
    std::array want{a, b, c};
    std::ranges::sort(want, std::greater{});
    const auto centre = quadric_centre(*k);
    if (!centre) { return "quadric_centre gives an error"; }
    for (std::size_t i = 0; i < 3; ++i) {
        const auto& [direction, square] = found->at(i);
        if (square != z(want.at(i)) || !space_dot(direction, found->at((i + 1) % 3).direction).is_zero() || direction == SpacePoint{}) {
            return "squares or right angles";
        }
        // Where the axis meets it the tangent plane is across the axis; at the pole of a plane across too.
        const SpacePlane across{.normal = direction, .d = z(1) - space_dot(direction, *centre)};
        const auto quadric_pole_result = quadric_pole(*k, across);
        if (!quadric_pole_result) { return "quadric_pole gives an error"; }
        if (space_cross(minus(*quadric_pole_result, *centre), direction) != SpacePoint{}) {
            return "direction";
        }
        const auto ends = line_meets_quadric({.origin = *centre, .direction = direction}, *k);
        if (square.sign() < 0 ? !ends || !ends->empty() : ends && (ends->size() != 2 || squared_space_distance(ends->front(), *centre) != square)) {
            return "ends";
        }
    }
    return fuzz::pass();
}
auto incidence(const Numbers& coefficients, const Numbers& n, i64 s, i64 t) -> fuzz::Verdict {
    SpaceQuadric k = quadric(coefficients);
    const SpacePoint p = point(n, 0);
    const SpacePlane e{.normal = point(n, 1), .d = z(s)};
    const SpaceLine l{.origin = point(n, 2), .direction = point(n, 1)};
    if (std::ranges::all_of(coefficients | std::views::take(6), [](i64 x) { return x == 0; })) {
        return holds(quadric_kind(k) == kDomain && refused(line_meets_quadric(l, k)) && refused(quadric_polar_plane(k, p)) && quadric_pole(k, e) == kDomain && refused(quadric_section(k, e)) && refused(lines_on_quadric(k, p)) && quadric_centre(k) == kDomain && refused(quadric_axes(k)) && refused(map_quadric(space_translation(p), k)), "no quadric");
    }
    const auto polar = quadric_polar_plane(k, p);
    if (polar) {
        // The polar plane of each of its points goes through p.
        const auto r = foot_on_plane(*polar, l.origin);
        if (!r) { return "foot_on_plane gives an error"; }
        const auto back = quadric_polar_plane(k, *r);
        if (back && side_of_plane(*back, p) != 0) {
            return "polar planes";
        }
        const auto pole = quadric_pole(k, *polar);
        if (pole ? *pole != p : pole != kDomain) {
            return "pole";
        }
        const auto kind = quadric_kind(k);
        if (!kind) { return "quadric_kind gives an error"; }
        if (*kind <= QuadricKind::hyperbolic_paraboloid && !pole) {
            return "no pole";
        }
    } else if (!refused(polar)) {
        return "polar plane";
    }
    if (l.direction == SpacePoint{}) {
        return holds(refused(line_meets_quadric(l, k)) && refused(quadric_section(k, e)) && quadric_pole(k, e) == kDomain, "no line");
    }
    const auto common = line_meets_quadric(l, k);
    if (common ? !std::ranges::all_of(*common, [&](const SpacePoint& r) { return on(k, r) && space_cross(minus(r, l.origin), l.direction) == SpacePoint{}; }) || (common->size() == 2 && space_dot(minus(common->at(1), common->at(0)), l.direction).sign() <= 0) : !on(k, l.origin) || !on(k, plus(l.origin, l.direction))) {
        return "a line";
    }
    // Along the line the equation has a discriminant; its sign tells how many points there are.
    const RootSum at_0 = quadric_value(k, l.origin);
    const RootSum at_1 = quadric_value(k, plus(l.origin, l.direction));
    const RootSum at_2 = quadric_value(k, plus(l.origin, times(l.direction, z(-1))));
    const RootSum square = (at_1 + at_2).scale(q(1, 2)) - at_0;
    const RootSum linear = (at_1 - at_2).scale(q(1, 2));
    if (common && !square.is_zero() && common->size() != static_cast<std::size_t>(1 + (linear * linear - z(4) * square * at_0).sign())) {
        return "how many points";
    }
    const auto cut = quadric_section(k, e);
    if (!cut) { return "quadric_section gives an error"; }
    const auto place = [&](i64 a, i64 b) { return plus(cut->origin, plus(times(cut->u, z(a)), times(cut->v, z(b)))); };
    if (side_of_plane(e, place(s, t)) != 0 || !space_dot(cut->u, cut->v).is_zero() || space_dot(cut->u, cut->u) != space_dot(cut->v, cut->v) || cut->u == SpacePoint{} || conic_value(cut->conic, plane_point(q(s), q(t))) != quadric_value(k, place(s, t)) || conic_value(cut->conic, plane_point(q(1), q(-2))) != quadric_value(k, place(1, -2))) {
        return "section";
    }
    // Now through p.
    if (!on(k, p) && !refused(lines_on_quadric(k, p))) {
        return "a point that is not on it";
    }
    k.one = k.one - quadric_value(k, p);
    const auto lines = lines_on_quadric(k, p);
    if (!quadric_polar_plane(k, p)) {
        return holds(refused(lines), "no tangent plane");
    }
    using enum QuadricKind;
    const auto kind = quadric_kind(k);
    if (!kind) { return "quadric_kind gives an error"; }
    if (*kind == crossing_planes || *kind == parallel_planes) {
        return holds(refused(lines), "a plane");
    }
    const std::size_t want = *kind == one_sheet_hyperboloid || *kind == hyperbolic_paraboloid ? 2 : *kind == cone || *kind == elliptic_cylinder || *kind == hyperbolic_cylinder || *kind == parabolic_cylinder ? 1 : 0;
    return holds(lines && lines->size() == want && std::ranges::all_of(*lines, [&](const SpaceLine& r) { return r.origin == p && line_meets_quadric(r, k) == kDomain; }) && (want < 2 || space_cross(lines->at(0).direction, lines->at(1).direction) != SpacePoint{}), "lines on it");
}
auto round(const Numbers& n, i64 s, i64 t) -> fuzz::Verdict {
    const SpaceLine axis{.origin = point(n, 0), .direction = point(n, 1)};
    const SpacePoint p = point(n, 2);
    const auto tube = round_cylinder(axis, z(s));
    const auto cone = round_cone(axis, z(s, t));
    const SpaceSphere ball{.centre = point(n, 0), .squared_radius = z(s)};
    if (quadric_value(quadric_of_sphere(ball), p) != squared_space_distance(p, ball.centre) - z(s)) {
        return "sphere";
    }
    const SpacePlane e{.normal = point(n, 1), .d = z(s)};
    const SpacePlane f{.normal = point(n, 2), .d = z(t)};
    if (quadric_value(quadric_of_planes(e, f), point(n, 0)) != (space_dot(e.normal, point(n, 0)) + e.d) * (space_dot(f.normal, point(n, 0)) + f.d)) {
        return "planes";
    }
    const bool line = axis.direction != SpacePoint{};
    if (!line || s < 0 ? !refused(tube) : quadric_value(*tube, p).sign() != (squared_space_distance(p, foot_on_space_line(axis, p).value_or(p)) - z(s)).sign()) {
        return "cylinder";
    }
    if (!line || s <= 0 || s >= t) {
        return holds(refused(cone), "no cone");
    }
    const SpacePoint way = minus(p, axis.origin);
    const RootSum along = space_dot(way, axis.direction);
    return holds(quadric_value(*cone, p).sign() == (z(s, t) * space_dot(way, way) * space_dot(axis.direction, axis.direction) - along * along).sign() && quadric_kind(*cone) == QuadricKind::cone && quadric_centre(*cone) == axis.origin, "cone");
}

}  // namespace

auto main() -> int {
    const auto points = [](std::size_t count, i64 most) { return fuzz::vectors_of(fuzz::integers(-most, most), 3 * count, 3 * count); };
    const auto ten = fuzz::vectors_of(fuzz::integers(-2, 2), 10, 10);
    const auto few = fuzz::vectors_of(fuzz::integers(0, 1), 10, 10);
    const auto small = fuzz::integers(-3, 3);
    const auto form = fuzz::integers(0, 16);
    const auto square = fuzz::integers(-3, 6);
    const auto below = fuzz::integers(1, 6);
    return fuzz::Suite("fuzz: nimblecas.quadrics", 150)
        .function("quadric_through", nine_points, points(9, 3), small, below)
        .function("quadric_of_sphere", round, points(3, 4), small, below)
        .function("quadric_of_planes", round, points(3, 4), small, below)
        .function("round_cylinder", round, points(3, 4), small, below)
        .function("round_cone", round, points(3, 4), small, below)
        .function("quadric_value", kinds, points(5, 3), form, small)
        .function("quadric_kind", kinds, points(5, 3), form, small)
        .function("quadric_centre", kinds, points(5, 3), form, small)
        .function("map_quadric", kinds, points(5, 3), form, small)
        .function("ellipsoid_volume_over_pi", kinds, points(5, 3), fuzz::integers(0, 1), small)
        .function("quadric_axes", axes, points(2, 2), square, square, square, small)
        .function("line_meets_quadric", incidence, ten, points(3, 3), small, small)
        .function("quadric_polar_plane", incidence, ten, points(3, 3), small, small)
        .function("quadric_pole", incidence, few, points(3, 3), small, small)
        .function("quadric_section", incidence, ten, points(3, 3), small, small)
        .function("lines_on_quadric", incidence, few, points(3, 3), small, small)
        .run();
}
