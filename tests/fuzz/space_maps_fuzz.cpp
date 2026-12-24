// Fuzz tests for nimblecas.space_maps (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Images of points by the definition of each map; motions made again from their axis, angle, mirror and
// step; incidences, distances and volumes under a map.

import std;
import nimblecas.core;
import nimblecas.space_maps;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.plane_geometry;
import nimblecas.polyhedra;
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
auto point(const Numbers& n, std::size_t i) -> SpacePoint { return space_point(q(n.at(3 * i)), q(n.at(3 * i + 1)), q(n.at(3 * i + 2))); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);
auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }
auto plus(const SpacePoint& p, const SpacePoint& r) -> SpacePoint { return {.x = p.x + r.x, .y = p.y + r.y, .z = p.z + r.z}; }
auto minus(const SpacePoint& p, const SpacePoint& r) -> SpacePoint { return {.x = p.x - r.x, .y = p.y - r.y, .z = p.z - r.z}; }

auto simple_maps(const Numbers& n, i64 k, i64 d) -> fuzz::Verdict {
    const SpacePoint p = point(n, 0);
    const SpacePoint centre = point(n, 1);
    const SpacePoint u = point(n, 2);
    const RootSum factor = z(k, 2);
    if (map_space_point(space_translation(centre), p) != plus(p, centre)) {
        return "translation";
    }
    const auto scaled = space_scaling(centre, factor);
    if (k == 0 ? !refused(scaled) : map_space_point(*scaled, p) != space_point_between(centre, p, factor)) {
        return "scaling";
    }
    const SpaceLine axis{.origin = centre, .direction = u};
    const SpacePlane mirror{.normal = u, .d = z(d)};
    const auto turned = space_rotation(axis, angle_of_steps(k));
    const auto stretched = space_stretch(mirror, factor);
    if (u == SpacePoint{}) {
        return holds(refused(turned) && refused(stretched), "no axis");
    }
    if (k == 0 ? !refused(stretched) : map_space_point(*stretched, p) != foot_on_plane(mirror, p).transform([&](const auto& foot) { return space_point_between(foot, p, factor); })) {
        return "stretch";
    }
    // In the plane across the axis: r = |v| (cos, sin) from v, seen from the tip of the axis.
    const auto foot = foot_on_space_line(axis, p);
    if (!foot) { return "foot_on_space_line gives an error"; }
    const SpacePoint v = minus(p, *foot);
    const auto map_space_point_result = map_space_point(*turned, p);
    if (!map_space_point_result) { return "map_space_point gives an error"; }
    const SpacePoint w = minus(*map_space_point_result, *foot);
    const RootSum square = space_dot(v, v);
    const PlaneAngle angle = angle_of_steps(k);
    const RootSum rise = space_dot(space_cross(v, w), u);
    return holds(space_dot(w, u).is_zero() && space_dot(w, w) == square && space_dot(v, w) == square * angle.cosine && rise * rise == square * square * angle.sine * angle.sine * space_dot(u, u) && (square.is_zero() || rise.sign() == angle.sine.sign()), "rotation");
}
auto four_points(const Numbers& n, i64 a, i64 b, i64 c, i64 r) -> fuzz::Verdict {
    const std::array from{point(n, 0), point(n, 1), point(n, 2), point(n, 3)};
    const std::array to{point(n, 4), point(n, 5), point(n, 6), point(n, 7)};
    const auto f = affine_space_map(from, to);
    if (on_one_plane(from) || on_one_plane(to)) {
        return holds(refused(f), "four points on a plane");
    }
    const auto place = [&](const std::array<SpacePoint, 4>& t) { return space_point_between(space_point_between(space_point_between(t[0], t[1], z(a)), t[2], z(b)), t[3], z(c, 2)); };
    const SpacePoint p = place(from);
    const SpacePoint image = place(to);
    if (!f || map_space_point(*f, from[0]) != to[0] || map_space_point(*f, from[1]) != to[1] || map_space_point(*f, from[2]) != to[2] || map_space_point(*f, from[3]) != to[3] || map_space_point(*f, p) != image) {
        return "four points";
    }
    const auto six = [](const std::array<SpacePoint, 4>& t) { return six_volumes(t[0], t[1], t[2], t[3]); };
    const auto volume_factor_result = volume_factor(*f);
    if (!volume_factor_result) { return "volume_factor gives an error"; }
    if (*volume_factor_result * six(from) != six(to)) {
        return "volume";
    }
    const auto back = inverse_space_map(*f);
    if (!back) { return "inverse_space_map gives an error"; }
    if (*back != affine_space_map(to, from) || space_map_after(*f, *back) != space_translation({})) {
        return "inverse";
    }
    const auto space_map_after_result = space_map_after(*f, *f);
    if (!space_map_after_result) { return "space_map_after gives an error"; }
    if (map_space_point(*space_map_after_result, p) != map_space_point(*f, image)) {
        return "inverse";
    }
    const auto e = plane_through(from[0], from[1], from[2]);
    if (!e) { return "plane_through gives an error"; }
    const auto g = map_plane(*f, *e);
    if (!g) { return "map_plane gives an error"; }
    if (side_of_plane(*g, to[0]) != 0 || side_of_plane(*g, to[1]) != 0 || side_of_plane(*g, to[2]) != 0 || side_of_plane(*g, to[3]) != side_of_plane(*e, from[3]) || side_of_plane(*g, image) != side_of_plane(*e, p)) {
        return "plane";
    }
    const auto l = space_line_through(from[0], from[1]).and_then([&](const auto& value) { return map_space_line(*f, value); });
    if (!l) { return "space_line_through gives an error"; }
    if (l->origin != to[0] || l->direction != minus(to[1], to[0]) || !refused(map_plane(*f, {})) || !refused(map_space_line(*f, {}))) {
        return "line";
    }
    const auto solid = convex_polyhedron(from);
    if (!solid) { return "convex_polyhedron gives an error"; }
    const auto moved = map_polyhedron(*f, *solid);
    if (!moved) { return "map_polyhedron gives an error"; }
    if (is_convex_polyhedron(*moved) != true || moved->corners.front() != map_space_point(*f, solid->corners.front())) {
        return "polyhedron";
    }
    // The image of a sphere is one only for a similarity.
    const SpaceSphere s{.centre = from[0], .squared_radius = squared_space_distance(from[0], from[1])};
    const auto round = map_sphere(*f, s);
    const auto factor = volume_factor(*f);
    if (!factor) { return "volume_factor gives an error"; }
    const RootSum grown = squared_space_distance(to[0], to[1]);
    bool similar = true;
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            similar = similar && squared_space_distance(to.at(i), to.at(j)) * s.squared_radius == squared_space_distance(from.at(i), from.at(j)) * grown;
        }
    }
    const auto kind = space_map_kind(*f);
    if (!kind) { return "space_map_kind gives an error"; }
    if (similar ? round != SpaceSphere{.centre = to[0], .squared_radius = grown} || *kind == SpaceMapKind::affine || (*kind == SpaceMapKind::similarity) != (*factor * *factor != z(1)) : round != kDomain || *kind != SpaceMapKind::affine || !refused(space_motion(*f))) {
        return "sphere and kind";
    }
    const auto fixed = space_fixed_point(*f);
    if (fixed ? map_space_point(*f, *fixed) != *fixed : fixed != kDomain) {
        return "fixed point";
    }
    const SpaceMap none{.rows = {{point(n, 0), point(n, 1), space_point_between(point(n, 0), point(n, 1), z(r))}}, .shift = p};
    return holds(refused(inverse_space_map(none)) && refused(map_space_point(none, p)) && space_map_kind(none) == kDomain && volume_factor(none) == kDomain && refused(space_map_after(none, *f)) && refused(map_plane(none, *e)) && refused(map_space_line(none, *l)) && refused(map_sphere(none, s)) && refused(map_polyhedron(none, *solid)) && space_fixed_point(none) == kDomain && refused(space_motion(none)), "a flat map");
}
auto motions(const Numbers& n, i64 k, i64 first, i64 second) -> fuzz::Verdict {
    // Two of: a rotation, a mirror, a translation, a point inversion.
    const auto make = [&](i64 what, std::size_t at) -> Result<SpaceMap> {
        const SpacePoint p = point(n, at);
        const SpacePoint u = point(n, at + 1);
        switch (what) {
            case 0: return space_rotation({.origin = p, .direction = u}, angle_of_steps(k));
            case 1: return space_stretch({.normal = u, .d = -space_dot(u, p)}, z(-1));
            case 2: return space_translation(p);
            default: return space_scaling(p, z(-1));
        }
    };
    const auto f = make(first, 0);
    const auto g = make(second, 2);
    if (!f || !g) {
        return fuzz::skip();
    }
    const auto h = space_map_after(*f, *g);
    if (!h) { return "space_map_after gives an error"; }
    const auto kind = space_map_kind(*h);
    const auto motion = space_motion(*h);
    if (!kind || *kind >= SpaceMapKind::similarity) {
        return "not a motion";
    }
    if (!motion) {
        return motion.transform([](const SpaceMotion&) { return 0; }) == std::unexpected(MathError::not_implemented) ? fuzz::skip() : fuzz::Verdict{"error"};
    }
    const SpaceMotion& m = *motion;
    if (m.kind != *kind) {
        return "kind";
    }
    const bool turns = m.kind == SpaceMapKind::rotation || m.kind == SpaceMapKind::screw || m.kind == SpaceMapKind::rotary_reflection;
    const bool half = m.angle.cosine == z(-1);
    if (turns != (m.angle != angle_of_steps(0)) || (turns && !half && m.angle.sine.sign() <= 0) || (m.kind == SpaceMapKind::rotary_reflection && half)) {
        return "angle";
    }
    const bool moves = m.kind == SpaceMapKind::translation || m.kind == SpaceMapKind::screw || m.kind == SpaceMapKind::glide_reflection;
    if (moves != (m.step != SpacePoint{})) {
        return "step";
    }
    const SpaceMap step = space_translation(m.step);
    const auto mirror = [&] { return space_stretch(m.mirror, z(-1)); };
    const auto turn = [&] { return space_rotation(m.axis, m.angle); };
    switch (m.kind) {
        case SpaceMapKind::identity:
        case SpaceMapKind::translation: return holds(*h == step, "translation");
        case SpaceMapKind::rotation: return holds(turn() == *h, "rotation");
        case SpaceMapKind::screw: return holds(turn() && space_map_after(step, *turn()) == *h && space_cross(m.step, m.axis.direction) == SpacePoint{}, "screw");
        case SpaceMapKind::reflection: return holds(mirror() == *h, "reflection");
        case SpaceMapKind::glide_reflection: return mirror().transform([&](const auto& value) -> fuzz::Verdict { return holds(space_map_after(step, value) == *h && space_dot(m.step, m.mirror.normal).is_zero(), "glide reflection"); }).value_or(fuzz::Verdict{"mirror gives an error"});
        case SpaceMapKind::rotary_reflection: return mirror().transform([&](const auto& value) -> fuzz::Verdict { return holds(turn() && space_map_after(value, *turn()) == *h && map_space_point(*h, m.centre) == m.centre && space_cross(m.mirror.normal, m.axis.direction) == SpacePoint{}, "rotary reflection"); }).value_or(fuzz::Verdict{"mirror gives an error"});
        case SpaceMapKind::point_inversion: return holds(space_scaling(m.centre, z(-1)) == *h, "point inversion");
        default: return "kind";
    }
}

}  // namespace

auto main() -> int {
    const auto points = [](std::size_t count, i64 most) { return fuzz::vectors_of(fuzz::integers(-most, most), 3 * count, 3 * count); };
    const auto small = fuzz::integers(-3, 3);
    const auto steps = fuzz::integers(-12, 12);
    const auto kind = fuzz::integers(0, 3);
    return fuzz::Suite("fuzz: nimblecas.space_maps", 200)
        .function("space_translation", simple_maps, points(3, 4), steps, small)
        .function("space_rotation", simple_maps, points(3, 4), steps, small)
        .function("space_stretch", simple_maps, points(3, 4), steps, small)
        .function("space_scaling", simple_maps, points(3, 4), steps, small)
        .function("affine_space_map", four_points, points(8, 3), small, small, small, small)
        .function("space_map_after", four_points, points(8, 3), small, small, small, small)
        .function("inverse_space_map", four_points, points(8, 3), small, small, small, small)
        .function("map_space_point", four_points, points(8, 3), small, small, small, small)
        .function("map_plane", four_points, points(8, 3), small, small, small, small)
        .function("map_space_line", four_points, points(8, 3), small, small, small, small)
        .function("map_sphere", four_points, points(8, 1), small, small, small, small)
        .function("map_polyhedron", four_points, points(8, 3), small, small, small, small)
        .function("space_map_kind", motions, points(4, 2), steps, kind, kind)
        .function("volume_factor", four_points, points(8, 3), small, small, small, small)
        .function("space_motion", motions, points(4, 2), steps, kind, kind)
        .function("space_fixed_point", four_points, points(8, 3), small, small, small, small)
        .run();
}
