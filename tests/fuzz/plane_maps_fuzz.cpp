// Fuzz tests for nimblecas.plane_maps (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Images of points by the definition of each map, and the laws that maps keep: lines, conics, midpoints
// and cross ratios.

import std;
import nimblecas.core;
import nimblecas.plane_maps;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.conics;
import nimblecas.plane_geometry;
import nimblecas.root_sums;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::geometry;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(i64 n, i64 d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(i64 n, i64 d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto point(const Numbers& n, std::size_t i) -> PlanePoint { return plane_point(q(n.at(2 * i)), q(n.at(2 * i + 1))); }
auto map_of(const Numbers& m) -> PlaneMap { return {.rows = {{{z(m.at(0)), z(m.at(1)), z(m.at(2))}, {z(m.at(3)), z(m.at(4)), z(m.at(5))}, {z(m.at(6)), z(m.at(7)), z(m.at(8))}}}}; }
auto determinant(const Numbers& m) -> i64 {
    return m.at(0) * (m.at(4) * m.at(8) - m.at(5) * m.at(7)) - m.at(1) * (m.at(3) * m.at(8) - m.at(5) * m.at(6)) + m.at(2) * (m.at(3) * m.at(7) - m.at(4) * m.at(6));
}
auto at_infinity(const Numbers& m, i64 x, i64 y) -> bool { return m.at(6) * x + m.at(7) * y + m.at(8) == 0; }
constexpr auto kDomain = std::unexpected(MathError::domain_error);
auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }
auto moved(const PlanePoint& p, const PlanePoint& step) -> PlanePoint { return {.x = p.x + step.x, .y = p.y + step.y}; }
auto same(const Result<PlaneMap>& f, const PlaneMap& g) -> bool { return f && same_plane_map(*f, g) == true; }

auto simple_maps(const Numbers& n, i64 a, i64 b, i64 c, i64 k) -> fuzz::Verdict {
    const PlanePoint p = point(n, 0);
    const PlanePoint centre = point(n, 1);
    const PlaneLine axis{.a = z(a), .b = z(b), .c = z(c)};
    const RootSum factor = z(k, 2);
    if (map_point(plane_translation(centre), p) != moved(p, centre)) {
        return "translation";
    }
    const PlaneMap turn = plane_rotation(centre, angle_of_steps(k));
    const auto image = map_point(turn, p);
    if (!image) { return "map_point gives an error"; }
    if (squared_distance(*image, centre) != squared_distance(p, centre) || map_point(turn, centre) != centre || (p != centre && angle_at(p, centre, *image) != angle_of_steps(k))) {
        return "rotation";
    }
    const auto scaled = plane_scaling(centre, factor);
    if (k == 0 ? !refused(scaled) : map_point(*scaled, p) != point_between(centre, p, factor)) {
        return "scaling";
    }
    const auto stretch = plane_stretch(axis, factor);
    const auto shear = plane_shear(axis, factor);
    if (a == 0 && b == 0) {
        return holds(refused(stretch) && refused(shear), "no axis");
    }
    const auto foot = foot_on_line(axis, p);
    if (!foot) { return "foot_on_line gives an error"; }
    if (k == 0 ? !refused(stretch) : map_point(*stretch, p) != point_between(*foot, p, factor)) {
        return "stretch";
    }
    // The distance from the axis stays, and the step is this distance times the factor.
    const auto slid = map_point(*shear, p);
    const auto side = side_of_line(axis, p);
    if (!slid || !side) { return "map_point or side_of_line gives an error"; }
    const RootSum way = (slid->x - p.x) * z(b) - (slid->y - p.y) * z(a);
    return holds(squared_distance(*slid, p) == factor * factor * squared_distance(*foot, p) && way.sign() == *side * factor.sign() && foot_on_line(axis, *slid) == moved(*foot, {.x = slid->x - p.x, .y = slid->y - p.y}), "shear");
}
auto images(const Numbers& m, const Numbers& other, const Numbers& n) -> fuzz::Verdict {
    const PlaneMap f = map_of(m);
    const PlanePoint p = point(n, 0);
    if (determinant(m) == 0) {
        return holds(refused(map_point(f, p)) && refused(inverse_plane_map(f)) && plane_map_kind(f) == kDomain && refused(plane_map_after(f, map_of(other))) && same_plane_map(f, f) == kDomain && area_factor(f) == kDomain && affine_fixed_point(f) == kDomain && refused(plane_motion(f)) && refused(map_line(f, {.a = z(1), .b = {}, .c = {}})), "no inverse");
    }
    const auto image = map_point(f, p);
    if (at_infinity(m, n.at(0), n.at(1))) {
        return holds(image == kDomain, "a point at infinity");
    }
    if (!image || image->x * z(m.at(6) * n.at(0) + m.at(7) * n.at(1) + m.at(8)) != z(m.at(0) * n.at(0) + m.at(1) * n.at(1) + m.at(2))) {
        return "image";
    }
    const auto back = inverse_plane_map(f);
    if (!back) { return "inverse_plane_map gives an error"; }
    if (map_point(*back, *image) != p || !same(plane_map_after(f, *back), plane_translation({})) || !same(inverse_plane_map(*back), f)) {
        return "inverse";
    }
    if (determinant(other) != 0) {
        const PlaneMap g = map_of(other);
        const auto first = map_point(g, *image);
        const auto both = plane_map_after(g, f);
        if (!both || map_point(*both, p) != first) {
            return "after";
        }
        const bool equal = [&] {
            for (std::size_t i = 0; i < 9; ++i) {
                for (std::size_t j = 0; j < i; ++j) {
                    if (m.at(i) * other.at(j) != m.at(j) * other.at(i)) {
                        return false;
                    }
                }
            }
            return true;
        }();
        if (same_plane_map(f, g) != equal) {
            return "same map";
        }
    }
    // A line through p and another point, and a conic through five.
    const PlanePoint r = point(n, 1);
    const auto far = map_point(f, r);
    if (p != r && far) {
        const auto line_through_result = line_through(p, r);
        if (!line_through_result) { return "line_through gives an error"; }
        const auto line = map_line(f, *line_through_result);
        if (!line || side_of_line(*line, *image) != 0 || side_of_line(*line, *far) != 0) {
            return "line";
        }
    }
    const auto conic = conic_through({p, r, point(n, 2), point(n, 3), point(n, 4)});
    if (conic) {
        const auto k = map_conic(f, *conic);
        const auto all = [&](std::size_t i) { return !k || map_point(f, point(n, i)).transform([&](const auto& on) { return conic_value(*k, on).is_zero(); }).value_or(true); };
        const bool affine = m.at(6) == 0 && m.at(7) == 0;
        if (!all(0) || !all(1) || !all(2) || !all(3) || !all(4) || (affine && (!k || (conic_kind(*k) != conic_kind(*conic) && conic_kind(*k) != ConicKind::circle && conic_kind(*conic) != ConicKind::circle)))) {
            return "conic";
        }
    }
    return fuzz::pass();
}
auto affine_maps(const Numbers& n, i64 a, i64 b) -> fuzz::Verdict {
    const std::array from{point(n, 0), point(n, 1), point(n, 2)};
    const std::array to{point(n, 3), point(n, 4), point(n, 5)};
    const auto f = affine_plane_map(from, to);
    if (turn_of(from[0], from[1], from[2]) == 0 || turn_of(to[0], to[1], to[2]) == 0) {
        return holds(refused(f), "three points on a line");
    }
    const auto barycentric = [&](const std::array<PlanePoint, 3>& t) { return point_between(point_between(t[0], t[1], z(a)), t[2], z(b, 2)); };
    if (map_point(*f, from[0]) != to[0] || map_point(*f, from[1]) != to[1] || map_point(*f, from[2]) != to[2] || map_point(*f, barycentric(from)) != barycentric(to)) {
        return "three points";
    }
    const auto area = [](const std::array<PlanePoint, 3>& t) { return (t[1].x - t[0].x) * (t[2].y - t[0].y) - (t[1].y - t[0].y) * (t[2].x - t[0].x); };
    const auto area_factor_result = area_factor(*f);
    if (!area_factor_result) { return "area_factor gives an error"; }
    if (*area_factor_result * area(from) != area(to)) {
        return "area";
    }
    // Similar if the three sides grow alike, and a motion if they stay.
    const std::array sides{squared_distance(from[0], from[1]), squared_distance(from[1], from[2]), squared_distance(from[2], from[0])};
    const std::array grown{squared_distance(to[0], to[1]), squared_distance(to[1], to[2]), squared_distance(to[2], to[0])};
    const bool similar = sides[0] * grown[1] == sides[1] * grown[0] && sides[0] * grown[2] == sides[2] * grown[0];
    const auto kind = plane_map_kind(*f);
    if (!kind) { return "plane_map_kind gives an error"; }
    if (similar ? (sides[0] == grown[0]) != (*kind < PlaneMapKind::similarity) || *kind > PlaneMapKind::similarity : *kind != PlaneMapKind::affine) {
        return "kind";
    }
    const auto fixed = affine_fixed_point(*f);
    return holds(fixed ? map_point(*f, *fixed) == *fixed : fixed == kDomain && ((*f).rows[0][0] - z(1)) * ((*f).rows[1][1] - z(1)) == (*f).rows[0][1] * (*f).rows[1][0], "fixed point");
}
auto projective(const Numbers& n, i64 s, i64 t) -> fuzz::Verdict {
    const std::array from{point(n, 0), point(n, 1), point(n, 2), point(n, 3)};
    const std::array to{point(n, 4), point(n, 5), point(n, 6), point(n, 7)};
    const auto general = [](const std::array<PlanePoint, 4>& p) { return turn_of(p[0], p[1], p[2]) != 0 && turn_of(p[0], p[1], p[3]) != 0 && turn_of(p[0], p[2], p[3]) != 0 && turn_of(p[1], p[2], p[3]) != 0; };
    const auto f = projective_plane_map(from, to);
    if (!general(from) || !general(to)) {
        return holds(refused(f), "three on a line");
    }
    if (!f || map_point(*f, from[0]) != to[0] || map_point(*f, from[1]) != to[1] || map_point(*f, from[2]) != to[2] || map_point(*f, from[3]) != to[3]) {
        return "four points";
    }
    // Points of the line through the first two, by their places s / 2 and t / 2.
    const PlanePoint c = point_between(from[0], from[1], z(s, 2));
    const PlanePoint d = point_between(from[0], from[1], z(t, 2));
    const auto ratio = plane_cross_ratio(from[0], from[1], c, d);
    if (t == 0 || s == 2) {
        return holds(ratio == kDomain, "no cross ratio");
    }
    if (ratio != z(s * (t - 2), (s - 2) * t)) {
        return "cross ratio";
    }
    const auto e = harmonic_point(from[0], from[1], c);
    if (s == 0 || s == 1 ? e != kDomain : plane_cross_ratio(from[0], from[1], c, *e) != z(-1)) {
        return "harmonic point";
    }
    const auto c_image = map_point(*f, c);
    const auto d_image = map_point(*f, d);
    return holds(!c_image || !d_image || plane_cross_ratio(to[0], to[1], *c_image, *d_image) == ratio, "cross ratio of the images");
}
auto motions(const Numbers& n, i64 k, i64 a, i64 b, i64 c, i64 mirrored) -> fuzz::Verdict {
    if (a == 0 && b == 0) {
        return fuzz::skip();
    }
    const PlaneLine axis{.a = z(a), .b = z(b), .c = z(c)};
    const PlaneMap turn = plane_rotation(point(n, 0), angle_of_steps(k));
    const auto mirror = plane_stretch(axis, z(-1));
    if (!mirror) { return "plane_stretch gives an error"; }
    if (map_point(*mirror, point(n, 1)) != mirror_in_line(axis, point(n, 1))) {
        return "mirror";
    }
    const PlaneMap f = (mirrored == 0 ? plane_map_after(plane_translation(point(n, 1)), turn) : plane_map_after(*mirror, turn)).value_or(PlaneMap{});
    const auto m = plane_motion(f);
    if (!m) { return "plane_motion gives an error"; }
    if (plane_map_kind(f) != m->kind || area_factor(f) != z(mirrored == 0 ? 1 : -1)) {
        return "kind";
    }
    // Made again from its parts.
    switch (m->kind) {
        case PlaneMapKind::identity: return holds(same(f, plane_translation({})) && m->step == PlanePoint{}, "identity");
        case PlaneMapKind::translation: return holds(same(f, plane_translation(m->step)) && m->step != PlanePoint{}, "translation");
        case PlaneMapKind::rotation: return holds(same(f, plane_rotation(m->centre, m->angle)) && m->angle != angle_of_steps(0), "rotation");
        case PlaneMapKind::reflection: return plane_stretch(m->axis, z(-1)).transform([&](const auto& value) -> fuzz::Verdict { return holds(same(f, value) && m->step == PlanePoint{}, "reflection"); }).value_or(fuzz::Verdict{"plane_stretch gives an error"});
        case PlaneMapKind::glide_reflection: return plane_stretch(m->axis, z(-1)).transform([&](const auto& value) -> fuzz::Verdict { return holds(same(plane_map_after(plane_translation(m->step), value), f) && m->step != PlanePoint{} && (m->step.x * m->axis.a + m->step.y * m->axis.b).is_zero(), "glide reflection"); }).value_or(fuzz::Verdict{"plane_stretch gives an error"});
        default: return "not a motion";
    }
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::integers(-4, 4);
    const auto points = [&](std::size_t count) { return fuzz::vectors_of(fuzz::integers(-4, 4), 2 * count, 2 * count); };
    const auto matrix = fuzz::vectors_of(fuzz::integers(-2, 2), 9, 9);
    const auto steps = fuzz::integers(-12, 12);
    const auto coin = fuzz::integers(0, 1);
    return fuzz::Suite("fuzz: nimblecas.plane_maps", 200)
        .function("plane_translation", simple_maps, points(2), small, small, small, steps)
        .function("plane_rotation", simple_maps, points(2), small, small, small, steps)
        .function("plane_stretch", simple_maps, points(2), small, small, small, steps)
        .function("plane_shear", simple_maps, points(2), small, small, small, steps)
        .function("plane_scaling", simple_maps, points(2), small, small, small, steps)
        .function("affine_plane_map", affine_maps, points(6), small, small)
        .function("projective_plane_map", projective, points(8), small, small)
        .function("plane_map_after", images, matrix, matrix, points(5))
        .function("inverse_plane_map", images, matrix, matrix, points(5))
        .function("same_plane_map", images, matrix, fuzz::vectors_of(fuzz::integers(1, 2), 9, 9), points(5))
        .function("map_point", images, matrix, matrix, points(5))
        .function("map_line", images, matrix, matrix, points(5))
        .function("map_conic", images, matrix, matrix, points(5))
        .function("plane_map_kind", affine_maps, fuzz::vectors_of(fuzz::integers(0, 2), 12, 12), small, small)
        .function("area_factor", affine_maps, points(6), small, small)
        .function("plane_motion", motions, points(2), steps, small, small, small, coin)
        .function("affine_fixed_point", affine_maps, points(6), small, small)
        .function("plane_cross_ratio", projective, points(8), small, small)
        .function("harmonic_point", projective, points(8), small, small)
        .run();
}
