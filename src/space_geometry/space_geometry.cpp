// Exact geometry of space.
// @author Olumuyiwa Oluwasanmi

module nimblecas.space_geometry;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.root_sums;

namespace nimblecas::geometry {

namespace {

using Spot = std::optional<SpacePoint>;

auto number(std::int64_t n) -> RootSum { return RootSum::from_int(n); }
auto part(const RootSum& x, std::int64_t n) -> RootSum { return x.scale(BigRational::make(BigInt::from_i64(1), BigInt::from_i64(n)).value_or(BigRational{})); }
auto plus(const SpacePoint& p, const SpacePoint& q) -> SpacePoint { return {.x = p.x + q.x, .y = p.y + q.y, .z = p.z + q.z}; }
auto minus(const SpacePoint& p, const SpacePoint& q) -> SpacePoint { return {.x = p.x - q.x, .y = p.y - q.y, .z = p.z - q.z}; }
auto times(const SpacePoint& p, const RootSum& s) -> SpacePoint { return {.x = p.x * s, .y = p.y * s, .z = p.z * s}; }
auto square(const SpacePoint& p) -> RootSum { return space_dot(p, p); }
auto none(const SpacePoint& p) -> bool { return p.x.is_zero() && p.y.is_zero() && p.z.is_zero(); }

auto proper(const SpacePlane& e) -> bool { return !none(e.normal); }
auto proper(const SpaceLine& l) -> bool { return !none(l.direction); }
auto proper(const SpaceSphere& s) -> bool { return s.squared_radius.sign() >= 0; }
auto value_at(const SpacePlane& e, const SpacePoint& p) -> RootSum { return space_dot(e.normal, p) + e.d; }
auto across(const SpacePoint& normal, const SpacePoint& p) -> SpacePlane { return {.normal = normal, .d = -space_dot(normal, p)}; }

template <class T>
auto outside_domain() -> Result<T> { return make_error<T>(MathError::domain_error); }

// The centre of the sphere through the origin and u, v, w is n / (2 det), for this n.
auto centre_numerator(const SpacePoint& u, const SpacePoint& v, const SpacePoint& w) -> SpacePoint {
    return plus(plus(times(space_cross(v, w), square(u)), times(space_cross(w, u), square(v))), times(space_cross(u, v), square(w)));
}
auto area_of(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c) -> Result<RootSum> {
    return square(space_cross(minus(b, a), minus(c, a))).root().transform([](const RootSum& r) { return part(r, 2); });
}
auto face_areas(const SpaceTetrahedron& t) -> Result<std::array<RootSum, 4>> {
    return area_of(t[1], t[2], t[3]).and_then([&](const RootSum& a) {
        return area_of(t[0], t[2], t[3]).and_then([&](const RootSum& b) {
            return area_of(t[0], t[1], t[3]).and_then([&](const RootSum& c) { return area_of(t[0], t[1], t[2]).transform([&](const RootSum& d) { return std::array{a, b, c, d}; }); });
        });
    });
}

}  // namespace

auto space_point(const BigRational& x, const BigRational& y, const BigRational& z) -> SpacePoint {
    return {.x = RootSum::from_rational(x), .y = RootSum::from_rational(y), .z = RootSum::from_rational(z)};
}

// ---- Vectors and points -------------------------------------------------------------------------

auto space_dot(const SpacePoint& u, const SpacePoint& v) -> RootSum { return u.x * v.x + u.y * v.y + u.z * v.z; }
auto space_cross(const SpacePoint& u, const SpacePoint& v) -> SpacePoint {
    return {.x = u.y * v.z - u.z * v.y, .y = u.z * v.x - u.x * v.z, .z = u.x * v.y - u.y * v.x};
}
auto space_point_between(const SpacePoint& p, const SpacePoint& q, const RootSum& t) -> SpacePoint { return plus(p, times(minus(q, p), t)); }
auto squared_space_distance(const SpacePoint& p, const SpacePoint& q) -> RootSum { return square(minus(p, q)); }
auto six_volumes(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c, const SpacePoint& d) -> RootSum {
    return space_dot(space_cross(minus(b, a), minus(c, a)), minus(d, a));
}
auto side_of_sphere(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c, const SpacePoint& d, const SpacePoint& e) -> Result<int> {
    const RootSum volume = six_volumes(a, b, c, d);
    if (volume.is_zero()) {
        return outside_domain<int>();
    }
    // |p|^2 = p . n / det on the sphere, for p = e - a.
    const SpacePoint p = minus(e, a);
    const SpacePoint n = centre_numerator(minus(b, a), minus(c, a), minus(d, a));
    return (space_dot(p, n) - square(p) * volume).sign() * volume.sign();
}
auto on_one_space_line(std::span<const SpacePoint> points) -> bool {
    const auto other = std::ranges::find_if(points, [&](const SpacePoint& p) { return p != points.front(); });
    return other == points.end() || std::ranges::all_of(points, [&](const SpacePoint& p) { return none(space_cross(minus(*other, points.front()), minus(p, points.front()))); });
}
auto on_one_plane(std::span<const SpacePoint> points) -> bool {
    if (on_one_space_line(points)) {
        return true;
    }
    const SpacePoint& a = points.front();
    const auto second = std::ranges::find_if(points, [&](const SpacePoint& p) { return p != a; });
    const auto third = std::ranges::find_if(points, [&](const SpacePoint& p) { return !none(space_cross(minus(*second, a), minus(p, a))); });
    return std::ranges::all_of(points, [&](const SpacePoint& p) { return six_volumes(a, *second, *third, p).is_zero(); });
}

// ---- Planes and lines --------------------------------------------------------------------------

auto plane_through(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c) -> Result<SpacePlane> {
    return plane_across(space_cross(minus(b, a), minus(c, a)), a);
}
auto plane_across(const SpacePoint& normal, const SpacePoint& p) -> Result<SpacePlane> {
    return none(normal) ? outside_domain<SpacePlane>() : Result<SpacePlane>{across(normal, p)};
}
auto space_line_through(const SpacePoint& p, const SpacePoint& q) -> Result<SpaceLine> {
    return p == q ? outside_domain<SpaceLine>() : Result<SpaceLine>{SpaceLine{.origin = p, .direction = minus(q, p)}};
}
auto side_of_plane(const SpacePlane& e, const SpacePoint& p) -> Result<int> { return proper(e) ? Result<int>{value_at(e, p).sign()} : outside_domain<int>(); }
auto foot_on_plane(const SpacePlane& e, const SpacePoint& p) -> Result<SpacePoint> {
    return proper(e) ? value_at(e, p).divide(square(e.normal)).transform([&](const RootSum& t) { return minus(p, times(e.normal, t)); }) : outside_domain<SpacePoint>();
}
auto mirror_in_plane(const SpacePlane& e, const SpacePoint& p) -> Result<SpacePoint> {
    return foot_on_plane(e, p).transform([&](const SpacePoint& foot) { return space_point_between(p, foot, number(2)); });
}
auto foot_on_space_line(const SpaceLine& l, const SpacePoint& p) -> Result<SpacePoint> {
    if (!proper(l)) {
        return outside_domain<SpacePoint>();
    }
    return space_dot(minus(p, l.origin), l.direction).divide(square(l.direction)).transform([&](const RootSum& t) { return plus(l.origin, times(l.direction, t)); });
}
auto plane_meets_plane(const SpacePlane& e, const SpacePlane& f) -> Result<std::optional<SpaceLine>> {
    using Line = std::optional<SpaceLine>;
    if (!proper(e) || !proper(f)) {
        return outside_domain<Line>();
    }
    const SpacePoint direction = space_cross(e.normal, f.normal);
    if (none(direction)) {
        const bool same = none(minus(times(e.normal, f.d), times(f.normal, e.d)));
        return same ? outside_domain<Line>() : Result<Line>{Line{}};
    }
    // The common point that is nearest to the origin.
    const SpacePoint point = space_cross(minus(times(e.normal, f.d), times(f.normal, e.d)), direction);
    return square(direction).reciprocal().transform([&](const RootSum& r) { return Line{SpaceLine{.origin = times(point, r), .direction = direction}}; });
}
auto line_meets_plane(const SpaceLine& l, const SpacePlane& e) -> Result<std::optional<SpacePoint>> {
    if (!proper(l) || !proper(e)) {
        return outside_domain<Spot>();
    }
    const RootSum slope = space_dot(e.normal, l.direction);
    const RootSum value = value_at(e, l.origin);
    if (slope.is_zero()) {
        return value.is_zero() ? outside_domain<Spot>() : Result<Spot>{Spot{}};
    }
    return value.divide(slope).transform([&](const RootSum& t) { return Spot{minus(l.origin, times(l.direction, t))}; });
}
auto space_line_meets_line(const SpaceLine& l, const SpaceLine& m) -> Result<std::optional<SpacePoint>> {
    if (!proper(l) || !proper(m)) {
        return outside_domain<Spot>();
    }
    const SpacePoint gap = minus(m.origin, l.origin);
    const SpacePoint normal = space_cross(l.direction, m.direction);
    if (none(normal)) {
        return none(space_cross(gap, l.direction)) ? outside_domain<Spot>() : Result<Spot>{Spot{}};
    }
    if (!space_dot(gap, normal).is_zero()) {
        return Spot{};
    }
    return nearest_points_of_lines(l, m).transform([](const std::array<SpacePoint, 2>& p) { return Spot{p[0]}; });
}
auto nearest_points_of_lines(const SpaceLine& l, const SpaceLine& m) -> Result<std::array<SpacePoint, 2>> {
    if (!proper(l) || !proper(m)) {
        return outside_domain<std::array<SpacePoint, 2>>();
    }
    const SpacePoint normal = space_cross(l.direction, m.direction);
    if (none(normal)) {
        return foot_on_space_line(m, l.origin).transform([&](const SpacePoint& foot) { return std::array{l.origin, foot}; });
    }
    const SpacePoint gap = minus(m.origin, l.origin);
    return square(normal).reciprocal().transform([&](const RootSum& r) {
        const RootSum s = space_dot(space_cross(gap, m.direction), normal) * r;
        const RootSum t = space_dot(space_cross(gap, l.direction), normal) * r;
        return std::array{plus(l.origin, times(l.direction, s)), plus(m.origin, times(m.direction, t))};
    });
}

// ---- Angles -----------------------------------------------------------------------------------

auto cosine_between(const SpacePoint& u, const SpacePoint& v) -> Result<RootSum> {
    if (none(u) || none(v)) {
        return outside_domain<RootSum>();
    }
    return (square(u) * square(v)).root().and_then([&](const RootSum& r) { return space_dot(u, v).divide(r); });
}
auto dihedral_cosine(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c, const SpacePoint& d) -> Result<RootSum> {
    const SpacePoint edge = minus(b, a);
    return cosine_between(space_cross(edge, minus(c, a)), space_cross(edge, minus(d, a)));
}
auto solid_angle_at(const SpacePoint& o, const SpacePoint& a, const SpacePoint& b, const SpacePoint& c) -> Result<double> {
    const RootSum volume = six_volumes(o, a, b, c);
    if (volume.is_zero()) {
        return outside_domain<double>();
    }
    const SpacePoint u = minus(a, o);
    const SpacePoint v = minus(b, o);
    const SpacePoint w = minus(c, o);
    // Van Oosterom and Strackee: tan(angle / 2) = |det| / (|u||v||w| + (u.v)|w| + (v.w)|u| + (w.u)|v|).
    return square(u).root().and_then([&](const RootSum& p) {
        return square(v).root().and_then([&](const RootSum& q) {
            return square(w).root().and_then([&](const RootSum& r) {
                const RootSum below = p * q * r + space_dot(u, v) * r + space_dot(v, w) * p + space_dot(w, u) * q;
                const RootSum above = volume.sign() > 0 ? volume : -volume;
                return above.approximate().and_then([&](double y) { return below.approximate().transform([&](double x) { return 2 * std::atan2(y, x); }); });
            });
        });
    });
}

// ---- Spheres -----------------------------------------------------------------------------------

auto sphere_through(const SpacePoint& a, const SpacePoint& b, const SpacePoint& c, const SpacePoint& d) -> Result<SpaceSphere> {
    const RootSum volume = six_volumes(a, b, c, d);
    if (volume.is_zero()) {
        return outside_domain<SpaceSphere>();
    }
    return volume.reciprocal().transform([&](const RootSum& r) {
        const SpacePoint out = times(centre_numerator(minus(b, a), minus(c, a), minus(d, a)), part(r, 2));
        return SpaceSphere{.centre = plus(a, out), .squared_radius = square(out)};
    });
}
auto line_meets_sphere(const SpaceLine& l, const SpaceSphere& s) -> Result<std::vector<SpacePoint>> {
    using Points = std::vector<SpacePoint>;
    if (!proper(l) || !proper(s)) {
        return outside_domain<Points>();
    }
    const RootSum size = square(l.direction);
    const SpacePoint gap = minus(s.centre, l.origin);
    const RootSum middle = space_dot(gap, l.direction);
    const RootSum inside = middle * middle - size * (square(gap) - s.squared_radius);
    if (inside.sign() < 0) {
        return Points{};
    }
    return size.reciprocal().and_then([&](const RootSum& r) {
        return inside.root().transform([&](const RootSum& root) {
            const auto at = [&](const RootSum& t) { return plus(l.origin, times(l.direction, t * r)); };
            return root.is_zero() ? Points{at(middle)} : Points{at(middle - root), at(middle + root)};
        });
    });
}
auto plane_meets_sphere(const SpacePlane& e, const SpaceSphere& s) -> Result<std::optional<SpaceCircle>> {
    using Circle = std::optional<SpaceCircle>;
    if (!proper(e) || !proper(s)) {
        return outside_domain<Circle>();
    }
    return foot_on_plane(e, s.centre).transform([&](const SpacePoint& foot) {
        const RootSum rest = s.squared_radius - squared_space_distance(foot, s.centre);
        return rest.sign() < 0 ? Circle{} : Circle{SpaceCircle{.centre = foot, .normal = e.normal, .squared_radius = rest}};
    });
}
auto sphere_meets_sphere(const SpaceSphere& s, const SpaceSphere& t) -> Result<std::optional<SpaceCircle>> {
    if (!proper(s) || !proper(t) || s == t) {
        return outside_domain<std::optional<SpaceCircle>>();
    }
    if (s.centre == t.centre) {
        return std::optional<SpaceCircle>{};
    }
    // The plane of the points with the same power for both.
    const SpacePlane e{.normal = times(minus(t.centre, s.centre), number(2)), .d = square(s.centre) - s.squared_radius - square(t.centre) + t.squared_radius};
    return plane_meets_sphere(e, s);
}
auto polar_plane(const SpaceSphere& s, const SpacePoint& p) -> Result<SpacePlane> {
    if (s.squared_radius.sign() <= 0 || p == s.centre) {
        return outside_domain<SpacePlane>();
    }
    SpacePlane e = across(minus(p, s.centre), s.centre);
    e.d = e.d - s.squared_radius;
    return e;
}

// ---- Tetrahedra -------------------------------------------------------------------------------

auto tetrahedron_measures(const SpaceTetrahedron& t) -> Result<TetrahedronMeasures> {
    return sphere_through(t[0], t[1], t[2], t[3]).and_then([&](const SpaceSphere& round) {
        return face_areas(t).and_then([&](const std::array<RootSum, 4>& faces) {
            const RootSum six = six_volumes(t[0], t[1], t[2], t[3]);
            const RootSum volume = part(six.sign() > 0 ? six : -six, 6);
            const RootSum surface = faces[0] + faces[1] + faces[2] + faces[3];
            return (number(3) * volume).divide(surface).transform([&](const RootSum& inradius) {
                return TetrahedronMeasures{.volume = volume, .faces = faces, .surface = surface, .inradius = inradius, .squared_circumradius = round.squared_radius};
            });
        });
    });
}
auto tetrahedron_insphere(const SpaceTetrahedron& t) -> Result<SpaceSphere> {
    return tetrahedron_measures(t).and_then([&](const TetrahedronMeasures& m) {
        // Each corner with the area of the opposite face as its weight.
        SpacePoint sum;
        for (std::size_t i = 0; i < 4; ++i) {
            sum = plus(sum, times(t[i], m.faces[i]));
        }
        return m.surface.reciprocal().transform([&](const RootSum& r) { return SpaceSphere{.centre = times(sum, r), .squared_radius = m.inradius * m.inradius}; });
    });
}
auto squared_volume_from_edges(const std::array<RootSum, 6>& squares) -> RootSum {
    // The matrix of 2 u . v for the edges u, v, w from a has the determinant 8 (6 V)^2 = 288 V^2; its
    // entries follow from the law of cosines.
    const auto& [ab, ac, ad, bc, bd, cd] = squares;
    const SpacePoint u{.x = ab + ab, .y = ab + ac - bc, .z = ab + ad - bd};
    const SpacePoint v{.x = u.y, .y = ac + ac, .z = ac + ad - cd};
    const SpacePoint w{.x = u.z, .y = v.z, .z = ad + ad};
    return part(space_dot(space_cross(u, v), w), 288);
}

}  // namespace nimblecas::geometry
