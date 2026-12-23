// Exact maps of the plane.
// @author Olumuyiwa Oluwasanmi

module nimblecas.plane_maps;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.conics;
import nimblecas.plane_geometry;
import nimblecas.root_sums;

namespace nimblecas::geometry {

namespace {

using Row = std::array<RootSum, 3>;
using Rows = std::array<Row, 3>;

template <class T>
auto outside_domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
auto number(std::int64_t n) -> RootSum { return RootSum::from_int(n); }
auto half(const RootSum& x) -> RootSum { return x.scale(BigRational::make(BigInt::from_i64(1), BigInt::from_i64(2)).value_or(BigRational{})); }
auto row_of(const PlanePoint& p) -> Row { return {p.x, p.y, number(1)}; }
auto dot(const Row& u, const Row& v) -> RootSum { return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]; }
auto cross(const Row& u, const Row& v) -> Row { return {u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]}; }
auto times(const Row& u, const RootSum& s) -> Row { return {u[0] * s, u[1] * s, u[2] * s}; }
auto turned(const Rows& m) -> Rows { return {{{m[0][0], m[1][0], m[2][0]}, {m[0][1], m[1][1], m[2][1]}, {m[0][2], m[1][2], m[2][2]}}}; }
auto product(const Rows& m, const Rows& n) -> Rows {
    const Rows columns = turned(n);
    Rows out;
    std::ranges::transform(m, out.begin(), [&](const Row& u) { return Row{dot(u, columns[0]), dot(u, columns[1]), dot(u, columns[2])}; });
    return out;
}
auto determinant(const Rows& m) -> RootSum { return dot(m[0], cross(m[1], m[2])); }
// Its product with m is the determinant times 1; its rows are lines through two columns of m.
auto adjugate(const Rows& m) -> Rows {
    const Rows columns = turned(m);
    return {{cross(columns[1], columns[2]), cross(columns[2], columns[0]), cross(columns[0], columns[1])}};
}
auto is_affine(const Rows& m) -> bool { return m[2][0].is_zero() && m[2][1].is_zero(); }
// The map if it can be inverted, with the last row (0, 0, 1) if it is affine.
auto checked(const PlaneMap& f) -> Result<PlaneMap> {
    const Rows& m = f.rows;
    if (determinant(m).is_zero()) {
        return outside_domain<PlaneMap>();
    }
    if (!is_affine(m) || m[2][2] == number(1)) {
        return f;
    }
    return m[2][2].reciprocal().transform([&](const RootSum& r) { return PlaneMap{.rows = {{times(m[0], r), times(m[1], r), {RootSum{}, RootSum{}, number(1)}}}}; });
}
auto affine(const PlaneMap& f) -> Result<PlaneMap> {
    return checked(f).and_then([](const PlaneMap& g) { return is_affine(g.rows) ? Result<PlaneMap>{g} : outside_domain<PlaneMap>(); });
}
auto affine_rows(const Row& x, const Row& y) -> PlaneMap { return {.rows = {{x, y, {RootSum{}, RootSum{}, number(1)}}}}; }
// p + (a x + b y + c) step
auto along(const PlaneLine& l, const PlanePoint& step) -> PlaneMap {
    return affine_rows({number(1) + l.a * step.x, l.b * step.x, l.c * step.x}, {l.a * step.y, number(1) + l.b * step.y, l.c * step.y});
}
auto normal_reciprocal(const PlaneLine& l) -> Result<RootSum> {
    const RootSum size = l.a * l.a + l.b * l.b;
    return size.is_zero() ? outside_domain<RootSum>() : size.reciprocal();
}
// The columns are multiples of the first three points with a multiple of the fourth as their sum.
auto frame(const std::array<PlanePoint, 4>& points) -> Result<Rows> {
    const Row a = row_of(points[0]);
    const Row b = row_of(points[1]);
    const Row c = row_of(points[2]);
    const Row d = row_of(points[3]);
    const RootSum s = dot(d, cross(b, c));
    const RootSum t = dot(d, cross(c, a));
    const RootSum u = dot(d, cross(a, b));
    if (s.is_zero() || t.is_zero() || u.is_zero() || dot(a, cross(b, c)).is_zero()) {
        return outside_domain<Rows>();
    }
    return turned({{times(a, s), times(b, t), times(c, u)}});
}
// The kind of a checked affine map, and what goes with it.
auto motion_of(const Rows& m) -> std::optional<PlaneMotion> {
    const RootSum& a = m[0][0];
    const RootSum& b = m[0][1];
    const RootSum& c = m[1][0];
    const RootSum& d = m[1][1];
    const PlanePoint shift{.x = m[0][2], .y = m[1][2]};
    const RootSum one = number(1);
    if (a * a + c * c != one || b * b + d * d != one || !(a * b + c * d).is_zero()) {
        return std::nullopt;
    }
    PlaneMotion motion{.kind = PlaneMapKind::rotation, .centre = {}, .angle = {.cosine = one, .sine = {}}, .axis = {}, .step = {}};
    if (a == d && c == -b) {
        if (a == one) {
            motion.kind = shift == PlanePoint{} ? PlaneMapKind::identity : PlaneMapKind::translation;
            motion.step = shift;
        } else {
            motion.angle = {.cosine = a, .sine = c};
        }
        return motion;
    }
    // The axis has the direction (1 + a, c), or (0, 1) for a = -1; its square is 2 (1 + a), or 1.
    const bool upright = a == -one;
    const PlanePoint u{.x = upright ? RootSum{} : one + a, .y = upright ? one : c};
    const RootSum way = shift.x * u.x + shift.y * u.y;
    // The step along the axis is way / u^2 times u; times u^2 the axis goes through half the rest.
    const RootSum size = u.x * u.x + u.y * u.y;
    const auto r = size.reciprocal();
    motion.kind = way.is_zero() ? PlaneMapKind::reflection : PlaneMapKind::glide_reflection;
    const RootSum t = way * r.value_or(RootSum{});
    motion.step = {.x = t * u.x, .y = t * u.y};
    const PlanePoint on{.x = half(shift.x - motion.step.x), .y = half(shift.y - motion.step.y)};
    motion.axis = {.a = u.y, .b = -u.x, .c = u.x * on.y - u.y * on.x};
    return motion;
}
auto fixed_point(const Rows& m) -> Result<PlanePoint> {
    // (1 - a) x - b y = e and -c x + (1 - d) y = f
    const RootSum one = number(1);
    const RootSum a = one - m[0][0];
    const RootSum d = one - m[1][1];
    const RootSum& b = m[0][1];
    const RootSum& c = m[1][0];
    const RootSum whole = a * d - b * c;
    return whole.is_zero() ? outside_domain<PlanePoint>() : whole.reciprocal().transform([&](const RootSum& r) { return PlanePoint{.x = (d * m[0][2] + b * m[1][2]) * r, .y = (c * m[0][2] + a * m[1][2]) * r}; });
}
// The numbers s and t with c = a + s (b - a) and the same for d.
auto on_line(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> Result<RootSum> {
    const RootSum x = b.x - a.x;
    const RootSum y = b.y - a.y;
    return a == b || turn_of(a, b, c) != 0 ? outside_domain<RootSum>() : (x.is_zero() ? c.y - a.y : c.x - a.x).divide(x.is_zero() ? y : x);
}

}  // namespace

// ---- Making maps -------------------------------------------------------------------------------

auto plane_translation(const PlanePoint& step) -> PlaneMap { return affine_rows({number(1), RootSum{}, step.x}, {RootSum{}, number(1), step.y}); }
auto plane_rotation(const PlanePoint& centre, const PlaneAngle& angle) -> PlaneMap {
    const auto& [c, s] = angle;
    return affine_rows({c, -s, centre.x - c * centre.x + s * centre.y}, {s, c, centre.y - s * centre.x - c * centre.y});
}
auto plane_stretch(const PlaneLine& axis, const RootSum& factor) -> Result<PlaneMap> {
    return factor.is_zero() ? outside_domain<PlaneMap>() : normal_reciprocal(axis).transform([&](const RootSum& r) {
        const RootSum s = (factor - number(1)) * r;
        return along(axis, {.x = s * axis.a, .y = s * axis.b});
    });
}
auto plane_shear(const PlaneLine& axis, const RootSum& factor) -> Result<PlaneMap> {
    return normal_reciprocal(axis).transform([&](const RootSum& r) { return along(axis, {.x = factor * r * axis.b, .y = -(factor * r * axis.a)}); });
}
auto plane_scaling(const PlanePoint& centre, const RootSum& factor) -> Result<PlaneMap> {
    const RootSum rest = number(1) - factor;
    return factor.is_zero() ? outside_domain<PlaneMap>() : Result<PlaneMap>{affine_rows({factor, RootSum{}, rest * centre.x}, {RootSum{}, factor, rest * centre.y})};
}
auto affine_plane_map(const std::array<PlanePoint, 3>& from, const std::array<PlanePoint, 3>& to) -> Result<PlaneMap> {
    const Rows source = turned({{row_of(from[0]), row_of(from[1]), row_of(from[2])}});
    const Rows target = turned({{row_of(to[0]), row_of(to[1]), row_of(to[2])}});
    return determinant(source).is_zero() ? outside_domain<PlaneMap>() : checked({.rows = product(target, adjugate(source))});
}
auto projective_plane_map(const std::array<PlanePoint, 4>& from, const std::array<PlanePoint, 4>& to) -> Result<PlaneMap> {
    return frame(from).and_then([&](const Rows& source) { return frame(to).and_then([&](const Rows& target) { return checked({.rows = product(target, adjugate(source))}); }); });
}
auto plane_map_after(const PlaneMap& f, const PlaneMap& g) -> Result<PlaneMap> { return checked({.rows = product(f.rows, g.rows)}); }
auto inverse_plane_map(const PlaneMap& f) -> Result<PlaneMap> {
    return checked(f).and_then([](const PlaneMap& g) { return checked({.rows = adjugate(g.rows)}); });
}

// ---- Using them --------------------------------------------------------------------------------

auto same_plane_map(const PlaneMap& f, const PlaneMap& g) -> Result<bool> {
    // The same if f^-1 g is a multiple of 1.
    return checked(f).and_then([&](const PlaneMap& first) {
        return checked(g).transform([&](const PlaneMap& second) {
            const Rows m = product(adjugate(first.rows), second.rows);
            return m[0][1].is_zero() && m[0][2].is_zero() && m[1][0].is_zero() && m[1][2].is_zero() && m[2][0].is_zero() && m[2][1].is_zero() && m[0][0] == m[1][1] && m[1][1] == m[2][2];
        });
    });
}
auto map_point(const PlaneMap& f, const PlanePoint& p) -> Result<PlanePoint> {
    return checked(f).and_then([&](const PlaneMap& g) {
        const Row at = row_of(p);
        const RootSum w = dot(g.rows[2], at);
        return w.is_zero() ? outside_domain<PlanePoint>() : w.reciprocal().transform([&](const RootSum& r) { return PlanePoint{.x = dot(g.rows[0], at) * r, .y = dot(g.rows[1], at) * r}; });
    });
}
auto map_line(const PlaneMap& f, const PlaneLine& l) -> Result<PlaneLine> {
    return checked(f).and_then([&](const PlaneMap& g) {
        const Rows back = turned(adjugate(g.rows));
        const Row line{l.a, l.b, l.c};
        const PlaneLine image{.a = dot(back[0], line), .b = dot(back[1], line), .c = dot(back[2], line)};
        const bool proper = !(l.a.is_zero() && l.b.is_zero()) && !(image.a.is_zero() && image.b.is_zero());
        return proper ? Result<PlaneLine>{image} : outside_domain<PlaneLine>();
    });
}
auto map_conic(const PlaneMap& f, const PlaneConic& k) -> Result<PlaneConic> {
    return checked(f).and_then([&](const PlaneMap& g) {
        // The matrix of the conic, doubled, between two copies of the inverse.
        const Rows back = adjugate(g.rows);
        const Rows form{{{k.a + k.a, k.b, k.d}, {k.b, k.c + k.c, k.e}, {k.d, k.e, k.f + k.f}}};
        const Rows m = product(turned(back), product(form, back));
        const PlaneConic image{.a = half(m[0][0]), .b = m[0][1], .c = half(m[1][1]), .d = m[0][2], .e = m[1][2], .f = half(m[2][2])};
        return conic_kind(k).and_then([&](ConicKind) { return conic_kind(image); }).transform([&](ConicKind) { return image; });
    });
}

// ---- What kind of map --------------------------------------------------------------------------

auto plane_map_kind(const PlaneMap& f) -> Result<PlaneMapKind> {
    return checked(f).transform([](const PlaneMap& g) {
        const Rows& m = g.rows;
        if (!is_affine(m)) {
            return PlaneMapKind::projective;
        }
        if (const auto motion = motion_of(m)) {
            return motion->kind;
        }
        const bool similar = m[0][0] * m[0][0] + m[1][0] * m[1][0] == m[0][1] * m[0][1] + m[1][1] * m[1][1] && (m[0][0] * m[0][1] + m[1][0] * m[1][1]).is_zero();
        return similar ? PlaneMapKind::similarity : PlaneMapKind::affine;
    });
}
auto area_factor(const PlaneMap& f) -> Result<RootSum> {
    return affine(f).transform([](const PlaneMap& g) { return determinant(g.rows); });
}
auto plane_motion(const PlaneMap& f) -> Result<PlaneMotion> {
    return affine(f).and_then([](const PlaneMap& g) {
        auto motion = motion_of(g.rows);
        if (!motion) {
            return outside_domain<PlaneMotion>();
        }
        if (motion->kind != PlaneMapKind::rotation) {
            return Result<PlaneMotion>{*std::move(motion)};
        }
        return fixed_point(g.rows).transform([&](const PlanePoint& centre) {
            motion->centre = centre;
            return *std::move(motion);
        });
    });
}
auto affine_fixed_point(const PlaneMap& f) -> Result<PlanePoint> {
    return affine(f).and_then([](const PlaneMap& g) { return fixed_point(g.rows); });
}

// ---- Points of a line --------------------------------------------------------------------------

auto plane_cross_ratio(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c, const PlanePoint& d) -> Result<RootSum> {
    return on_line(a, b, c).and_then([&](const RootSum& s) {
        return on_line(a, b, d).and_then([&](const RootSum& t) {
            const RootSum below = (s - number(1)) * t;
            return below.is_zero() ? outside_domain<RootSum>() : (s * (t - number(1))).divide(below);
        });
    });
}
auto harmonic_point(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> Result<PlanePoint> {
    return on_line(a, b, c).and_then([&](const RootSum& s) {
        const RootSum below = s + s - number(1);
        return c == a || c == b || below.is_zero() ? outside_domain<PlanePoint>() : s.divide(below).transform([&](const RootSum& t) { return point_between(a, b, t); });
    });
}

}  // namespace nimblecas::geometry
