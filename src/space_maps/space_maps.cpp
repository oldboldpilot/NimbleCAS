// Exact affine maps of space.
// @author Olumuyiwa Oluwasanmi

module nimblecas.space_maps;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.plane_geometry;
import nimblecas.polyhedra;
import nimblecas.root_sums;
import nimblecas.space_geometry;

namespace nimblecas::geometry {

namespace {

using Rows = std::array<SpacePoint, 3>;

template <class T>
auto outside_domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
auto number(std::int64_t n) -> RootSum { return RootSum::from_int(n); }
auto half(const RootSum& x) -> RootSum { return x.scale(BigRational::make(BigInt::from_i64(1), BigInt::from_i64(2)).value_or(BigRational{})); }
auto plus(const SpacePoint& p, const SpacePoint& q) -> SpacePoint { return {.x = p.x + q.x, .y = p.y + q.y, .z = p.z + q.z}; }
auto minus(const SpacePoint& p, const SpacePoint& q) -> SpacePoint { return {.x = p.x - q.x, .y = p.y - q.y, .z = p.z - q.z}; }
auto times(const SpacePoint& p, const RootSum& s) -> SpacePoint { return {.x = p.x * s, .y = p.y * s, .z = p.z * s}; }
auto none(const SpacePoint& p) -> bool { return p == SpacePoint{}; }
auto unit(std::size_t axis) -> SpacePoint { return {.x = number(axis == 0 ? 1 : 0), .y = number(axis == 1 ? 1 : 0), .z = number(axis == 2 ? 1 : 0)}; }

auto mapped(const Rows& m, const SpacePoint& p) -> SpacePoint { return {.x = space_dot(m[0], p), .y = space_dot(m[1], p), .z = space_dot(m[2], p)}; }
auto turned(const Rows& m) -> Rows { return {{{.x = m[0].x, .y = m[1].x, .z = m[2].x}, {.x = m[0].y, .y = m[1].y, .z = m[2].y}, {.x = m[0].z, .y = m[1].z, .z = m[2].z}}}; }
auto product(const Rows& m, const Rows& n) -> Rows {
    const Rows columns = turned(n);
    return turned({{mapped(m, columns[0]), mapped(m, columns[1]), mapped(m, columns[2])}});
}
auto determinant(const Rows& m) -> RootSum { return space_dot(m[0], space_cross(m[1], m[2])); }
// Its product with m is the determinant times 1.
auto adjugate(const Rows& m) -> Rows { return turned({{space_cross(m[1], m[2]), space_cross(m[2], m[0]), space_cross(m[0], m[1])}}); }
auto scaled(const Rows& m, const RootSum& s) -> Rows { return {{times(m[0], s), times(m[1], s), times(m[2], s)}}; }
// The map with these rows and a point that stays.
auto about(const Rows& m, const SpacePoint& centre) -> SpaceMap { return {.rows = m, .shift = minus(centre, mapped(m, centre))}; }
auto checked(const SpaceMap& f) -> Result<SpaceMap> { return determinant(f.rows).is_zero() ? outside_domain<SpaceMap>() : Result<SpaceMap>{f}; }

// The square of the factor of lengths, if it is the same for all.
auto growth(const Rows& m) -> std::optional<RootSum> {
    const Rows c = turned(m);
    const RootSum size = space_dot(c[0], c[0]);
    const bool similar = space_dot(c[1], c[1]) == size && space_dot(c[2], c[2]) == size && space_dot(c[0], c[1]).is_zero() && space_dot(c[1], c[2]).is_zero() && space_dot(c[0], c[2]).is_zero();
    return similar ? std::optional{size} : std::nullopt;
}

// What a motion is made of, still without roots: the rows are sense times a rotation by an angle with
// this cosine about the direction, and the axial vector is twice the sine times its unit vector.
struct Turn {
    int sense = 1;
    RootSum cosine;
    SpacePoint axial;
    SpacePoint direction;  // 0 without a turn
};
auto turn_in(const Rows& m) -> std::optional<Turn> {
    const auto size = growth(m);
    if (!size || *size != number(1)) {
        return std::nullopt;
    }
    const int sense = determinant(m).sign();
    const Rows r = scaled(m, number(sense));
    const SpacePoint axial{.x = r[2].y - r[1].z, .y = r[0].z - r[2].x, .z = r[1].x - r[0].y};
    Turn turn{.sense = sense, .cosine = half(r[0].x + r[1].y + r[2].z - number(1)), .axial = axial, .direction = axial};
    if (none(axial) && turn.cosine != number(1)) {
        // Half a turn: r + 1 is twice the projection on the axis.
        const Rows twice{{plus(r[0], unit(0)), plus(r[1], unit(1)), plus(r[2], unit(2))}};
        turn.direction = !none(twice[0]) ? twice[0] : !none(twice[1]) ? twice[1] : twice[2];
    }
    return turn;
}
// The part of a vector along a direction that is not 0.
auto along(const SpacePoint& v, const SpacePoint& u) -> Result<SpacePoint> {
    return space_dot(v, u).divide(space_dot(u, u)).transform([&](const RootSum& s) { return times(u, s); });
}
auto kind_of(const SpaceMap& f) -> SpaceMapKind {
    const auto turn = turn_in(f.rows);
    if (!turn) {
        return growth(f.rows) ? SpaceMapKind::similarity : SpaceMapKind::affine;
    }
    const SpacePoint& u = turn->direction;
    if (turn->sense > 0) {
        if (none(u)) {
            return none(f.shift) ? SpaceMapKind::identity : SpaceMapKind::translation;
        }
        return space_dot(f.shift, u).is_zero() ? SpaceMapKind::rotation : SpaceMapKind::screw;
    }
    if (none(u)) {
        return SpaceMapKind::point_inversion;
    }
    if (turn->cosine != number(-1)) {
        return SpaceMapKind::rotary_reflection;
    }
    return none(space_cross(f.shift, u)) ? SpaceMapKind::reflection : SpaceMapKind::glide_reflection;
}
// The angle with the axial vector: its sine is half its length.
auto angle_of(const RootSum& cosine, const SpacePoint& axial) -> Result<PlaneAngle> {
    return space_dot(axial, axial).root().transform([&](const RootSum& twice) { return PlaneAngle{.cosine = cosine, .sine = half(twice)}; });
}

}  // namespace

// ---- Making maps -------------------------------------------------------------------------------

auto space_translation(const SpacePoint& step) -> SpaceMap { return {.rows = {{unit(0), unit(1), unit(2)}}, .shift = step}; }
auto space_rotation(const SpaceLine& axis, const PlaneAngle& angle) -> Result<SpaceMap> {
    const SpacePoint& u = axis.direction;
    const RootSum size = space_dot(u, u);
    if (size.is_zero()) {
        return outside_domain<SpaceMap>();
    }
    // Rodrigues: cos p + sin (u x p) / |u| + (1 - cos) (u . p) u / |u|^2. No root without a sine.
    const auto over_length = angle.sine.is_zero() ? Result<RootSum>{RootSum{}} : size.root().and_then([&](const RootSum& length) { return angle.sine.divide(length); });
    return over_length.and_then([&](const RootSum& s) {
        return (number(1) - angle.cosine).divide(size).transform([&](const RootSum& t) {
            const auto image = [&](std::size_t i) {
                const SpacePoint p = unit(i);
                return plus(plus(times(p, angle.cosine), times(space_cross(u, p), s)), times(u, t * space_dot(u, p)));
            };
            return about(turned({{image(0), image(1), image(2)}}), axis.origin);
        });
    });
}
auto space_stretch(const SpacePlane& mirror, const RootSum& factor) -> Result<SpaceMap> {
    const SpacePoint& n = mirror.normal;
    if (none(n) || factor.is_zero()) {
        return outside_domain<SpaceMap>();
    }
    return (factor - number(1)).divide(space_dot(n, n)).transform([&](const RootSum& s) {
        return SpaceMap{.rows = {{plus(unit(0), times(n, n.x * s)), plus(unit(1), times(n, n.y * s)), plus(unit(2), times(n, n.z * s))}}, .shift = times(n, mirror.d * s)};
    });
}
auto space_scaling(const SpacePoint& centre, const RootSum& factor) -> Result<SpaceMap> {
    return factor.is_zero() ? outside_domain<SpaceMap>() : Result<SpaceMap>{about({{times(unit(0), factor), times(unit(1), factor), times(unit(2), factor)}}, centre)};
}
auto affine_space_map(const std::array<SpacePoint, 4>& from, const std::array<SpacePoint, 4>& to) -> Result<SpaceMap> {
    const Rows source = turned({{minus(from[1], from[0]), minus(from[2], from[0]), minus(from[3], from[0])}});
    const Rows target = turned({{minus(to[1], to[0]), minus(to[2], to[0]), minus(to[3], to[0])}});
    const RootSum whole = determinant(source);
    if (whole.is_zero() || determinant(target).is_zero()) {
        return outside_domain<SpaceMap>();
    }
    return whole.reciprocal().transform([&](const RootSum& r) {
        const Rows m = scaled(product(target, adjugate(source)), r);
        return SpaceMap{.rows = m, .shift = minus(to[0], mapped(m, from[0]))};
    });
}
auto space_map_after(const SpaceMap& f, const SpaceMap& g) -> Result<SpaceMap> {
    return checked({.rows = product(f.rows, g.rows), .shift = plus(mapped(f.rows, g.shift), f.shift)});
}
auto inverse_space_map(const SpaceMap& f) -> Result<SpaceMap> {
    return checked(f).and_then([](const SpaceMap& g) {
        return determinant(g.rows).reciprocal().transform([&](const RootSum& r) {
            const Rows back = scaled(adjugate(g.rows), r);
            return SpaceMap{.rows = back, .shift = times(mapped(back, g.shift), number(-1))};
        });
    });
}

// ---- Using them --------------------------------------------------------------------------------

auto map_space_point(const SpaceMap& f, const SpacePoint& p) -> Result<SpacePoint> {
    return checked(f).transform([&](const SpaceMap& g) { return plus(mapped(g.rows, p), g.shift); });
}
auto map_plane(const SpaceMap& f, const SpacePlane& e) -> Result<SpacePlane> {
    return checked(f).and_then([&](const SpaceMap& g) {
        if (none(e.normal)) {
            return outside_domain<SpacePlane>();
        }
        // The normal goes by the turned inverse; the factor |det| keeps the side.
        const RootSum whole = determinant(g.rows);
        const RootSum sense = number(whole.sign());
        const SpacePoint normal = times(mapped(turned(adjugate(g.rows)), e.normal), sense);
        return Result<SpacePlane>{SpacePlane{.normal = normal, .d = e.d * whole * sense - space_dot(normal, g.shift)}};
    });
}
auto map_space_line(const SpaceMap& f, const SpaceLine& l) -> Result<SpaceLine> {
    return checked(f).and_then([&](const SpaceMap& g) {
        return none(l.direction) ? outside_domain<SpaceLine>() : Result<SpaceLine>{SpaceLine{.origin = plus(mapped(g.rows, l.origin), g.shift), .direction = mapped(g.rows, l.direction)}};
    });
}
auto map_sphere(const SpaceMap& f, const SpaceSphere& s) -> Result<SpaceSphere> {
    return map_space_point(f, s.centre).and_then([&](const SpacePoint& centre) {
        const auto size = growth(f.rows);
        return !size || s.squared_radius.sign() < 0 ? outside_domain<SpaceSphere>() : Result<SpaceSphere>{SpaceSphere{.centre = centre, .squared_radius = s.squared_radius * *size}};
    });
}
auto map_polyhedron(const SpaceMap& f, const Polyhedron& p) -> Result<Polyhedron> {
    return checked(f).and_then([&](const SpaceMap& g) {
        return polyhedron_edges(p).transform([&](const std::vector<PolyhedronEdge>&) {
            Polyhedron image = p;
            for (SpacePoint& c : image.corners) {
                c = plus(mapped(g.rows, c), g.shift);
            }
            if (determinant(g.rows).sign() < 0) {
                for (auto& face : image.faces) {
                    std::ranges::reverse(face);
                }
            }
            return image;
        });
    });
}

// ---- What kind of map --------------------------------------------------------------------------

auto space_map_kind(const SpaceMap& f) -> Result<SpaceMapKind> { return checked(f).transform(kind_of); }
auto volume_factor(const SpaceMap& f) -> Result<RootSum> {
    return checked(f).transform([](const SpaceMap& g) { return determinant(g.rows); });
}
auto space_motion(const SpaceMap& f) -> Result<SpaceMotion> {
    return space_map_kind(f).and_then([&](SpaceMapKind kind) {
        const auto turn = turn_in(f.rows);
        if (!turn) {
            return outside_domain<SpaceMotion>();
        }
        const SpacePoint& t = f.shift;
        const SpacePoint& u = turn->direction;
        const RootSum one = number(1);
        SpaceMotion motion{.kind = kind, .axis = {}, .angle = {.cosine = one, .sine = {}}, .step = {}, .mirror = {}, .centre = {}};
        switch (kind) {
            case SpaceMapKind::rotation:
            case SpaceMapKind::screw:
                return along(t, u).and_then([&](const SpacePoint& step) {
                    // Across the axis (s + cot(angle / 2) u x s) / 2 stays, for the rest s of the shift and
                    // a unit vector u; the cotangent is sin / (1 - cos), and the axial vector 2 sin u.
                    const SpacePoint rest = minus(t, step);
                    return (number(4) * (one - turn->cosine)).reciprocal().and_then([&](const RootSum& r) {
                        return angle_of(turn->cosine, turn->axial).transform([&](const PlaneAngle& angle) {
                            motion.step = step;
                            motion.angle = angle;
                            motion.axis = {.origin = plus(times(rest, half(one)), times(space_cross(turn->axial, rest), r)), .direction = u};
                            return motion;
                        });
                    });
                });
            case SpaceMapKind::reflection:
            case SpaceMapKind::glide_reflection:
                return along(t, u).transform([&](const SpacePoint& across) {
                    motion.step = minus(t, across);
                    motion.mirror = {.normal = u, .d = -half(space_dot(across, u))};
                    return motion;
                });
            case SpaceMapKind::rotary_reflection:
                // -1 is half a turn and the reflection across the same axis.
                return space_fixed_point(f).and_then([&](const SpacePoint& centre) {
                    return angle_of(-turn->cosine, turn->axial).transform([&](const PlaneAngle& angle) {
                        const SpacePoint back = times(u, number(-1));
                        motion.centre = centre;
                        motion.angle = angle;
                        motion.axis = {.origin = centre, .direction = back};
                        motion.mirror = {.normal = back, .d = -space_dot(back, centre)};
                        return motion;
                    });
                });
            case SpaceMapKind::point_inversion: motion.centre = times(t, half(one)); break;
            default: motion.step = t; break;
        }
        return Result<SpaceMotion>{motion};
    });
}
auto space_fixed_point(const SpaceMap& f) -> Result<SpacePoint> {
    return checked(f).and_then([](const SpaceMap& g) {
        const Rows rest{{minus(unit(0), g.rows[0]), minus(unit(1), g.rows[1]), minus(unit(2), g.rows[2])}};
        const RootSum whole = determinant(rest);
        return whole.is_zero() ? outside_domain<SpacePoint>() : whole.reciprocal().transform([&](const RootSum& r) { return times(mapped(adjugate(rest), g.shift), r); });
    });
}

}  // namespace nimblecas::geometry
