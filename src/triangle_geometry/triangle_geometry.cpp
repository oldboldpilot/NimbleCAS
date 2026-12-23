// Exact triangles.
// @author Olumuyiwa Oluwasanmi

module nimblecas.triangle_geometry;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.plane_geometry;
import nimblecas.root_sums;

namespace nimblecas::geometry {

namespace {

using Three = std::array<RootSum, 3>;

auto number(std::int64_t n) -> RootSum { return RootSum::from_int(n); }
auto half(const RootSum& x) -> RootSum { return x.scale(BigRational::make(BigInt::from_i64(1), BigInt::from_i64(2)).value_or(BigRational{})); }
auto positive(const RootSum& x) -> bool { return x.sign() > 0; }
// An angle that a triangle can have.
auto inner(const PlaneAngle& v) -> bool { return positive(v.sine) && v.cosine * v.cosine + v.sine * v.sine == number(1); }
template <class T>
auto outside_domain() -> Result<T> { return make_error<T>(MathError::domain_error); }

auto proper(const PlaneTriangle& t) -> bool { return turn_of(t[0], t[1], t[2]) != 0; }
// Twice the area with its sign.
auto signed_area(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> RootSum {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}
auto twice_the_area(const PlaneTriangle& t) -> RootSum {
    const RootSum s = signed_area(t[0], t[1], t[2]);
    return positive(s) ? s : -s;
}
auto squared_sides(const PlaneTriangle& t) -> Three {
    return {squared_distance(t[1], t[2]), squared_distance(t[2], t[0]), squared_distance(t[0], t[1])};
}
auto sides_of(const PlaneTriangle& t) -> Result<Three> {
    const Three squares = squared_sides(t);
    return squares[0].root().and_then([&](const RootSum& a) {
        return squares[1].root().and_then([&](const RootSum& b) { return squares[2].root().transform([&](const RootSum& c) { return Three{a, b, c}; }); });
    });
}
auto sorted_squares(const PlaneTriangle& t) -> Three {
    Three s = squared_sides(t);
    std::ranges::sort(s, [](const RootSum& x, const RootSum& y) { return x < y; });
    return s;
}
auto on_base(const RootSum& c, const PlanePoint& top) -> PlaneTriangle { return {PlanePoint{}, PlanePoint{.x = c, .y = {}}, top}; }

// The weight of A in terms of a, b, c gives that of B with b, c, a and that of C with c, a, b.
auto cyclic(const Three& s, const auto& weight) -> Three { return {weight(s[0], s[1], s[2]), weight(s[1], s[2], s[0]), weight(s[2], s[0], s[1])}; }

// Centres that need only the squares x, y, z of the sides; w is twice the area. (y + z - x) / 2 is the
// product b c cos A.
auto weights_from_squares(const PlaneTriangle& t, TriangleCentre which) -> std::optional<Three> {
    const Three squares = squared_sides(t);
    const auto product = [](const RootSum& x, const RootSum& y, const RootSum& z) { return half(y + z - x); };
    const RootSum w = twice_the_area(t);
    const RootSum w_root = w * RootSum::root_of(BigRational::from_int(3)).value_or(RootSum{});
    using enum TriangleCentre;
    switch (which) {
        case centroid:
            return Three{number(1), number(1), number(1)};
        case circumcentre:
            return cyclic(squares, [&](const RootSum& x, const RootSum& y, const RootSum& z) { return x * product(x, y, z); });
        case orthocentre:
            return cyclic(squares, [&](const RootSum& x, const RootSum& y, const RootSum& z) { return product(y, z, x) * product(z, x, y); });
        case nine_point_centre:
            return cyclic(squares, [&](const RootSum& x, const RootSum& y, const RootSum& z) { return w * w + product(y, z, x) * product(z, x, y); });
        case de_longchamps_point:
            // Twice the circumcentre less the orthocentre, whose weights have the sums 2 w^2 and w^2.
            return cyclic(squares, [&](const RootSum& x, const RootSum& y, const RootSum& z) { return x * product(x, y, z) - product(y, z, x) * product(z, x, y); });
        case symmedian_point:
            return squares;
        case first_isogonic_centre:
            return cyclic(squares, [&](const RootSum& x, const RootSum& y, const RootSum& z) { return (number(3) * product(y, z, x) + w_root) * (number(3) * product(z, x, y) + w_root); });
        case first_isodynamic_point:
            return cyclic(squares, [&](const RootSum& x, const RootSum& y, const RootSum& z) { return x * (number(3) * product(x, y, z) + w_root); });
        default:
            return std::nullopt;
    }
}
auto weights_from_sides(const Three& sides, TriangleCentre which) -> Result<Three> {
    const RootSum s = half(sides[0] + sides[1] + sides[2]);
    const auto& [a, b, c] = sides;
    using enum TriangleCentre;
    switch (which) {
        case incentre:
            return sides;
        case gergonne_point:
            return cyclic(sides, [&](const RootSum&, const RootSum& y, const RootSum& z) { return (s - y) * (s - z); });
        case nagel_point:
            return cyclic(sides, [&](const RootSum& x, const RootSum&, const RootSum&) { return s - x; });
        case mittenpunkt:
            return cyclic(sides, [&](const RootSum& x, const RootSum&, const RootSum&) { return x * (s - x); });
        case spieker_centre:
            return cyclic(sides, [&](const RootSum&, const RootSum& y, const RootSum& z) { return y + z; });
        case feuerbach_point:
            return cyclic(sides, [&](const RootSum& x, const RootSum& y, const RootSum& z) { return (s - x) * (y - z) * (y - z); });
        case excentre_a:
            return Three{-a, b, c};
        case excentre_b:
            return Three{a, -b, c};
        case excentre_c:
            return Three{a, b, -c};
        default:
            return outside_domain<Three>();
    }
}

}  // namespace

// ---- Construction ------------------------------------------------------------------------------

auto triangle_from_sides(const RootSum& a, const RootSum& b, const RootSum& c) -> Result<PlaneTriangle> {
    if (!positive(a + b - c) || !positive(b + c - a) || !positive(c + a - b)) {
        return outside_domain<PlaneTriangle>();
    }
    return (b * b + c * c - a * a).divide(number(2) * c).and_then([&](const RootSum& x) {
        return (b * b - x * x).root().transform([&](const RootSum& y) { return on_base(c, {.x = x, .y = y}); });
    });
}
auto triangle_from_two_sides(const RootSum& b, const PlaneAngle& at_a, const RootSum& c) -> Result<PlaneTriangle> {
    if (!positive(b) || !positive(c) || !inner(at_a)) {
        return outside_domain<PlaneTriangle>();
    }
    return on_base(c, {.x = b * at_a.cosine, .y = b * at_a.sine});
}
auto triangle_from_one_side(const PlaneAngle& at_a, const RootSum& c, const PlaneAngle& at_b) -> Result<PlaneTriangle> {
    const RootSum sine = sum_of_angles(at_a, at_b).sine;
    if (!positive(c) || !inner(at_a) || !inner(at_b) || !positive(sine)) {
        return outside_domain<PlaneTriangle>();
    }
    // The law of sines: b = c sin B / sin C.
    return (c * at_b.sine).divide(sine).and_then([&](const RootSum& b) { return triangle_from_two_sides(b, at_a, c); });
}
auto triangle_from_two_angles(const PlaneAngle& at_a, const PlaneAngle& at_b, const RootSum& a) -> Result<PlaneTriangle> {
    if (!positive(a) || !inner(at_a)) {
        return outside_domain<PlaneTriangle>();
    }
    return (a * sum_of_angles(at_a, at_b).sine).divide(at_a.sine).and_then([&](const RootSum& c) { return triangle_from_one_side(at_a, c, at_b); });
}
auto triangles_from_opposite_angle(const RootSum& a, const RootSum& c, const PlaneAngle& at_a) -> Result<std::vector<PlaneTriangle>> {
    if (!positive(a) || !positive(c) || !inner(at_a)) {
        return outside_domain<std::vector<PlaneTriangle>>();
    }
    // The distance from B to the line AC is c sin A.
    const RootSum height = c * at_a.sine;
    const RootSum rest = a * a - height * height;
    if (rest.sign() < 0) {
        return std::vector<PlaneTriangle>{};
    }
    return rest.root().transform([&](const RootSum& r) {
        std::vector<PlaneTriangle> found;
        const RootSum foot = c * at_a.cosine;
        for (const RootSum& b : r.is_zero() ? std::vector{foot} : std::vector{foot - r, foot + r}) {
            if (positive(b)) {
                found.push_back(on_base(c, {.x = b * at_a.cosine, .y = b * at_a.sine}));
            }
        }
        return found;
    });
}

// ---- Measures ----------------------------------------------------------------------------------

auto triangle_measures(const PlaneTriangle& t) -> Result<TriangleMeasures> {
    if (!proper(t)) {
        return outside_domain<TriangleMeasures>();
    }
    const RootSum w = twice_the_area(t);
    return sides_of(t).and_then([&](const Three& s) {
        const RootSum perimeter = s[0] + s[1] + s[2];
        return w.divide(perimeter).and_then([&](const RootSum& inradius) {
            return (s[0] * s[1] * s[2]).divide(number(2) * w).transform([&](const RootSum& circumradius) {
                return TriangleMeasures{.sides = s, .perimeter = perimeter, .area = half(w), .inradius = inradius, .circumradius = circumradius};
            });
        });
    });
}
auto triangle_kind(const PlaneTriangle& t) -> Result<TriangleKind> {
    if (!proper(t)) {
        return outside_domain<TriangleKind>();
    }
    const Three s = sorted_squares(t);
    const int right = (s[0] + s[1] - s[2]).sign();
    const std::size_t equal = (s[0] == s[1] ? 1U : 0U) + (s[1] == s[2] ? 1U : 0U) + 1U;
    return TriangleKind{.angle = right > 0 ? LargestAngle::acute : right == 0 ? LargestAngle::right : LargestAngle::obtuse, .equal_sides = equal};
}
auto congruent_triangles(const PlaneTriangle& t, const PlaneTriangle& u) -> Result<bool> {
    return proper(t) && proper(u) ? Result<bool>{sorted_squares(t) == sorted_squares(u)} : outside_domain<bool>();
}
auto similar_triangles(const PlaneTriangle& t, const PlaneTriangle& u) -> Result<bool> {
    if (!proper(t) || !proper(u)) {
        return outside_domain<bool>();
    }
    const Three s = sorted_squares(t);
    const Three r = sorted_squares(u);
    return s[0] * r[1] == s[1] * r[0] && s[0] * r[2] == s[2] * r[0];
}

// ---- Points ------------------------------------------------------------------------------------

auto barycentric_point(const PlaneTriangle& t, const std::array<RootSum, 3>& weights) -> Result<PlanePoint> {
    const RootSum sum = weights[0] + weights[1] + weights[2];
    if (!proper(t) || sum.is_zero()) {
        return outside_domain<PlanePoint>();
    }
    return sum.reciprocal().transform([&](const RootSum& r) {
        return PlanePoint{.x = (weights[0] * t[0].x + weights[1] * t[1].x + weights[2] * t[2].x) * r, .y = (weights[0] * t[0].y + weights[1] * t[1].y + weights[2] * t[2].y) * r};
    });
}
auto barycentric_weights(const PlaneTriangle& t, const PlanePoint& p) -> Result<std::array<RootSum, 3>> {
    if (!proper(t)) {
        return outside_domain<Three>();
    }
    return signed_area(t[0], t[1], t[2]).reciprocal().transform([&](const RootSum& r) {
        return Three{signed_area(p, t[1], t[2]) * r, signed_area(t[0], p, t[2]) * r, signed_area(t[0], t[1], p) * r};
    });
}
auto triangle_centre(const PlaneTriangle& t, TriangleCentre which) -> Result<PlanePoint> {
    if (!proper(t)) {
        return outside_domain<PlanePoint>();
    }
    if (const auto weights = weights_from_squares(t, which)) {
        return barycentric_point(t, *weights);
    }
    return sides_of(t).and_then([&](const Three& s) { return weights_from_sides(s, which); }).and_then([&](const Three& w) { return barycentric_point(t, w); });
}
auto isogonal_conjugate(const PlaneTriangle& t, const PlanePoint& p) -> Result<PlanePoint> {
    // Weights a^2 / u, multiplied by u v w.
    return barycentric_weights(t, p).and_then([&](const Three& w) {
        const Three s = squared_sides(t);
        const bool on_side = std::ranges::any_of(w, [](const RootSum& x) { return x.is_zero(); });
        return on_side ? outside_domain<PlanePoint>() : barycentric_point(t, {s[0] * w[1] * w[2], s[1] * w[2] * w[0], s[2] * w[0] * w[1]});
    });
}
auto pedal_triangle(const PlaneTriangle& t, const PlanePoint& p) -> Result<PlaneTriangle> {
    if (!proper(t)) {
        return outside_domain<PlaneTriangle>();
    }
    const auto foot = [&](const PlanePoint& a, const PlanePoint& b) { return line_through(a, b).and_then([&](const PlaneLine& l) { return foot_on_line(l, p); }); };
    return foot(t[1], t[2]).and_then([&](const PlanePoint& x) {
        return foot(t[2], t[0]).and_then([&](const PlanePoint& y) { return foot(t[0], t[1]).transform([&](const PlanePoint& z) { return PlaneTriangle{x, y, z}; }); });
    });
}

// ---- Lines and circles -------------------------------------------------------------------------

auto euler_line(const PlaneTriangle& t) -> Result<PlaneLine> {
    return triangle_centre(t, TriangleCentre::centroid).and_then([&](const PlanePoint& g) {
        return triangle_centre(t, TriangleCentre::orthocentre).and_then([&](const PlanePoint& h) { return line_through(g, h); });
    });
}
auto triangle_circle(const PlaneTriangle& t, TriangleCircle which) -> Result<PlaneCircle> {
    if (!proper(t)) {
        return outside_domain<PlaneCircle>();
    }
    const auto touching = [&](TriangleCentre centre) {
        return triangle_centre(t, centre).and_then([&](const PlanePoint& p) {
            return line_through(t[0], t[1]).and_then([&](const PlaneLine& l) { return squared_distance_to_line(l, p); }).transform([&](const RootSum& r) { return PlaneCircle{.centre = p, .squared_radius = r}; });
        });
    };
    switch (which) {
        case TriangleCircle::circumcircle:
            return circle_through(t[0], t[1], t[2]);
        case TriangleCircle::incircle:
            return touching(TriangleCentre::incentre);
        case TriangleCircle::nine_point_circle:
            return circle_through(midpoint(t[1], t[2]), midpoint(t[2], t[0]), midpoint(t[0], t[1]));
        case TriangleCircle::excircle_a:
            return touching(TriangleCentre::excentre_a);
        case TriangleCircle::excircle_b:
            return touching(TriangleCentre::excentre_b);
        case TriangleCircle::excircle_c:
            return touching(TriangleCentre::excentre_c);
    }
    return outside_domain<PlaneCircle>();
}

}  // namespace nimblecas::geometry
