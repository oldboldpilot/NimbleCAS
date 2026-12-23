// Exact plane geometry.
// @author Olumuyiwa Oluwasanmi

module nimblecas.plane_geometry;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.root_sums;

namespace nimblecas::geometry {

namespace {

using Lines = std::vector<PlaneLine>;
using Points = std::vector<PlanePoint>;

auto number(std::int64_t n) -> RootSum { return RootSum::from_int(n); }
auto fraction(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }
auto half(const RootSum& x) -> RootSum { return x.scale(fraction(1, 2)); }

// Vectors are points too.
auto plus(const PlanePoint& p, const PlanePoint& q) -> PlanePoint { return {.x = p.x + q.x, .y = p.y + q.y}; }
auto minus(const PlanePoint& p, const PlanePoint& q) -> PlanePoint { return {.x = p.x - q.x, .y = p.y - q.y}; }
auto times(const PlanePoint& p, const RootSum& s) -> PlanePoint { return {.x = p.x * s, .y = p.y * s}; }
auto dot(const PlanePoint& p, const PlanePoint& q) -> RootSum { return p.x * q.x + p.y * q.y; }
auto cross(const PlanePoint& p, const PlanePoint& q) -> RootSum { return p.x * q.y - p.y * q.x; }
auto square(const PlanePoint& p) -> RootSum { return dot(p, p); }
// A quarter turn to the left.
auto turned(const PlanePoint& p) -> PlanePoint { return {.x = -p.y, .y = p.x}; }
auto before(const PlanePoint& p, const PlanePoint& q) -> bool {
    const auto order = p.x <=> q.x;
    return order != 0 ? order < 0 : p.y < q.y;
}

auto normal(const PlaneLine& l) -> PlanePoint { return {.x = l.a, .y = l.b}; }
auto proper(const PlaneLine& l) -> bool { return !l.a.is_zero() || !l.b.is_zero(); }
auto proper(const PlaneCircle& k) -> bool { return k.squared_radius.sign() >= 0; }
auto round(const PlaneCircle& k) -> bool { return k.squared_radius.sign() > 0; }
auto value_at(const PlaneLine& l, const PlanePoint& p) -> RootSum { return dot(normal(l), p) + l.c; }
// The line through p at right angles to a vector that is not 0, and the one in its direction.
auto across(const PlanePoint& direction, const PlanePoint& p) -> PlaneLine { return {.a = direction.x, .b = direction.y, .c = -dot(direction, p)}; }
auto along(const PlanePoint& direction, const PlanePoint& p) -> PlaneLine { return across(turned(direction), p); }
// s l + t m
auto mixed(const PlaneLine& l, const RootSum& s, const PlaneLine& m, const RootSum& t) -> PlaneLine {
    return {.a = l.a * s + m.a * t, .b = l.b * s + m.b * t, .c = l.c * s + m.c * t};
}
auto parallel(const PlaneLine& l, const PlaneLine& m) -> bool { return cross(normal(l), normal(m)).is_zero(); }
auto same(const PlaneLine& l, const PlaneLine& m) -> bool {
    return parallel(l, m) && (l.a * m.c - l.c * m.a).is_zero() && (l.b * m.c - l.c * m.b).is_zero();
}
auto on_unit_circle(const PlaneAngle& v) -> bool { return v.cosine * v.cosine + v.sine * v.sine == number(1); }

template <class T>
auto outside_domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
// p +- t v in their order, once if t is 0.
auto pair_around(const PlanePoint& p, const PlanePoint& v, const RootSum& t) -> Points {
    if (t.is_zero()) {
        return {p};
    }
    Points both{minus(p, times(v, t)), plus(p, times(v, t))};
    std::ranges::sort(both, before);
    return both;
}
auto tangent_at(const PlaneCircle& k, const PlanePoint& contact) -> PlaneLine { return across(minus(contact, k.centre), contact); }

// cos(15 k degrees) for k = 0 to 23.
auto cosine_of_steps(std::int64_t k) -> RootSum {
    const std::int64_t mirrored = k > 12 ? 24 - k : k;
    const std::int64_t acute = mirrored > 6 ? 12 - mirrored : mirrored;
    const auto root = [](std::int64_t n) { return RootSum::root_of(BigRational::from_int(n)).value_or(RootSum{}); };
    const RootSum c = acute == 0   ? number(1)
                      : acute == 1 ? (root(6) + root(2)).scale(fraction(1, 4))
                      : acute == 2 ? half(root(3))
                      : acute == 3 ? half(root(2))
                      : acute == 4 ? half(number(1))
                      : acute == 5 ? (root(6) - root(2)).scale(fraction(1, 4))
                                   : RootSum{};
    return mirrored > 6 ? -c : c;
}

}  // namespace

auto plane_point(const BigRational& x, const BigRational& y) -> PlanePoint {
    return {.x = RootSum::from_rational(x), .y = RootSum::from_rational(y)};
}

// ---- Points and segments -----------------------------------------------------------------------

auto midpoint(const PlanePoint& p, const PlanePoint& q) -> PlanePoint { return {.x = half(p.x + q.x), .y = half(p.y + q.y)}; }
auto point_between(const PlanePoint& p, const PlanePoint& q, const RootSum& t) -> PlanePoint { return plus(p, times(minus(q, p), t)); }
auto squared_distance(const PlanePoint& p, const PlanePoint& q) -> RootSum { return square(minus(p, q)); }
auto distance_between(const PlanePoint& p, const PlanePoint& q) -> Result<RootSum> { return squared_distance(p, q).root(); }
auto turn_of(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> int { return cross(minus(b, a), minus(c, a)).sign(); }
auto on_one_line(std::span<const PlanePoint> points) -> bool {
    const auto other = std::ranges::find_if(points, [&](const PlanePoint& p) { return p != points.front(); });
    return other == points.end() || std::ranges::all_of(points, [&](const PlanePoint& p) { return turn_of(points.front(), *other, p) == 0; });
}
auto on_one_circle(std::span<const PlanePoint> points) -> bool {
    Points different;
    for (const PlanePoint& p : points) {
        if (!std::ranges::contains(different, p)) {
            different.push_back(p);
        }
    }
    if (different.size() < 3) {
        return true;
    }
    // The equation of the circle through a, b and c, times twice the area of the triangle.
    const PlanePoint& a = different[0];
    const PlanePoint b = minus(different[1], a);
    const PlanePoint c = minus(different[2], a);
    const RootSum area = cross(b, c);
    const PlanePoint linear = turned(minus(times(c, square(b)), times(b, square(c))));
    return !area.is_zero() && std::ranges::all_of(different, [&](const PlanePoint& p) {
        const PlanePoint d = minus(p, a);
        return (area * square(d) + dot(linear, d)).is_zero();
    });
}
auto nearest_on_segment(const PlanePoint& p, const PlanePoint& q, const PlanePoint& a) -> Result<PlanePoint> {
    const PlanePoint way = minus(q, p);
    const RootSum part = dot(minus(a, p), way);
    const RootSum all = square(way);
    if (part.sign() <= 0) {
        return p;
    }
    return part >= all ? Result<PlanePoint>{q} : part.divide(all).transform([&](const RootSum& t) { return point_between(p, q, t); });
}
auto common_segment(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c, const PlanePoint& d) -> Result<std::vector<PlanePoint>> {
    const PlanePoint first = minus(b, a);
    const PlanePoint second = minus(d, c);
    const PlanePoint gap = minus(c, a);
    const RootSum area = cross(first, second);
    if (!area.is_zero()) {
        const int sense = area.sign();
        const auto within = [&](const RootSum& part) { return part.sign() * sense >= 0 && (area - part).sign() * sense >= 0; };
        const RootSum s = cross(gap, second);
        if (!within(s) || !within(cross(gap, first))) {
            return Points{};
        }
        return s.divide(area).transform([&](const RootSum& t) { return Points{point_between(a, b, t)}; });
    }
    if (!on_one_line(std::array{a, b, c, d})) {
        return Points{};
    }
    const PlanePoint low = std::ranges::max(std::ranges::min(a, b, before), std::ranges::min(c, d, before), before);
    const PlanePoint high = std::ranges::min(std::ranges::max(a, b, before), std::ranges::max(c, d, before), before);
    return low == high ? Points{low} : before(low, high) ? Points{low, high} : Points{};
}

// ---- Lines -------------------------------------------------------------------------------------

auto line_through(const PlanePoint& p, const PlanePoint& q) -> Result<PlaneLine> {
    return p == q ? outside_domain<PlaneLine>() : Result<PlaneLine>{along(minus(q, p), p)};
}
auto parallel_through(const PlaneLine& l, const PlanePoint& p) -> Result<PlaneLine> {
    return proper(l) ? Result<PlaneLine>{across(normal(l), p)} : outside_domain<PlaneLine>();
}
auto perpendicular_through(const PlaneLine& l, const PlanePoint& p) -> Result<PlaneLine> {
    return proper(l) ? Result<PlaneLine>{along(normal(l), p)} : outside_domain<PlaneLine>();
}
auto perpendicular_bisector(const PlanePoint& p, const PlanePoint& q) -> Result<PlaneLine> {
    return p == q ? outside_domain<PlaneLine>() : Result<PlaneLine>{across(minus(q, p), midpoint(p, q))};
}
auto angle_bisectors(const PlaneLine& l, const PlaneLine& m) -> Result<std::vector<PlaneLine>> {
    if (!proper(l) || !proper(m) || same(l, m)) {
        return outside_domain<Lines>();
    }
    // l / |l| +- m / |m|, times |l|^2 |m|: a single root.
    const RootSum size = square(normal(l));
    return (size * square(normal(m))).root().transform([&](const RootSum& product) {
        Lines both{mixed(l, product, m, size), mixed(l, product, m, -size)};
        std::erase_if(both, [](const PlaneLine& line) { return !proper(line); });
        return both;
    });
}
auto bisector_at(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> Result<PlaneLine> {
    if (a == b || c == b) {
        return outside_domain<PlaneLine>();
    }
    const PlanePoint u = minus(a, b);
    const PlanePoint v = minus(c, b);
    return (square(u) * square(v)).root().transform([&](const RootSum& product) {
        const PlanePoint middle = plus(times(u, product), times(v, square(u)));
        return middle == PlanePoint{} ? across(u, b) : along(middle, b);  // across for half a turn
    });
}
auto same_line(const PlaneLine& l, const PlaneLine& m) -> Result<bool> { return proper(l) && proper(m) ? Result<bool>{same(l, m)} : outside_domain<bool>(); }
auto parallel_lines(const PlaneLine& l, const PlaneLine& m) -> Result<bool> { return proper(l) && proper(m) ? Result<bool>{parallel(l, m)} : outside_domain<bool>(); }
auto perpendicular_lines(const PlaneLine& l, const PlaneLine& m) -> Result<bool> {
    return proper(l) && proper(m) ? Result<bool>{dot(normal(l), normal(m)).is_zero()} : outside_domain<bool>();
}
auto common_point(const PlaneLine& l, const PlaneLine& m) -> Result<std::optional<PlanePoint>> {
    if (!proper(l) || !proper(m) || same(l, m)) {
        return outside_domain<std::optional<PlanePoint>>();
    }
    if (parallel(l, m)) {
        return std::optional<PlanePoint>{};
    }
    return cross(normal(l), normal(m)).reciprocal().transform([&](const RootSum& r) {
        return std::optional{PlanePoint{.x = (l.b * m.c - m.b * l.c) * r, .y = (l.c * m.a - m.c * l.a) * r}};
    });
}
auto concurrent_lines(std::span<const PlaneLine> lines) -> Result<bool> {
    if (!std::ranges::all_of(lines, [](const PlaneLine& l) { return proper(l); })) {
        return outside_domain<bool>();
    }
    const auto other = std::ranges::find_if(lines, [&](const PlaneLine& l) { return !parallel(l, lines.front()); });
    if (other == lines.end()) {
        return std::ranges::all_of(lines, [&](const PlaneLine& l) { return same(l, lines.front()); });
    }
    // The determinant of the coefficients of three lines.
    const PlaneLine& l = lines.front();
    const PlaneLine& m = *other;
    const PlaneLine minors{.a = l.b * m.c - l.c * m.b, .b = l.c * m.a - l.a * m.c, .c = l.a * m.b - l.b * m.a};
    return std::ranges::all_of(lines, [&](const PlaneLine& n) { return (n.a * minors.a + n.b * minors.b + n.c * minors.c).is_zero(); });
}
auto side_of_line(const PlaneLine& l, const PlanePoint& p) -> Result<int> { return proper(l) ? Result<int>{value_at(l, p).sign()} : outside_domain<int>(); }
auto foot_on_line(const PlaneLine& l, const PlanePoint& p) -> Result<PlanePoint> {
    return proper(l) ? value_at(l, p).divide(square(normal(l))).transform([&](const RootSum& t) { return minus(p, times(normal(l), t)); }) : outside_domain<PlanePoint>();
}
auto mirror_in_line(const PlaneLine& l, const PlanePoint& p) -> Result<PlanePoint> {
    return foot_on_line(l, p).transform([&](const PlanePoint& foot) { return point_between(p, foot, number(2)); });
}
auto squared_distance_to_line(const PlaneLine& l, const PlanePoint& p) -> Result<RootSum> {
    const RootSum v = value_at(l, p);
    return proper(l) ? (v * v).divide(square(normal(l))) : outside_domain<RootSum>();
}

// ---- Circles ----------------------------------------------------------------------------------

auto circle_through(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> Result<PlaneCircle> {
    if (turn_of(a, b, c) == 0) {
        return outside_domain<PlaneCircle>();
    }
    const PlanePoint u = minus(b, a);
    const PlanePoint v = minus(c, a);
    return cross(u, v).reciprocal().transform([&](const RootSum& r) {
        const PlanePoint out = times(turned(minus(times(u, square(v)), times(v, square(u)))), half(r));
        return PlaneCircle{.centre = plus(a, out), .squared_radius = square(out)};
    });
}
auto circle_on_diameter(const PlanePoint& p, const PlanePoint& q) -> PlaneCircle {
    return {.centre = midpoint(p, q), .squared_radius = squared_distance(p, q).scale(fraction(1, 4))};
}
auto power_of_point(const PlaneCircle& k, const PlanePoint& p) -> Result<RootSum> {
    return proper(k) ? Result<RootSum>{squared_distance(p, k.centre) - k.squared_radius} : outside_domain<RootSum>();
}
auto line_meets_circle(const PlaneLine& l, const PlaneCircle& k) -> Result<std::vector<PlanePoint>> {
    if (!proper(l) || !proper(k)) {
        return outside_domain<Points>();
    }
    const RootSum size = square(normal(l));
    const RootSum v = value_at(l, k.centre);
    const RootSum inside = k.squared_radius * size - v * v;
    if (inside.sign() < 0) {
        return Points{};
    }
    return size.reciprocal().and_then([&](const RootSum& r) {
        return inside.root().transform([&](const RootSum& root) { return pair_around(minus(k.centre, times(normal(l), v * r)), turned(normal(l)), root * r); });
    });
}
auto circle_meets_circle(const PlaneCircle& k, const PlaneCircle& m) -> Result<std::vector<PlanePoint>> {
    if (!proper(k) || !proper(m) || k == m) {
        return outside_domain<Points>();
    }
    return k.centre == m.centre ? Result<Points>{Points{}} : radical_axis(k, m).and_then([&](const PlaneLine& axis) { return line_meets_circle(axis, k); });
}
auto tangents_from(const PlaneCircle& k, const PlanePoint& p) -> Result<std::vector<PlaneLine>> {
    if (!round(k)) {
        return outside_domain<Lines>();
    }
    const int place = (squared_distance(p, k.centre) - k.squared_radius).sign();
    if (place <= 0) {
        return place == 0 ? Lines{tangent_at(k, p)} : Lines{};
    }
    // The contacts see p and the centre at a right angle.
    return circle_meets_circle(k, circle_on_diameter(p, k.centre)).transform([&](const Points& contacts) {
        Lines lines;
        std::ranges::transform(contacts, std::back_inserter(lines), [&](const PlanePoint& c) { return tangent_at(k, c); });
        return lines;
    });
}
auto common_tangents(const PlaneCircle& k, const PlaneCircle& m) -> Result<std::vector<PlaneLine>> {
    if (!round(k) || !round(m) || k == m) {
        return outside_domain<Lines>();
    }
    const PlanePoint way = minus(m.centre, k.centre);
    const RootSum size = square(way);
    if (size.is_zero()) {
        return Lines{};
    }
    // Lines n x + c = 0 with |n| = 1 and the values r at one centre and +-s at the other. The part of n
    // along the way between the centres follows, and its other part has two signs. All times size.
    const auto with = [&](const RootSum& r, const RootSum& s) -> Result<Lines> {
        const RootSum part = s - r;
        const RootSum rest = size - part * part;
        if (rest.sign() < 0) {
            return Lines{};
        }
        return rest.root().transform([&](const RootSum& root) {
            Lines lines;
            for (const PlanePoint& n : pair_around(times(way, part), turned(way), root)) {
                lines.push_back({.a = n.x, .b = n.y, .c = r * size - dot(n, k.centre)});
            }
            return lines;
        });
    };
    return k.squared_radius.root().and_then([&](const RootSum& r) {
        return m.squared_radius.root().and_then([&](const RootSum& s) {
            return with(r, s).and_then([&](const Lines& outer) {
                return with(r, -s).transform([&](Lines lines) {
                    lines.insert(lines.begin(), outer.begin(), outer.end());
                    return lines;
                });
            });
        });
    });
}
auto polar_of(const PlaneCircle& k, const PlanePoint& p) -> Result<PlaneLine> {
    if (!round(k) || p == k.centre) {
        return outside_domain<PlaneLine>();
    }
    PlaneLine line = across(minus(p, k.centre), k.centre);
    line.c = line.c - k.squared_radius;
    return line;
}
auto pole_of(const PlaneCircle& k, const PlaneLine& l) -> Result<PlanePoint> {
    const RootSum v = value_at(l, k.centre);
    if (!round(k) || !proper(l) || v.is_zero()) {
        return outside_domain<PlanePoint>();
    }
    return k.squared_radius.divide(v).transform([&](const RootSum& t) { return minus(k.centre, times(normal(l), t)); });
}
auto radical_axis(const PlaneCircle& k, const PlaneCircle& m) -> Result<PlaneLine> {
    if (!proper(k) || !proper(m) || k.centre == m.centre) {
        return outside_domain<PlaneLine>();
    }
    const PlanePoint n = times(minus(m.centre, k.centre), number(2));
    return PlaneLine{.a = n.x, .b = n.y, .c = square(k.centre) - k.squared_radius - square(m.centre) + m.squared_radius};
}
auto invert_in_circle(const PlaneCircle& k, const PlanePoint& p) -> Result<PlanePoint> {
    if (!round(k) || p == k.centre) {
        return outside_domain<PlanePoint>();
    }
    return k.squared_radius.divide(squared_distance(p, k.centre)).transform([&](const RootSum& t) { return point_between(k.centre, p, t); });
}

// ---- Angles -----------------------------------------------------------------------------------

auto angle_of_steps(std::int64_t steps) -> PlaneAngle {
    const std::int64_t k = (steps % 24 + 24) % 24;
    return {.cosine = cosine_of_steps(k), .sine = cosine_of_steps((k + 18) % 24)};
}
auto angle_of_cosine(const RootSum& cosine) -> Result<PlaneAngle> {
    return (number(1) - cosine * cosine).root().transform([&](const RootSum& sine) { return PlaneAngle{.cosine = cosine, .sine = sine}; });
}
auto angle_at(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> Result<PlaneAngle> {
    if (a == b || c == b) {
        return outside_domain<PlaneAngle>();
    }
    const PlanePoint u = minus(a, b);
    const PlanePoint v = minus(c, b);
    return (square(u) * square(v)).root().and_then([](const RootSum& product) { return product.reciprocal(); }).transform([&](const RootSum& r) {
        return PlaneAngle{.cosine = dot(u, v) * r, .sine = cross(u, v) * r};
    });
}
auto sum_of_angles(const PlaneAngle& a, const PlaneAngle& b) -> PlaneAngle {
    return {.cosine = a.cosine * b.cosine - a.sine * b.sine, .sine = a.sine * b.cosine + a.cosine * b.sine};
}
auto angle_over_pi(const PlaneAngle& angle) -> Result<std::optional<BigRational>> {
    if (!on_unit_circle(angle)) {
        return outside_domain<std::optional<BigRational>>();
    }
    for (std::int64_t k = 0; k < 24; ++k) {
        if (angle_of_steps(k) == angle) {
            return std::optional{fraction(k, 12)};
        }
    }
    return std::optional<BigRational>{};
}
auto arccos_over_pi(const RootSum& cosine) -> Result<std::optional<BigRational>> {
    if ((number(1) - cosine * cosine).sign() < 0) {
        return outside_domain<std::optional<BigRational>>();
    }
    for (std::int64_t k = 0; k <= 12; ++k) {
        if (cosine_of_steps(k) == cosine) {
            return std::optional{fraction(k, 12)};
        }
    }
    // 2 cos(pi/5) and 2 cos(3 pi/5) are the roots of x^2 - x - 1, those of 4 pi/5 and 2 pi/5 their negatives.
    for (const int s : {1, -1}) {
        const RootSum x = cosine.scale(BigRational::from_int(2 * s));
        if (x * x - x == number(1)) {
            const std::int64_t k = x.sign() > 0 ? 1 : 3;
            return std::optional{fraction(s > 0 ? k : 5 - k, 5)};
        }
    }
    return std::optional<BigRational>{};
}
auto angle_in_radians(const PlaneAngle& angle) -> Result<double> {
    if (!on_unit_circle(angle)) {
        return outside_domain<double>();
    }
    return angle.cosine.approximate().and_then([&](double c) {
        return angle.sine.approximate().transform([&](double s) {
            const double turn = std::atan2(s, c);
            return turn < 0 ? turn + 2 * std::numbers::pi : turn;
        });
    });
}

}  // namespace nimblecas::geometry
