// Fuzz tests for nimblecas.plane_geometry (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Coordinates on a small grid, where equal points, parallel lines and circles that touch are frequent,
// with fractions and roots now and then. The laws are the definitions of what is constructed.

import std;
import nimblecas.core;
import nimblecas.plane_geometry;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.root_sums;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::geometry;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;
using Points = std::vector<PlanePoint>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(i64 n, i64 d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(i64 n) -> RootSum { return RootSum::from_int(n); }
// Mostly -4 to 4, sometimes a fraction.
auto coordinate(i64 r) -> RootSum { return RootSum::from_rational(r % 90 >= 72 ? q(r % 9 - 4, r % 5 + 1) : q(r % 9 - 4)); }
auto rational_points(const Numbers& raw) -> Points {
    Points out;
    for (std::size_t i = 0; i + 1 < raw.size(); i += 2) {
        out.push_back({.x = coordinate(raw[i]), .y = coordinate(raw.at(i + 1))});
    }
    return out;
}
// With sqrt(2) added to some coordinates. For functions that need no root of a sum.
auto points_with_roots(const Numbers& raw) -> Points {
    Points out = rational_points(raw);
    return RootSum::root_of(q(2)).transform([&](const RootSum& root) -> Points {
        for (std::size_t i = 0; i < out.size(); ++i) {
            if (raw[i] % 7 == 0) {
                out[i].x = out[i].x + root;
            }
        }
        return out;
    }).value_or(Points{});
}
auto line_of(const Numbers& raw, std::size_t first) -> PlaneLine {
    const auto part = std::span{raw}.subspan(first, 3);
    return {.a = coordinate(part[0]), .b = coordinate(part[1]), .c = coordinate(part[2])};
}
auto proper(const PlaneLine& l) -> bool { return !l.a.is_zero() || !l.b.is_zero(); }
auto value_at(const PlaneLine& l, const PlanePoint& p) -> RootSum { return l.a * p.x + l.b * p.y + l.c; }
auto on(const PlaneLine& l, const PlanePoint& p) -> bool { return value_at(l, p).is_zero(); }
auto square(const RootSum& x) -> RootSum { return x * x; }
auto dot(const PlanePoint& o, const PlanePoint& a, const PlanePoint& b) -> RootSum { return (a.x - o.x) * (b.x - o.x) + (a.y - o.y) * (b.y - o.y); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);

auto on_segment(const PlanePoint& a, const PlanePoint& b, const PlanePoint& p) -> bool { return turn_of(a, b, p) == 0 && dot(p, a, b).sign() <= 0 && (a != b || p == a); }

auto points_laws(const Numbers& raw) -> fuzz::Verdict {
    const Points p = points_with_roots(raw);
    const RootSum half = RootSum::from_rational(q(1, 2));
    const PlanePoint m = midpoint(p[0], p[1]);
    const RootSum d = squared_distance(p[0], p[1]);
    // The area by the shoelace formula, written out.
    const RootSum area = p[0].x * p[1].y + p[1].x * p[2].y + p[2].x * p[0].y - p[1].x * p[0].y - p[2].x * p[1].y - p[0].x * p[2].y;
    if (turn_of(p[0], p[1], p[2]) != area.sign() || on_one_line(std::span{p}.first(3)) != area.is_zero()) {
        return "turn";
    }
    return holds(m == point_between(p[0], p[1], half) && squared_distance(m, p[0]).scale(q(4)) == d && squared_distance(m, p[1]) == squared_distance(m, p[0]) && point_between(p[0], p[1], z(0)) == p[0] && point_between(p[0], p[1], z(1)) == p[1] && d.is_zero() == (p[0] == p[1]), "points");
}
auto distances(const Numbers& raw) -> fuzz::Verdict {
    const Points p = rational_points(raw);
    const auto a = distance_between(p[0], p[1]);
    const auto b = distance_between(p[1], p[2]);
    const auto c = distance_between(p[0], p[2]);
    if (!a || !b || !c) { return "distance_between gives an error"; }
    const bool flat = on_segment(p[0], p[2], p[1]);
    const auto x = p[0].x.rational();
    const auto y = p[0].y.rational();
    return holds(a->sign() >= 0 && square(*a) == squared_distance(p[0], p[1]) && *a + *b >= *c && (*a + *b == *c) == flat && x && y && plane_point(*x, *y) == p[0], "triangle inequality");
}
auto circle_laws(const Numbers& raw) -> fuzz::Verdict {
    const Points p = points_with_roots(raw);
    const auto k = circle_through(p[0], p[1], p[2]);
    if (turn_of(p[0], p[1], p[2]) == 0) {
        const bool few = p[0] == p[1] || p[1] == p[2] || p[0] == p[2];
        return holds(k == kDomain && on_one_circle(std::span{p}.first(3)) == few, "a line");
    }
    const auto on_k = [&](const PlanePoint& x) { return power_of_point(*k, x).transform([&](const auto& value) { return value.is_zero(); }); };
    const auto on_k_result = on_k(p[0]);
    if (!on_k_result) { return "on_k gives an error"; }
    if (!*on_k_result) {
        return "the circle through three points";
    }
    const auto on_k_result_2 = on_k(p[1]);
    if (!on_k_result_2) { return "on_k gives an error"; }
    if (!*on_k_result_2) {
        return "the circle through three points";
    }
    const auto on_k_result_3 = on_k(p[2]);
    if (!on_k_result_3) { return "on_k gives an error"; }
    if (!*on_k_result_3) {
        return "the circle through three points";
    }
    const PlaneCircle d = circle_on_diameter(p[0], p[1]);
    // Thales
    return holds(on_one_circle(std::span{p}.first(4)) == on_k(p[3]) && power_of_point(d, p[3]) == dot(p[3], p[0], p[1]), "circle");
}
auto segment_laws(const Numbers& raw) -> fuzz::Verdict {
    const Points p = points_with_roots(raw);
    const auto common = common_segment(p[0], p[1], p[2], p[3]);
    const auto back = common_segment(p[3], p[2], p[1], p[0]);
    if (!common || *common != *back || common->size() > 2) {
        return "symmetry";
    }
    for (const PlanePoint& x : *common) {
        if (!on_segment(p[0], p[1], x) || !on_segment(p[2], p[3], x)) {
            return "not on both";
        }
    }
    // Two segments meet when the ends of each are on different sides of the other, or an end is on it.
    const bool cross = turn_of(p[0], p[1], p[2]) * turn_of(p[0], p[1], p[3]) < 0 && turn_of(p[2], p[3], p[0]) * turn_of(p[2], p[3], p[1]) < 0;
    std::vector<PlanePoint> ends;
    for (std::size_t i = 0; i < 4; ++i) {
        const bool first = i < 2;
        if (on_segment(p[first ? 2 : 0], p[first ? 3 : 1], p[i]) && !std::ranges::contains(ends, p[i])) {
            ends.push_back(p[i]);
        }
    }
    if (cross ? common->size() != 1 : common->size() != ends.size() || !std::ranges::all_of(ends, [&](const PlanePoint& e) { return std::ranges::contains(*common, e); })) {
        return "whether they meet";
    }
    // The nearest point: no nearer one at either end or in the direction of the segment.
    const auto n = nearest_on_segment(p[0], p[1], p[2]);
    if (!n) { return "nearest_on_segment gives an error"; }
    return holds(on_segment(p[0], p[1], *n) && dot(*n, p[2], p[0]).sign() <= 0 && dot(*n, p[2], p[1]).sign() <= 0, "nearest");
}
auto line_laws(const Numbers& raw) -> fuzz::Verdict {
    const Points p = points_with_roots(raw);
    const PlaneLine l = line_of(raw, 0);
    const auto through = line_through(p[2], p[3]);
    if (!proper(l)) {
        return holds(side_of_line(l, p[2]) == kDomain && foot_on_line(l, p[2]) == kDomain && mirror_in_line(l, p[2]) == kDomain && squared_distance_to_line(l, p[2]) == kDomain && !parallel_through(l, p[2]) && !perpendicular_through(l, p[2]) && same_line(l, l) == kDomain && parallel_lines(l, l) == kDomain && perpendicular_lines(l, l) == kDomain && !angle_bisectors(l, l) && concurrent_lines(std::array{l}) == kDomain, "no direction");
    }
    const auto foot = foot_on_line(l, p[2]);
    const auto down = perpendicular_through(l, p[2]);
    const auto beside = parallel_through(l, p[2]);
    const auto mirror = mirror_in_line(l, p[2]);
    if (!foot || !down || !beside || !mirror) { return "foot_on_line, perpendicular_through, parallel_through or mirror_in_line gives an error"; }
    if (!on(l, *foot) || !on(*down, *foot) || !on(*down, p[2]) || !on(*beside, p[2]) || perpendicular_lines(l, *down) != true || parallel_lines(l, *beside) != true || midpoint(*mirror, p[2]) != *foot || squared_distance_to_line(l, p[2]) != squared_distance(*foot, p[2]) || side_of_line(l, p[2]) != value_at(l, p[2]).sign()) {
        return "foot";
    }
    if (same_line(l, *beside) != on(l, p[2])) {
        return "the same line";
    }
    if (p[2] == p[3]) {
        return holds(!through && !perpendicular_bisector(p[2], p[3]), "equal points");
    }
    const auto middle = perpendicular_bisector(p[2], p[3]);
    if (!middle) { return "perpendicular_bisector gives an error"; }
    const RootSum difference = squared_distance(p[4], p[2]) - squared_distance(p[4], p[3]);
    return holds(on(*through, p[2]) && on(*through, p[3]) && side_of_line(*through, p[4]) == turn_of(p[2], p[3], p[4]) && side_of_line(*middle, p[4]) == difference.sign(), "through two points");
}
auto two_lines(const Numbers& raw) -> fuzz::Verdict {
    const PlaneLine l = line_of(raw, 0);
    const PlaneLine m = line_of(raw, 3);
    const PlaneLine n = line_of(raw, 6);
    if (!proper(l) || !proper(m) || !proper(n)) {
        return fuzz::skip();
    }
    const auto p = common_point(l, m);
    const auto bisectors = angle_bisectors(l, m);
    if (same_line(l, m) != false) {
        return holds(p == kDomain && !bisectors && parallel_lines(l, m) == true && concurrent_lines(std::array{l, m}) == true, "the same line");
    }
    if (parallel_lines(l, m) != !p->has_value() || bisectors->size() != (p->has_value() ? 2U : 1U)) {
        return "parallel";
    }
    if (p->has_value() && (!on(l, **p) || !on(m, **p) || concurrent_lines(std::array{l, m, n}) != on(n, **p))) {
        return "common point";
    }
    if (!p->has_value() && concurrent_lines(std::array{l, m, n}) != false) {
        return "parallel lines are not concurrent";
    }
    for (const PlaneLine& b : *bisectors) {
        // Any two points of the bisector are as far from l as from m.
        const auto x = foot_on_line(b, {});
        if (!x) { return "foot_on_line gives an error"; }
        const PlanePoint y{.x = x->x - b.b, .y = x->y + b.a};
        if (squared_distance_to_line(l, *x) != squared_distance_to_line(m, *x) || squared_distance_to_line(l, y) != squared_distance_to_line(m, y)) {
            return "bisector";
        }
    }
    return fuzz::pass();
}
auto corner(const Numbers& raw) -> fuzz::Verdict {
    const Points p = rational_points(raw);
    const auto angle = angle_at(p[0], p[1], p[2]);
    const auto l = bisector_at(p[0], p[1], p[2]);
    if (p[0] == p[1] || p[1] == p[2]) {
        return holds(angle == kDomain && !l, "no angle");
    }
    const auto first = line_through(p[1], p[0]);
    const auto mirror = mirror_in_line(*l, p[0]);
    if (!first || !mirror) { return "line_through or mirror_in_line gives an error"; }
    if (!on(*l, p[1]) || turn_of(p[1], *mirror, p[2]) != 0 || dot(p[1], *mirror, p[2]).sign() <= 0) {
        return "the bisector exchanges the rays";
    }
    const auto known = angle_over_pi(*angle);
    const auto radians = angle_in_radians(*angle);
    const auto x = dot(p[1], p[0], p[2]).approximate();
    const auto y = (value_at(*first, p[2])).approximate();
    if (!known || !radians || !x || !y) { return "angle_over_pi, angle_in_radians or approximate gives an error"; }
    const double want = std::atan2(*y, *x) + (*y < 0 ? 2 * std::numbers::pi : 0);
    return angle_at(p[2], p[1], p[0]).transform([&](const auto& value) -> fuzz::Verdict { return holds(std::abs(want - *radians) < 1e-13 && (!*known || std::abs((*known)->to_double() * std::numbers::pi - *radians) < 1e-13) && sum_of_angles(*angle, value) == angle_of_steps(0), "angle"); }).value_or(fuzz::Verdict{"angle_at gives an error"});
}
auto circles_and_lines(const Numbers& raw, i64 r, i64 s) -> fuzz::Verdict {
    const Points p = rational_points(raw);
    const PlaneCircle k{.centre = p[0], .squared_radius = z(r)};
    const PlaneCircle m{.centre = p[1], .squared_radius = z(s)};
    const PlaneLine l = line_of(raw, 4);
    if (r < 0) {
        return holds(power_of_point(k, p[1]) == kDomain && line_meets_circle(l, k) == kDomain && circle_meets_circle(k, m) == kDomain && !tangents_from(k, p[1]) && !common_tangents(k, m) && !polar_of(k, p[1]) && pole_of(k, l) == kDomain && !radical_axis(k, m) && invert_in_circle(k, p[1]) == kDomain, "negative radius");
    }
    const auto on_k = [&](const PlanePoint& x) { return squared_distance(x, p[0]) == z(r); };
    const auto on_m = [&](const PlanePoint& x) { return squared_distance(x, p[1]) == z(s); };
    if (proper(l)) {
        const auto common = line_meets_circle(l, k);
        if (!common) { return "line_meets_circle gives an error"; }
        const auto squared_distance_to_line_result = squared_distance_to_line(l, p[0]);
        if (!squared_distance_to_line_result) { return "squared_distance_to_line gives an error"; }
        const int order = (*squared_distance_to_line_result - z(r)).sign();
        if (common->size() != (order > 0 ? 0U : order == 0 ? 1U : 2U) || !std::ranges::all_of(*common, [&](const PlanePoint& x) { return on_k(x) && on(l, x); }) || (common->size() == 2 && !((*common)[0].x < (*common)[1].x || ((*common)[0].x == (*common)[1].x && (*common)[0].y < (*common)[1].y)))) {
            return "line and circle";
        }
    }
    if (s < 0 || k == m) {
        return holds(circle_meets_circle(k, m) == kDomain, "no two circles");
    }
    const auto common = circle_meets_circle(k, m);
    const auto d = distance_between(p[0], p[1]);
    const auto a = RootSum::root_of(q(r));
    const auto b = RootSum::root_of(q(s));
    if (!common || !d || !a || !b) { return "circle_meets_circle, distance_between or root_of gives an error"; }
    const int outside = (*d - *a - *b).sign();
    const int inside = (*d - (*a > *b ? *a - *b : *b - *a)).sign();
    const std::size_t want = outside > 0 || inside < 0 ? 0 : outside == 0 || inside == 0 ? 1 : 2;
    if (common->size() != want || !std::ranges::all_of(*common, [&](const PlanePoint& x) { return on_k(x) && on_m(x); })) {
        return "two circles";
    }
    if (p[0] != p[1]) {
        const auto axis = radical_axis(k, m);
        if (!axis) { return "radical_axis gives an error"; }
        const auto power_of_point_result = power_of_point(k, p[2]);
        const auto power_of_point_result_2 = power_of_point(m, p[2]);
        if (!power_of_point_result || !power_of_point_result_2) { return "power_of_point gives an error"; }
        if (value_at(*axis, p[2]) != *power_of_point_result - *power_of_point_result_2) {
            return "radical axis";
        }
    }
    return fuzz::pass();
}
auto tangent_laws(const Numbers& raw, i64 r, i64 s) -> fuzz::Verdict {
    const Points p = rational_points(raw);
    // Whole radii, so that the lengths stay within the kind of number.
    const PlaneCircle k{.centre = p[0], .squared_radius = z(r * r)};
    const PlaneCircle m{.centre = p[1], .squared_radius = z(s * s)};
    const auto lines = tangents_from(k, p[2]);
    if (!lines) { return "tangents_from gives an error"; }
    const auto power_of_point_result = power_of_point(k, p[2]);
    if (!power_of_point_result) { return "power_of_point gives an error"; }
    const int place = power_of_point_result->sign();
    if (lines->size() != static_cast<std::size_t>(place + 1)) {
        return "number of tangents";
    }
    const auto touches = [](const PlaneLine& l, const PlaneCircle& c) { return square(value_at(l, c.centre)) == c.squared_radius * (square(l.a) + square(l.b)); };
    if (!std::ranges::all_of(*lines, [&](const PlaneLine& l) { return proper(l) && on(l, p[2]) && touches(l, k); }) || (lines->size() == 2 && same_line((*lines)[0], (*lines)[1]) != false)) {
        return "tangents";
    }
    if (k == m) {
        return holds(!common_tangents(k, m), "equal circles");
    }
    const auto common = common_tangents(k, m);
    const auto d = distance_between(p[0], p[1]);
    if (!common || !d) { return "common_tangents or distance_between gives an error"; }
    const int outer = (*d - z(std::abs(r - s))).sign();
    const int inner = (*d - z(r + s)).sign();
    if (common->size() != static_cast<std::size_t>(p[0] == p[1] ? 0 : outer + 1 + inner + 1)) {
        return "number of common tangents";
    }
    for (std::size_t i = 0; i < common->size(); ++i) {
        if (!proper((*common)[i]) || !touches((*common)[i], k) || !touches((*common)[i], m)) {
            return "common tangent";
        }
        for (std::size_t j = 0; j < i; ++j) {
            if (same_line((*common)[i], (*common)[j]) != false) {
                return "a tangent twice";
            }
        }
    }
    return fuzz::pass();
}
auto polar_laws(const Numbers& raw, i64 r) -> fuzz::Verdict {
    const Points p = points_with_roots(raw);
    const PlaneCircle k{.centre = p[0], .squared_radius = z(r)};
    if (p[1] == p[0] || p[2] == p[0]) {
        return holds(p[1] != p[0] || (!polar_of(k, p[1]) && invert_in_circle(k, p[1]) == kDomain), "the centre");
    }
    const auto first = polar_of(k, p[1]);
    const auto second = polar_of(k, p[2]);
    const auto image = invert_in_circle(k, p[1]);
    if (!first || !second || !image) { return "polar_of or invert_in_circle gives an error"; }
    // La Hire; the pole of the polar; the inverse is the foot of the polar.
    return holds(on(*first, p[2]) == on(*second, p[1]) && pole_of(k, *first) == p[1] && foot_on_line(*first, p[0]) == *image && invert_in_circle(k, *image) == p[1] && squared_distance(p[0], *image) * squared_distance(p[0], p[1]) == square(z(r)) && dot(p[0], p[1], *image).sign() > 0, "polar");
}
auto steps(i64 a, i64 b) -> fuzz::Verdict {
    const PlaneAngle x = angle_of_steps(a);
    const PlaneAngle y = angle_of_steps(b);
    const auto known = angle_over_pi(x);
    if (!known) { return "angle_over_pi gives an error"; }
    const i64 k = (a % 24 + 24) % 24;
    if (*known != q(k, 12)) {
        return "steps";
    }
    const auto arccos_over_pi_result = arccos_over_pi(x.cosine);
    if (!arccos_over_pi_result) { return "arccos_over_pi gives an error"; }
    if (*arccos_over_pi_result != q(k > 12 ? 24 - k : k, 12)) {
        return "steps";
    }
    const auto approximate_result = x.cosine.approximate();
    if (!approximate_result) { return "approximate gives an error"; }
    if (std::abs(*approximate_result - std::cos(static_cast<double>(k) * std::numbers::pi / 12)) > 1e-15) {
        return "steps";
    }
    return holds(sum_of_angles(x, y) == angle_of_steps(k + b % 24) && sum_of_angles(x, angle_of_steps(-k)) == angle_of_steps(0), "sum");
}
auto cosines(i64 n, i64 d, i64 e) -> fuzz::Verdict {
    const auto root_of_result = RootSum::root_of(q(5));
    if (!root_of_result) { return "root_of gives an error"; }
    const RootSum c = RootSum::from_rational(q(n, d)) + root_of_result->scale(q(e, 4));
    const auto part = arccos_over_pi(c);
    const auto angle = angle_of_cosine(c);
    const auto value = c.approximate();
    if (!value) { return "approximate gives an error"; }
    if (c > z(1) || c < z(-1)) {
        return holds(part == kDomain && angle == kDomain, "outside");
    }
    if (angle && (!part || angle->sine.sign() < 0 || angle_over_pi(*angle) != part)) {
        return "angle of a cosine";
    }
    // Against the rational numbers with small denominators, in double.
    std::optional<BigRational> want;
    for (i64 m = 0; m <= 60; ++m) {
        if (std::abs(std::cos(static_cast<double>(m) * std::numbers::pi / 60) - *value) < 1e-13) {
            want = q(m, 60);
        }
    }
    return part.transform([&](const auto& ratio) { return holds(ratio == want, "arccos"); }).value_or(fuzz::Verdict{"arccos_over_pi gives an error"});
}

}  // namespace

auto main() -> int {
    const auto numbers = [](std::size_t count) { return fuzz::vectors_of(fuzz::integers(0, 6299), count, count); };
    const auto squares = fuzz::integers(-1, 30);
    const auto radii = fuzz::integers(1, 6);
    const auto any = fuzz::mixed(fuzz::integers(-50, 50), fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max()), 0.2);
    return fuzz::Suite("fuzz: nimblecas.plane_geometry", 300)
        .function("midpoint", points_laws, numbers(6))
        .function("point_between", points_laws, numbers(6))
        .function("squared_distance", points_laws, numbers(6))
        .function("turn_of", points_laws, numbers(6))
        .function("on_one_line", points_laws, numbers(6))
        .function("plane_point", distances, numbers(6))
        .function("distance_between", distances, numbers(6))
        .function("on_one_circle", circle_laws, numbers(8))
        .function("circle_through", circle_laws, numbers(8))
        .function("circle_on_diameter", circle_laws, numbers(8))
        .function("power_of_point", circle_laws, numbers(8))
        .function("nearest_on_segment", segment_laws, numbers(8))
        .function("common_segment", segment_laws, numbers(8))
        .function("line_through", line_laws, numbers(10))
        .function("parallel_through", line_laws, numbers(10))
        .function("perpendicular_through", line_laws, numbers(10))
        .function("perpendicular_bisector", line_laws, numbers(10))
        .function("same_line", line_laws, numbers(10))
        .function("side_of_line", line_laws, numbers(10))
        .function("foot_on_line", line_laws, numbers(10))
        .function("mirror_in_line", line_laws, numbers(10))
        .function("squared_distance_to_line", line_laws, numbers(10))
        .function("parallel_lines", two_lines, numbers(9))
        .function("perpendicular_lines", line_laws, numbers(10))
        .function("common_point", two_lines, numbers(9))
        .function("concurrent_lines", two_lines, numbers(9))
        .function("angle_bisectors", two_lines, numbers(9))
        .function("bisector_at", corner, numbers(6))
        .function("angle_at", corner, numbers(6))
        .function("angle_in_radians", corner, numbers(6))
        .function("line_meets_circle", circles_and_lines, numbers(8), squares, squares)
        .function("circle_meets_circle", circles_and_lines, numbers(8), squares, squares)
        .function("radical_axis", circles_and_lines, numbers(8), squares, squares)
        .function("tangents_from", tangent_laws, numbers(6), radii, radii)
        .function("common_tangents", tangent_laws, numbers(6), radii, radii)
        .function("polar_of", polar_laws, numbers(6), fuzz::integers(1, 30))
        .function("pole_of", polar_laws, numbers(6), fuzz::integers(1, 30))
        .function("invert_in_circle", polar_laws, numbers(6), fuzz::integers(1, 30))
        .function("angle_of_steps", steps, any, any)
        .function("sum_of_angles", steps, any, any)
        .function("angle_over_pi", steps, any, any)
        .function("angle_of_cosine", cosines, fuzz::integers(-9, 9), fuzz::integers(1, 5), fuzz::integers(-1, 1))
        .function("arccos_over_pi", cosines, fuzz::integers(-9, 9), fuzz::integers(1, 5), fuzz::integers(-1, 1))
        .run();
}
