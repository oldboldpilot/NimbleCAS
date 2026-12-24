// Fuzz tests for nimblecas.conics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Conics are made so that the answer is known: from a focus and a directrix, through given points, from
// two lines, or from an equation of a known kind in other coordinates.

import std;
import nimblecas.core;
import nimblecas.conics;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.plane_geometry;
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
auto z(i64 n, i64 d = 1) -> RootSum { return RootSum::from_rational(q(n, d)); }
auto point(const Numbers& n, std::size_t i) -> PlanePoint { return plane_point(q(n.at(2 * i)), q(n.at(2 * i + 1))); }
auto line(i64 a, i64 b, i64 c) -> PlaneLine { return {.a = z(a), .b = z(b), .c = z(c)}; }
auto turn(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c) -> int { return turn_of(a, b, c); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);
auto refused(const auto& r) -> bool { return r.transform([](const auto&) { return 0; }) == kDomain; }
auto proportional(const PlaneConic& k, const PlaneConic& m) -> bool {
    const std::array p{k.a, k.b, k.c, k.d, k.e, k.f};
    const std::array r{m.a, m.b, m.c, m.d, m.e, m.f};
    for (std::size_t i = 0; i < p.size(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            if (p[i] * r[j] != p[j] * r[i]) {
                return false;
            }
        }
    }
    return true;
}
auto on(const PlaneConic& k, const PlanePoint& p) -> bool { return conic_value(k, p).is_zero(); }
auto on(const PlaneLine& l, const PlanePoint& p) -> bool { return side_of_line(l, p) == 0; }

auto five_points(const Numbers& n, i64 a, i64 b, i64 c) -> fuzz::Verdict {
    const std::array p{point(n, 0), point(n, 1), point(n, 2), point(n, 3), point(n, 4)};
    const auto k = conic_through(p);
    bool unique = true;
    std::size_t in_line = 0;
    for (std::size_t i = 0; i < 5; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            unique = unique && p.at(i) != p.at(j);
            in_line = std::max<std::size_t>(in_line, static_cast<std::size_t>(std::ranges::count_if(p, [&](const PlanePoint& r) { return turn(p.at(i), p.at(j), r) == 0; })));
        }
    }
    if (!unique || in_line >= 4) {
        return holds(refused(k), "not one conic");
    }
    if (!k || !std::ranges::all_of(p, [&](const PlanePoint& r) { return on(*k, r); })) {
        return "a point is not on it";
    }
    const auto other = conic_through({p[4], p[2], p[0], p[1], p[3]});
    if (!other) { return "conic_through gives an error"; }
    if (!proportional(*k, *other)) {
        return "the order of the points";
    }
    const auto chord = line_through(p[0], p[1]);
    if (!chord) { return "line_through gives an error"; }
    const auto common = line_meets_conic(*chord, *k);
    if (in_line == 3) {
        const auto lines = conic_lines(*k);
        return holds(lines && lines->size() == 2 && proportional(conic_of_lines(lines->at(0), lines->at(1)), *k) && (turn(p[0], p[1], p[2]) != 0 || refused(common)), "three points on a line");
    }
    Points ends{p[0], p[1]};
    std::ranges::sort(ends, [](const PlanePoint& r, const PlanePoint& s) { return r.x < s.x || (r.x == s.x && r.y < s.y); });
    if (common != ends) {
        return "chord";
    }
    // The tangent at a point meets the conic there only.
    const auto at = conic_tangents(*k, p[0]);
    if (!at) { return "conic_tangents gives an error"; }
    if (at->size() != 1 || line_meets_conic(at->front(), *k) != Points{p[0]}) {
        return "tangent at a point";
    }
    const PlanePoint r = plane_point(q(a), q(b, 2));
    const auto polar = conic_polar(*k, r);
    const auto centre = conic_centre(*k);
    if (!polar) {
        return holds(refused(polar) && centre == r, "no polar line");
    }
    if (conic_pole(*k, *polar) != r) {
        return "pole of the polar line";
    }
    const auto tangents = conic_tangents(*k, r);
    if (!tangents) { return "conic_tangents gives an error"; }
    const int side = conic_value(*k, r).sign() * conic_invariants(*k).determinant.sign();
    const auto contacts = line_meets_conic(*polar, *k);
    if (!contacts) { return "line_meets_conic gives an error"; }
    if (tangents->size() != contacts->size() || tangents->size() > static_cast<std::size_t>(1 - side) || (side < 0 && tangents->empty()) || !std::ranges::all_of(*tangents, [&](const PlaneLine& l) { return on(l, r) && line_meets_conic(l, *k).transform([](const auto& points) { return points.size(); }) == 1UZ; })) {
        return "tangents";
    }
    const PlaneLine any = line(a, c, b);
    if (a == 0 && c == 0) {
        return holds(line_meets_conic(any, *k) == kDomain && conic_pole(*k, any) == kDomain, "no line");
    }
    const auto meet = line_meets_conic(any, *k);
    return holds(meet && std::ranges::all_of(*meet, [&](const PlanePoint& s) { return on(any, s) && on(*k, s); }), "a line");
}
auto of_focus(i64 x, i64 y, i64 a, i64 b, i64 c, i64 e, i64 f) -> fuzz::Verdict {
    const PlanePoint focus = plane_point(q(x), q(y));
    const PlaneLine directrix = line(a, b, c);
    const RootSum square = z(e, f);
    const auto k = conic_of_focus(focus, directrix, square);
    if ((a == 0 && b == 0) || a * x + b * y + c == 0 || e == 0) {
        return holds(refused(k), "no conic");
    }
    if (conic_kind(*k) != (e < f ? ConicKind::ellipse : e == f ? ConicKind::parabola : ConicKind::hyperbola) || squared_eccentricity(*k) != square) {
        return "kind or eccentricity";
    }
    const auto foci = conic_foci(*k);
    const auto polar = conic_polar(*k, focus);
    if (!foci || !std::ranges::contains(*foci, focus) || !polar || same_line(*polar, directrix) != true) {
        return "focus or directrix";
    }
    if (e == f) {
        // The vertex is half way from the focus to the directrix.
        return foot_on_line(directrix, focus).transform([&](const auto& value) -> fuzz::Verdict { return holds(foci->size() == 1 && parabola_vertex(*k) == midpoint(focus, value) && refused(conic_axes(*k)) && conic_centre(*k) == kDomain && ellipse_area_over_pi(*k) == kDomain, "vertex"); }).value_or(fuzz::Verdict{"foot_on_line gives an error"});
    }
    const auto axes = conic_axes(*k);
    const auto centre = conic_centre(*k);
    if (!axes || !centre) { return "conic_axes or conic_centre gives an error"; }
    const auto ends = line_meets_conic(axes->major, *k);
    if (!ends) { return "line_meets_conic gives an error"; }
    const RootSum minor = e < f ? axes->squared_semi_major - axes->squared_semi_minor : axes->squared_semi_major + axes->squared_semi_minor;
    if (foci->size() != 2 || midpoint(foci->at(0), foci->at(1)) != *centre || !on(axes->major, focus) || !on(axes->major, *centre) || !on(axes->minor, *centre) || perpendicular_lines(axes->major, axes->minor) != true || squared_distance(focus, *centre) != minor || ends->size() != 2 || squared_distance((*ends)[0], *centre) != axes->squared_semi_major || squared_distance((*ends)[1], *centre) != axes->squared_semi_major) {
        return "axes";
    }
    const auto across = line_meets_conic(axes->minor, *k);
    if (!across) { return "line_meets_conic gives an error"; }
    if (e > f) {
        return holds(across->empty() && ellipse_area_over_pi(*k) == kDomain && parabola_vertex(*k) == kDomain, "conjugate axis");
    }
    const auto area = ellipse_area_over_pi(*k);
    if (!area) { return "ellipse_area_over_pi gives an error"; }
    return holds(across->size() == 2 && squared_distance((*across)[0], *centre) == axes->squared_semi_minor && *area * *area == axes->squared_semi_major * axes->squared_semi_minor && area->sign() > 0, "area");
}
auto known_kind(const Numbers& n, i64 which, i64 scale) -> fuzz::Verdict {
    // u = n0 x + n1 y + n2 and v = n3 x + n4 y + n5 in place of x and y.
    using enum ConicKind;
    constexpr std::array kinds{ellipse, hyperbola, parabola, crossing_lines, parallel_lines, double_line, point, no_real_point, no_real_line};
    constexpr std::array<std::array<i64, 4>, 9> forms{{{1, 1, 0, -1}, {1, -1, 0, -1}, {1, 0, 1, 0}, {1, -1, 0, 0}, {1, 0, 0, -1}, {1, 0, 0, 0}, {1, 1, 0, 0}, {1, 1, 0, 1}, {1, 0, 0, 1}}};
    const auto& [uu, vv, v, one] = forms.at(static_cast<std::size_t>(which));
    if (n.at(0) * n.at(4) - n.at(1) * n.at(3) == 0 || scale == 0) {
        return fuzz::skip();
    }
    const auto value = [&](i64 x, i64 y) {
        const i64 s = n.at(0) * x + n.at(1) * y + n.at(2);
        const i64 t = n.at(3) * x + n.at(4) * y + n.at(5);
        return scale * (uu * s * s + vv * t * t + v * t + one);
    };
    // The coefficients from values: f, then a + d and a - d, ...
    const i64 f = value(0, 0);
    const i64 a = (value(1, 0) + value(-1, 0)) / 2 - f;
    const i64 c = (value(0, 1) + value(0, -1)) / 2 - f;
    const i64 d = value(1, 0) - a - f;
    const i64 e = value(0, 1) - c - f;
    const i64 b = value(1, 1) - a - c - d - e - f;
    const PlaneConic k{.a = z(a), .b = z(b), .c = z(c), .d = z(d), .e = z(e), .f = z(f)};
    const ConicKind want = which == 0 && a == c && b == 0 ? circle : kinds.at(static_cast<std::size_t>(which));
    if (conic_kind(k) != want || conic_value(k, plane_point(q(3), q(-2))) != z(value(3, -2))) {
        return "kind or value";
    }
    const auto lines = conic_lines(k);
    if (which < 3 || which == 7) {
        if (!refused(lines)) {
            return "lines of a proper conic";
        }
    } else if (!lines || lines->size() != (which == 5 ? 1U : which == 3 || which == 4 ? 2U : 0U) || (!lines->empty() && !proportional(conic_of_lines(lines->front(), lines->back()), k))) {
        return "lines";
    }
    // Turned by the angle with the cosine 3/5 and moved.
    const auto turned = [&](const PlaneConic& m) {
        const PlaneLine x{.a = z(3, 5), .b = z(-4, 5), .c = z(n.at(2))};
        const PlaneLine y{.a = z(4, 5), .b = z(3, 5), .c = z(n.at(5))};
        const PlaneLine unit{.a = {}, .b = {}, .c = z(1)};
        PlaneConic sum;
        const auto add = [&](const RootSum& s, const PlaneConic& t) { sum = {.a = sum.a + s * t.a, .b = sum.b + s * t.b, .c = sum.c + s * t.c, .d = sum.d + s * t.d, .e = sum.e + s * t.e, .f = sum.f + s * t.f}; };
        add(m.a, conic_of_lines(x, x));
        add(m.b, conic_of_lines(x, y));
        add(m.c, conic_of_lines(y, y));
        add(m.d, conic_of_lines(x, unit));
        add(m.e, conic_of_lines(y, unit));
        add(m.f, conic_of_lines(unit, unit));
        return sum;
    }(k);
    const ConicInvariants old = conic_invariants(k);
    const ConicInvariants now = conic_invariants(turned);
    return holds(old.trace == now.trace && old.minor == now.minor && old.determinant == now.determinant && conic_kind(turned) == want, "invariants");
}
auto circles(i64 x, i64 y, i64 r, i64 u, i64 v, i64 s) -> fuzz::Verdict {
    const PlaneCircle k{.centre = plane_point(q(x), q(y)), .squared_radius = z(r)};
    const PlaneCircle m{.centre = plane_point(q(u), q(v)), .squared_radius = z(s)};
    const PlaneConic first = conic_of_circle(k);
    const PlaneConic second = conic_of_circle(m);
    return holds(conic_kind(first) == (r == 0 ? ConicKind::point : ConicKind::circle) && conic_value(first, m.centre) == power_of_point(k, m.centre) && conic_meets_conic(first, second) == circle_meets_circle(k, m), "circles");
}
// (x - a)^2 + n (y - b)^2 + r = 0, and a multiple of it: the point (a, b) for r = 0, no point for r > 0.
auto equal_conics(i64 a, i64 b, i64 n, i64 r) -> fuzz::Verdict {
    const auto times = [&](i64 s) { return PlaneConic{.a = z(s), .b = z(0), .c = z(s * n), .d = z(-2 * s * a), .e = z(-2 * s * n * b), .f = z(s * (a * a + n * b * b + r))}; };
    return holds(conic_meets_conic(times(1), times(-3)) == (r == 0 ? Points{{.x = z(a), .y = z(b)}} : Points{}), "equal conics without a curve");
}
auto pencil(const Numbers& n, i64 a, i64 b, i64 c, i64 d) -> fuzz::Verdict {
    // Two conics through the same four points, no three on a line, have no other point in common.
    const std::array p{point(n, 0), point(n, 1), point(n, 2), point(n, 3)};
    if (turn(p[0], p[1], p[2]) == 0 || turn(p[0], p[1], p[3]) == 0 || turn(p[0], p[2], p[3]) == 0 || turn(p[1], p[2], p[3]) == 0 || a * d - b * c == 0) {
        return fuzz::skip();
    }
    const auto through = [&](std::size_t i, std::size_t j) { return line_through(p.at(i), p.at(j)); };
    const auto through_result = through(0, 1);
    const auto through_result_2 = through(2, 3);
    if (!through_result || !through_result_2) { return "through gives an error"; }
    const PlaneConic f = conic_of_lines(*through_result, *through_result_2);
    const auto through_result_3 = through(0, 2);
    const auto through_result_4 = through(1, 3);
    if (!through_result_3 || !through_result_4) { return "through gives an error"; }
    const PlaneConic g = conic_of_lines(*through_result_3, *through_result_4);
    const auto mix = [&](i64 s, i64 t) { return PlaneConic{.a = f.a * z(s) + g.a * z(t), .b = f.b * z(s) + g.b * z(t), .c = f.c * z(s) + g.c * z(t), .d = f.d * z(s) + g.d * z(t), .e = f.e * z(s) + g.e * z(t), .f = f.f * z(s) + g.f * z(t)}; };
    Points want(p.begin(), p.end());
    std::ranges::sort(want, [](const PlanePoint& r, const PlanePoint& s) { return r.x < s.x || (r.x == s.x && r.y < s.y); });
    const PlaneConic k = mix(a, b);
    const PlaneConic m = mix(c, d);
    if (!conic_kind(k) || !conic_kind(m)) {
        return fuzz::skip();  // a line and the line at infinity
    }
    return holds(conic_meets_conic(k, m) == want && refused(conic_meets_conic(k, k)), "four points");
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::integers(-4, 4);
    const auto points = [](std::size_t count) { return fuzz::vectors_of(fuzz::integers(-4, 4), 2 * count, 2 * count); };
    const auto six = fuzz::vectors_of(fuzz::integers(-3, 3), 6, 6);
    const auto kind = fuzz::integers(0, 8);
    const auto up = fuzz::integers(0, 6);
    const auto down = fuzz::integers(1, 5);
    const auto square = fuzz::integers(0, 20);
    return fuzz::Suite("fuzz: nimblecas.conics", 200)
        .function("conic_through", five_points, points(5), small, small, small)
        .function("line_meets_conic", five_points, points(5), small, small, small)
        .function("conic_polar", five_points, points(5), small, small, small)
        .function("conic_pole", five_points, points(5), small, small, small)
        .function("conic_tangents", five_points, points(5), small, small, small)
        .function("conic_of_focus", of_focus, small, small, small, small, small, up, down)
        .function("conic_centre", of_focus, small, small, small, small, small, up, down)
        .function("conic_axes", of_focus, small, small, small, small, small, up, down)
        .function("squared_eccentricity", of_focus, small, small, small, small, small, up, down)
        .function("conic_foci", of_focus, small, small, small, small, small, up, down)
        .function("parabola_vertex", of_focus, small, small, small, small, small, down, down)
        .function("ellipse_area_over_pi", of_focus, small, small, small, small, small, up, down)
        .function("conic_value", known_kind, six, kind, small)
        .function("conic_invariants", known_kind, six, kind, small)
        .function("conic_kind", known_kind, six, kind, small)
        .function("conic_lines", known_kind, six, kind, small)
        .function("conic_of_lines", known_kind, six, kind, small)
        .function("conic_of_circle", circles, small, small, square, small, small, square)
        .law("conic_meets_conic of equal conics", equal_conics, small, small, fuzz::integers(1, 5), fuzz::integers(0, 3))
        .function("conic_meets_conic", pencil, points(4), small, small, small, small)
        .run();
}
