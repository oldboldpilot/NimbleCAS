// Fuzz tests for nimblecas.triangle_geometry (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The centres and circles are checked by their geometric definitions, not by coordinates.

import std;
import nimblecas.core;
import nimblecas.triangle_geometry;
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
using enum TriangleCentre;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto q(i64 n, i64 d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto z(i64 n) -> RootSum { return RootSum::from_int(n); }
auto coordinate(i64 r) -> BigRational { return r % 90 >= 80 ? q(r % 9 - 4, r % 5 + 1) : q(r % 9 - 4); }
auto point_of(const Numbers& raw, std::size_t i) -> PlanePoint { return plane_point(coordinate(raw.at(i)), coordinate(raw.at(i + 1))); }
auto triangle_of(const Numbers& raw, std::size_t i) -> PlaneTriangle { return {point_of(raw, i), point_of(raw, i + 2), point_of(raw, i + 4)}; }
auto flat(const PlaneTriangle& t) -> bool { return turn_of(t[0], t[1], t[2]) == 0; }
auto side_lines(const PlaneTriangle& t) -> std::array<PlaneLine, 3> { return zip_results(line_through(t[1], t[2]), line_through(t[2], t[0]), line_through(t[0], t[1])).transform(unpacked([&](const auto& first, const auto& second, const auto& third) -> std::array<PlaneLine, 3> { return {first, second, third}; })).value_or(std::array<PlaneLine, 3>{}); }
auto on(const PlaneLine& l, const PlanePoint& p) -> bool { return side_of_line(l, p) == 0; }
auto centre(const PlaneTriangle& t, TriangleCentre c) -> PlanePoint { return triangle_centre(t, c).transform([&](const auto& value) -> PlanePoint { return value; }).value_or(PlanePoint{}); }
constexpr auto kDomain = std::unexpected(MathError::domain_error);

auto construction(i64 a, i64 b, i64 c, i64 d) -> fuzz::Verdict {
    const RootSum x = RootSum::from_rational(q(a, d));
    const RootSum y = RootSum::from_rational(q(b, d));
    const RootSum w = RootSum::from_rational(q(c, d));
    const auto t = triangle_from_sides(x, y, w);
    if (a <= 0 || b <= 0 || c <= 0 || a + b <= c || b + c <= a || c + a <= b) {
        return holds(t == kDomain, "no such triangle");
    }
    const auto m = triangle_measures(*t);
    if (!m) { return "triangle_measures gives an error"; }
    if (m->sides != std::array{x, y, w} || turn_of((*t)[0], (*t)[1], (*t)[2]) != 1) {
        return "sides";
    }
    // Heron
    const RootSum s = m->perimeter.scale(q(1, 2));
    if (m->area * m->area != s * (s - x) * (s - y) * (s - w)) {
        return "Heron";
    }
    const auto at_a = angle_at((*t)[1], (*t)[0], (*t)[2]);
    const auto at_b = angle_at((*t)[2], (*t)[1], (*t)[0]);
    if (!at_a || !at_b) { return "angle_at gives an error"; }
    const auto both = triangles_from_opposite_angle(x, w, *at_a);
    if (!both) { return "triangles_from_opposite_angle gives an error"; }
    // Two triangles for a side a below c and an angle at C that is not right.
    const bool two = a < c && w * w != x * x + y * y;
    return holds(triangle_from_two_sides(y, *at_a, w) == *t && triangle_from_one_side(*at_a, w, *at_b) == *t && triangle_from_two_angles(*at_a, *at_b, x) == *t && std::ranges::contains(*both, *t) && both->size() == (two ? 2U : 1U) && std::ranges::all_of(*both, [&](const PlaneTriangle& u) { return squared_distance(u[1], u[2]) == x * x && angle_at(u[1], u[0], u[2]) == *at_a; }), "from sides and angles");
}
auto bad_angles(i64 k, i64 m, i64 a) -> fuzz::Verdict {
    const PlaneAngle at_a = angle_of_steps(k);
    const PlaneAngle at_b = angle_of_steps(m);
    const RootSum side = z(a);
    const bool first = k > 0 && k < 12 && a > 0;
    const bool both = first && m > 0 && k + m < 12;
    const auto t = triangle_from_one_side(at_a, side, at_b);
    if (triangle_from_two_sides(side, at_a, side).has_value() != first || triangles_from_opposite_angle(side, side, at_a).has_value() != first || t.has_value() != both || triangle_from_two_angles(at_a, at_b, side).has_value() != both) {
        return "limits of the angles";
    }
    return holds(!both || (angle_at((*t)[2], (*t)[1], (*t)[0]) == at_b && angle_at((*t)[1], (*t)[0], (*t)[2]) == at_a), "angles");
}
auto measures(const Numbers& raw) -> fuzz::Verdict {
    const PlaneTriangle t = triangle_of(raw, 0);
    const PlaneTriangle u = triangle_of(raw, 6);
    if (flat(t)) {
        return holds(triangle_measures(t) == kDomain && triangle_kind(t) == kDomain && congruent_triangles(t, u) == kDomain && similar_triangles(u, t) == kDomain && !barycentric_weights(t, u[0]) && !barycentric_point(t, {z(1), z(1), z(1)}) && !triangle_centre(t, centroid) && !triangle_circle(t, TriangleCircle::incircle) && !euler_line(t) && !pedal_triangle(t, u[0]) && !isogonal_conjugate(t, u[0]), "flat");
    }
    const auto m = triangle_measures(t);
    if (!m) { return "triangle_measures gives an error"; }
    if (m->inradius * m->perimeter != m->area.scale(q(2)) || m->circumradius * m->area.scale(q(4)) != m->sides[0] * m->sides[1] * m->sides[2] || m->area.sign() != 1) {
        return "measures";
    }
    // The cosines give the kind.
    const auto angle_at_result = angle_at(t[1], t[0], t[2]);
    const auto angle_at_result_2 = angle_at(t[2], t[1], t[0]);
    const auto angle_at_result_3 = angle_at(t[0], t[2], t[1]);
    if (!angle_at_result || !angle_at_result_2 || !angle_at_result_3) { return "angle_at gives an error"; }
    const std::array corners{angle_at_result->cosine, angle_at_result_2->cosine, angle_at_result_3->cosine};
    const int least = std::ranges::min({corners[0].sign(), corners[1].sign(), corners[2].sign()});
    const auto pairs = static_cast<std::size_t>(corners[0] == corners[1]) + static_cast<std::size_t>(corners[1] == corners[2]) + static_cast<std::size_t>(corners[2] == corners[0]);
    const TriangleKind want{.angle = least > 0 ? LargestAngle::acute : least == 0 ? LargestAngle::right : LargestAngle::obtuse, .equal_sides = pairs == 3 ? 3U : pairs + 1};
    if (triangle_kind(t) != want) {
        return "kind";
    }
    // Moved, turned by the angle of (3, 4, 5), mirrored and stretched.
    const auto image = [](const PlanePoint& p, i64 by) { return PlanePoint{.x = (p.x.scale(q(3)) + p.y.scale(q(4))).scale(q(by, 5)) + z(7), .y = (p.x.scale(q(4)) - p.y.scale(q(3))).scale(q(by, 5))}; };
    const PlaneTriangle same{image(t[2], 1), image(t[0], 1), image(t[1], 1)};
    const PlaneTriangle larger{image(t[1], 3), image(t[0], 3), image(t[2], 3)};
    if (congruent_triangles(t, same) != true || similar_triangles(t, larger) != true || congruent_triangles(t, larger) != false) {
        return "images";
    }
    if (!flat(u)) {
        auto a = m->sides;
        const auto triangle_measures_result = triangle_measures(u);
        if (!triangle_measures_result) { return "triangle_measures gives an error"; }
        auto b = triangle_measures_result->sides;
        std::ranges::sort(a);
        std::ranges::sort(b);
        return holds(congruent_triangles(t, u) == (a == b) && similar_triangles(t, u) == (a[0] * b[1] == a[1] * b[0] && a[0] * b[2] == a[2] * b[0]), "two triangles");
    }
    return fuzz::pass();
}
auto weights(const Numbers& raw) -> fuzz::Verdict {
    const PlaneTriangle t = triangle_of(raw, 0);
    const PlanePoint p = point_of(raw, 6);
    if (flat(t)) {
        return fuzz::skip();
    }
    const auto w = barycentric_weights(t, p);
    if (!w) { return "barycentric_weights gives an error"; }
    const std::array around{turn_of(t[1], t[2], p), turn_of(t[2], t[0], p), turn_of(t[0], t[1], p)};
    const int sense = turn_of(t[0], t[1], t[2]);
    for (std::size_t i = 0; i < 3; ++i) {
        if ((*w)[i].sign() != around[i] * sense) {
            return "signs of the weights";
        }
    }
    if ((*w)[0] + (*w)[1] + (*w)[2] != z(1) || barycentric_point(t, *w) != p || barycentric_point(t, {(*w)[0].scale(q(-7)), (*w)[1].scale(q(-7)), (*w)[2].scale(q(-7))}) != p) {
        return "weights";
    }
    const auto pedal = pedal_triangle(t, p);
    if (!pedal) { return "pedal_triangle gives an error"; }
    const auto lines = side_lines(t);
    for (std::size_t i = 0; i < 3; ++i) {
        if ((*pedal)[i] != foot_on_line(lines[i], p)) {
            return "feet";
        }
    }
    const bool on_circle = on_one_circle(std::array{t[0], t[1], t[2], p});
    const auto conjugate = isogonal_conjugate(t, p);
    if (flat(*pedal) != on_circle || conjugate.has_value() != (!on_circle && around[0] * around[1] * around[2] != 0)) {
        return "Simson";
    }
    if (!conjugate) {
        return fuzz::pass();
    }
    // The two points have one pedal circle, and the map is its own inverse.
    const auto other = pedal_triangle(t, *conjugate);
    if (!other) { return "pedal_triangle gives an error"; }
    return holds(isogonal_conjugate(t, *conjugate) == p && on_one_circle(std::array{(*pedal)[0], (*pedal)[1], (*pedal)[2], (*other)[0], (*other)[1], (*other)[2]}), "isogonal conjugate");
}
auto simple_centres(const Numbers& raw) -> fuzz::Verdict {
    const PlaneTriangle t = triangle_of(raw, 0);
    if (flat(t)) {
        return fuzz::skip();
    }
    const PlanePoint g = centre(t, centroid);
    const PlanePoint o = centre(t, circumcentre);
    const PlanePoint h = centre(t, orthocentre);
    const PlanePoint n = centre(t, nine_point_centre);
    const auto lines = side_lines(t);
    for (std::size_t i = 0; i < 3; ++i) {
        const auto altitude = perpendicular_through(lines[i], t[i]);
        const auto median = line_through(t[i], midpoint(t.at((i + 1) % 3), t.at((i + 2) % 3)));
        if (!altitude || !median) { return "perpendicular_through or line_through gives an error"; }
        if (!on(*altitude, h) || !on(*median, g) || squared_distance(o, t[i]) != squared_distance(o, t[0])) {
            return "altitudes, medians or circumcentre";
        }
    }
    const auto nine = triangle_circle(t, TriangleCircle::nine_point_circle);
    const auto feet = pedal_triangle(t, h);
    if (!nine || !feet) { return "triangle_circle or pedal_triangle gives an error"; }
    if (nine->centre != n || midpoint(o, h) != n || power_of_point(*nine, (*feet)[0]) != z(0) || power_of_point(*nine, (*feet)[1]) != z(0) || power_of_point(*nine, (*feet)[2]) != z(0) || power_of_point(*nine, midpoint(h, t[0])) != z(0)) {
        return "nine-point circle";
    }
    if (triangle_circle(t, TriangleCircle::circumcircle) != circle_through(t[0], t[1], t[2]) || midpoint(h, centre(t, de_longchamps_point)) != o) {
        return "circumcircle";
    }
    const auto symmedian = isogonal_conjugate(t, g);
    const auto euler = euler_line(t);
    return holds(centre(t, symmedian_point) == symmedian && (g == h ? euler == std::unexpected(MathError::domain_error) || !euler : on(*euler, g) && on(*euler, h) && on(*euler, o)), "symmedian point and Euler's line");
}
auto centres_with_roots(const Numbers& raw) -> fuzz::Verdict {
    const PlaneTriangle t = triangle_of(raw, 0);
    if (flat(t)) {
        return fuzz::skip();
    }
    const auto lines = side_lines(t);
    const auto touches = [&](TriangleCircle which) {
        return triangle_circle(t, which).transform([&](const PlaneCircle& k) {
            return std::ranges::all_of(lines, [&](const PlaneLine& l) { return squared_distance_to_line(l, k.centre) == k.squared_radius; });
        }).value_or(false);
    };
    if (!touches(TriangleCircle::incircle) || !touches(TriangleCircle::excircle_a) || !touches(TriangleCircle::excircle_b) || !touches(TriangleCircle::excircle_c)) {
        return "touching circles";
    }
    const PlanePoint i = centre(t, incentre);
    const auto signs = [&](const PlanePoint& p) {
        return barycentric_weights(t, p).transform([](const auto& w) { return std::array{w[0].sign(), w[1].sign(), w[2].sign()}; }).value_or(std::array{-9, -9, -9});
    };
    const std::array excentres{centre(t, excentre_a), centre(t, excentre_b), centre(t, excentre_c)};
    if (signs(i) != std::array{1, 1, 1} || signs(excentres[0]) != std::array{-1, 1, 1} || signs(excentres[1]) != std::array{1, -1, 1} || signs(excentres[2]) != std::array{1, 1, -1}) {
        return "place of the centres";
    }
    // Cevians through the points of contact, by the definitions of Gergonne and Nagel.
    const auto contact = pedal_triangle(t, i);
    if (!contact) { return "pedal_triangle gives an error"; }
    const PlanePoint gergonne = centre(t, gergonne_point);
    const PlanePoint nagel = centre(t, nagel_point);
    for (std::size_t k = 0; k < 3; ++k) {
        if (turn_of(t[k], (*contact)[k], gergonne) != 0) {
            return "Gergonne or Nagel";
        }
        const auto foot_on_line_result = foot_on_line(lines[k], excentres[k]);
        if (!foot_on_line_result) { return "foot_on_line gives an error"; }
        if (turn_of(t[k], *foot_on_line_result, nagel) != 0) {
            return "Gergonne or Nagel";
        }
    }
    // The Spieker centre is the incentre of the triangle of the middles; the mittenpunkt is on the
    // lines from the excentres to the middles.
    const PlaneTriangle middles{midpoint(t[1], t[2]), midpoint(t[2], t[0]), midpoint(t[0], t[1])};
    const PlanePoint m = centre(t, mittenpunkt);
    if (centre(t, spieker_centre) != centre(middles, incentre) || turn_of(excentres[0], middles[0], m) != 0 || turn_of(excentres[1], middles[1], m) != 0) {
        return "Spieker centre or mittenpunkt";
    }
    const auto feuerbach = triangle_centre(t, feuerbach_point);
    const auto triangle_kind_result = triangle_kind(t);
    if (!triangle_kind_result) { return "triangle_kind gives an error"; }
    if (triangle_kind_result->equal_sides == 3) {
        return holds(feuerbach == kDomain, "equal sides");
    }
    const auto inner = triangle_circle(t, TriangleCircle::incircle);
    const auto nine = triangle_circle(t, TriangleCircle::nine_point_circle);
    if (!inner || !nine) { return "triangle_circle gives an error"; }
    return holds(power_of_point(*inner, *feuerbach) == z(0) && power_of_point(*nine, *feuerbach) == z(0), "Feuerbach");
}
auto isogonic(const Numbers& raw) -> fuzz::Verdict {
    const PlaneTriangle t = triangle_of(raw, 0);
    if (flat(t)) {
        return fuzz::skip();
    }
    const PlanePoint f = centre(t, first_isogonic_centre);
    const PlanePoint s = centre(t, first_isodynamic_point);
    // The isogonic centre is on the lines from the corners to the tips of equilateral triangles outside.
    const int sense = turn_of(t[0], t[1], t[2]);
    const auto root_of_result = RootSum::root_of(q(3, 4));
    if (!root_of_result) { return "root_of gives an error"; }
    const RootSum height = root_of_result->scale(q(sense));
    for (std::size_t i = 0; i < 3; ++i) {
        const PlanePoint& b = t.at((i + 1) % 3);
        const PlanePoint& c = t.at((i + 2) % 3);
        const PlanePoint m = midpoint(b, c);
        const PlanePoint tip{.x = m.x + (c.y - b.y) * height, .y = m.y - (c.x - b.x) * height};
        if (turn_of(t[i], tip, f) != 0) {
            return "isogonic centre";
        }
    }
    // The distances from the isodynamic points to the corners are as 1/a, 1/b, 1/c; the first is inside of
    // the circumcircle.
    const RootSum a = squared_distance(s, t[0]) * squared_distance(t[1], t[2]);
    const auto around = triangle_circle(t, TriangleCircle::circumcircle);
    if (!around) { return "triangle_circle gives an error"; }
    return power_of_point(*around, s).transform([&](const auto& value) -> fuzz::Verdict { return holds(value.sign() < 0 && a == squared_distance(s, t[1]) * squared_distance(t[2], t[0]) && a == squared_distance(s, t[2]) * squared_distance(t[0], t[1]), "isodynamic point"); }).value_or(fuzz::Verdict{"power_of_point gives an error"});
}

}  // namespace

auto main() -> int {
    const auto numbers = [](std::size_t count) { return fuzz::vectors_of(fuzz::integers(0, 6299), count, count); };
    const auto side = fuzz::integers(-1, 12);
    const auto step = fuzz::integers(0, 23);
    return fuzz::Suite("fuzz: nimblecas.triangle_geometry", 200)
        .function("triangle_from_sides", construction, side, side, side, fuzz::integers(1, 4))
        .function("triangle_from_two_sides", construction, side, side, side, fuzz::integers(1, 4))
        .function("triangle_from_one_side", bad_angles, step, step, fuzz::integers(-1, 9))
        .function("triangle_from_two_angles", bad_angles, step, step, fuzz::integers(-1, 9))
        .function("triangles_from_opposite_angle", construction, side, side, side, fuzz::integers(1, 4))
        .function("triangle_measures", measures, numbers(12))
        .function("triangle_kind", measures, numbers(12))
        .function("congruent_triangles", measures, numbers(12))
        .function("similar_triangles", measures, numbers(12))
        .function("barycentric_point", weights, numbers(8))
        .function("barycentric_weights", weights, numbers(8))
        .function("isogonal_conjugate", weights, numbers(8))
        .function("pedal_triangle", weights, numbers(8))
        .function("euler_line", simple_centres, numbers(6))
        .function("triangle_centre", centres_with_roots, numbers(6))
        .function("triangle_circle", centres_with_roots, numbers(6))
        .law("isogonic", isogonic, numbers(6))
        .run();
}
