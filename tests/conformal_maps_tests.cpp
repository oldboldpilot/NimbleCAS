// Tests for nimblecas.conformal_maps. The values of the Schwarz-Christoffel maps are from their
// integrals and from elliptic integrals, both with mpmath.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.complex;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.complex_expressions;
import nimblecas.conformal_maps;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expression_of(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

using C = std::complex<double>;
using Points = std::array<SpherePoint, 3>;

auto q(std::int64_t n, std::int64_t d = 1) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }
auto z(std::int64_t re, std::int64_t im = 0) -> Complex { return Complex::make(q(re), q(im)); }
const SpherePoint infinity{};

auto map(const Complex& a, const Complex& b, const Complex& c, const Complex& d) -> Result<MoebiusMap> { return MoebiusMap::make(a, b, c, d); }
auto near(const Result<C>& r, C want, double tolerance = 1e-9) -> bool { return r && std::abs(*r - want) <= tolerance; }

auto sphere(TestContext& t) -> void {
    t.expect(to_sphere(z(0)) == SphereCoordinates{q(0), q(0), q(-1)} && to_sphere(infinity) == SphereCoordinates{q(0), q(0), q(1)}, "the poles");
    t.expect(to_sphere(z(1, 2)) == SphereCoordinates{q(1, 3), q(2, 3), q(2, 3)}, "1 + 2i");
    const auto back = from_sphere({q(1, 3), q(2, 3), q(2, 3)});
    t.expect(back && *back == SpherePoint{z(1, 2)}, "and back");
    const auto top = from_sphere({q(0), q(0), q(1)});
    t.expect(top && !*top, "infinity and back");
    t.expect(from_sphere({q(1), q(1), q(0)}) == std::unexpected(MathError::domain_error), "a point off the sphere");
    t.expect(chordal_distance_squared(z(0), infinity) == q(4) && chordal_distance_squared(z(1), z(0, 1)) == q(2) && chordal_distance_squared(infinity, infinity) == q(0),
             "distances");
    const auto r = cross_ratio(z(2), z(1), z(0), infinity);
    t.expect(r && *r == SpherePoint{z(2)}, "the cross ratio of the standard points");
    const auto s = cross_ratio(z(5), z(1), z(0), z(5));
    t.expect(s && !*s, "an infinite cross ratio");
    const auto far = cross_ratio(infinity, z(1), z(0), infinity);
    t.expect(far && !*far, "infinity twice");
    t.expect(!cross_ratio(z(1), z(1), z(1), z(2)), "three equal points");
}

auto moebius(TestContext& t) -> void {
    // The Cayley map (z - i)/(z + i): 0, 1, infinity to -1, -i, 1; the real line to the unit circle.
    const auto cayley = MoebiusMap::through(Points{z(0), z(1), infinity}, Points{z(-1), z(0, -1), z(1)});
    t.expect_that(map(z(1), z(0, -1), z(1), z(0, 1)), [&](const auto& value) { return cayley && cayley->same_map(value) == true; }, "through three points");
    const auto circle = cayley.and_then([](const MoebiusMap& m) { return m.image({q(0), z(0, 1), q(0)}); });
    t.expect(circle && circle->b.is_zero() && circle->a.numerator() != 0 && circle->c == circle->a.negate(), "the unit circle");
    t.expect(!MoebiusMap::make(z(1), z(2), z(2), z(4)) && !MoebiusMap::through(Points{z(0), z(0), z(1)}, Points{z(0), z(1), z(2)}), "no maps");
    t.expect_that(map(z(1), z(0), z(0), z(1)), [&](const auto& value) { return value.image({q(1), z(0), q(1)}).has_value() == false; }, "an empty circle");
    t.with(map(z(1), z(0), z(1), z(-1)), "map gives a value", [&](const auto& value) {
        const auto pole = value.apply(z(1));
        t.expect(pole && !*pole, "a pole");
    });

    t.expect_that(map(z(3), z(0), z(0), z(3)), [&](const auto& value) { return value.kind() == MoebiusKind::identity; }, "identity");
    t.expect_that(map(z(1), z(1), z(0), z(1)), [&](const auto& value) { return value.kind() == MoebiusKind::parabolic; }, "z + 1");
    t.expect_that(map(z(0), z(-1), z(1), z(0)), [&](const auto& value) { return value.kind() == MoebiusKind::elliptic; }, "-1/z");
    t.expect_that(map(z(0, 1), z(0), z(0), z(1)), [&](const auto& value) { return value.kind() == MoebiusKind::elliptic; }, "i z");
    t.expect_that(map(z(2), z(1), z(1), z(1)), [&](const auto& value) { return value.kind() == MoebiusKind::hyperbolic; }, "(2z + 1)/(z + 1)");
    t.expect_that(zip_results(map(z(1, 1), z(0), z(0), z(1)), map(z(-2), z(0), z(0), z(1))), [&](const auto& made) {
        const auto& [first, second] = made;
        return first.kind() == MoebiusKind::loxodromic && second.kind() == MoebiusKind::loxodromic;
    }, "(1 + i) z, -2 z");
    t.expect(to_string(MoebiusKind::elliptic) == "elliptic", "names");

    t.with(map(z(2), z(1), z(1), z(1)), "map gives a value", [&](const auto& value) {
        const auto golden = value.fixed_points();
        t.expect(golden && golden->size() == 2 && golden->front() && prove_complex_zero(Expr::sum({*golden->front(), expression_of("-(1 + sqrt(5))/2")})).has_value(), "two fixed points");
        t.expect_that(golden, [&](const auto& got) { return std::abs(eval_complex(*got.front(), {}).value_or(std::complex<double>{std::nan("")}) - (1 + std::sqrt(5.0)) / 2) < 1e-14 &&
                     std::abs(eval_complex(*got.back(), {}).value_or(std::complex<double>{std::nan("")}) - (1 - std::sqrt(5.0)) / 2) < 1e-14; }, "the golden section");
    });
    t.expect_that(map(z(2), z(1), z(1), z(1)), [&](const auto& value) {
        return near(value.multiplier(), std::pow((3 - std::sqrt(5.0)) / 2, 2), 1e-14);
    }, "its multiplier");
    t.with(map(z(1), z(1), z(0), z(1)), "map gives a value", [&](const auto& value) {
        const auto shift = value.fixed_points();
        t.expect(shift && shift->size() == 1 && !shift->front(), "z + 1 fixes infinity");
    });
    t.expect_that(map(z(1), z(0), z(0), z(1)), [&](const auto& value) {
        return value.fixed_points().transform([](const auto& p) { return p.size(); }) == std::size_t{0};
    }, "identity: no list");
}

auto wing(TestContext& t) -> void {
    t.expect(near(joukowski({0.0, 1.0}), 0.0) && near(joukowski({2.0, 0.0}), 2.5) && !joukowski(0.0), "values");
    t.expect(near(joukowski_inverse(2.5), 2.0) && near(joukowski_inverse(-2.5), -2.0) && near(joukowski_inverse(0.0), {0.0, 1.0}), "inverse");
    t.expect(near(joukowski_inverse({0.0, 1.5}), {0.0, 2.0}) && near(joukowski_inverse({0.0, -1.5}), {0.0, -2.0}), "on the imaginary axis");
    const auto flat = joukowski_profile(0.0, 1.0, 8);
    t.expect(flat && near((*flat)[0], 2.0) && near((*flat)[2], 0.0) && near((*flat)[4], -2.0), "a flat plate");
    const auto arc = joukowski_profile({0.0, 0.5}, 1.0, 40);  // an arc of the circle through +-2 and i
    t.expect(arc && std::ranges::all_of(*arc, [](C w) { return std::abs(std::abs(w - C{0.0, -1.5}) - 2.5) < 1e-12; }), "a circular arc");
    t.expect(!joukowski_profile({0.5, 0.0}, 1.0, 10) && !joukowski_profile(0.0, 1.0, 2), "refused");
}

auto polygons(TestContext& t) -> void {
    const std::vector<C> square{{1, 0}, {0, 1}, {-1, 0}, {0, -1}};
    const auto f = SchwarzChristoffel::make(square);
    t.expect(f && f->accuracy() < 1e-11, "a square");
    // The square with the corners i^k is z/1.3110287771461 times the integral of (1 - t^4)^(-1/2), up to a map of the disc.
    const auto centre = f.and_then([](const auto& m) { return m.inverse(0.0); });
    const auto slope = f.and_then([&](const auto& m) { return m.derivative(*centre); });
    t.expect(centre && slope && std::abs(std::abs(*slope) * (1 - std::norm(*centre)) - 1 / 1.3110287771460599) < 1e-9, "its conformal radius");
    // The points of a rectangle 2 : 1 correspond to -1, 1, 1/k, -1/k with K(k') = K(k), k^2 = 1/2.
    const std::vector<C> rectangle{{0, 0}, {2, 0}, {2, 1}, {0, 1}};
    const auto g = SchwarzChristoffel::make(rectangle);
    const auto p = g ? std::vector<C>(std::from_range, g->prevertices()) : std::vector<C>(4);
    const C ratio = (p[0] - p[2]) * (p[1] - p[3]) / ((p[0] - p[3]) * (p[1] - p[2]));
    t.expect(std::abs(ratio - std::pow(1 + std::sqrt(2.0), 4)) < 1e-8, "the cross ratio of a rectangle");
    const std::vector<C> triangle{{0, 0}, {1, 0}, {0.5, std::sqrt(0.75)}};
    const auto h = SchwarzChristoffel::make(triangle);
    const auto middle = h.and_then([](const auto& m) { return m.inverse({0.5, std::sqrt(1.0 / 12)}); });
    const auto rate = h.and_then([&](const auto& m) { return m.derivative(*middle); });
    t.expect(rate && std::abs(std::abs(*rate) * (1 - std::norm(*middle)) - std::sqrt(1.0 / 3) / 1.7666387502854499) < 1e-9, "a triangle");
    const std::vector<C> l_shape{{0, 0}, {2, 0}, {2, 1}, {1, 1}, {1, 2}, {0, 2}};
    const auto l = SchwarzChristoffel::make(l_shape);
    const auto inside = l.and_then([](const auto& m) { return m.inverse({0.5, 1.5}); });
    t.expect(inside && near(l->map(*inside), {0.5, 1.5}, 1e-9), "an L");
    t.expect(l && near(l->map(l->prevertices()[3]), {1, 1}, 1e-12) && !l->map(1.5) && !l->derivative(1.0), "corners and outside");
    t.expect(l && !l->inverse({1.5, 1.5}), "a point outside of the L");
    const std::vector<C> clockwise{{0, 0}, {0, 1}, {1, 1}, {1, 0}};
    const std::vector<C> crossed{{0, 0}, {1, 1}, {1, 0}, {0, 1}};
    t.expect(!SchwarzChristoffel::make(clockwise) && !SchwarzChristoffel::make(crossed) && !SchwarzChristoffel::make(std::vector<C>{{0, 0}, {1, 0}}), "no polygons");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.conformal_maps").test("sphere", sphere).test("moebius", moebius).test("wing", wing).test("polygons", polygons).run();
}
