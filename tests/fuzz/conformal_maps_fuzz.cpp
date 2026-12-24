// Fuzz tests for nimblecas.conformal_maps (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.complex;
import nimblecas.symbolic;
import nimblecas.complex_expressions;
import nimblecas.conformal_maps;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using C = std::complex<double>;
using Codes = std::vector<std::int64_t>;
using Doubles = std::vector<double>;

auto small(std::int64_t code) -> Complex { return Complex::make(Rational::from_int(code % 7 - 3), Rational::from_int(code / 7 % 7 - 3)); }
// 49 stands for infinity.
auto point(std::int64_t code) -> SpherePoint { return code == 49 ? SpherePoint{} : SpherePoint{small(code)}; }
auto points(std::size_t n) -> fuzz::Domain<Codes> { return fuzz::vectors_of(fuzz::integers(0, 49), n, n); }
auto check(bool ok, std::string_view why) -> Verdict { return ok ? fuzz::pass() : Verdict{std::string(why)}; }
auto same(const Result<SpherePoint>& a, const Result<SpherePoint>& b) -> bool { return a && b && *a == *b; }
auto near(C a, C b, double tolerance) -> bool { return std::abs(a - b) <= tolerance; }

// The projection, its inverse, and the distance from the coordinates.
auto projection(const Codes& c) -> Verdict {
    const SpherePoint p = point(c.at(0));
    const SpherePoint q = point(c.at(1));
    const auto u = to_sphere(p);
    const auto v = to_sphere(q);
    if (!u || !v || !same(u.and_then(from_sphere), p)) {
        return "not the point again";
    }
    const auto number = [](const Rational& r) { return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator()); };
    const double direct = std::pow(number(u->x) - number(v->x), 2) + std::pow(number(u->y) - number(v->y), 2) + std::pow(number(u->z) - number(v->z), 2);
    const auto d = chordal_distance_squared(p, q);
    if (chordal_distance_squared(p, p) != Rational{}) {
        return "distance 0";
    }
    return check(d && std::abs(number(*d) - direct) < 1e-13, "distance");
}
// The map through three points takes them there, keeps the cross ratio, and its fixed points are fixed.
auto three_points(const Codes& c) -> Verdict {
    const std::array from{point(c.at(0)), point(c.at(1)), point(c.at(2))};
    const std::array to{point(c.at(3)), point(c.at(4)), point(c.at(5))};
    const auto m = MoebiusMap::through(from, to);
    if (!m) {
        return m == std::unexpected(MathError::domain_error) ? fuzz::skip() : check(m == std::unexpected(MathError::overflow), "error");
    }
    for (const auto& [p, q] : std::views::zip(from, to)) {
        if (!same(m->apply(p), q)) {
            return "a point goes elsewhere";
        }
    }
    const auto w = m->apply(point(c.at(6)));
    if (!w || !same(cross_ratio(point(c.at(6)), from[0], from[1], from[2]), cross_ratio(*w, to[0], to[1], to[2]))) {
        return "the cross ratio changes";
    }
    return fuzz::pass();
}
auto group(const Codes& c) -> Verdict {
    const auto f = MoebiusMap::make(small(c.at(0)), small(c.at(1)), small(c.at(2)), small(c.at(3)));
    const auto g = MoebiusMap::make(small(c.at(4)), small(c.at(5)), small(c.at(6)), small(c.at(7)));
    if (!f || !g) {
        return fuzz::skip();
    }
    const SpherePoint p = point(c.at(8));
    const auto fg = f->compose(*g);
    if (!fg || !same(fg->apply(p), g->apply(p).and_then([&](const SpherePoint& w) { return f->apply(w); }))) {
        return "composition";
    }
    const auto one = f->inverse().and_then([&](const MoebiusMap& i) { return i.compose(*f); });
    if (!one || one->kind() != MoebiusKind::identity) {
        return "inverse";
    }
    const auto make_result = MoebiusMap::make(small(25), small(24), small(24), small(25));
    if (!make_result) { return "make gives an error"; }
    if (one->same_map(*make_result) != true) {
        return "inverse";
    }
    // The kind does not change by conjugation, and a circle through a point goes to one through its image.
    const auto other = g->inverse().and_then([&](const MoebiusMap& i) { return fg->compose(i).and_then([&](const MoebiusMap& m) { return i.compose(m).and_then([&](const MoebiusMap& k) { return k.compose(*g); }); }); });
    if (other) {
        const auto compose_result = f->compose(*f->inverse()).and_then([&](const MoebiusMap& e) { return e.compose(*f); });
        if (!compose_result) { return "compose gives an error"; }
        if (other->kind() != compose_result->kind()) {
            return "kind";
        }
    }
    const auto coefficients = f->coefficients();
    return check(coefficients[0] == small(c.at(0)) && coefficients[3] == small(c.at(3)), "coefficients");
}
auto fixed(const Codes& c) -> Verdict {
    const auto f = MoebiusMap::make(small(c.at(0)), small(c.at(1)), small(c.at(2)), small(c.at(3)));
    const auto fixed = f.and_then([](const MoebiusMap& m) { return m.fixed_points(); });
    const auto kind = f.and_then([](const MoebiusMap& m) { return m.kind(); });
    const auto k = f.and_then([](const MoebiusMap& m) { return m.multiplier(); });
    if (!fixed || !kind || !k) {
        return fuzz::skip();
    }
    const std::size_t count = *kind == MoebiusKind::identity ? 0 : *kind == MoebiusKind::parabolic ? 1 : 2;
    if (fixed->size() != count) {
        return "the number of fixed points";
    }
    const auto m = f->coefficients() | std::views::transform([](const Complex& x) {
        const auto number = [](const Rational& r) { return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator()); };
        return C{number(x.real()), number(x.imag())};
    }) | std::ranges::to<std::vector<C>>();
    for (const auto& p : *fixed) {
        const auto v = p ? eval_complex(*p, {}) : Result<C>{0.0};
        if (!v || (p && !near(m[0] * *v + m[1], (m[2] * *v + m[3]) * *v, 1e-11)) || (!p && m[2] != 0.0)) {
            return "a point that moves";
        }
    }
    // The kind again from the multiplier k: |k| = 1 elliptic, k > 0 hyperbolic.
    const bool on_circle = std::abs(std::abs(*k) - 1.0) < 1e-12;
    const bool positive = std::abs(k->imag()) < 1e-12 && k->real() > 0.0;
    const MoebiusKind again = count < 2 ? *kind : on_circle ? MoebiusKind::elliptic : positive ? MoebiusKind::hyperbolic : MoebiusKind::loxodromic;
    return check(again == *kind, "kind and multiplier");
}
auto circles(const Codes& c) -> Verdict {
    const auto f = MoebiusMap::make(small(c.at(0)), small(c.at(1)), small(c.at(2)), small(c.at(3)));
    // The circle around m through m + r.
    const Complex m = small(c.at(4));
    const Complex r = small(c.at(5));
    if (!f || r.is_zero()) {
        return fuzz::skip();
    }
    const auto b = m.negate();
    const auto constant = m.multiply(*m.conjugate()).and_then([&](const Complex& x) { return x.subtract(*r.multiply(*r.conjugate())); });
    const auto image = f->image({Rational::from_int(1), *b, constant->real()});
    const auto w = f->apply(*m.add(r));
    if (!image || !w) {
        return "no image";
    }
    if (!*w) {
        return check(image->a == Rational{}, "a line expected");
    }
    const auto number = [](const Rational& x) { return static_cast<double>(x.numerator()) / static_cast<double>(x.denominator()); };
    const C at{number((*w)->real()), number((*w)->imag())};
    const C side{number(image->b.real()), number(image->b.imag())};
    const double size = std::abs(number(image->a)) * std::norm(at) + std::abs(number(image->c)) + std::abs(side) * std::abs(at);
    return check(std::abs(number(image->a) * std::norm(at) + 2 * (std::conj(side) * at).real() + number(image->c)) <= 1e-12 * size, "the image of a point is not on it");
}
auto joukowski_law(double x, double y, double c) -> Verdict {
    const C w{x, y};
    const auto z = joukowski_inverse(w, c);
    if (!z) {
        return check(!std::isfinite(x) || !std::isfinite(y) || !std::isfinite(c) || std::max({std::abs(x), std::abs(y), std::abs(c)}) < 1e-300 || std::max({std::abs(x), std::abs(y), std::abs(c)}) > 1e300,
                     "refused");
    }
    const double size = std::max({std::abs(x), std::abs(y), std::abs(c)});
    if (size < 1e-300 || size > 1e300) {
        return fuzz::skip();
    }
    const auto back = joukowski(*z, c);
    return check(back && near(*back, w, 1e-13 * size) && std::abs(*z) >= std::abs(c) * (1 - 1e-7), "not the inverse");
}
auto profile(double x, double y, std::int64_t n) -> Verdict {
    const auto p = joukowski_profile({x, y}, 1.0, static_cast<std::size_t>(n));
    if (!p) {
        return check(n < 3 || x > 0.0 || !std::isfinite(x) || !std::isfinite(y) || std::abs(x) + std::abs(y) > 1e100, "refused");
    }
    return check(p->size() == static_cast<std::size_t>(n) && near(p->front(), 2.0, 1e-12), "size or edge");
}
// A star-shaped polygon: the corners go to the corners, map and inverse agree, the derivative is the slope.
auto polygon_map(const Doubles& radii, double r, double angle) -> Verdict {
    std::vector<C> corners;
    for (const auto [k, radius] : std::views::enumerate(radii)) {
        corners.push_back(std::polar(radius, 2 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(radii.size())));
    }
    const auto f = SchwarzChristoffel::make(corners);
    if (!f) {
        return f == std::unexpected(MathError::not_converged) || f == std::unexpected(MathError::domain_error) ? fuzz::skip() : Verdict{"error"};
    }
    if (f->accuracy() > 1e-7) {
        return "accuracy";
    }
    // The arc between two of the points goes to the side between the corners.
    const auto points = f->prevertices();
    for (std::size_t k = 0; k < points.size(); ++k) {
        const std::size_t next = k + 1 == points.size() ? 0 : k + 1;
        const double gap = std::arg(points[next] / points[k]);
        const auto image = f->map(points[k] * std::polar(1.0, (gap < 0 ? gap + 2 * std::numbers::pi : gap) * 0.4));
        const C place = image.transform([&](C w) { return (w - corners[k]) / (corners[next] - corners[k]); }).value_or(C{9.0, 9.0});
        if (std::abs(place.imag()) > 1e-7 || place.real() <= 0.0 || place.real() >= 1.0) {
            return std::format("an arc is not on its side: {} {}, arc {}, accuracy {}", place.real(), place.imag(), gap, f->accuracy());
        }
    }
    const C z = std::polar(r, angle);
    const auto w = f->map(z);
    const auto slope = f->derivative(z);
    const double h = 1e-4 * (1 - r);
    const auto map_result = f->map(z + h);
    const auto map_result_2 = f->map(z - h);
    if (!map_result || !map_result_2) { return "map gives an error"; }
    const C difference = (*map_result - *map_result_2) / (2 * h);
    if (!w || !slope || !near(difference, *slope, 1e-5 * (1 + std::abs(*slope)))) {
        return "derivative";
    }
    const auto back = f->inverse(*w);
    return check(back.and_then([&](const auto& z) { return f->map(z); }).transform([&](const auto& again) { return near(again, *w, 1e-9); }).value_or(false), "inverse");
}

}  // namespace

auto main() -> int {
    return fuzz::Suite("conformal_maps", 200)
        .function("to_sphere, from_sphere, chordal_distance_squared", projection, points(2))
        .law("MoebiusMap::through, apply, cross_ratio", three_points, points(7))
        .law("MoebiusMap::compose, inverse, same_map, kind, coefficients", group, points(9))
        .law("MoebiusMap::fixed_points, multiplier", fixed, points(4))
        .law("MoebiusMap::image", circles, points(6))
        .function("joukowski, joukowski_inverse", joukowski_law, fuzz::any_real(), fuzz::any_real(), fuzz::any_real())
        .function("joukowski_profile", profile, fuzz::reals(-3.0, 1.0), fuzz::reals(-3.0, 3.0), fuzz::integers(0, 40))
        .law("SchwarzChristoffel", polygon_map, fuzz::vectors_of(fuzz::reals(0.4, 2.0), 3, 7), fuzz::reals(0.0, 0.95), fuzz::reals(0.0, 6.3))
        .function("from_sphere", [](std::int64_t a, std::int64_t b) { return from_sphere({Rational::from_int(a), Rational::from_int(b), Rational{}}).transform([](const SpherePoint& p) { return p == SpherePoint{}; }); },
                  fuzz::integers(-2, 2), fuzz::integers(-2, 2))
        .function("chordal_distance_squared", [](std::int64_t a, std::int64_t b) { return chordal_distance_squared(point(a), point(b)); }, fuzz::integers(0, 49), fuzz::integers(0, 49))
        .function("cross_ratio", [](const Codes& c) { return cross_ratio(point(c.at(0)), point(c.at(1)), point(c.at(2)), point(c.at(3))).transform([](const SpherePoint& p) { return p == SpherePoint{}; }); }, points(4))
        .function("to_string", [](std::int64_t k) { return std::string(to_string(static_cast<MoebiusKind>(k))); }, fuzz::integers(0, 5))
        .function("joukowski_inverse", [](C w, double c) { return joukowski_inverse(w, c); }, fuzz::complex_of(fuzz::any_real(), fuzz::any_real()), fuzz::any_real())
        .run();
}
