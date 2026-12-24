// Fuzz tests for nimblecas.conformal_algebra (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Centres and radii of intersections and of objects through points are compared with nimblecas.space_geometry, the incidence
// with the equations of spheres and planes, the versors with maps of coordinates, and the versions in double with the exact ones.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_versors;
import nimblecas.conformal_algebra;
import nimblecas.fuzz;
import nimblecas.projective_algebra;
import nimblecas.root_sums;
import nimblecas.space_geometry;

using namespace nimblecas;
namespace geo = nimblecas::geometry;

namespace {

using E = CliffordElement<BigRational>;
using D = CliffordElement<double>;
using T3 = std::array<BigRational, 3>;
using Ints = std::vector<std::int64_t>;
using Object = CgaObject<BigRational>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto triple(const Ints& v, std::size_t at) -> T3 {
    const auto part = std::span{v}.subspan(at);
    return {whole(part[0]), whole(part[1]), whole(part[2])};
}
auto root(const BigRational& v) -> RootSum { return RootSum::from_rational(v); }
auto space(const T3& p) -> geo::SpacePoint { return geo::space_point(p[0], p[1], p[2]); }
auto same(const T3& p, const geo::SpacePoint& q) -> bool { return space(p) == q; }
auto is_zero(const T3& a) -> bool { return std::ranges::all_of(a, &BigRational::is_zero); }
auto parallel(const T3& a, const geo::SpacePoint& b) -> bool { return geo::space_cross(space(a), b) == space({}); }
auto wedge(const Result<E>& a, const Result<E>& b) -> Result<E> { return zip_results(a, b).and_then([](const auto& p) { return std::get<0>(p).outer(std::get<1>(p)); }); }
auto describe(const Result<E>& a) -> Result<Object> { return a.and_then([](const E& e) { return cga_describe(e); }); }
auto distance(const T3& a, const T3& b) -> BigRational {
    BigRational sum;
    for (std::size_t i = 0; i < 3; ++i) {
        const BigRational d = a[i].subtract(b[i]);
        sum = sum.add(d.multiply(d));
    }
    return sum;
}

auto intersections(const Ints& v) -> fuzz::Verdict {
    const T3 c = triple(v, 0);
    const T3 d = triple(v, 3);
    const T3 n = triple(v, 6);
    const BigRational square = whole(std::abs(v[9]) + 1);
    const BigRational other = whole(std::abs(v[10]) + 1);
    const auto s = cga_sphere(c, square);
    const auto t = cga_sphere(d, other);
    const auto agrees = [](const Result<Object>& o, const Result<std::optional<geo::SpaceCircle>>& circle) {
        return zip_results(o, circle).transform([](const auto& p) {
            const auto& [x, y] = p;
            return y ? x.kind == CgaKind::circle && same(x.centre, y->centre) && root(x.squared_radius) == y->squared_radius && parallel(x.direction, y->normal) : x.squared_radius.sign() < 0;
        }) == true;
    };
    const auto both = describe(wedge(s, t));
    if (c != d && !agrees(both, geo::sphere_meets_sphere({space(c), root(square)}, {space(d), root(other)}))) {
        return "two spheres";
    }
    if (is_zero(n)) {
        return fuzz::pass();
    }
    const BigRational h = whole(v[11]);
    const auto plane = cga_plane(std::array{n[0], n[1], n[2], h});
    if (!agrees(describe(wedge(s, plane)), geo::plane_meets_sphere({space(n), root(h)}, {space(c), root(square)}))) {
        return "a sphere and a plane";
    }
    // A line and a sphere: the middle and half of the distance of the points.
    const auto line = pga_line(d, n).and_then(cga_of_pga<BigRational>);
    const auto pair = describe(wedge(line, s));
    const auto points = geo::line_meets_sphere({space(d), space(n)}, {space(c), root(square)});
    const bool good = zip_results(pair, points).transform([&](const auto& p) {
        const auto& [x, y] = p;
        if (y.empty()) {
            return x.squared_radius.sign() < 0;
        }
        const auto middle = geo::space_point_between(y.front(), y.back(), root(whole(1).divide(whole(2)).value_or(BigRational{})));
        return same(x.centre, middle) && root(x.squared_radius.multiply(whole(4))) == geo::squared_space_distance(y.front(), y.back()) && parallel(x.direction, space(n));
    }) == true;
    return holds(good, "a line and a sphere");
}

auto through(const Ints& v) -> fuzz::Verdict {
    const std::array<T3, 4> p{triple(v, 0), triple(v, 3), triple(v, 6), triple(v, 9)};
    std::vector<E> points;
    for (const T3& x : p) {
        points.push_back(cga_point(x).value_or(E{}));
    }
    const auto sphere = cga_through(points);
    const auto expected = geo::sphere_through(space(p[0]), space(p[1]), space(p[2]), space(p[3]));
    const auto o = describe(sphere);
    if (expected.has_value()) {
        if (zip_results(o, expected).transform([](const auto& q) { return std::get<0>(q).kind == CgaKind::sphere && same(std::get<0>(q).centre, std::get<1>(q).centre) && root(std::get<0>(q).squared_radius) == std::get<1>(q).squared_radius; }) != true) {
            return "a sphere through four points";
        }
    } else if (o.transform([](const Object& x) { return x.kind == CgaKind::plane; }).value_or(true) == false) {
        return "four points of a plane";
    }
    if (o && !std::ranges::all_of(p, [&](const T3& x) { return sphere.and_then([&](const E& e) { return cga_contains(e, x); }) == true; })) {
        return "a point is not on its sphere";
    }
    points.pop_back();
    const auto circle = cga_through(points);
    const auto plane = geo::plane_through(space(p[0]), space(p[1]), space(p[2]));
    const auto round = describe(circle);
    if (plane.has_value()) {
        const bool good = round.transform([&](const Object& x) {
            return x.kind == CgaKind::circle && distance(x.centre, p[0]) == x.squared_radius && distance(x.centre, p[1]) == x.squared_radius && distance(x.centre, p[2]) == x.squared_radius &&
                   plane.transform([&](const geo::SpacePlane& e) { return parallel(x.direction, e.normal) && geo::side_of_plane(e, space(x.centre)) == 0; }) == true;
        }) == true;
        return holds(good, "a circle through three points");
    }
    const bool equal = p[0] == p[1] || p[1] == p[2] || p[0] == p[2];
    return holds(equal ? !circle.has_value() : round.transform([](const Object& x) { return x.kind == CgaKind::line; }) == true, "three points of a line");
}

auto incidence(const Ints& v) -> fuzz::Verdict {
    const T3 c = triple(v, 0);
    const T3 x = triple(v, 3);
    const T3 n = triple(v, 6);
    const BigRational square = whole(v[9]);
    const auto on = [&](const Result<E>& e) { return e.and_then([&](const E& a) { return cga_contains(a, x); }); };
    if (on(cga_sphere(c, square)) != (distance(c, x) == square)) {
        return "a point and a sphere";
    }
    if (is_zero(n)) {
        return holds(!on(cga_plane<BigRational>({n[0], n[1], n[2], whole(1)})).has_value(), "the plane at infinity");
    }
    const BigRational d = whole(v[10]);
    const BigRational value = n[0].multiply(x[0]).add(n[1].multiply(x[1])).add(n[2].multiply(x[2])).add(d);
    if (on(cga_plane<BigRational>({n[0], n[1], n[2], d})) != value.is_zero()) {
        return "a point and a plane";
    }
    // The product of two points, and what describe gives back.
    const auto product = zip_results(cga_point(c), cga_point(x)).and_then([](const auto& p) { return std::get<0>(p).scalar_product(std::get<1>(p)); });
    const auto o = describe(cga_sphere(c, square).and_then([](const E& e) { return e.scale(whole(-3)); }));
    return holds(product.transform([](const BigRational& b) { return b.multiply(whole(-2)); }) == distance(c, x) &&
                     o.transform([&](const Object& a) { return a.centre == c && a.squared_radius == square && a.kind == (square.is_zero() ? CgaKind::point : CgaKind::sphere); }) == true,
                 "the product of points, or a sphere described");
}

auto versors(const Ints& v) -> fuzz::Verdict {
    const T3 c = triple(v, 0);
    const T3 x = triple(v, 3);
    const BigRational square = whole(std::abs(v[6]) + 1);
    const BigRational factor = whole(v[7]);
    const auto image = [&](const Result<E>& w, const Result<E>& a) { return describe(zip_results(w, a).and_then([](const auto& p) { return apply_versor(std::get<0>(p), std::get<1>(p)); })); };
    // The inversion x -> c + r^2 (x - c) / |x - c|^2.
    const BigRational away = distance(c, x);
    const auto inverted = image(cga_sphere(c, square), cga_point(x));
    if (away.is_zero()) {
        if (inverted.has_value()) {
            return "the centre goes to infinity";
        }
    } else {
        const auto expected = square.divide(away).transform([&](const BigRational& f) {
            T3 out;
            for (std::size_t i = 0; i < 3; ++i) {
                out[i] = c[i].add(f.multiply(x[i].subtract(c[i])));
            }
            return out;
        });
        if (inverted.transform([](const Object& o) { return o.centre; }) != expected) {
            return "the inversion";
        }
    }
    const auto dilated = image(cga_dilator(c, factor), cga_sphere(x, square));
    if (factor.is_zero()) {
        return holds(!dilated.has_value(), "the factor 0");
    }
    T3 centre;
    for (std::size_t i = 0; i < 3; ++i) {
        centre[i] = c[i].add(factor.multiply(x[i].subtract(c[i])));
    }
    if (dilated.transform([&](const Object& o) { return o.centre == centre && o.squared_radius == square.multiply(factor).multiply(factor); }) != true) {
        return "a dilation";
    }
    // Motions of the projective algebra: the same images, and products to products.
    const T3 step = triple(v, 8);
    const auto shift = pga_translator(step);
    const auto turn = is_zero(step) ? shift : pga_line(c, step).and_then([&](const E& l) { return pga_rotation_by_tangent(l, factor); });
    const auto product = zip_results(shift, turn).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); });
    const auto lifted = [](const Result<E>& a) { return a.and_then([](const E& e) { return cga_of_pga(e); }); };
    if (lifted(product) != zip_results(lifted(shift), lifted(turn)).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); })) {
        return "a product of motions";
    }
    const auto there = image(lifted(product), cga_point(x)).transform([](const Object& o) { return o.centre; });
    return holds(there == zip_results(product, pga_point(x)).and_then([](const auto& p) { return apply_versor(std::get<0>(p), std::get<1>(p)); }).and_then(pga_coordinates<BigRational>), "the image of a motion");
}

auto in_double(const Ints& v) -> fuzz::Verdict {
    const auto numeric = [&](std::size_t at) { return std::array<double, 3>{triple(v, at)[0].to_double(), triple(v, at)[1].to_double(), triple(v, at)[2].to_double()}; };
    const auto near = [](double a, const BigRational& b) { return std::abs(a - b.to_double()) <= 1e-9 * (1.0 + std::abs(b.to_double())); };
    const auto same_object = [&](const Result<CgaObject<double>>& a, const Result<Object>& b) {
        return a.has_value() == b.has_value() && zip_results(a, b).transform([&](const auto& p) {
            const auto& [x, y] = p;
            return x.kind == y.kind && std::ranges::equal(x.centre, y.centre, near) && std::ranges::equal(x.direction, y.direction, near) && near(x.squared_radius, y.squared_radius);
        }).value_or(true);
    };
    const auto s = cga_sphere<double>(numeric(0), static_cast<double>(v[9]));
    const auto t = cga_sphere<double>(numeric(3), static_cast<double>(v[10]));
    const auto circle = zip_results(s, t).and_then([](const auto& p) { return std::get<0>(p).outer(std::get<1>(p)); });
    if (triple(v, 0) != triple(v, 3) && !same_object(circle.and_then(cga_describe<double>), describe(wedge(cga_sphere(triple(v, 0), whole(v[9])), cga_sphere(triple(v, 3), whole(v[10])))))) {
        return "two spheres in double";
    }
    const auto a = numeric(0);
    const auto b = numeric(6);
    if (a == b) {
        return fuzz::skip();
    }
    const auto pair = zip_results(cga_point<double>(a), cga_point<double>(b)).and_then([](const auto& p) { return cga_through(std::vector{std::get<0>(p), std::get<1>(p)}); }).and_then([](const D& e) { return cga_points_of_pair(e); });
    const auto close = [](const std::array<double, 3>& p, const std::array<double, 3>& q) { return std::hypot(p[0] - q[0], p[1] - q[1], p[2] - q[2]) < 1e-10; };
    const auto infinity = cga_infinity<double>().and_then([](const D& i) { return i.multiply(i); }).transform(&D::is_zero);
    return holds(pair.transform([&](const auto& p) { return (close(p[0], a) && close(p[1], b)) || (close(p[0], b) && close(p[1], a)); }) == true && infinity == true && cga_algebra().generators() == 5, "the points of a pair");
}

}  // namespace

auto main() -> int {
    const auto twelve = fuzz::vectors_of(fuzz::integers(-4, 4), 12, 12);
    return fuzz::Suite("nimblecas.conformal_algebra", 120)
        .law("cga_sphere", intersections, twelve)
        .law("cga_describe", intersections, twelve)
        .law("cga_through", through, twelve)
        .law("cga_point", incidence, twelve)
        .law("cga_plane", incidence, twelve)
        .law("cga_contains", incidence, twelve)
        .law("cga_dilator", versors, twelve)
        .law("cga_of_pga", versors, twelve)
        .law("cga_points_of_pair", in_double, twelve)
        .law("cga_infinity", in_double, twelve)
        .law("cga_algebra", in_double, twelve)
        .excluded("cga_infinity", "law cga_infinity: a call needs the scalar type written out")
        .run();
}
