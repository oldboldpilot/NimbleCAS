// Fuzz tests for nimblecas.projective_algebra (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Everything exact is compared with nimblecas.space_geometry and nimblecas.space_maps, which know nothing of Clifford algebras.
// The versions for doubles are compared with the exact ones.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_versors;
import nimblecas.fuzz;
import nimblecas.plane_geometry;
import nimblecas.projective_algebra;
import nimblecas.quaternion;
import nimblecas.root_sums;
import nimblecas.space_geometry;
import nimblecas.space_maps;

using namespace nimblecas;
namespace geo = nimblecas::geometry;

namespace {

using E = CliffordElement<BigRational>;
using D = CliffordElement<double>;
using T3 = std::array<BigRational, 3>;
using Ints = std::vector<std::int64_t>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto whole(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

// Points, directions and planes from a list of small numbers.
auto triple(const Ints& v, std::size_t at) -> T3 {
    const auto part = std::span{v}.subspan(at);
    return {whole(part[0]), whole(part[1]), whole(part[2])};
}
auto root(const BigRational& v) -> RootSum { return RootSum::from_rational(v); }
auto space(const T3& p) -> geo::SpacePoint { return geo::space_point(p[0], p[1], p[2]); }
auto rational(const geo::SpacePoint& p) -> std::optional<T3> {
    const auto x = p.x.rational();
    const auto y = p.y.rational();
    const auto z = p.z.rational();
    return x && y && z ? std::optional<T3>{{*x, *y, *z}} : std::nullopt;
}
auto same_point(const Result<E>& e, const Result<geo::SpacePoint>& p) -> bool {
    return e.and_then([](const E& x) { return pga_coordinates(x); }).transform([](const T3& x) { return std::optional{x}; }) == p.transform(rational);
}
auto difference(const T3& a, const T3& b) -> T3 { return {a[0].subtract(b[0]), a[1].subtract(b[1]), a[2].subtract(b[2])}; }
auto is_zero(const T3& a) -> bool { return std::ranges::all_of(a, &BigRational::is_zero); }

auto incidence(const Ints& v) -> fuzz::Verdict {
    const T3 a = triple(v, 0);
    const T3 b = triple(v, 3);
    const T3 c = triple(v, 6);
    const auto pa = pga_point(a);
    const auto line = zip_results(pa, pga_point(b)).and_then([](const auto& p) { return pga_line_through(std::get<0>(p), std::get<1>(p)); });
    if (line != pga_line(a, difference(b, a))) {
        return "the line through two points";
    }
    const auto through = geo::plane_through(space(c), space(a), space(b));
    if (is_zero(difference(b, a))) {
        return holds(line.transform(&E::is_zero) == true, "equal points");
    }
    const auto plane = zip_results(pga_point(c), line).and_then([](const auto& p) { return pga_plane_through(std::get<0>(p), std::get<1>(p)); });
    if (!through) {
        return holds(plane.transform(&E::is_zero) == true, "points on a line");
    }
    // The same plane and the same side: the equations differ by a positive factor.
    const auto matches = zip_results(plane, through.transform([](const geo::SpacePlane& e) { return std::pair{rational(e.normal), e.d.rational()}; })).transform([](const auto& p) {
        const auto& [e, other] = p;
        if (!other.first || !other.second) {
            return false;
        }
        const std::array<BigRational, 4> x{e.coefficients()[1], e.coefficients()[2], e.coefficients()[4], e.coefficients()[8]};
        const std::array<BigRational, 4> y{(*other.first)[0], (*other.first)[1], (*other.first)[2], *other.second};
        BigRational inner;
        for (std::size_t i = 0; i < 4; ++i) {
            inner = inner.add(x[i].multiply(y[i]));
            for (std::size_t j = 0; j < 4; ++j) {
                if (x[i].multiply(y[j]) != x[j].multiply(y[i])) {
                    return false;
                }
            }
        }
        return inner.sign() > 0;
    });
    if (matches != true) {
        return "the plane through three points";
    }
    // The three points lie on it: the outer product, which is the intersection, is 0.
    for (const T3& p : {a, b, c}) {
        if (zip_results(plane, pga_point(p)).and_then([](const auto& q) { return std::get<0>(q).outer(std::get<1>(q)); }).transform(&E::is_zero) != true) {
            return "a point is not on its plane";
        }
    }
    return fuzz::pass();
}

auto meets(const Ints& v) -> fuzz::Verdict {
    const T3 n = triple(v, 0);
    const T3 p = triple(v, 3);
    const T3 u = triple(v, 6);
    const BigRational d = whole(v[9]);
    if (is_zero(n) || is_zero(u)) {
        return fuzz::skip();
    }
    const geo::SpacePlane e{space(n), root(d)};
    const auto plane = pga_plane(std::array{n[0], n[1], n[2], d});
    const auto line = pga_line(p, u);
    const auto common = geo::line_meets_plane({space(p), space(u)}, e);
    const auto meet = zip_results(plane, line).and_then([](const auto& q) { return std::get<0>(q).outer(std::get<1>(q)); });
    if (!common) {
        return holds(meet.transform(&E::is_zero) == true, "a line in the plane");
    }
    const auto point = common.and_then([](const std::optional<geo::SpacePoint>& q) { return q ? Result<geo::SpacePoint>{*q} : make_error<geo::SpacePoint>(MathError::domain_error); });
    if (point.has_value() ? !same_point(meet, point) : meet.and_then(pga_coordinates<BigRational>).has_value()) {
        return "line and plane";
    }
    // Two planes: the direction and a point of the line.
    const T3 m = triple(v, 9);
    const auto second = pga_plane<BigRational>({m[0], m[1], m[2], whole(v[2])});
    const auto edge = geo::plane_meets_plane(e, {space(m), root(whole(v[2]))});
    const auto both = zip_results(plane, second).and_then([](const auto& q) { return std::get<0>(q).outer(std::get<1>(q)); });
    const bool real = edge.transform([](const auto& l) { return l.has_value(); }).value_or(false);
    if (both.and_then(pga_line_parts<BigRational>).has_value() != real) {
        return "whether two planes meet";
    }
    return holds(!real || edge.transform([&](const std::optional<geo::SpaceLine>& l) {
        const auto origin = l ? rational(l->origin) : std::nullopt;
        const auto direction = l ? rational(l->direction) : std::nullopt;
        return origin && direction && both.and_then(pga_line_parts<BigRational>).transform([&](const auto& q) {
            // The same line: from one point to the other along it, and parallel.
            const auto a = zip_results(pga_point(*origin), pga_point(q.point)).and_then([](const auto& w) { return pga_line_through(std::get<0>(w), std::get<1>(w)); });
            const auto b = pga_line(q.point, *direction);
            return zip_results(a, b, both).transform([](const auto& w) {
                const auto parallel = [](const E& x, const E& y) {
                    for (std::size_t i = 0; i < 16; ++i) {
                        for (std::size_t j = 0; j < i; ++j) {
                            if (x.coefficients()[i].multiply(y.coefficients()[j]) != x.coefficients()[j].multiply(y.coefficients()[i])) {
                                return false;
                            }
                        }
                    }
                    return true;
                };
                return parallel(std::get<0>(w), std::get<2>(w)) && parallel(std::get<1>(w), std::get<2>(w));
            }) == true;
        }) == true;
    }) == true, "the edge of two planes");
}

auto feet_and_distances(const Ints& v) -> fuzz::Verdict {
    const T3 p = triple(v, 0);
    const T3 q = triple(v, 3);
    const T3 u = triple(v, 6);
    const T3 w = triple(v, 9);
    const auto point = pga_point(p);
    const auto pair = [](const Result<E>& a, const Result<E>& b, const auto& f) { return zip_results(a, b).and_then([&](const auto& x) { return f(std::get<0>(x), std::get<1>(x)); }); };
    const auto project = [&](const Result<E>& a, const Result<E>& b) { return pair(a, b, pga_project<BigRational>); };
    const auto distance = [&](const Result<E>& a, const Result<E>& b) { return pair(a, b, pga_squared_distance<BigRational>); };
    const auto from = [](const geo::SpacePoint& a, const geo::SpacePoint& b) { return geo::squared_space_distance(a, b).rational(); };
    if (distance(point, pga_point(q)).transform([](const BigRational& d) { return std::optional{d}; }) != from(space(p), space(q))) {
        return "two points";
    }
    // Multiples stand for the same point, line and plane.
    const auto times = [](const Result<E>& a, std::int64_t k) { return a.and_then([&](const E& e) { return e.scale(whole(k)); }); };
    const auto k = pair(point, pga_point(q), pga_line_through<BigRational>);
    if (distance(times(point, 2), times(pga_point(q), -3)) != distance(point, pga_point(q)) || pair(times(point, 2), times(pga_point(q), -3), pga_line_through<BigRational>) != times(k, -6) ||
        (!is_zero(u) && distance(times(point, 2), times(pga_line(q, u), -3)) != distance(point, pga_line(q, u))) ||
        (!is_zero(u) && !is_zero(w) && distance(times(pga_line(p, w), 2), times(pga_line(q, u), -3)) != distance(pga_line(p, w), pga_line(q, u)))) {
        return "multiples";
    }
    if (is_zero(u)) {
        return holds(!distance(point, pga_line(q, u)).has_value(), "a line without a direction");
    }
    const geo::SpaceLine line{space(q), space(u)};
    const auto l = pga_line(q, u);
    const auto foot = geo::foot_on_space_line(line, space(p));
    if (!same_point(project(point, l), foot) || distance(point, l).transform([](const BigRational& d) { return std::optional{d}; }) != foot.transform([&](const auto& f) { return from(f, space(p)); })) {
        return "a point and a line";
    }
    const geo::SpacePlane e{space(u), root(whole(v[9]))};
    const auto plane = pga_plane<BigRational>({u[0], u[1], u[2], whole(v[9])});
    const auto shadow = geo::foot_on_plane(e, space(p));
    if (!same_point(project(point, plane), shadow) || distance(point, plane).transform([](const BigRational& d) { return std::optional{d}; }) != shadow.transform([&](const auto& f) { return from(f, space(p)); })) {
        return "a point and a plane";
    }
    if (!same_point(pair(plane, point, apply_versor<BigRational>), geo::mirror_in_plane(e, space(p)))) {
        return "the mirror image";
    }
    if (is_zero(w)) {
        return fuzz::pass();
    }
    // The shadow of a line holds the feet of its points.
    const auto on_plane = project(pga_line(p, w), plane);
    const T3 further{p[0].add(w[0]), p[1].add(w[1]), p[2].add(w[2])};
    const auto feet = pair(project(point, plane), project(pga_point(further), plane), pga_line_through<BigRational>);
    const auto parts = [](const Result<E>& x) { return x.and_then([](const E& e) { return pga_line_parts(e); }); };
    if (feet.transform(&E::is_zero) == true ? on_plane.transform(&E::is_zero) != true : parts(on_plane).transform([](const auto& x) { return x.point; }) != parts(feet).transform([](const auto& x) { return x.point; })) {
        return "the shadow of a line";
    }
    const auto nearest = geo::nearest_points_of_lines(line, {space(p), space(w)});
    return holds(distance(l, pga_line(p, w)).transform([](const BigRational& d) { return std::optional{d}; }) == nearest.transform([&](const auto& n) { return from(n[0], n[1]); }), "two lines");
}

auto same_map(const Result<std::vector<std::vector<BigRational>>>& m, const Result<geo::SpaceMap>& f) -> bool {
    return zip_results(m, f).transform([](const auto& both) {
        const auto& [rows, map] = both;
        for (std::size_t i = 0; i < 3; ++i) {
            const auto row = rational(map.rows[i]);
            if (!row || !std::ranges::equal(*row, rows[i] | std::views::take(3))) {
                return false;
            }
        }
        const auto shift = rational(map.shift);
        return shift && (*shift)[0] == rows[0][3] && (*shift)[1] == rows[1][3] && (*shift)[2] == rows[2][3];
    }) == true;
}

auto motions(const Ints& v) -> fuzz::Verdict {
    const T3 p = triple(v, 0);
    const T3 u = triple(v, 3);
    const T3 step = triple(v, 6);
    const auto turn = [&]() -> Result<E> {
        // A line with a direction of a rational length: (2 a b, a^2 - b^2, 0) turned about.
        const BigRational a = u[0];
        const BigRational b = u[1];
        const T3 direction{a.multiply(b).multiply(whole(2)), BigRational{}, a.multiply(a).subtract(b.multiply(b))};
        const auto length = a.multiply(a).add(b.multiply(b));
        return length.reciprocal().and_then([&](const BigRational& f) { return pga_line(p, {direction[0].multiply(f), direction[1], direction[2].multiply(f)}); }).and_then([&](const E& l) {
            return pga_rotation_by_tangent(l, whole(v[9]));
        });
    }();
    const auto shift = pga_translator(step);
    if (!same_map(shift.and_then(pga_motion_matrix<BigRational>), geo::space_translation(space(step)))) {
        return "a translation";
    }
    if (!turn) {
        return holds(u[0].is_zero() && u[1].is_zero(), "no rotation");
    }
    // tan(t / 2) = k: cos t = (1 - k^2) / (1 + k^2), sin t = 2 k / (1 + k^2).
    const BigRational k = whole(v[9]);
    const BigRational square = k.multiply(k);
    const auto angle = square.add(whole(1)).reciprocal().transform([&](const BigRational& f) { return geo::PlaneAngle{root(whole(1).subtract(square).multiply(f)), root(k.multiply(whole(2)).multiply(f))}; });
    const BigRational a = u[0];
    const BigRational b = u[1];
    const geo::SpaceLine axis{space(p), geo::space_point(a.multiply(b).multiply(whole(2)), BigRational{}, a.multiply(a).subtract(b.multiply(b)))};
    const auto rotation = angle.and_then([&](const geo::PlaneAngle& t) { return geo::space_rotation(axis, t); });
    if (!same_map(turn.and_then(pga_motion_matrix<BigRational>), rotation)) {
        return "a rotation";
    }
    // Products of versors are maps one after the other, with a reflection too.
    const auto mirror = is_zero(u) ? Result<E>{E{}} : pga_plane<BigRational>({u[0], u[1], u[2], k});
    const auto product = zip_results(shift, turn, mirror).and_then([](const auto& f) { return std::get<0>(f).multiply(std::get<1>(f)).and_then([&](const E& x) { return x.multiply(std::get<2>(f)); }); });
    const auto maps = zip_results(rotation, geo::space_stretch({space(u), root(k)}, RootSum::from_int(-1))).and_then([](const auto& f) { return geo::space_map_after(std::get<0>(f), std::get<1>(f)); }).and_then([&](const geo::SpaceMap& f) {
        return geo::space_map_after(geo::space_translation(space(step)), f);
    });
    const auto matrix = product.and_then([](const E& e) { return pga_motion_matrix(e); });
    if (!same_map(matrix, maps)) {
        return "a product of motions";
    }
    return holds(matrix.and_then([](const auto& m) { return pga_versor_of_matrix(m); }).and_then(pga_motion_matrix<BigRational>) == matrix, "the versor of a matrix");
}

auto screws(const std::vector<double>& v, double angle, double step) -> fuzz::Verdict {
    const std::array<double, 3> p{v[0], v[1], v[2]};
    const std::array<double, 3> u{v[3], v[4], v[5]};
    const double length = std::hypot(u[0], u[1], u[2]);
    if (length < 1e-2) {
        return fuzz::skip();
    }
    const auto line = pga_line<double>(p, u);
    const auto motor = line.and_then([&](const D& l) { return pga_screw(l, angle, step); });
    // The exponential of half of the bivector.
    const auto exponential = zip_results(line.and_then([&](const D& l) { return l.scale(-0.5 * angle / length); }),
                                         pga_translator<double>({step * u[0] / length, step * u[1] / length, step * u[2] / length}).and_then([](const D& t) { return t.grade(2); }))
                                 .and_then([](const auto& b) { return std::get<0>(b).add(std::get<1>(b)); })
                                 .and_then([](const D& b) { return b.exp(); });
    const auto gap = [](const Result<D>& a, const Result<D>& b) {
        return zip_results(a, b).and_then([](const auto& f) { return std::get<0>(f).subtract(std::get<1>(f)); }).transform([](const D& d) {
            return std::ranges::fold_left(d.coefficients(), 0.0, [](double m, double x) { return std::max(m, std::abs(x)); });
        }).value_or(1e9);
    };
    if (gap(motor, exponential) > 1e-11) {
        return "not the exponential";
    }
    const auto screw = motor.and_then([](const D& e) { return pga_screw_of(e); });
    const auto again = screw.and_then([](const PgaScrew& s) { return pga_line<double>(s.point, s.direction).and_then([&](const D& l) { return pga_screw(l, s.angle, s.step); }); });
    if (std::min(gap(again, motor), gap(again.and_then([](const D& x) { return x.negate(); }), motor)) > 1e-10) {
        return "another screw";
    }
    return holds(screw.transform([&](const PgaScrew& s) { return s.angle >= 0.0 && s.angle <= std::numbers::pi + 1e-12; }) == true, "the angle");
}

auto dual_quaternions(const Ints& v) -> fuzz::Verdict {
    using Q = Quaternion<BigRational>;
    using Dual = std::pair<Q, Q>;
    const auto quaternion = [&](std::size_t at) { return Q::make(triple(v, at)[0], triple(v, at)[1], triple(v, at)[2], whole(std::span{v}.subspan(at + 3).front())).value_or(Q{}); };
    const Dual a{quaternion(0), quaternion(4)};
    const Dual b{quaternion(8), quaternion(3)};
    const auto motor = [](const Dual& d) { return pga_motor_of_dual_quaternion(d.first, d.second); };
    // (p + eps q)(r + eps s) = p r + eps (p s + q r)
    const auto product = zip_results(a.first.multiply(b.first), a.first.multiply(b.second), a.second.multiply(b.first)).and_then([](const auto& f) {
        return std::get<1>(f).add(std::get<2>(f)).transform([&](const Q& s) { return Dual{std::get<0>(f), s}; });
    });
    if (product.and_then(motor) != zip_results(motor(a), motor(b)).and_then([](const auto& f) { return std::get<0>(f).multiply(std::get<1>(f)); })) {
        return "a product of dual quaternions";
    }
    return holds(motor(a).and_then([](const E& e) { return dual_quaternion_of_pga_motor(e); }) == a, "there and back");
}

// The versions in double agree with the exact ones.
auto in_double(const Ints& v) -> fuzz::Verdict {
    const auto numeric = [&](std::size_t at) { return std::array<double, 3>{triple(v, at)[0].to_double(), triple(v, at)[1].to_double(), triple(v, at)[2].to_double()}; };
    const auto same = [](const auto& a, const auto& b) {
        return a.has_value() == b.has_value() && zip_results(a, b).transform([](const auto& p) {
            return std::ranges::equal(std::get<0>(p), std::get<1>(p), [](double x, const BigRational& y) { return std::abs(x - y.to_double()) < 1e-9 * (1.0 + std::abs(x)); });
        }).value_or(true);
    };
    const auto line = pga_line<double>(numeric(0), numeric(3));
    const auto exact = pga_line(triple(v, 0), triple(v, 3));
    if (std::ranges::all_of(numeric(3), [](double x) { return x == 0.0; })) {
        return fuzz::skip();
    }
    const auto foot = zip_results(pga_point<double>(numeric(6)), line).and_then([](const auto& p) { return pga_project(std::get<0>(p), std::get<1>(p)); }).and_then(pga_coordinates<double>);
    const auto exact_foot = zip_results(pga_point(triple(v, 6)), exact).and_then([](const auto& p) { return pga_project(std::get<0>(p), std::get<1>(p)); }).and_then(pga_coordinates<BigRational>);
    const auto single = [](const auto& r) { return r.transform([](const auto& x) { return std::array{x}; }); };
    const auto distance = single(zip_results(line, pga_point<double>(numeric(6))).and_then([](const auto& p) { return pga_squared_distance(std::get<0>(p), std::get<1>(p)); }));
    const auto exact_distance = single(zip_results(exact, pga_point(triple(v, 6))).and_then([](const auto& p) { return pga_squared_distance(std::get<0>(p), std::get<1>(p)); }));
    const auto rows = [](const auto& m) { return m.transform([](const auto& x) { return std::array{x[0][0], x[0][3], x[1][2], x[2][3]}; }); };
    const auto matrix = rows(line.and_then([](const D& l) { return pga_rotation_by_tangent(l, 0.5); }).and_then(pga_motion_matrix<double>));
    const auto exact_matrix = rows(exact.and_then([](const E& l) { return pga_rotation_by_tangent(l, whole(1).divide(whole(2)).value_or(BigRational{})); }).and_then(pga_motion_matrix<BigRational>));
    const auto direction = pga_direction(numeric(3)).transform([](const D& x) { return std::array{x.coefficients()[14], x.coefficients()[7]}; });
    if (!same(foot, exact_foot) || !same(distance, exact_distance) || !same(matrix, exact_matrix)) {
        return std::format("in double: foot {}, distance {}, matrix {}", same(foot, exact_foot), same(distance, exact_distance), same(matrix, exact_matrix));
    }
    return holds(direction == std::array{-static_cast<double>(v[3]), 0.0} && pga_algebra().generators() == 4, "in double");
}

}  // namespace

auto main() -> int {
    const auto twelve = fuzz::vectors_of(fuzz::integers(-4, 4), 12, 12);
    const auto reals = fuzz::vectors_of(fuzz::reals(-5.0, 5.0), 6, 6);
    return fuzz::Suite("nimblecas.projective_algebra", 150)
        .law("pga_line", incidence, twelve)
        .law("pga_line_through", incidence, twelve)
        .law("pga_plane_through", incidence, twelve)
        .law("pga_plane", meets, twelve)
        .law("pga_line_parts", meets, twelve)
        .law("pga_point", feet_and_distances, twelve)
        .law("pga_coordinates", feet_and_distances, twelve)
        .law("pga_project", feet_and_distances, twelve)
        .law("pga_squared_distance", feet_and_distances, twelve)
        .law("pga_translator", motions, twelve)
        .law("pga_rotation_by_tangent", motions, twelve)
        .law("pga_motion_matrix", motions, twelve)
        .law("pga_versor_of_matrix", motions, twelve)
        .law("pga_screw", screws, reals, fuzz::reals(-6.0, 6.0), fuzz::reals(-5.0, 5.0))
        .law("pga_screw_of", screws, reals, fuzz::reals(-6.0, 6.0), fuzz::reals(-5.0, 5.0))
        .law("pga_motor_of_dual_quaternion", dual_quaternions, twelve)
        .law("dual_quaternion_of_pga_motor", dual_quaternions, twelve)
        .law("pga_direction", in_double, twelve)
        .law("pga_algebra", in_double, twelve)
        .run();
}
