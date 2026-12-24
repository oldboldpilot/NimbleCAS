// Projective geometric algebra of space: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.projective_algebra;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_versors;
import nimblecas.quaternion;

namespace nimblecas {
namespace {

// The masks of the blades; e4 is the null generator.
constexpr std::uint32_t kE12 = 3;
constexpr std::uint32_t kE13 = 5;
constexpr std::uint32_t kE23 = 6;
constexpr std::uint32_t kE123 = 7;
constexpr std::uint32_t kE14 = 9;
constexpr std::uint32_t kE24 = 10;
constexpr std::uint32_t kE124 = 11;
constexpr std::uint32_t kE34 = 12;
constexpr std::uint32_t kE134 = 13;
constexpr std::uint32_t kE234 = 14;
constexpr std::uint32_t kE1234 = 15;

// --- Numbers and triples ----------------------------------------------------------------------------

auto plus(double a, double b) -> double { return a + b; }
auto plus(const BigRational& a, const BigRational& b) -> BigRational { return a.add(b); }
auto minus(double a, double b) -> double { return a - b; }
auto minus(const BigRational& a, const BigRational& b) -> BigRational { return a.subtract(b); }
auto times(double a, double b) -> double { return a * b; }
auto times(const BigRational& a, const BigRational& b) -> BigRational { return a.multiply(b); }
template <class S>
auto negated(const S& a) -> S {
    return minus(S{}, a);
}
template <class S>
auto one() -> S {
    if constexpr (std::same_as<S, double>) {
        return 1.0;
    } else {
        return BigRational::from_int(1);
    }
}
auto over(double a, double b) -> Result<double> {
    const double q = a / b;
    return b == 0.0 ? make_error<double>(MathError::division_by_zero) : (std::isfinite(q) ? Result<double>{q} : make_error<double>(MathError::overflow));
}
auto over(const BigRational& a, const BigRational& b) -> Result<BigRational> { return a.divide(b); }

template <class S>
using Triple = std::array<S, 3>;
template <class S>
auto combined(const S& p, const Triple<S>& a, const S& q, const Triple<S>& b) -> Triple<S> {
    Triple<S> out;
    std::ranges::transform(a, b, out.begin(), [&](const S& x, const S& y) { return plus(times(p, x), times(q, y)); });
    return out;
}
template <class S>
auto dot(const Triple<S>& a, const Triple<S>& b) -> S {
    return plus(plus(times(a[0], b[0]), times(a[1], b[1])), times(a[2], b[2]));
}
template <class S>
auto cross(const Triple<S>& a, const Triple<S>& b) -> Triple<S> {
    return {minus(times(a[1], b[2]), times(a[2], b[1])), minus(times(a[2], b[0]), times(a[0], b[2])), minus(times(a[0], b[1]), times(a[1], b[0]))};
}
template <class S>
auto is_nothing(const S& a) -> bool {
    return a == S{};
}
template <class S>
auto divided(const Triple<S>& a, const S& b) -> Result<Triple<S>> {
    return zip_results(over(a[0], b), over(a[1], b), over(a[2], b)).transform([](const auto& t) { return Triple<S>{std::get<0>(t), std::get<1>(t), std::get<2>(t)}; });
}

// --- Elements by their coordinates ------------------------------------------------------------------

// A plane n . x + d = 0; a line with the direction u and the moment m; a point x / w.
template <class S>
struct PlaneParts {
    Triple<S> n;
    S d{};
};
template <class S>
struct LineParts {
    Triple<S> u;
    Triple<S> m;
};
template <class S>
struct PointParts {
    Triple<S> x;
    S w{};
};

template <class S>
auto has_grade(const CliffordElement<S>& a, std::size_t k) -> bool {
    return a.algebra() == pga_algebra() && a.grades() == std::vector<std::size_t>{k};
}
template <class S>
auto plane_parts(const CliffordElement<S>& a) -> Result<PlaneParts<S>> {
    const auto& c = a.coefficients();
    return has_grade(a, 1) ? Result<PlaneParts<S>>{PlaneParts<S>{{c[1], c[2], c[4]}, c[8]}} : make_error<PlaneParts<S>>(MathError::domain_error);
}
template <class S>
auto line_parts(const CliffordElement<S>& a) -> Result<LineParts<S>> {
    if (!has_grade(a, 2)) {
        return make_error<LineParts<S>>(MathError::domain_error);
    }
    const auto& c = a.coefficients();
    LineParts<S> out{{c[kE23], negated(c[kE13]), c[kE12]}, {negated(c[kE14]), negated(c[kE24]), negated(c[kE34])}};
    const bool line = std::same_as<S, double> || is_nothing(dot(out.u, out.m));
    return line ? Result<LineParts<S>>{std::move(out)} : make_error<LineParts<S>>(MathError::domain_error);
}
template <class S>
auto point_parts(const CliffordElement<S>& a) -> Result<PointParts<S>> {
    const auto& c = a.coefficients();
    return has_grade(a, 3) ? Result<PointParts<S>>{PointParts<S>{{negated(c[kE234]), c[kE134], negated(c[kE124])}, c[kE123]}} : make_error<PointParts<S>>(MathError::domain_error);
}

template <class S>
auto line_of(const LineParts<S>& l) -> Result<CliffordElement<S>> {
    return CliffordElement<S>::from_terms(pga_algebra(), {{kE23, l.u[0]}, {kE13, negated(l.u[1])}, {kE12, l.u[2]}, {kE14, negated(l.m[0])}, {kE24, negated(l.m[1])}, {kE34, negated(l.m[2])}});
}
template <class S>
auto point_of(const Triple<S>& x, const S& w) -> Result<CliffordElement<S>> {
    return CliffordElement<S>::from_terms(pga_algebra(), {{kE123, w}, {kE234, negated(x[0])}, {kE134, x[1]}, {kE124, negated(x[2])}});
}

// Squares of distances.
template <class S>
auto of_points(const PointParts<S>& p, const PointParts<S>& q) -> Result<S> {
    return divided(combined(q.w, p.x, negated(p.w), q.x), times(p.w, q.w)).transform([](const Triple<S>& d) { return dot(d, d); });
}
template <class S>
auto of_point_and_line(const PointParts<S>& p, const LineParts<S>& l) -> Result<S> {
    // |w m - x cross u| / (w |u|).
    const Triple<S> n = combined(p.w, l.m, negated(one<S>()), cross(p.x, l.u));
    return over(dot(n, n), times(times(p.w, p.w), dot(l.u, l.u)));
}
template <class S>
auto of_point_and_plane(const PointParts<S>& p, const PlaneParts<S>& e) -> Result<S> {
    const S value = plus(dot(e.n, p.x), times(e.d, p.w));
    return over(times(value, value), times(times(p.w, p.w), dot(e.n, e.n)));
}
template <class S>
auto of_lines(const LineParts<S>& a, const LineParts<S>& b) -> Result<S> {
    const Triple<S> c = cross(a.u, b.u);
    const S sine = dot(c, c);
    const S lengths = times(dot(a.u, a.u), dot(b.u, b.u));
    bool parallel = is_nothing(sine);
    if constexpr (std::same_as<S, double>) {
        parallel = sine <= 1e-18 * lengths;
    }
    if (parallel) {
        // From the point u x m / u^2 of the second line.
        return of_point_and_line(PointParts<S>{cross(b.u, b.m), dot(b.u, b.u)}, a);
    }
    const S volume = plus(dot(a.u, b.m), dot(b.u, a.m));
    return over(times(volume, volume), sine);
}

// The part of a motor that turns, as a quaternion, and the rest.
template <class S>
struct MotorParts {
    S c{};
    Triple<S> v;  // c + v1 i + v2 j + v3 k
    Triple<S> g;  // of e14, e24, e34
    S i{};        // of e1234
};
template <class S>
auto motor_parts(const CliffordElement<S>& a) -> Result<MotorParts<S>> {
    if (a.algebra() != pga_algebra() || std::ranges::any_of(a.grades(), [](std::size_t k) { return k % 2 == 1; })) {
        return make_error<MotorParts<S>>(MathError::domain_error);
    }
    const auto& c = a.coefficients();
    return MotorParts<S>{c[0], {negated(c[kE23]), c[kE13], negated(c[kE12])}, {c[kE14], c[kE24], c[kE34]}, c[kE1234]};
}

}  // namespace

auto pga_algebra() -> CliffordAlgebra {
    static const CliffordAlgebra kAlgebra = CliffordAlgebra::make({3, 0, 1}).value_or(CliffordAlgebra{});
    return kAlgebra;
}

template <QuaternionScalar S>
auto pga_plane(const std::array<S, 4>& e) -> Result<CliffordElement<S>> {
    return CliffordElement<S>::vector(pga_algebra(), {e.begin(), e.end()});
}
template <QuaternionScalar S>
auto pga_line(const Triple<S>& point, const Triple<S>& direction) -> Result<CliffordElement<S>> {
    return line_of(LineParts<S>{direction, cross(point, direction)});
}
template <QuaternionScalar S>
auto pga_point(const Triple<S>& x) -> Result<CliffordElement<S>> {
    return point_of(x, one<S>());
}
template <QuaternionScalar S>
auto pga_direction(const Triple<S>& u) -> Result<CliffordElement<S>> {
    return point_of(u, S{});
}

template <QuaternionScalar S>
auto pga_coordinates(const CliffordElement<S>& point) -> Result<Triple<S>> {
    return point_parts(point).and_then([](const PointParts<S>& p) {
        return divided(p.x, p.w).transform_error([](MathError e) { return e == MathError::division_by_zero ? MathError::domain_error : e; });
    });
}

template <QuaternionScalar S>
auto pga_line_parts(const CliffordElement<S>& line) -> Result<PgaLineParts<S>> {
    return line_parts(line).and_then([](const LineParts<S>& l) {
        return divided(cross(l.u, l.m), dot(l.u, l.u))
            .transform([&](const Triple<S>& p) { return PgaLineParts<S>{p, l.u}; })
            .transform_error([](MathError e) { return e == MathError::division_by_zero ? MathError::domain_error : e; });
    });
}

template <QuaternionScalar S>
auto pga_line_through(const CliffordElement<S>& p, const CliffordElement<S>& q) -> Result<CliffordElement<S>> {
    return zip_results(point_parts(p), point_parts(q)).and_then([](const auto& points) {
        const auto& [a, b] = points;
        return line_of(LineParts<S>{combined(a.w, b.x, negated(b.w), a.x), cross(a.x, b.x)});
    });
}

template <QuaternionScalar S>
auto pga_plane_through(const CliffordElement<S>& point, const CliffordElement<S>& line) -> Result<CliffordElement<S>> {
    return zip_results(point_parts(point), line_parts(line)).and_then([](const auto& parts) {
        const auto& [p, l] = parts;
        const Triple<S> n = combined(p.w, l.m, negated(one<S>()), cross(p.x, l.u));
        return pga_plane<S>({n[0], n[1], n[2], negated(dot(l.m, p.x))});
    });
}

template <QuaternionScalar S>
auto pga_project(const CliffordElement<S>& a, const CliffordElement<S>& b) -> Result<CliffordElement<S>> {
    const auto grade_in = [](const CliffordElement<S>& x) { return x.algebra() == pga_algebra() && x.grades().size() == 1 ? x.grades().front() : 0; };
    const std::size_t r = grade_in(a);
    const std::size_t s = grade_in(b);
    if (r < 1 || r > 3 || s < 1 || s > 3 || r == s) {
        return make_error<CliffordElement<S>>(MathError::domain_error);
    }
    return zip_results(a.multiply(b).and_then([&](const CliffordElement<S>& p) { return p.grade(r > s ? r - s : s - r); }), b.inverse())
        .and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); })
        .and_then([&](const CliffordElement<S>& p) { return p.grade(r); });
}

template <QuaternionScalar S>
auto pga_squared_distance(const CliffordElement<S>& a, const CliffordElement<S>& b) -> Result<S> {
    const auto with_point = [&](const CliffordElement<S>& p, const CliffordElement<S>& x) {
        return point_parts(p).and_then([&](const PointParts<S>& point) {
            return has_grade(x, 3)   ? point_parts(x).and_then([&](const PointParts<S>& q) { return of_points(point, q); })
                   : has_grade(x, 2) ? line_parts(x).and_then([&](const LineParts<S>& l) { return of_point_and_line(point, l); })
                                     : plane_parts(x).and_then([&](const PlaneParts<S>& e) { return of_point_and_plane(point, e); });
        });
    };
    const auto distance = has_grade(a, 3)   ? with_point(a, b)
                          : has_grade(b, 3) ? with_point(b, a)
                                            : zip_results(line_parts(a), line_parts(b)).and_then([](const auto& l) { return of_lines(std::get<0>(l), std::get<1>(l)); });
    return distance.transform_error([](MathError e) { return e == MathError::division_by_zero ? MathError::domain_error : e; });
}

// --- Motions -------------------------------------------------------------------------------------------

template <QuaternionScalar S>
auto pga_translator(const Triple<S>& step) -> Result<CliffordElement<S>> {
    return divided(step, plus(one<S>(), one<S>())).and_then([](const Triple<S>& h) {
        return CliffordElement<S>::from_terms(pga_algebra(), {{0U, one<S>()}, {kE14, h[0]}, {kE24, h[1]}, {kE34, h[2]}});
    });
}

template <QuaternionScalar S>
auto pga_rotation_by_tangent(const CliffordElement<S>& line, const S& tangent) -> Result<CliffordElement<S>> {
    return pga_line_parts(line)
        .and_then([&](const PgaLineParts<S>&) { return zip_results(line.scale(negated(tangent)), CliffordElement<S>::scalar(line.algebra(), one<S>())); })
        .and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); });
}

auto pga_screw(const CliffordElement<double>& line, double angle, double step) -> Result<CliffordElement<double>> {
    if (!(std::abs(angle) <= 0x1p20) || !std::isfinite(step)) {
        return make_error<CliffordElement<double>>(MathError::domain_error);
    }
    return pga_line_parts(line).and_then([&](const PgaLineParts<double>& l) {
        const double length = std::hypot(l.direction[0], l.direction[1], l.direction[2]);
        const double along = step / length;
        const auto turn = zip_results(line.scale(-std::sin(0.5 * angle) / length), CliffordElement<double>::scalar(line.algebra(), std::cos(0.5 * angle)));
        return zip_results(turn.and_then([](const auto& p) { return std::get<0>(p).add(std::get<1>(p)); }),
                           pga_translator<double>({along * l.direction[0], along * l.direction[1], along * l.direction[2]}))
            .and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); });
    });
}

auto pga_screw_of(const CliffordElement<double>& motor) -> Result<PgaScrew> {
    return zip_results(motor_parts(motor), versor_norm(motor)).and_then([](const auto& both) {
        const auto& [parts, norm] = both;
        // c + s times a unit line, with a step h along it: v = s u, e1234 has -s h / 2, and g = s m + (h / 2) c u.
        const double size = (parts.c < 0.0 ? -1.0 : 1.0) * std::sqrt(norm);
        const double c = parts.c / size;
        const double i = parts.i / size;
        return zip_results(divided(parts.v, size), divided(parts.g, size)).transform([&](const auto& vectors) {
            const auto& [v, g] = vectors;
            const double s = std::hypot(v[0], v[1], v[2]);
            PgaScrew out{{0.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, 0.0, 0.0};
            if (s <= 1e-15) {
                const double length = std::hypot(g[0], g[1], g[2]);
                out.step = 2.0 * length;
                if (length > 0.0) {
                    out.direction = {g[0] / length, g[1] / length, g[2] / length};
                }
                return out;
            }
            out.direction = {v[0] / s, v[1] / s, v[2] / s};
            out.angle = 2.0 * std::atan2(s, c);
            out.step = -2.0 * i / s;
            out.point = cross(out.direction, {g[0] / s, g[1] / s, g[2] / s});  // the part of g along the direction gives 0
            return out;
        });
    });
}

template <QuaternionScalar S>
auto pga_motion_matrix(const CliffordElement<S>& versor) -> Result<std::vector<std::vector<S>>> {
    using Rows = std::vector<std::vector<S>>;
    if (versor.algebra() != pga_algebra()) {
        return make_error<Rows>(MathError::domain_error);
    }
    const S u = one<S>();
    const auto image = [&](const Triple<S>& x, const S& w) {
        return point_of(x, w).and_then([&](const CliffordElement<S>& p) { return apply_versor(versor, p); }).and_then(point_parts<S>);
    };
    return versor_norm(versor)
        .and_then([&](const S&) { return zip_results(image({u, S{}, S{}}, S{}), image({S{}, u, S{}}, S{}), image({S{}, S{}, u}, S{}), image({S{}, S{}, S{}}, u)); })
        .and_then([&](const auto& images) {
            const auto& [x, y, z, o] = images;
            // A reflection takes the weight 1 of a point to -1.
            return zip_results(divided(x.x, o.w), divided(y.x, o.w), divided(z.x, o.w), divided(o.x, o.w)).transform([&](const auto& columns) {
                const auto& [a, b, c, t] = columns;
                Rows rows;
                for (std::size_t i = 0; i < 3; ++i) {
                    rows.push_back({a[i], b[i], c[i], t[i]});
                }
                rows.push_back({S{}, S{}, S{}, u});
                return rows;
            });
        });
}

template <QuaternionScalar S>
auto pga_versor_of_matrix(const std::vector<std::vector<S>>& m) -> Result<CliffordElement<S>> {
    const S u = one<S>();
    if (m.size() != 4 || std::ranges::any_of(m, [](const auto& row) { return row.size() != 4; }) || m[3] != std::vector<S>{S{}, S{}, S{}, u}) {
        return make_error<CliffordElement<S>>(MathError::domain_error);
    }
    // The plane n . x + d = 0 goes to that with A n and d - (A n) . t.
    std::vector<std::vector<S>> planes(4, std::vector<S>(4));
    planes[3][3] = u;
    for (std::size_t j = 0; j < 3; ++j) {
        for (std::size_t i = 0; i < 3; ++i) {
            planes[i][j] = m[i][j];
            planes[3][j] = minus(planes[3][j], times(m[i][j], m[i][3]));
        }
    }
    return versor_of_matrix(pga_algebra(), planes).transform([](const ReflectionFactors<S>& f) { return f.versor; });
}

template <QuaternionScalar S>
auto pga_motor_of_dual_quaternion(const Quaternion<S>& real, const Quaternion<S>& dual) -> Result<CliffordElement<S>> {
    return CliffordElement<S>::from_terms(pga_algebra(), {{0U, real.w()}, {kE23, negated(real.x())}, {kE13, real.y()}, {kE12, negated(real.z())},
                                                          {kE1234, dual.w()}, {kE14, dual.x()}, {kE24, dual.y()}, {kE34, dual.z()}});
}
template <QuaternionScalar S>
auto dual_quaternion_of_pga_motor(const CliffordElement<S>& motor) -> Result<std::pair<Quaternion<S>, Quaternion<S>>> {
    return motor_parts(motor).and_then([](const MotorParts<S>& p) {
        return zip_results(Quaternion<S>::make(p.c, p.v[0], p.v[1], p.v[2]), Quaternion<S>::make(p.i, p.g[0], p.g[1], p.g[2])).transform([](const auto& q) {
            return std::pair{std::get<0>(q), std::get<1>(q)};
        });
    });
}

template auto pga_plane<double>(const std::array<double, 4>&) -> Result<CliffordElement<double>>;
template auto pga_plane<BigRational>(const std::array<BigRational, 4>&) -> Result<CliffordElement<BigRational>>;
template auto pga_line<double>(const Triple<double>&, const Triple<double>&) -> Result<CliffordElement<double>>;
template auto pga_line<BigRational>(const Triple<BigRational>&, const Triple<BigRational>&) -> Result<CliffordElement<BigRational>>;
template auto pga_point<double>(const Triple<double>&) -> Result<CliffordElement<double>>;
template auto pga_point<BigRational>(const Triple<BigRational>&) -> Result<CliffordElement<BigRational>>;
template auto pga_direction<double>(const Triple<double>&) -> Result<CliffordElement<double>>;
template auto pga_direction<BigRational>(const Triple<BigRational>&) -> Result<CliffordElement<BigRational>>;
template auto pga_coordinates<double>(const CliffordElement<double>&) -> Result<Triple<double>>;
template auto pga_coordinates<BigRational>(const CliffordElement<BigRational>&) -> Result<Triple<BigRational>>;
template auto pga_line_parts<double>(const CliffordElement<double>&) -> Result<PgaLineParts<double>>;
template auto pga_line_parts<BigRational>(const CliffordElement<BigRational>&) -> Result<PgaLineParts<BigRational>>;
template auto pga_line_through<double>(const CliffordElement<double>&, const CliffordElement<double>&) -> Result<CliffordElement<double>>;
template auto pga_line_through<BigRational>(const CliffordElement<BigRational>&, const CliffordElement<BigRational>&) -> Result<CliffordElement<BigRational>>;
template auto pga_plane_through<double>(const CliffordElement<double>&, const CliffordElement<double>&) -> Result<CliffordElement<double>>;
template auto pga_plane_through<BigRational>(const CliffordElement<BigRational>&, const CliffordElement<BigRational>&) -> Result<CliffordElement<BigRational>>;
template auto pga_project<double>(const CliffordElement<double>&, const CliffordElement<double>&) -> Result<CliffordElement<double>>;
template auto pga_project<BigRational>(const CliffordElement<BigRational>&, const CliffordElement<BigRational>&) -> Result<CliffordElement<BigRational>>;
template auto pga_squared_distance<double>(const CliffordElement<double>&, const CliffordElement<double>&) -> Result<double>;
template auto pga_squared_distance<BigRational>(const CliffordElement<BigRational>&, const CliffordElement<BigRational>&) -> Result<BigRational>;
template auto pga_translator<double>(const Triple<double>&) -> Result<CliffordElement<double>>;
template auto pga_translator<BigRational>(const Triple<BigRational>&) -> Result<CliffordElement<BigRational>>;
template auto pga_rotation_by_tangent<double>(const CliffordElement<double>&, const double&) -> Result<CliffordElement<double>>;
template auto pga_rotation_by_tangent<BigRational>(const CliffordElement<BigRational>&, const BigRational&) -> Result<CliffordElement<BigRational>>;
template auto pga_motion_matrix<double>(const CliffordElement<double>&) -> Result<std::vector<std::vector<double>>>;
template auto pga_motion_matrix<BigRational>(const CliffordElement<BigRational>&) -> Result<std::vector<std::vector<BigRational>>>;
template auto pga_versor_of_matrix<double>(const std::vector<std::vector<double>>&) -> Result<CliffordElement<double>>;
template auto pga_versor_of_matrix<BigRational>(const std::vector<std::vector<BigRational>>&) -> Result<CliffordElement<BigRational>>;
template auto pga_motor_of_dual_quaternion<double>(const Quaternion<double>&, const Quaternion<double>&) -> Result<CliffordElement<double>>;
template auto pga_motor_of_dual_quaternion<BigRational>(const Quaternion<BigRational>&, const Quaternion<BigRational>&) -> Result<CliffordElement<BigRational>>;
template auto dual_quaternion_of_pga_motor<double>(const CliffordElement<double>&) -> Result<std::pair<Quaternion<double>, Quaternion<double>>>;
template auto dual_quaternion_of_pga_motor<BigRational>(const CliffordElement<BigRational>&) -> Result<std::pair<Quaternion<BigRational>, Quaternion<BigRational>>>;

}  // namespace nimblecas
