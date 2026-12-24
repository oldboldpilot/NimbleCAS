// Exact conics of the plane.
// @author Olumuyiwa Oluwasanmi

module nimblecas.conics;

import std;
import nimblecas.core;
import nimblecas.bigfactor;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.plane_geometry;
import nimblecas.root_sums;

namespace nimblecas::geometry {

namespace {

using Points = std::vector<PlanePoint>;
using Lines = std::vector<PlaneLine>;

template <class T>
auto outside_domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
auto part(const RootSum& x, std::int64_t n) -> RootSum { return x.scale(BigRational::make(BigInt::from_i64(1), BigInt::from_i64(n)).value_or(BigRational{})); }
auto times(const RootSum& x, std::int64_t n) -> RootSum { return x.scale(BigRational::from_int(n)); }
auto absolute(const RootSum& x) -> RootSum { return x.sign() < 0 ? -x : x; }
auto before(const PlanePoint& p, const PlanePoint& q) -> bool {
    const auto order = p.x <=> q.x;
    return order != 0 ? order < 0 : p.y < q.y;
}
auto value_at(const PlaneLine& l, const PlanePoint& p) -> RootSum { return l.a * p.x + l.b * p.y + l.c; }
auto quadratic(const PlaneConic& k) -> bool { return !k.a.is_zero() || !k.b.is_zero() || !k.c.is_zero(); }
auto combined(const PlaneConic& k, const RootSum& s, const PlaneConic& m, const RootSum& t) -> PlaneConic {
    return {.a = k.a * s + m.a * t, .b = k.b * s + m.b * t, .c = k.c * s + m.c * t, .d = k.d * s + m.d * t, .e = k.e * s + m.e * t, .f = k.f * s + m.f * t};
}
// The line through p in a direction.
auto line_along(const PlanePoint& p, const RootSum& u, const RootSum& v) -> PlaneLine { return {.a = v, .b = -u, .c = u * p.y - v * p.x}; }

auto kind_of(const PlaneConic& k) -> ConicKind {
    const auto [trace, minor, determinant] = conic_invariants(k);
    const int middle = minor.sign();
    if (determinant.is_zero()) {
        if (middle != 0) {
            return middle > 0 ? ConicKind::point : ConicKind::crossing_lines;
        }
        const int apart = (k.d * k.d + k.e * k.e - times(trace * k.f, 4)).sign();
        return apart > 0 ? ConicKind::parallel_lines : apart == 0 ? ConicKind::double_line : ConicKind::no_real_line;
    }
    if (middle <= 0) {
        return middle == 0 ? ConicKind::parabola : ConicKind::hyperbola;
    }
    if (trace.sign() * determinant.sign() > 0) {
        return ConicKind::no_real_point;
    }
    return k.b.is_zero() && k.a == k.c ? ConicKind::circle : ConicKind::ellipse;
}
auto central(ConicKind kind) -> bool { return kind == ConicKind::ellipse || kind == ConicKind::circle || kind == ConicKind::hyperbola; }

// The point where the quadratic part has its centre; the minor is not 0.
auto centre_of(const PlaneConic& k) -> Result<PlanePoint> {
    return (times(k.a * k.c, 4) - k.b * k.b).reciprocal().transform([&](const RootSum& r) {
        return PlanePoint{.x = (k.b * k.e - times(k.c * k.d, 2)) * r, .y = (k.b * k.d - times(k.a * k.e, 2)) * r};
    });
}
// The difference of the eigenvalues of the quadratic part.
auto spread(const PlaneConic& k) -> Result<RootSum> { return ((k.a - k.c) * (k.a - k.c) + k.b * k.b).root(); }

auto crossing(const PlaneConic& k) -> Result<Lines> {
    return centre_of(k).and_then([&](const PlanePoint& centre) {
        return (k.b * k.b - times(k.a * k.c, 4)).root().transform([&](const RootSum& r) {
            // The directions with a u^2 + b u v + c v^2 = 0.
            return k.a.is_zero() ? Lines{line_along(centre, RootSum::from_int(1), {}), line_along(centre, k.c, -k.b)}
                                 : Lines{line_along(centre, -k.b - r, times(k.a, 2)), line_along(centre, r - k.b, times(k.a, 2))};
        });
    });
}
auto parallel(const PlaneConic& k) -> Result<Lines> {
    // 4 a times the equation is that of w^2 + 2 d w + 4 a f, w = 2 a x + b y; without a, the same in y.
    const bool flat = k.a.is_zero();
    const RootSum& square = flat ? k.c : k.a;
    const RootSum& linear = flat ? k.e : k.d;
    const PlaneLine l{.a = times(k.a, 2), .b = flat ? times(k.c, 2) : k.b, .c = linear};
    return (linear * linear - times(square * k.f, 4)).root().transform([&](const RootSum& r) {
        return r.is_zero() ? Lines{l} : Lines{PlaneLine{.a = l.a, .b = l.b, .c = l.c - r}, PlaneLine{.a = l.a, .b = l.b, .c = l.c + r}};
    });
}
auto lines_of(const PlaneConic& k, ConicKind kind) -> Result<Lines> {
    switch (kind) {
        case ConicKind::crossing_lines: return crossing(k);
        case ConicKind::parallel_lines:
        case ConicKind::double_line: return parallel(k);
        case ConicKind::point:
        case ConicKind::no_real_line: return Lines{};
        default: return outside_domain<Lines>();
    }
}

// The numbers t for which m t + k has the determinant 0, if they are rational, one of them.
auto degenerate_member(const PlaneConic& k, const PlaneConic& m) -> Result<PlaneConic> {
    const RootSum at_zero = conic_invariants(k).determinant;
    const RootSum leading = conic_invariants(m).determinant;
    if (at_zero.is_zero()) {
        return k;
    }
    if (leading.is_zero()) {
        return m;
    }
    // The other two coefficients of the cubic from its values at 1 and -1.
    const RootSum one = RootSum::from_int(1);
    const RootSum plus = conic_invariants(combined(k, one, m, one)).determinant;
    const RootSum minus = conic_invariants(combined(k, one, m, -one)).determinant;
    std::vector<BigRational> coefficients;
    for (const RootSum& c : {at_zero, part(plus - minus, 2) - leading, part(plus + minus, 2) - at_zero, leading}) {
        if (const auto value = c.rational()) {
            coefficients.push_back(*value);
        } else {
            return make_error<PlaneConic>(MathError::not_implemented);
        }
    }
    return factor_over_Q(BigRationalPoly::from_coeffs(std::move(coefficients))).and_then([&](const auto& factors) {
        const auto linear = std::ranges::find_if(factors, [](const auto& f) { return f.first.degree() == 1; });
        if (linear == factors.end()) {
            return make_error<PlaneConic>(MathError::not_implemented);
        }
        return Result<PlaneConic>{combined(k, RootSum::from_rational(linear->first.leading_coefficient()), m, -RootSum::from_rational(linear->first.coefficient(0)))};
    });
}
auto same_conic(const PlaneConic& k, const PlaneConic& m) -> bool {
    const std::array p{k.a, k.b, k.c, k.d, k.e, k.f};
    const std::array q{m.a, m.b, m.c, m.d, m.e, m.f};
    const auto at = static_cast<std::size_t>(std::ranges::find_if(p, [](const RootSum& x) { return !x.is_zero(); }) - p.begin());
    return !q[at].is_zero() && std::ranges::equal(p, q, [&](const RootSum& x, const RootSum& y) { return x * q[at] == y * p[at]; });
}

}  // namespace

// ---- Making conics -----------------------------------------------------------------------------

auto conic_through(const std::array<PlanePoint, 5>& points) -> Result<PlaneConic> {
    for (std::size_t skip = 0; skip < points.size(); ++skip) {
        Points four;
        for (std::size_t i = 0; i < points.size(); ++i) {
            if (i != skip) {
                four.push_back(points[i]);
            }
        }
        if (on_one_line(four)) {
            return outside_domain<PlaneConic>();
        }
    }
    const auto& [p, q, r, s, last] = points;
    if (p == q || p == r || p == s || p == last || q == r || q == s || q == last || r == s || r == last || s == last) {
        return outside_domain<PlaneConic>();
    }
    const auto through = [](const PlanePoint& a, const PlanePoint& b) { return line_along(a, b.x - a.x, b.y - a.y); };
    // Of the conics through four points, made from two pairs of lines, that through the fifth.
    const PlaneConic first = conic_of_lines(through(p, q), through(r, s));
    const PlaneConic second = conic_of_lines(through(p, r), through(q, s));
    return combined(first, conic_value(second, last), second, -conic_value(first, last));
}
auto conic_of_circle(const PlaneCircle& k) -> PlaneConic {
    const RootSum one = RootSum::from_int(1);
    return {.a = one, .b = {}, .c = one, .d = times(k.centre.x, -2), .e = times(k.centre.y, -2), .f = k.centre.x * k.centre.x + k.centre.y * k.centre.y - k.squared_radius};
}
auto conic_of_lines(const PlaneLine& l, const PlaneLine& m) -> PlaneConic {
    return {.a = l.a * m.a, .b = l.a * m.b + l.b * m.a, .c = l.b * m.b, .d = l.a * m.c + l.c * m.a, .e = l.b * m.c + l.c * m.b, .f = l.c * m.c};
}
auto conic_of_focus(const PlanePoint& focus, const PlaneLine& directrix, const RootSum& squared_eccentricity) -> Result<PlaneConic> {
    const RootSum size = directrix.a * directrix.a + directrix.b * directrix.b;
    if (size.is_zero() || value_at(directrix, focus).is_zero() || squared_eccentricity.sign() <= 0) {
        return outside_domain<PlaneConic>();
    }
    return combined(conic_of_circle({.centre = focus, .squared_radius = {}}), size, conic_of_lines(directrix, directrix), -squared_eccentricity);
}

// ---- What kind of conic ------------------------------------------------------------------------

auto conic_value(const PlaneConic& k, const PlanePoint& p) -> RootSum { return (k.a * p.x + k.b * p.y + k.d) * p.x + (k.c * p.y + k.e) * p.y + k.f; }
auto conic_invariants(const PlaneConic& k) -> ConicInvariants {
    const RootSum minor = k.a * k.c - part(k.b * k.b, 4);
    return {.trace = k.a + k.c, .minor = minor, .determinant = minor * k.f + part(k.b * k.d * k.e - k.a * k.e * k.e - k.c * k.d * k.d, 4)};
}
auto conic_kind(const PlaneConic& k) -> Result<ConicKind> { return quadratic(k) ? Result<ConicKind>{kind_of(k)} : outside_domain<ConicKind>(); }
auto conic_lines(const PlaneConic& k) -> Result<std::vector<PlaneLine>> {
    return conic_kind(k).and_then([&](ConicKind kind) { return lines_of(k, kind); });
}

// ---- Centre, axes, foci ------------------------------------------------------------------------

auto conic_centre(const PlaneConic& k) -> Result<PlanePoint> { return conic_invariants(k).minor.is_zero() ? outside_domain<PlanePoint>() : centre_of(k); }
auto conic_axes(const PlaneConic& k) -> Result<ConicAxes> {
    return conic_kind(k).and_then([&](ConicKind kind) {
        if (!central(kind)) {
            return outside_domain<ConicAxes>();
        }
        const auto [trace, minor, determinant] = conic_invariants(k);
        return centre_of(k).and_then([&](const PlanePoint& centre) {
            return spread(k).and_then([&](const RootSum& gap) {
                return (determinant).divide(minor * minor).transform([&](const RootSum& scale) {
                    // On the axis of an eigenvalue the square of the semiaxis is -scale times the other one.
                    // The major axis has the greater square: its own eigenvalue is the greater one if
                    // scale > 0.
                    const RootSum own = part(scale.sign() > 0 ? trace + gap : trace - gap, 2);
                    const RootSum other = trace - own;
                    const bool straight = k.b.is_zero();
                    const RootSum u = straight ? RootSum::from_int(own == k.a ? 1 : 0) : k.b;
                    const RootSum v = straight ? RootSum::from_int(own == k.a ? 0 : 1) : times(own - k.a, 2);
                    return ConicAxes{.major = line_along(centre, u, v), .minor = line_along(centre, -v, u), .squared_semi_major = -(scale * other), .squared_semi_minor = absolute(scale * own)};
                });
            });
        });
    });
}
auto squared_eccentricity(const PlaneConic& k) -> Result<RootSum> {
    return conic_kind(k).and_then([&](ConicKind kind) {
        if (kind == ConicKind::parabola) {
            return Result<RootSum>{RootSum::from_int(1)};
        }
        return conic_axes(k).and_then([&](const ConicAxes& axes) {
            const RootSum apart = kind == ConicKind::hyperbola ? axes.squared_semi_major + axes.squared_semi_minor : axes.squared_semi_major - axes.squared_semi_minor;
            return apart.divide(axes.squared_semi_major);
        });
    });
}
auto conic_foci(const PlaneConic& k) -> Result<std::vector<PlanePoint>> {
    return conic_kind(k).and_then([&](ConicKind kind) -> Result<Points> {
        if (kind == ConicKind::parabola) {
            // The vertex moved by a quarter of the coefficient of y^2 = 4 p x along the axis (u, v).
            const RootSum u = k.a.is_zero() ? RootSum::from_int(1) : -k.b;
            const RootSum v = times(k.a, 2);
            return parabola_vertex(k).and_then([&](const PlanePoint& vertex) {
                return (k.d * u + k.e * v).divide(times((k.a + k.c) * (u * u + v * v), -4)).transform([&](const RootSum& t) { return Points{{.x = vertex.x + t * u, .y = vertex.y + t * v}}; });
            });
        }
        if (!central(kind)) {
            return outside_domain<Points>();
        }
        return centre_of(k).and_then([&](const PlanePoint& centre) -> Result<Points> {
            if (kind == ConicKind::circle) {
                return Points{centre};
            }
            // As a complex number, the square of the way from the centre to a focus is
            // determinant / minor^2 (a - c + i b); its root needs the roots of (|w| +- Re w) / 2.
            const auto [trace, minor, determinant] = conic_invariants(k);
            return determinant.divide(minor * minor).and_then([&](const RootSum& scale) {
                const RootSum re = scale * (k.a - k.c);
                const RootSum im = scale * k.b;
                return spread(k).and_then([&](const RootSum& gap) {
                    const RootSum size = absolute(scale) * gap;
                    return part(size + re, 2).root().and_then([&](const RootSum& x) {
                        return (x.is_zero() ? size.root() : part(im, 2).divide(x)).transform([&](const RootSum& y) {
                            Points foci{{.x = centre.x - x, .y = centre.y - y}, {.x = centre.x + x, .y = centre.y + y}};
                            std::ranges::sort(foci, before);
                            return foci;
                        });
                    });
                });
            });
        });
    });
}
auto parabola_vertex(const PlaneConic& k) -> Result<PlanePoint> {
    return conic_kind(k).and_then([&](ConicKind kind) {
        if (kind != ConicKind::parabola) {
            return outside_domain<PlanePoint>();
        }
        // Along the axis (u, v) the equation is linear. On it the gradient has no part across.
        const RootSum u = k.a.is_zero() ? RootSum::from_int(1) : -k.b;
        const RootSum v = times(k.a, 2);
        const RootSum size = u * u + v * v;
        const RootSum trace = k.a + k.c;
        return times(trace * size, 2).reciprocal().and_then([&](const RootSum& r) {
            const RootSum across = (k.d * v - k.e * u) * r;  // the foot of the origin on the axis is this times (-v, u)
            const PlanePoint foot{.x = -(across * v), .y = across * u};
            return (-conic_value(k, foot)).divide(k.d * u + k.e * v).transform([&](const RootSum& t) { return PlanePoint{.x = foot.x + t * u, .y = foot.y + t * v}; });
        });
    });
}
auto ellipse_area_over_pi(const PlaneConic& k) -> Result<RootSum> {
    return conic_kind(k).and_then([&](ConicKind kind) {
        if (kind != ConicKind::ellipse && kind != ConicKind::circle) {
            return outside_domain<RootSum>();
        }
        // The product of the squares of the semiaxes is determinant^2 / minor^3.
        const auto [trace, minor, determinant] = conic_invariants(k);
        return minor.root().and_then([&](const RootSum& r) { return absolute(determinant).divide(minor * r); });
    });
}

// ---- Lines and points --------------------------------------------------------------------------

auto line_meets_conic(const PlaneLine& l, const PlaneConic& k) -> Result<std::vector<PlanePoint>> {
    if (!quadratic(k)) {
        return outside_domain<Points>();
    }
    return foot_on_line(l, {}).and_then([&](const PlanePoint& foot) -> Result<Points> {
        // square t^2 + 2 half t + rest = 0 for the point foot + t (u, v)
        const RootSum u = l.b;
        const RootSum v = -l.a;
        const RootSum square = k.a * u * u + k.b * u * v + k.c * v * v;
        const RootSum half = part((times(k.a * foot.x, 2) + k.b * foot.y + k.d) * u + (k.b * foot.x + times(k.c * foot.y, 2) + k.e) * v, 2);
        const RootSum rest = conic_value(k, foot);
        const auto at = [&](const RootSum& t) { return PlanePoint{.x = foot.x + t * u, .y = foot.y + t * v}; };
        if (square.is_zero()) {
            if (half.is_zero()) {
                return rest.is_zero() ? outside_domain<Points>() : Result<Points>{Points{}};
            }
            return (-rest).divide(times(half, 2)).transform([&](const RootSum& t) { return Points{at(t)}; });
        }
        const RootSum inside = half * half - square * rest;
        if (inside.sign() < 0) {
            return Points{};
        }
        return inside.root().and_then([&](const RootSum& r) {
            return square.reciprocal().transform([&](const RootSum& s) {
                Points points{at((-half - r) * s)};
                if (!r.is_zero()) {
                    points.push_back(at((r - half) * s));
                }
                std::ranges::sort(points, before);
                return points;
            });
        });
    });
}
auto conic_polar(const PlaneConic& k, const PlanePoint& p) -> Result<PlaneLine> {
    const PlaneLine l{.a = times(k.a * p.x, 2) + k.b * p.y + k.d, .b = k.b * p.x + times(k.c * p.y, 2) + k.e, .c = k.d * p.x + k.e * p.y + times(k.f, 2)};
    return !quadratic(k) || (l.a.is_zero() && l.b.is_zero()) ? outside_domain<PlaneLine>() : Result<PlaneLine>{l};
}
auto conic_pole(const PlaneConic& k, const PlaneLine& l) -> Result<PlanePoint> {
    if (!quadratic(k) || conic_invariants(k).determinant.is_zero() || (l.a.is_zero() && l.b.is_zero())) {
        return outside_domain<PlanePoint>();
    }
    // The adjugate of the matrix with 2 a, b, d; b, 2 c, e; d, e, 2 f, times the line.
    const RootSum xy = k.d * k.e - times(k.b * k.f, 2);
    const RootSum xz = k.b * k.e - times(k.c * k.d, 2);
    const RootSum yz = k.b * k.d - times(k.a * k.e, 2);
    const RootSum x = (times(k.c * k.f, 4) - k.e * k.e) * l.a + xy * l.b + xz * l.c;
    const RootSum y = xy * l.a + (times(k.a * k.f, 4) - k.d * k.d) * l.b + yz * l.c;
    const RootSum w = xz * l.a + yz * l.b + (times(k.a * k.c, 4) - k.b * k.b) * l.c;
    return w.is_zero() ? outside_domain<PlanePoint>() : w.reciprocal().transform([&](const RootSum& r) { return PlanePoint{.x = x * r, .y = y * r}; });
}
auto conic_tangents(const PlaneConic& k, const PlanePoint& p) -> Result<std::vector<PlaneLine>> {
    if (!quadratic(k) || conic_invariants(k).determinant.is_zero()) {
        return outside_domain<Lines>();
    }
    const auto polar = conic_polar(k, p);
    if (!polar) {
        return Lines{};  // from the centre only the asymptotes
    }
    if (conic_value(k, p).is_zero()) {
        return Lines{*polar};
    }
    return line_meets_conic(*polar, k).transform([&](const Points& contacts) {
        Lines lines;
        std::ranges::transform(contacts, std::back_inserter(lines), [&](const PlanePoint& c) { return line_along(p, c.x - p.x, c.y - p.y); });
        return lines;
    });
}
auto conic_meets_conic(const PlaneConic& k, const PlaneConic& m) -> Result<std::vector<PlanePoint>> {
    if (!quadratic(k) || !quadratic(m)) {
        return outside_domain<Points>();
    }
    if (same_conic(k, m)) {
        switch (kind_of(k)) {
            case ConicKind::no_real_point:
            case ConicKind::no_real_line: return Points{};
            case ConicKind::point: return centre_of(k).transform([](const PlanePoint& p) { return Points{p}; });
            default: return outside_domain<Points>();
        }
    }
    return degenerate_member(k, m).and_then([&](const PlaneConic& member) -> Result<Points> {
        const PlaneConic& other = same_conic(member, k) ? m : k;
        Result<Lines> lines{std::in_place};
        if (quadratic(member)) {
            const ConicKind kind = kind_of(member);
            if (kind == ConicKind::point) {
                return centre_of(member).transform([&](const PlanePoint& p) { return conic_value(other, p).is_zero() ? Points{p} : Points{}; });
            }
            lines = lines_of(member, kind);
        } else if (!member.d.is_zero() || !member.e.is_zero()) {
            lines->push_back({.a = member.d, .b = member.e, .c = member.f});
        }
        return lines.and_then([&](const Lines& all) {
            Result<Points> points{std::in_place};
            for (const PlaneLine& l : all) {
                points = points.and_then([&](Points found) {
                    return line_meets_conic(l, other).transform([&](const Points& more) {
                        found.insert(found.end(), more.begin(), more.end());
                        return found;
                    });
                });
            }
            return points.transform([](Points found) {
                std::ranges::sort(found, before);
                const auto same = std::ranges::unique(found);
                found.erase(same.begin(), same.end());
                return found;
            });
        });
    });
}

}  // namespace nimblecas::geometry
