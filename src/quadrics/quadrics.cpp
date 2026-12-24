// Exact quadrics of space.
// @author Olumuyiwa Oluwasanmi

module nimblecas.quadrics;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigfactor;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.conics;
import nimblecas.root_sums;
import nimblecas.space_geometry;
import nimblecas.space_maps;

namespace nimblecas::geometry {

namespace {

using Rows = std::array<SpacePoint, 3>;
using Values = std::array<RootSum, 3>;
using Points = std::vector<SpacePoint>;
using Lines = std::vector<SpaceLine>;
using Numbers = std::vector<RootSum>;

template <class T>
auto outside_domain() -> Result<T> { return make_error<T>(MathError::domain_error); }
auto number(std::int64_t n) -> RootSum { return RootSum::from_int(n); }
auto part(const RootSum& x, std::int64_t n, std::int64_t d) -> RootSum { return x.scale(BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{})); }
auto plus(const SpacePoint& p, const SpacePoint& q) -> SpacePoint { return {.x = p.x + q.x, .y = p.y + q.y, .z = p.z + q.z}; }
auto minus(const SpacePoint& p, const SpacePoint& q) -> SpacePoint { return {.x = p.x - q.x, .y = p.y - q.y, .z = p.z - q.z}; }
auto times(const SpacePoint& p, const RootSum& s) -> SpacePoint { return {.x = p.x * s, .y = p.y * s, .z = p.z * s}; }
auto none(const SpacePoint& p) -> bool { return p == SpacePoint{}; }
auto mapped(const Rows& m, const SpacePoint& p) -> SpacePoint { return {.x = space_dot(m[0], p), .y = space_dot(m[1], p), .z = space_dot(m[2], p)}; }
auto determinant(const Rows& m) -> RootSum { return space_dot(m[0], space_cross(m[1], m[2])); }
auto scalar(const RootSum& s) -> Rows { return {{{.x = s, .y = {}, .z = {}}, {.x = {}, .y = s, .z = {}}, {.x = {}, .y = {}, .z = s}}}; }

// The equation p . m p + 2 l . p + c = 0 with a symmetric matrix, doubled: no fractions.
struct Form {
    Rows m;
    SpacePoint l;
    RootSum c;
};
auto form_of(const SpaceQuadric& q) -> Form {
    return {.m = {{{.x = q.xx + q.xx, .y = q.xy, .z = q.xz}, {.x = q.xy, .y = q.yy + q.yy, .z = q.yz}, {.x = q.xz, .y = q.yz, .z = q.zz + q.zz}}}, .l = {.x = q.x, .y = q.y, .z = q.z}, .c = q.one + q.one};
}
auto quadric_of(const Form& f) -> SpaceQuadric {
    return {.xx = part(f.m[0].x, 1, 2), .yy = part(f.m[1].y, 1, 2), .zz = part(f.m[2].z, 1, 2), .xy = f.m[0].y, .xz = f.m[0].z, .yz = f.m[1].z, .x = f.l.x, .y = f.l.y, .z = f.l.z, .one = part(f.c, 1, 2)};
}
// Of a symmetric matrix.
auto adjugate(const Rows& m) -> Rows { return {{space_cross(m[1], m[2]), space_cross(m[2], m[0]), space_cross(m[0], m[1])}}; }
auto trace(const Rows& m) -> RootSum { return m[0].x + m[1].y + m[2].z; }
auto whole_determinant(const Form& f) -> RootSum { return f.c * determinant(f.m) - space_dot(f.l, mapped(adjugate(f.m), f.l)); }
auto checked(const SpaceQuadric& q) -> Result<Form> {
    const Form f = form_of(q);
    return none(f.m[0]) && none(f.m[1]) && none(f.m[2]) ? outside_domain<Form>() : Result<Form>{f};
}
auto gradient(const Form& f, const SpacePoint& p) -> SpacePoint { return plus(mapped(f.m, p), f.l); }
auto value(const Form& f, const SpacePoint& p) -> RootSum { return space_dot(plus(gradient(f, p), f.l), p) + f.c; }

// The numbers of positive and negative eigenvalues of a symmetric matrix, from the elementary symmetric
// functions of them: all roots are real, so that the changes of sign count exactly.
struct Inertia {
    int above = 0;
    int below = 0;
};
auto inertia_of(std::span<const RootSum> symmetric) -> Inertia {
    Inertia out;
    int last = 1;        // of the coefficients 1, -s1, s2, -s3, ...
    int last_other = 1;  // for the eigenvalues with the other sign
    int flip = -1;
    for (const RootSum& s : symmetric) {
        const int sign = s.sign();
        if (sign != 0) {
            out.above += sign * flip != last ? 1 : 0;
            out.below += sign != last_other ? 1 : 0;
            last = sign * flip;
            last_other = sign;
        }
        flip = -flip;
    }
    return out;
}
auto kind_of(const Form& f) -> QuadricKind {
    const RootSum& c = f.c;
    const SpacePoint& l = f.l;
    const RootSum first = trace(f.m);
    const RootSum second = trace(adjugate(f.m));
    const RootSum third = determinant(f.m);
    const RootSum length = space_dot(l, l);
    Inertia small = inertia_of(std::array{first, second, third});
    // With the last row and column too; l adds -|l|^2 to the minors of 2 rows and l . m l - |l|^2 s1 to
    // those of 3.
    Inertia large = inertia_of(std::array{first + c, second + c * first - length, third + c * second - length * first + space_dot(l, mapped(f.m, l)), whole_determinant(f)});
    if (small.below > small.above) {
        std::swap(small.above, small.below);
        std::swap(large.above, large.below);
    }
    const int rank = small.above + small.below;
    const bool mixed = small.below > 0;
    const bool real = mixed || large.below > 0;
    switch (large.above + large.below) {
        case 4:
            if (rank == 3) {
                if (mixed) {
                    return large.below == 2 ? QuadricKind::one_sheet_hyperboloid : QuadricKind::two_sheet_hyperboloid;
                }
                const Rows round = scalar(f.m[0].x);
                return !real ? QuadricKind::no_real_point : f.m == round ? QuadricKind::sphere : QuadricKind::ellipsoid;
            }
            return mixed ? QuadricKind::hyperbolic_paraboloid : QuadricKind::elliptic_paraboloid;
        case 3:
            if (rank == 3) {
                return mixed ? QuadricKind::cone : QuadricKind::point;
            }
            if (rank == 2) {
                return mixed ? QuadricKind::hyperbolic_cylinder : real ? QuadricKind::elliptic_cylinder : QuadricKind::no_real_point;
            }
            return QuadricKind::parabolic_cylinder;
        case 2:
            if (rank == 2) {
                return mixed ? QuadricKind::crossing_planes : QuadricKind::line;
            }
            return real ? QuadricKind::parallel_planes : QuadricKind::no_real_point;
        default: return QuadricKind::double_plane;
    }
}
auto is_ellipsoid(QuadricKind kind) -> bool { return kind == QuadricKind::ellipsoid || kind == QuadricKind::sphere; }
auto has_axes(QuadricKind kind) -> bool { return is_ellipsoid(kind) || kind == QuadricKind::one_sheet_hyperboloid || kind == QuadricKind::two_sheet_hyperboloid; }

// A vector at right angles to one that is not 0.
auto across(const SpacePoint& n) -> SpacePoint { return n.x.is_zero() && n.y.is_zero() ? SpacePoint{.x = number(1), .y = {}, .z = {}} : SpacePoint{.x = -n.y, .y = n.x, .z = {}}; }

// The eigenvalues of a symmetric matrix, if one of them is rational.
auto eigenvalues(const Rows& m) -> Result<Values> {
    const RootSum minors = trace(adjugate(m));
    std::vector<BigRational> coefficients;
    for (const RootSum& s : {-determinant(m), minors, -trace(m), number(1)}) {
        const auto rational = s.rational();
        if (!rational) {
            return make_error<Values>(MathError::not_implemented);
        }
        coefficients.push_back(*rational);
    }
    return factor_over_Q(BigRationalPoly::from_coeffs(std::move(coefficients))).and_then([&](const auto& factors) -> Result<Values> {
        const auto linear = std::ranges::find_if(factors, [](const auto& f) { return f.first.degree() == 1; });
        if (linear == factors.end()) {
            return make_error<Values>(MathError::not_implemented);
        }
        return RootSum::from_rational(linear->first.coefficient(0)).divide(-RootSum::from_rational(linear->first.leading_coefficient())).and_then([&](const RootSum& first) {
            // The other two have the sum s and the product minors - first s.
            const RootSum s = trace(m) - first;
            return (s * s - part(minors - first * s, 4, 1)).root().transform([&](const RootSum& gap) { return Values{first, part(s + gap, 1, 2), part(s - gap, 1, 2)}; });
        });
    });
}
// The eigenvectors for one eigenvalue, at right angles to each other: as many as it counts.
auto eigenvectors(const Rows& m, const RootSum& eigenvalue) -> Points {
    const Rows shift = scalar(eigenvalue);
    const Rows rest{{minus(m[0], shift[0]), minus(m[1], shift[1]), minus(m[2], shift[2])}};
    for (const SpacePoint& u : adjugate(rest)) {
        if (!none(u)) {
            return {u};
        }
    }
    for (const SpacePoint& n : rest) {
        if (!none(n)) {
            const SpacePoint u = across(n);
            return {u, space_cross(n, u)};
        }
    }
    const Rows all = scalar(number(1));
    return {all.begin(), all.end()};
}

// origin + s u + t v put into the equation.
auto restricted(const Form& f, const SpacePoint& origin, const SpacePoint& u, const SpacePoint& v) -> PlaneConic {
    const SpacePoint mu = mapped(f.m, u);
    const SpacePoint g = gradient(f, origin);
    return {.a = part(space_dot(mu, u), 1, 2), .b = space_dot(mu, v), .c = part(space_dot(mapped(f.m, v), v), 1, 2), .d = space_dot(g, u), .e = space_dot(g, v), .f = part(value(f, origin), 1, 2)};
}

// The solution of nine equations for ten numbers, up to a factor; domain_error if there are more.
auto only_solution(std::vector<Numbers> rows) -> Result<Numbers> {
    const std::size_t width = rows.front().size();
    std::vector<std::size_t> pivots;
    std::size_t open = width;  // the column without a pivot
    return try_find_first(std::views::iota(0UZ, width), [&](std::size_t column) -> Result<std::optional<Numbers>> {
        const std::size_t row = pivots.size();
        const auto found = std::ranges::find_if(rows | std::views::drop(row), [&](const Numbers& r) { return !r[column].is_zero(); });
        if (found == rows.end()) {
            if (open != width) {
                return outside_domain<Numbers>();
            }
            open = column;
            return {};
        }
        std::swap(rows[row], *found);
        return rows[row][column].reciprocal().and_then([&](const auto& inverse) -> Result<std::optional<Numbers>> {
            for (RootSum& x : rows[row]) {
                x = x * inverse;
            }
            for (std::size_t other = 0; other < rows.size(); ++other) {
                const RootSum factor = rows[other][column];
                if (other != row && !factor.is_zero()) {
                    std::ranges::transform(rows[other], rows[row], rows[other].begin(), [&](const RootSum& x, const RootSum& y) { return x - factor * y; });
                }
            }
            pivots.push_back(column);
            return {};
        });
    }).and_then([&](auto decided) -> Result<Numbers> {
        if (decided) {
            return *std::move(decided);
        }
        Numbers solution(width);
        solution[open] = number(1);
        for (std::size_t i = 0; i < pivots.size(); ++i) {
            const std::size_t column = pivots[i];
            solution[column] = -rows[i][open];
        }
        return std::move(solution);
    });
}
// size |p|^2 - (u . p)^2 - rest for p from the origin of a line along u.
auto round_about(const SpaceLine& axis, const RootSum& size, const RootSum& rest) -> SpaceQuadric {
    const SpacePoint& u = axis.direction;
    const Rows whole = scalar(size);
    const Rows m{{minus(whole[0], times(u, u.x)), minus(whole[1], times(u, u.y)), minus(whole[2], times(u, u.z))}};
    const SpacePoint back = mapped(m, axis.origin);
    return quadric_of({.m = m, .l = times(back, number(-1)), .c = space_dot(back, axis.origin) - rest});
}

}  // namespace

// ---- Making quadrics ---------------------------------------------------------------------------

auto quadric_through(const std::array<SpacePoint, 9>& points) -> Result<SpaceQuadric> {
    std::vector<Numbers> rows;
    for (const auto& [x, y, z] : points) {
        rows.push_back({x * x, y * y, z * z, x * y, x * z, y * z, x, y, z, number(1)});
    }
    return only_solution(std::move(rows)).and_then([](const Numbers& s) {
        const SpaceQuadric q{.xx = s[0], .yy = s[1], .zz = s[2], .xy = s[3], .xz = s[4], .yz = s[5], .x = s[6], .y = s[7], .z = s[8], .one = s[9]};
        return checked(q).transform([&](const Form&) { return q; });
    });
}
auto quadric_of_sphere(const SpaceSphere& s) -> SpaceQuadric {
    const RootSum one = number(1);
    const SpacePoint l = times(s.centre, number(-2));
    return {.xx = one, .yy = one, .zz = one, .xy = {}, .xz = {}, .yz = {}, .x = l.x, .y = l.y, .z = l.z, .one = space_dot(s.centre, s.centre) - s.squared_radius};
}
auto quadric_of_planes(const SpacePlane& e, const SpacePlane& f) -> SpaceQuadric {
    const SpacePoint& m = e.normal;
    const SpacePoint& n = f.normal;
    const SpacePoint l = plus(times(m, f.d), times(n, e.d));
    return {.xx = m.x * n.x, .yy = m.y * n.y, .zz = m.z * n.z, .xy = m.x * n.y + m.y * n.x, .xz = m.x * n.z + m.z * n.x, .yz = m.y * n.z + m.z * n.y, .x = l.x, .y = l.y, .z = l.z, .one = e.d * f.d};
}
auto round_cylinder(const SpaceLine& axis, const RootSum& squared_radius) -> Result<SpaceQuadric> {
    const RootSum size = space_dot(axis.direction, axis.direction);
    return size.is_zero() || squared_radius.sign() < 0 ? outside_domain<SpaceQuadric>() : Result<SpaceQuadric>{round_about(axis, size, size * squared_radius)};
}
auto round_cone(const SpaceLine& axis, const RootSum& squared_cosine) -> Result<SpaceQuadric> {
    const RootSum size = space_dot(axis.direction, axis.direction);
    const bool proper = !size.is_zero() && squared_cosine.sign() > 0 && squared_cosine < number(1);
    return proper ? Result<SpaceQuadric>{round_about(axis, size * squared_cosine, {})} : outside_domain<SpaceQuadric>();
}

// ---- What kind of quadric ----------------------------------------------------------------------

auto quadric_value(const SpaceQuadric& q, const SpacePoint& p) -> RootSum { return part(value(form_of(q), p), 1, 2); }
auto quadric_kind(const SpaceQuadric& q) -> Result<QuadricKind> { return checked(q).transform(kind_of); }
auto quadric_centre(const SpaceQuadric& q) -> Result<SpacePoint> {
    return checked(q).and_then([](const Form& f) {
        const RootSum d = determinant(f.m);
        return d.is_zero() || kind_of(f) == QuadricKind::no_real_point ? outside_domain<SpacePoint>() : d.reciprocal().transform([&](const RootSum& r) { return times(mapped(adjugate(f.m), f.l), -r); });
    });
}
auto quadric_axes(const SpaceQuadric& q) -> Result<std::array<QuadricAxis, 3>> {
    using Axes = std::array<QuadricAxis, 3>;
    return checked(q).and_then([](const Form& f) {
        if (!has_axes(kind_of(f))) {
            return outside_domain<Axes>();
        }
        return eigenvalues(f.m).and_then([&](Values values) {
            std::ranges::sort(values);
            Points vectors;
            for (std::size_t i = 0; i < values.size(); ++i) {
                if (vectors.size() <= i) {  // else one of equal values, which came with the first
                    std::ranges::copy(eigenvectors(f.m, values[i]), std::back_inserter(vectors));
                }
            }
            // From the centre the equation is: the sum of value s^2 is -determinant / det m.
            return (-whole_determinant(f)).divide(determinant(f.m)).and_then([&](const RootSum& right) {
                Result<Axes> axes{std::in_place};
                for (std::size_t i = 0; i < values.size(); ++i) {
                    axes = axes.and_then([&](Axes done) {
                        return right.divide(values[i]).transform([&](const RootSum& square) {
                            done[i] = {.direction = vectors[i], .squared_semi_axis = square};
                            return done;
                        });
                    });
                }
                return axes.transform([](Axes done) {
                    std::ranges::sort(done, [](const QuadricAxis& a, const QuadricAxis& b) { return a.squared_semi_axis > b.squared_semi_axis; });
                    return done;
                });
            });
        });
    });
}
auto ellipsoid_volume_over_pi(const SpaceQuadric& q) -> Result<RootSum> {
    return checked(q).and_then([](const Form& f) {
        if (!is_ellipsoid(kind_of(f))) {
            return outside_domain<RootSum>();
        }
        // The product of the squares of the semiaxes is right^3 / det m, for the right side above.
        const RootSum d = determinant(f.m);
        return (-whole_determinant(f)).divide(d).and_then([&](const RootSum& right) {
            return (right * d).root().and_then([&](const RootSum& r) { return (right * r).divide(d); }).transform([](const RootSum& v) { return part(v, 4, 3); });
        });
    });
}
auto map_quadric(const SpaceMap& f, const SpaceQuadric& q) -> Result<SpaceQuadric> {
    return checked(q).and_then([&](const Form& form) {
        return inverse_space_map(f).transform([&](const SpaceMap& back) {
            const auto& [x, y, z] = back.rows;
            const Rows columns{{{.x = x.x, .y = y.x, .z = z.x}, {.x = x.y, .y = y.y, .z = z.y}, {.x = x.z, .y = y.z, .z = z.z}}};
            const Rows m{{mapped(columns, mapped(form.m, columns[0])), mapped(columns, mapped(form.m, columns[1])), mapped(columns, mapped(form.m, columns[2]))}};
            return quadric_of({.m = m, .l = mapped(columns, gradient(form, back.shift)), .c = value(form, back.shift)});
        });
    });
}

// ---- Points, lines and planes ------------------------------------------------------------------

auto line_meets_quadric(const SpaceLine& l, const SpaceQuadric& q) -> Result<std::vector<SpacePoint>> {
    return checked(q).and_then([&](const Form& f) -> Result<Points> {
        const SpacePoint& u = l.direction;
        if (none(u)) {
            return outside_domain<Points>();
        }
        // square t^2 + 2 half t + rest = 0
        const RootSum square = space_dot(mapped(f.m, u), u);
        const RootSum half = space_dot(gradient(f, l.origin), u);
        const RootSum rest = value(f, l.origin);
        const auto at = [&](const RootSum& t) { return plus(l.origin, times(u, t)); };
        if (square.is_zero()) {
            if (half.is_zero()) {
                return rest.is_zero() ? outside_domain<Points>() : Result<Points>{Points{}};
            }
            return rest.divide(part(half, -2, 1)).transform([&](const RootSum& t) { return Points{at(t)}; });
        }
        const RootSum inside = half * half - square * rest;
        if (inside.sign() < 0) {
            return Points{};
        }
        return inside.root().and_then([&](const RootSum& r) {
            return square.reciprocal().transform([&](const RootSum& s) {
                const RootSum way = square.sign() > 0 ? r : -r;
                return r.is_zero() ? Points{at(-half * s)} : Points{at((-half - way) * s), at((way - half) * s)};
            });
        });
    });
}
auto quadric_polar_plane(const SpaceQuadric& q, const SpacePoint& p) -> Result<SpacePlane> {
    return checked(q).and_then([&](const Form& f) {
        const SpacePoint normal = gradient(f, p);
        return none(normal) ? outside_domain<SpacePlane>() : Result<SpacePlane>{SpacePlane{.normal = normal, .d = space_dot(f.l, p) + f.c}};
    });
}
auto quadric_pole(const SpaceQuadric& q, const SpacePlane& e) -> Result<SpacePoint> {
    return checked(q).and_then([&](const Form& f) -> Result<SpacePoint> {
        // m p + l = s n and l . p + c = s d for some s. With the adjugate a of m, det p = s a n - a l,
        // and so s (l . a n - det d) = l . a l - det c, which is -whole.
        const RootSum whole = whole_determinant(f);
        const RootSum det = determinant(f.m);
        const Rows a = adjugate(f.m);
        const SpacePoint an = mapped(a, e.normal);
        const RootSum below = space_dot(f.l, an) - det * e.d;
        if (whole.is_zero() || none(e.normal) || below.is_zero()) {
            return outside_domain<SpacePoint>();
        }
        if (!det.is_zero()) {
            return (det * below).reciprocal().transform([&](const RootSum& r) { return times(plus(times(an, -whole), times(mapped(a, f.l), -below)), r); });
        }
        // A paraboloid: two independent equations of the first three, and the last.
        return (-whole).divide(below).and_then([&](const RootSum& s) {
            const SpacePoint right = minus(times(e.normal, s), f.l);
            const Values values{right.x, right.y, right.z};
            const RootSum last = s * e.d - f.c;
            for (std::size_t i = 0; i < 3; ++i) {
                const std::size_t j = i == 2 ? 0 : i + 1;
                const Rows rows{{f.m[i], f.m[j], f.l}};
                const RootSum d = determinant(rows);
                if (!d.is_zero()) {
                    const SpacePoint p = plus(plus(times(space_cross(rows[1], rows[2]), values[i]), times(space_cross(rows[2], rows[0]), values[j])), times(space_cross(rows[0], rows[1]), last));
                    return d.reciprocal().transform([&](const RootSum& r) { return times(p, r); });
                }
            }
            return outside_domain<SpacePoint>();
        });
    });
}
auto quadric_section(const SpaceQuadric& q, const SpacePlane& e) -> Result<QuadricSection> {
    return checked(q).and_then([&](const Form& f) {
        return foot_on_plane(e, {}).and_then([&](const SpacePoint& origin) {
            return space_dot(e.normal, e.normal).root().and_then([](const RootSum& length) { return length.reciprocal(); }).transform([&](const RootSum& r) {
                const SpacePoint u = across(e.normal);
                const SpacePoint v = times(space_cross(e.normal, u), r);
                return QuadricSection{.origin = origin, .u = u, .v = v, .conic = restricted(f, origin, u, v)};
            });
        });
    });
}
auto lines_on_quadric(const SpaceQuadric& q, const SpacePoint& p) -> Result<std::vector<SpaceLine>> {
    return checked(q).and_then([&](const Form& f) -> Result<Lines> {
        const SpacePoint normal = gradient(f, p);
        if (!value(f, p).is_zero() || none(normal)) {
            return outside_domain<Lines>();
        }
        // In the tangent plane the equation is a s^2 + b s t + c t^2 = 0 from the point.
        const SpacePoint u = across(normal);
        const SpacePoint v = space_cross(normal, u);
        const PlaneConic k = restricted(f, p, u, v);
        const auto line = [&](const RootSum& s, const RootSum& t) { return SpaceLine{.origin = p, .direction = plus(times(u, s), times(v, t))}; };
        if (k.a.is_zero()) {
            if (k.b.is_zero()) {
                return k.c.is_zero() ? outside_domain<Lines>() : Result<Lines>{Lines{line(number(1), {})}};
            }
            return Lines{line(number(1), {}), line(k.c, -k.b)};
        }
        const RootSum inside = k.b * k.b - part(k.a * k.c, 4, 1);
        if (inside.sign() < 0) {
            return Lines{};
        }
        return inside.root().transform([&](const RootSum& r) {
            const RootSum twice = k.a + k.a;
            return r.is_zero() ? Lines{line(-k.b, twice)} : Lines{line(-k.b - r, twice), line(r - k.b, twice)};
        });
    });
}

}  // namespace nimblecas::geometry
