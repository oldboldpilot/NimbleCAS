// Conformal geometric algebra of space: implementation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.conformal_algebra;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_blades;
import nimblecas.clifford_versors;
import nimblecas.projective_algebra;
import nimblecas.quaternion;

namespace nimblecas {
namespace {

template <class S>
using Triple = std::array<S, 3>;
template <class S>
using Element = CliffordElement<S>;

// A small whole number of the type S.
template <class S>
auto whole(int v) -> S {
    if constexpr (std::same_as<S, double>) {
        return v;
    } else {
        return BigRational::from_int(v);
    }
}
auto plus(double a, double b) -> double { return a + b; }
auto plus(const BigRational& a, const BigRational& b) -> BigRational { return a.add(b); }
auto times(double a, double b) -> double { return a * b; }
auto times(const BigRational& a, const BigRational& b) -> BigRational { return a.multiply(b); }
auto over(double a, double b) -> Result<double> {
    const double q = a / b;
    return b == 0.0 ? make_error<double>(MathError::domain_error) : (std::isfinite(q) ? Result<double>{q} : make_error<double>(MathError::overflow));
}
auto over(const BigRational& a, const BigRational& b) -> Result<BigRational> {
    return b.is_zero() ? make_error<BigRational>(MathError::domain_error) : a.divide(b);
}
template <class S>
auto negated(const S& a) -> S {
    return times(whole<S>(-1), a);
}
template <class S>
auto divided(const Triple<S>& a, const S& b) -> Result<Triple<S>> {
    return zip_results(over(a[0], b), over(a[1], b), over(a[2], b)).transform([](const auto& t) { return Triple<S>{std::get<0>(t), std::get<1>(t), std::get<2>(t)}; });
}

// The vector x + p e4 + q e5.
template <class S>
auto vector_of(const Triple<S>& x, const S& p, const S& q) -> Result<Element<S>> {
    return Element<S>::vector(cga_algebra(), {x[0], x[1], x[2], p, q});
}

// The number part of a reverse(a).
template <class S>
auto square_of(const Element<S>& a) -> Result<S> {
    return a.reverse().and_then([&](const Element<S>& back) { return a.scalar_product(back); });
}

template <class S>
auto largest(const Element<S>& a) -> double {
    if constexpr (std::same_as<S, double>) {
        return std::ranges::fold_left(a.coefficients(), 0.0, [](double m, double v) { return std::max(m, std::abs(v)); });
    } else {
        return a.is_zero() ? 0.0 : 1.0;
    }
}

// An element made of e1, e2, e3 and infinity, in the projective algebra, where infinity is -e4.
template <class S>
auto flat_in_pga(const Element<S>& a) -> Result<Element<S>> {
    std::vector<S> c(16);
    for (std::size_t m = 0; m < 16; ++m) {
        c[m] = m < 8 ? a.coefficients()[m] : negated(a.coefficients()[m]);
    }
    return Element<S>::make(pga_algebra(), std::move(c));
}

template <class S>
auto describe_flat(const Element<S>& a, std::size_t grade) -> Result<CgaObject<S>> {
    return flat_in_pga(a).and_then([&](const Element<S>& x) -> Result<CgaObject<S>> {
        if (grade == 1) {
            const auto& c = x.coefficients();
            const Triple<S> n{c[1], c[2], c[4]};
            const S square = plus(plus(times(n[0], n[0]), times(n[1], n[1])), times(n[2], n[2]));
            // The point -d n / n^2.
            return over(negated(c[8]), square).transform([&](const S& f) { return CgaObject<S>{CgaKind::plane, {times(f, n[0]), times(f, n[1]), times(f, n[2])}, n, S{}}; });
        }
        if (grade == 2) {
            return pga_line_parts(x).transform([](const PgaLineParts<S>& l) { return CgaObject<S>{CgaKind::line, l.point, l.direction, S{}}; });
        }
        return pga_coordinates(x).transform([](const Triple<S>& p) { return CgaObject<S>{CgaKind::flat_point, p, {}, S{}}; });
    });
}

// The rest of the circle or pair is flat: infinity _| a is the plane of a circle and the line of a pair.
template <class S>
auto describe_round(const Element<S>& a, const Element<S>& carrier, const Element<S>& infinity, std::size_t grade) -> Result<CgaObject<S>> {
    const auto radius = zip_results(square_of(a), square_of(carrier)).and_then([](const auto& p) { return over(std::get<0>(p), std::get<1>(p)); });
    // The centre is the image of infinity.
    const auto centre = a.multiply(infinity)
                            .and_then([&](const Element<S>& x) { return a.reverse().and_then([&](const Element<S>& back) { return x.multiply(back); }); })
                            .and_then([&](const Element<S>& c) {
                                return c.scalar_product(infinity).and_then([&](const S& weight) {
                                    const auto& v = c.coefficients();
                                    return divided<S>({v[1], v[2], v[4]}, negated(weight));
                                });
                            });
    const auto direction = grade == 1 ? Result<Triple<S>>{Triple<S>{}} : describe_flat(carrier, grade - 1).transform([](const CgaObject<S>& o) { return o.direction; });
    return zip_results(radius, centre, direction).transform([&](const auto& p) {
        const auto& [r, c, d] = p;
        const CgaKind kind = grade == 1 ? (r == S{} ? CgaKind::point : CgaKind::sphere) : (grade == 2 ? CgaKind::circle : CgaKind::point_pair);
        return CgaObject<S>{kind, c, d, r};
    });
}

}  // namespace

auto cga_algebra() -> CliffordAlgebra {
    static const CliffordAlgebra kAlgebra = CliffordAlgebra::make({4, 1, 0}).value_or(CliffordAlgebra{});
    return kAlgebra;
}

template <QuaternionScalar S>
auto cga_infinity() -> Result<Element<S>> {
    return vector_of<S>({}, whole<S>(1), whole<S>(1));
}

template <QuaternionScalar S>
auto cga_sphere(const Triple<S>& c, const S& squared_radius) -> Result<Element<S>> {
    // origin + c + (c . c - r^2) / 2 infinity.
    S square = negated(squared_radius);
    for (const S& x : c) {
        square = plus(square, times(x, x));
    }
    return zip_results(over(plus(square, whole<S>(-1)), whole<S>(2)), over(plus(square, whole<S>(1)), whole<S>(2))).and_then([&](const auto& p) {
        return vector_of(c, std::get<0>(p), std::get<1>(p));
    });
}

template <QuaternionScalar S>
auto cga_point(const Triple<S>& x) -> Result<Element<S>> {
    return cga_sphere<S>(x, S{});
}

template <QuaternionScalar S>
auto cga_plane(const std::array<S, 4>& e) -> Result<Element<S>> {
    return vector_of<S>({e[0], e[1], e[2]}, negated(e[3]), negated(e[3]));
}

template <QuaternionScalar S>
auto cga_through(const std::vector<Element<S>>& points) -> Result<Element<S>> {
    const bool vectors = std::ranges::all_of(points, [](const Element<S>& p) { return p.algebra() == cga_algebra() && p.grades() == std::vector<std::size_t>{1}; });
    if (points.size() < 2 || points.size() > 4 || !vectors) {
        return make_error<Element<S>>(MathError::domain_error);
    }
    const double size = std::ranges::fold_left(points, 1.0, [](double m, const Element<S>& p) { return m * largest(p); });
    return try_fold(points | std::views::drop(1), points.front(), [](const Element<S>& product, const Element<S>& p) { return product.outer(p); }).and_then([&](const Element<S>& blade) {
        return largest(blade) <= 1e-14 * size ? make_error<Element<S>>(MathError::domain_error) : blade.dual();
    });
}

template <QuaternionScalar S>
auto cga_of_pga(const Element<S>& a) -> Result<Element<S>> {
    if (a.algebra() != pga_algebra()) {
        return make_error<Element<S>>(MathError::domain_error);
    }
    const S one = whole<S>(1);
    const S minus_one = whole<S>(-1);
    return zip_results(vector_of<S>({one, S{}, S{}}, S{}, S{}), vector_of<S>({S{}, one, S{}}, S{}, S{}), vector_of<S>({S{}, S{}, one}, S{}, S{}), vector_of<S>({}, minus_one, minus_one)).and_then([&](const auto& v) {
        const auto& [x, y, z, w] = v;
        return a.outermorphism({x, y, z, w});
    });
}

template <QuaternionScalar S>
auto cga_describe(const Element<S>& a) -> Result<CgaObject<S>> {
    const auto grades = a.grades();
    if (a.algebra() != cga_algebra() || grades.size() != 1 || grades.front() < 1 || grades.front() > 3) {
        return make_error<CgaObject<S>>(MathError::domain_error);
    }
    if constexpr (std::same_as<S, BigRational>) {
        if (!is_blade(a)) {
            return make_error<CgaObject<S>>(MathError::domain_error);
        }
    }
    return cga_infinity<S>().and_then([&](const Element<S>& infinity) {
        return infinity.left_contraction(a).and_then([&](const Element<S>& carrier) {
            return largest(carrier) <= (std::same_as<S, double> ? 1e-12 * largest(a) : 0.0) ? describe_flat(a, grades.front()) : describe_round(a, carrier, infinity, grades.front());
        });
    });
}

auto cga_points_of_pair(const Element<double>& pair) -> Result<std::array<Triple<double>, 2>> {
    return cga_describe(pair).and_then([](const CgaObject<double>& o) -> Result<std::array<Triple<double>, 2>> {
        const double length = std::hypot(o.direction[0], o.direction[1], o.direction[2]);
        if (o.kind != CgaKind::point_pair || o.squared_radius < 0.0 || length == 0.0) {
            return make_error<std::array<Triple<double>, 2>>(MathError::domain_error);
        }
        std::array<Triple<double>, 2> out{o.centre, o.centre};
        for (std::size_t i = 0; i < 3; ++i) {
            const double step = std::sqrt(o.squared_radius) * o.direction[i] / length;
            out[0][i] -= step;
            out[1][i] += step;
        }
        return out;
    });
}

auto cga_contains(const Element<BigRational>& object, const Triple<BigRational>& point) -> Result<bool> {
    return cga_describe(object).and_then([&](const CgaObject<BigRational>&) {
        return cga_point(point).and_then([&](const Element<BigRational>& p) { return p.left_contraction(object); }).transform(&Element<BigRational>::is_zero);
    });
}

template <QuaternionScalar S>
auto cga_dilator(const Triple<S>& centre, const S& factor) -> Result<Element<S>> {
    if (factor == S{}) {
        return make_error<Element<S>>(MathError::domain_error);
    }
    // (1 + s) + (1 - s) e45 takes infinity to s infinity and the origin to 1 / s of it, and is moved to the centre.
    const auto about_origin = Element<S>::from_terms(cga_algebra(), {{0U, plus(whole<S>(1), factor)}, {24U, plus(whole<S>(1), negated(factor))}});
    const auto shift = pga_translator(centre).and_then(cga_of_pga<S>);
    return zip_results(about_origin, shift, shift.and_then([](const Element<S>& t) { return t.reverse(); })).and_then([](const auto& p) {
        const auto& [w, t, back] = p;
        return t.multiply(w).and_then([&](const Element<S>& x) { return x.multiply(back); });
    });
}

template auto cga_infinity<double>() -> Result<Element<double>>;
template auto cga_infinity<BigRational>() -> Result<Element<BigRational>>;
template auto cga_point<double>(const Triple<double>&) -> Result<Element<double>>;
template auto cga_point<BigRational>(const Triple<BigRational>&) -> Result<Element<BigRational>>;
template auto cga_sphere<double>(const Triple<double>&, const double&) -> Result<Element<double>>;
template auto cga_sphere<BigRational>(const Triple<BigRational>&, const BigRational&) -> Result<Element<BigRational>>;
template auto cga_plane<double>(const std::array<double, 4>&) -> Result<Element<double>>;
template auto cga_plane<BigRational>(const std::array<BigRational, 4>&) -> Result<Element<BigRational>>;
template auto cga_through<double>(const std::vector<Element<double>>&) -> Result<Element<double>>;
template auto cga_through<BigRational>(const std::vector<Element<BigRational>>&) -> Result<Element<BigRational>>;
template auto cga_of_pga<double>(const Element<double>&) -> Result<Element<double>>;
template auto cga_of_pga<BigRational>(const Element<BigRational>&) -> Result<Element<BigRational>>;
template auto cga_describe<double>(const Element<double>&) -> Result<CgaObject<double>>;
template auto cga_describe<BigRational>(const Element<BigRational>&) -> Result<CgaObject<BigRational>>;
template auto cga_dilator<double>(const Triple<double>&, const double&) -> Result<Element<double>>;
template auto cga_dilator<BigRational>(const Triple<BigRational>&, const BigRational&) -> Result<Element<BigRational>>;

}  // namespace nimblecas
