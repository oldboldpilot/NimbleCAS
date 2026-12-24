// Curves and surfaces: the classical formulas over Expr, and their values at a point.
// @author Olumuyiwa Oluwasanmi

module nimblecas.diffgeom;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.tensor;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.quadrature;

namespace nimblecas {
namespace {

using Vector = std::vector<Expr>;

[[nodiscard]] auto fail(MathError e) -> std::unexpected<MathError> { return std::unexpected{e}; }

[[nodiscard]] auto integer(std::int64_t v) -> Expr { return Expr::integer(v); }
[[nodiscard]] auto times(std::initializer_list<Expr> factors) -> Expr {
    return Expr::product(Vector(factors));
}
[[nodiscard]] auto plus(std::initializer_list<Expr> terms) -> Expr {
    return Expr::sum(Vector(terms));
}
[[nodiscard]] auto minus(const Expr& a, const Expr& b) -> Expr {
    return plus({a, times({integer(-1), b})});
}
[[nodiscard]] auto power(const Expr& base, std::int64_t num, std::int64_t den = 1) -> Expr {
    return Expr::power(base, den == 1 ? integer(num) : *Expr::rational(num, den));
}

[[nodiscard]] auto tidy_all(Vector v) -> Result<Vector> {
    for (Expr& e : v) {
        auto t = tidy(e);
        if (!t) {
            return fail(t.error());
        }
        e = std::move(*t);
    }
    return v;
}

[[nodiscard]] auto derivative(const Vector& v, std::string_view x) -> Result<Vector> {
    Vector out;
    for (const Expr& e : v) {
        auto d = differentiate(e, x);
        if (!d) {
            return fail(d.error());
        }
        out.push_back(std::move(*d));
    }
    return out;
}

[[nodiscard]] auto dot(const Vector& a, const Vector& b) -> Expr {
    Vector terms;
    for (const auto& [x, y] : std::views::zip(a, b)) {
        terms.push_back(times({x, y}));
    }
    return Expr::sum(std::move(terms));
}

[[nodiscard]] auto cross(const Vector& a, const Vector& b) -> Vector {
    return {minus(times({a.at(1), b.at(2)}), times({a.at(2), b.at(1)})),
            minus(times({a.at(2), b.at(0)}), times({a.at(0), b.at(2)})),
            minus(times({a.at(0), b.at(1)}), times({a.at(1), b.at(0)}))};
}

[[nodiscard]] auto scaled(const Expr& factor, const Vector& v) -> Vector {
    Vector out;
    for (const Expr& e : v) {
        out.push_back(times({factor, e}));
    }
    return out;
}

[[nodiscard]] auto moved(const Vector& origin, const Vector& step) -> Vector {
    Vector out;
    for (const auto& [a, b] : std::views::zip(origin, step)) {
        out.push_back(plus({a, b}));
    }
    return out;
}

// domain_error when e is proved to vanish identically.
[[nodiscard]] auto require_nonzero(const Expr& e) -> Result<bool> {
    const auto p = prove_zero(e);
    if (!p) {
        return fail(p.error());
    }
    if (*p == Proof::yes) {
        return fail(MathError::domain_error);
    }
    return true;
}

// --- Curves --------------------------------------------------------------------

struct Jet {
    Vector d1;
    Vector d2;
    Expr speed_squared;
};

[[nodiscard]] auto jet(const ParametricCurve& c, std::size_t dimension = 0) -> Result<Jet> {
    const std::size_t n = c.components.size();
    if ((n != 2 && n != 3) || c.parameter.empty() || (dimension != 0 && n != dimension)) {
        return fail(MathError::domain_error);
    }
    const auto d1 = derivative(c.components, c.parameter);
    if (!d1) {
        return fail(d1.error());
    }
    const auto d2 = derivative(*d1, c.parameter);
    if (!d2) {
        return fail(d2.error());
    }
    const auto s2 = tidy(dot(*d1, *d1));
    if (!s2) {
        return fail(s2.error());
    }
    if (auto ok = require_nonzero(*s2); !ok) {
        return fail(ok.error());
    }
    return Jet{*d1, *d2, *s2};
}

// x'y'' - y'x''
[[nodiscard]] auto plane_cross(const Jet& j) -> Result<Expr> {
    return tidy(minus(times({j.d1.at(0), j.d2.at(1)}), times({j.d1.at(1), j.d2.at(0)})));
}

struct Bend {
    Vector cross;        // r' x r''
    Expr cross_squared;  // |r' x r''|^2, proved nonzero unless allowed
};

[[nodiscard]] auto bend(const Jet& j) -> Result<Bend> {
    auto c = tidy_all(cross(j.d1, j.d2));
    if (!c) {
        return fail(c.error());
    }
    const auto size = tidy(dot(*c, *c));
    if (!size) {
        return fail(size.error());
    }
    if (auto ok = require_nonzero(*size); !ok) {
        return fail(ok.error());
    }
    return Bend{std::move(*c), *size};
}

// --- Surfaces ------------------------------------------------------------------

struct Patch {
    Vector ru;
    Vector rv;
    Vector normal;  // r_u x r_v, not normalised
    Expr e;
    Expr f;
    Expr g;
    Expr area_squared;  // EG - F^2
};

[[nodiscard]] auto patch(const ParametricSurface& s) -> Result<Patch> {
    if (s.components.size() != 3 || s.u.empty() || s.v.empty() || s.u == s.v) {
        return fail(MathError::domain_error);
    }
    const auto ru = derivative(s.components, s.u);
    const auto rv = derivative(s.components, s.v);
    if (!ru || !rv) {
        return fail(!ru ? ru.error() : rv.error());
    }
    const auto e = tidy(dot(*ru, *ru));
    const auto f = tidy(dot(*ru, *rv));
    const auto g = tidy(dot(*rv, *rv));
    const auto normal = tidy_all(cross(*ru, *rv));
    if (!e || !f || !g || !normal) {
        return fail(MathError::overflow);
    }
    const auto w2 = tidy(minus(times({*e, *g}), times({*f, *f})));
    if (!w2) {
        return fail(w2.error());
    }
    if (auto ok = require_nonzero(*w2); !ok) {
        return fail(ok.error());
    }
    return Patch{*ru, *rv, *normal, *e, *f, *g, *w2};
}

// r_uu . n, r_uv . n, r_vv . n with the normal not normalised.
[[nodiscard]] auto raw_second(const ParametricSurface& s, const Patch& p) -> Result<SecondForm> {
    const auto ruu = derivative(p.ru, s.u);
    const auto ruv = derivative(p.ru, s.v);
    const auto rvv = derivative(p.rv, s.v);
    if (!ruu || !ruv || !rvv) {
        return fail(MathError::overflow);
    }
    const auto l = tidy(dot(*ruu, p.normal));
    const auto m = tidy(dot(*ruv, p.normal));
    const auto n = tidy(dot(*rvv, p.normal));
    if (!l || !m || !n) {
        return fail(MathError::overflow);
    }
    return SecondForm{*l, *m, *n};
}

[[nodiscard]] auto mean_numerator(const Patch& p, const SecondForm& b) -> Expr {
    return plus({times({p.e, b.n}), times({integer(-2), p.f, b.m}), times({p.g, b.l})});
}

[[nodiscard]] auto check_curve_in_surface(const ParametricSurface& s, const SurfaceCurve& c)
    -> bool {
    return !c.parameter.empty() && c.parameter != s.u && c.parameter != s.v;
}

// --- Values at a point ---------------------------------------------------------

// Values of v and, in `radius`, the largest error bound among them.
[[nodiscard]] auto values(const Vector& v, const Bindings& at, double& radius)
    -> Result<std::vector<double>> {
    std::vector<double> out;
    for (const Expr& e : v) {
        const auto x = enclose(e, at);
        if (!x) {
            return fail(x.error());
        }
        radius = std::max(radius, x->radius);
        out.push_back(x->value);
    }
    return out;
}

[[nodiscard]] auto inner(const std::vector<double>& a, const std::vector<double>& b) -> double {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}

[[nodiscard]] auto outer_product(const std::vector<double>& a, const std::vector<double>& b)
    -> std::vector<double> {
    return {a.at(1) * b.at(2) - a.at(2) * b.at(1), a.at(2) * b.at(0) - a.at(0) * b.at(2),
            a.at(0) * b.at(1) - a.at(1) * b.at(0)};
}

// Whether a vector with these components and error bound is certainly not zero.
[[nodiscard]] auto certainly_nonzero(const std::vector<double>& v, double radius) -> bool {
    return std::ranges::any_of(v, [&](double x) { return std::abs(x) > 4.0 * radius; });
}

[[nodiscard]] auto all_finite(std::initializer_list<double> values_to_check) -> bool {
    return std::ranges::all_of(values_to_check, [](double x) { return std::isfinite(x); });
}

}  // namespace

auto speed(const ParametricCurve& c) -> Result<Expr> {
    const auto j = jet(c);
    if (!j) {
        return fail(j.error());
    }
    return tidy(power(j->speed_squared, 1, 2));
}

auto unit_tangent(const ParametricCurve& c) -> Result<Vector> {
    const auto j = jet(c);
    if (!j) {
        return fail(j.error());
    }
    return tidy_all(scaled(power(j->speed_squared, -1, 2), j->d1));
}

auto curvature(const ParametricCurve& c) -> Result<Expr> {
    const auto j = jet(c);
    if (!j) {
        return fail(j.error());
    }
    if (c.components.size() == 2) {
        const auto turn = plane_cross(*j);
        if (!turn) {
            return turn;
        }
        return tidy(times({Expr::apply("abs", {*turn}), power(j->speed_squared, -3, 2)}));
    }
    const auto turn = tidy_all(cross(j->d1, j->d2));
    if (!turn) {
        return fail(turn.error());
    }
    const auto size = tidy(dot(*turn, *turn));
    if (!size) {
        return size;
    }
    return tidy(times({power(*size, 1, 2), power(j->speed_squared, -3, 2)}));
}

auto signed_curvature(const ParametricCurve& c) -> Result<Expr> {
    const auto j = jet(c, 2);
    if (!j) {
        return fail(j.error());
    }
    const auto turn = plane_cross(*j);
    if (!turn) {
        return turn;
    }
    return tidy(times({*turn, power(j->speed_squared, -3, 2)}));
}

auto principal_normal(const ParametricCurve& c) -> Result<Vector> {
    const auto j = jet(c);
    if (!j) {
        return fail(j.error());
    }
    if (c.components.size() == 2) {
        const auto turn = plane_cross(*j);
        if (!turn) {
            return fail(turn.error());
        }
        if (auto ok = require_nonzero(*turn); !ok) {
            return fail(ok.error());
        }
        const Expr side = times({*turn, power(Expr::apply("abs", {*turn}), -1),
                                 power(j->speed_squared, -1, 2)});
        return tidy_all(scaled(side, {times({integer(-1), j->d1.at(1)}), j->d1.at(0)}));
    }
    const auto b = bend(*j);
    if (!b) {
        return fail(b.error());
    }
    const Expr norm = times({power(b->cross_squared, -1, 2), power(j->speed_squared, -1, 2)});
    return tidy_all(scaled(norm, cross(b->cross, j->d1)));
}

auto binormal(const ParametricCurve& c) -> Result<Vector> {
    const auto j = jet(c, 3);
    if (!j) {
        return fail(j.error());
    }
    const auto b = bend(*j);
    if (!b) {
        return fail(b.error());
    }
    return tidy_all(scaled(power(b->cross_squared, -1, 2), b->cross));
}

auto torsion(const ParametricCurve& c) -> Result<Expr> {
    const auto j = jet(c, 3);
    if (!j) {
        return fail(j.error());
    }
    const auto b = bend(*j);
    if (!b) {
        return fail(b.error());
    }
    const auto d3 = derivative(j->d2, c.parameter);
    if (!d3) {
        return fail(d3.error());
    }
    return tidy(times({dot(b->cross, *d3), power(b->cross_squared, -1)}));
}

auto osculating_circle(const ParametricCurve& c) -> Result<OsculatingCircle> {
    const auto j = jet(c);
    if (!j) {
        return fail(j.error());
    }
    Vector centre;
    Expr radius = integer(0);
    if (c.components.size() == 2) {
        const auto turn = plane_cross(*j);
        if (!turn) {
            return fail(turn.error());
        }
        if (auto ok = require_nonzero(*turn); !ok) {
            return fail(ok.error());
        }
        const Expr factor = times({j->speed_squared, power(*turn, -1)});
        centre = moved(c.components,
                       scaled(factor, {times({integer(-1), j->d1.at(1)}), j->d1.at(0)}));
        radius = times({power(j->speed_squared, 3, 2), power(Expr::apply("abs", {*turn}), -1)});
    } else {
        const auto b = bend(*j);
        if (!b) {
            return fail(b.error());
        }
        const Expr factor = times({j->speed_squared, power(b->cross_squared, -1)});
        centre = moved(c.components, scaled(factor, cross(b->cross, j->d1)));
        radius = times({power(j->speed_squared, 3, 2), power(b->cross_squared, -1, 2)});
    }
    auto tidied = tidy_all(std::move(centre));
    const auto size = tidy(radius);
    if (!tidied || !size) {
        return fail(!tidied ? tidied.error() : size.error());
    }
    return OsculatingCircle{std::move(*tidied), *size};
}

auto evolute(const ParametricCurve& c) -> Result<Vector> {
    if (c.components.size() != 2) {
        return fail(MathError::domain_error);
    }
    auto circle = osculating_circle(c);
    if (!circle) {
        return fail(circle.error());
    }
    return std::move(circle->centre);
}

auto arc_length(const ParametricCurve& c, double a, double b, const Bindings& parameters)
    -> Result<QuadratureResult> {
    const auto ds = speed(c);
    if (!ds) {
        return fail(ds.error());
    }
    Bindings at = parameters;
    bool failed = false;
    const Integrand integrand = [&](double t) {
        at.insert_or_assign(c.parameter, t);
        const auto v = eval_double(*ds, at);
        failed = failed || !v;
        return v ? *v : 0.0;
    };
    auto result = integrate_adaptive(integrand, a, b);
    if (failed) {
        return fail(MathError::domain_error);
    }
    return result;
}

auto curve_at(const ParametricCurve& c, double t, const Bindings& parameters)
    -> Result<CurvePoint> {
    const auto j = jet(c);
    if (!j) {
        return fail(j.error());
    }
    Bindings at = parameters;
    at.insert_or_assign(c.parameter, t);
    double position_radius = 0.0;
    double r1 = 0.0;
    double r2 = 0.0;
    double r3 = 0.0;
    auto position = values(c.components, at, position_radius);
    auto d1 = values(j->d1, at, r1);
    auto d2 = values(j->d2, at, r2);
    const auto third = derivative(j->d2, c.parameter);
    if (!third) {
        return fail(third.error());
    }
    auto d3 = values(*third, at, r3);
    if (!position || !d1 || !d2 || !d3 || !certainly_nonzero(*d1, r1)) {
        return fail(MathError::domain_error);
    }
    const bool plane = c.components.size() == 2;
    if (plane) {
        d1->push_back(0.0);
        d2->push_back(0.0);
        d3->push_back(0.0);
    }
    const double v = std::sqrt(inner(*d1, *d1));
    const auto turn = outer_product(*d1, *d2);
    const double area = std::sqrt(inner(turn, turn));
    const double kappa = area / (v * v * v);
    std::optional<double> tau;
    const double noise = r1 * std::sqrt(inner(*d2, *d2)) + r2 * v;
    if (!plane && certainly_nonzero(turn, noise + 1e-15 * v * std::sqrt(inner(*d2, *d2)))) {
        tau = inner(turn, *d3) / (area * area);
        if (!std::isfinite(*tau)) {
            return fail(MathError::domain_error);
        }
    }
    if (!all_finite({v, kappa})) {
        return fail(MathError::domain_error);
    }
    d1->resize(c.components.size());
    for (double& x : *d1) {
        x /= v;
    }
    return CurvePoint{std::move(*position), std::move(*d1), v, kappa, tau};
}

auto unit_normal(const ParametricSurface& s) -> Result<Vector> {
    const auto p = patch(s);
    if (!p) {
        return fail(p.error());
    }
    return tidy_all(scaled(power(p->area_squared, -1, 2), p->normal));
}

auto first_form(const ParametricSurface& s) -> Result<FirstForm> {
    const auto p = patch(s);
    if (!p) {
        return fail(p.error());
    }
    return FirstForm{p->e, p->f, p->g};
}

auto induced_metric(const ParametricSurface& s) -> Result<Metric> {
    const auto p = patch(s);
    if (!p) {
        return fail(p.error());
    }
    return make_metric({s.u, s.v}, {{p->e, p->f}, {p->f, p->g}});
}

auto second_form(const ParametricSurface& s) -> Result<SecondForm> {
    const auto p = patch(s);
    if (!p) {
        return fail(p.error());
    }
    const auto raw = raw_second(s, *p);
    if (!raw) {
        return fail(raw.error());
    }
    const Expr unit = power(p->area_squared, -1, 2);
    const auto l = tidy(times({raw->l, unit}));
    const auto m = tidy(times({raw->m, unit}));
    const auto n = tidy(times({raw->n, unit}));
    if (!l || !m || !n) {
        return fail(MathError::overflow);
    }
    return SecondForm{*l, *m, *n};
}

auto area_element(const ParametricSurface& s) -> Result<Expr> {
    const auto p = patch(s);
    if (!p) {
        return fail(p.error());
    }
    return tidy(power(p->area_squared, 1, 2));
}

auto shape_operator(const ParametricSurface& s) -> Result<ExprMatrix> {
    const auto p = patch(s);
    if (!p) {
        return fail(p.error());
    }
    const auto b = second_form(s);
    if (!b) {
        return fail(b.error());
    }
    const Expr over = power(p->area_squared, -1);
    const auto entry = [&](const Expr& a, const Expr& x, const Expr& c, const Expr& y) {
        return tidy(times({over, minus(times({a, x}), times({c, y}))}));
    };
    const auto a11 = entry(p->g, b->l, p->f, b->m);
    const auto a12 = entry(p->g, b->m, p->f, b->n);
    const auto a21 = entry(p->e, b->m, p->f, b->l);
    const auto a22 = entry(p->e, b->n, p->f, b->m);
    if (!a11 || !a12 || !a21 || !a22) {
        return fail(MathError::overflow);
    }
    return ExprMatrix{{*a11, *a12}, {*a21, *a22}};
}

auto gaussian_curvature(const ParametricSurface& s) -> Result<Expr> {
    const auto p = patch(s);
    if (!p) {
        return fail(p.error());
    }
    const auto b = raw_second(s, *p);
    if (!b) {
        return fail(b.error());
    }
    return tidy(times({minus(times({b->l, b->n}), times({b->m, b->m})),
                       power(p->area_squared, -2)}));
}

auto mean_curvature(const ParametricSurface& s) -> Result<Expr> {
    const auto p = patch(s);
    if (!p) {
        return fail(p.error());
    }
    const auto b = raw_second(s, *p);
    if (!b) {
        return fail(b.error());
    }
    return tidy(times({*Expr::rational(1, 2), mean_numerator(*p, *b),
                       power(p->area_squared, -3, 2)}));
}

auto principal_curvatures(const ParametricSurface& s) -> Result<Vector> {
    const auto k = gaussian_curvature(s);
    const auto h = mean_curvature(s);
    if (!k || !h) {
        return fail(!k ? k.error() : h.error());
    }
    const auto discriminant = tidy(minus(times({*h, *h}), *k));
    if (!discriminant) {
        return fail(discriminant.error());
    }
    const Expr root = *discriminant == integer(0) ? integer(0) : power(*discriminant, 1, 2);
    return tidy_all({plus({*h, root}), minus(*h, root)});
}

auto theorema_egregium(const ParametricSurface& s) -> Result<Proof> {
    const auto metric = induced_metric(s);
    const auto k = gaussian_curvature(s);
    if (!metric || !k) {
        return fail(!metric ? metric.error() : k.error());
    }
    const auto scalar = scalar_curvature(*metric);
    if (!scalar) {
        return fail(scalar.error());
    }
    return prove_zero(minus(*k, times({*Expr::rational(1, 2), *scalar})));
}

auto codazzi_residuals(const ParametricSurface& s) -> Result<Vector> {
    const auto metric = induced_metric(s);
    const auto b = second_form(s);
    if (!metric || !b) {
        return fail(!metric ? metric.error() : b.error());
    }
    const auto gamma = christoffel_symbols(*metric);
    if (!gamma) {
        return fail(gamma.error());
    }
    const auto g = [&](std::size_t k, std::size_t i, std::size_t j) {
        return gamma->components().at(k * 4 + i * 2 + j);
    };
    const auto lv = differentiate(b->l, s.v);
    const auto mu = differentiate(b->m, s.u);
    const auto mv = differentiate(b->m, s.v);
    const auto nu = differentiate(b->n, s.u);
    if (!lv || !mu || !mv || !nu) {
        return fail(MathError::overflow);
    }
    const auto right = [&](std::size_t i) {
        // L Gamma^u_i1 + M (Gamma^v_i1 - Gamma^u_i0) - N Gamma^v_i0, with i = 0 and i = 1.
        return plus({times({b->l, g(0, i, 1)}),
                     times({b->m, minus(g(1, i, 1), g(0, i, 0))}),
                     times({integer(-1), b->n, g(1, i, 0)})});
    };
    return tidy_all({minus(minus(*lv, *mu), right(0)), minus(minus(*mv, *nu), right(1))});
}

auto is_minimal(const ParametricSurface& s) -> Result<Proof> {
    const auto p = patch(s);
    if (!p) {
        return fail(p.error());
    }
    const auto b = raw_second(s, *p);
    if (!b) {
        return fail(b.error());
    }
    return prove_zero(mean_numerator(*p, *b));
}

auto geodesic_equations(const ParametricSurface& s, const SurfaceCurve& c) -> Result<Vector> {
    if (!check_curve_in_surface(s, c)) {
        return fail(MathError::domain_error);
    }
    const auto metric = induced_metric(s);
    if (!metric) {
        return fail(metric.error());
    }
    const auto du = differentiate(c.u, c.parameter);
    const auto dv = differentiate(c.v, c.parameter);
    if (!du || !dv) {
        return fail(MathError::overflow);
    }
    // The velocity of a geodesic is parallel along it.
    return parallel_transport(*metric, {c.parameter, {c.u, c.v}, {*du, *dv}});
}

auto geodesic_curvature(const ParametricSurface& s, const SurfaceCurve& c) -> Result<Expr> {
    if (!check_curve_in_surface(s, c)) {
        return fail(MathError::domain_error);
    }
    const auto normal = unit_normal(s);
    if (!normal) {
        return fail(normal.error());
    }
    const std::array<std::pair<std::string, Expr>, 2> along{{{s.u, c.u}, {s.v, c.v}}};
    ParametricCurve image{c.parameter, {}};
    Vector n;
    for (const Expr& e : s.components) {
        image.components.push_back(substitute_symbols(e, along));
    }
    for (const Expr& e : *normal) {
        n.push_back(substitute_symbols(e, along));
    }
    const auto j = jet(image);
    if (!j) {
        return fail(j.error());
    }
    return tidy(times({dot(n, cross(j->d1, j->d2)), power(j->speed_squared, -3, 2)}));
}

auto surface_of_revolution(const Expr& radius, const Expr& height, std::string profile_parameter,
                           std::string angle_parameter) -> Result<ParametricSurface> {
    const Expr angle = Expr::symbol(angle_parameter);
    if (profile_parameter.empty() || angle_parameter.empty() ||
        profile_parameter == angle_parameter || !free_of(radius, angle) ||
        !free_of(height, angle)) {
        return fail(MathError::domain_error);
    }
    return ParametricSurface{std::move(profile_parameter),
                             std::move(angle_parameter),
                             {times({radius, Expr::apply("cos", {angle})}),
                              times({radius, Expr::apply("sin", {angle})}), height}};
}

auto surface_at(const ParametricSurface& s, double u, double v, const Bindings& parameters)
    -> Result<SurfacePoint> {
    if (s.components.size() != 3 || s.u.empty() || s.v.empty() || s.u == s.v) {
        return fail(MathError::domain_error);
    }
    const auto ru = derivative(s.components, s.u);
    const auto rv = derivative(s.components, s.v);
    if (!ru || !rv) {
        return fail(!ru ? ru.error() : rv.error());
    }
    const auto ruu = derivative(*ru, s.u);
    const auto ruv = derivative(*ru, s.v);
    const auto rvv = derivative(*rv, s.v);
    if (!ruu || !ruv || !rvv) {
        return fail(MathError::overflow);
    }
    Bindings at = parameters;
    at.insert_or_assign(s.u, u);
    at.insert_or_assign(s.v, v);
    double ignored = 0.0;
    double first_radius = 0.0;
    auto position = values(s.components, at, ignored);
    const auto a = values(*ru, at, first_radius);
    const auto b = values(*rv, at, first_radius);
    const auto aa = values(*ruu, at, ignored);
    const auto ab = values(*ruv, at, ignored);
    const auto bb = values(*rvv, at, ignored);
    if (!position || !a || !b || !aa || !ab || !bb) {
        return fail(MathError::domain_error);
    }
    auto normal = outer_product(*a, *b);
    const double size_a = std::sqrt(inner(*a, *a));
    const double size_b = std::sqrt(inner(*b, *b));
    const double noise = (first_radius + 1e-15 * std::max(size_a, size_b)) * (size_a + size_b);
    if (!certainly_nonzero(normal, noise)) {
        return fail(MathError::domain_error);
    }
    const double w = std::sqrt(inner(normal, normal));
    for (double& x : normal) {
        x /= w;
    }
    const double e = inner(*a, *a);
    const double f = inner(*a, *b);
    const double g = inner(*b, *b);
    const double l = inner(*aa, normal);
    const double m = inner(*ab, normal);
    const double n = inner(*bb, normal);
    const double gaussian = (l * n - m * m) / (w * w);
    const double mean = (e * n - 2.0 * f * m + g * l) / (2.0 * w * w);
    const double root = std::sqrt(std::max(mean * mean - gaussian, 0.0));
    if (!all_finite({e, f, g, l, m, n, gaussian, mean, root})) {
        return fail(MathError::domain_error);
    }
    return SurfacePoint{std::move(*position), std::move(normal), e, f,
                        g, l, m, n, gaussian, mean, mean + root, mean - root};
}

}  // namespace nimblecas
