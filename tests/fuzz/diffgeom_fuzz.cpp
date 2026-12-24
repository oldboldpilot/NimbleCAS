// Fuzz tests for nimblecas.diffgeom (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Laws: invariance under rigid motions and reparametrizations, the Frenet equations, Gauss's
// theorem and the Codazzi equations, and agreement of the symbolic formulas with the values
// at a point, all at drawn regular points.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.tensor;
import nimblecas.tensor_algebra;
import nimblecas.tensor_algebra.zero;
import nimblecas.diffgeom;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto sym(std::string n) -> Expr { return Expr::symbol(std::move(n)); }
auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }
auto fn(std::string name, const Expr& a) -> Expr { return Expr::apply(std::move(name), {a}); }
auto mul(std::vector<Expr> f) -> Expr { return Expr::product(std::move(f)); }
auto plus(std::vector<Expr> t) -> Expr { return Expr::sum(std::move(t)); }
auto pow(const Expr& b, std::int64_t n) -> Expr { return Expr::power(b, num(n)); }
auto neg(const Expr& a) -> Expr { return mul({num(-1), a}); }

// --- Drawn cases ----------------------------------------------------------------

struct CurveCase {
    std::uint64_t family;
    std::int64_t a;
    std::int64_t b;
    double t;

    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{{{}, {}, {}, {}}}", family, a, b, fuzz::show(t));
    }
    [[nodiscard]] auto curve(const Expr& s) const -> ParametricCurve {
        const Expr p = num(a);
        const Expr q = num(b);
        switch (family % 6) {
            case 0: return {"t", {mul({p, fn("cos", s)}), mul({p, fn("sin", s)}), mul({q, s})}};
            case 1: return {"t", {s, mul({p, pow(s, 2)}), mul({q, pow(s, 3)})}};
            case 2: return {"t", {fn("cos", s), fn("sin", s), mul({p, pow(s, 2)})}};
            case 3: return {"t", {s, mul({p, pow(s, 2)})}};
            case 4: return {"t", {mul({p, fn("cos", s)}), mul({q, fn("sin", s)})}};
            default: return {"t", {mul({p, s}), fn("exp", s)}};
        }
    }
    [[nodiscard]] auto curve() const -> ParametricCurve { return curve(sym("t")); }
};

auto curves(std::uint64_t first, std::uint64_t count) -> fuzz::Domain<CurveCase> {
    return {.draw = [=](fuzz::Source& s) {
        return CurveCase{first + s.below(count), static_cast<std::int64_t>(1 + s.below(3)),
                         static_cast<std::int64_t>(1 + s.below(3)), 0.2 + 1.1 * s.unit()};
    }};
}

struct SurfaceCase {
    std::uint64_t family;
    std::int64_t a;
    double u;
    double v;

    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{{{}, {}, {}, {}}}", family, a, fuzz::show(u), fuzz::show(v));
    }
    [[nodiscard]] auto surface(const Expr& p, const Expr& q) const -> ParametricSurface {
        const Expr k = num(a);
        const Expr rho = plus({num(a + 1), fn("cos", p)});
        switch (family % 7) {
            case 0:  // sphere
                return {"u", "v", {mul({k, fn("sin", p), fn("cos", q)}),
                                   mul({k, fn("sin", p), fn("sin", q)}), mul({k, fn("cos", p)})}};
            case 1:  // torus
                return {"u", "v", {mul({rho, fn("cos", q)}), mul({rho, fn("sin", q)}), fn("sin", p)}};
            case 2:  // catenoid
                return {"u", "v", {mul({fn("cosh", p), fn("cos", q)}),
                                   mul({fn("cosh", p), fn("sin", q)}), p}};
            case 3:  // helicoid
                return {"u", "v", {mul({q, fn("cos", p)}), mul({q, fn("sin", p)}), mul({k, p})}};
            case 4:  // saddle
                return {"u", "v", {p, q, mul({k, p, q})}};
            case 5:  // paraboloid
                return {"u", "v", {p, q, plus({pow(p, 2), mul({k, pow(q, 2)})})}};
            default:  // cylinder over a parabola
                return {"u", "v", {p, mul({k, pow(p, 2)}), q}};
        }
    }
    [[nodiscard]] auto surface() const -> ParametricSurface { return surface(sym("u"), sym("v")); }
    [[nodiscard]] auto at() const -> Bindings { return {{"u", u}, {"v", v}}; }
};

auto surfaces() -> fuzz::Domain<SurfaceCase> {
    return {.draw = [](fuzz::Source& s) {
        return SurfaceCase{s.below(7), static_cast<std::int64_t>(1 + s.below(3)),
                           0.3 + 1.0 * s.unit(), 0.3 + 1.0 * s.unit()};
    }};
}

// A rigid motion: rotations by the angle of cosine 3/5 in two planes, then a shift.
struct Motion {
    std::uint64_t turns;
    std::int64_t shift;

    [[nodiscard]] auto to_string() const -> std::string {
        return std::format("{{{}, {}}}", turns, shift);
    }
    [[nodiscard]] auto apply(std::vector<Expr> x) const -> std::vector<Expr> {
        const bool space = x.size() == 3;
        for (std::uint64_t k = 0; k < 1 + turns % 3; ++k) {
            const std::size_t i = space ? (turns + k) % 3 : 0;
            const std::size_t j = space ? (i + 1) % 3 : 1;
            const Expr a = x.at(i);
            const Expr b = x.at(j);
            x.at(i) = plus({mul({ratio(3, 5), a}), mul({ratio(-4, 5), b})});
            x.at(j) = plus({mul({ratio(4, 5), a}), mul({ratio(3, 5), b})});
        }
        x.at(0) = plus({x.at(0), num(shift)});
        return x;
    }
};

auto motions() -> fuzz::Domain<Motion> {
    return {.draw = [](fuzz::Source& s) {
        return Motion{s.below(9), static_cast<std::int64_t>(s.below(7)) - 3};
    }};
}

// Components in x and y: one elementary function or small power of a linear form, or a power with a variable exponent, scaled and
// shifted.
auto components_of() -> fuzz::Domain<Expr> {
    return {.draw = [](fuzz::Source& s) {
        const auto small = [&] { return num(static_cast<std::int64_t>(s.below(7)) - 3); };
        const Expr variable = sym(s.chance(0.7) ? "x" : "y");
        const Expr line = plus({mul({small(), variable}), small()});
        Expr core = line;
        switch (s.below(9)) {
            case 0: core = fn("sin", line); break;
            case 1: core = fn("cos", line); break;
            case 2: core = fn("exp", line); break;
            case 3: core = fn("ln", line); break;
            case 4: core = fn("sqrt", line); break;
            case 5: core = pow(line, static_cast<std::int64_t>(s.below(6)) - 2); break;
            case 6: core = small(); break;
            case 7: core = Expr::power(plus({pow(variable, 2), num(1)}), line); break;
            default: break;
        }
        return s.chance(0.3) ? plus({mul({small(), core}), variable}) : core;
    }};
}

// --- Numeric comparison -----------------------------------------------------------

auto near(double a, double b, std::string_view what, double scale = 1.0) -> fuzz::Verdict {
    if (std::abs(a - b) <= 1e-7 * std::max({1.0, scale, std::abs(a), std::abs(b)})) {
        return fuzz::pass();
    }
    return std::format("{}: {} against {}", what, a, b);
}

auto first_of(std::initializer_list<fuzz::Verdict> verdicts) -> fuzz::Verdict {
    for (const auto& v : verdicts) {
        if (v) {
            return v;
        }
    }
    return fuzz::pass();
}

auto value(const Expr& e, const Bindings& at) -> double {
    return eval_double(e, at).value_or(std::numeric_limits<double>::quiet_NaN());
}

auto numbers(const Result<std::vector<Expr>>& es, const Bindings& at) -> std::vector<double> {
    std::vector<double> out(3, 0.0);
    if (!es) {
        out.at(0) = std::numeric_limits<double>::quiet_NaN();
        return out;
    }
    for (std::size_t i = 0; i < es->size(); ++i) {
        out.at(i) = value(es->at(i), at);
    }
    return out;
}

auto inner(const std::vector<double>& a, const std::vector<double>& b) -> double {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}

// --- Curve laws ---------------------------------------------------------------------

auto curve_invariance(const CurveCase& c, const Motion& m) -> fuzz::Verdict {
    const auto curve = c.curve();
    const auto here = curve_at(curve, c.t);
    const auto there = curve_at({"t", m.apply(curve.components)}, c.t);
    // s -> 2 s + 1 and s -> -s: the same points, met at other speeds.
    const auto faster = curve_at(c.curve(plus({mul({num(2), sym("t")}), num(1)})), (c.t - 1.0) / 2.0);
    const auto backwards = curve_at(c.curve(neg(sym("t"))), -c.t);
    if (!here || !there || !faster || !backwards) {
        return "a regular point was refused";
    }
    const auto torsion_of = [](const CurvePoint& p) { return p.torsion.value_or(0.0); };
    return first_of({near(there->curvature, here->curvature, "kappa after a motion"),
                     near(there->speed, here->speed, "speed after a motion"),
                     near(torsion_of(*there), torsion_of(*here), "tau after a motion"),
                     near(faster->curvature, here->curvature, "kappa at twice the speed"),
                     near(torsion_of(*faster), torsion_of(*here), "tau at twice the speed"),
                     near(faster->speed, 2.0 * here->speed, "twice the speed"),
                     near(backwards->curvature, here->curvature, "kappa backwards"),
                     near(torsion_of(*backwards), torsion_of(*here), "tau backwards")});
}

auto curve_formulas_match_points(const CurveCase& c) -> fuzz::Verdict {
    const auto curve = c.curve();
    const Bindings at{{"t", c.t}};
    const auto p = curve_at(curve, c.t);
    const auto k = curvature(curve);
    const auto v = speed(curve);
    if (!p || !k || !v) {
        return "refused";
    }
    fuzz::Verdict plane_or_space = fuzz::pass();
    if (curve.components.size() == 3) {
        const auto tau = torsion(curve);
        if (!tau || !p->torsion) {
            return "no torsion";
        }
        plane_or_space = near(value(*tau, at), *p->torsion, "torsion");
    } else {
        const auto signed_value = signed_curvature(curve);
        if (!signed_value) {
            return "no signed curvature";
        }
        plane_or_space = near(std::abs(value(*signed_value, at)), p->curvature, "signed curvature");
    }
    return first_of({near(value(*k, at), p->curvature, "curvature"),
                     near(value(*v, at), p->speed, "speed"), plane_or_space});
}

// T' = v k N and B' = -v tau N, with T, N, B orthonormal and right handed.
auto frenet_equations(const CurveCase& c) -> fuzz::Verdict {
    const auto curve = c.curve();
    const Bindings at{{"t", c.t}};
    const auto p = curve_at(curve, c.t);
    const auto t = unit_tangent(curve);
    const auto n = principal_normal(curve);
    const auto b = binormal(curve);
    if (!p || !p->torsion || !t || !n || !b) {
        return "refused";
    }
    const auto derive = [&](const std::vector<Expr>& v) {
        std::vector<double> out;
        for (const Expr& e : v) {
            const auto d = differentiate(e, "t");
            out.push_back(d ? value(*d, at) : std::numeric_limits<double>::quiet_NaN());
        }
        return out;
    };
    const auto tn = numbers(t, at);
    const auto nn = numbers(n, at);
    const auto bn = numbers(b, at);
    const auto dt = derive(*t);
    const auto db = derive(*b);
    const double v = p->speed;
    for (std::size_t i = 0; i < 3; ++i) {
        if (auto bad = first_of({near(dt.at(i), v * p->curvature * nn.at(i), "T'"),
                                 near(db.at(i), -v * *p->torsion * nn.at(i), "B'")})) {
            return bad;
        }
    }
    const double triple = tn.at(0) * (nn.at(1) * bn.at(2) - nn.at(2) * bn.at(1)) +
                          tn.at(1) * (nn.at(2) * bn.at(0) - nn.at(0) * bn.at(2)) +
                          tn.at(2) * (nn.at(0) * bn.at(1) - nn.at(1) * bn.at(0));
    return first_of({near(inner(tn, tn), 1.0, "|T|"), near(inner(nn, nn), 1.0, "|N|"),
                     near(inner(tn, nn), 0.0, "T.N"), near(triple, 1.0, "right handed")});
}

// The centre is 1/k along the principal normal, the circle is tangent to the curve, and the evolute moves
// along the normal.
auto osculating_circles(const CurveCase& c) -> fuzz::Verdict {
    const auto curve = c.curve();
    const Bindings at{{"t", c.t}};
    const auto p = curve_at(curve, c.t);
    const auto circle = osculating_circle(curve);
    if (!p || !circle) {
        return "refused";
    }
    auto arm = numbers(Result<std::vector<Expr>>{circle->centre}, at);
    for (std::size_t i = 0; i < p->position.size(); ++i) {
        arm.at(i) -= p->position.at(i);
    }
    auto tangent = p->tangent;
    tangent.resize(3, 0.0);
    const double radius = value(circle->radius, at);
    const auto normal = principal_normal(curve);
    if (!normal) {
        return "no normal";
    }
    const auto towards = numbers(normal, at);
    fuzz::Verdict moves = fuzz::pass();
    if (curve.components.size() == 2) {
        const auto e = evolute(curve);
        if (!e) {
            return "no evolute";
        }
        std::vector<double> rate;
        for (const Expr& x : *e) {
            const auto d = differentiate(x, "t");
            rate.push_back(d ? value(*d, at) : std::numeric_limits<double>::quiet_NaN());
        }
        rate.push_back(0.0);
        moves = near(inner(rate, tangent), 0.0, "evolute", std::sqrt(inner(rate, rate)));
    }
    return first_of({near(std::sqrt(inner(arm, arm)), radius, "radius", radius),
                     near(inner(arm, towards), radius, "side of the centre", radius),
                     near(radius * p->curvature, 1.0, "1/kappa"),
                     near(inner(arm, tangent), 0.0, "tangency", radius), moves});
}

auto arc_length_is_invariant(const CurveCase& c, const Motion& m) -> fuzz::Verdict {
    const auto curve = c.curve();
    const auto whole = arc_length(curve, 0.0, c.t);
    const auto moved = arc_length({"t", m.apply(curve.components)}, 0.0, c.t);
    const auto half = arc_length(c.curve(mul({num(2), sym("t")})), 0.0, c.t / 2.0);
    const auto first = arc_length(curve, 0.0, c.t / 3.0);
    const auto rest = arc_length(curve, c.t / 3.0, c.t);
    if (!whole || !moved || !half || !first || !rest) {
        return "refused";
    }
    return first_of({near(moved->value, whole->value, "after a motion"),
                     near(half->value, whole->value, "reparametrized"),
                     near(first->value + rest->value, whole->value, "additive")});
}

// --- Surface laws -------------------------------------------------------------------

auto surface_invariance(const SurfaceCase& c, const Motion& m) -> fuzz::Verdict {
    const auto surface = c.surface();
    const auto here = surface_at(surface, c.u, c.v);
    const auto there = surface_at({"u", "v", m.apply(surface.components)}, c.u, c.v);
    // u -> 2 u, v -> v + u keeps the orientation; swapping u and v reverses it.
    const auto sheared = surface_at(c.surface(mul({num(2), sym("u")}), plus({sym("v"), sym("u")})),
                                    c.u / 2.0, c.v - c.u / 2.0);
    const auto swapped = surface_at(c.surface(sym("v"), sym("u")), c.v, c.u);
    if (!here || !there || !sheared || !swapped) {
        return "a regular point was refused";
    }
    const double scale = std::abs(here->k1) + std::abs(here->k2);
    return first_of({near(there->gaussian, here->gaussian, "K after a motion", scale),
                     near(there->mean, here->mean, "H after a motion", scale),
                     near(sheared->gaussian, here->gaussian, "K reparametrized", scale),
                     near(sheared->mean, here->mean, "H reparametrized", scale),
                     near(sheared->k1, here->k1, "k1 reparametrized", scale),
                     near(swapped->gaussian, here->gaussian, "K swapped", scale),
                     near(swapped->mean, -here->mean, "H swapped", scale)});
}

auto surface_formulas_match_points(const SurfaceCase& c) -> fuzz::Verdict {
    const auto s = c.surface();
    const Bindings at = c.at();
    const auto p = surface_at(s, c.u, c.v);
    const auto k = gaussian_curvature(s);
    const auto h = mean_curvature(s);
    const auto first = first_form(s);
    const auto second = second_form(s);
    const auto shape = shape_operator(s);
    const auto principal = principal_curvatures(s);
    const auto area = area_element(s);
    const auto normal = unit_normal(s);
    if (!p || !k || !h || !first || !second || !shape || !principal || !area || !normal) {
        return "refused";
    }
    const double scale = std::abs(p->k1) + std::abs(p->k2);
    const double s00 = value(shape->at(0).at(0), at);
    const double s01 = value(shape->at(0).at(1), at);
    const double s10 = value(shape->at(1).at(0), at);
    const double s11 = value(shape->at(1).at(1), at);
    const auto n = numbers(normal, at);
    return first_of(
        {near(value(*k, at), p->gaussian, "K", scale), near(value(*h, at), p->mean, "H", scale),
         near(value(first->e, at), p->e, "E"), near(value(first->f, at), p->f, "F"),
         near(value(first->g, at), p->g, "G"), near(value(second->l, at), p->l, "L"),
         near(value(second->m, at), p->m, "M"), near(value(second->n, at), p->n, "N"),
         near(s00 * s11 - s01 * s10, p->gaussian, "det S", scale * scale),
         near(s00 + s11, 2.0 * p->mean, "tr S", scale),
         near(value(principal->at(0), at), p->k1, "k1", scale),
         near(value(principal->at(1), at), p->k2, "k2", scale),
         near(value(*area, at), std::sqrt(p->e * p->g - p->f * p->f), "area"),
         near(n.at(0), p->normal.at(0), "normal"), near(n.at(2), p->normal.at(2), "normal")});
}

// K from the metric alone, and Codazzi, at the point.
auto gauss_and_codazzi(const SurfaceCase& c) -> fuzz::Verdict {
    const auto s = c.surface();
    const auto p = surface_at(s, c.u, c.v);
    const auto metric = induced_metric(s);
    const auto residuals = codazzi_residuals(s);
    if (!p || !metric || !residuals) {
        return "refused";
    }
    const auto r = scalar_curvature(*metric);
    if (!r) {
        return "no scalar curvature";
    }
    const double scale = std::abs(p->l) + std::abs(p->m) + std::abs(p->n);
    const auto theorem = theorema_egregium(s);
    const auto minimal = is_minimal(s);
    if (!theorem || *theorem == Proof::no || !minimal) {
        return "theorema egregium refuted";
    }
    if (*minimal != Proof::undecided && (*minimal == Proof::yes) != (std::abs(p->mean) < 1e-9)) {
        return "the minimal-surface verdict disagrees with H";
    }
    return first_of({near(value(*r, c.at()) / 2.0, p->gaussian, "R/2 = K", std::abs(p->gaussian)),
                     near(value(residuals->at(0), c.at()), 0.0, "Codazzi 1", scale),
                     near(value(residuals->at(1), c.at()), 0.0, "Codazzi 2", scale)});
}

// k_g does not depend on the parametrization of the curve, the geodesic equations carry it,
// and the meridians of a surface of revolution are geodesics.
auto geodesic_laws(const SurfaceCase& c) -> fuzz::Verdict {
    const auto s = c.surface();
    const Expr t = sym("t");
    const auto line = [&](const Expr& time) {
        return SurfaceCurve{"t", plus({Expr::real(c.u), time}),
                            plus({Expr::real(c.v), mul({num(c.a), time})})};
    };
    const Bindings start{{"t", 0.0}};
    const auto k = geodesic_curvature(s, line(t));
    const auto twice = geodesic_curvature(s, line(mul({num(2), t})));
    const auto equations = geodesic_equations(s, line(t));
    const auto p = surface_at(s, c.u, c.v);
    if (!k || !twice || !equations || !p) {
        return "refused";
    }
    // g' x g'' . n = sqrt(EG - F^2) (u' a^v - v' a^u) for the accelerations a of the equations.
    const double au = value(equations->at(0), start);
    const double av = value(equations->at(1), start);
    const double a = static_cast<double>(c.a);
    const double speed_squared = p->e + 2.0 * p->f * a + p->g * a * a;
    const double expected = std::sqrt(p->e * p->g - p->f * p->f) * (av - a * au) /
                            std::pow(speed_squared, 1.5);
    const auto revolution = surface_of_revolution(
        plus({num(c.a), fn("cos", sym("u"))}), fn("sin", sym("u")), "u", "v");
    const auto meridian = revolution ? geodesic_curvature(*revolution, {"t", t, num(1)})
                                     : Result<Expr>{std::unexpected{MathError::domain_error}};
    if (!meridian) {
        return "no meridian";
    }
    return first_of({near(value(*twice, start), value(*k, start), "k_g at twice the speed"),
                     near(value(*k, start), expected, "k_g and the geodesic equations"),
                     near(value(*meridian, Bindings{{"t", c.u}}), 0.0, "meridian")});
}

// Any point at all: a finite result or a refusal, and the refusal at the sphere's poles.
auto poles_are_refused(double v) -> fuzz::Verdict {
    const SurfaceCase sphere{0, 2, 0.0, 0.0};
    for (const double u : {0.0, std::numbers::pi, -std::numbers::pi}) {
        if (surface_at(sphere.surface(), u, v)) {
            return std::format("a pole was accepted at u = {}", u);
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto any_curve = curves(0, 6);
    const auto space_curve = curves(0, 3);
    const auto surface = surfaces();
    const auto expr = components_of();
    const auto real = fuzz::any_real();
    const auto components = fuzz::Domain<std::vector<Expr>>{.draw = [expr](fuzz::Source& s) {
        std::vector<Expr> out;
        for (auto n = s.below(5); n > 0; --n) {
            out.push_back(expr.draw(s));
        }
        return out;
    }};
    // Components in x and y, read as functions of u and v.
    const auto curve_of = [](const std::vector<Expr>& v) { return ParametricCurve{"x", v}; };
    const auto surface_of = [](const std::vector<Expr>& v) { return ParametricSurface{"x", "y", v}; };
    const auto along = [](const Expr& u) { return SurfaceCurve{"x", u, sym("x")}; };

    const int contracts =
        fuzz::Suite("fuzz: nimblecas.diffgeom contracts", 40)
            .function("speed", [&](const std::vector<Expr>& v) { return speed(curve_of(v)); },
                      components)
            .function("unit_tangent",
                      [&](const std::vector<Expr>& v) { return unit_tangent(curve_of(v)); },
                      components)
            .function("curvature",
                      [&](const std::vector<Expr>& v) { return curvature(curve_of(v)); }, components)
            .function("signed_curvature",
                      [&](const std::vector<Expr>& v) { return signed_curvature(curve_of(v)); },
                      components)
            .function("principal_normal",
                      [](const CurveCase& c) { return principal_normal(c.curve()); }, any_curve)
            .function("binormal", [](const CurveCase& c) { return binormal(c.curve()); }, any_curve)
            .function("torsion", [](const CurveCase& c) { return torsion(c.curve()); }, any_curve)
            .function("evolute", [](const CurveCase& c) { return evolute(c.curve()); }, any_curve)
            .function("osculating_circle",
                      [](const CurveCase& c) { return osculating_circle(c.curve()); }, any_curve)
            .function("arc_length",
                      [](const CurveCase& c, double a, double b) {
                          return arc_length(c.curve(), a, b);
                      },
                      any_curve, real, real)
            .function("curve_at",
                      [&](const std::vector<Expr>& v, double t) { return curve_at(curve_of(v), t); },
                      components, real)
            .function("unit_normal",
                      [](const SurfaceCase& c) { return unit_normal(c.surface()); }, surface)
            .function("first_form", [](const SurfaceCase& c) { return first_form(c.surface()); }, surface)
            .law("first_form of any components",
                 [&](const std::vector<Expr>& v) {
                     const auto form = first_form(surface_of(v));
                     return v.size() == 3 || form == std::unexpected(MathError::domain_error) ? fuzz::pass() : fuzz::Verdict{"a surface without three components"};
                 },
                 components)
            .function("induced_metric",
                      [](const SurfaceCase& c) { return induced_metric(c.surface()); }, surface)
            .function("second_form",
                      [](const SurfaceCase& c) { return second_form(c.surface()); }, surface)
            .function("area_element",
                      [](const SurfaceCase& c) { return area_element(c.surface()); }, surface)
            .function("shape_operator",
                      [](const SurfaceCase& c) { return shape_operator(c.surface()); }, surface)
            .function("gaussian_curvature",
                      [](const SurfaceCase& c) { return gaussian_curvature(c.surface()); }, surface)
            .function("mean_curvature",
                      [](const SurfaceCase& c) { return mean_curvature(c.surface()); }, surface)
            .function("principal_curvatures",
                      [](const SurfaceCase& c) { return principal_curvatures(c.surface()); }, surface)
            .function("theorema_egregium",
                      [](const SurfaceCase& c) { return theorema_egregium(c.surface()); }, surface)
            .function("codazzi_residuals",
                      [](const SurfaceCase& c) { return codazzi_residuals(c.surface()); }, surface)
            .function("is_minimal",
                      [](const SurfaceCase& c) { return is_minimal(c.surface()); }, surface)
            .function("geodesic_equations",
                      [&](const SurfaceCase& c, const Expr& u) {
                          return geodesic_equations(c.surface(), along(u));
                      },
                      surface, expr)
            .function("geodesic_curvature",
                      [](const SurfaceCase& c, const Expr& u) {
                          return geodesic_curvature(c.surface(), {"t", u, sym("t")});
                      },
                      surface, expr)
            .function("surface_of_revolution",
                      [](const Expr& r, const Expr& h) {
                          return surface_of_revolution(r, h, "x", "v").has_value();
                      },
                      expr, expr)
            .function("surface_at",
                      [](const SurfaceCase& c, double u, double v) {
                          return surface_at(c.surface(), u, v);
                      },
                      surface, real, real)
            .law("the poles of the sphere are refused", poles_are_refused, fuzz::reals(-7.0, 7.0))
            .run();

    const int laws =
        fuzz::Suite("fuzz: nimblecas.diffgeom laws", 30)
            .law("curves under motions and reparametrization", curve_invariance, any_curve,
                 motions())
            .law("curve formulas match the values at a point", curve_formulas_match_points,
                 any_curve)
            .law("Frenet equations", frenet_equations, space_curve)
            .law("osculating circle and evolute", osculating_circles, any_curve)
            .law("arc length", arc_length_is_invariant, any_curve, motions())
            .law("surfaces under motions and reparametrization", surface_invariance, surface,
                 motions())
            .law("surface formulas match the values at a point", surface_formulas_match_points,
                 surface)
            .law("Gauss and Codazzi", gauss_and_codazzi, surface)
            .law("geodesics", geodesic_laws, surface)
            .run();
    return contracts + laws == 0 ? 0 : 1;
}
