// Tests for nimblecas.diffgeom.
// @author Olumuyiwa Oluwasanmi
//
// Known answers from the classical tables: do Carmo, Differential Geometry of Curves and
// Surfaces (helix 1-5, sphere and torus 3-3, catenoid and helicoid 3-5, pseudosphere,
// Codazzi 4-3); the evolute of the parabola and the ellipse, and arc lengths by hand.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.tensor;
import nimblecas.tensor_algebra;
import nimblecas.diffgeom;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

auto sym(std::string n) -> Expr { return Expr::symbol(std::move(n)); }
auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto fn(std::string name, const Expr& a) -> Expr { return Expr::apply(std::move(name), {a}); }
auto mul(std::vector<Expr> f) -> Expr { return Expr::product(std::move(f)); }
auto plus(std::vector<Expr> t) -> Expr { return Expr::sum(std::move(t)); }
auto pow(const Expr& b, std::int64_t n) -> Expr { return Expr::power(b, num(n)); }
auto neg(const Expr& a) -> Expr { return mul({num(-1), a}); }

auto equals(const Result<Expr>& a, const Expr& b) -> bool {
    if (!a) {
        return false;
    }
    const auto p = prove_zero(plus({*a, neg(b)}));
    return p && *p == Proof::yes;
}

auto value(const Result<Expr>& e, const Bindings& at) -> double {
    return e ? eval_double(*e, at).value_or(std::nan("")) : std::nan("");
}

auto close(double a, double b, double tolerance = 1e-9) -> bool {
    return std::abs(a - b) <= tolerance * (1.0 + std::abs(b));
}

const Expr u = sym("u");
const Expr v = sym("v");
const Expr t_ = sym("t");

auto sphere() -> ParametricSurface {
    const Expr a = sym("a");
    return {"u", "v",
            {mul({a, fn("sin", u), fn("cos", v)}), mul({a, fn("sin", u), fn("sin", v)}),
             mul({a, fn("cos", u)})}};
}

// Profile angle u, axis angle v.
auto torus() -> ParametricSurface {
    const Expr rho = plus({sym("R"), mul({sym("r"), fn("cos", u)})});
    return surface_of_revolution(rho, mul({sym("r"), fn("sin", u)}), "u", "v").transform([&](const auto& value) -> ParametricSurface { return value; }).value_or(ParametricSurface{});
}

auto catenoid() -> ParametricSurface {
    return surface_of_revolution(fn("cosh", u), u, "u", "v").transform([&](const auto& value) -> ParametricSurface { return value; }).value_or(ParametricSurface{});
}

auto helicoid() -> ParametricSurface {
    return {"u", "v", {mul({v, fn("cos", u)}), mul({v, fn("sin", u)}), mul({sym("c"), u})}};
}

auto pseudosphere() -> ParametricSurface {
    return surface_of_revolution(fn("sech", u), plus({u, neg(fn("tanh", u))}), "u", "v").transform([&](const auto& value) -> ParametricSurface { return value; }).value_or(ParametricSurface{});
}

auto helix() -> ParametricCurve {
    return {"t", {mul({sym("a"), fn("cos", t_)}), mul({sym("a"), fn("sin", t_)}),
                  mul({sym("b"), t_})}};
}

auto parabola() -> ParametricCurve { return {"t", {t_, pow(t_, 2)}}; }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.diffgeom")
        .test("circular helix",
              [](TestContext& t) {
                  const Expr a = sym("a");
                  const Expr b = sym("b");
                  const Expr q = plus({pow(a, 2), pow(b, 2)});
                  t.expect(equals(speed(helix()), fn("sqrt", q)), "speed");
                  t.expect(equals(torsion(helix()), mul({b, pow(q, -1)})), "torsion");
                  const Bindings at{{"a", 3.0}, {"b", 4.0}, {"t", 0.7}};
                  t.expect(close(value(curvature(helix()), at), 0.12), "kappa = a/(a^2+b^2)");
                  const auto p = curve_at(helix(), 0.7, {{"a", 3.0}, {"b", 4.0}});
                  t.expect(p && close(p->speed, 5.0) && close(p->curvature, 0.12) && p->torsion &&
                               close(*p->torsion, 0.16) && close(p->position.at(2), 2.8) &&
                               close(p->tangent.at(2), 0.8),
                           "at a point");
                  const auto n = principal_normal(helix());
                  t.expect(n && close(eval_double(n->at(0), at).value_or(9), -std::cos(0.7)) &&
                               close(eval_double(n->at(2), at).value_or(9), 0.0),
                           "normal points to the axis");
                  const auto bn = binormal(helix());
                  t.expect(bn && close(eval_double(bn->at(2), at).value_or(9), 0.6), "binormal");
                  const auto tangent = unit_tangent(helix());
                  t.expect(tangent && close(eval_double(tangent->at(2), at).value_or(9), 0.8),
                           "tangent");
                  const auto length = arc_length(helix(), 0.0, 2.0, {{"a", 3.0}, {"b", 4.0}});
                  t.expect(length && close(length->value, 10.0), "arc length");
              })
        .test("plane curves",
              [](TestContext& t) {
                  const Bindings at{{"t", 1.0}};
                  // kappa = 2 / (1 + 4 t^2)^(3/2)
                  t.expect(close(value(curvature(parabola()), at), 2.0 / std::pow(5.0, 1.5)), "kappa");
                  t.expect(close(value(signed_curvature(parabola()), at), 2.0 / std::pow(5.0, 1.5)),
                           "turns left");
                  const ParametricCurve clockwise{"t", {fn("cos", t_), neg(fn("sin", t_))}};
                  t.expect(equals(signed_curvature(clockwise), num(-1)), "turns right");
                  // Evolute of the parabola: (-4 t^3, 1/2 + 3 t^2).
                  const auto e = evolute(parabola());
                  t.expect(e && equals(e->at(0), mul({num(-4), pow(t_, 3)})) &&
                               equals(e->at(1), plus({expr_ratio(1, 2),
                                                      mul({num(3), pow(t_, 2)})})),
                           "evolute");
                  const auto circle = osculating_circle(parabola());
                  t.expect(circle && close(eval_double(circle->radius, {{"t", 0.0}}).value_or(9), 0.5),
                           "radius at the vertex");
                  // Arc length of y = x^2 from 0 to 1: sqrt(5)/2 + asinh(2)/4.
                  const auto length = arc_length(parabola(), 0.0, 1.0);
                  t.expect(length && close(length->value, std::sqrt(5.0) / 2 + std::asinh(2.0) / 4),
                           "arc length");
              })
        .test("points and curves that are not regular are refused",
              [](TestContext& t) {
                  const ParametricCurve cusp{"t", {pow(t_, 2), pow(t_, 3)}};
                  t.expect(!curve_at(cusp, 0.0), "cusp");
                  t.expect(curve_at(cusp, 0.5).has_value(), "beside the cusp");
                  const ParametricCurve point{"t", {num(1), num(2)}};
                  t.expect(!speed(point) && !curvature(point), "a constant curve");
                  const ParametricCurve line{"t", {t_, mul({num(2), t_}), t_}};
                  t.expect(equals(curvature(line), num(0)), "a line is not curved");
                  t.expect(!torsion(line) && !binormal(line) && !principal_normal(line) &&
                               !osculating_circle(line),
                           "no frame on a line");
                  const auto p = curve_at(line, 1.0);
                  t.expect(p && p->curvature == 0.0 && !p->torsion, "no torsion at a flat point");
                  t.expect(!evolute(ParametricCurve{"t", {t_, t_}}), "evolute of a line");
                  t.expect(!evolute(helix()) && !signed_curvature(helix()), "space curve");
                  t.expect(!speed(ParametricCurve{"t", {t_}}), "one component");
                  t.expect(!surface_at(sphere(), 0.0, 1.0, {{"a", 1.0}}), "pole");
                  t.expect(!surface_at(sphere(), std::numbers::pi, 1.0, {{"a", 1.0}}), "other pole");
                  t.expect(!first_form(ParametricSurface{"u", "v", {u, u, u}}), "a curve");
                  t.expect(!first_form(ParametricSurface{"u", "u", {u, u, u}}), "same names");
              })
        .test("sphere",
              [](TestContext& t) {
                  const Expr a = sym("a");
                  const auto s = sphere();
                  const auto first = first_form(s);
                  t.expect(first && equals(first->e, pow(a, 2)) && equals(first->f, num(0)) &&
                               equals(first->g, mul({pow(a, 2), pow(fn("sin", u), 2)})),
                           "first form");
                  t.expect(equals(gaussian_curvature(s), pow(a, -2)), "K = 1/a^2");
                  const auto p = surface_at(s, 1.0, 2.0, {{"a", 2.0}});
                  t.expect(p && close(p->gaussian, 0.25) && close(p->mean, -0.5) &&
                               close(p->k1, -0.5) && close(p->k2, -0.5) && close(p->l, -2.0),
                           "umbilic");
                  t.expect(p && close(p->normal.at(2), std::cos(1.0)), "outward normal");
                  const auto theorem = theorema_egregium(s);
                  t.expect(theorem && *theorem == Proof::yes, "egregium");
                  const auto minimal = is_minimal(s);
                  t.expect(minimal && *minimal == Proof::no, "not minimal");
                  const Bindings at{{"a", 2.0}, {"u", 1.0}, {"v", 2.0}};
                  t.expect(close(value(area_element(s), at), 4.0 * std::sin(1.0)), "area element");
                  t.expect(close(value(mean_curvature(s), at), -0.5), "H");
                  const auto k = principal_curvatures(s);
                  t.expect(k && close(eval_double(k->at(0), at).value_or(9), -0.5) &&
                               close(eval_double(k->at(1), at).value_or(9), -0.5),
                           "k1 = k2");
                  const auto w = shape_operator(s);
                  t.expect(w && close(eval_double(w->at(0).at(0), at).value_or(9), -0.5) &&
                               close(eval_double(w->at(0).at(1), at).value_or(9), 0.0) &&
                               close(eval_double(w->at(1).at(1), at).value_or(9), -0.5),
                           "shape operator");
                  const auto second = second_form(s);
                  t.expect(second && close(eval_double(second->l, at).value_or(9), -2.0), "L");
                  const auto n = unit_normal(s);
                  t.expect(n && close(eval_double(n->at(2), at).value_or(9), std::cos(1.0)), "normal");
                  const auto m = induced_metric(s);
                  t.expect(m && equals(scalar_curvature(*m), mul({num(2), pow(a, -2)})), "R = 2/a^2");
              })
        .test("torus",
              [](TestContext& t) {
                  const Expr big = sym("R");
                  const Expr r = sym("r");
                  const Expr rho = plus({big, mul({r, fn("cos", u)})});
                  t.expect(equals(gaussian_curvature(torus()),
                                  mul({fn("cos", u), pow(r, -1), pow(rho, -1)})),
                           "K = cos u / (r (R + r cos u))");
                  const auto p = surface_at(torus(), 0.0, 0.0, {{"R", 3.0}, {"r", 1.0}});
                  t.expect(p && close(std::abs(p->mean), 5.0 / 8.0) && close(p->gaussian, 0.25),
                           "outer equator");
                  const auto theorem = theorema_egregium(torus());
                  t.expect(theorem && *theorem == Proof::yes, "egregium");
              })
        .test("catenoid, helicoid and pseudosphere",
              [](TestContext& t) {
                  const auto c = is_minimal(catenoid());
                  const auto h = is_minimal(helicoid());
                  t.expect(c && *c == Proof::yes, "catenoid is minimal");
                  t.expect(h && *h == Proof::yes, "helicoid is minimal");
                  t.expect(equals(gaussian_curvature(catenoid()), neg(pow(fn("cosh", u), -4))),
                           "catenoid K");
                  const Expr c2 = pow(sym("c"), 2);
                  t.expect(equals(gaussian_curvature(helicoid()),
                                  neg(mul({c2, pow(plus({pow(v, 2), c2}), -2)}))),
                           "helicoid K");
                  const auto k = gaussian_curvature(pseudosphere());
                  t.expect(k.has_value(), "pseudosphere");
                  for (const double at : {0.3, 1.0, 2.5, -0.8}) {
                      const auto p = surface_at(pseudosphere(), at, 1.0);
                      t.expect(p && close(p->gaussian, -1.0, 1e-8), "K = -1");
                      t.expect(close(value(k, {{"u", at}, {"v", 1.0}}), -1.0, 1e-8), "symbolic K");
                  }
                  t.expect(!surface_at(pseudosphere(), 0.0, 1.0), "the rim is singular");
              })
        .test("Codazzi equations",
              [](TestContext& t) {
                  for (const auto& s : {sphere(), torus(), catenoid(), helicoid()}) {
                      const auto r = codazzi_residuals(s);
                      const auto p = r ? prove_all_zero(*r) : Result<Proof>{Proof::no};
                      t.expect(p && *p == Proof::yes, "Codazzi");
                  }
              })
        .test("geodesics",
              [](TestContext& t) {
                  const Expr s = sym("s");
                  // On the unit sphere: the equator and a meridian are geodesics.
                  const auto unit = ParametricSurface{
                      "u", "v",
                      {mul({fn("sin", u), fn("cos", v)}), mul({fn("sin", u), fn("sin", v)}),
                       fn("cos", u)}};
                  const auto half_pi = mul({expr_ratio(1, 2), sym("pi")});
                  for (const SurfaceCurve& c :
                       {SurfaceCurve{"s", half_pi, s}, SurfaceCurve{"s", s, num(1)}}) {
                      const auto eq = geodesic_equations(unit, c);
                      t.expect(eq && std::abs(value(eq->at(0), {{"s", 0.4}})) < 1e-12 &&
                                   std::abs(value(eq->at(1), {{"s", 0.4}})) < 1e-12,
                               "geodesic");
                      t.expect(std::abs(value(geodesic_curvature(unit, c), {{"s", 0.4}})) < 1e-12,
                               "no geodesic curvature");
                  }
                  // The latitude u = u0, anticlockwise about the outward normal: k_g = cot u0.
                  const SurfaceCurve latitude{"s", sym("u0"), s};
                  t.expect(close(value(geodesic_curvature(unit, latitude), {{"u0", 0.6}, {"s", 1.0}}),
                                 std::cos(0.6) / std::sin(0.6)),
                           "cot u0");
                  const auto eq = geodesic_equations(unit, latitude);
                  t.expect(eq && close(value(eq->at(0), {{"u0", 0.6}, {"s", 1.0}}),
                                       -std::sin(0.6) * std::cos(0.6)),
                           "residual");
                  t.expect(!geodesic_equations(unit, SurfaceCurve{"u", u, u}), "parameter clash");
                  t.expect(!geodesic_curvature(unit, SurfaceCurve{"s", num(1), num(1)}), "a point");
              })
        .test("surfaces of revolution",
              [](TestContext& t) {
                  t.expect(!surface_of_revolution(u, u, "u", "u"), "names");
                  t.expect(!surface_of_revolution(v, u, "u", "v"), "profile depends on the angle");
                  const auto cone = surface_of_revolution(u, u, "u", "v");
                  t.expect(cone && equals(gaussian_curvature(*cone), num(0)), "a cone is flat");
                  t.expect(cone && !surface_at(*cone, 0.0, 1.0), "the apex");
              })
        .run();
}
