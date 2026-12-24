// Tests for nimblecas.bifurcation: normal forms derived by hand (Kuznetsov, Elements of Applied
// Bifurcation Theory), the Lorenz Hopf value sigma (sigma + beta + 3) / (sigma - beta - 1), the
// logistic map's flip at r = 3, and the first period doubling of Roessler's system,
// c = 2.8324450279 (shooting with DOP853 of scipy at
// 1e-13 and a root search on the multiplier).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.floquet;
import nimblecas.bifurcation;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expr_ratio(std::int64_t n, std::int64_t d) -> Expr { return Expr::rational(n, d).value_or(Expr::symbol("missing")); }

using Type = BifurcationType;
using Vec = std::vector<double>;

auto s(const std::string& name) -> Expr { return Expr::symbol(name); }
auto n(std::int64_t v) -> Expr { return Expr::integer(v); }
auto add(std::vector<Expr> t) -> Expr { return Expr::sum(std::move(t)); }
auto mul(std::vector<Expr> t) -> Expr { return Expr::product(std::move(t)); }
auto neg(const Expr& e) -> Expr { return mul({n(-1), e}); }
auto pw(const Expr& e, std::int64_t k) -> Expr { return Expr::power(e, n(k)); }
auto near(double a, double b, double tolerance) -> bool { return std::abs(a - b) <= tolerance * (1 + std::abs(b)); }

auto x = [] { return s("x"); };
auto y = [] { return s("y"); };
auto p = [] { return s("p"); };

auto scalar(Expr f) -> SymbolicSystem { return {{std::move(f)}, {"x"}, {"p"}}; }

// x' = p x - y - x (x^2 + y^2), y' = x + p y - y (x^2 + y^2).
auto hopf_system(std::int64_t sign) -> SymbolicSystem {
    const Expr r2 = add({pw(x(), 2), pw(y(), 2)});
    return {{add({mul({p(), x()}), neg(y()), mul({n(sign), x(), r2})}),
             add({x(), mul({p(), y()}), mul({n(sign), y(), r2})})},
            {"x", "y"},
            {"p"}};
}

auto lorenz() -> SymbolicSystem {
    return {{mul({n(10), add({y(), neg(x())})}),
             add({mul({x(), add({s("r"), neg(s("z"))})}), neg(y())}),
             add({mul({x(), y()}), mul({Expr::rational(-8, 3).value_or(Expr::symbol("missing")), s("z")})})},
            {"x", "y", "z"},
            {"r"}};
}

auto normal_forms(TestContext& t) -> void {
    const auto at = [](const SymbolicSystem& f, const Vec& state, const Vec& par, SystemKind kind = SystemKind::flow) {
        return analyze_bifurcation(f, state, par, 0, kind);
    };
    const auto fold = at(scalar(add({p(), neg(pw(x(), 2))})), {0}, {0});
    t.expect(fold && fold->type == Type::fold && near(std::abs(fold->a), 1.0, 1e-9) && near(std::abs(fold->b), 1.0, 1e-9),
             "fold");
    const auto trans = at(scalar(add({mul({p(), x()}), neg(pw(x(), 2))})), {0}, {0});
    t.expect(trans && trans->type == Type::transcritical && near(std::abs(trans->a), 2.0, 1e-9), "transcritical");
    const auto super = at(scalar(add({mul({p(), x()}), neg(pw(x(), 3))})), {0}, {0});
    t.expect(super && super->type == Type::pitchfork && near(super->a, -1.0, 1e-9) && near(super->b, 1.0, 1e-9) &&
                 super->criticality == -1,
             "supercritical pitchfork");
    const auto sub = at(scalar(add({mul({p(), x()}), pw(x(), 3)})), {0}, {0});
    t.expect(sub && sub->type == Type::pitchfork && sub->criticality == 1, "subcritical pitchfork");
    // With |q| = 1, z' = (mu + i) z - 2 |z|^2 z, so l1 = -2.
    const auto hopf = at(hopf_system(-1), {0, 0}, {0});
    t.expect(hopf && hopf->type == Type::hopf && near(hopf->a, -2.0, 1e-9) && near(hopf->frequency, 1.0, 1e-9) &&
                 hopf->criticality == -1,
             "supercritical Hopf");
    const auto hard = at(hopf_system(1), {0, 0}, {0});
    t.expect(hard && hard->criticality == 1 && near(hard->a, 2.0, 1e-9), "subcritical Hopf");
    // Brusselator: supercritical at b = 1 + a^2.
    const SymbolicSystem brusselator{{add({n(1), mul({add({neg(p()), n(-1)}), x()}), mul({pw(x(), 2), y()})}),
                                      add({mul({p(), x()}), neg(mul({pw(x(), 2), y()}))})},
                                     {"x", "y"},
                                     {"p"}};
    const auto b = at(brusselator, {1, 2}, {2});
    t.expect(b && b->type == Type::hopf && b->criticality == -1, "Brusselator");
    t.expect(!at(scalar(neg(x())), {0}, {0}), "nothing critical");
    t.expect(!at(scalar(add({p(), neg(pw(x(), 2))})), {5}, {0}), "not an equilibrium");
}

auto maps(TestContext& t) -> void {
    const SymbolicSystem logistic = scalar(mul({p(), x(), add({n(1), neg(x())})}));
    const Vec third{2.0 / 3.0};
    const auto flip = analyze_bifurcation(logistic, third, Vec{3.0}, 0, SystemKind::map);
    // f = r x (1 - x) at r = 3: s -> -s + 9 s^3 to third order.
    t.expect(flip && flip->type == Type::flip && near(flip->a, 9.0, 1e-9) && flip->criticality == -1, "flip");
    const auto trans = analyze_bifurcation(logistic, Vec{0.0}, Vec{1.0}, 0, SystemKind::map);
    t.expect(trans && trans->type == Type::transcritical, "r = 1");
    // Delayed logistic: x' = r x (1 - y), y' = x.
    const SymbolicSystem delayed{{mul({p(), x(), add({n(1), neg(y())})}), x()}, {"x", "y"}, {"p"}};
    const auto ns = analyze_bifurcation(delayed, Vec{0.5, 0.5}, Vec{2.0}, 0, SystemKind::map);
    t.expect(ns && ns->type == Type::neimark_sacker && near(ns->frequency, std::numbers::pi / 3, 1e-9) &&
                 ns->criticality == -1,
             "Neimark-Sacker");
    const auto fold = analyze_bifurcation(scalar(add({x(), p(), neg(pw(x(), 2))})), Vec{0}, Vec{0}, 0,
                                          SystemKind::map);
    t.expect(fold && fold->type == Type::fold && near(std::abs(fold->a), 1.0, 1e-9), "fold of a map");
    const auto branch = continue_equilibria(logistic, Vec{0.5}, Vec{2.0}, 0,
                                            {.kind = SystemKind::map, .max_step = 0.1, .max_points = 40,
                                             .parameter_high = 3.4});
    t.expect(branch && branch->bifurcations.size() == 1 && branch->bifurcations[0].form.type == Type::flip &&
                 near(branch->bifurcations[0].parameter, 3.0, 1e-7),
             "located flip");
}

auto continuation(TestContext& t) -> void {
    // p = x^3 - 3 x: folds at x = -+1, p = +-2.
    const SymbolicSystem cubic = scalar(add({p(), mul({n(3), x()}), neg(pw(x(), 3))}));
    const ContinuationOptions options{.step = 0.05, .max_step = 0.1, .max_points = 200, .parameter_low = -4,
                                      .parameter_high = 4};
    const auto branch = continue_equilibria(cubic, Vec{-2.2}, Vec{-4}, 0, options);
    t.expect(branch.has_value(), "runs");
    if (branch) {
        t.expect(branch->stop == ContinuationStop::left_range && branch->bifurcations.size() == 2, "two folds");
        if (branch->bifurcations.size() == 2) {
            const auto& first = branch->bifurcations[0];
            const auto& second = branch->bifurcations[1];
            t.expect(first.form.type == Type::fold && near(first.parameter, 2.0, 1e-7) && near(first.x[0], -1.0, 1e-4),
                     "first fold");
            t.expect(second.form.type == Type::fold && near(second.parameter, -2.0, 1e-7), "second fold");
        }
    }
    auto natural = options;
    natural.arclength = false;
    const auto stopped = continue_equilibria(cubic, Vec{-2.2}, Vec{-4}, 0, natural);
    t.expect(stopped && stopped->stop == ContinuationStop::step_failed && stopped->points.back().parameter < 2.001,
             "natural continuation stops at the fold");

    const SymbolicSystem pitch = scalar(add({mul({p(), x()}), neg(pw(x(), 3))}));
    const auto main_branch = continue_equilibria(pitch, Vec{0}, Vec{-1}, 0, {.max_points = 40, .parameter_high = 1});
    t.expect(main_branch && main_branch->bifurcations.size() == 1 &&
                 main_branch->bifurcations[0].form.type == Type::pitchfork &&
                 std::abs(main_branch->bifurcations[0].parameter) < 1e-6,
             "pitchfork detected");
    const auto switched = switch_branch(pitch, Vec{0}, Vec{0}, 0, 0.2);
    t.expect(switched && switched->size() == 2 && near(std::abs(switched->at(0).x[0]), 0.2, 1e-8) &&
                 near(switched->at(0).parameter, 0.04, 1e-8) && switched->at(0).x[0] * switched->at(1).x[0] < 0,
             "onto x^2 = p");
    const SymbolicSystem crossing = scalar(add({mul({p(), x()}), neg(pw(x(), 2))}));
    const auto other = switch_branch(crossing, Vec{0}, Vec{0}, 0, 0.1);
    t.expect(other && near(other->at(0).x[0], other->at(0).parameter, 1e-8) && std::abs(other->at(0).x[0]) > 0.05,
             "onto x = p");

    // Lorenz from the origin: pitchfork at r = 1; from C+: subcritical Hopf.
    const auto origin = continue_equilibria(lorenz(), Vec{0, 0, 0}, Vec{0.5}, 0,
                                            {.max_step = 0.2, .max_points = 20, .parameter_high = 2});
    t.expect(origin && origin->bifurcations.size() == 1 && origin->bifurcations[0].form.type == Type::pitchfork &&
                 near(origin->bifurcations[0].parameter, 1.0, 1e-6),
             "Lorenz pitchfork");
    const double c = std::sqrt(8.0 / 3.0 * 19.0);
    const auto plus = continue_equilibria(lorenz(), Vec{c, c, 19.0}, Vec{20}, 0,
                                          {.step = 0.5, .max_step = 1.0, .max_points = 40, .parameter_high = 30});
    const double expected = 10.0 * (10 + 8.0 / 3 + 3) / (10 - 8.0 / 3 - 1);
    t.expect(plus && plus->bifurcations.size() == 1 && plus->bifurcations[0].form.type == Type::hopf &&
                 near(plus->bifurcations[0].parameter, expected, 1e-7) &&
                 plus->bifurcations[0].form.criticality == 1,
             "Lorenz Hopf, subcritical");
}

auto units(TestContext& t) -> void {
    // The type of a bifurcation does not depend on the units of the state, the parameter or the time.
    const auto at = [](const SymbolicSystem& f, const Vec& state, double par, SystemKind kind = SystemKind::flow) {
        return analyze_bifurcation(f, state, Vec{par}, 0, kind);
    };
    const auto r = [](double v) { return Expr::real(v); };
    // Harvesting at the rate p from a population of capacity K: the fold is at K / 2, p = K / 4.
    for (const double capacity : {10.0, 1e6, 1e8}) {
        const auto fold = at(scalar(add({x(), mul({r(-1.0 / capacity), pw(x(), 2)}), neg(p())})), {capacity / 2}, capacity / 4);
        t.expect(fold && fold->type == Type::fold && near(fold->a * capacity, -1.0, 1e-9), "the fold of a large population");
        const auto flip = at(scalar(mul({p(), x(), add({n(1), mul({r(-1.0 / capacity), x()})})})), {capacity * 2 / 3}, 3.0,
                             SystemKind::map);
        t.expect(flip && flip->type == Type::flip && flip->criticality == -1, "the flip of a large population");
    }
    const auto weak = at(scalar(add({mul({r(1e-6), p()}), neg(pw(x(), 2))})), {0}, 0);
    t.expect(weak && weak->type == Type::fold, "a fold in a parameter of small effect");
    const auto wide = at(scalar(add({mul({p(), x()}), mul({r(-1e-10), pw(x(), 3)})})), {0}, 0);
    t.expect(wide && wide->type == Type::pitchfork && wide->criticality == -1, "a wide pitchfork");
    const Expr r2 = mul({r(-1e-10), add({pw(x(), 2), pw(y(), 2)})});
    const auto hopf = at({{add({mul({p(), x()}), neg(y()), mul({x(), r2})}), add({x(), mul({p(), y()}), mul({y(), r2})})},
                          {"x", "y"},
                          {"p"}},
                         {0, 0}, 0);
    t.expect(hopf && hopf->type == Type::hopf && hopf->criticality == -1, "a wide Hopf point");
    // Eigenvalues -1e-6 and -2e-6 are slow, not critical.
    t.expect(at({{mul({r(-1e-6), x()}), mul({r(-2e-6), y()})}, {"x", "y"}, {"p"}}, {0, 0}, 0) ==
                 std::unexpected(MathError::domain_error),
             "a slow node");
}

auto singular_midpoint(TestContext& t) -> void {
    // The steps -0.1, 0.1: the first bisection falls on the branch point itself, where the derivative is singular.
    const auto branch = continue_equilibria(scalar(add({mul({p(), x()}), neg(pw(x(), 3))})), Vec{0}, Vec{-0.1}, 0,
                                            {.step = 0.2, .max_step = 0.2, .max_points = 3});
    t.expect(branch && branch->bifurcations.size() == 1 && branch->bifurcations[0].form.type == Type::pitchfork &&
                 std::abs(branch->bifurcations[0].parameter) < 1e-12,
             "located at 0");
}

auto codimension_two(TestContext& t) -> void {
    // x' = y, y' = a + b y + x^2 - x y.
    const SymbolicSystem bt{{y(), add({s("a"), mul({s("b"), y()}), pw(x(), 2), neg(mul({x(), y()}))})},
                            {"x", "y"},
                            {"a", "b"}};
    const auto found = locate_codimension_two(bt, Vec{0.3, 0.1}, Vec{-0.1, 0.2}, 0, 1, Type::bogdanov_takens);
    t.expect(found && std::abs(found->x[0]) < 1e-4 && std::abs(found->parameters[0]) < 1e-7 &&
                 std::abs(found->parameters[1]) < 1e-4,
             "Bogdanov-Takens point");
    const auto form = analyze_bifurcation(bt, Vec{0, 0}, Vec{0, 0}, 0);
    t.expect(form && form->type == Type::bogdanov_takens && near(form->a, 1.0, 1e-8) && near(form->b, -1.0, 1e-8),
             "a = 1, b = -1");
    // x' = a + b x - x^3.
    const SymbolicSystem cusp{{add({s("a"), mul({s("b"), x()}), neg(pw(x(), 3))})}, {"x"}, {"a", "b"}};
    const auto point = locate_codimension_two(cusp, Vec{0.2}, Vec{0.05, 0.1}, 0, 1, Type::cusp);
    t.expect(point && std::abs(point->x[0]) < 1e-7 && std::abs(point->parameters[0]) < 1e-7 &&
                 std::abs(point->parameters[1]) < 1e-7 && near(point->form.a, -1.0, 1e-7),
             "cusp");
}

auto periodic(TestContext& t) -> void {
    const auto orbit = periodic_orbit_from_hopf(hopf_system(-1), Vec{0, 0}, Vec{0}, 0, 0.04);
    t.expect(orbit && near(std::hypot(orbit->point[0], orbit->point[1]), 0.2, 1e-8) &&
                 near(orbit->period, 2 * std::numbers::pi, 1e-8),
             "orbit of radius sqrt p");
    t.expect(!periodic_orbit_from_hopf(hopf_system(-1), Vec{0, 0}, Vec{0}, 0, -0.04), "wrong side");

    // r' = r (p + r^2 - r^4): two cycles meet in a fold at p = -1/4, r^2 = 1/2.
    const Expr r2 = add({pw(x(), 2), pw(y(), 2)});
    const Expr growth = add({p(), r2, neg(pw(r2, 2))});
    const SymbolicSystem bautin{{add({mul({x(), growth}), neg(y())}), add({mul({y(), growth}), x()})}, {"x", "y"}, {"p"}};
    const auto folded = continue_periodic_orbits(
        bautin, Vec{std::sqrt(0.5 + std::sqrt(0.25 - 0.16)), 0}, 2 * std::numbers::pi, Vec{-0.16}, 0,
        {.step = 0.05, .max_step = 0.08, .max_points = 14, .direction = -1});
    t.expect(folded && !folded->bifurcations.empty() && folded->bifurcations[0].type == Type::fold &&
                 near(folded->bifurcations[0].parameter, -0.25, 1e-4),
             "fold of cycles");

    // The unit circle with a transverse pair (p +- 0.3 i): multipliers e^{2 pi (p +- 0.3 i)}.
    const Expr unit = add({n(1), neg(pw(x(), 2)), neg(pw(y(), 2))});
    const Expr w = expr_ratio(3, 10);
    const SymbolicSystem torus{{add({mul({x(), unit}), neg(y())}), add({mul({y(), unit}), x()}),
                                add({mul({p(), s("u")}), neg(mul({w, s("v")}))}),
                                add({mul({w, s("u")}), mul({p(), s("v")})})},
                               {"x", "y", "u", "v"},
                               {"p"}};
    const auto crossing = continue_periodic_orbits(torus, Vec{1, 0, 0, 0}, 2 * std::numbers::pi, Vec{-0.04}, 0,
                                                   {.step = 0.06, .max_step = 0.06, .max_points = 3});
    t.expect(crossing && crossing->bifurcations.size() == 1 &&
                 crossing->bifurcations[0].type == Type::neimark_sacker &&
                 std::abs(crossing->bifurcations[0].parameter) < 1e-3,
             "torus bifurcation of a cycle");

    // Roessler with a = b = 1/5.
    const Expr fifth = expr_ratio(1, 5);
    const SymbolicSystem rossler{{add({neg(y()), neg(s("z"))}), add({x(), mul({fifth, y()})}),
                                  add({fifth, mul({s("z"), add({x(), neg(s("c"))})})})},
                                 {"x", "y", "z"},
                                 {"c"}};
    const auto start = find_periodic_orbit(
        [](double, std::span<const double> u, std::span<double> d) -> Result<void> {
            d[0] = -u[1] - u[2];
            d[1] = u[0] + 0.2 * u[1];
            d[2] = 0.2 + u[2] * (u[0] - 2.6);
            return {};
        },
        Vec{3.6, 0, 0.19}, 5.8);
    t.expect(start.has_value(), "Roessler cycle");
    if (start) {
        const auto doubling = continue_periodic_orbits(rossler, start->point, start->period, Vec{2.6}, 0,
                                                       {.step = 0.1, .max_step = 0.15, .max_points = 8,
                                                        .parameter_high = 3.1});
        t.expect(doubling && !doubling->bifurcations.empty() && doubling->bifurcations[0].type == Type::flip &&
                     std::abs(doubling->bifurcations[0].parameter - 2.8324450279) < 1e-4,
                 "period doubling");
        if (doubling && !doubling->bifurcations.empty()) {
            const auto& at = doubling->bifurcations[0];
            const auto form = orbit_normal_form(rossler, at.point, at.period, Vec{at.parameter}, 0, Type::flip);
            t.expect(form && form->type == Type::flip && form->criticality == -1, "supercritical doubling");
            const auto twice = switch_to_doubled_orbit(rossler, at.point, at.period, Vec{at.parameter}, 0, 0.05);
            t.expect(twice && near(twice->period, 2 * at.period, 2e-2) && twice->parameter > at.parameter &&
                         twice->parameter < at.parameter + 0.05,
                     "doubled orbit");
        }
    }
}

// A unit cycle carrying a half-twisted band: in the frame turning at half speed (u, v) obey
// a' = p a - k a (a^2 + b^2), b' = -b - k b (a^2 + b^2). The cycle doubles at p = 0 into
// u = e cos(t / 2), v = e sin(t / 2) at p = k e^2, and the section map is s -> -s + 2 pi k s^3.
auto twisted(std::int64_t k) -> SymbolicSystem {
    const Expr x = s("x");
    const Expr y = s("y");
    const Expr u = s("u");
    const Expr v = s("v");
    const Expr half = Expr::rational(1, 2).value_or(Expr::symbol("missing"));
    const Expr unit = add({n(1), neg(pw(x, 2)), neg(pw(y, 2))});
    const Expr rho = add({pw(u, 2), pw(v, 2)});
    const Expr sum = mul({half, add({s("p"), n(1)})});
    const Expr mean = mul({half, add({s("p"), n(-1)})});
    return {{add({mul({x, unit}), neg(y)}), add({mul({y, unit}), x}),
             add({mul({add({mean, mul({sum, x})}), u}), mul({add({mul({sum, y}), neg(half)}), v}),
                  mul({n(-k), u, rho})}),
             add({mul({add({mul({sum, y}), half}), u}), mul({add({mean, neg(mul({sum, x}))}), v}),
                  mul({n(-k), v, rho})})},
            {"x", "y", "u", "v"},
            {"p"}};
}

auto exact_doubling(TestContext& t) -> void {
    const Vec start{1, 0, 0, 0};
    const double turn = 2 * std::numbers::pi;
    const auto form = orbit_normal_form(twisted(1), start, turn, Vec{0}, 0, Type::flip);
    t.expect(form && near(form->a, turn, 1e-4) && form->criticality == -1, "c = 2 pi");
    const auto twice = switch_to_doubled_orbit(twisted(1), start, turn, Vec{0}, 0, 0.1);
    t.expect(twice && near(twice->parameter, 0.01, 1e-6) && near(twice->period, 2 * turn, 1e-6) &&
                 near(twice->point[2], 0.1, 1e-6),
             "u = 0.1 cos(t / 2) at p = 0.01");
}

auto higher_order(TestContext& t) -> void {
    // r' = r (p + q r^2 - r^4). With |q| = 1, |x|^2 = 2 |z|^2, so l1 = 2 q and l2 = -4.
    const Expr r2 = add({pw(x(), 2), pw(y(), 2)});
    const Expr growth = add({p(), mul({s("q"), r2}), neg(pw(r2, 2))});
    const SymbolicSystem generalized{{add({mul({x(), growth}), neg(y())}), add({mul({y(), growth}), x()})},
                                     {"x", "y"},
                                     {"p", "q"}};
    const auto found =
        locate_codimension_two(generalized, Vec{0.02, -0.01}, Vec{0.05, 0.1}, 0, 1, Type::bautin);
    t.expect(found && std::abs(found->parameters[0]) < 1e-7 && std::abs(found->parameters[1]) < 1e-7 &&
                 near(found->form.a, -4.0, 1e-7) && found->form.criticality == -1,
             "Bautin point");
    const auto at = analyze_bifurcation(generalized, Vec{0, 0}, Vec{0, 0}, 0);
    t.expect(at && at->type == Type::bautin && near(at->a, -4.0, 1e-9), "recognised");

    // The fold of cycles of r' = r (p + r^2 - r^4) at r^2 = 1/2: P'' / 2 = 2 pi (6 r - 20 r^3) / 2 = -4 pi r.
    const Expr cycles = add({p(), r2, neg(pw(r2, 2))});
    const SymbolicSystem fold{{add({mul({x(), cycles}), neg(y())}), add({mul({y(), cycles}), x()})},
                              {"x", "y"},
                              {"p"}};
    const double radius = std::sqrt(0.5);
    const auto folded = orbit_normal_form(fold, Vec{radius, 0}, 2 * std::numbers::pi, Vec{-0.25}, 0, Type::fold);
    t.expect(folded && near(std::abs(folded->a), 4 * std::numbers::pi * radius, 1e-4), "fold of cycles");

    // A transverse pair with its own cubic damping: rho' = -rho^3 gives d = -4 pi.
    const Expr unit = add({n(1), neg(r2)});
    const Expr w = expr_ratio(3, 10);
    const Expr rho = add({pw(s("u"), 2), pw(s("v"), 2)});
    const SymbolicSystem torus{
        {add({mul({x(), unit}), neg(y())}), add({mul({y(), unit}), x()}),
         add({mul({p(), s("u")}), neg(mul({w, s("v")})), neg(mul({s("u"), rho}))}),
         add({mul({w, s("u")}), mul({p(), s("v")}), neg(mul({s("v"), rho}))})},
        {"x", "y", "u", "v"},
        {"p"}};
    const auto ns = orbit_normal_form(torus, Vec{1, 0, 0, 0}, 2 * std::numbers::pi, Vec{0}, 0,
                                      Type::neimark_sacker);
    t.expect(ns && near(ns->a, -4 * std::numbers::pi, 1e-4) && near(ns->frequency, 0.6 * std::numbers::pi, 1e-6) &&
                 ns->criticality == -1,
             "torus coefficient");

    // Strong resonances of x -> A x.
    const auto resonance = [&](std::int64_t a, std::int64_t b, std::int64_t c, std::int64_t d) {
        const SymbolicSystem map{{add({mul({n(a), x()}), mul({n(b), y()}), pw(x(), 2), mul({p(), x()})}),
                                  add({mul({n(c), x()}), mul({n(d), y()})})},
                                 {"x", "y"},
                                 {"p"}};
        const auto form = analyze_bifurcation(map, Vec{0, 0}, Vec{0}, 0, SystemKind::map);
        return form ? std::string{to_string(form->type)} : std::string{to_string_view(form.error())};
    };
    t.expect(resonance(1, 1, 0, 1) == "1:1 resonance", "1:1");
    t.expect(resonance(-1, 1, 0, -1) == "1:2 resonance", "1:2");
    t.expect(resonance(0, -1, 1, -1) == "1:3 resonance", "1:3");
    t.expect(resonance(0, -1, 1, 0) == "1:4 resonance", "1:4");
}

auto errors(TestContext& t) -> void {
    const SymbolicSystem f = scalar(add({p(), neg(pw(x(), 2))}));
    t.expect(analyze_bifurcation(f, Vec{0, 0}, Vec{0}, 0) == std::unexpected(MathError::domain_error), "size");
    t.expect(analyze_bifurcation(f, Vec{0}, Vec{0}, 1) == std::unexpected(MathError::domain_error), "parameter index");
    t.expect(!continue_equilibria(f, Vec{0}, Vec{-1}, 0), "no equilibrium near");
    t.expect(!continue_equilibria(f, Vec{1}, Vec{1}, 0, {.step = 0.0}), "step");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.bifurcation")
        .test("normal forms", normal_forms)
        .test("maps", maps)
        .test("continuation and switching", continuation)
        .test("units", units)
        .test("singular midpoint", singular_midpoint)
        .test("codimension two", codimension_two)
        .test("periodic orbits", periodic)
        .test("higher order", higher_order)
        .test("exact doubling", exact_doubling)
        .test("errors", errors)
        .run();
}
