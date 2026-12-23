// Tests for nimblecas.planar_systems: textbook systems with hand-derived answers (Perko,
// Differential Equations and Dynamical Systems, for the system at infinity), and the Van der Pol
// cycle from scipy 1.16 DOP853.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.mvpoly;
import nimblecas.odesolve;
import nimblecas.floquet;
import nimblecas.planar_systems;
import nimblecas.testing;

using namespace nimblecas;
using std::numbers::pi;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Type = EquilibriumType;

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return *BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d));
}
auto x(std::size_t n = 1) -> MvPoly { return MvPoly::variable("x", n); }
auto y(std::size_t n = 1) -> MvPoly { return MvPoly::variable("y", n); }
auto k(std::int64_t n, std::int64_t d = 1) -> MvPoly { return MvPoly::constant(q(n, d)); }
auto uni(std::vector<std::int64_t> c) -> BigRationalPoly {
    std::vector<BigRational> out;
    for (const auto v : c) {
        out.push_back(q(v));
    }
    return BigRationalPoly::from_coeffs(std::move(out));
}

auto types(const PlanarField& f) -> std::vector<Type> {
    std::vector<Type> out;
    if (const auto e = planar_equilibria(f)) {
        for (const auto& z : *e) {
            out.push_back(z.type);
        }
    }
    return out;
}

// r' = r (1 - r^2), theta' = 1.
auto circle_field() -> PlanarField {
    const MvPoly r2 = x(2) + y(2);
    return {x() - y() - x() * r2, x() + y() - y() * r2};
}
auto van_der_pol() -> PlanarField { return {y(), (k(1) - x(2)) * y() - x()}; }

auto equilibria(TestContext& t) -> void {
    const PlanarField duffing{y(), x() - x(3)};
    const auto e = planar_equilibria(duffing);
    t.expect(e && e->size() == 3, "three equilibria");
    t.expect(types(duffing) == std::vector<Type>{Type::center, Type::saddle, Type::center}, "Duffing");
    t.expect(types({y(), -x() - y()}) == std::vector<Type>{Type::stable_focus}, "focus");
    t.expect(types({x(), k(2) * y()}) == std::vector<Type>{Type::unstable_node}, "node");
    // Irrational coordinates.
    const PlanarField root2{x(2) - k(2), y()};
    const auto r = planar_equilibria(root2);
    t.expect(r && r->size() == 2 && std::abs(r->at(0).x_value + std::sqrt(2.0)) < 1e-12 &&
                 r->at(0).type == Type::saddle && r->at(1).type == Type::unstable_node,
             "at +-sqrt 2");
    // x = y = +-1/sqrt 2: neither coordinate rational.
    const auto s = planar_equilibria({x(2) + y(2) - k(1), x() - y()});
    t.expect(s && s->size() == 2 && std::abs(s->at(1).y_value - std::sqrt(0.5)) < 1e-12, "circle and line");
    const auto third = planar_equilibria({k(3) * x() - k(1), -y()});
    t.expect(third && third->at(0).x.lo == third->at(0).x.hi && third->at(0).x.lo == q(1, 3), "exactly 1/3");
    t.expect(types({x(2), -y()}) == std::vector<Type>{Type::saddle_node}, "saddle-node");
    t.expect(types({x(3), -y()}) == std::vector<Type>{Type::saddle}, "cubic saddle");
    t.expect(types({-x(3), -y()}) == std::vector<Type>{Type::stable_node}, "cubic node");
    t.expect(types({x(3), y()}) == std::vector<Type>{Type::unstable_node}, "cubic source");
    // Centre manifold y = x^2: the reduced equation is u' = u y - u^3 = 0 + higher terms.
    t.expect(planar_equilibria({x() * y() - x(3), -y() + x(2)}) == std::unexpected(MathError::not_implemented),
             "a parabola of rest points");
    t.expect(types({x() * y(), -y() + x(2)}) == std::vector<Type>{Type::saddle}, "u' = u^3, v attracting");
    t.expect(types({y(), x(2)}) == std::vector<Type>{Type::degenerate}, "nilpotent");
    const auto perko = planar_equilibria({x(2) + y(2) - k(1), k(5) * (x() * y() - k(1))});
    t.expect(perko && perko->empty(), "no equilibria");
    t.expect(planar_equilibria({x() * (y() - k(1)), y() - k(1)}) == std::unexpected(MathError::not_implemented),
             "a line y = 1");
    t.expect(planar_equilibria({x() * y(), x()}) == std::unexpected(MathError::not_implemented), "a line x = 0");
}

auto weak_foci(TestContext& t) -> void {
    const PlanarPoint origin{};
    const MvPoly r2 = x(2) + y(2);
    const auto stable = lyapunov_quantities({-y() - x() * r2, x() - y() * r2}, origin);
    t.expect(stable && stable->asymptotically_stable == DynamicsVerdict::proved &&
                 stable->values == std::vector<BigRational>{q(-2)},
             "eta_1 = -2");
    // dV/dt = 2 r^6 = 2 V^3.
    const auto second = lyapunov_quantities({-y() + x() * r2 * r2, x() + y() * r2 * r2}, origin);
    t.expect(second && second->asymptotically_stable == DynamicsVerdict::refuted &&
                 second->values == std::vector<BigRational>{q(0), q(2)},
             "second quantity");
    // det = 2: V = x^2 + 2 y^2 falls.
    const PlanarField skew{k(-2) * y() - x(3), x()};
    t.expect(types(skew) == std::vector<Type>{Type::stable_focus}, "irrational frequency");
    t.expect(types({k(2) * y() + x(3), -x()}) == std::vector<Type>{Type::unstable_focus}, "other orientation");
    t.expect(types({-y() + x() * y(), x() + x(2)}) == std::vector<Type>{Type::saddle, Type::center}, "reversible");
    const auto rev = planar_equilibria({-y() + y(2), x()});
    t.expect(rev && rev->at(0).type == Type::center && rev->at(0).proved, "centre by symmetry");
    const auto unknown = lyapunov_quantities({y(), -x()}, origin);
    t.expect(unknown && unknown->asymptotically_stable == DynamicsVerdict::undecided, "linear centre");
    t.expect(!lyapunov_quantities({x(), y()}, origin), "not a centre-focus");
}

auto indices(TestContext& t) -> void {
    const std::vector<PlanarPoint> square{{q(-1), q(-1)}, {q(1), q(-1)}, {q(1), q(1)}, {q(-1), q(1)}};
    const auto wind = [&](const PlanarField& f) { return winding_number(f, square).value_or(99); };
    t.expect(wind({x(), y()}) == 1 && wind({x(), -y()}) == -1, "node and saddle");
    t.expect(wind({x(2) - y(2), k(2) * x() * y()}) == 2, "z^2");
    t.expect(wind({x(3) - k(3) * x() * y(2), k(3) * x(2) * y() - y(3)}) == 3, "z^3");
    t.expect(wind({x(2), y()}) == 0, "saddle-node");
    t.expect(wind({k(1), k(0)}) == 0 && wind({k(0), k(1)}) == 0, "constant field");
    auto clockwise = square;
    std::ranges::reverse(clockwise);
    t.expect(winding_number({x(), y()}, clockwise).value_or(99) == -1, "reversed curve");
    t.expect(!winding_number({x() - k(1), y()}, square), "equilibrium on the curve");
    const PlanarField duffing{y(), x() - x(3)};
    t.expect(equilibrium_index(duffing, 0).value_or(9) == 1 && equilibrium_index(duffing, 1).value_or(9) == -1,
             "indices of Duffing");
}

auto criteria(TestContext& t) -> void {
    const PlanarRectangle big{q(-3), q(3), q(-3), q(3)};
    const PlanarField damped{y(), -x() - y() - y(3)};
    const auto d = dulac_test(damped, k(1), big);
    t.expect(d && d->no_periodic_orbit == DynamicsVerdict::proved && d->sign == -1, "Bendixson");
    t.expect(dulac_global(damped, k(1)).value_or(DynamicsVerdict::undecided) == DynamicsVerdict::proved, "global");
    const auto narrow = dulac_test(van_der_pol(), k(1), {q(-9, 10), q(9, 10), q(-4), q(4)});
    t.expect(narrow && narrow->no_periodic_orbit == DynamicsVerdict::proved && narrow->sign == 1, "|x| < 1");
    const auto wide = dulac_test(van_der_pol(), k(1), big);
    t.expect(wide && wide->no_periodic_orbit == DynamicsVerdict::undecided, "sign change");
    // (x - y)^2 + 1/100 needs subdivision: its Bernstein coefficients change sign on the whole box.
    const PlanarField bumpy{(x() - y()) * (x() - y()) * x() + k(1, 100) * x(), k(0)};
    const auto s = dulac_test({bumpy.p, k(2) * (x() - y()) * y() * x() - (x() - y()) * y(2) * k(0)}, k(1), big);
    t.expect(s.has_value(), "runs");
    const auto certified = dulac_test({k(1, 3) * x(3) - x(2) * y() + x() * y(2) + k(1, 100) * x(), k(0)}, k(1), big);
    t.expect(certified && certified->no_periodic_orbit == DynamicsVerdict::proved && certified->boxes.size() > 1,
             "subdivided certificate");
}

auto trapping(TestContext& t) -> void {
    const PlanarPoint origin{};
    const auto outer = *regular_polygon(origin, q(2), 16);
    const auto inner = *regular_polygon(origin, q(1, 2), 16);
    const auto ring = poincare_bendixson(circle_field(), outer, inner);
    t.expect(ring && ring->periodic_orbit == DynamicsVerdict::proved && !ring->backward, "annulus");
    const auto disc = poincare_bendixson(circle_field(), outer);
    t.expect(disc && disc->periodic_orbit == DynamicsVerdict::proved, "disc with a source");
    const auto reversed = poincare_bendixson({-circle_field().p, -circle_field().q}, outer, inner);
    t.expect(reversed && reversed->periodic_orbit == DynamicsVerdict::proved && reversed->backward, "backward");
    const auto away = poincare_bendixson(circle_field(), *regular_polygon(origin, q(3), 16), outer);
    t.expect(away && away->periodic_orbit == DynamicsVerdict::undecided, "no invariance");
    const auto sink = poincare_bendixson({-x(), -y()}, outer);
    t.expect(sink && sink->periodic_orbit == DynamicsVerdict::undecided, "a sink is not enough");
    const auto node = poincare_bendixson({x(), y()}, outer);
    t.expect(node && node->periodic_orbit == DynamicsVerdict::undecided && node->backward == false, "nor a source");
    const std::vector<PlanarPoint> bow{{q(0), q(0)}, {q(1), q(1)}, {q(1), q(0)}, {q(0), q(1)}};
    t.expect(!poincare_bendixson(circle_field(), bow), "not simple");
}

auto lienard(TestContext& t) -> void {
    const auto yes = [](std::vector<std::int64_t> f, std::vector<std::int64_t> g) {
        const auto r = lienard_theorem(uni(std::move(f)), uni(std::move(g)));
        return r && r->unique_limit_cycle == DynamicsVerdict::proved;
    };
    t.expect(yes({0, -3, 0, 1}, {0, 1}), "Van der Pol");
    t.expect(yes({0, -1, 0, 1}, {0, 1, 0, 1}), "cubic restoring force");
    t.expect(!yes({0, 1, 0, 1}, {0, 1}), "F positive");
    t.expect(!yes({0, -3, 0, 1}, {0, -1}), "g of the wrong sign");
    t.expect(!yes({0, 4, 0, -5, 0, 1}, {0, 1}), "two positive zeros");
    t.expect(!yes({1, -3, 0, 1}, {0, 1}), "not odd");
    // x (x^2 - 1) ((x^2 - 3)^2 + 1/10): positive beyond 1 but not monotonic.
    t.expect(!yes({0, -91, 0, 151, 0, -70, 0, 10}, {0, 1}), "F falls beyond its zero");
}

auto infinity_and_integrals(TestContext& t) -> void {
    const auto perko = equilibria_at_infinity({x(2) + y(2) - k(1), k(5) * (x() * y() - k(1))});
    t.expect(perko && !perko->all_points && perko->points.size() == 3, "three directions");
    if (perko && perko->points.size() == 3) {
        t.expect(perko->points.at(0).u_value == -2.0 && perko->points.at(0).type == Type::stable_node &&
                     perko->points.at(0).antipode == Type::unstable_node,
                 "node at u = -2");
        t.expect(perko->points.at(1).type == Type::saddle && perko->points.at(2).type == Type::stable_node,
                 "saddle at u = 0, node at u = 2");
    }
    const auto saddle = equilibria_at_infinity({x(), -y()});
    t.expect(saddle && saddle->points.size() == 2 && saddle->points.at(0).type == Type::stable_node &&
                 saddle->points.at(1).type == Type::unstable_node && saddle->points.at(1).chart == 2,
             "linear saddle");
    const auto star = equilibria_at_infinity({x(), y()});
    t.expect(star && star->all_points, "every direction");

    const PlanarField duffing{y(), x() - x(3)};
    const auto h = hamiltonian_of(duffing);
    t.expect(h && *h && **h == k(1, 2) * y(2) - k(1, 2) * x(2) + k(1, 4) * x(4), "Hamiltonian");
    t.expect(!*hamiltonian_of(van_der_pol()), "not Hamiltonian");
    const auto v = potential_of({k(2) * x() * y(), x(2) + k(3) * y(2)});
    t.expect(v && *v && **v == x(2) * y() + y(3), "potential");
    const auto integrals = first_integrals({x(), -y()}, 3);
    t.expect(integrals && integrals->size() == 1 && integrals->at(0) == x() * y(), "x y");
    const auto none = first_integrals(circle_field(), 4);
    t.expect(none && none->empty(), "a limit cycle allows none");
}

auto numerical(TestContext& t) -> void {
    const auto cycle = find_limit_cycle(van_der_pol(), {0.5, 0.0}, 40.0);
    t.expect(cycle && std::abs(cycle->period - 6.663286859323122) < 1e-8 &&
                 std::abs(cycle->multipliers.at(0).real() - 0.0008596950636040147) < 1e-8,
             "Van der Pol cycle");
    const auto back = find_limit_cycle({-circle_field().p, -circle_field().q}, {0.5, 0.0}, -12.0);
    t.expect(back && std::abs(back->period - 2 * pi) < 1e-8 && back->stability == FloquetStability::unstable,
             "repelling cycle");
    const auto r = poincare_return(circle_field(), {0, 0}, {1, 0}, 0.5);
    const double expected = 1.0 / std::sqrt(1.0 + 3.0 * std::exp(-4 * pi));
    t.expect(r && std::abs(r->s - expected) < 1e-8 && std::abs(r->time - 2 * pi) < 1e-8, "return map");
    const auto orbit = planar_orbit({y(), -x()}, {1, 0}, pi, 4);
    t.expect(orbit && orbit->size() == 5 && std::abs(orbit->back().x + 1) < 1e-8, "half circle");
    const auto lines = nullclines(circle_field(), {q(-2), q(2), q(-2), q(2)}, 5);
    t.expect(lines && !lines->p_zero.empty() && !lines->q_zero.empty(), "nullclines");
    if (lines) {
        for (const auto& z : lines->p_zero) {
            t.expect(std::abs(z.x - z.y - z.x * (z.x * z.x + z.y * z.y)) < 1e-9, "on the nullcline");
        }
    }
    const PlanarField duffing{y(), x() - x(3)};
    const auto s = separatrices(duffing, 1, 8.0, 10.0);
    t.expect(s && s->size() == 4, "four branches");
    if (s) {
        for (const auto& branch : *s) {
            for (const auto& z : branch.points) {
                const double h = z.y * z.y / 2 - z.x * z.x / 2 + std::pow(z.x, 4) / 4;
                t.expect(std::abs(h) < 1e-6, "on the homoclinic loop");
            }
        }
    }
    const OdeRhs pendulum = [](double, std::span<const double> z, std::span<double> d) -> Result<void> {
        d[0] = z[1];
        d[1] = -std::sin(z[0]) - 0.1 * z[1];
        return {};
    };
    const auto rest = smooth_equilibrium(pendulum, {0.2, 0.1});
    t.expect(rest && rest->type == Type::stable_focus && std::abs(rest->point.x) < 1e-8, "hanging");
    const auto top = smooth_equilibrium(pendulum, {3.0, 0.1});
    t.expect(top && top->type == Type::saddle && std::abs(top->point.x - pi) < 1e-8, "inverted");
}

auto errors(TestContext& t) -> void {
    t.expect(planar_equilibria({MvPoly::variable("z"), y()}) == std::unexpected(MathError::domain_error), "variable");
    t.expect(planar_equilibria({x(9), y()}) == std::unexpected(MathError::not_implemented), "degree");
    t.expect(!regular_polygon({}, q(0), 5), "radius");
    t.expect(!dulac_test(van_der_pol(), k(1), {q(1), q(0), q(0), q(1)}), "rectangle");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.planar_systems")
        .test("equilibria", equilibria)
        .test("weak foci and centres", weak_foci)
        .test("indices", indices)
        .test("Bendixson and Dulac", criteria)
        .test("Poincare-Bendixson", trapping)
        .test("Lienard", lienard)
        .test("infinity and integrals", infinity_and_integrals)
        .test("numerical", numerical)
        .test("errors", errors)
        .run();
}
