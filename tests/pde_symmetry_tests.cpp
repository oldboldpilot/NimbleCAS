// Tests for nimblecas.pde_symmetry. The symmetry groups are those of Olver, Applications of Lie Groups to
// Differential Equations: examples 2.41 (heat), 2.42 (Burgers), 2.44 (Korteweg-de Vries) and 4.36 (its laws).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.ratpoly.rational;
import nimblecas.reader;
import nimblecas.tensor_algebra.zero;
import nimblecas.pde_analysis;
import nimblecas.pde_symmetry;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto e(std::string_view s) -> Expr { return parse(s).value_or(Expr::symbol("missing")); }
auto pde(std::string_view s, std::vector<std::string> v = {"x", "t"}) -> Result<Pde> { return make_pde(e(s), std::move(v)); }
auto minus(const Expr& a, const Expr& b) -> Expr { return a.add(Expr::integer(-1).mul(b)); }
auto same(const Result<Expr>& a, std::string_view b) -> bool { return a.transform([&](const Expr& value) { return prove_zero(minus(value, e(b))) == Proof::yes; }).value_or(false); }
auto field(std::string_view x, std::string_view t, std::string_view u) -> PointSymmetry { return {.variables = {e(x), e(t)}, .unknown = e(u)}; }
const std::string_view kHeat = "u_t - u_xx";
const std::string_view kBurgers = "u_t + u*u_x - u_xx";
const std::string_view kKdv = "u_t + 6*u*u_x + u_xxx";

auto prolongations(TestContext& t) -> void {
    // Olver (2.52): the rotation of the (x, u) plane, u_x: 1 + u_x^2, u_xx: 3 u_x u_xx.
    t.with(pde("u_xx", {"x"}), "pde gives a value", [&](const Pde& line) {
        const PointSymmetry rotation{.variables = {e("-u")}, .unknown = e("x")};
        t.expect(same(prolongation_coefficient(line, rotation, {1}), "1 + u_x^2"), "u_x");
        t.expect(same(prolongation_coefficient(line, rotation, {2}), "3*u_x*u_xx"), "u_xx");
        t.expect(is_lie_symmetry(line, rotation) == Proof::yes, "straight lines stay straight");
    });
    // The projective symmetry of the heat equation, and Galilean boosts.
    t.expect_that(pde(kHeat), [&](const auto& value) { return is_lie_symmetry(value, field("4*t*x", "4*t^2", "-(x^2 + 2*t)*u")) == Proof::yes; }, "projective");
    t.expect_that(pde(kHeat), [&](const auto& value) { return is_lie_symmetry(value, field("2*t", "0", "-x*u")) == Proof::yes; }, "Galilean");
    t.expect_that(pde(kHeat), [&](const auto& value) { return is_lie_symmetry(value, field("2*t", "0", "x*u")) == Proof::no; }, "the wrong sign");
    t.expect_that(pde("u_xt - exp(u)"), [&](const auto& value) {
        return is_lie_symmetry(value, field("sin(x)", "0", "-cos(x)")) == Proof::yes;
    }, "Liouville: any function of x");
}
auto groups(TestContext& t) -> void {
    const auto count = [](const Pde& p, std::size_t degree) { return lie_point_symmetries(p, degree).transform([&](const auto& value) { return value.size(); }); };
    // The heat equation has 6, one of them cubic, and the solutions 1, x, x^2 + 2t, x^3 + 6xt.
    t.expect(pde(kHeat).and_then([&](const auto& value) { return count(value, 2); }) == 5 + 3 && pde(kHeat).and_then([&](const auto& value) { return count(value, 3); }) == 6 + 4, "heat");
    t.expect(pde(kKdv).and_then([&](const auto& value) { return count(value, 1); }) == 4 && pde(kKdv).and_then([&](const auto& value) { return count(value, 3); }) == 4, "Korteweg-de Vries");
    t.expect(pde(kBurgers).and_then([&](const auto& value) { return count(value, 2); }) == 5 && pde(kBurgers).and_then([&](const auto& value) { return count(value, 3); }) == 5, "Burgers");
    // Laplace in space: 10 conformal fields, u d/du, and the 9 harmonic polynomials of degree <= 2.
    t.expect(pde("u_xx + u_yy + u_zz", {"x", "y", "z"}).and_then([&](const auto& value) { return count(value, 2); }) == 20, "Laplace");
    t.expect_that(pde("u_t - a*u_xx"), [&](const auto& value) {
        return lie_point_symmetries(value, 1) .error_or(MathError::overflow) == MathError::domain_error;
    }, "a parameter");
}
auto algebras(TestContext& t) -> void {
    t.with(pde(kKdv), "pde gives a value", [&](const Pde& kdv) {
        const std::vector basis{field("1", "0", "0"), field("0", "1", "0"), field("6*t", "0", "1"), field("x", "3*t", "-2*u")};
        t.with(symmetry_algebra(kdv, basis), "symmetry_algebra gives a value", [&](const auto& c) {
            const auto q = [](std::int64_t k) { return Rational::from_int(k); };
            // [d_t, G] = 6 d_x, [d_x, S] = d_x, [d_t, S] = 3 d_t, [G, S] = -2 G.
            t.expect(c.at(1).at(2) == std::vector{q(6), q(0), q(0), q(0)}, "[d_t, G]");
            t.expect(c.at(0).at(3) == std::vector{q(1), q(0), q(0), q(0)}, "[d_x, S]");
            t.expect(c.at(1).at(3) == std::vector{q(0), q(3), q(0), q(0)}, "[d_t, S]");
            t.expect(c.at(2).at(3) == std::vector{q(0), q(0), q(-2), q(0)}, "[G, S]");
        });
        t.expect(symmetry_algebra(kdv, std::array{field("x^2", "0", "0"), field("x^3", "0", "0")}).error_or(MathError::overflow) == MathError::domain_error,
                 "x^4 d_x is outside");
        t.expect(symmetry_algebra(kdv, std::array{field("1", "0", "0"), field("2", "0", "0")}).error_or(MathError::overflow) == MathError::domain_error,
                 "dependent fields");
    });
}
auto determining(TestContext& t) -> void {
    t.with(pde(kHeat).and_then([&](const auto& value) { return determining_equations(value); }), "pde gives a value", [&](const auto& list) {
        const auto contains = [&](std::string_view s) { return std::ranges::any_of(list, [&](const Expr& f) { return same(f, s) || same(f.mul(e("-1")), s); }); };
        // Olver, table after (2.55): xi2_u = 0, xi2_x = 0, and phi_t = phi_xx.
        t.expect(contains("xi2_u") && contains("xi2_x + u_x*0"), "the time does not depend on x and u");
        t.expect(contains("phi_t - phi_xx"), "phi solves the heat equation");
        t.expect(contains("phi_uu - 2*xi1_xu") || contains("phi_uu/2 - xi1_xu") || contains("xi1_xu - phi_uu/2"), "the coefficient of u_x^2");
    });
}
auto laws(TestContext& t) -> void {
    t.with(pde(kKdv), "pde gives a value", [&](const Pde& kdv) {
        t.expect(same(euler_operator(kdv, e("u_x^2/2 - u^3")), "-u_xx - 3*u^2"), "Euler operator");
        t.expect(same(euler_operator(kdv, e("u*u_x + u_t")), "0"), "a divergence");
        t.expect(divergence_potential(kdv, e("u_x^2")).error_or(MathError::overflow) == MathError::domain_error, "not a divergence");
        // Mass, momentum and Galilean; then the energy, whose multiplier 3 u^2 + u_xx has order 2.
        t.with(zip_results(conservation_laws(kdv, 2, 0), conservation_laws(kdv, 2, 2)), "conservation_laws gives a value", [&](const auto& made) {
            const auto& [three, four] = made;
            t.expect(three.size() == 3 && four.size() == 4, std::format("{} and {}", three.size(), four.size()));
            t.expect(std::ranges::any_of(four, [](const ConservationLaw& l) { return !free_of(l.multiplier, Expr::symbol("u_xx")); }), "the energy");
            for (const auto& l : four) {
                t.with(zip_results(jet_derivative(kdv, l.fluxes.front(), 0), jet_derivative(kdv, l.fluxes.back(), 1)), "jet_derivative gives a value", [&](const auto& made) {
                    const auto& [dx, dt] = made;
                    t.expect(prove_zero(minus(dx.add(dt), l.multiplier.mul(kdv.equation))) == Proof::yes, l.multiplier.to_string());
                });
            }
        });
    });
    t.expect_that(pde(kBurgers).and_then([&](const auto& value) { return conservation_laws(value, 2, 0); }), [&](const auto& got) {
        return got.size() == 1;
    }, "Burgers conserves the integral of u only");
}
auto noether(TestContext& t) -> void {
    // The Klein-Gordon Lagrangian: time translation gives the energy u_t^2/2 + u_x^2/2 + m^2 u^2/2.
    t.with(pde("0"), "pde gives a value", [&](const Pde& space) {
        const Expr l = e("u_t^2/2 - u_x^2/2 - m^2*u^2/2");
        t.with(noether_law(space, l, field("0", "1", "0")), "noether_law gives a value", [&](const auto& energy) {
            t.expect(same(energy.multiplier, "-u_t"), "the characteristic");
            // Densities agree up to a derivative in x: E_x of the difference vanishes.
            t.with(euler_operator(space, minus(energy.fluxes.back(), e("u_t^2/2 + u_x^2/2 + m^2*u^2/2"))), "euler_operator gives a value", [&](const auto& gap) {
                t.expect(prove_zero(gap) == Proof::yes, energy.fluxes.back().to_string());
            });
        });
        t.expect(noether_law(space, l, field("t", "x", "0")).has_value(), "a Lorentz boost");
        t.expect(noether_law(space, l, field("x", "t", "0")).error_or(MathError::overflow) == MathError::domain_error, "the mass breaks scaling");
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.pde_symmetry")
        .test("prolongations", prolongations)
        .test("groups", groups)
        .test("algebras", algebras)
        .test("determining equations", determining)
        .test("conservation laws", laws)
        .test("Noether", noether)
        .run();
}
