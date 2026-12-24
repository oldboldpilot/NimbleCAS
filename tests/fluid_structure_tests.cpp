// Tests for nimblecas.fluid_structure against solutions of the equations in closed form, derived at the case.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.finite_elements;
import nimblecas.fluid_structure;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto lower_half(const FePoint& x) -> bool { return x[1] < 1.0; }
auto gap(const FluidStructureFlow& f) -> double {
    return std::ranges::fold_left(f.states, 0.0, [&](double m, const FluidStructureState& s) { return std::max(m, std::abs(s.energy - f.states.front().energy - s.supplied + s.dissipated)); });
}
// The largest distance of a field at the nodes from the one given, over those that `where` holds for.
auto miss(const FeSpace& space, const std::vector<FePoint>& have, const FeVector& want, const std::function<bool(const FePoint&)>& where) -> double {
    double out = have.size() == space.nodes.size() ? 0.0 : 1e9;
    for (std::size_t i = 0; i < space.nodes.size() && out < 1e9; ++i) {
        const FePoint w = where(space.nodes[i]) ? want(space.nodes[i]) : have[i];
        for (std::size_t a = 0; a < 3; ++a) {
            out = std::max(out, std::abs(have[i].at(a) - w.at(a)));
        }
    }
    return out;
}

// Shear waves in a fluid layer 1 < y < 2 with a free surface on an elastic layer 0 < y < 1 with a fixed base: the velocity is
// exp(s t) sinh(q y) in the body and exp(s t) B cosh(r (2 - y)) in the fluid, with q = s sqrt(body density / mu) and r = sqrt(density s / viscosity). One
// velocity and one shear stress at y = 1 give (mu q / s) cosh q cosh r + viscosity r sinh r sinh q = 0.
auto shear_waves(TestContext& t) -> void {
    using Complex = std::complex<double>;
    const FluidStructureProblem m{.fluid_density = 1, .viscosity = 0.3, .body_density = 2, .lame_lambda = 1, .lame_mu = 4, .body = lower_half};
    const auto q = [&](Complex s) { return s / std::numbers::sqrt2; };
    const auto r = [&](Complex s) { return std::sqrt(s / 0.3); };
    const auto dispersion = [&](Complex s) { return 4.0 * q(s) / s * std::cosh(q(s)) * std::cosh(r(s)) + 0.3 * r(s) * std::sinh(r(s)) * std::sinh(q(s)); };
    Complex s{-0.2, 2.0};
    for (int round = 0; round < 60; ++round) {
        const Complex h{1e-6, 0.0};
        s -= dispersion(s) * 2.0 * h / (dispersion(s + h) - dispersion(s - h));
    }
    t.expect(std::abs(dispersion(s)) < 1e-9 && s.real() < 0.0 && s.imag() > 0.5, std::format("a rate {} + {} i", s.real(), s.imag()));
    const Complex top = std::sinh(q(s)) / std::cosh(r(s));
    const auto shape = [&](const FePoint& x) { return x[1] <= 1.0 ? std::sinh(q(s) * x[1]) : top * std::cosh(r(s) * (2.0 - x[1])); };
    const auto v = [&](const FePoint& x, double time) { return FePoint{std::real(shape(x) * std::exp(s * time)), 0.0, 0.0}; };
    const auto u = [&](const FePoint& x, double time) { return FePoint{std::real(shape(x) / s * std::exp(s * time)), 0.0, 0.0}; };
    FluidStructureProblem p = m;
    p.velocity = [&](const FePoint& x, double time) { return std::optional{v(x, time)}; };
    p.first_velocity = [&](const FePoint& x) { return v(x, 0.0); };
    p.first_displacement = [&](const FePoint& x) { return u(x, 0.0); };
    std::vector<double> errors;
    for (const std::size_t n : {2, 4}) {
        t.with(rectangle_mesh(1, 2, n, 2 * n).and_then([&](const SimplexMesh& mesh) { return solve_fluid_structure(mesh, p, {.end = 1.5, .steps = 15 * n}); }), "waves", [&](const FluidStructureFlow& f) {
            const FluidStructureState& last = f.states.back();
            errors.push_back(std::max(miss(f.space, last.velocity, [&](const FePoint& x) { return v(x, 1.5); }, [](const FePoint&) { return true; }),
                                      miss(f.space, last.displacement, [&](const FePoint& x) { return u(x, 1.5); }, [](const FePoint& x) { return x[1] <= 1.0; })));
            t.expect(gap(f) < 1e-11 && last.dissipated > 0.0 && last.time == 1.5, std::format("energy off by {}", gap(f)));
            t.expect(std::ranges::all_of(last.pressure, [](double x) { return std::abs(x) < 0.05; }), "shear makes no pressure");
        });
    }
    t.expect(errors.size() == 2 && errors.back() < 5e-3 && errors.back() < 0.4 * errors.front(), errors.size() == 2 ? std::format("errors {} and {}", errors.front(), errors.back()) : "no errors");
}

auto at_rest(TestContext& t) -> void {
    // Fluid of the weight 2 over a body between walls, with large damped steps: at the end nothing moves, and the pressure is that of
    // the height above, 2 (2 - y).
    const FluidStructureProblem p{.fluid_density = 1, .viscosity = 1, .body_density = 1, .lame_lambda = 3, .lame_mu = 2, .body = lower_half, .force = [](const FePoint& x, double) { return FePoint{0.0, x[1] < 1.0 ? -3.0 : -2.0, 0.0}; },
                                  .velocity = [](const FePoint& x, double) { return x[1] == 0.0 || (x[1] > 1.0 && x[1] < 2.0) ? std::optional{FePoint{}} : std::nullopt; }};
    t.with(rectangle_mesh(1, 2, 4, 8).and_then([&](const SimplexMesh& mesh) { return solve_fluid_structure(mesh, p, {.end = 400.0, .steps = 100, .theta = 1.0}); }), "a pool", [&](const FluidStructureFlow& f) {
        const FluidStructureState& last = f.states.back();
        const double still = std::ranges::fold_left(last.velocity, 0.0, [](double m, const FePoint& v) { return std::max({m, std::abs(v[0]), std::abs(v[1])}); });
        t.expect(still < 1e-8, std::format("a velocity {} is left", still));
        // At rest the pressure is that of the height, whatever the body does.
        double off = 0.0;
        for (std::size_t i = 0; i < f.space.mesh.vertices.size(); ++i) {
            const double y = f.space.mesh.vertices[i][1];
            off = std::max(off, y >= 1.0 ? std::abs(last.pressure.at(i) - 2.0 * (2.0 - y)) : std::abs(last.pressure.at(i)));
        }
        t.expect(off < 1e-6, std::format("the pressure is off by {}", off));
        t.expect(last.energy > 0.0 && last.displacement.size() == f.space.nodes.size(), "the body is pressed");
    });
}

auto refusals(TestContext& t) -> void {
    t.with(rectangle_mesh(1, 2, 2, 4), "mesh", [&](const SimplexMesh& mesh) {
        t.expect_error(solve_fluid_structure(mesh, {.viscosity = 0.0, .body = lower_half}, {}), MathError::domain_error, "no viscosity");
        t.expect_error(solve_fluid_structure(mesh, {.body_density = -1.0, .body = lower_half}, {}), MathError::domain_error, "a negative density");
        t.expect_error(solve_fluid_structure(mesh, {.body = lower_half}, {.end = -1.0}), MathError::domain_error, "backwards in time");
        t.expect_error(solve_fluid_structure(SimplexMesh{}, {.body = lower_half}, {}), MathError::domain_error, "no mesh");
        t.expect_error(solve_fluid_structure(mesh, {.velocity = [](const FePoint&, double) { return std::optional{FePoint{}}; }}, {.steps = 1}), MathError::domain_error, "a fluid held all round has any pressure");
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.fluid_structure")
        .test("shear waves in two layers", shear_waves)
        .test("a pool at rest", at_rest)
        .test("what is refused", refusals)
        .run();
}
