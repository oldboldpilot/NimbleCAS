// Tests for nimblecas.thermo_elasticity against solutions of the equations in closed form, derived at the case.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.finite_elements;
import nimblecas.thermo_elasticity;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using States = std::vector<ThermoElasticState>;

auto space_on(const Result<SimplexMesh>& mesh, std::size_t degree) -> FeSpace {
    return mesh.and_then([&](const SimplexMesh& m) { return make_space(m, degree); }).value_or(FeSpace{});
}
// The largest distance of the fields from those given, over the nodes.
auto miss(const FeSpace& space, const ThermoElasticState& s, const FeVector& u, const FeScalar& w) -> double {
    double out = s.displacement.size() == space.nodes.size() && s.change.size() == space.nodes.size() ? 0.0 : 1e9;
    for (std::size_t i = 0; i < space.nodes.size() && out < 1e9; ++i) {
        const FePoint want = u(space.nodes[i]);
        for (std::size_t a = 0; a < 3; ++a) {
            out = std::max(out, std::abs(s.displacement[i].at(a) - want.at(a)));
        }
        out = std::max(out, std::abs(s.change[i] - w(space.nodes[i])));
    }
    return out;
}
auto gap(const States& all) -> double {
    return std::ranges::fold_left(all, 0.0, [&](double m, const ThermoElasticState& s) { return std::max(m, std::abs(s.energy - all.front().energy - s.supplied + s.dissipated)); });
}

auto squeezed(TestContext& t) -> void {
    // Pressed together evenly without heat: capacity w = -T0 beta (div u - 0), with div u = -0.02 t in the plane and beta =
    // (3 + 4) 0.1 = 0.7: w = 300 0.7 0.02 t / 2 = 2.1 t. Linear fields, so the elements have them exactly.
    const ThermoElasticMaterial m{.lame_lambda = 1, .lame_mu = 2, .expansion = 0.1, .conductivity = 5, .capacity = 2, .reference = 300};
    const FeSpace space = space_on(rectangle_mesh(2, 1, 3, 2), 1);
    const auto pressed = [](const FePoint& x, double time) { return FePoint{-0.01 * time * x[0], -0.01 * time * x[1], 0.0}; };
    t.with(solve_thermo_elasticity(space, {.material = m, .displacement = [&](const FePoint& x, double time) { return std::optional{pressed(x, time)}; }}, {.end = 3.0, .steps = 7}), "the plane", [&](const States& all) {
        t.expect(all.size() == 8 && miss(space, all.back(), [&](const FePoint& x) { return pressed(x, 3.0); }, [](const FePoint&) { return 6.3; }) < 1e-10, "strain heats the body");
        t.expect(gap(all) < 1e-9 * all.back().energy && all.back().supplied > 0.0, "the work is what is stored");
    });
}

auto heated(TestContext& t) -> void {
    // Warmer by 10 and held so that it can expand: u = 0.01 10 x and no stress at all. Nothing changes after that.
    const ThermoElasticMaterial m{.lame_lambda = 3, .lame_mu = 1, .expansion = 0.01, .conductivity = 1, .capacity = 1, .reference = 100};
    const FeSpace space = space_on(box_mesh({1, 2, 1}, {1, 2, 1}), 2);
    const auto wide = [](const FePoint& x) { return FePoint{0.1 * x[0], 0.1 * x[1], 0.1 * x[2]}; };
    const ThermoElasticProblem p{.material = m, .displacement = [&](const FePoint& x, double) { return x[0] == 0.0 ? std::optional{wide(x)} : std::nullopt; }, .first_change = [](const FePoint&) { return 10.0; }};
    t.with(solve_thermo_elasticity(space, p, {.end = 1.0, .steps = 3}), "space", [&](const States& all) {
        t.expect(miss(space, all.front(), wide, [](const FePoint&) { return 10.0; }) < 1e-11 && miss(space, all.back(), wide, [](const FePoint&) { return 10.0; }) < 1e-10, "heat strains the body");
        t.expect_that(thermo_elastic_stress(space, m, all.back(), 0), [](const auto& s) { return std::ranges::all_of(s, [](const auto& row) { return std::ranges::all_of(row, [](double v) { return std::abs(v) < 1e-10; }); }); }, "without stress");
        t.expect_error(thermo_elastic_stress(space, m, all.back(), 1000), MathError::domain_error, "a cell that does not exist");
    });
}

// A wave between two walls loses its energy to the heat that flows between its warm and cold halves:
// u = Re(exp(s t)) sin(k x), w = Re(W exp(s t)) cos(k x) with (density s^2 + M k^2)(capacity s + conductivity k^2) + T0 beta^2 k^2 s = 0, where
// M = lambda + 2 mu, and W = -T0 beta k s / (capacity s + conductivity k^2).
auto damped(TestContext& t) -> void {
    using Complex = std::complex<double>;
    const ThermoElasticMaterial m{.lame_lambda = 1, .lame_mu = 1, .expansion = 0.1, .conductivity = 0.1, .capacity = 1, .reference = 2, .density = 1};
    const double beta = 0.5;
    const double k = std::numbers::pi;
    const double diffusion = 0.1 * k * k;
    Complex s{0.0, std::sqrt(3.0) * k};
    for (int round = 0; round < 50; ++round) {
        const Complex value = (s * s + 3.0 * k * k) * (s + diffusion) + 2.0 * beta * beta * k * k * s;
        const Complex slope = 2.0 * s * (s + diffusion) + s * s + 3.0 * k * k + 2.0 * beta * beta * k * k;
        s -= value / slope;
    }
    const Complex warm = -2.0 * beta * k * s / (s + diffusion);
    const auto u = [&](const FePoint& x, double time) { return FePoint{std::real(std::exp(s * time)) * std::sin(k * x[0]), 0.0, 0.0}; };
    const auto w = [&](const FePoint& x, double time) { return std::real(warm * std::exp(s * time)) * std::cos(k * x[0]); };
    const ThermoElasticProblem p{.material = m, .displacement = [&](const FePoint& x, double time) { return std::optional{u(x, time)}; }, .first_displacement = [&](const FePoint& x) { return u(x, 0.0); },
                                 .first_velocity = [&](const FePoint& x) { return FePoint{std::real(s) * std::sin(k * x[0]), 0.0, 0.0}; }, .first_change = [&](const FePoint& x) { return w(x, 0.0); }};
    std::vector<double> errors;
    for (const std::size_t n : {4, 8}) {
        const FeSpace space = space_on(rectangle_mesh(1, 0.5, n, n / 2), 2);
        t.with(solve_thermo_elasticity(space, p, {.end = 1.0, .steps = 20 * n}), "a wave", [&](const States& all) {
            errors.push_back(miss(space, all.back(), [&](const FePoint& x) { return u(x, 1.0); }, [&](const FePoint& x) { return w(x, 1.0); }));
            t.expect(gap(all) < 1e-10 && all.back().dissipated > 0.01, std::format("energy off by {} with {} dissipated", gap(all), all.back().dissipated));
        });
    }
    t.expect(errors.size() == 2 && errors.back() < 1e-2 && errors.back() < 0.35 * errors.front(), errors.size() == 2 ? std::format("errors {} and {}", errors.front(), errors.back()) : "no errors");
}

auto refusals(TestContext& t) -> void {
    const FeSpace space = space_on(rectangle_mesh(1, 1, 2, 2), 1);
    const auto held = [](const FePoint& x, double) { return x[0] == 0.0 ? std::optional{FePoint{}} : std::nullopt; };
    t.expect_error(solve_thermo_elasticity(space, {}, {}), MathError::domain_error, "nothing held");
    t.expect_error(solve_thermo_elasticity(space, {.material = {.lame_mu = 0.0}, .displacement = held}, {}), MathError::domain_error, "no shear modulus");
    t.expect_error(solve_thermo_elasticity(space, {.material = {.reference = 0.0}, .displacement = held}, {}), MathError::domain_error, "an absolute temperature of 0");
    t.expect_error(solve_thermo_elasticity(space, {.displacement = held}, {.theta = 0.4}), MathError::domain_error, "an unstable method");
    t.expect_error(solve_thermo_elasticity(FeSpace{}, {.displacement = held}, {}), MathError::domain_error, "no space");
    t.expect_error(solve_thermo_elasticity(space, {.heat = [](const FePoint&, double) { return std::numeric_limits<double>::infinity(); }, .displacement = held}, {}), MathError::domain_error, "infinite heat");
    t.expect_error(solve_thermo_elasticity(space, {.displacement = [](const FePoint& x, double time) { return x[0] == 0.0 || time > 0.5 ? std::optional{FePoint{}} : std::nullopt; }}, {}), MathError::domain_error, "other nodes held later");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.thermo_elasticity")
        .test("strain heats", squeezed)
        .test("heat strains", heated)
        .test("a damped wave", damped)
        .test("what is refused", refusals)
        .run();
}
