// Tests for nimblecas.finite_elements. Known answers: solutions chosen first (manufactured), for which the observed
// order of convergence is compared with the theory, and polynomials that the elements hold exactly.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.stationary;
import nimblecas.sparse_solvers;
import nimblecas.finite_elements;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using std::numbers::pi;

namespace {

auto near(TestContext& t, double got, double want, double absolute, std::string_view what) -> void {
    t.expect(std::abs(got - want) <= absolute, std::format("{}: {}, not {}", what, got, want));
}
auto order(TestContext& t, double coarse, double fine, double want, std::string_view what) -> void {
    const double seen = std::log2(coarse / fine);
    t.expect(seen > want - 0.25 && seen < want + 0.6, std::format("{}: order {}, not {}", what, seen, want));
}
auto largest(const FeSpace& space, const std::vector<double>& u, const FeScalar& exact) -> double {
    double out = 0;
    for (const auto& [x, v] : std::views::zip(space.nodes, u)) {
        out = std::max(out, std::abs(v - exact(x)));
    }
    return out;
}

auto meshes(TestContext& t) -> void {
    const auto square = check_mesh(rectangle_mesh(2, 1, 4, 3).value()).value();
    t.expect(square.boundary_facets == 14, "boundary edges");
    near(t, square.measure, 2, 1e-14, "area");
    const auto box = check_mesh(box_mesh({1, 2, 3}, {2, 2, 2}).value()).value();
    t.expect(box.boundary_facets == 48, "boundary triangles");
    near(t, box.measure, 6, 1e-13, "volume");
    const auto disk = disk_mesh(1, 8).value();
    t.expect(disk.cells.size() == 384, "6 n^2 cells");
    near(t, check_mesh(disk).value().measure, 24 * std::sin(pi / 24), 1e-13, "a polygon with 48 corners");
    const auto corner = select_cells(rectangle_mesh(2, 2, 4, 4).value(), [](const FePoint& p) { return p.front() < 1 || p.at(1) < 1; }).value();
    near(t, check_mesh(corner).value().measure, 3, 1e-13, "an L");
    // The shape of an equilateral triangle: 2 r / s with r = s / (2 sqrt 3).
    near(t, check_mesh({.vertices = {{0, 0, 0}, {1, 0, 0}, {0.5, std::sqrt(0.75), 0}}, .cells = {{0, 1, 2}}}).value().shape, 1 / std::sqrt(3.0), 1e-14, "equilateral");
    t.expect(check_mesh({.vertices = {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}, .cells = {{0, 1, 2}}}).error_or(MathError::overflow) == MathError::domain_error, "a flat cell");
    // Repeated bisection at a corner and Bey's refinement keep the shapes.
    auto mesh = rectangle_mesh(1, 1, 2, 2).value();
    for (int k = 0; k < 12; ++k) {
        mesh = bisect_cells(mesh, std::array{0UZ}).value().mesh;
    }
    const auto fine = check_mesh(mesh).value();
    t.expect(fine.shape > 0.2 && fine.boundary_facets > 8, "bisection");
    near(t, fine.measure, 1, 1e-13, "bisection keeps the area");
    auto cubes = box_mesh({1, 1, 1}, {1, 1, 1}).value();
    const double shape = check_mesh(cubes).value().shape;
    for (int k = 0; k < 3; ++k) {
        cubes = refine_mesh(cubes).value().mesh;
    }
    t.expect(cubes.cells.size() == 6 * 512, "eight for each");
    near(t, check_mesh(cubes).value().shape, shape, 1e-12, "Kuhn's tetrahedra are kept");
}

struct Manufactured {
    FeScalar u;
    FeVector gradient;
    EllipticProblem problem;
};
// u = exp(x) sin(2 y + z), a = 1 + x, b = (1, 2, 0), c = 3, with values on x = 0 and Robin conditions elsewhere.
auto manufactured(std::size_t dimension) -> Manufactured {
    Manufactured m;
    m.u = [](const FePoint& p) { return std::exp(p.front()) * std::sin(2 * p.at(1) + p.back()); };
    m.gradient = [dimension](const FePoint& p) -> FePoint {
        const auto& [x, y, z] = p;
        const double c = std::exp(x) * std::cos(2 * y + z);
        return {std::exp(x) * std::sin(2 * y + z), 2 * c, dimension == 3 ? c : 0};
    };
    m.problem.diffusion = [](const FePoint& p) { return 1 + p.front(); };
    m.problem.velocity = [](const FePoint&) { return FePoint{1, 2, 0}; };
    m.problem.reaction = [](const FePoint&) { return 3.0; };
    const auto [u, gradient, unused] = m;
    m.problem.source = [=](const FePoint& p) {
        const double laplacian = (dimension == 3 ? 1 - 4 - 1 : 1 - 4) * u(p);
        const auto [gx, gy, gz] = gradient(p);
        return -(1 + p.front()) * laplacian - gx + gx + 2 * gy + 3 * u(p);
    };
    m.problem.dirichlet = [=](const FePoint& p) { return p.front() == 0 ? std::optional{u(p)} : std::nullopt; };
    m.problem.robin = [](const FePoint&) { return 2.0; };
    m.problem.flux = [=](const FePoint& p) {
        FePoint n{};
        for (const auto& [slot, x] : std::views::zip(n, p) | std::views::take(dimension)) {
            // A quadrature point of a facet lies inside it, so on one side only.
            slot = std::abs(x) < 1e-9 ? -1 : std::abs(x - 1) < 1e-9 ? 1 : 0;
        }
        const FePoint g = gradient(p);
        return (1 + p.front()) * std::transform_reduce(n.begin(), n.end(), g.begin(), 0.0) + 2 * u(p);
    };
    return m;
}
auto elliptic(TestContext& t) -> void {
    for (const std::size_t dimension : {2UZ, 3UZ}) {
        const auto m = manufactured(dimension);
        for (const std::size_t degree : {1UZ, 2UZ}) {
            std::vector<FeError> errors;
            for (const std::size_t n : dimension == 2 ? std::array{8UZ, 16UZ} : std::array{3UZ, 6UZ}) {
                const auto mesh = dimension == 2 ? rectangle_mesh(1, 1, n, n) : box_mesh({1, 1, 1}, {n, n, n});
                const auto space = make_space(*mesh, degree).value();
                errors.push_back(fe_error(space, solve_elliptic(space, m.problem).value(), m.u, m.gradient).value());
            }
            const auto p = static_cast<double>(degree);
            order(t, errors.front().l2, errors.back().l2, p + 1, std::format("L2, degree {} in dimension {}", degree, dimension));
            order(t, errors.front().gradient, errors.back().gradient, p, std::format("gradient, degree {} in dimension {}", degree, dimension));
        }
    }
    // -Delta u = 1 on the unit square: u(1/2, 1/2) = 0.0736713532... (Timoshenko, torsion of a square bar).
    const auto space = make_space(rectangle_mesh(1, 1, 24, 24).value(), 2).value();
    EllipticProblem torsion{.source = [](const FePoint&) { return 1.0; }, .dirichlet = [](const FePoint&) { return std::optional{0.0}; }};
    const auto u = solve_elliptic(space, torsion).value();
    near(t, evaluate_fe(space, u, {0.5, 0.5, 0}).value(), 0.0736713532, 2e-7, "torsion");
    torsion.dirichlet = {};
    t.expect(solve_elliptic(space, torsion).error_or(MathError::overflow) == MathError::domain_error, "pure Neumann");
}
auto upwinding(TestContext& t) -> void {
    // A boundary layer at x = 1 much thinner than a cell. In one dimension this tau gives the exact values at the
    // nodes, and so it does here for a solution that depends on x only, when all diagonals have the same direction.
    auto mesh = rectangle_mesh(1, 1, 10, 10).value();
    mesh.cells.clear();
    for (std::size_t j = 0; j < 10; ++j) {
        for (std::size_t i = 0; i < 10; ++i) {
            const std::size_t a = i + 11 * j;
            mesh.cells.push_back({a, a + 1, a + 12});
            mesh.cells.push_back({a, a + 12, a + 11});
        }
    }
    const auto space = make_space(mesh, 1).value();
    const auto exact = [](const FePoint& p) { return std::expm1((p.front() - 1) / 1e-3) / std::expm1(-1 / 1e-3); };
    EllipticProblem layer{.diffusion = [](const FePoint&) { return 1e-3; }, .velocity = [](const FePoint&) { return FePoint{1, 0, 0}; },
                          .dirichlet = [&](const FePoint& p) { return std::optional{exact(p)}; }};
    const double wild = largest(space, solve_elliptic(space, layer).value(), exact);
    layer.streamline = true;
    const double calm = largest(space, solve_elliptic(space, layer).value(), exact);
    t.expect(wild > 0.2 && calm < 1e-9, std::format("errors {} and {}", wild, calm));
}
auto evolution(TestContext& t) -> void {
    // u = (1 + x^2 + y) sin t is held exactly in space by degree 2, so the error is that of the time step.
    const auto space = make_space(rectangle_mesh(1, 1, 2, 2).value(), 2).value();
    const auto shape = [](const FePoint& p) { return 1 + p.front() * p.front() + p.at(1); };
    const auto at = [=](double time, double rate) {
        return EllipticProblem{.source = [=](const FePoint& p) { return shape(p) * rate - 2 * std::sin(time); },
                               .dirichlet = [=](const FePoint& p) { return std::optional{shape(p) * std::sin(time)}; }};
    };
    for (const auto& [theta, want] : {std::pair{0.5, 2.0}, std::pair{1.0, 1.0}}) {
        std::vector<double> errors;
        for (const std::size_t steps : {10UZ, 20UZ}) {
            const auto u = solve_parabolic(space, {.at = [&](double s) { return at(s, std::cos(s)); }}, {}, {.end = 1, .steps = steps, .theta = theta}).value();
            errors.push_back(largest(space, u, [&](const FePoint& p) { return shape(p) * std::sin(1.0); }));
        }
        order(t, errors.front(), errors.back(), want, std::format("theta = {}", theta));
    }
    std::vector<double> errors;
    for (const std::size_t steps : {10UZ, 20UZ}) {
        const auto u = solve_wave(space, [&](double s) { return at(s, -std::sin(s)); }, {}, shape, {.end = 1, .steps = steps}).value();
        errors.push_back(largest(space, u.displacement, [&](const FePoint& p) { return shape(p) * std::sin(1.0); }));
        near(t, largest(space, u.velocity, [&](const FePoint& p) { return shape(p) * std::cos(1.0); }), 0, 0.05, "the velocity");
    }
    order(t, errors.front(), errors.back(), 2, "waves");
    // Without diffusion of a constant: the logistic equation.
    const auto logistic = solve_parabolic(space, {.at = [](double) { return EllipticProblem{}; }, .rate = [](double u) { return u * (1 - u); },
                                                  .rate_slope = [](double u) { return 1 - 2 * u; }},
                                          [](const FePoint&) { return 0.1; }, {.end = 2, .steps = 100}).value();
    near(t, logistic.front(), 1 / (1 + 9 * std::exp(-2.0)), 1e-5, "logistic growth");
    // Fisher's front 1 / (1 + exp(x/sqrt 6 - 5t/6))^2.
    const auto strip = make_space(rectangle_mesh(20, 1, 60, 2).value(), 2).value();
    const auto front = [](double x, double s) { return std::pow(1 + std::exp((x - 10) / std::sqrt(6.0) - 5 * s / 6), -2); };
    const auto moved = solve_parabolic(strip, {.at = [&](double s) { return EllipticProblem{.dirichlet = [&front, s](const FePoint& p) {
                                                   return p.front() == 0 || p.front() == 20 ? std::optional{front(p.front(), s)} : std::nullopt; }}; },
                                               .rate = [](double u) { return u * (1 - u); }, .rate_slope = [](double u) { return 1 - 2 * u; }},
                                       [&](const FePoint& p) { return front(p.front(), 0); }, {.end = 2, .steps = 40}).value();
    near(t, largest(strip, moved, [&](const FePoint& p) { return front(p.front(), 2); }), 0, 2e-4, "Fisher's front");
}
auto stokes(TestContext& t) -> void {
    // Poiseuille flow is in the space: u = (y (1 - y), 0), p = 1 - 2 x with mu = 1.
    const auto pipe = solve_stokes(rectangle_mesh(1, 1, 3, 3).value(), {.boundary = [](const FePoint& p) { return FePoint{p.at(1) * (1 - p.at(1)), 0, 0}; }}).value();
    double error = 0;
    for (const auto& [x, v] : std::views::zip(pipe.velocity_space.nodes, pipe.velocity)) {
        error = std::max({error, std::abs(v.front() - x.at(1) * (1 - x.at(1))), std::abs(v.at(1))});
    }
    for (const auto& [x, p] : std::views::zip(pipe.velocity_space.mesh.vertices, pipe.pressure)) {
        error = std::max(error, std::abs(p - (1 - 2 * x.front())));
    }
    near(t, error, 0, 1e-11, "Poiseuille");
    // u = curl of sin(pi x) sin(pi y) / pi, p = cos(pi x) sin(pi y), mu = 2.
    const auto u = [](const FePoint& p) { return FePoint{std::sin(pi * p.front()) * std::cos(pi * p.at(1)), -std::cos(pi * p.front()) * std::sin(pi * p.at(1)), 0}; };
    const auto force = [u](const FePoint& p) {
        const auto [ux, uy, uz] = u(p);
        return FePoint{4 * pi * pi * ux - pi * std::sin(pi * p.front()) * std::sin(pi * p.at(1)), 4 * pi * pi * uy + pi * std::cos(pi * p.front()) * std::cos(pi * p.at(1)), 0};
    };
    std::vector<double> errors;
    std::vector<double> pressures;
    for (const std::size_t n : {4UZ, 8UZ}) {
        const auto flow = solve_stokes(rectangle_mesh(1, 1, n, n).value(), {.viscosity = 2, .force = force, .boundary = u}).value();
        std::vector<double> first;
        std::ranges::transform(flow.velocity, std::back_inserter(first), [](const FePoint& v) { return v.front(); });
        errors.push_back(fe_error(flow.velocity_space, first, [&](const FePoint& p) { return u(p).front(); },
                                  [](const FePoint& p) { return FePoint{pi * std::cos(pi * p.front()) * std::cos(pi * p.at(1)), -pi * std::sin(pi * p.front()) * std::sin(pi * p.at(1)), 0}; })
                             .value().l2);
        const auto linear = make_space(flow.velocity_space.mesh, 1).value();
        pressures.push_back(fe_error(linear, flow.pressure, [](const FePoint& p) { return std::cos(pi * p.front()) * std::sin(pi * p.at(1)); }, [](const FePoint&) { return FePoint{}; })
                                .value().l2);
    }
    order(t, errors.front(), errors.back(), 3, "velocity");
    t.expect(std::log2(pressures.front() / pressures.back()) > 1.75, "pressure");
    // One cube has no free velocity but on its diagonals, too few for eight pressures. A few cubes are enough:
    // u = (y, z, x) is a flow without pressure.
    t.expect(solve_stokes(box_mesh({1, 1, 1}, {1, 1, 1}).value(), {}).error_or(MathError::overflow) == MathError::division_by_zero, "an undetermined pressure");
    const auto turning = [](const FePoint& p) { return FePoint{p.at(1), p.back(), p.front()}; };
    const auto box = solve_stokes(box_mesh({1, 1, 1}, {2, 2, 2}).value(), {.viscosity = 1e-3, .boundary = turning}).value();
    double miss = 0;
    for (const auto& [x, v] : std::views::zip(box.velocity_space.nodes, box.velocity)) {
        for (const auto& [got, want] : std::views::zip(v, turning(x))) {
            miss = std::max(miss, std::abs(got - want));
        }
    }
    near(t, miss, 0, 1e-12, "a flow in space");
    t.expect(solve_stokes(rectangle_mesh(1, 1, 2, 2).value(), {.boundary = [](const FePoint& p) { return p; }}).error_or(MathError::overflow) == MathError::domain_error, "a source inside");
}
auto elasticity(TestContext& t) -> void {
    // A bar under tension T along x, free on the sides, E = 1, nu = 1/4: lambda = mu = 0.4. Uniaxial in space:
    // u = T (x, -y/4, -z/4).
    const auto bar = make_space(box_mesh({2, 1, 1}, {2, 1, 1}).value(), 1).value();
    const auto exact = [](const FePoint& p) { return FePoint{p.front(), -p.at(1) / 4, -p.back() / 4}; };
    const auto pulled = solve_elasticity(bar, {.lame_lambda = 0.4, .lame_mu = 0.4,
                                               .dirichlet = [&](const FePoint& p) { return p.front() == 0 ? std::optional{exact(p)} : std::nullopt; },
                                               .traction = [](const FePoint& p) { return FePoint{p.front() == 2 ? 1.0 : 0.0, 0, 0}; }}).value();
    double error = 0;
    for (const auto& [x, v] : std::views::zip(bar.nodes, pulled)) {
        for (const auto& [a, b] : std::views::zip(exact(x), v)) {
            error = std::max(error, std::abs(a - b));
        }
    }
    near(t, error, 0, 1e-10, "tension");
    // Plane strain, u = (sin(pi x) sin(pi y), 0): f_x = pi^2 (lambda + 3 mu) u_x, f_y = -(lambda + mu) pi^2 cos cos.
    const auto ux = [](const FePoint& p) { return std::sin(pi * p.front()) * std::sin(pi * p.at(1)); };
    const ElasticityProblem plate{.lame_lambda = 2, .lame_mu = 1,
                                  .force = [&](const FePoint& p) { return FePoint{5 * pi * pi * ux(p), -3 * pi * pi * std::cos(pi * p.front()) * std::cos(pi * p.at(1)), 0}; },
                                  .dirichlet = [](const FePoint&) { return std::optional{FePoint{}}; }};
    for (const std::size_t degree : {1UZ, 2UZ}) {
        std::vector<double> errors;
        for (const std::size_t n : {8UZ, 16UZ}) {
            const auto space = make_space(rectangle_mesh(1, 1, n, n).value(), degree).value();
            std::vector<double> first;
            std::ranges::transform(solve_elasticity(space, plate).value(), std::back_inserter(first), [](const FePoint& v) { return v.front(); });
            errors.push_back(fe_error(space, first, ux, [](const FePoint&) { return FePoint{}; }).value().l2);
        }
        order(t, errors.front(), errors.back(), static_cast<double>(degree) + 1, "plane strain");
    }
    t.expect(solve_elasticity(bar, {}).error_or(MathError::overflow) == MathError::domain_error, "nothing held");
}
auto adaptivity(TestContext& t) -> void {
    // Elements of degree 2 with a = 1 + x y and u = sin(2 x) exp(y): the estimate falls with h^2, as the error does.
    const EllipticProblem smooth{.diffusion = [](const FePoint& p) { return 1 + p.front() * p.at(1); },
                                 .source = [](const FePoint& p) {
                                     const double x = p.front();
                                     const double y = p.at(1);
                                     return std::exp(y) * ((3 * (1 + x * y) - x) * std::sin(2 * x) - 2 * y * std::cos(2 * x));
                                 },
                                 .dirichlet = [](const FePoint& p) { return std::optional{std::sin(2 * p.front()) * std::exp(p.at(1))}; }};
    const auto size_of = [&](std::size_t n) {
        return rectangle_mesh(1, 1, n, n).and_then([](const SimplexMesh& m) { return make_space(m, 2); }).and_then([&](const FeSpace& space) {
            return solve_elliptic(space, smooth).and_then([&](const std::vector<double>& u) { return estimate_error(space, smooth, u); });
        }).transform([](const std::vector<double>& e) { return std::sqrt(std::transform_reduce(e.begin(), e.end(), e.begin(), 0.0)); });
    };
    const auto order = zip_results(size_of(8), size_of(16)).transform([](const auto& e) { return std::log2(std::get<0>(e) / std::get<1>(e)); });
    t.expect_that(order, [](double v) { return v > 1.8 && v < 2.2; }, "the estimate for degree 2");
    // The squares of these indicators overflow, and the estimate does not.
    const auto great = rectangle_mesh(1, 1, 2, 2).and_then([](const SimplexMesh& m) {
        return solve_adaptively(m, {.source = [](const FePoint&) { return 2e154; }, .dirichlet = [](const FePoint&) { return std::optional{0.0}; }}, {.max_nodes = 5});
    });
    t.expect_that(great, [](const AdaptiveSolution& s) { return std::isfinite(s.history.back().second) && s.history.back().second > 1e153; }, "a great source");
    // The corner singularity r^(2/3) sin(2 phi / 3) on the L-shaped domain.
    const auto ell = select_cells(rectangle_mesh(2, 2, 4, 4).value(), [](const FePoint& p) { return p.front() < 1 || p.at(1) > 1; }).value();
    const auto exact = [](const FePoint& p) {
        const double x = p.front() - 1;
        const double y = p.at(1) - 1;
        double phi = std::atan2(y, x);  // the domain is 0 < phi < 3 pi / 2
        phi += phi < -1e-9 ? 2 * pi : 0;
        return std::pow(std::hypot(x, y), 2.0 / 3) * std::sin(2 * phi / 3);
    };
    const auto gradient = [](const FePoint& p) {
        const double x = p.front() - 1;
        const double y = p.at(1) - 1;
        double phi = std::atan2(y, x);
        phi += phi < -1e-9 ? 2 * pi : 0;
        const double size = 2.0 / 3 * std::pow(std::hypot(x, y), -1.0 / 3);
        return FePoint{-size * std::sin(phi / 3), size * std::cos(phi / 3), 0};
    };
    const EllipticProblem problem{.dirichlet = [&](const FePoint& p) { return std::optional{exact(p)}; }};
    const auto adapted = solve_adaptively(ell, problem, {.tolerance = 0, .max_nodes = 2000}).value();
    const double error = fe_error(adapted.space, adapted.u, exact, gradient).value().gradient;
    // The estimate falls like nodes^(-1/2), as for smooth solutions; uniform refinement gives nodes^(-1/3).
    const auto& [n0, e0] = adapted.history.at(adapted.history.size() / 2);
    const auto& [n1, e1] = adapted.history.back();
    const double rate = std::log(e0 / e1) / std::log(static_cast<double>(n1) / static_cast<double>(n0));
    t.expect(rate > 0.45, std::format("rate {}", rate));
    t.expect(error < e1 && e1 < 12 * error, std::format("the estimate {} of {}", e1, error));
    auto fine = ell;
    for (int k = 0; k < 4; ++k) {
        fine = refine_mesh(fine).value().mesh;
    }
    const auto uniform = make_space(fine, 1).value();
    const double plain = fe_error(uniform, solve_elliptic(uniform, problem).value(), exact, gradient).value().gradient;
    t.expect(uniform.nodes.size() > adapted.space.nodes.size() && plain > error,
             std::format("uniform refinement: {} with {} nodes against {} with {}", plain, uniform.nodes.size(), error, adapted.space.nodes.size()));
    t.expect(mark_cells(std::array{1.0, 3.0, 2.0}, 0.9).value() == std::vector{1UZ, 2UZ}, "9 + 4 of 14");
    // Geometric multigrid from the prolongations of refinement.
    auto mesh = rectangle_mesh(1, 1, 4, 4).value();
    std::vector<Prolongation> down;
    // The number of cycles does not grow with the number of levels.
    std::vector<std::size_t> cycles;
    for (int k = 0; k < 5; ++k) {
        auto finer = refine_mesh(mesh).value();
        down.insert(down.begin(), finer.prolongation);
        mesh = std::move(finer.mesh);
        const auto space = make_space(mesh, 1).value();
        const auto system = assemble_elliptic(space, {.reaction = [](const FePoint&) { return 1.0; }, .source = [](const FePoint&) { return 1.0; }}).value();
        const auto x = solve_multigrid(system.matrix, Multigrid::make(system.matrix, down).value(), system.load).value();
        t.expect(x.converged, "multigrid");
        near(t, x.x.at(7), 1, 1e-8, "u = 1");
        cycles.push_back(x.iterations);
    }
    t.expect(cycles.back() <= cycles.at(2) + 2, std::format("{} cycles, then {}", cycles.at(2), cycles.back()));
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.finite_elements")
        .test("meshes", meshes)
        .test("elliptic problems", elliptic)
        .test("upwinding", upwinding)
        .test("evolution", evolution)
        .test("Stokes flow", stokes)
        .test("elasticity", elasticity)
        .test("adaptivity", adaptivity)
        .run();
}
