// Tests for nimblecas.finite_elements. Known answers: solutions chosen first (manufactured), for which the observed
// order of convergence is compared with the theory, and polynomials that the elements hold exactly.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.stationary;
import nimblecas.sparse_solvers;
import nimblecas.finite_elements;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using std::numbers::pi;

namespace {

auto near(TestContext& t, const Result<double>& got, double want, double absolute, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= absolute; }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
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
    t.with(rectangle_mesh(2, 1, 4, 3).and_then([&](const auto& value) { return check_mesh(value); }), "rectangle_mesh gives a value", [&](const auto& square) {
        t.expect(square.boundary_facets == 14, "boundary edges");
        near(t, square.measure, 2, 1e-14, "area");
    });
    t.with(box_mesh({1, 2, 3}, {2, 2, 2}).and_then([&](const auto& value) { return check_mesh(value); }), "box_mesh gives a value", [&](const auto& box) {
        t.expect(box.boundary_facets == 48, "boundary triangles");
        near(t, box.measure, 6, 1e-13, "volume");
    });
    t.with(disk_mesh(1, 8), "disk_mesh gives a value", [&](const auto& disk) {
        t.expect(disk.cells.size() == 384, "6 n^2 cells");
        t.with(check_mesh(disk), "check_mesh gives a value", [&](const auto& value) {
            near(t, value.measure, 24 * std::sin(pi / 24), 1e-13, "a polygon with 48 corners");
        });
    });
    t.with(rectangle_mesh(2, 2, 4, 4).and_then([&](const auto& value) { return select_cells(value, [](const FePoint& p) { return p.front() < 1 || p.at(1) < 1; }); }), "rectangle_mesh gives a value", [&](const auto& corner) {
        t.with(check_mesh(corner), "check_mesh gives a value", [&](const auto& value) {
            near(t, value.measure, 3, 1e-13, "an L");
        });
    });
    // The shape of an equilateral triangle: 2 r / s with r = s / (2 sqrt 3).
    t.with(check_mesh({.vertices = {{0, 0, 0}, {1, 0, 0}, {0.5, std::sqrt(0.75), 0}}, .cells = {{0, 1, 2}}}), "check_mesh gives a value", [&](const auto& value) {
        near(t, value.shape, 1 / std::sqrt(3.0), 1e-14, "equilateral");
    });
    t.expect(check_mesh({.vertices = {{0, 0, 0}, {1, 0, 0}, {2, 0, 0}}, .cells = {{0, 1, 2}}}).error_or(MathError::overflow) == MathError::domain_error, "a flat cell");
    // Repeated bisection at a corner and Bey's refinement keep the shapes.
    t.with(rectangle_mesh(1, 1, 2, 2), "rectangle_mesh gives a value", [&](auto mesh) {
        for (int k = 0; k < 12; ++k) {
            t.with(bisect_cells(mesh, std::array{0UZ}), "bisect_cells gives a value", [&](const auto& value) {
                mesh = value.mesh;
            });
        }
        t.with(check_mesh(mesh), "check_mesh gives a value", [&](const auto& fine) {
            t.expect(fine.shape > 0.2 && fine.boundary_facets > 8, "bisection");
            near(t, fine.measure, 1, 1e-13, "bisection keeps the area");
        });
    });
    t.with(box_mesh({1, 1, 1}, {1, 1, 1}), "box_mesh gives a value", [&](auto cubes) {
        t.with(check_mesh(cubes), "check_mesh gives a value", [&](const auto& value) {
            const double shape = value.shape;
            for (int k = 0; k < 3; ++k) {
                t.with(refine_mesh(cubes), "refine_mesh gives a value", [&](const auto& value) {
                    cubes = value.mesh;
                });
            }
            t.expect(cubes.cells.size() == 6 * 512, "eight for each");
            t.with(check_mesh(cubes), "check_mesh gives a value", [&](const auto& value) {
                near(t, value.shape, shape, 1e-12, "Kuhn's tetrahedra are kept");
            });
        });
    });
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
                t.with(make_space(*mesh, degree), "make_space gives a value", [&](const auto& space) {
                    t.with(solve_elliptic(space, m.problem).and_then([&](const auto& value) { return fe_error(space, value, m.u, m.gradient); }), "solve_elliptic gives a value", [&](const auto& got) {
                        errors.push_back(got);
                    });
                });
            }
            const auto p = static_cast<double>(degree);
            order(t, errors.front().l2, errors.back().l2, p + 1, std::format("L2, degree {} in dimension {}", degree, dimension));
            order(t, errors.front().gradient, errors.back().gradient, p, std::format("gradient, degree {} in dimension {}", degree, dimension));
        }
    }
    // -Delta u = 1 on the unit square: u(1/2, 1/2) = 0.0736713532... (Timoshenko, torsion of a square bar).
    t.with(rectangle_mesh(1, 1, 24, 24).and_then([&](const auto& value) { return make_space(value, 2); }), "rectangle_mesh gives a value", [&](const auto& space) {
        EllipticProblem torsion{.source = [](const FePoint&) { return 1.0; }, .dirichlet = [](const FePoint&) { return std::optional{0.0}; }};
        t.with(solve_elliptic(space, torsion), "solve_elliptic gives a value", [&](const auto& u) {
            near(t, evaluate_fe(space, u, {0.5, 0.5, 0}), 0.0736713532, 2e-7, "torsion");
        });
        torsion.dirichlet = {};
        t.expect(solve_elliptic(space, torsion).error_or(MathError::overflow) == MathError::domain_error, "pure Neumann");
    });
}
auto upwinding(TestContext& t) -> void {
    // A boundary layer at x = 1 much thinner than a cell. In one dimension this tau gives the exact values at the
    // nodes, and so it does here for a solution that depends on x only, when all diagonals have the same direction.
    t.with(rectangle_mesh(1, 1, 10, 10), "rectangle_mesh gives a value", [&](auto mesh) {
        mesh.cells.clear();
        for (std::size_t j = 0; j < 10; ++j) {
            for (std::size_t i = 0; i < 10; ++i) {
                const std::size_t a = i + 11 * j;
                mesh.cells.push_back({a, a + 1, a + 12});
                mesh.cells.push_back({a, a + 12, a + 11});
            }
        }
        t.with(make_space(mesh, 1), "make_space gives a value", [&](const auto& space) {
            const auto exact = [](const FePoint& p) { return std::expm1((p.front() - 1) / 1e-3) / std::expm1(-1 / 1e-3); };
            EllipticProblem layer{.diffusion = [](const FePoint&) { return 1e-3; }, .velocity = [](const FePoint&) { return FePoint{1, 0, 0}; },
                                  .dirichlet = [&](const FePoint& p) { return std::optional{exact(p)}; }};
            t.with(solve_elliptic(space, layer), "solve_elliptic gives a value", [&](const auto& value) {
                const double wild = largest(space, value, exact);
                layer.streamline = true;
                t.with(solve_elliptic(space, layer), "solve_elliptic gives a value", [&](const auto& value) {
                    const double calm = largest(space, value, exact);
                    t.expect(wild > 0.2 && calm < 1e-9, std::format("errors {} and {}", wild, calm));
                });
            });
        });
    });
}
auto evolution(TestContext& t) -> void {
    // u = (1 + x^2 + y) sin t is held exactly in space by degree 2, so the error is that of the time step.
    t.with(rectangle_mesh(1, 1, 2, 2).and_then([&](const auto& value) { return make_space(value, 2); }), "rectangle_mesh gives a value", [&](const auto& space) {
        const auto shape = [](const FePoint& p) { return 1 + p.front() * p.front() + p.at(1); };
        const auto at = [=](double time, double rate) {
            return EllipticProblem{.source = [=](const FePoint& p) { return shape(p) * rate - 2 * std::sin(time); },
                                   .dirichlet = [=](const FePoint& p) { return std::optional{shape(p) * std::sin(time)}; }};
        };
        for (const auto& [theta, want] : {std::pair{0.5, 2.0}, std::pair{1.0, 1.0}}) {
            std::vector<double> errors;
            for (const std::size_t steps : {10UZ, 20UZ}) {
                t.with(solve_parabolic(space, {.at = [&](double s) { return at(s, std::cos(s)); }}, {}, {.end = 1, .steps = steps, .theta = theta}), "solve_parabolic gives a value", [&](const auto& u) {
                    errors.push_back(largest(space, u, [&](const FePoint& p) { return shape(p) * std::sin(1.0); }));
                });
            }
            order(t, errors.front(), errors.back(), want, std::format("theta = {}", theta));
        }
        std::vector<double> errors;
        for (const std::size_t steps : {10UZ, 20UZ}) {
            t.with(solve_wave(space, [&](double s) { return at(s, -std::sin(s)); }, {}, shape, {.end = 1, .steps = steps}), "solve_wave gives a value", [&](const auto& u) {
                errors.push_back(largest(space, u.displacement, [&](const FePoint& p) { return shape(p) * std::sin(1.0); }));
                near(t, largest(space, u.velocity, [&](const FePoint& p) { return shape(p) * std::cos(1.0); }), 0, 0.05, "the velocity");
            });
        }
        order(t, errors.front(), errors.back(), 2, "waves");
        // Without diffusion of a constant: the logistic equation.
        t.with(solve_parabolic(space, {.at = [](double) { return EllipticProblem{}; }, .rate = [](double u) { return u * (1 - u); },
                                                      .rate_slope = [](double u) { return 1 - 2 * u; }},
                                              [](const FePoint&) { return 0.1; }, {.end = 2, .steps = 100}), "solve_parabolic gives a value", [&](const auto& logistic) {
            near(t, logistic.front(), 1 / (1 + 9 * std::exp(-2.0)), 1e-5, "logistic growth");
        });
    });
    // Fisher's front 1 / (1 + exp(x/sqrt 6 - 5t/6))^2.
    t.with(rectangle_mesh(20, 1, 60, 2).and_then([&](const auto& value) { return make_space(value, 2); }), "rectangle_mesh gives a value", [&](const auto& strip) {
        const auto front = [](double x, double s) { return std::pow(1 + std::exp((x - 10) / std::sqrt(6.0) - 5 * s / 6), -2); };
        t.with(solve_parabolic(strip, {.at = [&](double s) { return EllipticProblem{.dirichlet = [&front, s](const FePoint& p) {
                                                       return p.front() == 0 || p.front() == 20 ? std::optional{front(p.front(), s)} : std::nullopt; }}; },
                                                   .rate = [](double u) { return u * (1 - u); }, .rate_slope = [](double u) { return 1 - 2 * u; }},
                                           [&](const FePoint& p) { return front(p.front(), 0); }, {.end = 2, .steps = 40}), "solve_parabolic gives a value", [&](const auto& moved) {
            near(t, largest(strip, moved, [&](const FePoint& p) { return front(p.front(), 2); }), 0, 2e-4, "Fisher's front");
        });
    });
}
auto stokes(TestContext& t) -> void {
    // Poiseuille flow is in the space: u = (y (1 - y), 0), p = 1 - 2 x with mu = 1.
    t.with(rectangle_mesh(1, 1, 3, 3).and_then([&](const auto& value) { return solve_stokes(value, {.boundary = [](const FePoint& p) { return FePoint{p.at(1) * (1 - p.at(1)), 0, 0}; }}); }), "rectangle_mesh gives a value", [&](const auto& pipe) {
        double error = 0;
        for (const auto& [x, v] : std::views::zip(pipe.velocity_space.nodes, pipe.velocity)) {
            error = std::max({error, std::abs(v.front() - x.at(1) * (1 - x.at(1))), std::abs(v.at(1))});
        }
        for (const auto& [x, p] : std::views::zip(pipe.velocity_space.mesh.vertices, pipe.pressure)) {
            error = std::max(error, std::abs(p - (1 - 2 * x.front())));
        }
        near(t, error, 0, 1e-11, "Poiseuille");
    });
    // u = curl of sin(pi x) sin(pi y) / pi, p = cos(pi x) sin(pi y), mu = 2.
    const auto u = [](const FePoint& p) { return FePoint{std::sin(pi * p.front()) * std::cos(pi * p.at(1)), -std::cos(pi * p.front()) * std::sin(pi * p.at(1)), 0}; };
    const auto force = [u](const FePoint& p) {
        const auto [ux, uy, uz] = u(p);
        return FePoint{4 * pi * pi * ux - pi * std::sin(pi * p.front()) * std::sin(pi * p.at(1)), 4 * pi * pi * uy + pi * std::cos(pi * p.front()) * std::cos(pi * p.at(1)), 0};
    };
    std::vector<double> errors;
    std::vector<double> pressures;
    for (const std::size_t n : {4UZ, 8UZ}) {
        t.with(rectangle_mesh(1, 1, n, n).and_then([&](const auto& value) { return solve_stokes(value, {.viscosity = 2, .force = force, .boundary = u}); }), "rectangle_mesh gives a value", [&](const auto& flow) {
            std::vector<double> first;
            std::ranges::transform(flow.velocity, std::back_inserter(first), [](const FePoint& v) { return v.front(); });
            t.with(fe_error(flow.velocity_space, first, [&](const FePoint& p) { return u(p).front(); },
                                      [](const FePoint& p) { return FePoint{pi * std::cos(pi * p.front()) * std::cos(pi * p.at(1)), -pi * std::sin(pi * p.front()) * std::sin(pi * p.at(1)), 0}; }), "fe_error gives a value", [&](const auto& value) {
                errors.push_back(value.l2);
            });
            t.with(make_space(flow.velocity_space.mesh, 1), "make_space gives a value", [&](const auto& linear) {
                t.with(fe_error(linear, flow.pressure, [](const FePoint& p) { return std::cos(pi * p.front()) * std::sin(pi * p.at(1)); }, [](const FePoint&) { return FePoint{}; }), "fe_error gives a value", [&](const auto& value) {
                    pressures.push_back(value.l2);
                });
            });
        });
    }
    order(t, errors.front(), errors.back(), 3, "velocity");
    t.expect(std::log2(pressures.front() / pressures.back()) > 1.75, "pressure");
    // One cube has no free velocity but on its diagonals, too few for eight pressures. A few cubes are enough:
    // u = (y, z, x) is a flow without pressure.
    t.expect_that(box_mesh({1, 1, 1}, {1, 1, 1}), [&](const auto& value) {
        return solve_stokes(value, {}).error_or(MathError::overflow) == MathError::division_by_zero;
    }, "an undetermined pressure");
    const auto turning = [](const FePoint& p) { return FePoint{p.at(1), p.back(), p.front()}; };
    t.with(box_mesh({1, 1, 1}, {2, 2, 2}).and_then([&](const auto& value) { return solve_stokes(value, {.viscosity = 1e-3, .boundary = turning}); }), "box_mesh gives a value", [&](const auto& box) {
        double miss = 0;
        for (const auto& [x, v] : std::views::zip(box.velocity_space.nodes, box.velocity)) {
            for (const auto& [got, want] : std::views::zip(v, turning(x))) {
                miss = std::max(miss, std::abs(got - want));
            }
        }
        near(t, miss, 0, 1e-12, "a flow in space");
    });
    t.expect_that(rectangle_mesh(1, 1, 2, 2), [&](const auto& value) {
        return solve_stokes(value, {.boundary = [](const FePoint& p) { return p; }}).error_or(MathError::overflow) == MathError::domain_error;
    }, "a source inside");
}
auto elasticity(TestContext& t) -> void {
    // A bar under tension T along x, free on the sides, E = 1, nu = 1/4: lambda = mu = 0.4. Uniaxial in space:
    // u = T (x, -y/4, -z/4).
    t.with(box_mesh({2, 1, 1}, {2, 1, 1}).and_then([&](const auto& value) { return make_space(value, 1); }), "box_mesh gives a value", [&](const auto& bar) {
        const auto exact = [](const FePoint& p) { return FePoint{p.front(), -p.at(1) / 4, -p.back() / 4}; };
        t.with(solve_elasticity(bar, {.lame_lambda = 0.4, .lame_mu = 0.4,
                                                   .dirichlet = [&](const FePoint& p) { return p.front() == 0 ? std::optional{exact(p)} : std::nullopt; },
                                                   .traction = [](const FePoint& p) { return FePoint{p.front() == 2 ? 1.0 : 0.0, 0, 0}; }}), "solve_elasticity gives a value", [&](const auto& pulled) {
            double error = 0;
            for (const auto& [x, v] : std::views::zip(bar.nodes, pulled)) {
                for (const auto& [a, b] : std::views::zip(exact(x), v)) {
                    error = std::max(error, std::abs(a - b));
                }
            }
            near(t, error, 0, 1e-10, "tension");
        });
        // Plane strain, u = (sin(pi x) sin(pi y), 0): f_x = pi^2 (lambda + 3 mu) u_x, f_y = -(lambda + mu) pi^2 cos cos.
        const auto ux = [](const FePoint& p) { return std::sin(pi * p.front()) * std::sin(pi * p.at(1)); };
        const ElasticityProblem plate{.lame_lambda = 2, .lame_mu = 1,
                                      .force = [&](const FePoint& p) { return FePoint{5 * pi * pi * ux(p), -3 * pi * pi * std::cos(pi * p.front()) * std::cos(pi * p.at(1)), 0}; },
                                      .dirichlet = [](const FePoint&) { return std::optional{FePoint{}}; }};
        for (const std::size_t degree : {1UZ, 2UZ}) {
            std::vector<double> errors;
            for (const std::size_t n : {8UZ, 16UZ}) {
                t.with(rectangle_mesh(1, 1, n, n).and_then([&](const auto& value) { return make_space(value, degree); }), "rectangle_mesh gives a value", [&](const auto& space) {
                    std::vector<double> first;
                    t.with(solve_elasticity(space, plate), "solve_elasticity gives a value", [&](const auto& value) {
                        std::ranges::transform(value, std::back_inserter(first), [](const FePoint& v) { return v.front(); });
                    });
                    t.with(fe_error(space, first, ux, [](const FePoint&) { return FePoint{}; }), "fe_error gives a value", [&](const auto& value) {
                        errors.push_back(value.l2);
                    });
                });
            }
            order(t, errors.front(), errors.back(), static_cast<double>(degree) + 1, "plane strain");
        }
        t.expect(solve_elasticity(bar, {}).error_or(MathError::overflow) == MathError::domain_error, "nothing held");
    });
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
    t.with(rectangle_mesh(2, 2, 4, 4).and_then([&](const auto& value) { return select_cells(value, [](const FePoint& p) { return p.front() < 1 || p.at(1) > 1; }); }), "rectangle_mesh gives a value", [&](const auto& ell) {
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
        t.with(solve_adaptively(ell, problem, {.tolerance = 0, .max_nodes = 2000}), "solve_adaptively gives a value", [&](const auto& adapted) {
            t.with(fe_error(adapted.space, adapted.u, exact, gradient), "fe_error gives a value", [&](const auto& value) {
                const double error = value.gradient;
                // The estimate falls like nodes^(-1/2), as for smooth solutions; uniform refinement gives nodes^(-1/3).
                const auto& [n0, e0] = adapted.history.at(adapted.history.size() / 2);
                const auto& [n1, e1] = adapted.history.back();
                const double rate = std::log(e0 / e1) / std::log(static_cast<double>(n1) / static_cast<double>(n0));
                t.expect(rate > 0.45, std::format("rate {}", rate));
                t.expect(error < e1 && e1 < 12 * error, std::format("the estimate {} of {}", e1, error));
                auto fine = ell;
                for (int k = 0; k < 4; ++k) {
                    t.with(refine_mesh(fine), "refine_mesh gives a value", [&](const auto& value) {
                        fine = value.mesh;
                    });
                }
                t.with(make_space(fine, 1), "make_space gives a value", [&](const auto& uniform) {
                    t.with(solve_elliptic(uniform, problem).and_then([&](const auto& value) { return fe_error(uniform, value, exact, gradient); }), "solve_elliptic gives a value", [&](const auto& got) {
                        const double plain = got.gradient;
                        t.expect(uniform.nodes.size() > adapted.space.nodes.size() && plain > error,
                                 std::format("uniform refinement: {} with {} nodes against {} with {}", plain, uniform.nodes.size(), error, adapted.space.nodes.size()));
                    });
                });
            });
        });
    });
    t.expect(mark_cells(std::array{1.0, 3.0, 2.0}, 0.9) == std::vector{1UZ, 2UZ}, "9 + 4 of 14");
    // Geometric multigrid from the prolongations of refinement.
    t.with(rectangle_mesh(1, 1, 4, 4), "rectangle_mesh gives a value", [&](auto mesh) {
        std::vector<Prolongation> down;
        // The number of cycles does not grow with the number of levels.
        std::vector<std::size_t> cycles;
        for (int k = 0; k < 5; ++k) {
            t.with(refine_mesh(mesh), "refine_mesh gives a value", [&](auto finer) {
                down.insert(down.begin(), finer.prolongation);
                mesh = std::move(finer.mesh);
            });
            t.with(make_space(mesh, 1), "make_space gives a value", [&](const auto& space) {
                t.with(assemble_elliptic(space, {.reaction = [](const FePoint&) { return 1.0; }, .source = [](const FePoint&) { return 1.0; }}), "assemble_elliptic gives a value", [&](const auto& system) {
                    t.with(Multigrid::make(system.matrix, down).and_then([&](const auto& value) { return solve_multigrid(system.matrix, value, system.load); }), "make gives a value", [&](const auto& x) {
                        t.expect(x.converged, "multigrid");
                        near(t, x.x.at(7), 1, 1e-8, "u = 1");
                        cycles.push_back(x.iterations);
                    });
                });
            });
        }
        t.expect(cycles.back() <= cycles.at(2) + 2, std::format("{} cycles, then {}", cycles.at(2), cycles.back()));
    });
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
