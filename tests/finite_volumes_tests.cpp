// Tests for nimblecas.finite_volumes. Known answers: star states of Toro's test problems and of a dam break, computed
// with mpmath to 25 digits from the jump conditions; smooth solutions by translation, for the observed orders.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.finite_volumes;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using std::numbers::pi;

namespace {

auto near(TestContext& t, const Result<double>& got, double want, double absolute, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= absolute; }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}
auto l1(const FvGrid& grid, const std::vector<FvState>& a, const std::vector<FvState>& b) -> double {
    double sum = 0;
    for (const auto& [x, y] : std::views::zip(a, b)) {
        sum += std::abs(x.front() - y.front());
    }
    return sum * (grid.upper.front() - grid.lower.front()) / static_cast<double>(a.size());
}
constexpr std::array periodic{std::array{FvBoundary::periodic, FvBoundary::periodic}, std::array{FvBoundary::periodic, FvBoundary::periodic}};

auto riemann(TestContext& t) -> void {
    struct Case {
        GasState l;
        GasState r;
        double p;
        double u;
    };
    for (const auto& [l, r, p, u] : {Case{{1, 0, 1}, {0.125, 0, 0.1}, 0.3031301780506468, 0.9274526200489499}, Case{{1, -2, 0.4}, {1, 2, 0.4}, 0.001893873420054763, 0},
                                     Case{{1, 0, 1000}, {1, 0, 0.01}, 460.8937874913835, 19.59745138872305},
                                     Case{{5.99924, 19.5975, 460.894}, {5.99242, -6.19633, 46.0950}, 1691.646955399126, 8.689774411632381}}) {
        t.with(gas_riemann(l, r, 1.4), "gas_riemann gives a value", [&](const auto& star) {
            near(t, star.pressure / p, 1, 1e-13, "pressure");
            near(t, star.velocity, u, 1e-13 * (1 + u), "velocity");
        });
    }
    t.with(gas_riemann({1, 0, 1}, {0.125, 0, 0.1}, 1.4), "gas_riemann gives a value", [&](const auto& sod) {
        t.expect(!sod.left_shock && sod.right_shock, "a rarefaction and a shock");
        near(t, sod.density_left, 0.42632, 5e-6, "Toro, table 4.3");
        near(t, sod.density_right, 0.26557, 5e-6, "Toro, table 4.3");
    });
    // Inside the fan u - c = x / t, and p / rho^gamma is that of the left state.
    t.with(sample_gas_riemann({1, 0, 1}, {0.125, 0, 0.1}, 1.4, -0.5), "sample_gas_riemann gives a value", [&](const auto& fan) {
        near(t, fan.velocity - std::sqrt(1.4 * fan.pressure / fan.density), -0.5, 1e-14, "the fan");
        near(t, fan.pressure / std::pow(fan.density, 1.4), 1, 1e-13, "the entropy");
    });
    t.expect(gas_riemann({1, -20, 0.4}, {1, 20, 0.4}, 1.4).error_or(MathError::overflow) == MathError::domain_error, "vacuum");
    t.with(water_riemann({2, 0}, {1, 0}, 9.81), "water_riemann gives a value", [&](const auto& dam) {
        near(t, dam.depth, 1.453840892374573, 1e-14, "depth");
        near(t, dam.velocity, 1.305833753181727, 1e-13, "velocity");
    });
    // Nearly dry: two rarefactions, sqrt(g h) = (sqrt(g h1) + sqrt(g h2)) / 2 - (u2 - u1) / 4.
    const double wave = (std::sqrt(1.56) + std::sqrt(0.234)) / 2 - 3.41 / 4;
    t.with(water_riemann({3, -1}, {0.45, 2.41}, 0.52), "water_riemann gives a value", [&](const auto& value) {
        near(t, value.depth, wave * wave / 0.52, 1e-15, "nearly dry");
    });
}
auto fluxes(TestContext& t) -> void {
    t.with(convex_system([](double q) { return q * q / 2; }, [](double q) { return q; }, 0), "convex_system gives a value", [&](const auto& burgers) {
        t.with(riemann_flux(burgers, RiemannFlux::godunov, {-1}, {2}), "riemann_flux gives a value", [&](const auto& value) {
            near(t, value.front(), 0, 0, "transonic rarefaction");
        });
        t.with(riemann_flux(burgers, RiemannFlux::godunov, {2}, {-1}), "riemann_flux gives a value", [&](const auto& value) {
            near(t, value.front(), 2, 0, "shock to the right");
        });
        t.with(riemann_flux(burgers, RiemannFlux::rusanov, {-1}, {2}), "riemann_flux gives a value", [&](const auto& value) {
            near(t, value.front(), 1.25 - 3, 1e-15, "Rusanov");
        });
        t.with(riemann_flux(burgers, RiemannFlux::hll, {-1}, {2}), "riemann_flux gives a value", [&](const auto& value) {
            near(t, value.front(), (2 * 0.5 + 1 * 2 - 2 * 3) / 3.0, 1e-15, "HLL");
        });
        t.with(euler_system(1.4), "euler_system gives a value", [&](const auto& euler) {
            // A contact at rest: only the solvers that know it keep it.
            const FvState heavy{2, 0, 1, 2.5 + 0.25};
            const FvState light{1, 0, 3, 2.5 + 4.5};
            for (const RiemannFlux kind : {RiemannFlux::hllc, RiemannFlux::godunov}) {
                t.with(riemann_flux(euler, kind, heavy, light), "riemann_flux gives a value", [&](const auto& made) {
                    const auto& [mass, mx, my, energy] = made;
                    t.expect(std::abs(mass) < 1e-14 && std::abs(mx - 1) < 1e-14 && std::abs(my) < 1e-14 && std::abs(energy) < 1e-14, "a contact at rest");
                });
            }
            t.expect_that(riemann_flux(euler, RiemannFlux::hll, heavy, light), [&](const auto& value) { return std::abs(value.front()) > 0.1; }, "HLL smears it");
            t.expect(riemann_flux(burgers, RiemannFlux::hllc, {1}, {2}).error_or(MathError::overflow) == MathError::not_implemented, "no contact in a scalar law");
            // The jump of a single shock: Roe's flux is f(l) when it moves to the right. Mach 2 into rho = 1, p = 1, gamma = 1.4.
            const double c = std::sqrt(1.4);
            const double rho = 8.0 / 3;
            const double u = 2 * c * (1 - 1 / rho);
            const FvState behind{rho, rho * u, 0, 4.5 / 0.4 + rho * u * u / 2};
            const FvState ahead{1, 0, 0, 2.5};
            for (const RiemannFlux kind : {RiemannFlux::roe, RiemannFlux::godunov, RiemannFlux::hllc, RiemannFlux::hll}) {
                t.with(riemann_flux(euler, kind, behind, ahead), "riemann_flux gives a value", [&](const auto& value) {
                    for (const auto& [a, b] : std::views::zip(value, euler.flux(behind, 0))) {
                        near(t, a, b, 1e-12 * (1 + std::abs(b)), "one shock");
                    }
                });
            }
        });
    });
}
auto reconstruction(TestContext& t) -> void {
    using enum CellReconstruction;
    // Slopes 1 and 3 (Sweby's diagram at r = 3 and its mirror).
    for (const auto& [kind, want] : {std::pair{constant, 0.0}, std::pair{central, 2.0}, std::pair{minmod, 1.0}, std::pair{superbee, 2.0}, std::pair{van_leer, 1.5},
                                     std::pair{monotonized, 2.0}, std::pair{van_albada, 1.2}}) {
        near(t, limited_slope(kind, 1, 3), want, 1e-15, "a slope");
        near(t, limited_slope(kind, -3, -1), -want, 1e-15, "a slope");
    }
    near(t, limited_slope(superbee, 2, 3), 3, 0, "superbee");
    near(t, limited_slope(van_leer, 1, -1), 0, 0, "an extremum");
    // Averages of x^2 over [k - 1/2, k + 1/2] are k^2 + 1/12; the value at 1/2 is 1/4.
    near(t, weno5_edge({4 + 1.0 / 12, 1 + 1.0 / 12, 1.0 / 12, 1 + 1.0 / 12, 4 + 1.0 / 12}), 0.25, 1e-14, "a parabola");
    near(t, weno5_edge({1, 1, 1, 0, 0}), 1, 1e-6, "the smooth side of a jump");
}
auto orders(TestContext& t) -> void {
    t.with(advection_system({1, 0}), "advection_system gives a value", [&](const auto& advection) {
        const auto wave = [](double shift) { return [shift](const std::array<double, 2>& x) { return FvState{std::sin(2 * pi * (x.front() - shift)) + 2}; }; };
        using enum CellReconstruction;
        for (const auto& [kind, want] : {std::pair{constant, 1.0}, std::pair{central, 2.0}, std::pair{van_leer, 2.0}, std::pair{monotonized, 2.0}, std::pair{weno5, 5.0}}) {
            std::vector<double> errors;
            for (const std::size_t n : {40UZ, 80UZ}) {
                const FvGrid grid{.cells = {n, 1}};
                const double h = 1 / static_cast<double>(n);
                const FvOptions options{.reconstruction = kind, .boundary = periodic, .max_step = kind == weno5 ? 4 * std::pow(h, 5.0 / 3) : 1};
                t.with(cell_averages(grid, wave(0)).and_then([&](const auto& value) { return solve_finite_volumes(advection, grid, value, 0.3, options); }), "cell_averages gives a value", [&](const auto& moved) {
                    t.with(cell_averages(grid, wave(0.3)), "cell_averages gives a value", [&](const auto& value) {
                        errors.push_back(l1(grid, moved.averages, value));
                    });
                });
            }
            const double seen = std::log2(errors.front() / errors.back());
            t.expect(seen > want - 0.25 && seen < want + 0.5, std::format("order {}, not {}", seen, want));
        }
        // Runge-Kutta orders on q' = -q + t, without space: q = 2 exp(-t) + t - 1.
        t.with(advection_system({0, 0}), "advection_system gives a value", [&](const auto& still) {
            for (const std::size_t order : {1UZ, 2UZ, 3UZ}) {
                std::vector<double> errors;
                for (const double step : {0.1, 0.05}) {
                    const FvOptions options{.max_step = step, .order = order, .source = [](const FvState& q, const auto&, double s) { return FvState{s - q.front()}; }};
                    t.with(solve_finite_volumes(still, {.cells = {1, 1}}, {FvState{1}}, 1, options), "solve_finite_volumes gives a value", [&](const auto& value) {
                        errors.push_back(std::abs(value.averages.front().front() - 2 * std::exp(-1.0)));
                    });
                }
                near(t, std::log2(errors.front() / errors.back()), static_cast<double>(order), 0.2, "order in time");
            }
        });
        // An isentropic vortex carried diagonally through a periodic square: order 2 in two dimensions.
        t.with(euler_system(1.4), "euler_system gives a value", [&](const auto& euler) {
            const auto vortex = [](const std::array<double, 2>& x) {
                const auto [a, b] = x;
                const double bump = 5 / (2 * pi) * std::exp((1 - a * a - b * b) / 2);
                const double heat = 1 - 0.4 / 2.8 * bump * bump;
                const double rho = std::pow(heat, 2.5);
                const double u = 1 - b * bump;
                const double v = 1 + a * bump;
                return FvState{rho, rho * u, rho * v, std::pow(heat, 3.5) / 0.4 + rho * (u * u + v * v) / 2};
            };
            std::vector<double> errors;
            for (const std::size_t n : {40UZ, 80UZ}) {
                // The frame moves with the vortex: the exact solution at time 1 is seen on a shifted grid.
                const FvGrid grid{.cells = {n, n}, .lower = {-5, -5}, .upper = {5, 5}};
                const FvGrid later{.cells = {n, n}, .lower = {-6, -6}, .upper = {4, 4}};
                t.with(zip_results(cell_averages(grid, vortex).and_then([&](const auto& value) { return solve_finite_volumes(euler, grid, value, 1, {.flux = RiemannFlux::hllc, .reconstruction = monotonized, .boundary = periodic}); }), cell_averages(later, vortex)), "cell_averages gives a value", [&](const auto& made) {
                    const auto& [moved, exact] = made;
                    double sum = 0;
                    for (const auto& [x, y] : std::views::zip(moved.averages, exact)) {
                        sum += std::abs(x.front() - y.front()) / static_cast<double>(n * n);
                    }
                    errors.push_back(sum);
                });
            }
            const double seen = std::log2(errors.front() / errors.back());
            t.expect(seen > 1.7 && seen < 2.8, std::format("vortex: order {}", seen));
        });
    });
}
auto shocks(TestContext& t) -> void {
    // Sod's tube against the exact solution, by every solver.
    t.with(euler_system(1.4), "euler_system gives a value", [&](const auto& euler) {
        const FvGrid grid{.cells = {200, 1}, .lower = {-0.5, 0}, .upper = {0.5, 1}};
        t.with(cell_averages(grid, [](const auto& x) { return x.front() < 0 ? FvState{1, 0, 0, 2.5} : FvState{0.125, 0, 0, 0.25}; }), "cell_averages gives a value", [&](const auto& tube) {
            t.with(cell_averages(grid, [](const auto& x) {
                                   return sample_gas_riemann({1, 0, 1}, {0.125, 0, 0.1}, 1.4, x.front() / 0.2).transform([](const auto& state) {
                                       const auto& [rho, u, p] = state;
                                       return FvState{rho, rho * u, 0, p / 0.4 + rho * u * u / 2};
                                   }).value_or(FvState{std::nan(""), 0, 0, 0});
                               }), "cell_averages gives a value", [&](const auto& exact) {
                using enum RiemannFlux;
                for (const RiemannFlux kind : {rusanov, hll, hllc, roe, godunov}) {
                    for (const auto& [how, bound] : {std::pair{CellReconstruction::constant, 0.02}, std::pair{CellReconstruction::van_leer, 0.0045}, std::pair{CellReconstruction::weno5, 0.0045}}) {
                        t.with(solve_finite_volumes(euler, grid, tube, 0.2, {.flux = kind, .reconstruction = how}), "solve_finite_volumes gives a value", [&](const auto& after) {
                            const double error = l1(grid, after.averages, exact);
                            t.expect(error < bound, std::format("Sod: {}", error));
                        });
                    }
                }
                // The dam breaks along y as along x.
                t.with(shallow_water_system(9.81), "shallow_water_system gives a value", [&](const auto& water) {
                    const FvGrid across{.cells = {2, 100}, .lower = {0, -1}, .upper = {1, 1}};
                    t.with(cell_averages(across, [](const auto& x) { return FvState{x.back() < 0 ? 2.0 : 1.0, 0, 0, 0}; }), "cell_averages gives a value", [&](const auto& lake) {
                        for (const RiemannFlux kind : {rusanov, hll, hllc, roe, godunov}) {
                            t.with(solve_finite_volumes(water, across, lake, 0.1, {.flux = kind}), "solve_finite_volumes gives a value", [&](const auto& after) {
                                const auto& [h, hu, hv, none] = after.averages.at(2 * 56);  // y = 0.13, between the waves
                                near(t, h, 1.453840892374573, 2e-3, "the depth");
                                near(t, hv / h, 1.305833753181727, 5e-3, "the velocity");
                            });
                        }
                    });
                    // Burgers: the shock from 1 to 0 moves with speed 1/2, and Lax-Friedrichs' viscosity keeps it monotone.
                    t.with(convex_system([](double q) { return q * q / 2; }, [](double q) { return q; }, 0), "convex_system gives a value", [&](const auto& burgers) {
                        const FvGrid line{.cells = {100, 1}};
                        t.with(cell_averages(line, [](const auto& x) { return FvState{x.front() < 0.25 ? 1.0 : 0.0}; }), "cell_averages gives a value", [&](const auto& step) {
                            t.with(solve_finite_volumes(burgers, line, step, 1, {.flux = godunov}), "solve_finite_volumes gives a value", [&](const auto& moved) {
                                t.with(total_content(line, moved.averages), "total_content gives a value", [&](const auto& value) {
                                    near(t, value.front(), 0.75, 1e-12, "the place of the shock");
                                });
                                t.expect(moved.averages.at(72).front() > 0.999 && moved.averages.at(77).front() < 1e-3, "its width");
                            });
                        });
                    });
                    // Waves between walls keep the mass.
                    t.with(cell_averages({.cells = {20, 20}}, [](const auto& x) { return FvState{1 + x.front() * x.back(), 0, 0, 0}; }).and_then([&](const auto& value) { return solve_finite_volumes(water, {.cells = {20, 20}}, value, 1,
                                                             {.flux = hllc, .boundary = {{{FvBoundary::reflecting, FvBoundary::reflecting}, {FvBoundary::reflecting, FvBoundary::reflecting}}}}); }), "cell_averages gives a value", [&](const auto& closed) {
                        t.with(total_content({.cells = {20, 20}}, closed.averages), "total_content gives a value", [&](const auto& value) {
                            near(t, value.front(), 1.25, 1e-12, "a closed basin");
                        });
                    });
                });
            });
        });
    });
}

auto upwinding(TestContext& t) -> void {
    // A transonic rarefaction of Burgers' equation: without an entropy fix Roe's flux keeps the jump, with the flux 1/2.
    t.with(convex_system([](double q) { return q * q / 2; }, [](double q) { return q; }, 0.0), "convex_system gives a value", [&](const auto& burgers) {
        t.expect_that(riemann_flux(burgers, RiemannFlux::roe, {-1}, {1}), [&](const auto& value) { return value.front() < 0.49; }, "an expansion shock");
    });
    // The same for shallow water: a standing jump from 2 to 1 with the flux q, q^2 = g h1 h2 (h1 + h2) / 2, turns into a rarefaction.
    const double q = std::sqrt(9.81 * 3);
    t.expect_that(shallow_water_system(9.81).and_then([&](const auto& value) { return riemann_flux(value, RiemannFlux::roe, {2, q, 0}, {1, q, 0}); }), [&](const auto& got) {
        return got.front() > q + 0.05;
    }, "an expansion shock of water");
    // The momentum along the face goes with the side that the contact comes from.
    t.with(zip_results(euler_system(1.4), shallow_water_system(9.81)), "euler_system and shallow_water_system give values", [&](const auto& made) {
        const auto& [gas, water] = made;
        for (const double side : {1.0, -1.0}) {
            for (const RiemannFlux kind : {RiemannFlux::godunov, RiemannFlux::hllc}) {
                t.with(riemann_flux(gas, kind, {1, side, 3, 20}, {1.2, side, -5, 25}), "riemann_flux gives a value", [&](const auto& made) {
                    const auto& [mass, along, across, energy] = made;
                    t.expect(std::abs(across - mass * (side > 0 ? 3 : -5 / 1.2)) < 1e-12 * std::abs(across), "gas");
                });
                t.with(riemann_flux(water, kind, {1, side, 3}, {1.1, side, -5}), "riemann_flux gives a value", [&](const auto& made) {
                    const auto& [depth, forward, sideways, none] = made;
                    t.expect(std::abs(sideways - depth * (side > 0 ? 3 : -5 / 1.1)) < 1e-12 * std::abs(sideways), "water");
                });
            }
        }
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.finite_volumes")
        .test("exact Riemann problems", riemann)
        .test("numerical fluxes", fluxes)
        .test("reconstruction", reconstruction)
        .test("orders", orders)
        .test("shocks", shocks)
        .test("upwinding", upwinding)
        .run();
}
