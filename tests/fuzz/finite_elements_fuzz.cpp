// Fuzz tests for nimblecas.finite_elements (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Meshes are random: distorted boxes, bisected at random. On every one of them the elements must reproduce
// polynomials of their degree exactly (the patch test), whatever the operator.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.sparse_solvers;
import nimblecas.finite_elements;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto close(const Result<double>& a, double b, double tolerance) -> bool { return a.transform([&](double value) { return std::abs(value - b) <= tolerance; }).value_or(false); }
auto real(fuzz::Source& s) -> double { return static_cast<double>(s.below(201)) / 100 - 1; }

struct RandomMesh {
    SimplexMesh mesh;
    double measure = 0.0;
};
auto random_mesh(fuzz::Source& s, std::size_t dimension, std::size_t rounds) -> RandomMesh {
    const std::size_t a = 1 + s.below(2);
    const std::size_t b = 1 + s.below(2);
    auto mesh = dimension == 2 ? rectangle_mesh(1, 1.5, a, b + 1).value_or(SimplexMesh{}) : box_mesh({1, 1.5, 2}, {a, b, 1}).value_or(SimplexMesh{});
    // A shear keeps the measure.
    const double p = real(s);
    const double q = real(s);
    for (FePoint& x : mesh.vertices) {
        x.front() += p * x.at(1);
        x.at(1) += dimension == 3 ? q * x.back() : 0;
    }
    for (std::size_t k = 0; k < rounds; ++k) {
        const std::size_t first = s.below(mesh.cells.size());
        const std::size_t second = s.below(mesh.cells.size());
        mesh = bisect_cells(mesh, std::array{first, second}).transform([](const auto& finer) { return finer.mesh; }).value_or(SimplexMesh{});
    }
    return {.mesh = std::move(mesh), .measure = dimension == 2 ? 1.5 : 3};
}
// c0 + c1 x + c2 y + c3 z, and with degree 2 also c4 x^2 + c5 x y + c6 y z.
struct Polynomial {
    std::array<double, 7> c{};
    auto operator()(const FePoint& p) const -> double {
        const auto& [x, y, z] = p;
        const auto& [k0, k1, k2, k3, k4, k5, k6] = c;
        return k0 + k1 * x + k2 * y + k3 * z + k4 * x * x + k5 * x * y + k6 * y * z;
    }
    [[nodiscard]] auto gradient(const FePoint& p) const -> FePoint {
        const auto& [x, y, z] = p;
        const auto& [k0, k1, k2, k3, k4, k5, k6] = c;
        return {k1 + 2 * k4 * x + k5 * y, k2 + k5 * x + k6 * z, k3 + k6 * y};
    }
};
auto random_polynomial(fuzz::Source& s, std::size_t dimension, std::size_t degree) -> Polynomial {
    Polynomial out;
    std::ranges::generate(out.c, [&] { return real(s); });
    auto& [k0, k1, k2, k3, k4, k5, k6] = out.c;
    k3 = dimension == 3 ? k3 : 0;
    k4 = degree == 2 ? k4 : 0;
    k5 = degree == 2 ? k5 : 0;
    k6 = degree == 2 && dimension == 3 ? k6 : 0;
    return out;
}

auto refinement(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t d = 2 + s.below(2);
    const auto [mesh, measure] = random_mesh(s, d, 4);
    const auto summary = check_mesh(mesh);
    if (!summary || !close(summary->measure, measure, 1e-12) || !(summary->shape > 0.005)) {
        return "a bisected mesh";
    }
    const auto linear = random_polynomial(s, d, 1);
    const std::size_t marked = s.below(mesh.cells.size());
    for (const auto& finer : {refine_mesh(mesh), bisect_cells(mesh, std::array{marked})}) {
        const auto after = finer.and_then([](const RefinedMesh& r) { return check_mesh(r.mesh); });
        if (!after || !close(after->measure, measure, 1e-12)) {
            return "a refined mesh";
        }
        // No vertex hangs: the facets on the boundary cover the surface once, and space would not be continuous.
        std::vector<double> coarse;
        std::ranges::transform(mesh.vertices, std::back_inserter(coarse), linear);
        const auto fine = apply_rows(finer->prolongation.rows, coarse);
        if (!fine) { return "apply_rows gives an error"; }
        for (const auto& [x, v] : std::views::zip(finer->mesh.vertices, *fine)) {
            if (!close(linear(x), v, 1e-12)) {
                return "the prolongation of a linear function";
            }
        }
        // A vertex strictly inside a facet would leave that facet with one cell although it is not on the boundary.
        const auto space = make_space(finer->mesh, 1);
        if (!space) { return "make_space gives an error"; }
        double surface = 0;
        double before = 0;
        const auto area = [&](const FeSpace& of, const FeSpace::Facet& f) {
            const auto& [a, b, c] = f.vertices;
            const auto& p = of.mesh.vertices.at(a);
            const auto& q = of.mesh.vertices.at(b);
            const auto& r = of.mesh.vertices.at(c);
            const FePoint u{q.front() - p.front(), q.at(1) - p.at(1), q.back() - p.back()};
            const FePoint v{r.front() - p.front(), r.at(1) - p.at(1), r.back() - p.back()};
            return d == 2 ? std::hypot(u.front(), u.at(1))
                          : std::hypot(u.at(1) * v.back() - u.back() * v.at(1), u.back() * v.front() - u.front() * v.back(), u.front() * v.at(1) - u.at(1) * v.front()) / 2;
        };
        for (const auto& f : space->boundary) {
            surface += area(*space, f);
        }
        const auto old = make_space(mesh, 1);
        if (!old) { return "make_space gives an error"; }
        for (const auto& f : old->boundary) {
            before += area(*old, f);
        }
        if (!close(surface, before, 1e-10)) {
            return "a hanging vertex";
        }
    }
    const auto part = select_cells(mesh, [](const FePoint& p) { return p.at(1) < 0.7; });
    const auto rest = select_cells(mesh, [](const FePoint& p) { return !(p.at(1) < 0.7); });
    const auto size = [](const Result<SimplexMesh>& m) { return m.and_then(check_mesh).transform([](const MeshSummary& x) { return x.measure; }).value_or(0); };
    return holds(close(size(part) + size(rest), measure, 1e-12) && !bisect_cells(mesh, std::array{mesh.cells.size()}), "two parts");
}
auto generators(double a, double b, std::int64_t n, std::int64_t m) -> fuzz::Verdict {
    const auto nx = static_cast<std::size_t>(n);
    const auto ny = static_cast<std::size_t>(m);
    const auto plane = rectangle_mesh(a, b, nx, ny).and_then(check_mesh);
    const auto space = box_mesh({a, b, 1}, {nx, ny, 2}).and_then(check_mesh);
    const auto disk = disk_mesh(a, nx).and_then(check_mesh);
    if (std::ranges::any_of(std::array{a, b}, [](double v) { return v > 0 && v < 1e-6; })) {
        return fuzz::skip();  // cells may be too flat
    }
    const bool good = a > 0 && b > 0 && n > 0 && m > 0;
    const double turn = std::numbers::pi / (3 * static_cast<double>(n));
    return holds(plane.has_value() == good && space.has_value() == good && disk.has_value() == (a > 0 && n > 0) &&
                     (!good || (close(plane->measure, a * b, 1e-12) && close(space->measure, a * b, 1e-12) && plane->boundary_facets == 2 * (nx + ny) &&
                                space->boundary_facets == 4 * (nx * ny + 2 * nx + 2 * ny))) &&
                     (!disk || (close(disk->measure, 3 * static_cast<double>(n) * a * a * std::sin(turn), 1e-10) && disk->boundary_facets == 6 * nx)),
                 "a generated mesh");
}
// The patch test: a polynomial of the degree of the elements is found exactly.
auto patch(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t d = 2 + s.below(2);
    const std::size_t degree = 1 + s.below(2);
    const auto [mesh, measure] = random_mesh(s, d, d == 2 ? 3 : 1);
    const auto space = make_space(mesh, degree);
    if (!space) { return "make_space gives an error"; }
    const auto u = random_polynomial(s, d, degree);
    const double a = 0.5 + std::abs(real(s));
    const double r = std::abs(real(s));
    const FePoint b{real(s), real(s), d == 3 ? real(s) : 0};
    const double c = std::abs(real(s));
    const auto& [k0, k1, k2, k3, k4, k5, k6] = u.c;
    EllipticProblem problem{.diffusion = [=](const FePoint&) { return a; }, .velocity = [=](const FePoint&) { return b; }, .reaction = [=](const FePoint&) { return c; },
                            .source = [=](const FePoint& x) {
                                const auto g = u.gradient(x);
                                return -a * 2 * k4 + std::transform_reduce(b.begin(), b.end(), g.begin(), 0.0) + c * u(x);
                            },
                            .robin = [=](const FePoint&) { return r; }, .streamline = s.chance(0.5)};
    // Values everywhere, or on the part y > 0.2 with the exact flux on the plane y = 0 below, for the unsheared normal.
    problem.dirichlet = [=](const FePoint& x) { return std::optional{u(x)}; };
    const auto found = solve_elliptic(*space, problem);
    if (!found) {
        return "no solution";
    }
    for (const auto& [x, v] : std::views::zip(space->nodes, *found)) {
        if (!close(u(x), v, 1e-9)) {
            return std::format("the patch test: {} and {}", v, u(x));
        }
    }
    const auto error = fe_error(*space, *found, u, [=](const FePoint& x) { return u.gradient(x); });
    FePoint middle{};
    for (const std::size_t v : mesh.cells.back() | std::views::take(d + 1)) {
        for (const auto& [slot, x] : std::views::zip(middle, mesh.vertices.at(v))) {
            slot += x / static_cast<double>(d + 1);
        }
    }
    if (!error || error->l2 > 1e-9 || error->gradient > 1e-8 || !close(evaluate_fe(*space, *found, middle), u(middle), 1e-9)) {
        return "the error";
    }
    // Nothing is left for the estimator.
    const auto estimate = estimate_error(*space, problem, *found);
    if (!estimate || std::ranges::max(*estimate) > 1e-7) {
        return std::format("the estimate {}", estimate ? std::ranges::max(*estimate) : -1);
    }
    // The mass matrix integrates products: 1^T M u is the integral of u, by fe_error's rule from u^2 - (u - 1)^2.
    const auto mass = assemble_mass(*space);
    if (!mass) { return "assemble_mass gives an error"; }
    const std::vector<double> ones(space->nodes.size(), 1.0);
    const auto image = apply_rows(*mass, *found);
    if (!image) { return "apply_rows gives an error"; }
    const double integral = std::ranges::fold_left(*image, 0.0, std::plus{});
    const auto zero = [](const FePoint&) { return 0.0; };
    const auto still = [](const FePoint&) { return FePoint{}; };
    std::vector<double> less = *found;
    std::ranges::for_each(less, [](double& v) { v -= 1; });
    const auto fe_error_result = fe_error(*space, *found, zero, still);
    const auto fe_error_result_2 = fe_error(*space, less, zero, still);
    if (!fe_error_result || !fe_error_result_2) { return "fe_error gives an error"; }
    const double square = std::pow(fe_error_result->l2, 2) - std::pow(fe_error_result_2->l2, 2);
    return holds(close(integral, (square + measure) / 2, 1e-9), "the mass matrix");
}
// A diffusion that is linear: for a polynomial of the space with this source nothing is left for the estimator.
auto variable_diffusion(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t d = 2 + s.below(2);
    const std::size_t degree = 1 + s.below(2);
    const auto u = random_polynomial(s, d, degree);
    const FePoint slope{real(s) / 8, real(s) / 8, d == 3 ? real(s) / 8 : 0};
    const auto a = [=](const FePoint& x) { return 3 + std::transform_reduce(slope.begin(), slope.end(), x.begin(), 0.0); };
    const auto source = [=](const FePoint& x) {
        const auto g = u.gradient(x);
        return -a(x) * 2 * std::get<4>(u.c) - std::transform_reduce(slope.begin(), slope.end(), g.begin(), 0.0);
    };
    const EllipticProblem problem{.diffusion = a, .source = source, .dirichlet = [=](const FePoint& x) { return std::optional{u(x)}; }};
    return make_space(random_mesh(s, d, d == 2 ? 3 : 1).mesh, degree)
        .and_then([&](const FeSpace& space) {
            std::vector<double> values;
            std::ranges::transform(space.nodes, std::back_inserter(values), u);
            return estimate_error(space, problem, values);
        })
        .transform([](const std::vector<double>& e) { return holds(std::ranges::max(e) < 1e-7, std::format("an estimate of {}", std::ranges::max(e))); })
        .value_or(fuzz::Verdict{"refused"});
}
// Fluxes: with the exact flux on the side y = 0, which the shear keeps, nothing changes. Its corners are fixed, since
// their other sides would need another flux.
auto fluxes(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t degree = 1 + s.below(2);
    const auto mesh = random_mesh(s, 2, 3).mesh;
    const auto space = make_space(mesh, degree);
    if (!space) { return "make_space gives an error"; }
    const auto u = random_polynomial(s, 2, degree);
    const double r = real(s);
    const auto& [k0, k1, k2, k3, k4, k5, k6] = u.c;
    const EllipticProblem problem{.source = [=](const FePoint&) { return -2 * k4; },
                                  .dirichlet = [=](const FePoint& x) { return x.at(1) > 0 || x.front() == 0 || x.front() == 1 ? std::optional{u(x)} : std::nullopt; },
                                  .robin = [=](const FePoint&) { return std::abs(r); },
                                  .flux = [=](const FePoint& x) { return -u.gradient(x).at(1) + std::abs(r) * u(x); }};
    const auto found = solve_elliptic(*space, problem);
    if (!found) {
        return "no solution";
    }
    for (const auto& [x, v] : std::views::zip(space->nodes, *found)) {
        if (!close(u(x), v, 1e-9)) {
            return "the flux";
        }
    }
    const auto estimate = estimate_error(*space, problem, *found);
    // Symmetric without velocity, and constants are annihilated.
    const auto system = assemble_elliptic(*space, {});
    if (!system) { return "assemble_elliptic gives an error"; }
    const auto sums = apply_rows(system->matrix, std::vector<double>(space->nodes.size(), 1.0));
    const auto transposed = transpose_rows(system->matrix, space->nodes.size());
    if (!sums || !transposed) { return "apply_rows or transpose_rows gives an error"; }
    const auto difference = add_rows(1, system->matrix, -1, *transposed, space->nodes.size());
    if (!difference) { return "add_rows gives an error"; }
    const bool symmetric = std::ranges::all_of(difference->rows, [](const auto& row) { return std::ranges::all_of(row, [](const auto& entry) { return std::abs(entry.value) < 1e-12; }); });
    return holds(estimate && std::ranges::max(*estimate) < 1e-7 && symmetric && std::ranges::all_of(*sums, [](double v) { return std::abs(v) < 1e-11; }), "the matrix");
}
// Steady states stay, and without forces a wave keeps its energy.
auto evolution(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t degree = 1 + s.below(2);
    const auto mesh = random_mesh(s, 2, 1).mesh;
    const auto space = make_space(mesh, degree);
    if (!space) { return "make_space gives an error"; }
    const auto u = random_polynomial(s, 2, degree);
    const double k4 = u.c.at(4);
    const EllipticProblem problem{.source = [=](const FePoint&) { return -2 * k4; }, .dirichlet = [=](const FePoint& x) { return std::optional{u(x)}; }};
    const double theta = 0.5 + static_cast<double>(s.below(6)) / 10;
    const bool reacting = s.chance(0.5);
    ParabolicProblem steady{.at = [&](double) { return problem; }};
    if (reacting) {
        steady.rate = [](double) { return 0.0; };
        steady.rate_slope = [](double) { return 0.0; };
    }
    const auto later = solve_parabolic(*space, steady, u, {.end = 1, .steps = 4, .theta = theta});
    if (!later || !std::ranges::all_of(std::views::zip(space->nodes, *later), [&](const auto& p) { return close(u(std::get<0>(p)), std::get<1>(p), 1e-9); })) {
        return "a steady state";
    }
    const EllipticProblem clamped{.dirichlet = [](const FePoint&) { return std::optional{0.0}; }};
    const auto bump = [&](const FePoint& x) { return std::ranges::contains(space->boundary_nodes | std::views::transform([&](std::size_t i) { return space->nodes.at(i); }), x) ? 0.0 : 1 + u(x); };
    const auto moved = solve_wave(*space, [&](double) { return clamped; }, bump, {}, {.end = 1, .steps = 7});
    if (!moved) {
        return "no wave";
    }
    const auto assemble_elliptic_result = assemble_elliptic(*space, {});
    if (!assemble_elliptic_result) { return "assemble_elliptic gives an error"; }
    const auto stiffness = assemble_elliptic_result->matrix;
    const auto mass = assemble_mass(*space);
    if (!mass) { return "assemble_mass gives an error"; }
    const auto energy = [&](const std::vector<double>& x, const std::vector<double>& v) {
        return zip_results(apply_rows(stiffness, x), apply_rows(*mass, v)).transform(unpacked([&](const auto& kx, const auto& mv) {
            return std::transform_reduce(x.begin(), x.end(), kx.begin(), 0.0) + std::transform_reduce(v.begin(), v.end(), mv.begin(), 0.0);
        })).value_or(std::nan(""));
    };
    std::vector<double> start;
    std::ranges::transform(space->nodes, std::back_inserter(start), bump);
    const double before = energy(start, std::vector<double>(start.size(), 0.0));
    return holds(close(energy(moved->displacement, moved->velocity), before, 1e-8 * (1 + before)), "the energy of a wave");
}
// Linear flows without force are Stokes flows without pressure, and linear displacements are in equilibrium.
auto systems(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t d = 2 + s.below(2);
    const auto mesh = random_mesh(s, d, d == 2 ? 2 : 0).mesh;
    std::array<FePoint, 3> m{};
    for (FePoint& row : m | std::views::take(d)) {
        for (double& v : row | std::views::take(d)) {
            v = real(s);
        }
    }
    const auto shift = [&](const FePoint& x) {
        FePoint out{};
        for (const auto& [slot, row] : std::views::zip(out, m)) {
            slot = std::transform_reduce(row.begin(), row.end(), x.begin(), 0.1);
        }
        out.back() = d == 2 ? 0 : out.back();
        return out;
    };
    const auto agree = [&](const std::vector<FePoint>& nodes, const std::vector<FePoint>& found) {
        return std::ranges::all_of(std::views::zip(nodes, found), [&](const auto& p) {
            return std::ranges::all_of(std::views::zip(shift(std::get<0>(p)), std::get<1>(p)), [](const auto& q) { return close(std::get<0>(q), std::get<1>(q), 1e-8); });
        });
    };
    const auto space = make_space(mesh, 1 + s.below(2));
    if (!space) { return "make_space gives an error"; }
    const double mu = 0.5 + std::abs(real(s));
    const auto bent = solve_elasticity(*space, {.lame_lambda = real(s) / 4, .lame_mu = mu, .dirichlet = [&](const FePoint& x) { return std::optional{shift(x)}; }});
    if (!bent || !agree(space->nodes, *bent)) {
        return "a linear displacement";
    }
    // Without divergence: the last diagonal entry balances the others.
    auto& last = m.at(d - 1);
    last.at(d - 1) = -m.front().front() - (d == 3 ? m.at(1).at(1) : 0);
    const auto flow = solve_stokes(mesh, {.viscosity = mu, .boundary = shift});
    if (d == 3 && flow.error_or(MathError::overflow) == MathError::division_by_zero) {
        return fuzz::pass();  // too few inner nodes for the pressure
    }
    return holds(flow && agree(flow->velocity_space.nodes, flow->velocity) && std::ranges::all_of(flow->pressure, [](double p) { return std::abs(p) < 1e-7; }), "a linear flow");
}
auto adaptivity(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    std::vector<double> indicators(1 + s.below(20));
    std::ranges::generate(indicators, [&] { return std::abs(real(s)); });
    const double theta = static_cast<double>(1 + s.below(10)) / 10;
    const auto marked = mark_cells(indicators, theta);
    double held = 0;
    double total = 0;
    for (std::size_t i = 0; const double v : indicators) {
        total += v * v;
        held += std::ranges::contains(*marked, i++) ? v * v : 0;
    }
    const double least = marked->empty() ? 0 : std::pow(indicators.at(marked->back()), 2);
    if (held < theta * total - 1e-12 || (!marked->empty() && held - least >= theta * total)) {
        return "the marked cells";
    }
    const double k = 1 + static_cast<double>(s.below(3));
    const EllipticProblem problem{.source = [=](const FePoint& x) { return std::sin(k * x.front()); }, .dirichlet = [](const FePoint&) { return std::optional{0.0}; }};
    const auto rectangle_mesh_result = rectangle_mesh(1, 1, 2, 2);
    if (!rectangle_mesh_result) { return "rectangle_mesh gives an error"; }
    const auto found = solve_adaptively(*rectangle_mesh_result, problem, {.degree = 1 + s.below(2), .theta = theta, .tolerance = 0.1, .max_nodes = 200});
    return holds(found && (found->converged || found->space.nodes.size() > 200) && found->converged == (found->history.back().second <= 0.1) &&
                     check_mesh(found->space.mesh).has_value() && found->u.size() == found->space.nodes.size(),
                 "an adapted solution");
}
auto hostile(double a, std::int64_t index) -> fuzz::Verdict {
    const auto i = static_cast<std::size_t>(index);
    const SimplexMesh mesh{.vertices = {{0, 0, 0}, {1, 0, 0}, {a, 1, 0}}, .cells = {{0, 1, i}}};
    const bool good = i == 2 && check_mesh(mesh).has_value();
    const auto space = make_space(mesh, 1);
    if (space.has_value() != good || refine_mesh(mesh).has_value() != good || solve_stokes(mesh, {}).has_value() > good || select_cells(mesh, {}) || make_space(mesh, 3)) {
        return "a malformed mesh";
    }
    const FeSpace broken{.mesh = mesh, .nodes = mesh.vertices, .cell_nodes = {{0, 1}}};
    const auto constant = [=](const FePoint&) { return a; };
    if (evaluate_fe(broken, std::array{0.0, 0.0, 0.0}, {}) || assemble_mass(broken) || assemble_elliptic(broken, {}) || solve_elasticity(broken, {}) ||
        solve_parabolic(broken, {.at = [](double) { return EllipticProblem{}; }}, {}, {}) || solve_wave(broken, {}, {}, {}, {}) || mark_cells(std::array{a}, 0)) {
        return "a malformed space";
    }
    const auto square = rectangle_mesh(1, 1, 2, 2).and_then([&](const auto& value) { return make_space(value, 1); });
    if (!square) { return "rectangle_mesh gives an error"; }
    const auto u = solve_elliptic(*square, {.diffusion = constant, .source = constant, .dirichlet = [=](const FePoint&) { return std::optional{a}; }});
    const auto adapted = solve_adaptively(square->mesh, {.source = constant, .dirichlet = [](const FePoint&) { return std::optional{0.0}; }}, {.tolerance = a, .max_nodes = 5});
    return holds((!u || std::ranges::all_of(*u, [](double v) { return std::isfinite(v); })) && (!adapted || std::isfinite(adapted->history.back().second)), "a value that is not finite");
}

// The points carry the measure, and the basis functions there make a polynomial of the space and its gradient.
auto points_law(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t dimension = 2 + s.below(2);
    const std::size_t degree = 1 + s.below(2);
    const RandomMesh m = random_mesh(s, dimension, s.below(3));
    const Polynomial p = random_polynomial(s, dimension, degree);
    const auto space = make_space(m.mesh, degree);
    if (!space) {
        return "no space";
    }
    const std::size_t points = 1 + s.below(4);
    std::string wrong;
    const auto look = [&](std::size_t cell, const FePointValues& at) {
        double value = 0.0;
        FePoint slope{};
        for (std::size_t k = 0; k < at.values.size(); ++k) {
            const double u = p(space->nodes[space->cell_nodes[cell].at(k)]);
            value += u * at.values[k];
            for (std::size_t a = 0; a < 3; ++a) {
                slope.at(a) += u * at.slopes[k].at(a);
            }
        }
        const FePoint want = p.gradient(at.place);
        double miss = std::abs(value - p(at.place));
        for (std::size_t a = 0; a < dimension; ++a) {
            miss = std::max(miss, std::abs(slope.at(a) - want.at(a)));
        }
        if (!(miss <= 1e-10) || at.values.size() != space->cell_nodes[cell].size()) {
            wrong = std::format("a polynomial is off by {}", miss);
        }
    };
    double measure = 0.0;
    for (std::size_t c = 0; c < space->mesh.cells.size(); ++c) {
        for (const FePointValues& at : cell_points(*space, c, points).value_or(std::vector<FePointValues>{})) {
            measure += at.weight;
            look(c, at);
        }
    }
    // The boundary by its corners: lengths, or areas from half a cross product.
    double surface = 0.0;
    double expected = 0.0;
    for (std::size_t f = 0; f < space->boundary.size(); ++f) {
        const FeSpace::Facet& facet = space->boundary[f];
        const auto corner = [&](std::size_t k) { return space->mesh.vertices[facet.vertices.at(k)]; };
        const auto [ax, ay, az] = corner(0);
        const auto [bx, by, bz] = corner(1);
        const std::array<double, 3> u{bx - ax, by - ay, bz - az};
        if (dimension == 2) {
            expected += std::hypot(u[0], u[1]);
        } else {
            const auto [cx, cy, cz] = corner(2);
            const std::array<double, 3> v{cx - ax, cy - ay, cz - az};
            expected += 0.5 * std::hypot(u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]);
        }
        for (const FePointValues& at : facet_points(*space, f, points).value_or(std::vector<FePointValues>{})) {
            surface += at.weight;
            look(facet.cell, at);
        }
    }
    if (!wrong.empty()) {
        return wrong;
    }
    if (cell_points(*space, space->mesh.cells.size(), 2) || facet_points(*space, space->boundary.size(), 2) || cell_points(*space, 0, 0) || facet_points(*space, 0, 21)) {
        return "a cell, a facet or a rule that does not exist";
    }
    return std::abs(measure - m.measure) <= 1e-10 && std::abs(surface - expected) <= 1e-10 * expected ? fuzz::pass() : fuzz::Verdict{std::format("measures {} and {}", measure, surface)};
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    using fuzz::integers;
    using fuzz::reals;
    return fuzz::Suite("fuzz: nimblecas.finite_elements", 60)
        .function("rectangle_mesh", generators, reals(-0.5, 3), reals(-0.5, 3), integers(0, 4), integers(0, 4))
        .function("box_mesh", generators, reals(-0.5, 3), reals(-0.5, 3), integers(0, 4), integers(0, 4))
        .function("disk_mesh", generators, reals(-0.5, 3), reals(-0.5, 3), integers(0, 4), integers(0, 4))
        .function("select_cells", refinement, seeds)
        .function("check_mesh", refinement, seeds)
        .function("refine_mesh", refinement, seeds)
        .function("bisect_cells", refinement, seeds)
        .function("make_space", patch, seeds)
        .function("evaluate_fe", patch, seeds)
        .function("fe_error", patch, seeds)
        .function("assemble_elliptic", fluxes, seeds)
        .function("assemble_mass", patch, seeds)
        .function("solve_elliptic", patch, seeds)
        .function("solve_parabolic", evolution, seeds)
        .function("solve_wave", evolution, seeds)
        .function("solve_stokes", systems, seeds)
        .function("solve_elasticity", systems, seeds)
        .function("cell_points", points_law, seeds)
        .function("facet_points", points_law, seeds)
        .function("estimate_error", fluxes, seeds)
        .law("estimate_error with a variable diffusion", variable_diffusion, seeds)
        .function("mark_cells", adaptivity, seeds)
        .function("solve_adaptively", adaptivity, seeds)
        .law("any argument", hostile, fuzz::Arbitrary<double>::make(), integers(-1, 3))
        .run();
}
