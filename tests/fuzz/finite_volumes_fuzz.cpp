// Fuzz tests for nimblecas.finite_volumes (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.finite_volumes;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto near(double a, double b, double tolerance) -> bool { return std::abs(a - b) <= tolerance * (1 + std::abs(a) + std::abs(b)); }
auto near(const FvState& a, const FvState& b, double tolerance) -> bool {
    return std::ranges::all_of(std::views::zip(a, b), [&](const auto& p) { return near(std::get<0>(p), std::get<1>(p), tolerance); });
}
auto real(fuzz::Source& s) -> double { return static_cast<double>(s.below(2001)) / 1000 - 1; }

auto gas_state(const GasState& q, double gamma) -> FvState {
    const auto& [rho, u, p] = q;
    return {rho, rho * u, 0, p / (gamma - 1) + rho * u * u / 2};
}
// The jump conditions, or the constancy of entropy and of the Riemann invariant, on the left of the contact.
auto left_wave(const GasState& q, const GasState& star, double gamma) -> bool {
    if (star.pressure > q.pressure) {
        const double mass = std::sqrt((star.pressure - q.pressure) / (1 / q.density - 1 / star.density));
        const double energy = q.pressure / ((gamma - 1) * q.density) - star.pressure / ((gamma - 1) * star.density);
        return star.density > q.density && near(q.velocity - (star.pressure - q.pressure) / mass, star.velocity, 1e-6) &&
               near(energy, (star.pressure + q.pressure) / 2 * (1 / star.density - 1 / q.density), 1e-9);
    }
    const auto sound = [&](const GasState& g) { return std::sqrt(gamma * g.pressure / g.density); };
    return near(q.pressure / std::pow(q.density, gamma), star.pressure / std::pow(star.density, gamma), 1e-9) &&
           near(q.velocity + 2 * sound(q) / (gamma - 1), star.velocity + 2 * sound(star) / (gamma - 1), 1e-9);
}
auto gas(double r1, double u1, double p1, double r2, double u2, double p2, double gamma) -> fuzz::Verdict {
    const GasState l{r1, u1, p1};
    const GasState r{r2, u2, p2};
    const auto star = gas_riemann(l, r, gamma);
    const double fastest = 2 / (gamma - 1) * (std::sqrt(gamma * p1 / r1) + std::sqrt(gamma * p2 / r2));
    if (!star) {
        return holds(u2 - u1 >= fastest * (1 - 1e-6), "no solution");
    }
    const auto& [p, u, dl, dr, ls, rs] = *star;
    if (!left_wave(l, {dl, u, p}, gamma) || !left_wave({r2, -u2, p2}, {dr, -u, p}, gamma) || ls != (p > p1) || rs != (p > p2)) {
        return "the waves";
    }
    // The mirror image, and the far field.
    const auto mirrored = sample_gas_riemann({r2, -u2, p2}, {r1, -u1, p1}, gamma, -0.3);
    const auto at = sample_gas_riemann(l, r, gamma, 0.3);
    const auto far = sample_gas_riemann(l, r, gamma, -1e4);
    return holds(mirrored && at && near(at->density, mirrored->density, 1e-9) && near(at->velocity, -mirrored->velocity, 1e-9) && far && far->density == r1 &&
                     far->velocity == u1,
                 "a sample");
}
// The integral of the sampled solution over [-L, L] balances the fluxes at the ends.
auto gas_balance(double r1, double u1, double p1, double r2, double u2, double p2) -> fuzz::Verdict {
    const GasState l{r1, u1, p1};
    const GasState r{r2, u2, p2};
    if (!gas_riemann(l, r, 1.4)) {
        return fuzz::skip();
    }
    const double reach = 20;
    constexpr int n = 4000;
    FvState sum{};
    for (int k = 0; k < n; ++k) {
        const auto sample_gas_riemann_result = sample_gas_riemann(l, r, 1.4, reach * ((2 * k + 1.0) / n - 1));
        if (!sample_gas_riemann_result) { return "sample_gas_riemann gives an error"; }
        const FvState q = gas_state(*sample_gas_riemann_result, 1.4);
        for (const auto& [slot, v] : std::views::zip(sum, q)) {
            slot += v * 2 * reach / n;
        }
    }
    const auto euler = euler_system(1.4);
    if (!euler) { return "euler_system gives an error"; }
    const FvState a = gas_state(l, 1.4);
    const FvState b = gas_state(r, 1.4);
    for (const auto& [got, x, y, fx, fy] : std::views::zip(sum, a, b, euler->flux(a, 0), euler->flux(b, 0))) {
        // Three jumps, each misplaced by at most half a step.
        if (std::abs(got - (reach * (x + y) + fx - fy)) > 0.05 * (1 + std::abs(x) + std::abs(y) + std::abs(fx) + std::abs(fy))) {
            return "the balance";
        }
    }
    return fuzz::pass();
}
auto water(double h1, double u1, double h2, double u2, double g) -> fuzz::Verdict {
    const auto star = water_riemann({h1, u1}, {h2, u2}, g);
    if (!star) {
        return holds(u2 - u1 >= 2 * (std::sqrt(g * h1) + std::sqrt(g * h2)) * (1 - 1e-9), "no solution");
    }
    const auto wave = [&](double h0, double u0, double h, double u) {
        if (h <= h0) {
            return near(u0 + 2 * std::sqrt(g * h0), u + 2 * std::sqrt(g * h), 1e-9);
        }
        const double s = (h0 * u0 - h * u) / (h0 - h);
        return near(h0 * (u0 - s) * (u0 - s) + g * h0 * h0 / 2, h * (u - s) * (u - s) + g * h * h / 2, 1e-6);
    };
    const auto mirrored = sample_water_riemann({h2, -u2}, {h1, -u1}, g, -0.3);
    const auto at = sample_water_riemann({h1, u1}, {h2, u2}, g, 0.3);
    return sample_water_riemann({h1, u1}, {h2, u2}, g, -1e4).transform([&](const auto& value) -> fuzz::Verdict { return holds(wave(h1, u1, star->depth, star->velocity) && wave(h2, -u2, star->depth, -star->velocity) && mirrored && at && near(at->depth, mirrored->depth, 1e-9) &&
                     near(at->velocity, -mirrored->velocity, 1e-9) && value.depth == h1,
                 "the waves"); }).value_or(fuzz::Verdict{"sample_water_riemann gives an error"});
}

struct System {
    FluxSystem system;
    std::vector<RiemannFlux> kinds;
};
auto system_of(std::size_t which, fuzz::Source& s) -> System {
    using enum RiemannFlux;
    switch (which) {
        case 0:
            return {advection_system({real(s) * 2, real(s)}).value_or(FluxSystem{}), {rusanov, hll, roe, godunov}};
        case 1:
            return {convex_system([](double q) { return std::exp(q) - q; }, [](double q) { return std::exp(q) - 1; }, 0).value_or(FluxSystem{}), {rusanov, hll, roe, godunov}};
        case 2:
            return {shallow_water_system(1 + std::abs(real(s))).value_or(FluxSystem{}), {rusanov, hll, hllc, roe, godunov}};
        default:
            return {euler_system(1.2 + std::abs(real(s)) / 2).value_or(FluxSystem{}), {rusanov, hll, hllc, roe, godunov}};
    }
}
auto random_state(std::size_t which, fuzz::Source& s) -> FvState {
    const double rho = 1 + real(s) / 2;
    const double u = real(s);
    const double v = real(s);
    const double p = 1 + real(s) / 2;
    return which < 2 ? FvState{u} : which == 2 ? FvState{rho, rho * u, rho * v} : FvState{rho, rho * u, rho * v, p / 0.4 + rho * (u * u + v * v) / 2};
}
auto fluxes(std::uint64_t seed, std::size_t which) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto [system, kinds] = system_of(which, s);
    const FvState l = random_state(which, s);
    const FvState r = random_state(which, s);
    const std::size_t axis = s.below(2);
    // Reflection at a wall: the momenta change their signs, and so do the fluxes of the other quantities.
    const auto mirrored = [&](FvState q, double other) {
        for (std::size_t k = 0; double& v : q) {
            const bool normal = system.momentum && k == *system.momentum + axis;
            v *= normal ? -other : other;
            ++k;
        }
        return q;
    };
    for (const RiemannFlux kind : kinds) {
        const auto same = riemann_flux(system, kind, l, l, axis);
        const auto flux = riemann_flux(system, kind, l, r, axis);
        if (!same || !flux || !near(*same, system.flux(l, axis), 1e-12)) {
            return std::format("the flux {} of equal states", static_cast<int>(kind));
        }
        if (system.momentum) {
            const auto other = riemann_flux(system, kind, mirrored(r, 1), mirrored(l, 1), axis);
            if (!other || !near(mirrored(*other, -1), *flux, 1e-10)) {
                return std::format("the mirrored flux {}", static_cast<int>(kind));
            }
        } else {
            // Monotone in both arguments, except Roe's.
            const auto more_left = riemann_flux(system, kind, {l.front() + 0.1}, r, axis);
            const auto more_right = riemann_flux(system, kind, l, {r.front() + 0.1}, axis);
            if (kind == RiemannFlux::godunov && (more_left->front() < flux->front() - 1e-12 || more_right->front() > flux->front() + 1e-12)) {
                return "a monotone flux";
            }
        }
        // Close states: every solver agrees with upwinding to first order, so all are near f.
        FvState near_l = l;
        near_l.front() *= 1 + 1e-7;
        const auto close = riemann_flux(system, kind, near_l, l, axis);
        if (!close || !near(*close, system.flux(l, axis), 1e-5)) {
            return "the flux of close states";
        }
    }
    return holds(!riemann_flux(system, kinds.front(), l, r, 2) && !riemann_flux(system, kinds.front(), {std::numeric_limits<double>::quiet_NaN()}, r, 0), "an error");
}
auto scalar(std::uint64_t seed) -> fuzz::Verdict { return fluxes(seed, 1); }
auto linear(std::uint64_t seed) -> fuzz::Verdict { return fluxes(seed, 0); }
auto shallow(std::uint64_t seed) -> fuzz::Verdict { return fluxes(seed, 2); }
auto gases(std::uint64_t seed) -> fuzz::Verdict { return fluxes(seed, 3); }
auto any_flux(std::uint64_t seed, std::int64_t which) -> fuzz::Verdict { return fluxes(seed, static_cast<std::size_t>(which)); }

auto limiter(double a, double b, std::int64_t which) -> fuzz::Verdict {
    const auto kind = static_cast<CellReconstruction>(which);
    const auto slope = limited_slope(kind, a, b);
    if (kind == CellReconstruction::weno5 || !std::isfinite(a) || !std::isfinite(b)) {
        return holds(!slope, "an error");
    }
    if (!slope) {
        return holds(std::abs(a) > 1e300 || std::abs(b) > 1e300, "no slope");
    }
    if (kind == CellReconstruction::constant || kind == CellReconstruction::central) {
        return fuzz::pass();
    }
    // Harten's region: between 0 and twice the smaller slope; symmetric, and equal slopes are kept.
    const double bound = (a > 0 && b > 0) || (a < 0 && b < 0) ? 2 * std::min(std::abs(a), std::abs(b)) : 0;
    const auto same = limited_slope(kind, a, a);
    return limited_slope(kind, -a, -b).transform([&](const auto& value) -> fuzz::Verdict { return holds(std::abs(*slope) <= bound * (1 + 1e-15) && *slope * a >= 0 && *slope == limited_slope(kind, b, a) && *slope == -value &&
                     (!same || near(*same / 2, a / 2, 1e-15)),
                 "a limited slope"); }).value_or(fuzz::Verdict{"limited_slope gives an error"});
}
auto edge(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    // Each of the three parabolas is exact for degree 2, so the weights do not matter.
    const double a = real(s);
    const double b = real(s);
    const double c = real(s);
    const auto average = [&](double k) { return a + b * k + c * (k * k + 1.0 / 12); };
    const auto exact = weno5_edge({average(-2), average(-1), average(0), average(1), average(2)});
    std::array<double, 5> any{};
    std::ranges::generate(any, [&] { return real(s); });
    const auto weno5_edge_result = weno5_edge(any);
    if (!weno5_edge_result) { return "weno5_edge gives an error"; }
    const double moved = *weno5_edge_result + 3;
    std::ranges::for_each(any, [](double& v) { v += 3; });
    const auto raised = weno5_edge(any);
    if (!exact || !raised) { return "weno5_edge gives an error"; }
    return holds(near(*exact, a + b / 2 + c / 4, 1e-13) && near(*raised, moved, 1e-9) && !weno5_edge({0, 0, std::numeric_limits<double>::infinity(), 0, 0}), "an edge value");
}
auto grids(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const FvGrid grid{.cells = {1 + s.below(6), 1 + s.below(6)}, .lower = {-1 - real(s) / 2, -1}, .upper = {1 + real(s) / 2, 2}};
    const double a = real(s);
    const double b = real(s);
    const auto [x0, y0] = grid.lower;
    const auto [x1, y1] = grid.upper;
    // x^5 and x^2 y^2 are integrated exactly.
    const auto q = cell_averages(grid, [&](const auto& x) {
        const auto [u, v] = x;
        return FvState{a * std::pow(u, 5) + b * u * u * v * v, 1, u, v};
    });
    const auto q_result = q.and_then([&](const auto& value) { return total_content(grid, value); });
    if (!q_result) { return "q gives an error"; }
    const auto& [first, one, u, v] = *q_result;
    const auto part = [](double p, double l, double h) { return (std::pow(h, p) - std::pow(l, p)) / p; };
    const std::size_t i = s.below(8);
    const std::size_t j = s.below(8);
    const auto [nx, ny] = grid.cells;
    const auto center = cell_center(grid, i, j);
    const bool inside = i < nx && j < ny;
    return holds(near(first, a * part(6, x0, x1) * (y1 - y0) + b * part(3, x0, x1) * part(3, y0, y1), 1e-12) && near(one, (x1 - x0) * (y1 - y0), 1e-13) && center.has_value() == inside &&
                     (!inside || (near(center->front(), q->at(i + j * nx).at(2), 1e-12) && near(center->back(), q->at(i + j * nx).at(3), 1e-12))) &&
                     !total_content(grid, std::span{*q}.subspan(1)),
                 "the averages");
}
auto variation(const std::vector<FvState>& q) -> double {
    double out = std::abs(q.front().front() - q.back().front());
    for (const auto& [a, b] : std::views::zip(q, q | std::views::drop(1))) {
        out += std::abs(a.front() - b.front());
    }
    return out;
}
auto solution(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t which = s.below(4);
    const auto [system, kinds] = system_of(which, s);
    const bool plane = s.chance(0.5);
    const FvGrid grid{.cells = {2 + s.below(12), plane ? 2 + s.below(5) : 1}, .upper = {1, 2}};
    const auto [nx, ny] = grid.cells;
    std::vector<FvState> start(nx * ny);
    std::ranges::generate(start, [&] { return random_state(which, s); });
    const std::array wrap{FvBoundary::periodic, FvBoundary::periodic};
    FvOptions options{.flux = kinds.at(s.below(kinds.size())), .reconstruction = static_cast<CellReconstruction>(s.below(8)), .boundary = {wrap, wrap}, .cfl = 0.4, .order = 1 + s.below(3)};
    const auto after = solve_finite_volumes(system, grid, start, 0.2, options);
    if (!after) {
        // Unlimited or weakly dissipative schemes may leave the admissible gases; that must not happen at first order.
        return holds(which >= 1 && options.reconstruction != CellReconstruction::constant && after.error_or(MathError::overflow) == MathError::not_converged, "no solution");
    }
    if (after->time != 0.2) {
        return "the conserved quantities";
    }
    const auto total_content_result = total_content(grid, start);
    const auto total_content_result_2 = total_content(grid, after->averages);
    if (!total_content_result || !total_content_result_2) { return "total_content gives an error"; }
    if (!near(*total_content_result, *total_content_result_2, 1e-11)) {
        return "the conserved quantities";
    }
    // Harten's theorem needs one dimension, a limiter and forward Euler steps that keep the variation.
    const bool limited = options.reconstruction != CellReconstruction::central && options.reconstruction != CellReconstruction::weno5;
    if (which < 2 && !plane && limited && variation(after->averages) > variation(start) + 1e-10) {
        return std::format("the total variation {} from {}", variation(after->averages), variation(start));
    }
    // A shift of the data shifts the solution.
    std::vector<FvState> shifted = start;
    std::ranges::rotate(shifted, std::next(shifted.begin(), static_cast<std::ptrdiff_t>(plane ? nx * (ny - 1) : 1)));
    const auto moved = solve_finite_volumes(system, grid, shifted, 0.2, options);
    std::vector<FvState> expected = after->averages;
    std::ranges::rotate(expected, std::next(expected.begin(), static_cast<std::ptrdiff_t>(plane ? nx * (ny - 1) : 1)));
    return holds(moved && std::ranges::equal(expected, moved->averages, [](const FvState& a, const FvState& b) { return near(a, b, 1e-9); }), "a shifted solution");
}
// The axes are alike: exchanging x and y exchanges the solution.
auto axes(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const bool gas = s.chance(0.5);
    const auto system = (gas ? euler_system(1.4) : shallow_water_system(1)).value_or(FluxSystem{});
    const FvGrid grid{.cells = {5, 3}};
    const FvGrid turned{.cells = {3, 5}};
    std::vector<FvState> start(15);
    std::ranges::generate(start, [&] { return random_state(gas ? 3 : 2, s); });
    const auto transpose = [](const std::vector<FvState>& q, std::size_t nx) {
        std::vector<FvState> out;
        for (std::size_t i = 0; i < nx; ++i) {
            for (FvState state : q | std::views::drop(i) | std::views::stride(static_cast<std::ptrdiff_t>(nx))) {
                std::swap(state.at(1), state.at(2));
                out.push_back(state);
            }
        }
        return out;
    };
    const std::array wall{FvBoundary::reflecting, FvBoundary::reflecting};
    const std::array open{FvBoundary::outflow, FvBoundary::outflow};
    const auto a = solve_finite_volumes(system, grid, start, 0.1, {.flux = RiemannFlux::hllc, .reconstruction = CellReconstruction::minmod, .boundary = {wall, open}});
    const auto b = solve_finite_volumes(system, turned, transpose(start, 5), 0.1, {.flux = RiemannFlux::hllc, .reconstruction = CellReconstruction::minmod, .boundary = {open, wall}});
    if (!a || !b) {
        return fuzz::skip();
    }
    return holds(std::ranges::equal(transpose(a->averages, 5), b->averages, [](const FvState& x, const FvState& y) { return near(x, y, 1e-10); }), "the other axis");
}
auto hostile(double a, double b) -> fuzz::Verdict {
    const auto fine = [](const auto& r, auto... parts) { return !r || (std::isfinite((*r).*parts) && ...); };
    const auto advection = advection_system({a, b});
    const auto after = advection.and_then([&](const FluxSystem& s) { return solve_finite_volumes(s, {.cells = {3, 1}, .upper = {b, 1}}, {FvState{a}, FvState{b}, FvState{1}}, 1, {.max_steps = 20}); });
    return holds(fine(gas_riemann({a, b, 1}, {1, 0, b}, 1.4), &GasRiemann::pressure, &GasRiemann::velocity, &GasRiemann::density_left, &GasRiemann::density_right) &&
                     fine(sample_gas_riemann({1, a, 1}, {b, 0, a}, 2, a), &GasState::density, &GasState::velocity, &GasState::pressure) &&
                     fine(water_riemann({a, b}, {b, a}, 1), &WaterState::depth, &WaterState::velocity) &&
                     fine(sample_water_riemann({1, b}, {a, 0}, b, a), &WaterState::depth, &WaterState::velocity) && euler_system(a).has_value() == (a > 1 && std::isfinite(a)) &&
                     shallow_water_system(a).has_value() == (a > 0 && std::isfinite(a)) && !convex_system({}, {}, a) && advection.has_value() == (std::isfinite(a) && std::isfinite(b)) &&
                     (!after || std::ranges::all_of(after->averages, [](const FvState& q) { return std::isfinite(q.front()); })) && !solve_finite_volumes({}, {}, {}, a) &&
                     !cell_averages({}, {}) && cell_center({.lower = {a, 0}, .upper = {b, 1}}, 0).has_value() == (std::isfinite(a) && std::isfinite(b) && a < b && std::isfinite(b - a)),
                 "a value that is not finite");
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    const auto any = fuzz::Arbitrary<double>::make();
    using fuzz::integers;
    using fuzz::reals;
    return fuzz::Suite("fuzz: nimblecas.finite_volumes")
        .function("gas_riemann", gas, reals(0.1, 5), reals(-3, 3), reals(0.1, 5), reals(0.1, 5), reals(-3, 3), reals(0.1, 5), reals(1.1, 2))
        .function("sample_gas_riemann", gas_balance, reals(0.2, 3), reals(-2, 2), reals(0.2, 3), reals(0.2, 3), reals(-2, 2), reals(0.2, 3))
        .function("water_riemann", water, reals(0.05, 5), reals(-5, 5), reals(0.05, 5), reals(-5, 5), reals(0.5, 10))
        .function("sample_water_riemann", water, reals(0.05, 5), reals(-5, 5), reals(0.05, 5), reals(-5, 5), reals(0.5, 10))
        .function("advection_system", linear, seeds)
        .function("convex_system", scalar, seeds)
        .function("shallow_water_system", shallow, seeds)
        .function("euler_system", gases, seeds)
        .function("riemann_flux", any_flux, seeds, integers(0, 3))
        .function("limited_slope", limiter, any, any, integers(0, 7))
        .function("weno5_edge", edge, seeds)
        .function("cell_center", grids, seeds)
        .function("cell_averages", grids, seeds)
        .function("total_content", grids, seeds)
        .function("solve_finite_volumes", solution, seeds)
        .law("exchanged axes", axes, seeds)
        .law("any argument", hostile, any, any)
        .run();
}
