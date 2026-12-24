// Fuzz tests for nimblecas.fluid_structure (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed: a small mesh in two or three dimensions, the materials and a height below which is the body.

import std;
import nimblecas.core;
import nimblecas.finite_elements;
import nimblecas.fluid_structure;
import nimblecas.fuzz;

using namespace nimblecas;
using fuzz::Verdict;

namespace {

struct Random {
    explicit Random(std::int64_t seed) : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 7) {}
    auto below(std::uint64_t n) -> std::uint64_t { return engine() % n; }
    auto between(double lo, double hi) -> double { return lo + (hi - lo) * static_cast<double>(below(1000001)) / 1000000.0; }
    std::mt19937_64 engine;
};
struct Case {
    SimplexMesh mesh;
    FluidStructureProblem problem;
};
// The body is below x_2 = 1.
auto random_case(Random& r) -> Case {
    Case out;
    const std::size_t across = 2 + r.below(2);
    out.mesh = (r.below(2) == 0 ? rectangle_mesh(r.between(0.5, 2), 2, across, 4) : box_mesh({r.between(0.5, 2), 2, 1}, {2, 2, 1})).value_or(SimplexMesh{});
    const double mu = r.between(0.2, 10);
    out.problem = {.fluid_density = r.between(0.2, 3), .viscosity = r.between(0.05, 3), .body_density = r.between(0.2, 5), .lame_lambda = r.between(-0.3, 4) * mu, .lame_mu = mu};
    out.problem.body = [](const FePoint& x) { return x[1] < 1.0; };
    return out;
}

// Whatever drives it, the energy changes by the work less what the viscosity takes, and no fluid is gained or lost.
auto energy_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    Case c = random_case(r);
    std::array<double, 6> k{};
    std::ranges::generate(k, [&] { return r.between(-1, 1); });
    c.problem.force = [&](const FePoint& x, double t) { return FePoint{k[0] * x[1], k[1] * std::cos(2 * t), 0.0}; };
    c.problem.traction = [&](const FePoint& x, double t) { return FePoint{k[2] * t, k[3] * x[0], 0.0}; };
    c.problem.velocity = [&](const FePoint& x, double t) { return x[1] == 0.0 ? std::optional{FePoint{k[4] * std::sin(t), 0.0, 0.0}} : std::nullopt; };
    c.problem.first_displacement = [&](const FePoint& x) { return FePoint{0.0, k[5] * x[1] * (1.0 - x[1]), 0.0}; };
    const auto flow = solve_fluid_structure(c.mesh, c.problem, {.end = r.between(0.1, 3), .steps = 1 + r.below(8)});
    if (!flow) {
        return "refused";
    }
    double scale = 1e-3;
    double gap = 0.0;
    double before = 0.0;
    for (const FluidStructureState& s : flow->states) {
        scale = std::max({scale, s.energy, std::abs(s.supplied), s.dissipated});
        gap = std::max(gap, std::abs(s.energy - flow->states.front().energy - s.supplied + s.dissipated));
        if (s.dissipated < before - 1e-12 * scale) {
            return "the viscosity gives energy";
        }
        before = s.dissipated;
    }
    if (!(gap <= 1e-8 * scale)) {
        return std::format("energy off by {} of {}", gap, scale);
    }
    // The flux through the walls and the free surface, less what the body gives at x_2 = 1, by the divergence over all fluid cells.
    const FeSpace& space = flow->space;
    double swelling = 0.0;
    double size = 1e-6;
    for (std::size_t cell = 0; cell < space.mesh.cells.size(); ++cell) {
        for (const FePointValues& p : cell_points(space, cell, 2).value_or(std::vector<FePointValues>{})) {
            for (std::size_t i = 0; i < p.values.size() && p.place[1] > 1.0; ++i) {
                const FePoint& v = flow->states.back().velocity[space.cell_nodes[cell][i]];
                const double part = p.weight * (v[0] * p.slopes[i][0] + v[1] * p.slopes[i][1] + v[2] * p.slopes[i][2]);
                swelling += part;
                size += std::abs(part);
            }
        }
    }
    // With theta = 1/2 the velocity between the ends is free of divergence, so after steps from a start that is, all are.
    return std::abs(swelling) <= 1e-8 * size ? fuzz::pass() : Verdict{std::format("the fluid swells by {}", swelling)};
}

// All go with one velocity: no strain rate, no pressure, no energy lost to the viscosity, and the
// fields are those of the motion.
auto carried_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    Case c = random_case(r);
    const FePoint way{r.between(-1, 1), r.between(-1, 1), c.mesh.dimension == 3 ? r.between(-1, 1) : 0.0};
    c.problem.velocity = [&](const FePoint&, double) { return std::optional{way}; };
    c.problem.first_velocity = [&](const FePoint&) { return way; };
    const double end = r.between(0.1, 3);
    const auto flow = solve_fluid_structure(c.mesh, c.problem, {.end = end, .steps = 1 + r.below(5), .theta = r.below(2) == 0 ? 0.5 : r.between(0.5, 1)});
    if (!flow) {
        return "refused";
    }
    const FluidStructureState& last = flow->states.back();
    double miss = std::abs(last.dissipated);
    for (std::size_t i = 0; i < flow->space.nodes.size(); ++i) {
        for (std::size_t a = 0; a < 3; ++a) {
            miss = std::max(miss, std::abs(last.velocity[i].at(a) - way.at(a)));
            miss = std::max(miss, flow->space.nodes[i][1] <= 1.0 ? std::abs(last.displacement[i].at(a) - end * way.at(a)) : std::abs(last.displacement[i].at(a)));
        }
    }
    for (const double p : last.pressure) {
        miss = std::max(miss, std::abs(p));
    }
    return miss <= 1e-8 ? fuzz::pass() : Verdict{std::format("a common motion is off by {}", miss)};
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("nimblecas.fluid_structure", 25)
        .function("solve_fluid_structure", energy_law, seed)
        .law("a common motion", carried_law, seed)
        .run();
}
