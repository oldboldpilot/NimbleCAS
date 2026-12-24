// Fuzz tests for nimblecas.thermo_elasticity (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed: a small mesh in two or three dimensions and a material.

import std;
import nimblecas.core;
import nimblecas.finite_elements;
import nimblecas.thermo_elasticity;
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
    FeSpace space;
    ThermoElasticMaterial material;
};
auto random_case(Random& r) -> Case {
    const std::size_t d = 2 + r.below(2);
    const std::size_t a = 1 + r.below(2);
    const std::size_t b = 1 + r.below(2);
    const auto mesh = d == 2 ? rectangle_mesh(r.between(0.5, 2), r.between(0.5, 2), a + 1, b + 1) : box_mesh({r.between(0.5, 2), r.between(0.5, 2), 1.0}, {a, b, 1});
    const std::size_t degree = 1 + r.below(2);
    Case out;
    out.space = mesh.and_then([&](const SimplexMesh& m) { return make_space(m, degree); }).value_or(FeSpace{});
    const double mu = r.between(0.2, 5);
    out.material = {.lame_lambda = r.between(-0.3, 4) * mu, .lame_mu = mu, .expansion = r.between(-0.05, 0.1), .conductivity = r.between(0, 3), .capacity = r.between(0.3, 4), .reference = r.between(1, 50), .density = r.below(2) == 0 ? 0.0 : r.between(0.1, 3)};
    return out;
}

// Whatever is done to the body, its energy changes by what came in less what was lost.
auto energy_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Case c = random_case(r);
    std::array<double, 12> k{};
    std::ranges::generate(k, [&] { return r.between(-1, 1); });
    ThermoElasticProblem p{.material = c.material};
    p.force = [&](const FePoint& x, double t) { return FePoint{k[0] + k[1] * x[1] * t, k[2] * std::sin(3 * t), k[3] * x[0]}; };
    p.heat = [&](const FePoint& x, double t) { return k[4] * std::cos(2 * t) * x[0]; };
    p.traction = [&](const FePoint& x, double t) { return FePoint{k[5] * t, k[6] * x[0], 0.0}; };
    p.flux = [&](const FePoint& x, double t) { return k[7] * x[1] + k[8] * t; };
    p.displacement = [&](const FePoint& x, double t) { return x[0] == 0.0 ? std::optional{FePoint{0.1 * k[9] * t, 0.0, 0.0}} : std::nullopt; };
    if (r.below(2) == 0) {
        p.change = [&](const FePoint& x, double t) { return x[1] == 0.0 ? std::optional{k[10] * std::sin(t)} : std::nullopt; };
    }
    p.first_change = [&](const FePoint& x) { return k[11] * x[1]; };
    const auto all = solve_thermo_elasticity(c.space, p, {.end = r.between(0.1, 3), .steps = 1 + r.below(12)});
    if (!all) {
        return "refused";
    }
    double scale = 1e-3;
    double gap = 0.0;
    for (const ThermoElasticState& s : *all) {
        scale = std::max({scale, s.energy, std::abs(s.supplied), s.dissipated});
        gap = std::max(gap, std::abs(s.energy - all->front().energy - s.supplied + s.dissipated));
        if (s.dissipated < -1e-12 * scale) {
            return "conduction gives energy";
        }
    }
    return gap <= 1e-9 * scale ? fuzz::pass() : Verdict{std::format("energy off by {} of {}", gap, scale)};
}

// Fields that are linear in space and time, w = q t and u = t G x, with the heat and tractions that they need: they are in every
// space, and no step makes an error. The stress is the same everywhere.
auto patch_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Case c = random_case(r);
    const std::size_t d = c.space.mesh.dimension;
    const ThermoElasticMaterial& m = c.material;
    std::array<std::array<double, 3>, 3> g{};
    for (std::size_t a = 0; a < d; ++a) {
        for (std::size_t b = 0; b < d; ++b) {
            g.at(a).at(b) = r.between(-0.1, 0.1);
        }
    }
    const double rate = r.between(-1, 1);
    const double beta = (3 * m.lame_lambda + 2 * m.lame_mu) * m.expansion;
    const double trace = g[0][0] + g[1][1] + g[2][2];
    const auto u = [&](const FePoint& x, double t) {
        FePoint out{};
        for (std::size_t a = 0; a < d; ++a) {
            for (std::size_t b = 0; b < d; ++b) {
                out.at(a) += t * g.at(a).at(b) * x.at(b);
            }
        }
        return out;
    };
    ThermoElasticProblem p{.material = m};
    p.displacement = [&](const FePoint& x, double t) { return std::optional{u(x, t)}; };
    p.heat = [&](const FePoint&, double) { return m.capacity * rate + m.reference * beta * trace; };
    p.first_velocity = [&](const FePoint& x) { return u(x, 1.0); };
    const double end = r.between(0.2, 2);
    const auto all = solve_thermo_elasticity(c.space, p, {.end = end, .steps = 1 + r.below(6), .theta = r.below(2) == 0 ? 0.5 : r.between(0.5, 1)});
    if (!all) {
        return "refused";
    }
    const ThermoElasticState& last = all->back();
    double miss = 0.0;
    for (std::size_t i = 0; i < c.space.nodes.size(); ++i) {
        const FePoint want = u(c.space.nodes[i], end);
        for (std::size_t a = 0; a < d; ++a) {
            miss = std::max(miss, std::abs(last.displacement[i].at(a) - want.at(a)));
        }
        miss = std::max(miss, std::abs(last.change[i] - rate * end));
    }
    if (!(miss <= 1e-8)) {
        return std::format("linear fields are off by {}", miss);
    }
    const auto stress = thermo_elastic_stress(c.space, m, last, r.below(c.space.mesh.cells.size()));
    for (std::size_t a = 0; a < 3; ++a) {
        for (std::size_t b = 0; b < 3; ++b) {
            const double want = end * (m.lame_mu * (g.at(a).at(b) + g.at(b).at(a)) + (a == b ? m.lame_lambda * trace - beta * rate : 0.0));
            const double have = stress.transform([&](const auto& s) { return s.at(a).at(b); }).value_or(1e9);
            if (!(std::abs(have - want) <= 1e-6 * (1 + m.lame_mu + std::abs(m.lame_lambda) + std::abs(beta)))) {
                return std::format("a stress {} instead of {}", have, want);
            }
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("nimblecas.thermo_elasticity", 40)
        .function("solve_thermo_elasticity", energy_law, seed)
        .function("thermo_elastic_stress", patch_law, seed)
        .run();
}
