// Fuzz tests for nimblecas.fields (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.linear_systems;
import nimblecas.simulation;
import nimblecas.fields;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::sim;
using fuzz::Verdict;

namespace {

struct Random {
    explicit Random(std::int64_t seed)
        : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 13) {}
    auto between(double lo, double hi) -> double {
        return lo + (hi - lo) * static_cast<double>(engine() % 1000001) / 1000000.0;
    }
    auto count(std::size_t lo, std::size_t hi) -> std::size_t {
        return lo + engine() % (hi - lo + 1);
    }
    std::mt19937_64 engine;
};

auto num(double v) -> Expr { return Expr::real(v); }
constexpr double pi = std::numbers::pi;

auto final_of(const Model& m, double end, const std::string& name, bool balance)
    -> std::expected<double, std::string> {
    SimulationOptions options;
    options.samples = 5;
    const auto run = simulate(m, end, options);
    if (!run) {
        return std::unexpected(run.error().message);
    }
    if (balance) {
        double scale = 1.0;
        for (std::size_t k = 0; k < run->stored.size(); ++k) {
            scale = std::max({scale, std::abs(run->stored[k]), std::abs(run->supplied[k]),
                              std::abs(run->lost[k])});
        }
        auto supplied = run->supplied.begin();
        auto lost = run->lost.begin();
        for (const double e : run->stored) {
            const double gap = e - run->stored.front() - *supplied++ + *lost++;
            if (!(std::abs(gap) <= 1e-5 * scale)) {
                return std::unexpected(std::format("energy off by {} of {}", gap, scale));
            }
        }
    }
    const auto v = series(*run, name);
    if (!v || v->empty()) {
        return std::unexpected("no variable " + name);
    }
    return v->back();
}

auto agrees(const std::expected<double, std::string>& got, double want, double tolerance)
    -> Verdict {
    if (!got) {
        return got.error();
    }
    return std::abs(*got - want) <= tolerance * (1.0 + std::abs(want))
               ? fuzz::pass()
               : Verdict{std::format("{} instead of {}", *got, want)};
}

auto rod(Random& x) -> Rod {
    return {.elements = x.count(1, 6), .length = x.between(0.5, 2), .area = x.between(0.5, 2),
            .conductivity = x.between(0.5, 5), .capacity = x.between(0.5, 5),
            .temperature = x.between(-10, 10)};
}

// Heated at one end and insulated at the other, the rod takes in what the source gives.
auto rod_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const auto r = rod(x);
    const double q = x.between(-5, 5);
    const auto c = heat_rod("r", r);
    if (!c) {
        return "refused";
    }
    const Model m{.components = {heat_source("q", num(q)), *c},
                  .connections = {{"q.port", "r.a"}},
                  .open = {"r.b"}};
    SimulationOptions options;
    options.samples = 5;
    const auto run = simulate(m, 1, options);
    if (!run) {
        return run.error().message;
    }
    const double taken = run->stored.back() - run->stored.front();
    return std::abs(taken - q) <= 1e-7 * (1 + std::abs(q)) &&
                   std::abs(run->supplied.back() - q) <= 1e-7 * (1 + std::abs(q))
               ? fuzz::pass()
               : Verdict{std::format("took {} of {}", taken, q)};
}

auto wire_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const auto r = rod(x);
    const double rho = x.between(0.5, 3);
    const double current = x.between(-2, 2);
    const double alpha = x.between(0, 0.01);
    const auto c = electrothermal_rod("w", r, rho, alpha, r.temperature);
    if (!c) {
        return "refused";
    }
    const Model m{.components = {current_source("s", num(current)), *c, ground("g")},
                  .connections = {{"s.n", "w.p"}, {"w.n", "s.p"}, {"g.p", "s.p"}},
                  .open = {"w.a", "w.b"}};
    // Uniform: c A dT/dt = i^2 rho (1 + alpha dT) / A.
    const double a = current * current * rho / (r.capacity * r.area * r.area);
    const double rise = alpha > 0 ? std::expm1(a * alpha) / alpha : a;
    return agrees(final_of(m, 1, "w.T0", false), r.temperature + rise, 1e-6);
}

auto bar_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    auto r = rod(x);
    const double q = x.between(-5, 5);
    const double expansion = x.between(0.01, 0.1);
    const double young = x.between(10, 100);
    const auto c = thermoelastic_bar("b", r, expansion, young);
    if (!c) {
        return "refused";
    }
    const Model m{.components = {*c, heat_source("q", num(q)), fixed_point("l", 0),
                                 spring("k", 5, 0), fixed_point("e", 0)},
                  .connections = {{"q.port", "b.a"}, {"l.flange", "b.left"},
                                  {"b.right", "k.b"}, {"k.a", "e.flange"}},
                  .open = {"b.b"}};
    // The free growth expansion q t / (c A), shared with the spring: x = growth - compliance k x.
    const double growth = expansion * q / (r.capacity * r.area);
    const double compliance = r.length / (young * r.area);
    return agrees(final_of(m, 1, "b.right_x", true), growth / (1 + 5 * compliance), 1e-6);
}

auto beam_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const Beam beam{.elements = x.count(1, 5), .length = x.between(0.5, 3),
                    .rigidity = x.between(10, 500), .line_density = x.between(0.5, 5)};
    const double load = x.between(-10, 10);
    const auto c = cantilever("b", beam);
    if (!c) {
        return "refused";
    }
    // Held by a spring of stiffness s, the tip settles at F / (3 E I / L^3 + s): check the
    // equilibrium through the linear model, -C A^-1 B + D.
    auto loaded = force("f", Expr::symbol("load"));
    loaded.parameters = {{"load", load}};
    const Model m{.components = {*c, loaded}, .connections = {{"f.flange", "b.tip"}}};
    const std::vector<std::string> in{"f.load"};
    const std::vector<std::string> out{"b.tip_x"};
    const auto lin = linearize(m, in, out);
    if (!lin) {
        return lin.error().message;
    }
    const auto gain = lti::solve(lin->a, lin->b);
    if (!gain) {
        return "singular";
    }
    double dc = lin->d.at(0, 0);
    for (std::size_t j = 0; j < lin->a.rows(); ++j) {
        dc -= lin->c.at(0, j) * gain->at(j, 0);
    }
    const double want = std::pow(beam.length, 3) / (3 * beam.rigidity);
    return std::abs(dc / want - 1) <= 1e-7 ? fuzz::pass()
                                           : Verdict{std::format("{} instead of {}", dc, want)};
}

auto field_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const std::size_t n = x.count(2, 12);
    const double length = x.between(0.5, 2);
    const double d = x.between(0.05, 1);
    const double k = x.between(0, 2);
    const auto c = reaction_diffusion(
        "f", n, length, x.between(0.5, 2), d, num(-k).mul(Expr::symbol("u")),
        [=](double at) { return 1 + std::cos(pi * at / length); });
    if (!c) {
        return "refused";
    }
    const double h = length / static_cast<double>(n);
    const double rate = 4 * d / (h * h) * std::pow(std::sin(pi / (2.0 * static_cast<double>(n))), 2);
    const Model m{.components = {*c}, .open = {"f.a", "f.b"}};
    return agrees(final_of(m, 1, "f.u0", false), std::exp(-k) * (1 + std::exp(-rate)), 1e-6);
}

auto spectral_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const double length = x.between(0.5, 2);
    const double d = x.between(0.05, 0.5);
    const double left = x.between(-3, 3);
    const double right = x.between(-3, 3);
    const auto line = [=](double at) { return left + (right - left) * at / length; };
    const auto c = spectral_rod("r", 12, length, d, 1, [=](double at) {
        return line(at) + std::sin(pi * at / length);
    });
    if (!c) {
        return "refused";
    }
    const Model m{.components = {temperature_source("a", num(left)), *c,
                                 temperature_source("b", num(right))},
                  .connections = {{"a.port", "r.a"}, {"r.b", "b.port"}}};
    const double decay = std::exp(-d * std::pow(pi / length, 2));
    return agrees(final_of(m, 1, "r.u6", false), line(length / 2) + decay, 1e-6);
}

// A liquid line between a reservoir and a closed end conserves energy without resistance, and
// loses what the balance says with it.
auto line_law(std::int64_t seed) -> Verdict {
    Random x(seed);
    const Line line{.sections = x.count(1, 8), .length = x.between(1, 10),
                    .area = x.between(0.005, 0.05), .density = x.between(500, 1500),
                    .bulk_modulus = x.between(1e8, 3e9),
                    .resistance = x.between(0, 1) < 0.5 ? 0.0 : x.between(1e3, 1e5),
                    .pressure = x.between(1e3, 1e4)};
    const auto c = fluid_line("l", line);
    if (!c) {
        return "refused";
    }
    const double crossing = line.length / std::sqrt(line.bulk_modulus / line.density);
    const double step = x.between(100, 1000);
    const auto ramp = num(step).mul(
        num(1).add(num(-1).mul(Expr::apply("exp", {num(-1 / crossing).mul(time_symbol())}))));
    const Model m{.components = {reservoir("o", line.pressure), pump("u", ramp), *c},
                  .connections = {{"o.port", "u.a"}, {"u.b", "l.a"}},
                  .open = {"l.b"}};
    const auto got = final_of(m, 8 * crossing, "l.p0", true);
    return agrees(got, line.pressure + step * (1 - std::exp(-8.0)), 1e-7);
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("fuzz: nimblecas.fields", 15)
        .function("heat_rod", rod_law, seed)
        .function("electrothermal_rod", wire_law, seed)
        .function("thermoelastic_bar", bar_law, seed)
        .function("cantilever", beam_law, seed)
        .function("reaction_diffusion", field_law, seed)
        .function("spectral_rod", spectral_law, seed)
        .function("fluid_line", line_law, seed)
        .run();
}
