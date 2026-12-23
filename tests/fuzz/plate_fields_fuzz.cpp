// Fuzz laws for nimblecas.plate_fields.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.finite_elements;
import nimblecas.plate_fields;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::sim;
using fuzz::Verdict;

namespace {

struct Strip {
    double width = 1;
    double height = 1;
    std::size_t along = 1;
    std::size_t across = 1;
    double sheet = 1;
};

auto strip_of(std::int64_t seed) -> Strip {
    std::mt19937_64 engine(static_cast<std::uint64_t>(seed));
    const auto some = [&engine] { return 0.2 + 0.1 * static_cast<double>(engine() % 40); };
    Strip s;
    s.width = some();
    s.height = some();
    s.along = 1 + engine() % 5;
    s.across = 1 + engine() % 5;
    s.sheet = some();
    return s;
}

auto ends(double width) -> std::vector<PlatePort> {
    return {{"a", [width](const FePoint& x) { return x[0] < 1e-9 * width; }},
            {"b", [width](const FePoint& x) { return x[0] > width * (1 - 1e-9); }}};
}

// The strip's conductance is sheet * height / width on every mesh.
auto conductance_law(std::int64_t seed) -> Verdict {
    const Strip s = strip_of(seed);
    const auto g = rectangle_mesh(s.width, s.height, s.along, s.across)
                       .and_then([&](const SimplexMesh& m) {
                           return plate_conductance(m, s.sheet, ends(s.width));
                       });
    if (!g) {
        return "refused a strip";
    }
    const double want = s.sheet * s.height / s.width;
    double i = 0;
    for (const auto& row : g->conductance) {
        double j = 0;
        for (const double v : row) {
            if (!(std::abs(v - (i == j ? want : -want)) <= 1e-7 * want)) {
                return "not the conductance of the strip";
            }
            ++j;
        }
        ++i;
    }
    const auto part = plate_network("p", *g, Domain::electrical);
    if (!part || part->pins.size() != 2 || part->equations.size() != 2) {
        return "no network part";
    }
    return fuzz::pass();
}

// Contacts at two boundary arcs chosen at random: symmetric, rows of sum zero, positive on the
// diagonal, and no smaller on the mesh given than refined.
auto arcs_law(std::int64_t seed) -> Verdict {
    std::mt19937_64 engine(static_cast<std::uint64_t>(seed));
    const std::size_t n = 2 + engine() % 5;
    const double low = static_cast<double>(1 + engine() % n) / static_cast<double>(n);
    const double high = static_cast<double>(engine() % n) / static_cast<double>(n);
    const std::vector<PlatePort> ports{
        {"a", [low](const FePoint& x) { return x[0] < 1e-9 && x[1] < low + 1e-9; }},
        {"b", [high](const FePoint& x) { return x[0] > 1 - 1e-9 && x[1] > high - 1e-9; }}};
    const auto g = rectangle_mesh(1, 1, n, n).and_then(
        [&](const SimplexMesh& m) { return plate_conductance(m, 1.0, ports); });
    if (!g) {
        return "refused";
    }
    const auto& c = g->conductance;
    if (!(c[0][0] > 0 && c[1][1] > 0 && std::abs(c[0][1] - c[1][0]) < 1e-7 &&
          std::abs(c[0][0] + c[0][1]) < 1e-7 && c[0][0] <= c[0][0] + g->change[0][0])) {
        return "not a conductance matrix";
    }
    return fuzz::pass();
}

// The plate from a uniform temperature with both ends held there stays there.
auto plate_law(std::int64_t seed) -> Verdict {
    const Strip s = strip_of(seed);
    const double at = s.sheet * 10;
    const auto plate = rectangle_mesh(s.width, s.height, s.along, s.across)
                           .and_then([&](const SimplexMesh& m) {
                               return heat_plate("p", m, {.temperature = at}, ends(s.width));
                           });
    if (!plate) {
        return "refused a plate";
    }
    const Model model{.components = {*plate, temperature_source("a", Expr::real(at))},
                      .connections = {{"a.port", "p.a"}},
                      .open = {"p.b"}};
    const auto run = simulate(model, 1.0, {.samples = 3});
    if (!run) {
        return run.error().message;
    }
    for (const auto& name : plate->variables) {
        if (name.starts_with('T')) {
            const auto v = series(*run, "p." + name);
            if (!v || !(std::abs(v->back() - at) <= 1e-6 * at)) {
                return "moved from rest";
            }
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("fuzz: nimblecas.plate_fields", 60)
        .function("plate_conductance", conductance_law, seed)
        .function("plate_conductance", arcs_law, seed)
        .function("plate_network", conductance_law, seed)
        .function("heat_plate", plate_law, seed)
        .run();
}
