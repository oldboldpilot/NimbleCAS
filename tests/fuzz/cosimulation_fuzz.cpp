// Fuzz tests for nimblecas.cosimulation (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.linear_systems;
import nimblecas.simulation;
import nimblecas.cosimulation;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::sim;
using fuzz::Verdict;

namespace {

using Names = std::vector<std::string>;
using Links = std::vector<SignalLink>;
using Fixed = std::vector<std::pair<std::string, double>>;
using Inputs = std::vector<std::vector<double>>;

struct Random {
    explicit Random(std::int64_t seed) : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 7) {}
    auto below(std::uint64_t n) -> std::uint64_t { return engine() % n; }
    auto between(double lo, double hi) -> double { return lo + (hi - lo) * static_cast<double>(below(1000001)) / 1000000.0; }
    std::mt19937_64 engine;
};
auto num(double v) -> Expr { return Expr::real(v); }
auto holds(bool right, const std::string& what) -> Verdict { return right ? fuzz::pass() : Verdict{what}; }
auto verdict(const Checked<Verdict>& r) -> Verdict {
    return r.or_else([](const ModelError& e) -> Checked<Verdict> { return Verdict{"an error: " + e.message}; }).value_or(fuzz::pass());
}
auto coupling(Random& r) -> Coupling {
    const auto k = r.below(3);
    return k == 0 ? Coupling::jacobi : k == 1 ? Coupling::gauss_seidel : Coupling::iterated;
}

// y = gain u + offset at once.
auto line(const std::string& name, double gain, double offset) -> CosimulationUnit {
    return {.name = name, .inputs = {"u"}, .outputs = {"y"}, .start = 0,
            .advance = [=](const std::any& state, double from, double to, std::span<const std::vector<double>> u) -> Checked<UnitStep> {
                double value = 0.0;
                for (const double c : u.front() | std::views::reverse) {
                    value = value * (to - from) + c;
                }
                return UnitStep{.state = state, .outputs = {gain * value + offset}};
            }};
}

// Lines that read each other at random: y_i - g_i y_j(i) = c_i.
auto loops_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = 2 + r.below(3);
    std::vector<CosimulationUnit> units;
    Links links;
    RealMatrix a = lti::identity(n);
    RealMatrix b(n, 1);
    for (std::size_t i = 0; i < n; ++i) {
        const double g = r.between(-3, 3);
        const std::size_t j = r.below(n);
        b(i, 0) = r.between(-3, 3);
        a(i, j) -= g;
        units.push_back(line(std::format("u{}", i), g, b.at(i, 0)));
        links.push_back({.from = std::format("u{}.y", j), .to = std::format("u{}.u", i)});
    }
    const auto want = lti::solve(a, b);
    const double condition = lti::thin_svd(a).transform([](const lti::SingularValues& s) { return s.s.front() / s.s.back(); }).value_or(1e30);
    if (!want || !(condition < 1e3)) {
        return fuzz::pass();
    }
    return verdict(cosimulate(units, links, Fixed{}, 0.5, {.coupling = Coupling::iterated, .step = 0.125}).transform([&](const CosimulationResult& have) {
        double miss = have.times.size() == 5 && have.times.back() == 0.5 ? 0.0 : 1e9;
        for (const auto& row : have.values) {
            for (std::size_t i = 0; i < n; ++i) {
                miss = std::max(miss, std::abs(row.at(i) - want->at(i, 0)));
            }
        }
        return holds(miss <= 1e-7 * condition, std::format("a loop of {} off by {}", n, miss));
    }));
}

// x' = a x + b other + c, with `other` from outside.
auto first_order(double a, double b, double c, double x0) -> Model {
    Component m;
    m.name = "m";
    m.variables = {"x"};
    m.parameters = {{"other", 0.0}};
    const Expr x = Expr::symbol("x");
    m.equations = {der(x).add(num(-a).mul(x)).add(num(-b).mul(Expr::symbol("other"))).add(num(-c))};
    m.initial = {{"x", x0}};
    return {.components = {m}};
}
struct Pair {
    std::array<double, 4> a{};  // of the whole system, by rows
    std::array<double, 2> c{};
    std::array<double, 2> x{};
};
auto random_pair(Random& r) -> Pair {
    Pair p;
    p.a = {r.between(-2, 0.3), r.between(-1, 1), r.between(-1, 1), r.between(-2, 0.3)};
    p.c = {r.between(-1, 1), r.between(-1, 1)};
    p.x = {r.between(-2, 2), r.between(-2, 2)};
    return p;
}
auto units_of(const Pair& p, double horizon) -> Checked<std::vector<CosimulationUnit>> {
    const Names in{"m.other"};
    const Names out{"m.x"};
    return zip_results(model_unit("p", first_order(p.a[0], p.a[1], p.c[0], p.x[0]), in, out, horizon), model_unit("q", first_order(p.a[3], p.a[2], p.c[1], p.x[1]), in, out, horizon))
        .transform(unpacked([](const CosimulationUnit& a, const CosimulationUnit& b) { return std::vector{a, b}; }));
}
// The whole at time t, with the constants as a third state.
auto whole(const Pair& p, double t) -> std::pair<double, double> {
    RealMatrix a(3, 3, {t * p.a[0], t * p.a[1], t * p.c[0], t * p.a[2], t * p.a[3], t * p.c[1], 0, 0, 0});
    return lti::expm(a).transform([&](const RealMatrix& e) { return std::pair{e.at(0, 0) * p.x[0] + e.at(0, 1) * p.x[1] + e.at(0, 2), e.at(1, 0) * p.x[0] + e.at(1, 1) * p.x[1] + e.at(1, 2)}; }).value_or(std::pair{1e30, 1e30});
}
auto error_of(const Pair& p, const CosimulationResult& r) -> double {
    double out = 0.0;
    auto row = r.values.begin();
    for (const double t : r.times) {
        const auto [x, y] = whole(p, t);
        out = std::max({out, std::abs(row->at(0) - x), std::abs(row->at(1) - y)});
        ++row;
    }
    return out;
}
// Two halves of a linear system: the error goes down with the step to the power degree + 1, and is bounded
// by a multiple of the tolerance where one is given.
auto halves_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Pair p = random_pair(r);
    const Links cross{{"p.m.x", "q.m.other"}, {"q.m.x", "p.m.other"}};
    CosimulationOptions o{.coupling = coupling(r), .step = 0.05, .degree = r.below(4)};
    const bool chosen = r.below(2) == 0;
    o.tolerance = chosen ? 1e-5 : 0.0;
    return verdict(units_of(p, 2.0).and_then([&](const std::vector<CosimulationUnit>& units) { return cosimulate(units, cross, Fixed{}, 2.0, o); }).transform([&](const CosimulationResult& have) {
        const double error = error_of(p, have);
        const double bound = chosen ? 2e-3 : 20.0 * std::pow(0.1, static_cast<double>(o.degree + 1));
        return holds(error <= bound && have.times.back() == 2.0, std::format("coupling {}, degree {}: error {} above {}", static_cast<int>(o.coupling), o.degree, error, bound));
    }));
}

// x' = a x + u(t) with a polynomial u: one piece, two pieces and a piece done again.
auto unit_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const double a = r.between(-3, -0.2);
    const double x0 = r.between(-2, 2);
    const double c0 = r.between(-2, 2);
    const double c1 = r.between(-2, 2);
    const double to = r.between(0.2, 2.0);
    const double middle = to * r.between(0.1, 0.9);
    // x = -(c0 + c1 t)/a - c1/a^2 + k e^(a t)
    const double k = x0 + c0 / a + c1 / (a * a);
    const double want = -(c0 + c1 * to) / a - c1 / (a * a) + k * std::exp(a * to);
    return verdict(model_unit("p", first_order(a, 1.0, 0.0, x0), Names{"m.other"}, Names{"m.x", "m.x'"}, 2.0).and_then([&](const CosimulationUnit& unit) {
        const Inputs first{{c0, c1}};
        const Inputs second{{c0 + c1 * middle, c1}};
        return unit.advance(unit.start, 0.0, middle, first).and_then([&](const UnitStep& half) {
            return zip_results(unit.advance(half.state, middle, to, second), unit.advance(unit.start, 0.0, to, first), unit.advance(unit.start, 0.0, to, first));
        });
    }).transform(unpacked([&](const UnitStep& two, const UnitStep& one, const UnitStep& again) -> Verdict {
        if (one.outputs != again.outputs) {
            return "a piece done again gives another result";
        }
        const double slope = a * want + c0 + c1 * to;
        return holds(std::abs(one.outputs.at(0) - want) <= 1e-5 * (1.0 + std::abs(want)) && std::abs(two.outputs.at(0) - want) <= 1e-5 * (1.0 + std::abs(want)) && std::abs(one.outputs.at(1) - slope) <= 1e-4 * (1.0 + std::abs(slope)),
                     std::format("x = {} and {} for {}, x' = {} for {}", one.outputs.at(0), two.outputs.at(0), want, one.outputs.at(1), slope));
    })));
}

// series gives one column, and nothing for other names.
auto series_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    CosimulationResult one;
    const std::size_t columns = 1 + r.below(4);
    const std::size_t rows = r.below(5);
    for (std::size_t j = 0; j < columns; ++j) {
        one.names.push_back(std::format("a.{}", j));
    }
    for (std::size_t i = 0; i < rows; ++i) {
        one.times.push_back(static_cast<double>(i));
        one.values.emplace_back(columns);
        std::ranges::generate(one.values.back(), [&] { return r.between(-1, 1); });
    }
    const std::size_t j = r.below(columns + 1);
    const auto have = series(one, std::format("a.{}", j));
    if (j == columns) {
        return holds(have == std::unexpected(MathError::domain_error), "a name that does not exist");
    }
    std::vector<double> want;
    std::ranges::transform(one.values, std::back_inserter(want), [j](const std::vector<double>& row) { return row.at(j); });
    return holds(have == want, "one column");
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("nimblecas.cosimulation", 40)
        .function("cosimulate", loops_law, seed)
        .law("two halves of a linear system", halves_law, seed)
        .function("model_unit", unit_law, seed)
        .function("series", series_law, seed)
        .run();
}
