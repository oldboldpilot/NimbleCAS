// Tests for nimblecas.cosimulation. Expected values are closed forms, derived at the case.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.cosimulation;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::sim;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Names = std::vector<std::string>;
using Links = std::vector<SignalLink>;
using Fixed = std::vector<std::pair<std::string, double>>;

auto s(const std::string& name) -> Expr { return Expr::symbol(name); }
auto num(double v) -> Expr { return Expr::real(v); }
auto less(const Expr& a, const Expr& b) -> Expr { return a.add(num(-1).mul(b)); }

// Two masses 1 between walls: springs of stiffness 1 to the walls and 1 between them. From x1 = 1, x2 = 0
// at rest: x1 = (cos t + cos(sqrt(3) t))/2 and x2 = (cos t - cos(sqrt(3) t))/2.
auto half(double x0) -> Model {
    Component c;
    c.name = "m";
    c.variables = {"x", "v"};
    c.parameters = {{"other", 0.0}};
    c.equations = {less(der(s("x")), s("v")), der(s("v")).add(num(2).mul(s("x"))).add(num(-1).mul(s("other")))};
    c.initial = {{"x", x0}, {"v", 0.0}};
    return {.components = {c}};
}
auto oscillator(double horizon) -> Checked<std::vector<CosimulationUnit>> {
    const auto unit = [&](const std::string& name, double x0) { return model_unit(name, half(x0), Names{"m.other"}, Names{"m.x"}, horizon); };
    return zip_results(unit("a", 1.0), unit("b", 0.0)).transform(unpacked([](const CosimulationUnit& a, const CosimulationUnit& b) { return std::vector{a, b}; }));
}
const Links kCross{{"a.m.x", "b.m.other"}, {"b.m.x", "a.m.other"}};

// The largest error of both masses over the communication points.
auto error_of(const CosimulationResult& r) -> double {
    double out = 0.0;
    auto row = r.values.begin();
    for (const double t : r.times) {
        const double slow = std::cos(t);
        const double fast = std::cos(std::sqrt(3.0) * t);
        out = std::max({out, std::abs(row->at(0) - 0.5 * (slow + fast)), std::abs(row->at(1) - 0.5 * (slow - fast))});
        ++row;
    }
    return out;
}

auto orders(TestContext& t) -> void {
    t.with(oscillator(5.0), "units", [&](const std::vector<CosimulationUnit>& units) {
        for (const Coupling how : {Coupling::jacobi, Coupling::gauss_seidel, Coupling::iterated}) {
            for (std::size_t degree = 0; degree <= 3; ++degree) {
                const auto error = [&](double h) {
                    return cosimulate(units, kCross, {}, 4.0, {.coupling = how, .step = h, .degree = degree}).transform(error_of).value_or(1e9);
                };
                const double coarse = error(0.08);
                const double fine = error(0.04);
                const double order = std::log2(coarse / fine);
                t.expect(order > static_cast<double>(degree) + 0.6 && order < static_cast<double>(degree) + 2.6 && fine < 0.1,
                         std::format("coupling {}, degree {}: errors {} and {}, order {}", static_cast<int>(how), degree, coarse, fine, order));
            }
        }
    });
}

auto chosen_steps(TestContext& t) -> void {
    t.with(oscillator(5.0), "units", [&](const std::vector<CosimulationUnit>& units) {
        double before = 1.0;
        for (const double tolerance : {1e-4, 1e-6}) {
            t.with(cosimulate(units, kCross, {}, 5.0, {.step = 1.0, .degree = 2, .tolerance = tolerance}), "a tolerance", [&](const CosimulationResult& r) {
                const double error = error_of(r);
                t.expect(error < 100.0 * tolerance && error < 0.2 * before && r.rejected > 0 && r.times.back() == 5.0, std::format("tolerance {}: error {}", tolerance, error));
                before = error;
            });
        }
    });
}

// y = gain u + offset, without delay and without a state.
auto line(std::string name, double gain, double offset) -> CosimulationUnit {
    return {.name = std::move(name), .inputs = {"u"}, .outputs = {"y"}, .start = 0,
            .advance = [=](const std::any& state, double from, double to, std::span<const std::vector<double>> u) -> Checked<UnitStep> {
                double value = 0.0;
                for (const double c : u.front() | std::views::reverse) {
                    value = value * (to - from) + c;
                }
                return UnitStep{.state = state, .outputs = {gain * value + offset}};
            }};
}

auto loops(TestContext& t) -> void {
    // y1 = g y2 + 1 and y2 = -y1 + 2: y1 = (1 + 2 g)/(1 + g). Plain repetition diverges for g > 1.
    const Links links{{"p.y", "q.u"}, {"q.y", "p.u"}};
    for (const double g : {0.5, 3.0, 50.0}) {
        const std::vector<CosimulationUnit> units{line("p", g, 1.0), line("q", -1.0, 2.0)};
        const double want = (1.0 + 2.0 * g) / (1.0 + g);
        t.expect_that(cosimulate(units, links, {}, 1.0, {.coupling = Coupling::iterated, .step = 0.25}), [&](const CosimulationResult& r) {
            return r.times.size() == 5 && std::ranges::all_of(r.values, [&](const std::vector<double>& v) { return std::abs(v.at(0) - want) < 1e-8 && std::abs(v.at(1) - (2.0 - want)) < 1e-8; });
        }, std::format("a loop without delay, gain {}", g));
    }
    // y1 = y2 + 1 and y2 = y1 + 1 have no solution.
    const std::vector<CosimulationUnit> none{line("p", 1.0, 1.0), line("q", 1.0, 1.0)};
    t.expect_that(cosimulate(none, links, {}, 1.0).transform_error([](const ModelError& e) { return e.code; }).transform([](const auto&) { return false; }).or_else([](MathError e) -> Result<bool> { return e == MathError::not_converged; }),
                  [](bool right) { return right; }, "a loop without a solution");
}

auto events(TestContext& t) -> void {
    // The first unit counts how often x = sin(t) passes 0 upwards; the second integrates that number, which
    // it learns at the communication points: 0 up to 2 pi, then 1. With h = 1/64 the integral at 8 is within h of 8 - 2 pi.
    Component c;
    c.name = "m";
    c.variables = {"x", "v"};
    c.discrete = {{"n", 0.0}};
    c.variables.emplace_back("count");
    c.equations = {less(der(s("x")), s("v")), der(s("v")).add(s("x")), less(s("count"), s("n"))};
    c.initial = {{"x", 0.0}, {"v", 1.0}};
    c.events = {{.when = s("x"), .direction = 1, .assign = {{"n", s("n").add(num(1))}}}};
    Component i;
    i.name = "i";
    i.variables = {"y"};
    i.parameters = {{"u", 0.0}, {"k", 0.0}};
    i.equations = {less(der(s("y")), s("k").mul(s("u")))};
    i.initial = {{"y", 0.0}};
    const auto units = zip_results(model_unit("p", {.components = {c}}, Names{}, Names{"m.count"}, 8.0), model_unit("q", {.components = {i}}, Names{"i.u", "i.k"}, Names{"i.y"}, 8.0))
        .transform(unpacked([](const CosimulationUnit& a, const CosimulationUnit& b) { return std::vector{a, b}; }));
    t.with(units, "units", [&](const std::vector<CosimulationUnit>& both) {
        t.with(cosimulate(both, Links{{"p.m.count", "q.i.u"}}, Fixed{{"q.i.k", 2.0}}, 8.0, {.step = 1.0 / 64.0, .degree = 0}), "run", [&](const CosimulationResult& r) {
            t.expect(r.times.size() == 513 && r.values.back().at(0) == 1.0, "one passage upwards");
            t.expect(std::abs(r.values.back().at(1) - 2.0 * (8.0 - 2.0 * std::numbers::pi)) <= 2.0 / 64.0, "the integral with a constant input");
            t.expect_that(series(r, "p.m.count"), [](const std::vector<double>& v) { return v.front() == 0.0 && v.back() == 1.0; }, "one output over time");
            t.expect_error(series(r, "p.m.x"), MathError::domain_error, "no such output");
        });
    });
}

auto refusals(TestContext& t) -> void {
    const std::vector<CosimulationUnit> units{line("p", 0.5, 1.0), line("q", -1.0, 2.0)};
    const auto message = [&](const Links& links, const Fixed& fixed, double end = 1.0, const CosimulationOptions& o = {}) {
        return cosimulate(units, links, fixed, end, o).transform([](const auto&) { return std::string("no error"); }).or_else([](const ModelError& e) -> Checked<std::string> { return e.message; }).value_or("");
    };
    t.expect(message({{"p.y", "q.u"}}, {}).contains("p.u"), "an input without a source is named");
    t.expect(message({{"p.y", "q.u"}, {"q.y", "p.u"}}, {{"p.u", 1.0}}).contains("two sources for p.u"), "two sources");
    t.expect(message({{"p.z", "q.u"}}, {{"p.u", 1.0}}).contains("p.z"), "an output that does not exist");
    t.expect(message({{"p.y", "q.u"}}, {{"p.u", std::numeric_limits<double>::infinity()}}).contains("p.u"), "an infinite constant");
    t.expect(message({{"p.y", "q.u"}}, {{"p.u", 1.0}}, -1.0) == "bad end time", "end");
    t.expect(message({{"p.y", "q.u"}}, {{"p.u", 1.0}}, 1.0, {.degree = 4}) == "bad options", "degree 4");
    t.expect(message({{"p.y", "q.u"}}, {{"p.u", 1.0}}) == "no error", "a chain");
    t.expect(!model_unit("a", half(1.0), Names{"m.other"}, Names{"m.nothing"}, 1.0) && !model_unit("a", half(1.0), Names{"m.x"}, Names{"m.x"}, 1.0), "names that the model does not have");
    const std::vector<CosimulationUnit> twins{line("p", 0.5, 1.0), line("p", -1.0, 2.0)};
    t.expect(!cosimulate(twins, Links{}, Fixed{}, 1.0), "two units of one name");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.cosimulation")
        .test("orders of the coupling", orders)
        .test("steps chosen by a tolerance", chosen_steps)
        .test("loops without delay", loops)
        .test("events and constant inputs", events)
        .test("what is refused", refusals)
        .run();
}
