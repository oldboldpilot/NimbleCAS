// Tests for nimblecas.phase_diagrams.
// @author Olumuyiwa Oluwasanmi
//
// Pure substances: the constants of water and carbon dioxide are those of the IAPWS and of Span and Wagner as the NIST Chemistry WebBook gives
// them; water boils at 373.1 K at one atmosphere and dry ice sublimes at 194.7 K. Mixtures: the ideal melting lens and the eutectic of
// solids that do not mix have closed formulas, the top of a gap of miscibility is w / (2 R).

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.plot;
import nimblecas.phase_diagrams;
import nimblecas.render_checks;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::phase_diagrams;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

const std::filesystem::path g_golden = std::filesystem::path{std::source_location::current().file_name()}.parent_path() / "golden";

const Substance kWater{.name = "water", .triple_temperature = 273.16, .triple_pressure = 611.657, .critical_temperature = 647.096, .critical_pressure = 22.064e6,
                       .sublimation_heat = 51059.0, .melting_slope = -13.5e6, .boiling_temperature = 373.124};
const Substance kDryIce{.name = "carbon dioxide", .triple_temperature = 216.592, .triple_pressure = 517950.0, .critical_temperature = 304.1282, .critical_pressure = 7.3773e6,
                        .sublimation_heat = 26100.0, .melting_slope = 4.9e6};

auto substances(TestContext& t) -> void {
    const auto near = [&](const Result<double>& p, double expected, double tolerance, std::string_view what) {
        t.expect_that(p, [&](double v) { return std::abs(v / expected - 1.0) < tolerance; }, what);
    };
    near(boundary_pressure(kWater, Boundary::boiling, 373.124), 101325.0, 1e-9, "water boils");
    near(boundary_pressure(kWater, Boundary::boiling, 300.0), 3536.7, 0.02, "the vapour of water at 300 K, IAPWS: 3536.7 Pa");
    near(boundary_pressure(kWater, Boundary::sublimation, 260.0), 195.8, 0.01, "over ice at 260 K, IAPWS: 195.8 Pa");
    near(boundary_pressure(kDryIce, Boundary::sublimation, 194.686), 101325.0, 0.01, "dry ice at one atmosphere");
    near(boundary_pressure(kDryIce, Boundary::boiling, 304.1282), 7.3773e6, 1e-9, "the critical point");
    const auto is = [&](const Substance& s, double temperature, double pressure, Phase phase, std::string_view what) { t.expect(phase_at(s, temperature, pressure) == phase, what); };
    is(kWater, 293.0, 101325.0, Phase::liquid, "water");
    is(kWater, 263.0, 101325.0, Phase::solid, "ice");
    is(kWater, 400.0, 101325.0, Phase::gas, "steam");
    is(kWater, 270.0, 100e6, Phase::liquid, "ice melts under pressure");
    is(kWater, 700.0, 30e6, Phase::supercritical, "supercritical water");
    is(kDryIce, 293.0, 101325.0, Phase::gas, "carbon dioxide has no liquid at one atmosphere");
    is(kDryIce, 180.0, 101325.0, Phase::solid, "dry ice");
    t.expect_error(boundary_pressure(kWater, Boundary::sublimation, 280.0), MathError::domain_error, "no ice above the triple point");
    t.expect_error(boundary_pressure(kWater, Boundary::melting, 280.0), MathError::domain_error, "the melting curve of water goes the other way");
    Substance wrong = kWater;
    wrong.critical_temperature = 200.0;
    t.expect_error(phase_at(wrong, 300.0, 1e5), MathError::domain_error, "a critical point below the triple point");
}

// Ideal solutions of both a solid and a liquid: at T the compositions are x = (1 - a) / (b - a) in the solid and b x in the liquid, with
// a = exp(h_A / R (1 / T - 1 / T_A)) ... as the ratios of the mole fractions of A and B.
auto lens(TestContext& t) -> void {
    const std::vector<SolutionPhase> phases{{.name = "solid"}, {.name = "liquid", .temperature = {1211.4, 1687.0}, .heat = {36940.0, 50210.0}}};
    const double temperature = 1450.0;
    const double a = std::exp(-36940.0 / kGasConstant * (1.0 / temperature - 1.0 / 1211.4));  // x_A(liquid) / x_A(solid)
    const double b = std::exp(-50210.0 / kGasConstant * (1.0 / temperature - 1.0 / 1687.0));
    const double solid = (1.0 - a) / (b - a);
    t.with(equilibria(phases, temperature), "germanium and silicon", [&](const std::vector<TwoPhase>& fields) {
        t.expect(fields.size() == 1 && fields.front().first == 1 && fields.front().second == 0, "liquid on the side of germanium, solid on that of silicon");
        t.expect(!fields.empty() && std::abs(fields.front().to - solid) < 1e-9 && std::abs(fields.front().from - b * solid) < 1e-9, "both compositions");
    });
    t.expect_that(stable_phase(phases, 0.5, 1800.0), [](const auto& k) { return k == 1; }, "liquid above");
    t.expect_that(stable_phase(phases, 0.5, 1000.0), [](const auto& k) { return k == 0; }, "solid below");
    t.expect_that(stable_phase(phases, solid - 1e-6, temperature), [](const auto& k) { return !k; }, "both between");
    t.expect_that(invariants(phases, 1000.0, 1800.0), [](const auto& found) { return found.empty(); }, "no three phases");
}

// Solids that hardly mix, w = 60 kJ/mol: the liquid is ideal, so x_i = exp(-h_i / R (1 / T - 1 / T_i)) on each side, and at the eutectic
// temperature both add to 1.
auto eutectic(TestContext& t) -> void {
    const std::vector<SolutionPhase> phases{{.name = "solid", .interaction = 60000.0}, {.name = "liquid", .temperature = {544.55, 594.22}, .heat = {11300.0, 6190.0}}};
    const auto part = [](double heat, double melting, double temperature) { return std::exp(-heat / kGasConstant * (1.0 / temperature - 1.0 / melting)); };
    double low = 300.0;
    double high = 540.0;
    for (int i = 0; i < 60; ++i) {
        const double middle = 0.5 * (low + high);
        (part(11300.0, 544.55, middle) + part(6190.0, 594.22, middle) < 1.0 ? low : high) = middle;
    }
    t.with(invariants(phases, 300.0, 620.0), "bismuth and cadmium", [&](const std::vector<Invariant>& found) {
        t.expect(found.size() == 1, std::format("{} eutectic temperatures", found.size()));
        t.expect(!found.empty() && std::abs(found.front().temperature - low) < 0.01 && std::abs(found.front().composition.at(1) - part(6190.0, 594.22, low)) < 1e-4, "the temperature and the composition");
        t.expect(!found.empty() && found.front().phases == std::array<std::size_t, 3>{0, 1, 0}, "solid, liquid, solid");
    });
}

// One phase with w = 20 kJ/mol separates below w / (2 R); the two compositions x and 1 - x satisfy ln(x / (1 - x)) = w (2 x - 1) / (R T).
auto gap(TestContext& t) -> void {
    const std::vector<SolutionPhase> phases{{.name = "a", .interaction = 20000.0}};
    const double top = 20000.0 / (2.0 * kGasConstant);
    t.expect_that(equilibria(phases, top * 1.001), [](const auto& f) { return f.empty(); }, "mixed above");
    t.with(equilibria(phases, 900.0), "separated below", [&](const std::vector<TwoPhase>& f) {
        t.expect(f.size() == 1 && std::abs(f.front().from + f.front().to - 1.0) < 1e-10, "symmetric");
        const double x = f.empty() ? 0.5 : f.front().from;
        t.expect(std::abs(std::log(x / (1.0 - x)) - 20000.0 / (kGasConstant * 900.0) * (2.0 * x - 1.0)) < 1e-9, "the condition of balance");
    });
}

auto golden(TestContext& t) -> void {
    const auto page = [](std::string title, bool dark) {
        plot::Options o;
        o.width = 460;
        o.height = 340;
        o.title = std::move(title);
        o.dark = dark;
        return o;
    };
    const std::vector<SolutionPhase> lens{{.name = "solid"}, {.name = "liquid", .temperature = {1211.4, 1687.0}, .heat = {36940.0, 50210.0}}};
    const std::vector<SolutionPhase> simple{{.name = "solid", .interaction = 15000.0}, {.name = "liquid", .temperature = {600.6, 505.1}, .heat = {4770.0, 7030.0}}};
    // The gap of the solid reaches the melting curves on the side of B.
    const std::vector<SolutionPhase> peritectic{{.name = "solid", .interaction = 18500.0}, {.name = "liquid", .temperature = {900.0, 2000.0}, .heat = {9000.0, 36000.0}}};
    const std::vector<SolutionPhase> azeotrope{{.name = "liquid", .interaction = 4000.0}, {.name = "vapour", .temperature = {351.4, 373.1}, .heat = {38600.0, 40660.0}}};
    const std::vector<std::pair<std::string, Result<graphics::Scene>>> all{
        {"water", substance_diagram(kWater, page("", false))},
        {"carbon dioxide", substance_diagram(kDryIce, page("", true))},
        {"lens", mixture_diagram(lens, {"Ge", "Si"}, page("a melting lens", false))},
        {"eutectic", mixture_diagram(simple, {"Pb", "Sn"}, page("a eutectic system", false))},
        {"peritectic", mixture_diagram(peritectic, {"A", "B"}, page("a peritectic system", false))},
        {"azeotrope", mixture_diagram(azeotrope, {"A", "B"}, page("an azeotrope", true))}};
    std::vector<graphics::Scene> scenes;
    for (const auto& [name, scene] : all) {
        t.with(scene, name, [&](const graphics::Scene& s) {
            t.expect_that(graphics::to_svg(s), [](const std::string& svg) { return !checks::xml_problem(svg); }, name + " as SVG");
            scenes.push_back(s);
        });
    }
    t.with(plot::plot_grid(scenes, 2).and_then([](const graphics::Scene& s) { return graphics::to_png(s); }), "a sheet", [&](const std::string& png) {
        const auto problem = checks::golden_problem(g_golden.string(), "phase_diagrams.png", png);
        t.expect(!problem, problem.value_or(""));
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.phase_diagrams").test("substances", substances).test("lens", lens).test("eutectic", eutectic).test("gap", gap).test("golden", golden).run();
}
