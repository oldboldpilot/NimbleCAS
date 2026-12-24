// Tests for nimblecas.mixtures. Known answers were computed with mpmath (30 digits) by other ways than those of the module:
// activity and fugacity coefficients by differentiating the total excess and residual energies, the flash and the equilibria by
// Newton's method on the equations of equal potentials.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.thermodynamics;
import nimblecas.mixtures;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Values = std::vector<double>;

auto near(TestContext& t, const Values& got, const Values& want, double tolerance, std::string_view what) -> void {
    const bool good = got.size() == want.size() && std::ranges::equal(got, want, [&](double a, double b) { return std::abs(a - b) <= tolerance; });
    t.expect(good, std::format("{}: {}", what, got));
}
const Values kThird{0.2, 0.5, 0.3};
const ValueTable kTable{{1, 0.4, 1.3}, {0.7, 1, 0.5}, {0.9, 2.1, 1}};

auto activities(TestContext& t) -> void {
    const ActivityModel wilson{.form = ActivityForm::wilson, .interaction = kTable};
    const ActivityModel nrtl{.form = ActivityForm::nrtl, .interaction = {{0, 1.2, -0.3}, {0.8, 0, 0.5}, {0.4, 2.1, 0}}, .nonrandomness = 0.3};
    const ActivityModel uniquac{.form = ActivityForm::uniquac, .interaction = kTable, .volumes = {2.1, 0.92, 3.2}, .surfaces = {1.97, 1.4, 2.6}};
    t.with(log_activity_coefficients(wilson, kThird), "log_activity_coefficients gives a value", [&](const auto& value) {
        near(t, value, {0.3630492136402061, 0.08978041244884351, -0.2669157870300577}, 1e-14, "Wilson");
    });
    t.with(log_activity_coefficients(nrtl, kThird), "log_activity_coefficients gives a value", [&](const auto& value) {
        near(t, value, {0.4668071002297123, 0.3855524927708362, 0.5791559389480037}, 1e-14, "NRTL");
    });
    t.with(log_activity_coefficients(uniquac, kThird), "log_activity_coefficients gives a value", [&](const auto& value) {
        near(t, value, {0.3969728166647828, 0.3329996684752947, -0.2318656032601879}, 1e-14, "UNIQUAC");
    });
    // At infinite dilution log gamma_1 = A12.
    for (const ActivityForm form : {ActivityForm::margules, ActivityForm::van_laar}) {
        t.with(log_activity_coefficients({.form = form, .interaction = {{0, 0.7}, {1.1, 0}}}, Values{0, 1}), "log_activity_coefficients gives a value", [&](const auto& value) {
            near(t, value, {0.7, 0}, 0, "dilution");
        });
        t.with(log_activity_coefficients({.form = form, .interaction = {{0, 0.7}, {1.1, 0}}}, Values{1, 0}), "log_activity_coefficients gives a value", [&](const auto& value) {
            near(t, value, {0, 1.1}, 1e-15, "dilution");
        });
    }
    t.with(mixing_gibbs({}, Values{0.5, 0.5, 0}), "mixing_gibbs gives a value", [&](const auto& value) {
        near(t, {value}, {-std::numbers::ln2}, 1e-15, "ideal");
    });
    // Coefficients that are not derivatives of one energy are found out.
    const ActivityFunction wrong = [](std::span<const double> x) -> Result<Values> { return Values{x.back(), x.back()}; };
    t.expect_that(gibbs_duhem_defect(wrong, Values{0.4, 0.6}, 0, 1), [&](const auto& value) { return std::abs(value - 1) < 1e-9; }, "inconsistent");
    t.expect(log_activity_coefficients(wilson, Values{0.5, 0.5}) == std::unexpected(MathError::domain_error), "the size");
}

auto low_pressure(TestContext& t) -> void {
    // Smith, Van Ness and Abbott, example 10.1: acetonitrile and nitromethane at 75 C, 83.21 and 41.98 kPa.
    const Values saturation{83.21, 41.98};
    t.with(bubble_pressure({}, Values{0.6, 0.4}, saturation), "bubble_pressure gives a value", [&](const auto& bubble) {
        near(t, {bubble.pressure, bubble.vapour.front()}, {66.72, 0.7483}, 5e-3, "bubble");
    });
    t.with(dew_pressure({}, Values{0.6, 0.4}, saturation), "dew_pressure gives a value", [&](const auto& dew) {
        near(t, {dew.pressure, dew.liquid.front()}, {59.74, 0.4308}, 5e-3, "dew");
    });
    // Example 10.5: a flash at 80 C, with nitroethane in place: z = 0.45, 0.35, 0.2; P = 110 kPa. The book rounds K to four digits.
    t.with(flash(ActivityModel{}, Values{0.45, 0.35, 0.20}, Values{195.75, 97.84, 50.32}, 110), "flash gives a value", [&](const auto& three) {
        near(t, {three.vapour_fraction}, {0.7364}, 2e-4, "vapour");
        near(t, three.liquid, {0.2859, 0.3810, 0.3331}, 1e-4, "liquid");
        near(t, three.vapour, {0.5087, 0.3389, 0.1524}, 1e-4, "vapour");
    });
    // Example 10.3: methanol and methyl acetate, log gamma_1 = A x2^2 with A = 1.107 at 318.15 K: an azeotrope at 0.325 and 73.76.
    const ActivityModel methanol{.form = ActivityForm::margules, .interaction = {{0, 1.107}, {1.107, 0}}};
    t.with(azeotropes(methanol, Values{44.51, 65.64}), "azeotropes gives a value", [&](const auto& places) {
        t.expect(places.size() == 1 && std::abs(places.front() - 0.325) < 1e-3, "azeotrope");
        t.with(bubble_pressure(methanol, Values{places.front(), 1 - places.front()}, Values{44.51, 65.64}), "bubble_pressure gives a value", [&](const auto& value) {
            near(t, {value.pressure}, {73.76}, 0.02, "its pressure");
        });
    });
    t.expect_that(azeotropes({}, Values{1, 2}), [&](const auto& value) { return value.empty() && !azeotropes({}, Values{1, 1}); }, "ideal");
    t.expect(vapour_fraction(Values{0.5, 0.5}, Values{2, 3}) == 1 && vapour_fraction(Values{0.5, 0.5}, Values{0.2, 0.3}) == 0, "one phase");
}

const CubicMixture kGas{.components = {{CubicModel::peng_robinson, 190.56, 4.599e6, 0.012}, {CubicModel::peng_robinson, 369.83, 4.248e6, 0.152}}, .interaction = {{0, 0.014}, {0.014, 0}}};

auto cubic(TestContext& t) -> void {
    const Values z{0.4, 0.6};
    t.with(mixture_properties(kGas, z, 280, 1938426.837369342, FluidPhase::vapour), "mixture_properties gives a value", [&](const auto& p) {
        near(t, {p.volume * 1e4}, {9}, 1e-10, "volume");
        near(t, p.log_fugacity, {0.03417267761666378, -0.4028949353313788}, 1e-12, "fugacity");
    });
    t.with(flash(kGas, z, 280, 3e6), "flash gives a value", [&](const auto& two) {
        t.expect(two.two_phases, "two phases");
        near(t, {two.vapour_fraction, two.liquid.front(), two.vapour.front()}, {0.40989349122481, 0.16351425168627, 0.74045863693885}, 1e-9, "flash");
        // The vapour of that flash is on its dew curve. A little above that pressure the first drops appear.
        t.with(flash(kGas, two.vapour, 280, 3.03e6), "flash gives a value", [&](const auto& drops) {
            t.expect(drops.two_phases && drops.vapour_fraction > 0.9, "the first drops");
        });
        t.expect_that(flash(kGas, two.vapour, 280, 2.999e6), [](const PhaseSplit& s) { return !s.two_phases && s.vapour_fraction == 1; }, "below the dew pressure");
        // On the dew curve the drop is as stable as the vapour, and the margin says so.
        t.expect_that(flash(kGas, z, 280, 3e6), [](const PhaseSplit& s) { return s.margin > 1e-3; }, "a clear split");
        t.expect_that(flash(kGas, two.vapour, 280, 3e6), [](const PhaseSplit& s) { return std::abs(s.margin) < 1e-6; }, "on the dew curve");
    });
    // Benzene, nitrogen and water, nearly: water, an oil and a gas. No two of the three phases are the state of least energy.
    const CubicMixture three{.components = {{CubicModel::soave, 562, 4.9e6, 0.21}, {CubicModel::soave, 126.2, 3.4e6, 0.038}, {CubicModel::soave, 647.1, 22.06e6, 0.345}},
                             .interaction = {{0, 0.107, 0.063}, {0.107, 0, 0.209}, {0.063, 0.209, 0}}};
    t.expect_error(flash(three, Values{0.08, 0.035, 0.885}, 460.7, 2.92e6), MathError::inexact, "three phases");
    // Two liquids: the denser one is the one that is called liquid.
    const CubicMixture apart{.components = {{CubicModel::redlich_kwong, 190.6, 4.6e6, 0.012}, {CubicModel::redlich_kwong, 562, 4.9e6, 0.21}}, .interaction = {{0, 0.12}, {0.12, 0}}};
    const auto volume = [&](const Values& x) { return mixture_properties(apart, x, 192, 6.7e6).transform([](const MixtureProperties& m) { return m.volume; }); };
    const auto denser = flash(apart, Values{0.85, 0.15}, 192, 6.7e6).and_then([&](const PhaseSplit& s) {
        return zip_results(volume(s.liquid), volume(s.vapour)).transform([&](const auto& v) { return s.two_phases && s.liquid.front() > 0.99 && std::get<0>(v) < std::get<1>(v); });
    });
    t.expect(denser == true, "two liquids");
    // Here one of the two trials hardly moves; the other one finds the second phase.
    t.expect_that(flash(apart, Values{0.345, 0.655}, 143, 5e6), [](const PhaseSplit& s) { return s.two_phases && std::abs(s.liquid.front() - 0.999524398072) < 1e-9 && std::abs(s.vapour.front() - 0.065968595107) < 1e-9; }, "a feed at the limit of stability");
    // Both trials end in the vapour, which is nearly pure carbon dioxide. The answer is checked by the equal fugacities.
    const CubicMixture heavy{.components = {{CubicModel::soave, 304.2, 7.38e6, 0.224}, {CubicModel::soave, 658, 1.8e6, 0.57}}, .interaction = {{0, -0.046}, {-0.046, 0}}};
    const auto level = flash(heavy, Values{0.7447, 0.2553}, 297.154, 1.8e5).and_then([&](const PhaseSplit& s) {
        return zip_results(mixture_properties(heavy, s.liquid, 297.154, 1.8e5), mixture_properties(heavy, s.vapour, 297.154, 1.8e5)).transform([&](const auto& phases) {
            const auto& [l, v] = phases;
            return s.two_phases && v.volume > 10 * l.volume && std::abs(std::log(s.liquid.front() / s.vapour.front()) + l.log_fugacity.front() - v.log_fugacity.front()) < 1e-8;
        });
    });
    t.expect(level == true, "both trials in one phase");
    // Benzene and water, nearly, as two liquids, the denser one nearly pure water. Light and heavy trials alone do not find it. The
    // values are from the equations of equilibrium with 30 digits.
    const CubicMixture wet{.components = {{CubicModel::soave, 562, 4.9e6, 0.21}, {CubicModel::soave, 647.1, 22.06e6, 0.345}}, .interaction = {{0, 0.17}, {0.17, 0}}};
    t.with(flash(wet, Values{0.4, 0.6}, 430, 1.4e6), "benzene on water", [&](const PhaseSplit& s) {
        near(t, {s.vapour_fraction, s.liquid.front() * 1e4, s.vapour.front()}, {0.47462176161544, 0.66376672270386, 0.8427028836173}, 1e-9, "benzene on water");
    });
    t.expect_that(flash(kGas, z, 400, 3e6), [&](const auto& value) { return !value.two_phases && value.vapour_fraction == 1; }, "gas");
    t.expect_that(flash(kGas, z, 200, 2e7), [&](const auto& value) { return !value.two_phases && value.vapour_fraction == 0; }, "liquid");
}

auto reactions(TestContext& t) -> void {
    // N2 + 3 H2 = 2 NH3 with log K = -5 at 50 times the standard pressure.
    t.with(reaction_equilibrium(Values{-1, -3, 2, 0}, Values{1, 3, 0, 0}, -5, 50), "reaction_equilibrium gives a value", [&](const auto& ammonia) {
        near(t, {ammonia.extent}, {0.6025851861104848}, 1e-14, "ammonia");
    });
    // Steam reforming, with CH4, H2O, CO, H2, CO2.
    const ValueTable elements{{1, 0, 1, 0, 1}, {4, 2, 0, 2, 0}, {0, 1, 1, 0, 2}};
    t.with(gibbs_equilibrium(elements, Values{2.3, -23.0, -24.1, 0, -47.6}, Values{1, 2, 0, 0, 0}, 5), "gibbs_equilibrium gives a value", [&](const auto& gas) {
        near(t, gas, {0.276386378347314, 0.98804908484113, 0.435276328146503, 2.45917815846424, 0.288337293506184}, 1e-11, "reforming");
    });
    // Without carbon only water and hydrogen can be there.
    t.with(gibbs_equilibrium(elements, Values{2.3, -23.0, -24.1, 0, -47.6}, Values{0, 2, 0, 1, 0}), "gibbs_equilibrium gives a value", [&](const auto& value) {
        near(t, value, {0, 2, 0, 1, 0}, 1e-12, "no carbon");
    });
    t.expect_that(log_equilibrium_constant(-16450, 298.15).and_then([&](const auto& value) { return van_t_hoff(value, 298.15, -46110, 500); }), [&](const auto& got) {
        return std::abs(got - (16450 / kGasConstant / 298.15 + 46110 / kGasConstant * (1 / 500.0 - 1 / 298.15))) < 1e-13;
    }, "van 't Hoff");
    t.expect(reaction_equilibrium(Values{-1, 1}, Values{0, 0}, 0) == std::unexpected(MathError::domain_error) && !reaction_equilibrium(Values{1, 1}, Values{1, 1}, 0), "nothing to react");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.mixtures")
        .test("activity coefficients", activities)
        .test("low pressure", low_pressure)
        .test("cubic equation", cubic)
        .test("reactions", reactions)
        .run();
}
