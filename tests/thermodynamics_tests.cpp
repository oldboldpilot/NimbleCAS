// Tests for nimblecas.thermodynamics. Known answers: the relations are those of Callen's chapter 7; the saturation states were
// computed with mpmath (30 digits) from the rule of equal areas by quadrature, and the residual properties from the integral of
// P - R T / v, which are other ways than those of the module.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.tensor_algebra;
import nimblecas.thermodynamics;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto e(std::string_view s) -> Expr { return parse(s).value(); }
auto same(const Expr& a, std::string_view b) -> bool {
    return prove_zero(Expr::sum({a, Expr::product({Expr::integer(-1), e(b)})})).value_or(Proof::undecided) == Proof::yes;
}
auto near(TestContext& t, double got, double want, double relative, std::string_view what) -> void {
    t.expect(std::abs(got - want) <= relative * std::abs(want), std::format("{}: {}, not {}", what, got, want));
}
const std::vector<ConjugatePair> kSimple{{"S", "T"}, {"V", "P", true}};

auto relations(TestContext& t) -> void {
    using enum StateVariable;
    const auto check = [&](StateVariable a, StateVariable b, StateVariable c, std::string_view want) {
        const auto got = thermodynamic_derivative(a, b, c);
        t.expect(got && same(*got, want), want);
    };
    check(enthalpy, temperature, pressure, "C_P");
    check(internal_energy, temperature, volume, "C_P - T*V*alpha^2/kappa");
    check(temperature, pressure, enthalpy, "V*(T*alpha - 1)/C_P");  // Joule and Thomson
    check(internal_energy, volume, temperature, "T*alpha/kappa - P");
    check(temperature, volume, internal_energy, "(P - T*alpha/kappa)/(C_P - T*V*alpha^2/kappa)");  // free expansion
    check(gibbs, pressure, temperature, "V");
    check(helmholtz, temperature, volume, "-S");
    check(enthalpy, entropy, pressure, "T");
    check(entropy, pressure, entropy, "0");
    t.expect(thermodynamic_derivative(volume, pressure, pressure) == std::unexpected(MathError::domain_error), "the same variable");
}
auto potentials(TestContext& t) -> void {
    const auto gibbs = legendre_potential(kSimple, std::array{0UZ, 1UZ}).value();
    t.expect(same(gibbs.definition, "U - T*S + P*V") && gibbs.natural == std::vector<std::string>{"T", "P"} && same(gibbs.slopes.front(), "-S") && same(gibbs.slopes.back(), "V"), "G");
    // (dS/dV)_T = (dP/dT)_V from F, and (dS/dP)_T = -(dV/dT)_P from G.
    const auto f = maxwell_relations(kSimple, std::array{0UZ}).value().front();
    t.expect(f.first == "S" && f.second == "V" && f.sign == 1 && f.third == "P" && f.fourth == "T", "from F");
    const auto g = maxwell_relations(kSimple, std::array{0UZ, 1UZ}).value().front();
    t.expect(g.first == "S" && g.second == "P" && g.sign == -1 && g.third == "V" && g.fourth == "T", "from G");
    const auto u = maxwell_relations(kSimple, {}).value().front();
    t.expect(u.first == "T" && u.second == "V" && u.sign == -1 && u.third == "P" && u.fourth == "S", "from U");
    const std::vector<ConjugatePair> open{{"S", "T"}, {"V", "P", true}, {"N", "mu"}};
    t.expect(maxwell_relations(open, std::array{0UZ}).value().size() == 3, "three pairs");
    t.expect(!legendre_potential(kSimple, std::array{2UZ}) && !legendre_potential(std::array{ConjugatePair{"S", "S"}}, {}), "malformed");
    // Van der Waals with C_V = 3 R / 2.
    const auto w = helmholtz_properties(e("-R*T*log(V - b) - a/V - 3*R*T*log(T)/2")).value();
    t.expect(same(w.pressure, "R*T/(V - b) - a/V^2"), "P");
    t.expect(same(w.internal_energy, "3*R*T/2 - a/V"), "U");
    t.expect(same(w.heat_capacity_volume, "3*R/2"), "C_V");
    t.expect(same(w.heat_capacity_pressure, "3*R/2 + R/(1 - 2*a*(V - b)^2/(R*T*V^3))"), "C_P");
    const auto ideal = helmholtz_properties(e("-R*T*log(V) - 3*R*T*log(T)/2")).value();
    t.expect(same(ideal.joule_thomson, "0") && same(ideal.expansion, "1/T") && same(ideal.compressibility, "V/(R*T)"), "the ideal gas");
    t.expect(helmholtz_properties(e("T^2")) == std::unexpected(MathError::domain_error), "no volume");
}

const CubicFluid kPropane{CubicModel::peng_robinson, 369.83, 4.248e6, 0.152};

auto equations(TestContext& t) -> void {
    using enum CubicModel;
    // At the critical point the isotherm is level, with Z_c = 3/8, 1/3, 1/3 and 0.307401.
    for (const auto& [model, z] : {std::pair{van_der_waals, 0.375}, std::pair{redlich_kwong, 1.0 / 3}, std::pair{soave, 1.0 / 3}, std::pair{peng_robinson, 0.3074013086987}}) {
        const CubicFluid fluid{model, 300, 5e6, 0.1};
        const double v = z * kGasConstant * 300 / 5e6;
        near(t, cubic_pressure(fluid, 300, v).value(), 5e6, 1e-11, "the critical pressure");
        for (const double h : {1e-3, -1e-3}) {
            near(t, cubic_pressure(fluid, 300, v * (1 + h)).value(), 5e6, 2e-8, "a level isotherm");
        }
    }
    const double p = cubic_pressure(kPropane, 350, 0.0012).value();
    near(t, p, 1875655.940356397, 1e-13, "pressure");
    const auto r = residual_properties(kPropane, 350, p).value();
    near(t, r.volume, 0.0012, 1e-12, "volume");
    near(t, r.log_fugacity, -0.2095476034267211, 1e-12, "fugacity");
    near(t, r.enthalpy, -1980.745662659, 1e-10, "enthalpy");
    near(t, r.entropy, -3.916997606467, 1e-10, "entropy");
    t.expect(cubic_volumes(kPropane, 300, 9e5).value().size() == 3 && cubic_volumes(kPropane, 380, 9e5).value().size() == 1, "roots");
    t.expect(residual_properties(kPropane, 300, 1e8, FluidPhase::vapour) == std::unexpected(MathError::domain_error), "no vapour");
    // B / v and C / v^2 describe the gas up to v^-3.
    const auto virial = cubic_virial(kPropane, 400).value();
    const double v = 0.1;
    near(t, virial_factor(virial, v).value(), cubic_pressure(kPropane, 400, v).value() * v / kGasConstant / 400, 1e-8, "the virial series");
    const auto series = virial_pressure_series({2e-4, 3e-8, 5e-12}, 400).value();
    near(t, series.at(2) * std::pow(kGasConstant * 400, 3), 5e-12 - 18e-12 + 16e-12, 1e-12, "D'");
    near(t, series.at(1) * std::pow(kGasConstant * 400, 2), 3e-8 - 4e-8, 1e-12, "C'");
}
auto saturations(TestContext& t) -> void {
    struct Case {
        CubicFluid fluid;
        double temperature;
        double pressure;
        double liquid;
        double vapour;
    };
    for (const auto& [fluid, temperature, pressure, liquid, vapour] :
         {Case{{CubicModel::van_der_waals, 100, 1e6}, 90, 646998.3518722512, 0.000188136096288601, 0.0007323510799825369},
          Case{{CubicModel::redlich_kwong, 126.2, 3.4e6}, 101, 838547.884642486, 4.239695800612384e-5, 0.0008165223194476012},
          Case{{CubicModel::soave, 190.56, 4.599e6, 0.012}, 150, 1050408.734617292, 4.677226743468217e-5, 0.0009789883377960683},
          Case{kPropane, 300, 998024.2112052771, 8.67618217855269e-5, 0.002037065254349084}}) {
        const auto s = saturation_at(fluid, temperature).value();
        near(t, s.pressure, pressure, 1e-12, "pressure");
        near(t, s.liquid_volume, liquid, 1e-12, "liquid");
        near(t, s.vapour_volume, vapour, 1e-12, "vapour");
        near(t, saturation_at_pressure(fluid, pressure).value().temperature, temperature, 1e-12, "temperature");
    }
    near(t, saturation_at(kPropane, 300).value().latent_heat, 14752.118371, 1e-9, "latent heat, from Clapeyron's slope");
    t.expect(saturation_at(kPropane, 0.2 * 369.83).has_value() && !saturation_at(kPropane, 369.83), "the range");
    near(t, clausius_clapeyron(101325, 373.15, 40660, 363.15).value(), 101325 * std::exp(-40660 / kGasConstant * (1 / 363.15 - 1 / 373.15)), 1e-14, "steam");
    near(t, latent_heat_between(101325, 373.15, clausius_clapeyron(101325, 373.15, 40660, 363.15).value(), 363.15).value(), 40660, 1e-12, "back");
    // A nearly ideal gas: h = c (T - T0), s = c log(T / T0) - R log(P / P0).
    const RealFluid gas{.equation = kPropane, .heat_capacity = {30, 0.1}};
    const auto thin = fluid_state(gas, 400, 1).value();
    near(t, thin.enthalpy, 30 * 101.85 + 0.05 * (400.0 * 400 - 298.15 * 298.15), 1e-6, "enthalpy");
    near(t, thin.entropy, 30 * std::log(400 / 298.15) + 0.1 * 101.85 + kGasConstant * std::log(101325.0), 1e-7, "entropy");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.thermodynamics")
        .test("relations", relations)
        .test("potentials", potentials)
        .test("equations of state", equations)
        .test("saturation", saturations)
        .run();
}
