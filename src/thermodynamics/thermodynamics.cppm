// Thermodynamics of a pure substance: relations between the state variables, equations of state, phase equilibrium.
// @author Olumuyiwa Oluwasanmi
//
// References: Callen, Thermodynamics (2nd edition); Smith, Van Ness and Abbott, Introduction to Chemical Engineering
// Thermodynamics (7th edition), whose generic cubic equation is used; Poling, Prausnitz and O'Connell, The Properties of Gases
// and Liquids (5th edition).
//
// The relations are exact and symbolic. The equations of state are numerical, in double precision and per mole, in SI units:
// kelvin, pascal, m^3/mol, J/mol. They are models: how well one describes a real fluid is not checked.
//
// Errors:
//   domain_error     an argument outside the range that is stated, or a phase that does not exist there
//   not_implemented  helmholtz_properties: an expression that the symbolic modules cannot differentiate
//   not_converged    an iteration for a volume or a pressure that failed

export module nimblecas.thermodynamics;

import std;
import nimblecas.core;
import nimblecas.symbolic;

export namespace nimblecas {

// --- Relations ------------------------------------------------------------------------------

enum class StateVariable : std::uint8_t { pressure, volume, temperature, entropy, internal_energy, enthalpy, helmholtz, gibbs };
// (d of / d by) at constant `fixed` for a closed simple system, in the symbols P, V, T, S and the measurable C_P,
// alpha = (dV/dT)_P / V and kappa = -(dV/dP)_T / V, by Jacobians with respect to T and P (Bridgman's table).
// domain_error when `by` and `fixed` are the same.
[[nodiscard]] auto thermodynamic_derivative(StateVariable of, StateVariable by, StateVariable fixed) -> Result<Expr>;

// A term of dU: +force d(displacement), or - for `negative`, such as {S, T} and {V, P, true} and {N, mu}.
struct ConjugatePair {
    std::string displacement;
    std::string force;
    bool negative = false;
};
struct ThermodynamicPotential {
    Expr definition = Expr::integer(0);  // in U, displacements and forces: U - T S for F
    std::vector<std::string> natural;    // the natural variables, one for each pair
    std::vector<Expr> slopes;            // d(potential) = sum slopes_i d(natural_i)
};
// The Legendre transform of U in the pairs with the indices `exchanged`. domain_error
// when the names are not distinct or one is U, and for an index that is not there or comes twice. maxwell_relations has the same domain_error conditions.
[[nodiscard]] auto legendre_potential(std::span<const ConjugatePair> pairs, std::span<const std::size_t> exchanged) -> Result<ThermodynamicPotential>;
// (d first / d second) = sign (d third / d fourth), where the derivatives keep the other natural variables constant.
struct MaxwellRelation {
    std::string first;
    std::string second;
    int sign = 1;
    std::string third;
    std::string fourth;
};
// From the equality of the mixed derivatives of the potential: one for each two pairs. domain_error under the same
// conditions as legendre_potential: no pairs, a name that is empty, repeated or U, or an index that is not there or comes twice.
[[nodiscard]] auto maxwell_relations(std::span<const ConjugatePair> pairs, std::span<const std::size_t> exchanged) -> Result<std::vector<MaxwellRelation>>;

// Everything that follows from F(T, V).
struct HelmholtzProperties {
    Expr pressure = Expr::integer(0);
    Expr entropy = Expr::integer(0);
    Expr internal_energy = Expr::integer(0);
    Expr enthalpy = Expr::integer(0);
    Expr gibbs = Expr::integer(0);
    Expr heat_capacity_volume = Expr::integer(0);    // T (dS/dT)_V
    Expr heat_capacity_pressure = Expr::integer(0);  // T (dS/dT)_P
    Expr expansion = Expr::integer(0);               // alpha
    Expr compressibility = Expr::integer(0);         // kappa
    Expr joule_thomson = Expr::integer(0);           // (dT/dP)_H
};
// domain_error when the pressure -dF/dV does not depend on V, or C_P is 0.
[[nodiscard]] auto helmholtz_properties(const Expr& free_energy) -> Result<HelmholtzProperties>;

// --- Equations of state ------------------------------------------------------------------------

inline constexpr double kGasConstant = 8.31446261815324;  // J/(mol K), exact in the SI

// P = R T / (v - b) - a(T) / ((v + epsilon b) (v + sigma b)).
enum class CubicModel : std::uint8_t { van_der_waals, redlich_kwong, soave, peng_robinson };
struct CubicFluid {
    CubicModel model = CubicModel::peng_robinson;
    double critical_temperature = 0.0;  // 1e-3 to 1e6
    double critical_pressure = 0.0;     // 1 to 1e12
    double acentric = 0.0;              // -0.2 to 2; used by Soave and by Peng and Robinson
};
struct CubicParameters {
    double a = 0.0;
    double a_slope = 0.0;  // da/dT
    double b = 0.0;
    double epsilon = 0.0;
    double sigma = 0.0;
};
// Temperatures are between 0.2 and 100 times the critical one, here and in every function of a CubicFluid that states no
// other range.
[[nodiscard]] auto cubic_parameters(const CubicFluid& fluid, double temperature) -> Result<CubicParameters>;
// v > b.
[[nodiscard]] auto cubic_pressure(const CubicFluid& fluid, double temperature, double volume) -> Result<double>;
// B and C in P v / (R T) = 1 + B / v + C / v^2 + ..
[[nodiscard]] auto cubic_virial(const CubicFluid& fluid, double temperature) -> Result<std::array<double, 2>>;
// The volumes > b with this pressure > 0, increasing: one, or three below the critical temperature, where the middle one is
// not stable. Pressures up to 1e4 times the critical one.
[[nodiscard]] auto cubic_volumes(const CubicFluid& fluid, double temperature, double pressure) -> Result<std::vector<double>>;

enum class FluidPhase : std::uint8_t {
    liquid,  // the smallest volume
    vapour,  // the largest volume
    stable,  // that with the smaller Gibbs energy
};
// Residual properties at the same temperature and pressure. Enthalpy, entropy and log_fugacity are differences from the
// ideal gas; volume is v itself and compressibility is Z = P v / (R T), not a difference.
struct ResidualProperties {
    double volume = 0.0;           // v itself
    double compressibility = 1.0;  // Z = P v / (R T)
    double log_fugacity = 0.0;     // of the fugacity coefficient
    double enthalpy = 0.0;
    double entropy = 0.0;
};
// For the pressures of cubic_volumes. domain_error for a phase that does not exist there.
[[nodiscard]] auto residual_properties(const CubicFluid& fluid, double temperature, double pressure, FluidPhase phase = FluidPhase::stable) -> Result<ResidualProperties>;

// For any equation of this form with a > 0, b > 0, -0.9 <= epsilon <= sigma <= 100 and a / (b R T) <= 1e4, such as that of a
// mixture, and P b / (R T) from 1e-250 to 1e6.
[[nodiscard]] auto residual_properties(const CubicParameters& parameters, double temperature, double pressure, FluidPhase phase = FluidPhase::stable) -> Result<ResidualProperties>;

// Z = 1 + sum coefficients_k / v^(k+1), and from B, C, D the coefficients of the same Z as a series in P: B' = B / (R T), C' = (C - B^2) / (R T)^2,
// D' = (D - 3 B C + 2 B^3) / (R T)^3.
[[nodiscard]] auto virial_factor(std::span<const double> coefficients, double volume) -> Result<double>;
[[nodiscard]] auto virial_pressure_series(const std::array<double, 3>& coefficients, double temperature) -> Result<std::array<double, 3>>;

// --- Phase equilibrium -----------------------------------------------------------------------------

struct Saturation {
    double temperature = 0.0;
    double pressure = 0.0;
    double liquid_volume = 0.0;
    double vapour_volume = 0.0;
    double latent_heat = 0.0;
};
// The pressure at which liquid and vapour have the same fugacity, which is Maxwell's rule of equal areas. For temperatures
// from 0.2 to 0.9999 times the critical one.
[[nodiscard]] auto saturation_at(const CubicFluid& fluid, double temperature) -> Result<Saturation>;
// The same for a pressure between those at 0.2 and 0.9999 times the critical temperature.
[[nodiscard]] auto saturation_at_pressure(const CubicFluid& fluid, double pressure) -> Result<Saturation>;
// Clapeyron: dP/dT = L / (T dv).
[[nodiscard]] auto clapeyron_slope(double latent_heat, double temperature, double volume_change) -> Result<double>;
// Clausius and Clapeyron, for an ideal vapour and a constant latent heat: log(P / P0) = -(L / R) (1 / T - 1 / T0).
[[nodiscard]] auto clausius_clapeyron(double pressure0, double temperature0, double latent_heat, double temperature) -> Result<double>;
// The L of that equation from two points of the vapour pressure curve.
[[nodiscard]] auto latent_heat_between(double pressure1, double temperature1, double pressure2, double temperature2) -> Result<double>;

// --- A real fluid -------------------------------------------------------------------------------------

struct RealFluid {
    CubicFluid equation;
    std::vector<double> heat_capacity;  // of the ideal gas at constant pressure, J/(mol K): the coefficients of 1, T, T^2, .., at most 10
};
struct FluidState {
    double temperature = 0.0;
    double pressure = 0.0;
    double volume = 0.0;
    double enthalpy = 0.0;  // 0 for the ideal gas at 298.15 K
    double entropy = 0.0;   // 0 for the ideal gas at 298.15 K and 101325 Pa
};
// The integrals of the heat capacity plus residual_properties, for the same temperatures and pressures.
[[nodiscard]] auto fluid_state(const RealFluid& fluid, double temperature, double pressure, FluidPhase phase = FluidPhase::stable) -> Result<FluidState>;

}  // namespace nimblecas
