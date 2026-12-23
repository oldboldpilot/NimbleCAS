// Thermofluid properties and lumped components on nimblecas.simulation: ideal gases and their
// mixtures with temperature, moist air, saturated water and steam, heat exchangers.
// @author Olumuyiwa Oluwasanmi
//
// SI units; temperatures in kelvin; pressures absolute. Lumped volumes without momentum. Gases are
// ideal with constant heat capacities. Water is covered at saturation only: subcooled liquid and
// superheated steam are refused by the property functions, and the tank equations are not valid
// there. No condensation in gas networks, no choking, no flow reversal in heat exchangers.

export module nimblecas.thermofluid;

import std;
import nimblecas.core;
import nimblecas.simulation;

export namespace nimblecas::sim {

// --- Gases ----------------------------------------------------------------------------------

struct GasSpecies {
    std::string name;
    double molar_mass = 0.0;  // kg/mol
    double cp = 0.0;          // J/(kg K)
};

// The gas constant per kilogram, and the ratio of the heat capacities.
[[nodiscard]] auto gas_constant_of(const GasSpecies& gas) -> Result<double>;
[[nodiscard]] auto heat_capacity_ratio(const GasSpecies& gas) -> Result<double>;
// "air", "nitrogen", "oxygen", "carbon_dioxide", "water_vapour", "helium", "argon", "hydrogen",
// "methane": rounded ideal-gas values near 300 K from the tables of Cengel and Boles. For other
// temperatures give your own. domain_error for another name.
[[nodiscard]] auto gas_species(std::string_view name) -> Result<GasSpecies>;
// The mixture with these mass fractions (not negative, summing to 1).
[[nodiscard]] auto gas_mixture(std::span<const GasSpecies> species,
                               std::span<const double> mass_fractions) -> Result<GasSpecies>;

// --- Saturated water ---------------------------------------------------------------------------

// IAPWS-IF97 region 4, the saturation line, from 273.15 K to the critical 647.096 K and the
// pressures that belong to them. domain_error outside.
[[nodiscard]] auto water_saturation_pressure(double temperature) -> Result<double>;
[[nodiscard]] auto water_saturation_temperature(double pressure) -> Result<double>;

struct Saturation {
    double pressure = 0.0;
    double liquid_density = 0.0;
    double vapour_density = 0.0;
    double liquid_enthalpy = 0.0;  // J/kg; 0 for the liquid at the triple point, nearly
    double vapour_enthalpy = 0.0;
};

// The IAPWS supplementary release on saturation properties of ordinary water (Wagner and Pruss),
// from 273.16 K to 647.096 K. domain_error outside.
[[nodiscard]] auto water_saturation(double temperature) -> Result<Saturation>;

struct TwoPhase {
    double temperature = 0.0;
    double pressure = 0.0;
    double quality = 0.0;          // mass of vapour / mass
    double liquid_fraction = 0.0;  // of the volume
};

// Water and steam of this mass and internal energy in this volume, when they are in two phases
// between 273.16 K and 640 K; domain_error otherwise.
[[nodiscard]] auto two_phase_state(double mass, double energy, double volume) -> Result<TwoPhase>;

// --- Moist air ----------------------------------------------------------------------------------
// Ideal mixture of dry air and water vapour (no enhancement factor), saturation from
// water_saturation_pressure, so 273.15 K and above; humidity ratio in kg water per kg dry air.
// Each is domain_error outside its range or for a state with more vapour than saturation allows.

[[nodiscard]] auto humidity_ratio(double temperature, double pressure, double relative_humidity)
    -> Result<double>;
[[nodiscard]] auto relative_humidity(double temperature, double pressure, double ratio)
    -> Result<double>;
// J per kg of dry air, 0 for dry air at 273.15 K: 1006 t + ratio (2 501 000 + 1860 t), t in
// degrees Celsius (ASHRAE Fundamentals, constant heat capacities).
[[nodiscard]] auto moist_air_enthalpy(double temperature, double ratio) -> Result<double>;
[[nodiscard]] auto dew_point(double pressure, double ratio) -> Result<double>;
// The thermodynamic wet-bulb temperature: saturating adiabatically with liquid water at that
// temperature.
[[nodiscard]] auto wet_bulb(double temperature, double pressure, double ratio) -> Result<double>;

// --- Heat exchangers ------------------------------------------------------------------------

enum class Arrangement : std::uint8_t {
    parallel,
    counterflow,
    shell_and_tube,  // one shell pass, an even number of tube passes
    one_isothermal,  // one side evaporates or condenses
};

// The effectiveness from the number of transfer units UA / Cmin and the ratio Cmin / Cmax.
[[nodiscard]] auto heat_exchanger_effectiveness(double ntu, double ratio, Arrangement arrangement)
    -> Result<double>;

// --- Components -----------------------------------------------------------------------------
//
// A gas connection is two connections: the pin "x" (pneumatic: pressure, mass flow) and the pin
// "x_h" (thermal: temperature, enthalpy flow). With more than one species, also "x_y1", "x_y2",
// ... (chemical: mass fraction, flow of that species) for all species after the first. Connect all
// of them to the same place. A volume or reservoir sets the state at its pins and is thereby the
// junction of everything connected there; a restriction passes on the properties of the side the
// flow comes from. Between two volumes or reservoirs put a restriction or an exchanger. A water
// connection is "x" and "x_h", the latter with specific enthalpy for temperature.

// A rigid volume, pins port, port_h (and fractions) and wall (thermal; leave it open for an
// adiabatic volume). Its variables mass and energy are its states.
[[nodiscard]] auto thermal_gas_volume(std::string name, std::span<const GasSpecies> species,
                                      double volume, double pressure, double temperature,
                                      std::span<const double> mass_fractions)
    -> Result<Component>;
// Mass flow conductance (p(a) - p(b)), pins a.. and b...
[[nodiscard]] auto thermal_gas_restriction(std::string name, std::span<const GasSpecies> species,
                                           double conductance) -> Result<Component>;
// An unlimited source and sink at a fixed state, pins port...
[[nodiscard]] auto thermal_gas_reservoir(std::string name, std::span<const GasSpecies> species,
                                         double pressure, double temperature,
                                         std::span<const double> mass_fractions)
    -> Result<Component>;

// A vessel of boiling water and steam: pins steam, steam_h and water, water_h (saturated vapour
// and liquid leave when the flow is outward; what enters brings the enthalpy of where it comes
// from) and wall (thermal). liquid_fraction is
// of the volume at the start. Its variables are mass, energy, temperature, pressure and quality.
[[nodiscard]] auto two_phase_tank(std::string name, double volume, double temperature,
                                  double liquid_fraction) -> Result<Component>;
// Mass flow conductance (p(a) - p(b)) of water or steam, pins a, a_h, b, b_h.
[[nodiscard]] auto water_restriction(std::string name, double conductance) -> Result<Component>;
// Fixed pressure and specific enthalpy, pins port, port_h.
[[nodiscard]] auto water_reservoir(std::string name, double pressure, double enthalpy)
    -> Result<Component>;

// A quasi-static exchanger between two streams of constant heat capacity flowing from a to b:
// pins a1, a1_h, b1, b1_h and a2, a2_h, b2, b2_h, temperatures on the _h pins. The pressures drop
// by flow / conductance. The heat is effectiveness Cmin (T in 1 - T in 2). The mass flows must be
// positive.
[[nodiscard]] auto heat_exchanger(std::string name, double cp1, double cp2, double ua,
                                  Arrangement arrangement, double conductance)
    -> Result<Component>;

}  // namespace nimblecas::sim
