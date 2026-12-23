// Thermodynamic cycles: heat engines and refrigerators, with their states, heats, work and efficiency.
// @author Olumuyiwa Oluwasanmi
//
// References: Cengel and Boles, Thermodynamics (8th edition), chapters 9 to 11; Curzon and Ahlborn, Am. J. Phys. 43 (1975) 22.
//
// Per mole, in SI units: kelvin, pascal, m^3/mol, J/mol. The gas cycles take an ideal gas with constant heat capacities, the
// vapour cycles a RealFluid of nimblecas.thermodynamics, so they are as good as its cubic equation. Pressure losses in pipes and
// heat exchangers, and changes of kinetic energy, are left out.
//
// Errors: domain_error for an argument outside its range, or a cycle that is not possible with these data; and those of
// nimblecas.thermodynamics.

export module nimblecas.thermal_cycles;

import std;
import nimblecas.core;
import nimblecas.thermodynamics;

export namespace nimblecas {

struct ThermalCycle {
    std::vector<FluidState> states;  // in the order of the process, the first not repeated
    double heat_in = 0.0;            // absorbed, > 0; for a refrigerator from the cold side
    double heat_out = 0.0;           // rejected, >= 0
    double work = 0.0;               // heat_in - heat_out: delivered if positive
    double performance = 0.0;        // an engine: work / heat_in; a refrigerator: heat_in / -work
};

// --- Bounds -----------------------------------------------------------------------------------

// 1 - cold / hot, for 0 < cold <= hot.
[[nodiscard]] auto carnot_efficiency(double hot, double cold) -> Result<double>;
// 1 - sqrt(cold / hot): the efficiency at the greatest power of an engine that is reversible but for its heat transfer.
[[nodiscard]] auto curzon_ahlborn_efficiency(double hot, double cold) -> Result<double>;
// cold / (hot - cold) and, for a heat pump, hot / (hot - cold), for 0 < cold < hot.
[[nodiscard]] auto carnot_refrigeration(double hot, double cold) -> Result<double>;
[[nodiscard]] auto carnot_heat_pump(double hot, double cold) -> Result<double>;

// --- Gas cycles ---------------------------------------------------------------------------------

// Enthalpy and entropy are 0 at 298.15 K and 101325 Pa. All temperatures of a cycle have to be from 1e-3 to 1e6.
struct PerfectGas {
    double heat_ratio = 1.4;     // C_P / C_V, from 1.0001 to 10
    double temperature = 300.0;  // at the start of the compression
    double pressure = 101325.0;  // there, 1e-6 to 1e12
};
// Compression, heating at constant volume by the pressure ratio from 1 to 1e6, then at constant pressure by the volume ratio
// cutoff >= 1, expansion, cooling. The compression ratio is above 1, at least the cutoff and at most 1e6. Sabathe's cycle.
[[nodiscard]] auto dual_cycle(const PerfectGas& gas, double compression, double pressure_ratio, double cutoff) -> Result<ThermalCycle>;
// The cycle with the cutoff 1 that takes in this heat > 0, in J/mol; and that with the pressure ratio 1.
[[nodiscard]] auto otto_cycle(const PerfectGas& gas, double compression, double heat) -> Result<ThermalCycle>;
[[nodiscard]] auto diesel_cycle(const PerfectGas& gas, double compression, double cutoff) -> Result<ThermalCycle>;

struct BraytonOptions {
    double compressor_efficiency = 1.0;  // isentropic, 1e-6 to 1
    double turbine_efficiency = 1.0;     // the same
    double regenerator = 0.0;  // effectiveness, 0 to 1; it does nothing when the exhaust is colder than the compressed gas
    int stages = 1;            // 1 to 100, of equal ratio, with cooling and reheating to the first temperatures between them
};
// `hottest` is the temperature at the turbine inlet, above that of the compressed gas; the pressure ratio is from 1 to 1e6. The
// work can be negative with poor machines.
[[nodiscard]] auto brayton_cycle(const PerfectGas& gas, double pressure_ratio, double hottest, const BraytonOptions& options = {}) -> Result<ThermalCycle>;
// Two isotherms with two isochores (Stirling), where the ratio is one of volumes, or with two isobars (Ericsson), where it is
// one of pressures. The regenerator returns this part, 0 to 1, of the heat between the isotherms. Ratios are above 1
// and at most 1e6, and `hottest` is above the first temperature.
[[nodiscard]] auto stirling_cycle(const PerfectGas& gas, double compression, double hottest, double regenerator = 1.0) -> Result<ThermalCycle>;
[[nodiscard]] auto ericsson_cycle(const PerfectGas& gas, double pressure_ratio, double hottest, double regenerator = 1.0) -> Result<ThermalCycle>;

// --- Vapour cycles --------------------------------------------------------------------------------

// The state with this pressure and entropy, or enthalpy. For a mixture of saturated liquid and vapour, `quality` is the part of
// vapour in moles. Temperatures from 0.2 to 5 times the critical one are searched, where the heat capacity has to be positive.
// not_converged between the pressure of saturation at 0.9999 times the critical temperature and the critical pressure, when the
// state is in the narrow region of two phases.
struct WetState {
    FluidState state;
    std::optional<double> quality;
};
[[nodiscard]] auto state_from_entropy(const RealFluid& fluid, double pressure, double entropy) -> Result<WetState>;
[[nodiscard]] auto state_from_enthalpy(const RealFluid& fluid, double pressure, double enthalpy) -> Result<WetState>;

struct RankineOptions {
    std::optional<double> superheat;  // the temperature at the turbine inlet; saturated vapour without it
    std::optional<double> reheat;     // a pressure between the two, where the vapour is heated to `superheat` again
    double pump_efficiency = 1.0;     // isentropic, 1e-6 to 1
    double turbine_efficiency = 1.0;
};
// From saturated liquid at the low pressure: pump, boiler, turbine, condenser. A high pressure above the critical one needs
// `superheat`, as reheating does.
[[nodiscard]] auto rankine_cycle(const RealFluid& fluid, double low, double high, const RankineOptions& options = {}) -> Result<ThermalCycle>;

struct CompressionOptions {
    double superheat = 0.0;             // of the vapour that leaves the evaporator, in kelvin
    double subcooling = 0.0;            // of the liquid that leaves the condenser
    double compressor_efficiency = 1.0;  // isentropic, 1e-6 to 1
};
// A refrigerator that evaporates at `cold` and condenses at `hot`, with a throttle. The performance of the heat pump is 1 more.
[[nodiscard]] auto vapour_compression_cycle(const RealFluid& fluid, double cold, double hot, const CompressionOptions& options = {}) -> Result<ThermalCycle>;

}  // namespace nimblecas
