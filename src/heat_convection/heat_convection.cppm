// Convective heat transfer: correlations for the Nusselt number with their ranges, tube friction, and heat exchangers.
// @author Olumuyiwa Oluwasanmi
//
// Reference: Incropera, DeWitt, Bergman and Lavine, Fundamentals of Heat and Mass Transfer (6th edition), chapters 6 to 9, 11.
//
// Correlations are fits to measurements with errors of 10 to 25 percent, whatever the digits of the result. Each is refused
// outside a range. The coefficients and the published ranges agree with a second source: the library ht for Python, which cites the
// original papers, and lecture notes for the plates. These bounds are not from a source; they only keep the arguments reasonable:
//   the Prandtl number above 1e4 or below 0.7, where the source says only "at least 0.6" or nothing, for plate_laminar and its
//   local form, cylinder_crossflow, tube_laminar_wall, tube_laminar_flux, tube_laminar_entry and all of the natural ones;
//   the Reynolds number up to 1e7 of cylinder_crossflow, tube_heating, tube_cooling and tube_sieder_tate;
//   the length ratios of the laminar tubes; and the viscosity ratio of tube_sieder_tate, which is that of the laminar equation
//   of the same authors.
//
// Errors:
//   domain_error  an argument outside its range, or a duty that an exchanger cannot meet

export module nimblecas.heat_convection;

import std;
import nimblecas.core;

export namespace nimblecas {

// --- Numbers -----------------------------------------------------------------------------------

// V L / nu for V >= 0; g beta dT L^3 / (nu alpha) for dT >= 0; and h = Nu k / L.
[[nodiscard]] auto reynolds_number(double speed, double length, double viscosity) -> Result<double>;
[[nodiscard]] auto rayleigh_number(double gravity, double expansion, double difference, double length, double viscosity, double diffusivity) -> Result<double>;
[[nodiscard]] auto film_coefficient(double nusselt, double conductivity, double length) -> Result<double>;

// --- Correlations --------------------------------------------------------------------------------

enum class FlowCorrelation : std::uint8_t {
    plate_laminar_local,    // 0.332 Re^(1/2) Pr^(1/3)
    plate_laminar,          // the mean, twice that
    plate_turbulent_local,  // 0.0296 Re^(4/5) Pr^(1/3)
    plate_mixed,            // the mean with transition at Re = 5e5
    cylinder_crossflow,     // Churchill and Bernstein
    sphere_flow,            // Whitaker, with the viscosity ratio
    tube_laminar_wall,      // 3.66: developed, uniform wall temperature
    tube_laminar_flux,      // 4.36: developed, uniform heat flux
    tube_laminar_entry,     // Hausen: the mean over the length, developed velocity, uniform wall temperature
    tube_heating,           // Dittus and Boelter with Pr^0.4
    tube_cooling,           // the same with Pr^0.3
    tube_sieder_tate,       // with the viscosity ratio
    tube_gnielinski,        // smooth tubes, also between laminar and turbulent flow
    natural_plate,          // vertical: Churchill and Chu
    natural_cylinder,       // horizontal: Churchill and Chu
    natural_sphere,         // Churchill, without his factor for turbulence: with it the result is 10 percent greater at
                            // Ra = 1e8 and 60 percent at 1e10
    natural_hot_top,        // a horizontal plate that is hot above or cold below, with the length area / perimeter
    natural_hot_bottom,     // hot below or cold above
};
struct FlowState {
    double flow = 0.0;  // the Reynolds number, or the Rayleigh number of natural convection
    double prandtl = 0.0;
    double length_ratio = std::numeric_limits<double>::infinity();  // length over diameter, for tubes
    double viscosity_ratio = 1.0;                                   // of the fluid over that at the wall
};
// The bounds of the ranges, all inclusive.
struct CorrelationRange {
    std::array<double, 2> flow{};
    std::array<double, 2> prandtl{};
    double least_length_ratio = 0.0;
    std::array<double, 2> viscosity_ratio{};  // {1, 1} where the correlation has none
};
[[nodiscard]] auto correlation_range(FlowCorrelation kind) -> Result<CorrelationRange>;
// domain_error outside that range; for cylinder_crossflow also for Re Pr < 0.2.
[[nodiscard]] auto nusselt_number(FlowCorrelation kind, const FlowState& state) -> Result<double>;
// Darcy's friction factor: 64 / Re up to 2300, and Colebrook's equation from 4000 to 1e8 with the roughness over the diameter
// from 0 to 0.05. Between the two flows there is no answer.
[[nodiscard]] auto tube_friction(double reynolds, double roughness = 0.0) -> Result<double>;

// --- Heat exchangers --------------------------------------------------------------------------------

enum class ExchangerKind : std::uint8_t {
    parallel_flow,
    counter_flow,
    shell_and_tube,   // each shell with an even number of tube passes
    cross_unmixed,    // both fluids unmixed: Mason's series, for NTU up to 500
    cross_max_mixed,  // the fluid with the larger capacity rate is mixed
    cross_min_mixed,  // the other one is
};
// The heat over the greatest possible: for NTU = UA / C_min >= 0, 0 <= ratio = C_min / C_max <= 1 and 1 to 100 shells in series,
// which only shell_and_tube uses. NTU is the total of all shells.
[[nodiscard]] auto exchanger_effectiveness(ExchangerKind kind, double ntu, double ratio, int shells = 1) -> Result<double>;
// Its inverse, up to an NTU of 500. domain_error for an effectiveness that this kind does not reach. Very near its limit the
// effectiveness no longer changes in double precision, and rounding decides between an error and some large NTU.
[[nodiscard]] auto exchanger_ntu(ExchangerKind kind, double effectiveness, double ratio, int shells = 1) -> Result<double>;
// (d1 - d2) / log(d1 / d2) of two differences > 0.
[[nodiscard]] auto log_mean_difference(double d1, double d2) -> Result<double>;
// The F with heat = F U A (log mean difference in counter flow), for NTU > 0. domain_error when the effectiveness rounds to 1.
[[nodiscard]] auto log_mean_correction(ExchangerKind kind, double ntu, double ratio, int shells = 1) -> Result<double>;

struct FluidStream {
    double capacity_rate = 0.0;  // mass flow times heat capacity, W/K, > 0
    double inlet = 0.0;          // temperature
};
struct ExchangerRating {
    double heat = 0.0;
    double hot_outlet = 0.0;
    double cold_outlet = 0.0;
    double effectiveness = 0.0;
    double ntu = 0.0;
    double ratio = 0.0;
};
// For the conductance UA >= 0 and a hot inlet that is not colder than the other.
[[nodiscard]] auto rate_exchanger(ExchangerKind kind, double conductance, const FluidStream& hot, const FluidStream& cold, int shells = 1) -> Result<ExchangerRating>;
// The conductance that transfers this heat > 0.
[[nodiscard]] auto required_conductance(ExchangerKind kind, double heat, const FluidStream& hot, const FluidStream& cold, int shells = 1) -> Result<double>;

}  // namespace nimblecas
