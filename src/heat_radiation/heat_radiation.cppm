// Thermal radiation: blackbodies, view factors, and the exchange between diffuse gray surfaces.
// @author Olumuyiwa Oluwasanmi
//
// Reference: Incropera, DeWitt, Bergman and Lavine, Fundamentals of Heat and Mass Transfer (6th edition), chapters 12 and 13.
//
// In double precision and SI units. Surfaces are opaque, diffuse and gray, with a uniform radiosity, and the medium between
// them does not take part.
//
// Errors:
//   domain_error      an argument outside its range, or view factors that contradict each other
//   division_by_zero  solve_enclosure: the data do not determine the solution

export module nimblecas.heat_radiation;

import std;
import nimblecas.core;

export namespace nimblecas {

// --- Blackbodies ----------------------------------------------------------------------------

inline constexpr double kStefanBoltzmann = 5.670374419184429e-8;  // W/(m^2 K^4), from the exact constants of the SI

// sigma T^4, for T >= 0.
[[nodiscard]] auto blackbody_power(double temperature) -> Result<double>;
// Planck: the power for each meter of wavelength, W/m^3, for wavelength > 0 and T > 0.
[[nodiscard]] auto spectral_power(double wavelength, double temperature) -> Result<double>;
// Wien: where that is greatest.
[[nodiscard]] auto peak_wavelength(double temperature) -> Result<double>;
// The part of the power at wavelengths from `shortest` >= 0 to `longest`, which may be infinite.
[[nodiscard]] auto band_fraction(double shortest, double longest, double temperature) -> Result<double>;

// --- View factors ----------------------------------------------------------------------------

// The part of the radiation of the first surface that reaches the second. A_1 F_12 = A_2 F_21.
// Two equal rectangles a x b that face each other. The ratios of a and b to the distance are from 1e-3 to 1e3.
[[nodiscard]] auto parallel_rectangles_view(double a, double b, double distance) -> Result<double>;
// Two rectangles at a right angle with the common edge, of the widths `first` and `second`. The ratios of the widths to the
// edge are from 1e-3 to 1e3.
[[nodiscard]] auto perpendicular_rectangles_view(double edge, double first, double second) -> Result<double>;
// Two disks on one axis.
[[nodiscard]] auto coaxial_disks_view(double radius1, double radius2, double distance) -> Result<double>;
// Between long strips, whose sections are the segments from a to b and from c to d, by Hottel's crossed strings. The segments
// have to see each other fully, with nothing between them. Checked is only that neither crosses the line through the other.
using PlanePoint = std::array<double, 2>;
[[nodiscard]] auto segment_view(const PlanePoint& a, const PlanePoint& b, const PlanePoint& c, const PlanePoint& d) -> Result<double>;

// --- Exchange ----------------------------------------------------------------------------------

struct RadiatingSurface {
    double area = 0.0;
    double emissivity = 1.0;            // in (0, 1]
    std::optional<double> temperature;  // without it `heat` is given: 0 for a surface that only reradiates
    double heat = 0.0;                  // net, leaving the surface, W
};
struct SurfaceRadiation {
    double temperature = 0.0;
    double radiosity = 0.0;  // W/m^2
    double heat = 0.0;       // net, leaving
};
// An enclosure of 1 to 200 surfaces with the view factors F_ij, row by row. Each row has to add up to 1 within 1e-6, and
// A_i F_ij = A_j F_ji within 1e-6 of the larger area. The heats of the result add up to 0 within these errors. domain_error
// also when a given heat would need a temperature below 0.
[[nodiscard]] auto solve_enclosure(std::span<const RadiatingSurface> surfaces, const std::vector<std::vector<double>>& view) -> Result<std::vector<SurfaceRadiation>>;

// The heat from the first to the second of two surfaces that see only each other or themselves, with the temperatures given:
// sigma (T1^4 - T2^4) / ((1 - e1) / (e1 A1) + 1 / (A1 F12) + (1 - e2) / (e2 A2)).
[[nodiscard]] auto two_surface_exchange(const RadiatingSurface& first, const RadiatingSurface& second, double view) -> Result<double>;
// The same for one square meter of two large parallel plates, with thin shields between them that have these emissivities on both
// sides. The areas are not used.
[[nodiscard]] auto shielded_plates(const RadiatingSurface& first, const RadiatingSurface& second, std::span<const double> shields) -> Result<double>;
// h = e sigma (T1 + T2) (T1^2 + T2^2), for a small surface in large surroundings: e sigma (T1^4 - T2^4) = h (T1 - T2).
[[nodiscard]] auto radiation_coefficient(double emissivity, double temperature1, double temperature2) -> Result<double>;

}  // namespace nimblecas
