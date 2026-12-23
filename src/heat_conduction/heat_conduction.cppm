// Heat conduction in solids: resistances, sources, fins, and transients of lumped, semi-infinite and finite bodies.
// @author Olumuyiwa Oluwasanmi
//
// Reference: Incropera, DeWitt, Bergman and Lavine, Fundamentals of Heat and Mass Transfer (6th edition), chapters 3 to 5.
//
// Closed formulas and series in double precision, for constant properties, in SI units. Solutions on general domains are in
// nimblecas.finite_elements and nimblecas.pde_separation.
//
// Errors:
//   domain_error     an argument outside the range that is stated, or a formula used where it is not valid
//   not_implemented  transient_response for a time so short that the series is not used

export module nimblecas.heat_conduction;

import std;
import nimblecas.core;

export namespace nimblecas {

// --- Steady conduction -----------------------------------------------------------------------

enum class BodyShape : std::uint8_t {
    plate,     // positions from the middle, half thickness L
    cylinder,  // from the axis, radius L
    sphere,    // from the centre, radius L
};
// Of a layer between the positions inner < outer, in K/W: (outer - inner) / (k A) for a plate with the area `extent`;
// log(outer / inner) / (2 pi k extent) for a cylinder of this length; (1/inner - 1/outer) / (4 pi k) for a sphere, which has
// no use for `extent`. inner > 0 but for the plate.
[[nodiscard]] auto layer_resistance(BodyShape shape, double inner, double outer, double conductivity, double extent = 1.0) -> Result<double>;
// 1 / (h A) of a surface with the film coefficient h.
[[nodiscard]] auto film_resistance(double coefficient, double area) -> Result<double>;
// Of resistances >= 0: their sum, and the inverse of the sum of their inverses.
[[nodiscard]] auto series_resistance(std::span<const double> resistances) -> Result<double>;
[[nodiscard]] auto parallel_resistance(std::span<const double> resistances) -> Result<double>;
// The outer radius of insulation at which most heat is lost: k / h of a cylinder and 2 k / h of a sphere; none for a plate.
[[nodiscard]] auto critical_insulation_radius(BodyShape shape, double conductivity, double coefficient) -> Result<double>;
// The temperature at a position in a body of size L with a uniform source (W/m^3) and a surface temperature.
[[nodiscard]] auto source_temperature(BodyShape shape, double size, double source, double conductivity, double surface, double position) -> Result<double>;

// Shape factors S with the heat flow S k (T1 - T2).
enum class ShapeFactor : std::uint8_t {
    buried_sphere,    // a = diameter, b = depth of the centre > a / 2, below an isothermal plane
    buried_cylinder,  // a = diameter, b = depth of the axis > a / 2, c = length >= 10 a, without the heat of the ends
    two_cylinders,    // side by side in an infinite medium: a, b = diameters, c = distance of the axes, for a unit length
    eccentric,        // one inside the other: a = inner, b = outer diameter, c = distance of the axes, for a unit length
    disk_on_medium,   // a = diameter of an isothermal disk on a half space
    cube_edge,        // a = length of an edge between two walls
    cube_corner,      // a = thickness of the walls at a corner
};
[[nodiscard]] auto shape_factor(ShapeFactor kind, double a, double b = 0.0, double c = 0.0) -> Result<double>;

// --- Fins ----------------------------------------------------------------------------------------

enum class FinShape : std::uint8_t {
    straight,    // constant thickness; for a unit width
    triangular,  // thickness at the base, zero at the tip; for a unit width
    pin,         // a rod, where the thickness is its diameter
    annular,     // constant thickness on a tube with the radius `base_radius`
};
struct Fin {
    FinShape shape = FinShape::straight;
    double length = 0.0;  // from the base to the tip
    double thickness = 0.0;
    double base_radius = 0.0;
    double conductivity = 0.0;
    double coefficient = 0.0;  // of the film
};
struct FinPerformance {
    double area = 0.0;           // of the surface, with the tip's by a corrected length but for the triangular fin
    double efficiency = 0.0;     // the heat over that of a fin as hot as its base
    double heat = 0.0;           // for each kelvin between base and fluid, W/K
    double effectiveness = 0.0;  // the heat over that of the base without a fin
    double biot = 0.0;           // h t / (2 k), or h d / (4 k): the theory of thin fins needs this to be small
};
// domain_error for a Biot number above 0.1. not_implemented for a ring with sqrt(2 h / (k t)) r above 600 at the rim and not at the base.
[[nodiscard]] auto fin_performance(const Fin& fin) -> Result<FinPerformance>;
// Of a surface with fins of this total area and efficiency, among a total area with the bare part.
[[nodiscard]] auto finned_surface_efficiency(double fin_area, double total_area, double fin_efficiency) -> Result<double>;

// Of a fin with constant section, m = sqrt(h P / (k A)): the excess temperature over that of the base, at x from the base.
enum class FinTip : std::uint8_t {
    infinite,  // the length has no effect
    insulated,
    convective,  // `value` = h / (m k) of the tip, >= 0
    fixed,       // `value` = the excess temperature of the tip over that of the base
};
[[nodiscard]] auto fin_temperature(FinTip tip, double m, double length, double x, double value = 0.0) -> Result<double>;
// The heat into the base over sqrt(h P k A) and its excess temperature: tanh(m L) for an insulated tip.
[[nodiscard]] auto fin_heat(FinTip tip, double m, double length, double value = 0.0) -> Result<double>;

// --- Transients ---------------------------------------------------------------------------------------

// h L / k and alpha t / L^2.
[[nodiscard]] auto biot_number(double coefficient, double size, double conductivity) -> Result<double>;
[[nodiscard]] auto fourier_number(double diffusivity, double time, double size) -> Result<double>;
// (T - T_fluid) / (T_0 - T_fluid) = exp(-Bi Fo) with L = volume / surface, for a body without inner differences: domain_error
// for Bi > 0.1.
[[nodiscard]] auto lumped_response(double biot, double fourier) -> Result<double>;

// A half space, first at the uniform temperature T_0. Below, x >= 0 and time > 0.
struct HalfSpace {
    double conductivity = 1.0;
    double diffusivity = 1.0;
};
// (T - T_0) / (T_surface - T_0) for a surface temperature that jumps.
[[nodiscard]] auto half_space_jump(const HalfSpace& body, double x, double time) -> Result<double>;
// T - T_0 for a constant heat flux (W/m^2) into the surface.
[[nodiscard]] auto half_space_flux(const HalfSpace& body, double flux, double x, double time) -> Result<double>;
// (T - T_0) / (T_fluid - T_0) for a film with this coefficient.
[[nodiscard]] auto half_space_film(const HalfSpace& body, double coefficient, double x, double time) -> Result<double>;
// The temperature at which two half spaces meet: weighted by sqrt(k rho c) = k / sqrt(alpha).
[[nodiscard]] auto contact_temperature(const HalfSpace& first, double temperature1, const HalfSpace& second, double temperature2) -> Result<double>;

// The body of a BodyShape, first at a uniform temperature, in a fluid. Biot and Fourier numbers with the half thickness or the
// radius. Biot numbers from 1e-4 to 1e6, or infinity for a surface at the temperature of the fluid.
// The first `count` <= 1000 roots of z tan z = Bi, z J1(z) = Bi J0(z) or 1 - z cot z = Bi.
[[nodiscard]] auto transient_roots(BodyShape shape, double biot, std::size_t count) -> Result<std::vector<double>>;
struct TransientResponse {
    double temperature = 0.0;  // (T - T_fluid) / (T_0 - T_fluid) at the position
    double heat = 0.0;         // the part of the heat that has been exchanged of all that will be
};
// Heisler's charts, by sqrt(35 / Fo) / pi + 2 terms of the series (there is no count parameter). The position is from 0, the middle,
// to 1. not_implemented for Fourier numbers below 1e-4, where the half space is the better model. A product of plates, or of a
// plate and a cylinder, gives the temperatures of bars and short cylinders.
[[nodiscard]] auto transient_response(BodyShape shape, double biot, double fourier, double position) -> Result<TransientResponse>;
// The first term alone, for Fo >= 0.2: Heisler's approximation.
[[nodiscard]] auto heisler_response(BodyShape shape, double biot, double fourier, double position) -> Result<TransientResponse>;

}  // namespace nimblecas
