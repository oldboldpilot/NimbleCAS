// Component libraries for coupled physics on nimblecas.simulation: magnetics, electrothermal,
// thermoelectric, piezoelectric and fluid-mechanical couplings, isothermal gas, reaction kinetics,
// planar and spatial point and rigid bodies, and a check of physical dimensions.
// @author Olumuyiwa Oluwasanmi
//
// Lumped, idealised models. Parameters are not validated: a value without physical meaning gives
// the solution of the equations as written, or an error from the simulation.

export module nimblecas.multiphysics;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;

export namespace nimblecas::sim {

// --- Magnetic: across magnetomotive force, through rate of flux --------------------------------

// Pins a, b: mmf = reluctance flux; holds reluctance flux^2 / 2.
[[nodiscard]] auto reluctance(std::string name, double value) -> Component;
// mmf = r flux (1 + (flux / saturation)^2).
[[nodiscard]] auto saturable_core(std::string name, double r, double saturation) -> Component;
// Electrical pins p, n and magnetic pins a, b: v = turns flux', mmf = -turns i. Lossless.
[[nodiscard]] auto winding(std::string name, double turns) -> Component;
[[nodiscard]] auto magnetic_ground(std::string name) -> Component;  // port
// Magnetic pins a, b and a translational flange: the gap is gap - x, so flux pulls the armature
// towards larger x with flux^2 / (2 permeability area).
[[nodiscard]] auto electromagnet(std::string name, double permeability, double area, double gap)
    -> Component;

// --- Thermal couplings --------------------------------------------------------------------------

// Pins p, n and thermal port: resistance r0 exp(beta (1/T - 1/t0)), the power goes into the port.
// beta = 0 is a resistor that heats.
[[nodiscard]] auto thermistor(std::string name, double r0, double beta, double t0) -> Component;
// Pins p, n and thermal a, b: v = r i + seebeck (Ta - Tb), with Peltier, Joule and conduction
// heat. What enters at the three sides sums to zero.
[[nodiscard]] auto thermoelectric(std::string name, double seebeck, double resistance,
                                  double conductance) -> Component;
// Fluid pins a, b and thermal port: pressure = resistance flow, the dissipation goes into the port.
[[nodiscard]] auto heated_pipe(std::string name, double resistance) -> Component;

// --- Electromechanical and fluid-mechanical -------------------------------------------------------

// Pins p, n and translational a, b, x = x(b) - x(a): force k x - coupling v,
// i = coupling x' + capacitance v'.
[[nodiscard]] auto piezo(std::string name, double stiffness, double coupling, double capacitance)
    -> Component;
// Fluid port and translational flange: flow = area x', force pressure area on the flange.
[[nodiscard]] auto piston(std::string name, double area) -> Component;
// Flow k dp / (dp^2 + smoothing^2)^(1/4), so k sqrt(dp) away from zero. Fluid pins a, b.
[[nodiscard]] auto orifice(std::string name, double k, double smoothing) -> Component;
// Flow = compliance p'. Fluid port.
[[nodiscard]] auto accumulator(std::string name, double compliance, double p0 = 0.0) -> Component;

// --- Gas, isothermal and ideal: across absolute pressure, through mass flow ----------------------
// No energy account: pressure times mass flow is not a power. Mass is conserved.

// mass = pressure volume / (gas_constant temperature), gas_constant per kilogram.
[[nodiscard]] auto gas_volume(std::string name, double volume, double gas_constant,
                              double temperature, double p0) -> Component;  // port
[[nodiscard]] auto gas_restriction(std::string name, double conductance) -> Component;  // a, b
[[nodiscard]] auto gas_reservoir(std::string name, double pressure) -> Component;       // port

// --- Reaction kinetics: across concentration, through molar flow -----------------------------------

// A well mixed amount of one species in a volume. Port.
[[nodiscard]] auto species(std::string name, double volume, double c0) -> Component;
// Mass action: rate = forward prod c_r^nu - backward prod c_p^nu. Pins r0, r1, ... for the
// reactants and p0, ... for the products, with their stoichiometric numbers. domain_error when a
// number is 0 or there is no reactant.
[[nodiscard]] auto reaction(std::string name, double volume, double forward, double backward,
                            std::span<const unsigned> reactants, std::span<const unsigned> products)
    -> Result<Component>;
// The reaction A -> B with rate factor exp(-activation / (R T)) c_A, releasing `heat` joules per
// mole into the thermal port. Pins r0, p0, port.
[[nodiscard]] auto arrhenius_reaction(std::string name, double volume, double factor,
                                      double activation, double heat) -> Component;

// --- Bodies in the plane and in space ----------------------------------------------------------
// A position is a translational pin per coordinate, so a joint is a connection of each.

// Pins x, y; gravity along -y.
[[nodiscard]] auto point_mass_2d(std::string name, double m, double x0, double y0, double u0,
                                 double w0, double gravity) -> Component;
[[nodiscard]] auto anchor_2d(std::string name, double x, double y) -> Component;  // pins x, y
// A rigid rod without mass between a and b: pins ax, ay, bx, by.
[[nodiscard]] auto rod_2d(std::string name, double length) -> Component;
// Force stiffness (distance - length) along the line. The ends must not meet.
[[nodiscard]] auto spring_2d(std::string name, double stiffness, double length) -> Component;
// Pins px, py at the point (rx, ry) from the centre of mass in the body's axes. x0, y0, angle0 are
// the centre of mass and the angle at the start, at rest.
[[nodiscard]] auto rigid_body_2d(std::string name, double m, double inertia, double rx, double ry,
                                 double x0, double y0, double angle0, double gravity) -> Component;
// Pins x, y, z; gravity along -z.
[[nodiscard]] auto point_mass_3d(std::string name, double m, std::array<double, 3> position,
                                 std::array<double, 3> velocity, double gravity) -> Component;
[[nodiscard]] auto anchor_3d(std::string name, std::array<double, 3> position) -> Component;
[[nodiscard]] auto rod_3d(std::string name, double length) -> Component;  // ax ay az bx by bz

// --- Dimensions ------------------------------------------------------------------------------

// Whether each component's equations and energy terms can be dimensionally consistent with the
// units its pins give their variables, the units of its other names being free. A literal other
// than the integers 1 and -1 and the number 1/2 may carry any unit. Equations that use discrete variables are not checked.
// domain_error naming the component and the equation.
[[nodiscard]] auto check_units(const Model& model) -> Checked<void>;

}  // namespace nimblecas::sim
