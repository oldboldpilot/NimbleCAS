// Mechanical components for nimblecas.simulation: gears, belts, clutches, stops, play and sensors, along a line and about an axis.
// @author Olumuyiwa Oluwasanmi
//
// Pins carry a position or an angle, and the force or torque that flows into the part. Parameters are not validated: a value
// without physical meaning gives the solution of the equations as written, or an error from the simulation.

export module nimblecas.mechanical_parts;

import std;
import nimblecas.simulation;

export namespace nimblecas::sim {

// --- Transmissions -----------------------------------------------------------------------------------

// Pins shaft (rotational) and rack (translational): the rack moves by radius times the angle. No loss.
[[nodiscard]] auto rack_and_pinion(std::string name, double radius) -> Component;
// Pins a, b: angle(a) = ratio angle(b), and of the power that enters at one side the part `efficiency`, 0 < efficiency <= 1, leaves
// at the other. About rest the factor changes smoothly between the two directions, over about the speed `smoothing` of a.
[[nodiscard]] auto lossy_gear(std::string name, double ratio, double efficiency, double smoothing) -> Component;
// Pins sun, carrier, ring, with teeth = (teeth of the ring) / (teeth of the sun): w(sun) + teeth w(ring) = (1 + teeth) w(carrier). No loss.
[[nodiscard]] auto planetary_gear(std::string name, double teeth) -> Component;
// Pins shaft, left, right: angle(shaft) = ratio times the mean of the angles of the two, which get the same torque. No loss.
[[nodiscard]] auto differential_gear(std::string name, double ratio) -> Component;
// Pins a, b on wheels of radius ra and rb: the belt pulls with stiffness times its stretch ra angle(a) - rb angle(b), and damping times the
// rate of that. It pushes too: a belt that goes slack is not covered.
[[nodiscard]] auto belt_drive(std::string name, double ra, double rb, double stiffness, double damping) -> Component;
// Pins a, b: no torque while the angles differ by less than gap / 2, and stiffness times the excess beyond.
[[nodiscard]] auto shaft_play(std::string name, double stiffness, double gap) -> Component;

// --- Friction and stops --------------------------------------------------------------------------------

// Against the ground, pin flange: viscous w + coulomb tanh(w / smoothing).
[[nodiscard]] auto rotational_friction(std::string name, double viscous, double coulomb, double smoothing) -> Component;
// Pins a, b and the input u, the torque that it can carry, not negative: the torque u tanh((w(a) - w(b)) / smoothing) goes from a to b. It
// creeps while it carries a torque: there is no sticking.
[[nodiscard]] auto clutch(std::string name, double smoothing) -> Component;
// Pin flange: free between low and high, and beyond pushed back by stiffness d (1 + damping d') for the depth d, never pulled (Hunt and
// Crossley). A rigid stop is the limit of a large stiffness.
[[nodiscard]] auto end_stop(std::string name, double low, double high, double stiffness, double damping) -> Component;
[[nodiscard]] auto rotary_end_stop(std::string name, double low, double high, double stiffness, double damping) -> Component;

// --- Sensors -----------------------------------------------------------------------------------------------

// Pins a, b and the outputs x, the position or angle of b less that of a, and v, its rate. They take no force.
[[nodiscard]] auto motion_sensor(std::string name) -> Component;
[[nodiscard]] auto rotary_motion_sensor(std::string name) -> Component;
// Pins a, b rigidly together, and the output f, the force or torque that goes from a to b.
[[nodiscard]] auto force_sensor(std::string name) -> Component;
[[nodiscard]] auto torque_sensor(std::string name) -> Component;

}  // namespace nimblecas::sim
