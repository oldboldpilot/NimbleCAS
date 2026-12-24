// Electronic components for nimblecas.simulation: semiconductors, controlled switches and bridges, coupled coils, a
// potentiometer, a fuse, a battery and a current sensor.
// @author Olumuyiwa Oluwasanmi
//
// Idealised models without charge storage unless it is stated. Voltages are between pins, currents flow into them.
// Parameters are not validated: a value without physical meaning gives the solution of the equations as written, or an
// error from the simulation.

export module nimblecas.electronic_parts;

import std;
import nimblecas.simulation;

export namespace nimblecas::sim {

// --- Semiconductors ------------------------------------------------------------------------------

// Pins p, n: i = saturation (exp(v / thermal) - 1) - saturation (exp(-(v + breakdown) / thermal) - exp(-breakdown / thermal)),
// so that i(0) = 0 and a voltage beyond -breakdown conducts backwards.
[[nodiscard]] auto zener_diode(std::string name, double saturation, double thermal, double breakdown) -> Component;

// The transport form of Ebers and Moll. With F = saturation (exp(vbe / thermal) - 1) and R = saturation (exp(vbc / thermal) - 1):
// ic = F - R - R / reverse, ib = F / forward + R / reverse.
struct TransistorData {
    double saturation = 1e-14;
    double thermal = 0.02585;
    double forward = 100.0;  // the current gains
    double reverse = 1.0;
};
[[nodiscard]] auto npn_transistor(std::string name, const TransistorData& data) -> Component;  // pins c, b, e
[[nodiscard]] auto pnp_transistor(std::string name, const TransistorData& data) -> Component;  // all signs the other way

// The square law without a substrate, drain and source alike: i = k/2 (f(vgs - threshold) - f(vgd - threshold)) with f(x) = x^2
// for x > 0 and 0 below, times 1 + modulation |vds|. No gate current. The p-channel one has all signs the other way.
[[nodiscard]] auto nmos_transistor(std::string name, double k, double threshold, double modulation = 0.0) -> Component;  // pins d, g, s
[[nodiscard]] auto pmos_transistor(std::string name, double k, double threshold, double modulation = 0.0) -> Component;

// --- Switches ----------------------------------------------------------------------------------------

// Pins p, n and the input u: the resistance `on` while u > threshold and `off` while it is less.
[[nodiscard]] auto controlled_switch(std::string name, double on, double off, double threshold) -> Component;
// Ideal, pins p, n and the input u: a short from when u > threshold with v > 0 until the current comes down to 0. It must not be
// asked to conduct from the first instant on.
[[nodiscard]] auto thyristor(std::string name, double threshold) -> Component;
// Pins p, n, out and the input u from 0 to 1: v(out) = u v(p) + (1 - u) v(n), and the currents share alike, so that no power is lost.
// With u from pulse_width it switches; with a slow u it is the mean over the pulses.
[[nodiscard]] auto half_bridge(std::string name) -> Component;
// The output y is 1 from each k period on for the part u of it, 0 < u < 1, and 0 for the rest. The end of a pulse is
// where the time in the period, over the period, meets u.
[[nodiscard]] auto pulse_width(std::string name, double period) -> Component;
// Pins p, n: a resistor until the integral of i^2 reaches `melting`, open from then on.
[[nodiscard]] auto fuse(std::string name, double resistance, double melting) -> Component;

// --- Others -----------------------------------------------------------------------------------------------

// Pins p1, n1, p2, n2: v1 = l1 i1' + m i2', v2 = m i1' + l2 i2'. m^2 < l1 l2 for a positive energy.
[[nodiscard]] auto coupled_inductors(std::string name, double l1, double l2, double m, double i1 = 0.0, double i2 = 0.0) -> Component;
// Pins a, b and the wiper w, input u from 0 to 1: u resistance between a and w, and the rest between w and b.
[[nodiscard]] auto potentiometer(std::string name, double resistance) -> Component;
// Pins p, n: a voltage empty + slope charge, less resistance times the current drawn, with the charge from 0 to 1 a variable `charge`:
// capacity charge' = i. It is not stopped when it is full or empty.
struct BatteryData {
    double capacity = 3600.0;  // in units of charge
    double empty = 3.0;
    double slope = 1.0;
    double resistance = 0.05;
    double charge = 1.0;  // at the start
};
[[nodiscard]] auto battery(std::string name, const BatteryData& data) -> Component;
// Pins p, n without a voltage, and the output y, the current from p to n.
[[nodiscard]] auto current_sensor(std::string name) -> Component;

}  // namespace nimblecas::sim
