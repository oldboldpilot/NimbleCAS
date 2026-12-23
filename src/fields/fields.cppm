// Spatially distributed components on nimblecas.simulation, discretised in space and coupled to
// lumped parts through pins: one-dimensional finite elements, finite differences and Chebyshev
// collocation.
// @author Olumuyiwa Oluwasanmi
//
// One space dimension. Uniform meshes, except the Chebyshev points of spectral_rod. A nodal value
// that a source holds must start at the source's value: otherwise the simulation reports
// inconsistent initial values. Each function returns a Component whose variables are the nodal
// values. domain_error for a size outside the stated range or a length, area or material constant
// that is not positive.

export module nimblecas.fields;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;

export namespace nimblecas::sim {

constexpr std::size_t max_elements = 200;

struct Rod {
    std::size_t elements = 10;
    double length = 1.0;
    double area = 1.0;
    double conductivity = 1.0;
    double capacity = 1.0;  // heat capacity per volume
    double temperature = 0.0;  // at the start, uniform
};

// Linear elements with the consistent mass matrix. Thermal pins a (x = 0) and b; temperatures
// T0 ... Tn. An end left open is insulated. stored is the heat held, linear in the temperatures.
[[nodiscard]] auto heat_rod(std::string name, const Rod& rod) -> Result<Component>;

// heat_rod carrying a current from pin p to pin n, the resistivity at a node's temperature being
// resistivity (1 + coefficient (T - reference)). The Joule heat of each element goes half to each
// of its nodes.
[[nodiscard]] auto electrothermal_rod(std::string name, const Rod& rod, double resistivity,
                                      double coefficient, double reference) -> Result<Component>;

// heat_rod that lengthens with its temperature: translational pins left and right, with
// x(right) - x(left) = expansion integral (T - T0) dx + force length / (young area).
// Quasi-static and one way: the strain does not change the temperature, so the work of
// expansion is booked as supplied.
[[nodiscard]] auto thermoelastic_bar(std::string name, const Rod& rod, double expansion,
                                     double young) -> Result<Component>;

struct Beam {
    std::size_t elements = 4;  // at most 20
    double length = 1.0;
    double rigidity = 1.0;  // E I
    double line_density = 1.0;  // mass per length
};

// An Euler-Bernoulli cantilever, clamped at x = 0, cubic Hermite elements with consistent mass.
// Translational pin tip: its deflection, and the force there. Variables w1..wn and s1..sn
// (deflection and slope), and their speeds.
[[nodiscard]] auto cantilever(std::string name, const Beam& beam) -> Result<Component>;

// u_t = diffusivity u_xx + reaction(u) on (0, length), elements lumped to nodes u0 ... un, with
// chemical pins a and b at the ends (open: no flux). `reaction` is an expression in "u".
[[nodiscard]] auto reaction_diffusion(std::string name, std::size_t elements, double length,
                                      double area, double diffusivity, const Expr& reaction,
                                      const std::function<double(double)>& initial)
    -> Result<Component>;

// u_t = diffusivity u_xx on (0, length) by collocation at degree + 1 Chebyshev points, degree in
// [2, 40]. Thermal pins a and b hold the end values, which must be driven; their through
// variables are the heat flows conductance du/dx at the ends. No energy account.
[[nodiscard]] auto spectral_rod(std::string name, std::size_t degree, double length,
                                double diffusivity, double conductance,
                                const std::function<double(double)>& initial)
    -> Result<Component>;

struct Line {
    std::size_t sections = 10;
    double length = 1.0;
    double area = 1.0;
    double density = 1000.0;
    double bulk_modulus = 2.2e9;
    double resistance = 0.0;  // pressure drop per volume flow and per length
    double pressure = 0.0;    // at the start, uniform
};

// Waves in a compressible liquid: a ladder of inertances and compliances, half a compliance at
// each end. Fluid pins a and b.
[[nodiscard]] auto fluid_line(std::string name, const Line& line) -> Result<Component>;

}  // namespace nimblecas::sim
