// Two-dimensional conducting plates, by linear finite elements, coupled to lumped parts of
// nimblecas.simulation through pins on parts of their boundary.
// @author Olumuyiwa Oluwasanmi
//
// A plate is a triangle mesh (nimblecas.finite_elements) of one material and one thickness. A port
// is a part of the boundary at one temperature or potential: a boundary vertex belongs to it when
// `holds` says so, and a boundary edge when both its ends do. The rest of the boundary is
// insulated. Ports must be named differently, hold at least one vertex each and share none.
// domain_error otherwise, for constants that are not positive, or a mesh the elements refuse.

export module nimblecas.plate_fields;

import std;
import nimblecas.core;
import nimblecas.simulation;
import nimblecas.finite_elements;

export namespace nimblecas::sim {

// A transient plate becomes equations of one variable per vertex.
constexpr std::size_t max_plate_nodes = 200;
constexpr std::size_t max_plate_ports = 16;

struct PlatePort {
    std::string name;
    std::function<bool(const FePoint&)> holds;
};

struct PlateMaterial {
    double conductivity = 1.0;
    double capacity = 1.0;  // heat capacity per volume
    double thickness = 1.0;
    double temperature = 0.0;  // at the start, uniform
};

// Heat conduction in the plate, the heat capacity lumped at the vertices. One thermal pin per
// port: its across is the temperature of that part of the boundary and its through the heat flow
// into the plate there. A source that holds a pin has to start at `temperature`. stored is the
// heat held. not_implemented above max_plate_nodes vertices.
[[nodiscard]] auto heat_plate(std::string name, const SimplexMesh& mesh,
                              const PlateMaterial& material, std::span<const PlatePort> ports)
    -> Result<Component>;

// The steady relation between the ports: flow into port i = sum over j of conductance[i][j] times
// the value at port j. `sheet` is conductivity times thickness. The matrix is that of the mesh
// refined once; change[i][j] is how far it moved from the mesh given, which estimates its error
// and is not a bound of it. A diagonal entry is not below the true one, apart from rounding, when
// the ports end at vertices of the mesh given. Ports: 2 to max_plate_ports.
struct PlateConductance {
    std::vector<std::string> ports;
    std::vector<std::vector<double>> conductance;
    std::vector<std::vector<double>> change;
    std::size_t vertices = 0;  // of the refined mesh
};
[[nodiscard]] auto plate_conductance(const SimplexMesh& mesh, double sheet,
                                     std::span<const PlatePort> ports)
    -> Result<PlateConductance>;

// The part with that relation: a pin per port in `domain` (thermal or electrical), with no
// variables inside however fine the mesh was. What enters at all ports together is exactly zero.
// loss is the power for an electrical part; a thermal one only passes heat on.
[[nodiscard]] auto plate_network(std::string name, const PlateConductance& plate, Domain domain)
    -> Result<Component>;

// The closed solution of the equations of heat_plate when the ports are held: port j raised by
// one degree at t = 0 from a plate at rest, the flow into the plate at port i is, for t > 0,
//     conductance[i][j] + sum over k of residues[j][i][k] exp(-rates[j][k] t).
// Any other drive follows by superposition. These are the modes of the mesh given, so of the
// part that heat_plate builds, not of the plate itself (see plate_step_error). Ports: 1 to
// max_plate_ports; domain_error and not_implemented as heat_plate.
struct PlateModes {
    std::vector<std::string> ports;
    std::vector<std::vector<double>> conductance;
    std::vector<std::vector<double>> rates;                  // by port raised
    std::vector<std::vector<std::vector<double>>> residues;  // [raised][port of the flow][k]
};
[[nodiscard]] auto plate_modes(const SimplexMesh& mesh, const PlateMaterial& material,
                               std::span<const PlatePort> ports) -> Result<PlateModes>;
// The flow into port i at time t after port j was raised. domain_error for a port that does not
// exist or a time that is not positive and finite.
[[nodiscard]] auto plate_step_flow(const PlateModes& modes, std::size_t i, std::size_t j, double t)
    -> Result<double>;

// What the mesh costs the transient. flow[n][i][j] is plate_step_flow at times[n] on the mesh
// refined once, and change[n][i][j] how far that is from the value on the mesh given: an
// estimate of the error of the latter, about three quarters of it where the mesh resolves the
// time, and not a bound. It says nothing about times not asked for. Early times, shorter than
// capacity h^2 / conductivity for cells of size h, are not resolved and the change shows it.
// Under a drive that varies, the flows into port i on the two meshes differ by at most the sum
// over j of the largest change[.][i][j] over all times times the total variation of the value at
// port j. domain_error for no times or one that is not positive and finite; not_implemented
// when 200 steps of the Lanczos process do not settle the refined values.
struct PlateStepError {
    std::vector<std::string> ports;
    std::vector<double> times;
    std::vector<std::vector<std::vector<double>>> flow;
    std::vector<std::vector<std::vector<double>>> change;
    std::size_t vertices = 0;  // of the refined mesh
};
[[nodiscard]] auto plate_step_error(const SimplexMesh& mesh, const PlateMaterial& material,
                                    std::span<const PlatePort> ports, std::span<const double> times)
    -> Result<PlateStepError>;

}  // namespace nimblecas::sim
