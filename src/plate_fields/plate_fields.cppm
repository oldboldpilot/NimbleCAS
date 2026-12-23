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

}  // namespace nimblecas::sim
