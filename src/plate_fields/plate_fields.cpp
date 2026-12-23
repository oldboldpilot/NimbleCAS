// @author Olumuyiwa Oluwasanmi

module nimblecas.plate_fields;

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.sparse_solvers;
import nimblecas.stationary;
import nimblecas.finite_elements;

namespace nimblecas::sim {
namespace {

auto num(double v) -> Expr { return Expr::real(v); }
auto minus(const Expr& a, const Expr& b) -> Expr { return a.add(Expr::integer(-1).mul(b)); }

template <class T>
auto refuse(MathError code = MathError::domain_error) -> Result<T> {
    return make_error<T>(code);
}

auto positive(double v) -> bool { return v > 0.0 && std::isfinite(v); }

// The port of each vertex, or nothing.
using Owners = std::vector<std::optional<std::size_t>>;

auto owners(const FeSpace& space, std::span<const PlatePort> ports) -> Result<Owners> {
    std::set<std::string> names;
    for (const auto& port : ports) {
        if (port.name.empty() || !port.holds || !names.insert(port.name).second) {
            return refuse<Owners>();
        }
    }
    Owners out(space.nodes.size());
    std::vector<std::size_t> held(ports.size(), 0);
    for (const std::size_t node : space.boundary_nodes) {
        std::size_t k = 0;
        for (const auto& port : ports) {
            if (port.holds(space.nodes.at(node))) {
                if (out.at(node)) {
                    return refuse<Owners>();
                }
                out.at(node) = k;
                ++held.at(k);
            }
            ++k;
        }
    }
    if (ports.empty() || ports.size() > max_plate_ports || std::ranges::contains(held, 0U)) {
        return refuse<Owners>();
    }
    return out;
}

// The conduction matrix of a mesh: what leaves each vertex per value at each vertex.
auto conduction(const FeSpace& space, double sheet) -> Result<SparseRows> {
    const EllipticProblem problem{
        .diffusion = [sheet](const FePoint&) { return sheet; },
        .velocity = {},
        .reaction = {},
        .source = {},
        .dirichlet = {},
        .robin = {},
        .flux = {},
    };
    return assemble_elliptic(space, problem).transform([](FeSystem system) {
        return std::move(system.matrix);
    });
}

auto conductances(const SimplexMesh& mesh, double sheet, std::span<const PlatePort> ports)
    -> Result<std::vector<std::vector<double>>> {
    using Matrix = std::vector<std::vector<double>>;
    return make_space(mesh, 1).and_then([&](const FeSpace& space) -> Result<Matrix> {
        const auto owner = owners(space, ports);
        const auto matrix = conduction(space, sheet);
        if (!owner || !matrix) {
            return std::unexpected(!owner ? owner.error() : matrix.error());
        }
        Matrix out(ports.size(), std::vector<double>(ports.size(), 0.0));
        for (std::size_t j = 0; j < ports.size(); ++j) {
            // Port j at 1, the others at 0.
            const EllipticProblem problem{
                .diffusion = [sheet](const FePoint&) { return sheet; },
                .velocity = {},
                .reaction = {},
                .source = {},
                .dirichlet = [&ports, j](const FePoint& x) -> std::optional<double> {
                    std::size_t k = 0;
                    for (const auto& port : ports) {
                        if (port.holds(x)) {
                            return k == j ? 1.0 : 0.0;
                        }
                        ++k;
                    }
                    return std::nullopt;
                },
                .robin = {},
                .flux = {},
            };
            const auto u = solve_elliptic(space, problem);
            if (!u) {
                return std::unexpected(u.error());
            }
            auto node = owner->begin();
            for (const auto& row : matrix->rows) {
                if (*node) {
                    double flow = 0.0;
                    for (const auto& entry : row) {
                        flow += entry.value * u->at(entry.column);
                    }
                    out.at(**node).at(j) += flow;
                }
                ++node;
            }
        }
        return out;
    });
}

}  // namespace

auto heat_plate(std::string name, const SimplexMesh& mesh, const PlateMaterial& material,
                std::span<const PlatePort> ports) -> Result<Component> {
    if (mesh.dimension != 2 || !positive(material.conductivity) || !positive(material.capacity) ||
        !positive(material.thickness) || !std::isfinite(material.temperature)) {
        return refuse<Component>();
    }
    if (mesh.vertices.size() > max_plate_nodes) {
        return refuse<Component>(MathError::not_implemented);
    }
    return make_space(mesh, 1).and_then([&](const FeSpace& space) -> Result<Component> {
        const double sheet = material.conductivity * material.thickness;
        const double storage = material.capacity * material.thickness;
        const auto owner = owners(space, ports);
        const auto matrix = conduction(space, sheet);
        const auto mass = assemble_mass(space, [storage](const FePoint&) { return storage; });
        if (!owner || !matrix || !mass) {
            return std::unexpected(!owner ? owner.error()
                                          : (!matrix ? matrix.error() : mass.error()));
        }
        Component c;
        c.name = std::move(name);
        const auto declare = [&c](const std::string& variable) {
            c.variables.push_back(variable);
            return Expr::symbol(variable);
        };
        // The value at each vertex: a port's temperature, or a variable of its own.
        std::vector<Expr> value;
        std::vector<Expr> held;
        std::vector<Expr> flow;
        for (const auto& port : ports) {
            held.push_back(declare(port.name + "_x"));
            flow.push_back(declare(port.name + "_f"));
            c.pins.push_back({port.name, Domain::thermal, port.name + "_x", port.name + "_f"});
            c.initial.emplace_back(port.name + "_x", material.temperature);
        }
        std::size_t i = 0;
        for (const auto& k : *owner) {
            if (k) {
                value.push_back(held.at(*k));
            } else {
                const auto own = "T" + std::to_string(i);
                value.push_back(declare(own));
                c.initial.emplace_back(own, material.temperature);
            }
            ++i;
        }
        std::vector<std::vector<Expr>> balance(ports.size());
        std::vector<Expr> stored;
        auto own = value.begin();
        auto k = owner->begin();
        auto masses = mass->rows.begin();
        for (const auto& row : matrix->rows) {
            double capacity = 0.0;
            for (const auto& entry : *masses++) {
                capacity += entry.value;
            }
            std::vector<Expr> terms{num(capacity).mul(der(*own))};
            for (const auto& entry : row) {
                terms.push_back(num(entry.value).mul(value.at(entry.column)));
            }
            stored.push_back(num(capacity).mul(*own));
            if (*k) {
                balance.at(**k).push_back(Expr::sum(std::move(terms)));
            } else {
                c.equations.push_back(Expr::sum(std::move(terms)));
            }
            ++own;
            ++k;
        }
        auto through = flow.begin();
        for (auto& terms : balance) {
            c.equations.push_back(minus(Expr::sum(std::move(terms)), *through++));
        }
        c.stored = Expr::sum(std::move(stored));
        return c;
    });
}

auto plate_conductance(const SimplexMesh& mesh, double sheet, std::span<const PlatePort> ports)
    -> Result<PlateConductance> {
    if (mesh.dimension != 2 || !positive(sheet) || ports.size() < 2) {
        return refuse<PlateConductance>();
    }
    return conductances(mesh, sheet, ports).and_then([&](const auto& coarse) {
        return refine_mesh(mesh).and_then([&](const RefinedMesh& finer) {
            return conductances(finer.mesh, sheet, ports).transform([&](auto fine) {
                PlateConductance out;
                for (const auto& port : ports) {
                    out.ports.push_back(port.name);
                }
                auto before = coarse.begin();
                for (const auto& row : fine) {
                    auto& change = out.change.emplace_back();
                    std::ranges::transform(row, *before++, std::back_inserter(change),
                                           [](double a, double b) { return std::abs(a - b); });
                }
                out.conductance = std::move(fine);
                out.vertices = finer.mesh.vertices.size();
                return out;
            });
        });
    });
}

auto plate_network(std::string name, const PlateConductance& plate, Domain domain)
    -> Result<Component> {
    const std::size_t n = plate.ports.size();
    if ((domain != Domain::thermal && domain != Domain::electrical) || n < 2 ||
        n > max_plate_ports || plate.conductance.size() != n ||
        std::set<std::string>(plate.ports.begin(), plate.ports.end()).size() != n ||
        !std::ranges::all_of(plate.conductance, [n](const auto& row) {
            return row.size() == n &&
                   std::ranges::all_of(row, [](double v) { return std::isfinite(v); });
        })) {
        return refuse<Component>();
    }
    Component c;
    c.name = std::move(name);
    std::vector<Expr> across;
    for (const auto& port : plate.ports) {
        c.variables.push_back(port + "_x");
        c.variables.push_back(port + "_f");
        c.pins.push_back({port, domain, port + "_x", port + "_f"});
        across.push_back(Expr::symbol(port + "_x"));
    }
    std::vector<Expr> power;
    auto row = plate.conductance.begin();
    auto here = across.begin();
    std::size_t i = 0;
    for (const auto& port : plate.ports) {
        const auto flow = Expr::symbol(port + "_f");
        std::vector<Expr> terms{flow};
        std::size_t j = 0;
        auto there = across.begin();
        for (const double g : *row) {
            // The mean of the two, so that the relation is reciprocal and passes everything on.
            if (j != i) {
                const double mutual = 0.5 * (g + plate.conductance.at(j).at(i));
                terms.push_back(num(mutual).mul(minus(*here, *there)));
            }
            ++there;
            ++j;
        }
        c.equations.push_back(Expr::sum(std::move(terms)));
        power.push_back(here->mul(flow));
        ++row;
        ++here;
        ++i;
    }
    if (domain == Domain::electrical) {
        c.loss = Expr::sum(std::move(power));
    }
    return c;
}

}  // namespace nimblecas::sim
