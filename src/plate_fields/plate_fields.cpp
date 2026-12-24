// @author Olumuyiwa Oluwasanmi

module nimblecas.plate_fields;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.simulation;
import nimblecas.sparse_solvers;
import nimblecas.stationary;
import nimblecas.finite_elements;
import nimblecas.eigensolve;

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
        return zip_results(owners(space, ports), conduction(space, sheet)).and_then(unpacked([&](const auto& owner, const auto& matrix) -> Result<Matrix> {
            Matrix out(ports.size(), std::vector<double>(ports.size(), 0.0));
            return try_for_each(std::views::iota(0UZ, ports.size()), [&](std::size_t j) -> Result<void> {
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
                return solve_elliptic(space, problem).transform([&](const auto& u) {
                    auto node = owner.begin();
                    for (const auto& row : matrix.rows) {
                        if (*node) {
                            double flow = 0.0;
                            for (const auto& entry : row) {
                                flow += entry.value * u.at(entry.column);
                            }
                            out.at(**node).at(j) += flow;
                        }
                        ++node;
                    }
                });
            }).and_then([&]() -> Result<Matrix> { return std::move(out); });
        }));
    });
}

using Reals = std::vector<double>;

auto dot(const Reals& a, const Reals& b) -> double {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.0);
}

// The modes that the start v excites in x' = -A x, A symmetric, by the Lanczos process with full
// reorthogonalization: e^(-At) v = sum of shapes[k] exp(-rates[k] t).
struct Decay {
    Reals rates;
    std::vector<Reals> shapes;
};

auto decay(const std::function<Reals(const Reals&)>& times_a, Reals v, std::size_t steps)
    -> Result<Decay> {
    const double size = std::sqrt(dot(v, v));
    if (!(size > 0.0) || steps == 0) {
        return Decay{};
    }
    std::ranges::for_each(v, [size](double& x) { x /= size; });
    std::vector<Reals> basis{std::move(v)};
    Reals diagonal;
    Reals off;
    double scale = 0.0;
    while (true) {
        Reals w = times_a(basis.back());
        diagonal.push_back(dot(w, basis.back()));
        scale = std::max(scale, std::sqrt(dot(w, w)));
        for (int pass = 0; pass < 2; ++pass) {
            for (const Reals& q : basis) {
                const double along = dot(w, q);
                std::ranges::transform(w, q, w.begin(),
                                       [along](double x, double y) { return x - along * y; });
            }
        }
        const double rest = std::sqrt(dot(w, w));
        if (basis.size() >= steps || !(rest > 1e-12 * scale)) {
            break;
        }
        off.push_back(rest);
        std::ranges::for_each(w, [rest](double& x) { x /= rest; });
        basis.push_back(std::move(w));
    }
    return divide_and_conquer(diagonal, off).transform([&](const EigenSpectrum& spectrum) {
        Decay out;
        for (const EigenPair& pair : spectrum.pairs) {
            out.rates.push_back(pair.value.real());
            const double weight = size * pair.vector.front().real();
            Reals shape(basis.front().size(), 0.0);
            auto part = pair.vector.begin();
            for (const Reals& q : basis) {
                const double amount = weight * (part++)->real();
                std::ranges::transform(shape, q, shape.begin(), [amount](double x, double y) {
                    return x + amount * y;
                });
            }
            out.shapes.push_back(std::move(shape));
        }
        return out;
    });
}

// The step responses of a mesh, with at most `steps` Lanczos vectors for each port.
auto modes_of(const SimplexMesh& mesh, const PlateMaterial& material,
              std::span<const PlatePort> ports, std::size_t steps) -> Result<PlateModes> {
    const double sheet = material.conductivity * material.thickness;
    const double storage = material.capacity * material.thickness;
    return make_space(mesh, 1).and_then([&](const FeSpace& space) -> Result<PlateModes> {
        return zip_results(owners(space, ports), conduction(space, sheet), assemble_mass(space, [storage](const FePoint&) { return storage; })).and_then(unpacked([&](const auto& owner, const auto& matrix, const auto& mass) -> Result<PlateModes> {
            return conductances(mesh, sheet, ports).and_then([&](const auto& steady) -> Result<PlateModes> {
                // The vertices that no port holds, and 1 / sqrt of their heat capacity.
                std::vector<std::size_t> inner;
                std::vector<std::optional<std::size_t>> at(space.nodes.size());
                Reals root;
                auto k = owner.begin();
                std::size_t node = 0;
                for (const auto& row : mass.rows) {
                    if (!*k) {
                        double capacity = 0.0;
                        for (const auto& entry : row) {
                            capacity += entry.value;
                        }
                        at.at(node) = inner.size();
                        inner.push_back(node);
                        root.push_back(1.0 / std::sqrt(capacity));
                    }
                    ++k;
                    ++node;
                }
                const auto times_a = [&](const Reals& x) {
                    Reals out;
                    auto scale = root.begin();
                    for (const std::size_t p : inner) {
                        double sum = 0.0;
                        for (const auto& entry : matrix.rows.at(p)) {
                            if (const auto& q = at.at(entry.column)) {
                                sum += entry.value * root.at(*q) * x.at(*q);
                            }
                        }
                        out.push_back(sum * *scale++);
                    }
                    return std::move(out);
                };
                // w[i]: how the scaled inner values flow into port i.
                std::vector<Reals> w(ports.size(), Reals(inner.size(), 0.0));
                auto held = owner.begin();
                for (const auto& row : matrix.rows) {
                    if (*held) {
                        for (const auto& entry : row) {
                            if (const auto& q = at.at(entry.column)) {
                                w.at(**held).at(*q) += entry.value * root.at(*q);
                            }
                        }
                    }
                    ++held;
                }
                PlateModes out;
                out.conductance = steady;
                return try_for_each(std::views::iota(0UZ, ports.size()), [&](std::size_t j) -> Result<void> {
                    out.ports.push_back(ports.subspan(j).front().name);
                    // The start less the steady state: minus the steady values, which solve
                    // K inner = -(the couplings to port j).
                    const EllipticProblem problem{
                        .diffusion = [sheet](const FePoint&) { return sheet; },
                        .velocity = {},
                        .reaction = {},
                        .source = {},
                        .dirichlet = [&ports, j](const FePoint& x) -> std::optional<double> {
                            std::size_t n = 0;
                            for (const auto& port : ports) {
                                if (port.holds(x)) {
                                    return n == j ? 1.0 : 0.0;
                                }
                                ++n;
                            }
                            return std::nullopt;
                        },
                        .robin = {},
                        .flux = {},
                    };
                    return solve_elliptic(space, problem).and_then([&](const auto& u) -> Result<void> {
                        Reals v;
                        auto scale = root.begin();
                        for (const std::size_t p : inner) {
                            v.push_back(-u.at(p) / *scale++);
                        }
                        return decay(times_a, std::move(v), std::min(steps, inner.size())).transform([&](const auto& modes) {
                            out.rates.push_back(modes.rates);
                            auto& of_port = out.residues.emplace_back();
                            for (const Reals& into : w) {
                                auto& residues = of_port.emplace_back();
                                for (const Reals& shape : modes.shapes) {
                                    residues.push_back(dot(into, shape));
                                }
                            }
                        });
                    });
                }).and_then([&]() -> Result<PlateModes> { return std::move(out); });
            });
        }));
    });
}

auto fits(const SimplexMesh& mesh, const PlateMaterial& material) -> Result<void> {
    if (mesh.dimension != 2 || !positive(material.conductivity) || !positive(material.capacity) ||
        !positive(material.thickness)) {
        return refuse<void>();
    }
    if (mesh.vertices.size() > max_plate_nodes) {
        return refuse<void>(MathError::not_implemented);
    }
    return {};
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
        return zip_results(owners(space, ports), conduction(space, sheet), assemble_mass(space, [storage](const FePoint&) { return storage; })).and_then(unpacked([&](const auto& owner, const auto& matrix, const auto& mass) -> Result<Component> {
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
            for (const auto& k : owner) {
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
            auto k = owner.begin();
            auto masses = mass.rows.begin();
            for (const auto& row : matrix.rows) {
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
            return std::move(c);
        }));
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

auto plate_modes(const SimplexMesh& mesh, const PlateMaterial& material,
                 std::span<const PlatePort> ports) -> Result<PlateModes> {
    return fits(mesh, material).and_then(
        [&] { return modes_of(mesh, material, ports, max_plate_nodes); });
}

auto plate_step_flow(const PlateModes& modes, std::size_t i, std::size_t j, double t)
    -> Result<double> {
    if (j >= modes.rates.size() || j >= modes.residues.size() || j >= modes.ports.size() ||
        i >= modes.residues.at(j).size() || i >= modes.conductance.size() ||
        j >= modes.conductance.at(i).size() ||
        modes.residues.at(j).at(i).size() != modes.rates.at(j).size() || !positive(t)) {
        return refuse<double>();
    }
    double out = modes.conductance.at(i).at(j);
    auto residue = modes.residues.at(j).at(i).begin();
    for (const double rate : modes.rates.at(j)) {
        out += *residue++ * std::exp(-rate * t);
    }
    return out;
}

auto plate_step_error(const SimplexMesh& mesh, const PlateMaterial& material,
                      std::span<const PlatePort> ports, std::span<const double> times)
    -> Result<PlateStepError> {
    if (times.empty() || !std::ranges::all_of(times, positive)) {
        return refuse<PlateStepError>();
    }
    return plate_modes(mesh, material, ports).and_then([&](const auto& coarse) -> Result<PlateStepError> {
        return refine_mesh(mesh).and_then([&](const auto& finer) -> Result<PlateStepError> {
            constexpr std::size_t steps = 200;
            const auto fine = modes_of(finer.mesh, material, ports, steps);
            // Where the process was cut short, a shorter one has to give the same.
            std::size_t held = 0;
            for (const auto& vertex : finer.mesh.vertices) {
                held += std::ranges::any_of(ports, [&](const PlatePort& p) { return p.holds(vertex); })
                            ? 1U
                            : 0U;
            }
            const bool cut = finer.mesh.vertices.size() > steps + held;
            const auto check = cut ? modes_of(finer.mesh, material, ports, steps - 30) : fine;
            return zip_results(fine, check).and_then(unpacked([&](const auto& fine, const auto& check) -> Result<PlateStepError> {
                PlateStepError out{.ports = fine.ports,
                                   .times = {times.begin(), times.end()},
                                   .flow = {},
                                   .change = {},
                                   .vertices = finer.mesh.vertices.size()};
                double scale = 0.0;
                for (const auto& row : fine.conductance) {
                    for (const double g : row) {
                        scale = std::max(scale, std::abs(g));
                    }
                }
                bool settled = true;
                for (const double t : times) {
                    auto& flow = out.flow.emplace_back();
                    auto& change = out.change.emplace_back();
                    for (std::size_t i = 0; i < ports.size(); ++i) {
                        auto& values = flow.emplace_back();
                        auto& moved = change.emplace_back();
                        for (std::size_t j = 0; j < ports.size(); ++j) {
                            const auto f = plate_step_flow(fine, i, j, t);
                            const auto g = plate_step_flow(check, i, j, t);
                            const auto c = plate_step_flow(coarse, i, j, t);
                            if (!f || !g || !c) {
                                return refuse<PlateStepError>();
                            }
                            settled = settled && std::abs(*f - *g) <= 1e-6 * (scale + std::abs(*f));
                            values.push_back(*f);
                            moved.push_back(std::abs(*f - *c));
                        }
                    }
                }
                if (!settled) {
                    return refuse<PlateStepError>(MathError::not_implemented);
                }
                return std::move(out);
            }));
        });
    });
}

}  // namespace nimblecas::sim
