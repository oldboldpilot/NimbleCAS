// One velocity for both, so that the interface needs no conditions of its own, and the theta method in time.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fluid_structure;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.stationary;
import nimblecas.sparse_solvers;
import nimblecas.finite_elements;

namespace nimblecas {
namespace {

using Vector = std::vector<double>;
using Entries = std::vector<MatrixEntry>;
using Held = std::vector<std::optional<double>>;

[[nodiscard]] auto refused() -> std::unexpected<MathError> { return std::unexpected(MathError::domain_error); }
[[nodiscard]] auto finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}
[[nodiscard]] auto dot(std::span<const double> a, std::span<const double> b) -> double { return std::inner_product(a.begin(), a.end(), b.begin(), 0.0); }
// a + s b
[[nodiscard]] auto plus(Vector a, double s, const Vector& b) -> Vector {
    std::ranges::transform(a, b, a.begin(), [s](double x, double y) { return x + s * y; });
    return a;
}
[[nodiscard]] auto scaled(double s, Vector a) -> Vector {
    std::ranges::for_each(a, [s](double& v) { v *= s; });
    return a;
}
[[nodiscard]] auto good(const FluidStructureProblem& p, const TimeStepping& t, std::size_t d) -> bool {
    return finite(std::array{p.fluid_density, p.viscosity, p.body_density, p.lame_lambda, p.lame_mu, t.start, t.end}) && p.fluid_density > 0.0 && p.viscosity > 0.0 && p.body_density > 0.0 &&
           p.lame_mu > 0.0 && static_cast<double>(d) * p.lame_lambda + 2.0 * p.lame_mu > 0.0 && t.end > t.start && t.steps > 0 && t.steps <= 1'000'000 && t.theta >= 0.5 && t.theta <= 1.0;
}

// What belongs to the body, and the numbers of the unknown pressures at the vertices of the fluid.
struct Regions {
    std::vector<bool> body_cell;
    std::vector<bool> body_node;
    std::vector<std::optional<std::size_t>> pressure;
    std::size_t pressures = 0;
};
[[nodiscard]] auto regions_of(const FeSpace& space, const FluidStructureProblem& problem) -> Regions {
    Regions out{.body_cell = {}, .body_node = std::vector<bool>(space.nodes.size(), false), .pressure = std::vector<std::optional<std::size_t>>(space.mesh.vertices.size()), .pressures = 0};
    const std::size_t corners = space.mesh.dimension + 1;
    for (std::size_t c = 0; c < space.mesh.cells.size(); ++c) {
        FePoint middle{};
        for (const std::size_t v : space.mesh.cells[c] | std::views::take(corners)) {
            std::ranges::transform(middle, space.mesh.vertices[v], middle.begin(), [&](double a, double b) { return a + b / static_cast<double>(corners); });
        }
        const bool body = problem.body && problem.body(middle);
        out.body_cell.push_back(body);
        for (const std::size_t node : space.cell_nodes[c]) {
            out.body_node[node] = out.body_node[node] || body;
        }
        for (const std::size_t v : space.mesh.cells[c] | std::views::take(body ? 0 : corners)) {
            if (!out.pressure[v]) {
                out.pressure[v] = out.pressures++;
            }
        }
    }
    return out;
}

// Mass, viscosity and stiffness for the velocities, and the integral of q div v by rows of the pressure.
struct Parts {
    SparseRows mass;
    SparseRows viscosity;
    SparseRows stiffness;
    SparseRows divergence;
};

class Assembly {
public:
    Assembly(const FeSpace& space, const FluidStructureProblem& problem, const Regions& regions) : space_(space), problem_(problem), regions_(regions), d_(space.mesh.dimension), n_(space.nodes.size()) {}

    [[nodiscard]] auto parts() const -> Result<Parts> {
        Entries mass;
        Entries viscosity;
        Entries stiffness;
        Entries divergence;
        return try_for_each(std::views::iota(std::size_t{0}, space_.mesh.cells.size()), [&](std::size_t c) {
            // Degree 4 for the mass.
            return cell_points(space_, c, 3).transform([&](const std::vector<FePointValues>& points) {
                const bool body = regions_.body_cell[c];
                const double density = body ? problem_.body_density : problem_.fluid_density;
                const double mu = body ? problem_.lame_mu : problem_.viscosity;
                const double lambda = body ? problem_.lame_lambda : 0.0;
                const auto& nodes = space_.cell_nodes[c];
                for (std::size_t i = 0; i < nodes.size(); ++i) {
                    for (std::size_t j = 0; j < nodes.size(); ++j) {
                        double both = 0.0;
                        std::array<std::array<double, 3>, 3> stiff{};
                        for (const FePointValues& p : points) {
                            const FePoint& gi = p.slopes[i];
                            const FePoint& gj = p.slopes[j];
                            const double along = dot(gi, gj);
                            both += p.weight * p.values[i] * p.values[j];
                            for (std::size_t a = 0; a < d_; ++a) {
                                for (std::size_t b = 0; b < d_; ++b) {
                                    stiff[a][b] += p.weight * (lambda * gi[a] * gj[b] + mu * gi[b] * gj[a] + (a == b ? mu * along : 0.0));
                                }
                            }
                        }
                        for (std::size_t a = 0; a < d_; ++a) {
                            mass.push_back({.row = place(nodes[i], a), .column = place(nodes[j], a), .value = density * both});
                            for (std::size_t b = 0; b < d_; ++b) {
                                (body ? stiffness : viscosity).push_back({.row = place(nodes[i], a), .column = place(nodes[j], b), .value = stiff[a][b]});
                            }
                        }
                    }
                }
                for (std::size_t k = 0; !body && k <= d_; ++k) {
                    const std::size_t v = space_.mesh.cells[c].at(k);
                    for (std::size_t j = 0; j < nodes.size(); ++j) {
                        FePoint sum{};
                        for (const FePointValues& p : points) {
                            const double value = corner_value(p, k);
                            for (std::size_t a = 0; a < d_; ++a) {
                                sum[a] += p.weight * value * p.slopes[j][a];
                            }
                        }
                        for (std::size_t a = 0; a < d_; ++a) {
                            divergence.push_back({.row = regions_.pressure[v].value_or(0), .column = place(nodes[j], a), .value = sum[a]});
                        }
                    }
                }
            });
        }).and_then([&] {
            const std::size_t size = d_ * n_;
            return zip_results(assemble_rows(size, size, mass), assemble_rows(size, size, viscosity), assemble_rows(size, size, stiffness), assemble_rows(regions_.pressures, size, divergence));
        }).transform(unpacked([](SparseRows a, SparseRows b, SparseRows c, SparseRows d) { return Parts{.mass = std::move(a), .viscosity = std::move(b), .stiffness = std::move(c), .divergence = std::move(d)}; }));
    }

    // The forces and tractions at a time.
    [[nodiscard]] auto loads(double t) const -> Result<Vector> {
        Vector out(d_ * n_, 0.0);
        const auto gather = [&](std::size_t cell, const std::vector<FePointValues>& points, const auto& pull) {
            for (const FePointValues& p : points) {
                const FePoint f = pull(p.place, t);
                for (std::size_t i = 0; i < p.values.size(); ++i) {
                    for (std::size_t a = 0; a < d_; ++a) {
                        out[place(space_.cell_nodes[cell][i], a)] += p.weight * f[a] * p.values[i];
                    }
                }
            }
        };
        return try_for_each(std::views::iota(std::size_t{0}, problem_.force ? space_.mesh.cells.size() : 0), [&](std::size_t c) {
            return cell_points(space_, c, 4).transform([&](const auto& points) { gather(c, points, problem_.force); });
        }).and_then([&] {
            return try_for_each(std::views::iota(std::size_t{0}, problem_.traction ? space_.boundary.size() : 0), [&](std::size_t f) {
                return facet_points(space_, f, 4).transform([&](const auto& points) { gather(space_.boundary[f].cell, points, problem_.traction); });
            });
        }).and_then([&]() -> Result<Vector> { return finite(out) ? Result<Vector>{std::move(out)} : refused(); });
    }
    [[nodiscard]] auto held(double t) const -> Result<Held> {
        Held out(d_ * n_);
        for (const std::size_t i : space_.boundary_nodes) {
            if (const auto g = problem_.velocity ? problem_.velocity(space_.nodes[i], t) : std::nullopt) {
                if (!finite(*g)) {
                    return refused();
                }
                for (std::size_t a = 0; a < d_; ++a) {
                    out[place(i, a)] = g->at(a);
                }
            }
        }
        return out;
    }

    [[nodiscard]] auto place(std::size_t node, std::size_t axis) const -> std::size_t { return d_ * node + axis; }

private:
    // The linear function of corner k: phi_k + (sum of the functions of the middles of its edges) / 2.
    [[nodiscard]] auto corner_value(const FePointValues& p, std::size_t k) const -> double {
        double out = p.values[k];
        std::size_t next = d_ + 1;
        for (std::size_t i = 0; i <= d_; ++i) {
            for (std::size_t j = i + 1; j <= d_; ++j, ++next) {
                out += i == k || j == k ? 0.5 * p.values[next] : 0.0;
            }
        }
        return out;
    }

    const FeSpace& space_;
    const FluidStructureProblem& problem_;
    const Regions& regions_;
    std::size_t d_;
    std::size_t n_;
};

auto add(Entries& to, double factor, const SparseRows& what, std::size_t row, std::size_t column, bool turned) -> void {
    for (std::size_t i = 0; i < what.rows.size(); ++i) {
        for (const auto& e : what.rows[i]) {
            to.push_back(turned ? MatrixEntry{.row = row + e.column, .column = column + i, .value = factor * e.value} : MatrixEntry{.row = row + i, .column = column + e.column, .value = factor * e.value});
        }
    }
}

struct Situation {
    Vector v;
    Vector u;
    Vector p;
    Vector load;
    Held held;
};

class March {
public:
    March(Parts parts, const TimeStepping& time) : parts_(std::move(parts)), theta_(time.theta), dt_((time.end - time.start) / static_cast<double>(time.steps)), size_(parts_.mass.rows.size()) {}

    // For the velocity between the ends of a step, theta v1 + (1 - theta) v0, and the pressure.
    [[nodiscard]] auto prepare(const Held& held) -> Result<void> {
        Entries entries;
        add(entries, 1.0 / (theta_ * dt_), parts_.mass, 0, 0, false);
        add(entries, 1.0, parts_.viscosity, 0, 0, false);
        add(entries, theta_ * dt_, parts_.stiffness, 0, 0, false);
        add(entries, -1.0, parts_.divergence, 0, size_, true);
        add(entries, 1.0, parts_.divergence, size_, 0, false);
        std::erase_if(entries, [&](const MatrixEntry& e) { return e.row < size_ && held[e.row].has_value(); });
        for (std::size_t i = 0; i < size_; ++i) {
            if (held[i]) {
                entries.push_back({.row = i, .column = i, .value = 1.0});
            }
        }
        // One constant pressure more does nothing where no free velocity changes the volume of the fluid.
        Vector volume(size_, 0.0);
        double most = 0.0;
        for (const auto& row : parts_.divergence.rows) {
            for (const auto& e : row) {
                volume[e.column] += e.value;
                most = std::max(most, std::abs(e.value));
            }
        }
        bool open = parts_.divergence.rows.empty();
        for (std::size_t i = 0; i < size_; ++i) {
            open = open || (!held[i] && std::abs(volume[i]) > 1e-10 * most);
        }
        if (!open) {
            return refused();
        }
        const std::size_t all = size_ + parts_.divergence.rows.size();
        return assemble_rows(all, all, entries).and_then([](const SparseRows& a) { return SparseLu::factorize(a); }).transform([&](SparseLu lu) { lu_ = std::move(lu); });
    }

    struct Account {
        double supplied = 0.0;
        double dissipated = 0.0;
    };
    struct Step {
        Situation to;
        Account account;
    };
    // `to` comes with its loads and held values.
    [[nodiscard]] auto step(const Situation& from, Situation to) const -> Result<Step> {
        return zip_results(apply_rows(parts_.mass, from.v), apply_rows(parts_.stiffness, from.u)).and_then(unpacked([&](const Vector& momentum, const Vector& pull) {
            Vector right = plus(scaled(theta_, to.load), 1.0 - theta_, from.load);
            right = plus(plus(std::move(right), 1.0 / (theta_ * dt_), momentum), -1.0, pull);
            for (std::size_t i = 0; i < size_; ++i) {
                right[i] = to.held[i].transform([&](double g) { return theta_ * g + (1.0 - theta_) * from.held[i].value_or(g); }).value_or(right[i]);
            }
            right.resize(size_ + parts_.divergence.rows.size(), 0.0);
            return lu_->solve(right);
        })).and_then([&](const Vector& z) {
            const auto middle = std::next(z.begin(), static_cast<std::ptrdiff_t>(size_));
            const Vector between(z.begin(), middle);
            to.p.assign(middle, z.end());
            to.v = plus(scaled(1.0 / theta_, between), (theta_ - 1.0) / theta_, from.v);
            to.u = plus(from.u, dt_, between);
            // The force of the loads and of what holds the velocity: all of the momentum equation but the loads.
            const Vector half = plus(from.u, theta_ * dt_, between);
            return zip_results(apply_rows(parts_.mass, plus(to.v, -1.0, from.v)), apply_rows(parts_.viscosity, between), apply_rows(parts_.stiffness, half), apply_rows(parts_.divergence, between))
                .transform(unpacked([&](const Vector& change, const Vector& drag, const Vector& pull, const Vector& swelling) {
                    const double lost = dt_ * dot(between, drag);
                    const Account account{.supplied = dot(between, change) + lost + dt_ * dot(between, pull) - dt_ * dot(to.p, swelling), .dissipated = lost};
                    return Step{.to = std::move(to), .account = account};
                }));
        });
    }
    [[nodiscard]] auto energy(const Situation& s) const -> Result<double> {
        return zip_results(apply_rows(parts_.mass, s.v), apply_rows(parts_.stiffness, s.u)).transform(unpacked([&](const Vector& a, const Vector& b) { return 0.5 * dot(s.v, a) + 0.5 * dot(s.u, b); }));
    }

private:
    Parts parts_;
    double theta_;
    double dt_;
    std::size_t size_;
    std::optional<SparseLu> lu_;
};

[[nodiscard]] auto by_unknowns(const FeSpace& space, const FeVector& f) -> Vector {
    Vector out;
    for (const FePoint& x : space.nodes) {
        const FePoint v = f ? f(x) : FePoint{};
        out.append_range(v | std::views::take(space.mesh.dimension));
    }
    return out;
}

}  // namespace

auto solve_fluid_structure(const SimplexMesh& mesh, const FluidStructureProblem& problem, const TimeStepping& time) -> Result<FluidStructureFlow> {
    const std::size_t d = mesh.dimension;
    if (!good(problem, time, d)) {
        return refused();
    }
    return make_space(mesh, 2).and_then([&](const FeSpace& space) -> Result<FluidStructureFlow> {
        const Regions regions = regions_of(space, problem);
        if (d * space.nodes.size() + regions.pressures > 60'000) {
            return std::unexpected(MathError::not_implemented);
        }
        const Assembly assembly(space, problem, regions);
        const auto known = [&](double t) {
            return zip_results(assembly.loads(t), assembly.held(t)).transform(unpacked([](Vector load, Held held) { return Situation{.v = {}, .u = {}, .p = {}, .load = std::move(load), .held = std::move(held)}; }));
        };
        FluidStructureFlow out{.space = space, .states = {}};
        March::Account sum;
        const auto record = [&](const Situation& s, double t, double energy) {
            FluidStructureState now{.time = t, .velocity = std::vector<FePoint>(space.nodes.size()), .displacement = std::vector<FePoint>(space.nodes.size()), .pressure = {}, .energy = energy, .supplied = sum.supplied, .dissipated = sum.dissipated};
            for (std::size_t i = 0; i < space.nodes.size(); ++i) {
                for (std::size_t a = 0; a < d; ++a) {
                    now.velocity[i][a] = s.v[assembly.place(i, a)];
                    now.displacement[i][a] = regions.body_node[i] ? s.u[assembly.place(i, a)] : 0.0;
                }
            }
            for (const auto& number : regions.pressure | std::views::take(s.p.empty() ? 0 : regions.pressure.size())) {
                now.pressure.push_back(number.transform([&](std::size_t k) { return s.p[k]; }).value_or(0.0));
            }
            out.states.push_back(std::move(now));
        };
        return zip_results(assembly.parts(), known(time.start)).and_then(unpacked([&](Parts parts, Situation start) -> Result<FluidStructureFlow> {
            start.v = by_unknowns(space, problem.first_velocity);
            start.u = by_unknowns(space, problem.first_displacement);
            if (!finite(start.v) || !finite(start.u)) {
                return refused();
            }
            for (std::size_t i = 0; i < start.v.size(); ++i) {
                start.v[i] = start.held[i].value_or(start.v[i]);
            }
            March march(std::move(parts), time);
            return march.prepare(start.held).and_then([&] { return march.energy(start); }).and_then([&](double first) {
                record(start, time.start, first);
                return try_fold(std::views::iota(std::size_t{0}, time.steps), std::move(start), [&](const Situation& now, std::size_t k) {
                    const double t = std::lerp(time.start, time.end, static_cast<double>(k + 1) / static_cast<double>(time.steps));
                    return known(t).and_then([&](Situation next) -> Result<March::Step> {
                        const bool same = std::ranges::equal(next.held, now.held, [](const auto& a, const auto& b) { return a.has_value() == b.has_value(); });
                        return same ? march.step(now, std::move(next)) : refused();
                    }).and_then([&](March::Step done) {
                        return march.energy(done.to).transform([&](double energy) {
                            sum.supplied += done.account.supplied;
                            sum.dissipated += done.account.dissipated;
                            record(done.to, t, energy);
                            return std::move(done.to);
                        });
                    });
                });
            }).and_then([&](const Situation& last) -> Result<FluidStructureFlow> { return finite(last.v) && finite(last.u) ? Result<FluidStructureFlow>{std::move(out)} : std::unexpected(MathError::overflow); });
        }));
    });
}

}  // namespace nimblecas
