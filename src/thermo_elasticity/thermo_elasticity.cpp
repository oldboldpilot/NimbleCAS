// One factorized system for displacement and temperature together, and the theta method in time.
// @author Olumuyiwa Oluwasanmi

module nimblecas.thermo_elasticity;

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
[[nodiscard]] auto good(const ThermoElasticMaterial& m, std::size_t d) -> bool {
    return finite(std::array{m.lame_lambda, m.lame_mu, m.expansion, m.conductivity, m.capacity, m.reference, m.density}) && m.lame_mu > 0.0 &&
           static_cast<double>(d) * m.lame_lambda + 2.0 * m.lame_mu > 0.0 && m.conductivity >= 0.0 && m.capacity > 0.0 && m.reference > 0.0 && m.density >= 0.0;
}
[[nodiscard]] auto coupling_of(const ThermoElasticMaterial& m) -> double { return (3.0 * m.lame_lambda + 2.0 * m.lame_mu) * m.expansion; }

// The matrices of the parts: stiffness and mass for the displacement, the integral of beta w div v as `pull` (rows of the
// displacement, columns of the temperature), and conduction and capacity.
struct Parts {
    SparseRows stiffness;
    SparseRows mass;
    SparseRows pull;
    SparseRows push;  // the transpose
    SparseRows conduction;
    SparseRows capacity;
};

struct Loads {
    Vector force;
    Vector heat;
};

class Assembly {
public:
    Assembly(const FeSpace& space, const ThermoElasticProblem& problem) : space_(space), problem_(problem), d_(space.mesh.dimension), n_(space.nodes.size()) {}

    [[nodiscard]] auto parts() const -> Result<Parts> {
        const ThermoElasticMaterial& m = problem_.material;
        const double beta = coupling_of(m);
        Entries stiffness;
        Entries mass;
        Entries pull;
        Entries conduction;
        Entries capacity;
        return try_for_each(std::views::iota(std::size_t{0}, space_.mesh.cells.size()), [&](std::size_t c) {
            return cell_points(space_, c, space_.degree + 1).transform([&](const std::vector<FePointValues>& points) {
                const auto& nodes = space_.cell_nodes[c];
                const std::size_t k = nodes.size();
                for (std::size_t i = 0; i < k; ++i) {
                    for (std::size_t j = 0; j < k; ++j) {
                        std::array<std::array<double, 3>, 3> stiff{};
                        std::array<double, 3> drag{};
                        double both = 0.0;
                        double flow = 0.0;
                        for (const FePointValues& p : points) {
                            const FePoint& gi = p.slopes[i];
                            const FePoint& gj = p.slopes[j];
                            const double along = dot(gi, gj);
                            both += p.weight * p.values[i] * p.values[j];
                            flow += p.weight * along;
                            for (std::size_t a = 0; a < d_; ++a) {
                                drag[a] += p.weight * gi[a] * p.values[j];
                                for (std::size_t b = 0; b < d_; ++b) {
                                    stiff[a][b] += p.weight * (m.lame_lambda * gi[a] * gj[b] + m.lame_mu * gi[b] * gj[a] + (a == b ? m.lame_mu * along : 0.0));
                                }
                            }
                        }
                        for (std::size_t a = 0; a < d_; ++a) {
                            const std::size_t row = place(nodes[i], a);
                            pull.push_back({.row = row, .column = nodes[j], .value = beta * drag[a]});
                            mass.push_back({.row = row, .column = place(nodes[j], a), .value = m.density * both});
                            for (std::size_t b = 0; b < d_; ++b) {
                                stiffness.push_back({.row = row, .column = place(nodes[j], b), .value = stiff[a][b]});
                            }
                        }
                        conduction.push_back({.row = nodes[i], .column = nodes[j], .value = m.conductivity * flow});
                        capacity.push_back({.row = nodes[i], .column = nodes[j], .value = m.capacity * both});
                    }
                }
            });
        }).and_then([&] {
            const std::size_t size = d_ * n_;
            return zip_results(assemble_rows(size, size, stiffness), assemble_rows(size, size, mass), assemble_rows(size, n_, pull), assemble_rows(n_, n_, conduction), assemble_rows(n_, n_, capacity));
        }).and_then(unpacked([&](SparseRows k, SparseRows m2, SparseRows b, SparseRows flow, SparseRows store) {
            return transpose_rows(b, n_).transform([&](SparseRows turned) {
                return Parts{.stiffness = std::move(k), .mass = std::move(m2), .pull = std::move(b), .push = std::move(turned), .conduction = std::move(flow), .capacity = std::move(store)};
            });
        }));
    }

    // The forces, tractions, heat and fluxes at a time.
    [[nodiscard]] auto loads(double t) const -> Result<Loads> {
        Loads out{.force = Vector(d_ * n_, 0.0), .heat = Vector(n_, 0.0)};
        const auto gather = [&](std::size_t cell, const std::vector<FePointValues>& points, const TimedVector& pull, const TimedScalar& warm) {
            for (const FePointValues& p : points) {
                const FePoint f = pull ? pull(p.place, t) : FePoint{};
                const double q = warm ? warm(p.place, t) : 0.0;
                for (std::size_t i = 0; i < p.values.size(); ++i) {
                    const std::size_t node = space_.cell_nodes[cell][i];
                    out.heat[node] += p.weight * q * p.values[i];
                    for (std::size_t a = 0; a < d_; ++a) {
                        out.force[place(node, a)] += p.weight * f[a] * p.values[i];
                    }
                }
            }
        };
        const std::size_t cells = problem_.force || problem_.heat ? space_.mesh.cells.size() : 0;
        const std::size_t facets = problem_.traction || problem_.flux ? space_.boundary.size() : 0;
        return try_for_each(std::views::iota(std::size_t{0}, cells), [&](std::size_t c) {
            return cell_points(space_, c, space_.degree + 2).transform([&](const auto& points) { gather(c, points, problem_.force, problem_.heat); });
        }).and_then([&] {
            return try_for_each(std::views::iota(std::size_t{0}, facets), [&](std::size_t f) {
                return facet_points(space_, f, space_.degree + 2).transform([&](const auto& points) { gather(space_.boundary[f].cell, points, problem_.traction, problem_.flux); });
            });
        }).and_then([&]() -> Result<Loads> {
            return finite(out.force) && finite(out.heat) ? Result<Loads>{std::move(out)} : refused();
        });
    }

    // The values at the nodes that are held, displacements first and then temperatures.
    [[nodiscard]] auto held(double t) const -> Result<Held> {
        Held out((d_ + 1) * n_);
        for (const std::size_t i : space_.boundary_nodes) {
            const FePoint& x = space_.nodes[i];
            if (const auto g = problem_.displacement ? problem_.displacement(x, t) : std::nullopt) {
                if (!finite(*g)) {
                    return refused();
                }
                for (std::size_t a = 0; a < d_; ++a) {
                    out[place(i, a)] = g->at(a);
                }
            }
            if (const auto w = problem_.change ? problem_.change(x, t) : std::nullopt) {
                if (!std::isfinite(*w)) {
                    return refused();
                }
                const std::size_t slot = d_ * n_ + i;
                out[slot] = *w;
            }
        }
        return out;
    }
    // Two held points in the plane, or three in space that are not in a line, leave no motion of the whole.
    [[nodiscard]] auto anchored(const Held& held) const -> bool {
        std::vector<FePoint> points;
        for (std::size_t i = 0; i < n_; ++i) {
            if (held[place(i, 0)]) {
                points.push_back(space_.nodes[i]);
            }
        }
        const auto away = [&](const FePoint& p) { return FePoint{p[0] - points.front()[0], p[1] - points.front()[1], p[2] - points.front()[2]}; };
        return std::ranges::any_of(points, [&](const FePoint& p) {
            const FePoint u = away(points.back());
            const FePoint v = away(p);
            const FePoint normal{u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]};
            return d_ == 2 ? dot(v, v) > 0.0 : dot(normal, normal) > 1e-20 * dot(u, u) * dot(v, v);
        });
    }

    [[nodiscard]] auto place(std::size_t node, std::size_t axis) const -> std::size_t { return d_ * node + axis; }

private:
    const FeSpace& space_;
    const ThermoElasticProblem& problem_;
    std::size_t d_;
    std::size_t n_;
};

// The displacement and velocity by unknowns, and the change of temperature.
struct Situation {
    Vector u;
    Vector v;
    Vector w;
    Loads loads;
    Held held;
};

auto add(Entries& to, double factor, const SparseRows& what, std::size_t row, std::size_t column) -> void {
    for (std::size_t i = 0; factor != 0.0 && i < what.rows.size(); ++i) {
        for (const auto& e : what.rows[i]) {
            to.push_back({.row = row + i, .column = column + e.column, .value = factor * e.value});
        }
    }
}
// The rows of what is held say that it has its value.
[[nodiscard]] auto factorized(Entries entries, const Held& held) -> Result<SparseLu> {
    std::erase_if(entries, [&](const MatrixEntry& e) { return held[e.row].has_value(); });
    for (std::size_t i = 0; i < held.size(); ++i) {
        if (held[i]) {
            entries.push_back({.row = i, .column = i, .value = 1.0});
        }
    }
    return assemble_rows(held.size(), held.size(), entries).and_then([](const SparseRows& a) { return SparseLu::factorize(a); });
}
auto put_held(Vector& right, const Held& held) -> void {
    for (std::size_t i = 0; i < held.size(); ++i) {
        right[i] = held[i].value_or(right[i]);
    }
}

class March {
public:
    March(const Assembly& assembly, Parts parts, const ThermoElasticMaterial& material, const TimeStepping& time)
        : assembly_(assembly), parts_(std::move(parts)), material_(material), theta_(time.theta), dt_((time.end - time.start) / static_cast<double>(time.steps)),
          size_(parts_.stiffness.rows.size()), n_(parts_.capacity.rows.size()) {}

    // Without inertia the first displacement is the one in equilibrium.
    [[nodiscard]] auto settled(Situation s) const -> Result<Situation> {
        put(s);
        if (material_.density > 0.0) {
            return s;
        }
        if (!assembly_.anchored(s.held)) {
            return refused();
        }
        Entries entries;
        add(entries, 1.0, parts_.stiffness, 0, 0);
        add(entries, -1.0, parts_.pull, 0, size_);
        for (std::size_t i = 0; i < n_; ++i) {
            entries.push_back({.row = size_ + i, .column = size_ + i, .value = 1.0});
        }
        Vector right = s.loads.force;
        right.append_range(s.w);
        put_held(right, s.held);
        return factorized(std::move(entries), s.held).and_then([&](const SparseLu& lu) { return lu.solve(right); }).transform([&](const Vector& z) {
            s.u.assign(z.begin(), std::next(z.begin(), static_cast<std::ptrdiff_t>(size_)));
            return std::move(s);
        });
    }

    [[nodiscard]] auto prepare(const Held& held) -> Result<void> {
        const bool heavy = material_.density > 0.0;
        Entries entries;
        add(entries, heavy ? theta_ : 1.0, parts_.stiffness, 0, 0);
        add(entries, heavy ? -theta_ : -1.0, parts_.pull, 0, size_);
        add(entries, heavy ? 1.0 / (dt_ * dt_ * theta_) : 0.0, parts_.mass, 0, 0);
        add(entries, 1.0 / dt_, parts_.capacity, size_, size_);
        add(entries, theta_, parts_.conduction, size_, size_);
        add(entries, material_.reference / dt_, parts_.push, size_, 0);
        return factorized(std::move(entries), held).transform([&](SparseLu lu) { lu_ = std::move(lu); });
    }

    // The situation dt later, whose loads and held values are known.
    [[nodiscard]] auto step(const Situation& from, Situation to) const -> Result<Situation> {
        const bool heavy = material_.density > 0.0;
        return images(from).and_then([&](const Images& old) {
            Vector right = to.loads.force;
            Vector heat = plus(scaled(theta_, to.loads.heat), 1.0 - theta_, from.loads.heat);
            heat = plus(plus(std::move(heat), 1.0 / dt_, old.capacity), material_.reference / dt_, old.push);
            heat = plus(std::move(heat), theta_ - 1.0, old.conduction);
            if (heavy) {
                right = plus(scaled(theta_, right), 1.0 - theta_, from.loads.force);
                right = plus(plus(std::move(right), theta_ - 1.0, old.stiffness), 1.0 - theta_, old.pull);
                right = plus(plus(std::move(right), 1.0 / (dt_ * dt_ * theta_), old.mass), 1.0 / (theta_ * dt_), old.momentum);
            }
            right.append_range(heat);
            put_held(right, to.held);
            return lu_->solve(right);
        }).transform([&](const Vector& z) {
            const auto middle = std::next(z.begin(), static_cast<std::ptrdiff_t>(size_));
            to.u.assign(z.begin(), middle);
            to.w.assign(middle, z.end());
            to.v = heavy ? plus(scaled(1.0 / (dt_ * theta_), plus(to.u, -1.0, from.u)), (theta_ - 1.0) / theta_, from.v) : Vector{};
            return std::move(to);
        });
    }

    struct Account {
        double energy = 0.0;
        double supplied = 0.0;
        double dissipated = 0.0;
    };
    [[nodiscard]] auto energy(const Situation& s) const -> Result<double> {
        return images(s).transform([&](const Images& i) {
            return 0.5 * dot(s.u, i.stiffness) + (s.v.empty() ? 0.0 : 0.5 * dot(s.v, i.momentum)) + 0.5 * dot(s.w, i.capacity) / material_.reference;
        });
    }
    // What came in and was lost in a step: with the means over it, for which the sum is exact when theta is 1/2.
    [[nodiscard]] auto account(const Situation& from, const Situation& to) const -> Result<Account> {
        return zip_results(images(from), images(to), energy(to)).transform(unpacked([&](const Images& a, const Images& b, double now) {
            const Vector way = plus(to.u, -1.0, from.u);
            const Vector mean = scaled(0.5, plus(to.w, 1.0, from.w));
            // All of the momentum and heat equations but the loads: what the loads and the held nodes give together.
            Vector force = scaled(0.5, plus(plus(plus(a.stiffness, 1.0, b.stiffness), -1.0, a.pull), -1.0, b.pull));
            if (!to.v.empty()) {
                force = plus(plus(std::move(force), 1.0 / dt_, b.momentum), -1.0 / dt_, a.momentum);
            }
            const Vector flow = scaled(0.5, plus(a.conduction, 1.0, b.conduction));
            Vector heat = scaled(1.0 / dt_, plus(plus(b.capacity, -1.0, a.capacity), material_.reference, plus(b.push, -1.0, a.push)));
            heat = plus(std::move(heat), 1.0, flow);
            return Account{.energy = now, .supplied = dot(force, way) + dt_ * dot(heat, mean) / material_.reference, .dissipated = dt_ * dot(flow, mean) / material_.reference};
        }));
    }

private:
    struct Images {
        Vector stiffness;   // of the displacement
        Vector mass;        // of the displacement
        Vector momentum;    // the mass times the velocity
        Vector pull;        // of the temperature
        Vector push;        // of the displacement
        Vector conduction;  // of the temperature
        Vector capacity;
    };
    [[nodiscard]] static auto scaled(double s, Vector a) -> Vector {
        std::ranges::for_each(a, [s](double& v) { v *= s; });
        return a;
    }
    auto put(Situation& s) const -> void {
        for (std::size_t i = 0; i < size_; ++i) {
            s.u[i] = s.held[i].value_or(s.u[i]);
        }
        for (std::size_t i = 0; i < n_; ++i) {
            const std::size_t slot = size_ + i;
            s.w[i] = s.held[slot].value_or(s.w[i]);
        }
    }
    [[nodiscard]] auto images(const Situation& s) const -> Result<Images> {
        return zip_results(apply_rows(parts_.stiffness, s.u), apply_rows(parts_.mass, s.u), apply_rows(parts_.mass, s.v.empty() ? s.u : s.v), apply_rows(parts_.pull, s.w), apply_rows(parts_.push, s.u),
                           apply_rows(parts_.conduction, s.w), apply_rows(parts_.capacity, s.w))
            .transform(unpacked([](Vector a, Vector b, Vector c, Vector d, Vector e, Vector f, Vector g) {
                return Images{.stiffness = std::move(a), .mass = std::move(b), .momentum = std::move(c), .pull = std::move(d), .push = std::move(e), .conduction = std::move(f), .capacity = std::move(g)};
            }));
    }

    const Assembly& assembly_;
    Parts parts_;
    ThermoElasticMaterial material_;
    double theta_;
    double dt_;
    std::size_t size_;
    std::size_t n_;
    std::optional<SparseLu> lu_;
};

[[nodiscard]] auto points_of(const Vector& u, std::size_t d) -> std::vector<FePoint> {
    std::vector<FePoint> out(u.size() / d);
    for (std::size_t k = 0; k < u.size(); ++k) {
        out.at(k / d).at(k % d) = u[k];
    }
    return out;
}
[[nodiscard]] auto by_unknowns(const FeSpace& space, const FeVector& f) -> Vector {
    Vector out;
    for (const FePoint& x : space.nodes) {
        const FePoint v = f ? f(x) : FePoint{};
        out.append_range(v | std::views::take(space.mesh.dimension));
    }
    return out;
}

}  // namespace

auto solve_thermo_elasticity(const FeSpace& space, const ThermoElasticProblem& problem, const TimeStepping& time) -> Result<std::vector<ThermoElasticState>> {
    using Out = std::vector<ThermoElasticState>;
    const std::size_t d = space.mesh.dimension;
    const std::size_t n = space.nodes.size();
    // assemble_mass refuses a space that is not whole.
    if (!assemble_mass(space) || !good(problem.material, d) || !finite(std::array{time.start, time.end}) || !(time.end > time.start) || time.steps == 0 || time.steps > 1'000'000 || !(time.theta >= 0.5 && time.theta <= 1.0)) {
        return refused();
    }
    if ((d + 1) * n > 60'000) {
        return std::unexpected(MathError::not_implemented);
    }
    const Assembly assembly(space, problem);
    const auto known = [&](double t) {
        return zip_results(assembly.loads(t), assembly.held(t)).transform(unpacked([](Loads loads, Held held) { return Situation{.u = {}, .v = {}, .w = {}, .loads = std::move(loads), .held = std::move(held)}; }));
    };
    return zip_results(assembly.parts(), known(time.start)).and_then(unpacked([&](Parts parts, Situation start) -> Result<Out> {
        start.u = by_unknowns(space, problem.first_displacement);
        start.v = problem.material.density > 0.0 ? by_unknowns(space, problem.first_velocity) : Vector{};
        std::ranges::transform(space.nodes, std::back_inserter(start.w), [&](const FePoint& x) { return problem.first_change ? problem.first_change(x) : 0.0; });
        if (!finite(start.u) || !finite(start.v) || !finite(start.w)) {
            return refused();
        }
        March march(assembly, std::move(parts), problem.material, time);
        Out out;
        March::Account sum;
        const auto record = [&](const Situation& s, const March::Account& now) {
            sum.supplied += now.supplied;
            sum.dissipated += now.dissipated;
            out.push_back({.displacement = points_of(s.u, d), .velocity = points_of(s.v, d), .change = s.w, .energy = now.energy, .supplied = sum.supplied, .dissipated = sum.dissipated});
        };
        return march.settled(std::move(start)).and_then([&](Situation first) {
            return march.prepare(first.held).and_then([&] { return march.energy(first); }).and_then([&](double energy) {
                record(first, {.energy = energy});
                return try_fold(std::views::iota(std::size_t{0}, time.steps), std::move(first), [&](Situation now, std::size_t k) {
                    const double t = std::lerp(time.start, time.end, static_cast<double>(k + 1) / static_cast<double>(time.steps));
                    return known(t).and_then([&](Situation next) -> Result<Situation> {
                        const bool same = std::ranges::equal(next.held, now.held, [](const auto& a, const auto& b) { return a.has_value() == b.has_value(); });
                        return same ? march.step(now, std::move(next)) : refused();
                    }).and_then([&](Situation next) {
                        return march.account(now, next).transform([&](const March::Account& a) {
                            record(next, a);
                            return std::move(next);
                        });
                    });
                });
            });
        }).and_then([&](const Situation& last) -> Result<Out> { return finite(last.u) && finite(last.w) ? Result<Out>{std::move(out)} : std::unexpected(MathError::overflow); });
    }));
}

auto thermo_elastic_stress(const FeSpace& space, const ThermoElasticMaterial& material, const ThermoElasticState& state, std::size_t cell) -> Result<std::array<std::array<double, 3>, 3>> {
    const std::size_t d = space.mesh.dimension;
    if (!good(material, d) || state.displacement.size() != space.nodes.size() || state.change.size() != space.nodes.size()) {
        return refused();
    }
    // One point is the centroid.
    return cell_points(space, cell, 1).transform([&](const std::vector<FePointValues>& points) {
        const FePointValues& p = points.front();
        std::array<std::array<double, 3>, 3> slope{};
        double change = 0.0;
        for (std::size_t k = 0; k < p.values.size(); ++k) {
            const std::size_t node = space.cell_nodes[cell][k];
            change += p.values[k] * state.change[node];
            for (std::size_t a = 0; a < d; ++a) {
                for (std::size_t b = 0; b < d; ++b) {
                    slope[a][b] += state.displacement[node][a] * p.slopes[k][b];
                }
            }
        }
        const double all = material.lame_lambda * (slope[0][0] + slope[1][1] + slope[2][2]) - coupling_of(material) * change;
        std::array<std::array<double, 3>, 3> out{};
        for (std::size_t a = 0; a < 3; ++a) {
            for (std::size_t b = 0; b < 3; ++b) {
                out[a][b] = material.lame_mu * (slope[a][b] + slope[b][a]) + (a == b ? all : 0.0);
            }
        }
        return out;
    });
}

}  // namespace nimblecas
