// Implementation of nimblecas.low_thrust.
// @author Olumuyiwa Oluwasanmi

module nimblecas.low_thrust;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.odesolve;
import nimblecas.collocation;
import nimblecas.quadrature;
import nimblecas.eigensolve;

namespace nimblecas::astro {

namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kSingular = 1e-3;
constexpr std::size_t kAnomalies = 360;

using Five = std::array<double, 5>;  // a, e, i, raan, argp

auto finite(double v) -> bool { return std::isfinite(v); }

auto cross_of(const Vec3& a, const Vec3& b) -> Vec3 {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
auto unit_of(const Vec3& a) -> Vec3 {
    const double n = std::hypot(a[0], a[1], a[2]);
    return {a[0] / n, a[1] / n, a[2] / n};
}

struct Aim {
    std::array<std::optional<double>, 5> value;
    Five weight{};
    double mu = 1.0;
};

auto aim_of(const ElementTargets& t, double mu, const Five& weights) -> Result<Aim> {
    const Aim aim{{t.a, t.e, t.i, t.raan, t.argp}, weights, mu};
    const bool sizes = (!t.a || (finite(*t.a) && *t.a > 0.0)) && (!t.e || (*t.e >= 0.0 && *t.e < 1.0)) &&
                       (!t.i || (*t.i >= 0.0 && *t.i <= kPi)) && (!t.raan || finite(*t.raan)) &&
                       (!t.argp || finite(*t.argp));
    const bool any = std::ranges::any_of(aim.value, [](const auto& v) { return v.has_value(); });
    const bool weighed = std::ranges::all_of(weights, [](double w) { return finite(w) && w > 0.0; });
    if (!sizes || !any || !weighed || !finite(mu) || !(mu > 0.0)) {
        return make_error<Aim>(MathError::domain_error);
    }
    return aim;
}

// d(element)/dt for unit radial, transverse and normal accelerations at the true anomaly nu.
auto rates(const Five& oe, double nu, double mu) -> std::array<Vec3, 5> {
    const auto [a, e, i, raan, argp] = oe;
    const double p = a * (1.0 - e * e);
    const double h = std::sqrt(mu * p);
    const double r = p / (1.0 + e * std::cos(nu));
    const double s = std::sin(nu);
    const double c = std::cos(nu);
    const double latitude = argp + nu;
    const double si = std::max(std::abs(std::sin(i)), kSingular);
    const double ec = std::max(e, kSingular);
    return {Vec3{2.0 * a * a / h * e * s, 2.0 * a * a / h * p / r, 0.0},
            Vec3{p * s / h, ((p + r) * c + r * e) / h, 0.0},
            Vec3{0.0, 0.0, r * std::cos(latitude) / h},
            Vec3{0.0, 0.0, r * std::sin(latitude) / (h * si)},
            Vec3{-p * c / (ec * h), (p + r) * s / (ec * h), -r * std::sin(latitude) * std::cos(i) / (h * si)}};
}

auto errors(const Five& oe, const Aim& aim) -> Five {
    Five out{};
    for (std::size_t k = 0; k < 5; ++k) {
        if (const auto& target = aim.value.at(k)) {
            out.at(k) = k >= 3 ? std::remainder(oe.at(k) - *target, 2.0 * kPi) : oe.at(k) - *target;
        }
    }
    return out;
}

// The proximity quotient: the sum of the squared times to close each error at the best rate.
auto quotient(const Five& oe, const Aim& aim) -> double {
    Five best{};
    for (std::size_t j = 0; j < kAnomalies; ++j) {
        const double nu = 2.0 * kPi * static_cast<double>(j) / static_cast<double>(kAnomalies);
        const auto rate = rates(oe, nu, aim.mu);
        for (std::size_t k = 0; k < 5; ++k) {
            best.at(k) = std::max(best.at(k), std::hypot(rate.at(k)[0], rate.at(k)[1], rate.at(k)[2]));
        }
    }
    const Five miss = errors(oe, aim);
    double q = 0.0;
    for (std::size_t k = 0; k < 5; ++k) {
        if (aim.value.at(k)) {
            const double ratio = miss.at(k) / best.at(k);
            q += aim.weight.at(k) * ratio * ratio;
        }
    }
    return q;
}

struct Elements {
    Five oe{};
    double nu = 0.0;
    ClassicalElements classical;
};

auto elements_of(const State& s, const Aim& aim) -> Result<Elements> {
    return classical_from_state(s, aim.mu).and_then([&](const ClassicalElements& c) -> Result<Elements> {
        const bool node = aim.value[3].has_value() || aim.value[4].has_value();
        if (!(c.e < 1.0 - kSingular) || !(c.p > 0.0) || (node && !(std::sin(c.i) > kSingular)) ||
            (aim.value[4] && !(c.e > kSingular))) {
            return make_error<Elements>(MathError::domain_error);
        }
        return Elements{{c.p / (1.0 - c.e * c.e), c.e, c.i, c.raan, c.argp}, c.nu, c};
    });
}

auto steering(const Elements& at, const Aim& aim) -> Result<Vec3> {
    const auto rate = rates(at.oe, at.nu, aim.mu);
    Vec3 gradient{};
    for (std::size_t k = 0; k < 5; ++k) {
        const double h = 1e-6 * (k == 0 ? at.oe[0] : 1.0);
        Five up = at.oe;
        Five down = at.oe;
        up.at(k) += h;
        down.at(k) -= h;
        down[1] = std::abs(down[1]);
        const double slope = (quotient(up, aim) - quotient(down, aim)) / (2.0 * h);
        for (std::size_t c = 0; c < 3; ++c) {
            gradient.at(c) += slope * rate.at(k).at(c);
        }
    }
    const double size = std::hypot(gradient[0], gradient[1], gradient[2]);
    if (!(size > 0.0) || !finite(size)) {
        return make_error<Vec3>(MathError::domain_error);
    }
    return Vec3{-gradient[0] / size, -gradient[1] / size, -gradient[2] / size};
}

// The largest error relative to what is allowed, less one: negative once arrived.
auto distance_left(const Elements& at, const Aim& aim, double tolerance) -> double {
    const Five miss = errors(at.oe, aim);
    double worst = 0.0;
    for (std::size_t k = 0; k < 5; ++k) {
        if (aim.value.at(k)) {
            const double scale = k == 0 ? tolerance * *aim.value[0] : tolerance;
            worst = std::max(worst, std::abs(miss.at(k)) / scale);
        }
    }
    return worst - 1.0;
}

auto state_in(std::span<const double> y) -> State { return {{y[0], y[1], y[2]}, {y[3], y[4], y[5]}}; }

}  // namespace

auto q_law_direction(const State& state, const ElementTargets& targets, double mu, const std::array<double, 5>& weights)
    -> Result<Vec3> {
    return aim_of(targets, mu, weights).and_then([&](const Aim& aim) {
        return elements_of(state, aim).and_then([&](const Elements& at) { return steering(at, aim); });
    });
}

auto q_law_transfer(const State& start, const ElementTargets& targets, double acceleration, double mu,
                    const QLawOptions& options) -> Result<LowThrustArrival> {
    using Out = LowThrustArrival;
    if (!finite(acceleration) || !(acceleration > 0.0) || !finite(options.max_time) || !(options.max_time > 0.0) ||
        !(options.tolerance > 0.0 && options.tolerance < 1.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    return aim_of(targets, mu, options.weights).and_then([&](const auto& aim) -> Result<Out> {
        return elements_of(start, aim).and_then([&](const auto& initial) -> Result<Out> {
            if (distance_left(initial, aim, options.tolerance) <= 0.0) {
                return Out{start, initial.classical, 0.0, 0.0};
            }
            const OdeRhs f = [&](double, std::span<const double> y, std::span<double> d) -> Result<void> {
                const State s = state_in(y);
                return elements_of(s, aim)
                    .and_then([&](const Elements& at) { return steering(at, aim); })
                    .transform([&](const Vec3& u) {
                        const Vec3 radial = unit_of(s.r);
                        const Vec3 normal = unit_of(cross_of(s.r, s.v));
                        const Vec3 transverse = cross_of(normal, radial);
                        const double r = std::hypot(s.r[0], s.r[1], s.r[2]);
                        const double k = mu / (r * r * r);
                        for (std::size_t c = 0; c < 3; ++c) {
                            const std::size_t rate = 3 + c;
                            d[c] = s.v.at(c);
                            d[rate] = -k * s.r.at(c) +
                                      acceleration * (u[0] * radial.at(c) + u[1] * transverse.at(c) + u[2] * normal.at(c));
                        }
                    });
            };
            OdeOptions o;
            o.method = OdeMethod::dormand_prince54;
            o.relative = 1e-7;
            o.absolute = 1e-9;
            o.max_steps = options.max_steps;
            o.events = {{.g = [&](double, std::span<const double> y) -> Result<double> {
                             return elements_of(state_in(y), aim).transform([&](const Elements& at) {
                                 return distance_left(at, aim, options.tolerance);
                             });
                         },
                         .direction = -1,
                         .terminal = true}};
            const std::array<double, 6> y0{start.r[0], start.r[1], start.r[2], start.v[0], start.v[1], start.v[2]};
            return solve_ivp(f, 0.0, y0, options.max_time, o).and_then([&](const OdeSolution& run) -> Result<Out> {
                if (run.stop_reason() != OdeStop::terminal_event) {
                    return make_error<Out>(MathError::not_converged);
                }
                const auto y = run.final_state();
                const State end = state_in(y);
                return classical_from_state(end, mu).transform([&](const ClassicalElements& c) {
                    return Out{end, c, run.final_time(), acceleration * run.final_time()};
                });
            });
        });
    });
}

// --- Direct transcription ------------------------------------------------------------------------

namespace {

using Values = std::vector<double>;

// Where each unknown sits: the states of the points 0..points (the last is the end), then the
// controls of the points 0..points-1.
struct Layout {
    std::size_t n;       // states
    std::size_t m;       // controls
    std::size_t points;  // collocation points in all
    [[nodiscard]] auto state(std::size_t point, std::size_t i) const -> std::size_t { return point * n + i; }
    [[nodiscard]] auto control(std::size_t point, std::size_t i) const -> std::size_t {
        return (points + 1) * n + point * m + i;
    }
    [[nodiscard]] auto unknowns() const -> std::size_t { return (points + 1) * n + points * m; }
    // Defects, then the two end conditions.
    [[nodiscard]] auto equations() const -> std::size_t { return points * n + 2 * n; }
};

struct Mesh {
    Values times;       // of the points and the end
    Values weights;     // quadrature weights of the points
    DenseMatrix slope;  // degree rows by degree + 1: the derivative at the points
};

auto mesh_of(double duration, const TranscriptionOptions& o) -> Result<Mesh> {
    return jacobi_rule(o.degree, 0.0, 0.0, NodeType::radau_left).and_then([&](const GaussRule& rule) {
        Values nodes = rule.nodes;
        nodes.push_back(1.0);
        return differentiation_matrix(nodes).transform([&](DenseMatrix d) {
            const double half = 0.5 * duration / static_cast<double>(o.segments);
            Mesh mesh;
            for (std::size_t s = 0; s < o.segments; ++s) {
                const double middle = half * static_cast<double>(2 * s + 1);
                for (std::size_t k = 0; k < o.degree; ++k) {
                    mesh.times.push_back(middle + half * nodes.at(k));
                    mesh.weights.push_back(half * rule.weights.at(k));
                }
            }
            mesh.times.push_back(duration);
            for (std::size_t k = 0; k < o.degree; ++k) {
                for (std::size_t j = 0; j <= o.degree; ++j) {
                    d(k, j) /= half;
                }
            }
            mesh.slope = std::move(d);
            return mesh;
        });
    });
}

// The defects D x - f and the end conditions, with their Jacobian by central differences of f.
struct Linearised {
    Values residual;
    DenseMatrix jacobian;
};

auto linearise(const ControlDynamics& f, const Layout& at, const Mesh& mesh, std::span<const double> z,
               std::span<const double> x0, std::span<const double> x1, std::size_t degree) -> Result<Linearised> {
    Linearised out{Values(at.equations(), 0.0), DenseMatrix(at.equations(), at.unknowns())};
    Values x(at.n);
    Values u(at.m);
    Values value(at.n);
    Values up(at.n);
    Values down(at.n);
    return try_for_each(std::views::iota(0UZ, at.points), [&](std::size_t point) -> Result<void> {
        const std::size_t first = point / degree * degree;
        const std::size_t local = point - first;
        std::ranges::copy(z.subspan(at.state(point, 0), at.n), x.begin());
        std::ranges::copy(z.subspan(at.control(point, 0), at.m), u.begin());
        const double t = mesh.times.at(point);
        return f(t, x, u, value).and_then([&]() -> Result<void> {
            for (std::size_t i = 0; i < at.n; ++i) {
                const std::size_t row = at.state(point, i);
                out.residual.at(row) = -value.at(i);
                for (std::size_t j = 0; j <= degree; ++j) {
                    const std::size_t column = at.state(first + j, i);
                    out.residual.at(row) += mesh.slope(local, j).real() * z[column];
                    out.jacobian(row, column) += mesh.slope(local, j);
                }
            }
            return try_for_each(std::views::iota(0UZ, at.n + at.m), [&](std::size_t j) -> Result<void> {
                const bool of_state = j < at.n;
                Values& moved = of_state ? x : u;
                const std::size_t which = of_state ? j : j - at.n;
                const std::size_t column = of_state ? at.state(point, which) : at.control(point, which);
                const double kept = moved.at(which);
                const double h = 6e-6 * std::max(1.0, std::abs(kept));
                moved.at(which) = kept + h;
                const auto a = f(t, x, u, up);
                moved.at(which) = kept - h;
                const auto b = f(t, x, u, down);
                moved.at(which) = kept;
                return a.and_then([&] { return b; }).transform([&] {
                    for (std::size_t i = 0; i < at.n; ++i) {
                        out.jacobian(at.state(point, i), column) -= (up.at(i) - down.at(i)) / (2.0 * h);
                    }
                });
            });
        });
    }).and_then([&]() -> Result<Linearised> {
        for (std::size_t i = 0; i < at.n; ++i) {
            const std::size_t start = at.points * at.n + i;
            const std::size_t end = start + at.n;
            out.residual.at(start) = z[at.state(0, i)] - x0[i];
            out.residual.at(end) = z[at.state(at.points, i)] - x1[i];
            out.jacobian(start, at.state(0, i)) = 1.0;
            out.jacobian(end, at.state(at.points, i)) = 1.0;
        }
        if (!std::ranges::all_of(out.residual, finite)) {
            return make_error<Linearised>(MathError::undefined_value);
        }
        return std::move(out);
    });
}

auto largest(std::span<const double> v) -> double {
    double out = 0.0;
    for (const double x : v) {
        out = std::max(out, std::abs(x));
    }
    return out;
}

}  // namespace

auto minimum_energy_control(const ControlDynamics& f, std::span<const double> x0, std::span<const double> x1,
                            double duration, std::size_t controls, const TranscriptionOptions& options,
                            const std::function<std::vector<double>(double)>& guess) -> Result<ControlSolution> {
    using Out = ControlSolution;
    const std::size_t n = x0.size();
    if (!f || n == 0 || n > 20 || x1.size() != n || controls == 0 || controls > 10 || !finite(duration) ||
        !(duration > 0.0) || options.segments == 0 || options.segments > 40 || options.degree < 2 ||
        options.degree > 12 || options.iterations > 10'000 || !(options.tolerance > 0.0) || !std::ranges::all_of(x0, finite) ||
        !std::ranges::all_of(x1, finite)) {
        return make_error<Out>(MathError::domain_error);
    }
    const Layout at{n, controls, options.segments * options.degree};
    // One state too many: the start condition and the defects fix the states, the end condition
    // the control.
    if (at.unknowns() + at.equations() > 2000) {
        return make_error<Out>(MathError::domain_error);
    }
    return mesh_of(duration, options).and_then([&](const auto& mesh) -> Result<Out> {
        Values z(at.unknowns(), 0.0);
        for (std::size_t point = 0; point <= at.points; ++point) {
            const double t = mesh.times.at(point);
            const Values given = guess ? guess(t) : Values{};
            if (guess && (given.size() != n || !std::ranges::all_of(given, finite))) {
                return make_error<Out>(MathError::domain_error);
            }
            for (std::size_t i = 0; i < n; ++i) {
                z.at(at.state(point, i)) = guess ? given.at(i) : x0[i] + t / duration * (x1[i] - x0[i]);
            }
        }
        const std::size_t size = at.unknowns() + at.equations();
        Values multiplier(at.equations(), 0.0);
        return try_find_first(std::views::iota(0UZ, options.iterations), [&](std::size_t before) -> Result<std::optional<Out>> {
            const std::size_t iteration = before + 1;
            return linearise(f, at, mesh, z, x0, x1, options.degree).and_then([&](const auto& now) -> Result<std::optional<Out>> {
                // [H J'; J 0] [step; multiplier] = [-H z; -c], H the weights of the controls.
                DenseMatrix kkt(size, size);
                ComplexVector rhs(size, 0.0);
                for (std::size_t point = 0; point < at.points; ++point) {
                    for (std::size_t i = 0; i < controls; ++i) {
                        const std::size_t k = at.control(point, i);
                        kkt(k, k) = mesh.weights.at(point);
                        rhs.at(k) = -mesh.weights.at(point) * z.at(k);
                    }
                }
                for (std::size_t row = 0; row < at.equations(); ++row) {
                    const std::size_t below = at.unknowns() + row;
                    for (std::size_t column = 0; column < at.unknowns(); ++column) {
                        kkt(below, column) = now.jacobian(row, column);
                        kkt(column, below) = now.jacobian(row, column);
                    }
                    rhs.at(below) = -now.residual.at(row);
                }
                return solve_linear(kkt, rhs).and_then([&](const auto& solved) -> Result<std::optional<Out>> {
                    Values step(at.unknowns());
                    for (std::size_t k = 0; k < at.unknowns(); ++k) {
                        step.at(k) = solved.at(k).real();
                    }
                    double moved_multiplier = 0.0;
                    for (std::size_t row = 0; row < at.equations(); ++row) {
                        const double value = solved.at(at.unknowns() + row).real();
                        moved_multiplier = std::max(moved_multiplier, std::abs(value - multiplier.at(row)));
                        multiplier.at(row) = value;
                    }
                    // Halve the step while it makes the defects much worse.
                    const double before = largest(now.residual);
                    double share = 1.0;
                    for (int halving = 0; halving < 8; ++halving) {
                        Values trial = z;
                        for (std::size_t k = 0; k < at.unknowns(); ++k) {
                            trial.at(k) += share * step.at(k);
                        }
                        const auto there = linearise(f, at, mesh, trial, x0, x1, options.degree);
                        if (there && largest(there->residual) <= std::max(2.0 * before, 1.0)) {
                            break;
                        }
                        share *= 0.5;
                    }
                    for (std::size_t k = 0; k < at.unknowns(); ++k) {
                        z.at(k) += share * step.at(k);
                    }
                    if (!std::ranges::all_of(z, finite)) {
                        return make_error<std::optional<Out>>(MathError::overflow);
                    }
                    const double scale = 1.0 + largest(z);
                    if (share == 1.0 && largest(step) <= options.tolerance * scale) {
                        return linearise(f, at, mesh, z, x0, x1, options.degree).and_then([&](const auto& end) -> Result<std::optional<Out>> {
                            const double defect = largest(end.residual);
                            if (!(defect <= options.tolerance * scale * 10.0)) {
                                return {};
                            }
                            Out out;
                            out.times = mesh.times;
                            out.defect = defect;
                            out.iterations = iteration;
                            for (std::size_t point = 0; point <= at.points; ++point) {
                                const auto row = std::span<const double>{z}.subspan(at.state(point, 0), n);
                                out.states.emplace_back(row.begin(), row.end());
                            }
                            for (std::size_t point = 0; point < at.points; ++point) {
                                const auto row = std::span<const double>{z}.subspan(at.control(point, 0), controls);
                                out.controls.emplace_back(row.begin(), row.end());
                                for (const double v : row) {
                                    out.cost += 0.5 * mesh.weights.at(point) * v * v;
                                }
                            }
                            return std::move(out);
                        });
                    }
                    return {};
                });
            });
        }).and_then([&](auto decided) -> Result<Out> {
            if (decided) {
                return *std::move(decided);
            }
            return make_error<Out>(MathError::not_converged);
        });
    });
}

}  // namespace nimblecas::astro
