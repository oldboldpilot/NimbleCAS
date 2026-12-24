// @author Olumuyiwa Oluwasanmi

module nimblecas.connecting_orbits;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.evalnum;
import nimblecas.odesolve;
import nimblecas.bifurcation;
import nimblecas.tape;

namespace nimblecas {
namespace {

using Vec = std::vector<double>;
using Matrix = std::vector<Vec>;
constexpr std::size_t kMaxStates = 8;
constexpr std::size_t kMaxSegments = 64;
// Integration steps a correction may take, for each segment. One that succeeds takes some hundreds
// in all; far from a connection, where the equations are stiff, it would go on for minutes.
constexpr std::size_t kStepBudget = 3'000;

auto zeros(std::size_t rows, std::size_t cols) -> Matrix { return Matrix(rows, Vec(cols, 0.0)); }

auto length(const Vec& v) -> double { return std::sqrt(std::inner_product(v.begin(), v.end(), v.begin(), 0.0)); }

auto finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

// Gaussian elimination with partial pivoting for several right-hand sides.
auto solve(Matrix a, Matrix b) -> Result<Matrix> {
    const std::size_t n = a.size();
    const std::size_t m = b.front().size();
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t best = k;
        for (std::size_t i = k + 1; i < n; ++i) {
            best = std::abs(a[i][k]) > std::abs(a[best][k]) ? i : best;
        }
        std::swap(a[k], a[best]);
        std::swap(b[k], b[best]);
        if (!(std::abs(a[k][k]) > 0.0) || !std::isfinite(a[k][k])) {
            return make_error<Matrix>(MathError::not_converged);
        }
        for (std::size_t i = k + 1; i < n; ++i) {
            const double factor = a[i][k] / a[k][k];
            if (factor == 0.0) {
                continue;
            }
            for (std::size_t j = k; j < n; ++j) {
                a[i][j] -= factor * a[k][j];
            }
            for (std::size_t j = 0; j < m; ++j) {
                b[i][j] -= factor * b[k][j];
            }
        }
    }
    for (std::size_t i = n; i-- > 0;) {
        for (std::size_t j = 0; j < m; ++j) {
            for (std::size_t k = i + 1; k < n; ++k) {
                b[i][j] -= a[i][k] * b[k][j];
            }
            b[i][j] /= a[i][i];
            if (!std::isfinite(b[i][j])) {
                return make_error<Matrix>(MathError::not_converged);
            }
        }
    }
    return b;
}

// The system in the variables x_i / scale_i, which are of size 1, so that the tolerances fit any units.
struct Field {
    SymbolicSystem system;
    std::size_t which;
    std::vector<Expr> jacobian;
    std::vector<Expr> by_parameter;
    // The equations, then the two lists above, as one program over the state and the parameters:
    // an integration evaluates them many thousands of times. Nothing where the tape lacks a
    // function; then the expressions are evaluated.
    std::optional<tape::Tape> program;
    Vec scale;

    [[nodiscard]] auto bindings(std::span<const double> x, const Vec& p) const
        -> std::unordered_map<std::string, double> {
        std::unordered_map<std::string, double> values;
        for (std::size_t i = 0; i < x.size(); ++i) {
            values[system.state[i]] = x[i] * scale[i];
        }
        for (std::size_t i = 0; i < p.size(); ++i) {
            values[system.parameters[i]] = p[i];
        }
        return values;
    }
    [[nodiscard]] auto values(const std::vector<Expr>& of, std::span<const double> x, const Vec& p) const
        -> Result<Vec> {
        const auto at = bindings(x, p);
        Vec out;
        out.reserve(of.size());
        return try_for_each(of, [&](const Expr& e) -> Result<void> {
            return eval_double(e, at).transform([&](const auto& v) { out.push_back(v); });
        }).and_then([&]() -> Result<Vec> { return std::move(out); });
    }
    [[nodiscard]] auto rate(std::span<const double> x, const Vec& p) const -> Result<Vec> {
        return scaled(values(system.equations, x, p));
    }
    [[nodiscard]] auto scaled(Result<Vec> rates) const -> Result<Vec> {
        return std::move(rates).transform([this](Vec r) {
            std::ranges::transform(r, scale, r.begin(), std::divides{});
            return r;
        });
    }
    [[nodiscard]] auto into(const Vec& x) const -> Vec {
        Vec out = x;
        std::ranges::transform(out, scale, out.begin(), std::divides{});
        return out;
    }
    [[nodiscard]] auto out_of(const Vec& x) const -> Vec {
        Vec out = x;
        std::ranges::transform(out, scale, out.begin(), std::multiplies{});
        return out;
    }
    [[nodiscard]] auto linear(std::span<const double> x, const Vec& p) const -> Result<Matrix> {
        return values(jacobian, x, p).transform([&](const Vec& flat) {
            Matrix a;
            auto entry = flat.begin();
            for (const double row : scale) {
                Vec& to = a.emplace_back();
                for (const double column : scale) {
                    to.push_back(*entry++ * (column / row));
                }
            }
            return a;
        });
    }
};

// Powers of two near the largest values given.
auto scales(std::size_t n, const std::vector<Vec>& states) -> Vec {
    Vec out(n, 0.0);
    for (const Vec& x : states) {
        std::ranges::transform(out, x, out.begin(), [](double a, double b) { return std::max(a, std::abs(b)); });
    }
    for (double& v : out) {
        v = v > 0.0 ? std::exp2(std::round(std::log2(v))) : 1.0;
    }
    return out;
}

auto compiled(const Field& f) -> std::optional<tape::Tape> {
    std::vector<Expr> outputs = f.system.equations;
    outputs.append_range(f.jacobian);
    outputs.append_range(f.by_parameter);
    std::vector<std::string> inputs = f.system.state;
    inputs.append_range(f.system.parameters);
    auto program = tape::Tape::compile(outputs, inputs);
    return program ? std::optional{std::move(*program)} : std::nullopt;
}

auto make_field(const SymbolicSystem& system, std::size_t which, Vec scale) -> Result<Field> {
    Field out{system, which, {}, {}, {}, std::move(scale)};
    return try_for_each(system.equations, [&](const Expr& e) -> Result<void> {
        return try_for_each(system.state, [&](const std::string& name) -> Result<void> {
            return differentiate(e, name).transform([&](const auto& d) { out.jacobian.push_back(d); });
        }).and_then([&] { return differentiate(e, system.parameters[which]); }).transform([&](const auto& d) { out.by_parameter.push_back(d); });
    }).and_then([&]() -> Result<Field> {
        out.program = compiled(out);
        return std::move(out);
    });
}

auto equilibrium(const Field& f, Vec x, const Vec& p) -> Result<Vec> {
    return try_find_first(std::views::iota(0, 30), [&](int iteration) -> Result<std::optional<Vec>> {
        return zip_results(f.rate(x, p), f.linear(x, p)).and_then(unpacked([&](auto r, const auto& a) -> Result<std::optional<Vec>> {
            Matrix b;
            std::ranges::transform(r, std::back_inserter(b), [](double v) { return Vec{v}; });
            return solve(a, std::move(b)).and_then([&](const auto& step) -> Result<std::optional<Vec>> {
                double size = 0.0;
                for (std::size_t i = 0; i < x.size(); ++i) {
                    x[i] -= step[i][0];
                    size = std::max(size, std::abs(step[i][0]));
                }
                if (size <= 1e-12 * (1.0 + length(x))) {
                    return x;
                }
                return {};
            });
        }));
    }).and_then([&](auto decided) -> Result<Vec> {
        if (decided) {
            return *std::move(decided);
        }
        return make_error<Vec>(MathError::not_converged);
    });
}

// An orthonormal basis of the rows of the spectral projector onto the stable (sign = -1) or
// unstable (+1) directions, from the matrix sign function.
auto projector_rows(const Matrix& a, double sign) -> Result<Matrix> {
    const std::size_t n = a.size();
    Matrix s = a;
    Matrix identity = zeros(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        identity[i][i] = 1.0;
    }
    bool done = false;
    for (int iteration = 0; iteration < 80 && !done; ++iteration) {
        const auto inverse = solve(s, identity);
        if (!inverse) {
            return make_error<Matrix>(MathError::domain_error);
        }
        double change = 0.0;
        double size = 0.0;
        double up = 0.0;
        double down = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            up += length(s[i]);
            down += length((*inverse)[i]);
        }
        const double scale = iteration < 10 ? std::sqrt(down / up) : 1.0;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                const double next = 0.5 * (scale * s[i][j] + (*inverse)[i][j] / scale);
                change = std::max(change, std::abs(next - s[i][j]));
                size = std::max(size, std::abs(next));
                s[i][j] = next;
            }
        }
        done = change <= 1e-13 * size;
    }
    if (!done) {
        return make_error<Matrix>(MathError::domain_error);  // an eigenvalue on the imaginary axis
    }
    double trace = 0.0;
    Matrix rows = zeros(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            rows[i][j] = 0.5 * (identity[i][j] + sign * s[i][j]);
        }
        trace += rows[i][i];
    }
    const auto rank = static_cast<std::size_t>(std::llround(trace));
    Matrix basis;
    while (basis.size() < rank) {
        for (const Vec& u : basis) {
            for (Vec& row : rows) {
                const double along = std::inner_product(row.begin(), row.end(), u.begin(), 0.0);
                for (std::size_t j = 0; j < n; ++j) {
                    row[j] -= along * u[j];
                }
            }
        }
        auto largest = std::ranges::max_element(rows, {}, length);
        const double size = length(*largest);
        if (!(size > 1e-8)) {
            return make_error<Matrix>(MathError::domain_error);
        }
        Vec u = *largest;
        for (double& v : u) {
            v /= size;
        }
        basis.push_back(std::move(u));
    }
    return basis;
}

struct Segment {
    Vec end;
    Matrix by_start;
    Vec by_parameter;
    std::size_t steps = 0;
};

auto run(const Field& f, const Vec& p, const Vec& x, double time, bool sensitivities) -> Result<Segment> {
    const std::size_t n = x.size();
    Vec y0 = x;
    if (sensitivities) {
        // The variational matrix and the derivative by the parameter.
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = 0; j <= n; ++j) {
                y0.push_back(i == j ? 1.0 : 0.0);
            }
        }
    }
    const std::size_t row = n + 1;
    // Rates, then (unless there is no need) the matrix by rows and the derivative by the parameter, first in
    // the units of the caller, then divided by the scales.
    Vec in = x;
    in.append_range(p);
    Vec work;
    Vec a(n);
    Vec values(f.program ? f.program->output_count() : 0);
    const auto evaluate = [&](std::span<const double> state) -> Result<void> {
        if (f.program) {
            std::ranges::transform(state, f.scale, in.begin(), std::multiplies{});
            return f.program->run(in, work, values);
        }
        return f.values(f.system.equations, state, p).and_then([&](Vec all) -> Result<void> {
            const auto branch = [&]() -> Result<void> {
                if (sensitivities) {
                    return try_for_each(std::array{std::cref(f.jacobian), std::cref(f.by_parameter)}, [&](const auto& list) -> Result<void> {
                        return f.values(list, state, p).transform([&](const auto& more) { all.append_range(more); });
                    });
                }
                return {};
            };
            return branch().transform([&] { values = std::move(all); });
        });
    };
    const OdeRhs rhs = [&](double, std::span<const double> y, std::span<double> out) -> Result<void> {
        const auto state = y.first(n);
        if (!std::ranges::all_of(state, [](double v) { return std::abs(v) < 1e6; })) {
            return make_error<void>(MathError::overflow);
        }
        return evaluate(state).transform([&] {
            const std::span<const double> all{values};
            std::ranges::transform(all.first(n), f.scale, out.begin(), std::divides{});
            if (!sensitivities) {
                return;
            }
            const auto matrix = all.subspan(n, n * n);
            const auto forcing = all.subspan(n + n * n, n);
            for (std::size_t i = 0; i < n; ++i) {
                std::ranges::transform(matrix.subspan(i * n, n), f.scale, a.begin(),
                                       [unit = f.scale[i]](double v, double column) { return v * (column / unit); });
                for (std::size_t j = 0; j <= n; ++j) {
                    double sum = j == n ? forcing[i] / f.scale[i] : 0.0;
                    for (std::size_t k = 0; k < n; ++k) {
                        sum += a[k] * y.subspan(n + k * row).subspan(j).front();
                    }
                    out.subspan(n + i * row).subspan(j).front() = sum;
                }
            }
        });
    };
    const OdeOptions options{.method = OdeMethod::dop853, .relative = 1e-11, .absolute = 1e-13,
                             .max_steps = 2'000};
    return solve_ivp(rhs, 0.0, y0, time, options).and_then([&](const OdeSolution& solution) -> Result<Segment> {
        const auto end = solution.final_state();
        if (!finite(end)) {
            return make_error<Segment>(MathError::not_converged);
        }
        Segment out{Vec(end.begin(), end.begin() + static_cast<std::ptrdiff_t>(n)), {}, {},
                    solution.statistics().steps + solution.statistics().rejected};
        if (sensitivities) {
            for (std::size_t i = 0; i < n; ++i) {
                const auto part = std::span<const double>{end}.subspan(n + i * row, row);
                out.by_start.emplace_back(part.begin(), part.end() - 1);
                out.by_parameter.push_back(part.back());
            }
        }
        return out;
    });
}

struct Solved {
    std::vector<Vec> points;
    double parameter;
    Vec start;
    Vec end;
};

auto newton(const Field& f, const ConnectionGuess& guess, Vec p) -> Result<Solved> {
    const std::size_t n = f.system.state.size();
    const std::size_t segments = guess.points.size() - 1;
    const std::size_t unknowns = (segments + 1) * n + 1;
    const double step_time = guess.time / static_cast<double>(segments);
    const std::size_t middle = segments / 2;
    Solved s{guess.points, p[f.which], guess.start, guess.end};
    const Vec pin = guess.points[middle];
    return f.rate(pin, p).and_then([&](const auto& direction) -> Result<Solved> {
        std::size_t steps = 0;
        // The change of the parameter that moves the points by their own size within a segment, from its
        // effect on the rates: a flow that contracts would hide it.
        double influence = 0.0;
        return try_for_each(guess.points, [&](const Vec& x) -> Result<void> {
            return f.scaled(f.values(f.by_parameter, x, p)).transform([&](const auto& effect) { influence = std::max(influence, step_time * length(effect)); });
        }).and_then([&]() -> Result<Solved> {
            const double unit = influence > 0.0 && std::isfinite(1.0 / influence) ? 1.0 / influence : 1.0;
            for (int iteration = 0; iteration < 25; ++iteration) {
                p[f.which] = s.parameter;
                const auto start = equilibrium(f, s.start, p);
                const auto end = equilibrium(f, s.end, p);
                if (!start || !end) {
                    return make_error<Solved>(!start ? start.error() : end.error());
                }
                s.start = *start;
                s.end = *end;
                const auto a0 = f.linear(s.start, p);
                const auto a1 = f.linear(s.end, p);
                if (!a0 || !a1) {
                    return make_error<Solved>(!a0 ? a0.error() : a1.error());
                }
                const auto stable = projector_rows(*a0, -1.0);
                const auto unstable = projector_rows(*a1, 1.0);
                if (!stable || !unstable) {
                    return make_error<Solved>(!stable ? stable.error() : unstable.error());
                }
                // The orbit needs a way out of the start and a way into the end.
                if (stable->size() + unstable->size() != n || stable->size() == n || unstable->size() == n) {
                    return make_error<Solved>(MathError::domain_error);
                }
                // The equilibria move with the parameter.
                const double h = 1e-6 * (unit + std::abs(s.parameter));
                Vec moved = p;
                moved[f.which] += h;
                const auto start_moved = equilibrium(f, s.start, moved);
                const auto end_moved = equilibrium(f, s.end, moved);
                if (!start_moved || !end_moved) {
                    return make_error<Solved>(!start_moved ? start_moved.error() : end_moved.error());
                }

                Matrix jacobian = zeros(unknowns, unknowns);
                Matrix residual = zeros(unknowns, 1);
                std::size_t equation = 0;
                const std::size_t last_column = unknowns - 1;
                for (std::size_t k = 0; k < segments; ++k) {
                    const auto flow = run(f, p, s.points[k], step_time, true);
                    if (!flow) {
                        return make_error<Solved>(flow.error());
                    }
                    steps += flow->steps;
                    if (steps > kStepBudget * segments) {
                        return make_error<Solved>(MathError::not_converged);
                    }
                    for (std::size_t i = 0; i < n; ++i, ++equation) {
                        for (std::size_t j = 0; j < n; ++j) {
                            const std::size_t here = k * n + j;
                            const std::size_t next = here + n;
                            jacobian[equation][here] = flow->by_start[i][j];
                            jacobian[equation][next] = i == j ? -1.0 : 0.0;
                        }
                        jacobian[equation][last_column] = flow->by_parameter[i];
                        const std::size_t following = k + 1;
                        residual[equation][0] = flow->end[i] - s.points[following][i];
                    }
                }
                const auto boundary = [&](const Matrix& rows, std::size_t point, const Vec& rest, const Vec& shifted) {
                    for (const Vec& u : rows) {
                        for (std::size_t j = 0; j < n; ++j) {
                            const std::size_t column = point * n + j;
                            jacobian[equation][column] = u[j];
                            jacobian[equation][last_column] -= u[j] * (shifted[j] - rest[j]) / h;
                            residual[equation][0] += u[j] * (s.points[point][j] - rest[j]);
                        }
                        ++equation;
                    }
                };
                boundary(*stable, 0, s.start, *start_moved);
                boundary(*unstable, segments, s.end, *end_moved);
                for (std::size_t j = 0; j < n; ++j) {
                    const std::size_t column = middle * n + j;
                    jacobian[equation][column] = direction[j];
                    residual[equation][0] += direction[j] * (s.points[middle][j] - pin[j]);
                }
                const auto step = solve(std::move(jacobian), std::move(residual));
                if (!step) {
                    return make_error<Solved>(step.error());
                }
                double size = std::abs(step->back()[0]) / unit;
                for (const Vec& v : *step | std::views::take(last_column)) {
                    size = std::max(size, std::abs(v[0]));
                }
                // Far from the solution a full step can throw the points anywhere.
                const double damping = std::min(1.0, 0.5 / std::max(size, 1e-300));
                for (std::size_t k = 0; k <= segments; ++k) {
                    for (std::size_t j = 0; j < n; ++j) {
                        const std::size_t column = k * n + j;
                        s.points[k][j] -= damping * (*step)[column][0];
                    }
                }
                s.parameter -= damping * (*step)[last_column][0];
                if (size <= 1e-9) {
                    // Staying at the equilibrium also satisfies the equations, for any parameter.
                    const auto at_rest = [&](const Vec& x) {
                        Vec d = x;
                        std::ranges::transform(d, s.start, d.begin(), std::minus{});
                        return length(d) < 1e-6;
                    };
                    return std::ranges::all_of(s.points, at_rest) ? make_error<Solved>(MathError::not_converged)
                                                                  : Result<Solved>{std::move(s)};
                }
                if (!(size < 1e6)) {
                    break;
                }
            }
            return make_error<Solved>(MathError::not_converged);
        });
    });
}

auto shape_ok(const std::vector<Vec>& points, std::size_t n) -> bool {
    return std::ranges::all_of(points, [n](const Vec& x) { return x.size() == n && finite(x); });
}

}  // namespace

auto find_connecting_orbit(const SymbolicSystem& system, const ConnectionGuess& guess,
                           std::span<const double> parameters, std::size_t which) -> Result<ConnectingOrbit> {
    using Out = ConnectingOrbit;
    const std::size_t n = system.state.size();
    if (n == 0 || system.equations.size() != n || parameters.size() != system.parameters.size() ||
        which >= parameters.size() || !finite(parameters) || guess.points.size() < 5 || !(guess.time > 0.0) ||
        !std::isfinite(guess.time) || guess.start.size() != n || guess.end.size() != n || !finite(guess.start) ||
        !finite(guess.end) || !shape_ok(guess.points, n)) {
        return make_error<Out>(MathError::domain_error);
    }
    if (n > kMaxStates || guess.points.size() > kMaxSegments + 1) {
        return make_error<Out>(MathError::not_implemented);
    }
    const Vec p(parameters.begin(), parameters.end());
    auto states = guess.points;
    states.push_back(guess.start);
    states.push_back(guess.end);
    return make_field(system, which, scales(n, states)).and_then([&](const Field& f) {
        ConnectionGuess first{{}, guess.time, f.into(guess.start), f.into(guess.end)};
        for (const Vec& x : guess.points) {
            first.points.push_back(f.into(x));
        }
        return newton(f, first, p).and_then([&](const Solved& full) {
            // Again without the two end segments.
            const auto segments = static_cast<double>(guess.points.size() - 1);
            const ConnectionGuess shorter{{full.points.begin() + 1, full.points.end() - 1},
                                          guess.time * (segments - 2.0) / segments,
                                          full.start,
                                          full.end};
            Vec q = p;
            q[which] = full.parameter;
            return newton(f, shorter, q).transform([&](const Solved& cut) {
                const auto distance = [&f](const Vec& a, const Vec& b) {
                    Vec d = a;
                    std::ranges::transform(d, b, d.begin(), std::minus{});
                    return length(f.out_of(d));
                };
                std::vector<Vec> points;
                for (const Vec& x : full.points) {
                    points.push_back(f.out_of(x));
                }
                return Out{std::move(points),
                           guess.time,
                           full.parameter,
                           f.out_of(full.start),
                           f.out_of(full.end),
                           distance(full.points.front(), full.start),
                           distance(full.points.back(), full.end),
                           std::abs(full.parameter - cut.parameter)};
            });
        });
    });
}

auto homoclinic_guess_from_orbit(const SymbolicSystem& system, std::span<const double> point, double period,
                                 std::span<const double> equilibrium_point, std::span<const double> parameters,
                                 std::size_t segments) -> Result<ConnectionGuess> {
    using Out = ConnectionGuess;
    const std::size_t n = system.state.size();
    if (n == 0 || system.equations.size() != n || point.size() != n || equilibrium_point.size() != n ||
        parameters.size() != system.parameters.size() || !finite(point) || !finite(equilibrium_point) ||
        !finite(parameters) || !(period > 0.0) || !std::isfinite(period) || segments < 4) {
        return make_error<Out>(MathError::domain_error);
    }
    if (n > kMaxStates || segments > kMaxSegments) {
        return make_error<Out>(MathError::not_implemented);
    }
    const Vec p(parameters.begin(), parameters.end());
    const Vec given(point.begin(), point.end());
    const Vec rest(equilibrium_point.begin(), equilibrium_point.end());
    Field f{system, 0, {}, {}, {}, Vec(n, 1.0)};
    f.program = compiled(f);
    return f.rate(given, p).and_then([&](const auto& rate) -> Result<Out> {
        // A coordinate that is 0 in both points takes the size it reaches in a part of the period.
        Vec sizes = rate;
        for (std::size_t i = 0; i < n; ++i) {
            const double known = std::max(std::abs(given[i]), std::abs(rest[i]));
            sizes[i] = known > 0.0 ? known : sizes[i] * (period / 16.0);
        }
        f.scale = scales(n, {sizes});
        if (!finite(f.scale)) {
            return make_error<Out>(MathError::overflow);
        }
        const Vec target = f.into(rest);
        const auto away = [&](const Vec& x) {
            Vec d = x;
            std::ranges::transform(d, target, d.begin(), std::minus{});
            return length(d);
        };
        // Where on the orbit is it closest to the equilibrium?
        const double fine = period / 256.0;
        Vec x = f.into(given);
        Vec closest = x;
        return try_for_each(std::views::iota(0, 256), [&](int k) -> Result<void> {
            return run(f, p, x, fine, false).transform([&](const auto& next) {
                x = next.end;
                if (away(x) < away(closest)) {
                    closest = x;
                }
            });
        }).and_then([&]() -> Result<Out> {
            Out out{{closest}, period, rest, rest};
            return try_for_each(std::views::iota(0UZ, segments), [&](std::size_t k) -> Result<void> {
                return run(f, p, out.points.back(), period / static_cast<double>(segments), false).transform([&](const auto& next) { out.points.push_back(next.end); });
            }).and_then([&]() -> Result<Out> {
                for (Vec& at : out.points) {
                    at = f.out_of(at);
                }
                return std::move(out);
            });
        });
    });
}

}  // namespace nimblecas
