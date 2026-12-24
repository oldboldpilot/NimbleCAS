// Implementation of nimblecas.orbit_families.
// @author Olumuyiwa Oluwasanmi

module nimblecas.orbit_families;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.odesolve;
import nimblecas.nlsolve;
import nimblecas.floquet;
import nimblecas.eigensolve;
import nimblecas.bifurcation;

namespace nimblecas::astro {

namespace {

using Values = std::vector<double>;
constexpr double kPi = std::numbers::pi;

auto finite(double v) -> bool { return std::isfinite(v); }
auto finite_state(const State& s) -> bool {
    return std::ranges::all_of(s.r, finite) && std::ranges::all_of(s.v, finite);
}
auto valid_mu(double mu) -> bool { return mu > 0.0 && mu <= 0.5; }

auto flat(const State& s) -> std::array<double, 6> { return {s.r[0], s.r[1], s.r[2], s.v[0], s.v[1], s.v[2]}; }
auto state_at(std::span<const double> y, std::size_t node) -> State {
    const auto p = y.subspan(6 * node, 6);
    return {{p[0], p[1], p[2]}, {p[3], p[4], p[5]}};
}

// The gradient of the Jacobi constant: twice that of the potential, which is the acceleration at
// rest, and minus twice the velocity.
auto jacobi_gradient(const State& s, double mu) -> Result<std::array<double, 6>> {
    return cr3bp_rate({s.r, {}}, mu).transform([&](const std::array<double, 6>& d) {
        return std::array<double, 6>{2.0 * d[3],     2.0 * d[4],     2.0 * d[5],
                                     -2.0 * s.v[0], -2.0 * s.v[1], -2.0 * s.v[2]};
    });
}

// Levenberg-Marquardt on a residual and Jacobian that may refuse: a refusal stops the solve.
struct Problem {
    std::function<Result<Values>(std::span<const double>)> residual;
    std::function<Result<Values>(std::span<const double>)> jacobian;
    std::size_t rows = 0;
};

constexpr double kLongestPeriod = 20.0;  // of a guess
// Of one arc in a correction: a trial that needs more grazes a primary and leads nowhere, and forty of
// them would take minutes in a debug build.
constexpr std::size_t kArcSteps = 2000;

// What the integrations of one correction may cost, in evaluations of the field. A correction that
// succeeds takes far less; a guess that passes close to a primary, or lies far away, where the
// frame turns fast, would otherwise be followed for many seconds.
constexpr std::size_t kWork = 600'000;
// The transition matrix, 42 components, against the state alone.
constexpr std::size_t kTransition = 5;

// cr3bp_propagate, with its evaluations added to `work`; not_converged once that is used up.
auto propagate(const State& state, double t, double mu, std::size_t& work) -> Result<State> {
    if (work > kWork) {
        return make_error<State>(MathError::not_converged);
    }
    if (t == 0.0) {
        return state;
    }
    const OdeRhs field = [&](double, std::span<const double> y, std::span<double> out) -> Result<void> {
        ++work;
        return cr3bp_rate(state_at(y, 0), mu).transform([&](const std::array<double, 6>& rate) {
            std::ranges::copy(rate, out.begin());
        });
    };
    const OdeOptions options{.method = OdeMethod::dop853, .relative = 1e-13, .absolute = 1e-13, .max_steps = kArcSteps};
    return solve_ivp(field, 0.0, flat(state), t, options).and_then([](const OdeSolution& run) -> Result<State> {
        const State out = state_at(run.final_state(), 0);
        return finite_state(out) ? Result<State>{out} : make_error<State>(MathError::overflow);
    });
}

auto least_squares(const Problem& p, const Values& start, double accept, std::size_t iterations)
    -> Result<Values> {
    const auto bad = [](std::size_t size) { return Values(size, std::numeric_limits<double>::quiet_NaN()); };
    // A trial point that cannot be integrated costs a whole step budget, and a hopeless guess
    // would try hundreds: give up after a few.
    std::size_t refusals = 0;
    std::size_t evaluations = 0;
    const nlsolve::ResidualFn f = [&](std::span<const double> x) {
        if (refusals > 5 || ++evaluations > 4 * iterations) {
            return bad(p.rows);
        }
        const auto r = p.residual(x);
        refusals += r ? 0 : 1;
        return r ? *r : bad(p.rows);
    };
    const nlsolve::JacobianFn j = [&](std::span<const double> x) {
        const auto r = p.jacobian(x);
        return r ? *r : bad(p.rows * x.size());
    };
    return nlsolve::levenberg_marquardt(f, j, start, {.tol = 0.1 * accept, .max_iter = iterations}, 1e-6)
        .and_then([&](const nlsolve::SolveResult& s) -> Result<Values> {
            if (!(s.residual_norm <= accept)) {
                return make_error<Values>(MathError::not_converged);
            }
            return s.x;
        });
}

auto put(Values& jacobian, std::size_t columns, std::size_t row, std::size_t column, double value) -> void {
    const std::size_t at = row * columns + column;
    jacobian.at(at) += value;
}

}  // namespace

auto correct_orbit(const State& guess, double period, double mu, std::size_t arcs, std::optional<double> jacobi)
    -> Result<PeriodicOrbit> {
    using Out = PeriodicOrbit;
    if (!valid_mu(mu) || !finite_state(guess) || !(period > 0.0 && period <= kLongestPeriod) || arcs < 1 || arcs > 20 ||
        (jacobi && !finite(*jacobi))) {
        return make_error<Out>(MathError::domain_error);
    }
    const std::size_t unknowns = 6 * arcs + 1;
    const std::size_t last = 6 * arcs;
    Values start(unknowns, period);
    const double arc = period / static_cast<double>(arcs);
    return try_for_each(std::views::iota(0UZ, arcs), [&](std::size_t k) -> Result<void> {
        return cr3bp_propagate(guess, arc * static_cast<double>(k), mu).transform([&](const auto& node) { std::ranges::copy(flat(node), std::span<double>{start}.subspan(6 * k, 6).begin()); });
    }).and_then([&] { return cr3bp_rate(guess, mu); }).and_then([&](const auto& along) -> Result<PeriodicOrbit> {
        const std::array<double, 6> origin = flat(guess);
        const std::size_t rows = 6 * arcs + (jacobi ? 2 : 1);
        std::size_t work = 0;
        std::size_t trial = 0;  // the work of the latest residual
        Problem p;
        p.rows = rows;
        p.residual = [&](std::span<const double> x) -> Result<Values> {
            // Newton's step may ask for any time.
            if (!(std::abs(x[last]) <= 2.0 * kLongestPeriod)) {
                return make_error<Values>(MathError::not_converged);
            }
            Values out(rows, 0.0);
            const std::size_t before = work;
            const double span = x[last] / static_cast<double>(arcs);
            return try_for_each(std::views::iota(0UZ, arcs), [&](std::size_t k) -> Result<void> {
                return propagate(state_at(x, k), span, mu, work).transform([&](const auto& end) {
                    const std::array<double, 6> reached = flat(end);
                    const std::size_t next = 6 * ((k + 1) % arcs);
                    for (std::size_t i = 0; i < 6; ++i) {
                        const std::size_t row = 6 * k + i;
                        const std::size_t of = next + i;
                        out.at(row) = reached.at(i) - x[of];
                    }
                });
            }).and_then([&]() -> Result<Values> {
                trial = work - before;
                for (std::size_t i = 0; i < 6; ++i) {
                    out.at(last) += (x[i] - origin.at(i)) * along.at(i);
                }
                if (jacobi) {
                    return jacobi_constant(state_at(x, 0), mu).transform([&](double c) {
                        out.back() = c - *jacobi;
                        return std::move(out);
                    });
                }
                return std::move(out);
            });
        };
        p.jacobian = [&](std::span<const double> x) -> Result<Values> {
            work += kTransition * trial;
            Values out(rows * unknowns, 0.0);
            const double span = x[last] / static_cast<double>(arcs);
            return try_for_each(std::views::iota(0UZ, arcs), [&](std::size_t k) -> Result<void> {
                return cr3bp_transition(state_at(x, k), span, mu, kArcSteps).and_then([&](const auto& whole) -> Result<void> {
                    return cr3bp_rate(whole.state, mu).transform([&](const auto& rate) {
                        const std::size_t next = 6 * ((k + 1) % arcs);
                        for (std::size_t i = 0; i < 6; ++i) {
                            const std::size_t row = 6 * k + i;
                            for (std::size_t j = 0; j < 6; ++j) {
                                put(out, unknowns, row, 6 * k + j, whole.transition.at(i).at(j));
                            }
                            put(out, unknowns, row, next + i, -1.0);
                            put(out, unknowns, row, last, rate.at(i) / static_cast<double>(arcs));
                        }
                    });
                });
            }).and_then([&]() -> Result<Values> {
                for (std::size_t i = 0; i < 6; ++i) {
                    put(out, unknowns, last, i, along.at(i));
                }
                if (jacobi) {
                    return jacobi_gradient(state_at(x, 0), mu).transform([&](const std::array<double, 6>& g) {
                        for (std::size_t j = 0; j < 6; ++j) {
                            put(out, unknowns, rows - 1, j, g.at(j));
                        }
                        return std::move(out);
                    });
                }
                return std::move(out);
            });
        };
        return least_squares(p, start, 1e-9, 40).and_then([&](const Values& x) -> Result<Out> {
            // An equilibrium satisfies the equations with any period.
            return cr3bp_rate(state_at(x, 0), mu).and_then([&](const std::array<double, 6>& rate) -> Result<Out> {
                if (!(std::hypot(rate[0], rate[1], rate[2]) > 1e-7) || !(x.back() > 1e-3)) {
                    return make_error<Out>(MathError::not_converged);
                }
                return periodic_orbit(state_at(x, 0), x.back(), mu);
            });
        });
    });
}

namespace {

// The restricted problem with a term along the gradient of the Jacobi constant that vanishes where
// the constant is c. Its periodic orbits are those of the problem with that constant, each of them
// isolated, which is what continuation in c needs.
auto steered_system() -> Result<SymbolicSystem> {
    const auto sym = [](std::string name) { return Expr::symbol(std::move(name)); };
    const auto num = [](std::int64_t v) { return Expr::integer(v); };
    const auto sum = [](std::vector<Expr> t) { return Expr::sum(std::move(t)); };
    const auto times = [](std::vector<Expr> f) { return Expr::product(std::move(f)); };
    const auto squared = [&](const Expr& e) { return Expr::power(e, num(2)); };
    const auto minus = [&](const Expr& e) { return times({num(-1), e}); };
    return Expr::rational(-1, 2).and_then([&](const Expr& half) {
        return Expr::rational(-3, 2).transform([&](const Expr& cube) {
            const Expr x = sym("x");
            const Expr y = sym("y");
            const Expr z = sym("z");
            const Expr vx = sym("vx");
            const Expr vy = sym("vy");
            const Expr vz = sym("vz");
            const Expr mu = sym("mu");
            const Expr rest = sum({num(1), minus(mu)});
            const Expr x1 = sum({x, mu});
            const Expr x2 = sum({x, minus(rest)});
            const Expr d1 = sum({squared(x1), squared(y), squared(z)});
            const Expr d2 = sum({squared(x2), squared(y), squared(z)});
            const Expr k1 = times({rest, Expr::power(d1, cube)});
            const Expr k2 = times({mu, Expr::power(d2, cube)});
            const Expr ax = sum({x, minus(times({k1, x1})), minus(times({k2, x2}))});
            const Expr ay = sum({y, minus(times({k1, y})), minus(times({k2, y}))});
            const Expr az = sum({minus(times({k1, z})), minus(times({k2, z}))});
            const Expr jacobi =
                sum({squared(x), squared(y), times({num(2), rest, Expr::power(d1, half)}),
                     times({num(2), mu, Expr::power(d2, half)}), times({mu, rest}), minus(squared(vx)),
                     minus(squared(vy)), minus(squared(vz))});
            const Expr off = sum({sym("c"), minus(jacobi)});
            const auto steer = [&](const Expr& rate, const Expr& slope) {
                return sum({rate, times({num(2), off, slope})});
            };
            return SymbolicSystem{
                {steer(vx, ax), steer(vy, ay), steer(vz, az), steer(sum({ax, times({num(2), vy})}), minus(vx)),
                 steer(sum({ay, times({num(-2), vx})}), minus(vy)), steer(az, minus(vz))},
                {"x", "y", "z", "vx", "vy", "vz"},
                {"mu", "c"}};
        });
    });
}

// Real exactly when the two indices are real or conjugate: what changes sign at a bifurcation.
auto tests_of(const PeriodicOrbit& o) -> std::array<double, 3> {
    const double sum = o.stability[0] + o.stability[1];
    const double product =
        o.stability[0] * o.stability[1] + o.stability_imaginary * o.stability_imaginary;
    return {product - sum + 1.0, product + sum + 1.0, sum * sum - 4.0 * product};
}

// Bisection on the Jacobi constant for the zero of a test function between two members.
auto refined(const PeriodicOrbit& low, const PeriodicOrbit& high, double mu, std::size_t test)
    -> std::pair<double, double> {
    PeriodicOrbit a = low;
    PeriodicOrbit b = high;
    for (int i = 0; i < 8; ++i) {
        State guess;
        for (std::size_t c = 0; c < 3; ++c) {
            guess.r.at(c) = 0.5 * (a.state.r.at(c) + b.state.r.at(c));
            guess.v.at(c) = 0.5 * (a.state.v.at(c) + b.state.v.at(c));
        }
        const auto middle = correct_orbit(guess, 0.5 * (a.period + b.period), mu, 4, 0.5 * (a.jacobi + b.jacobi));
        if (!middle) {
            break;
        }
        ((tests_of(*middle).at(test) > 0.0) == (tests_of(a).at(test) > 0.0) ? a : b) = *middle;
    }
    const double u = tests_of(a).at(test);
    const double v = tests_of(b).at(test);
    const double share = u != v ? std::clamp(u / (u - v), 0.0, 1.0) : 0.5;
    return {a.jacobi + share * (b.jacobi - a.jacobi), a.period + share * (b.period - a.period)};
}

auto events_of(const std::vector<PeriodicOrbit>& members, double mu) -> std::vector<FamilyEvent> {
    std::vector<FamilyEvent> out;
    for (std::size_t k = 0; k + 1 < members.size(); ++k) {
        const PeriodicOrbit& a = members.at(k);
        const PeriodicOrbit& b = members.at(k + 1);
        const auto before = tests_of(a);
        const auto after = tests_of(b);
        // The turn of the Jacobi constant around this step.
        const bool turns =
            (k > 0 && (a.jacobi - members.at(k - 1).jacobi) * (b.jacobi - a.jacobi) < 0.0) ||
            (k + 2 < members.size() && (members.at(k + 2).jacobi - b.jacobi) * (b.jacobi - a.jacobi) < 0.0);
        const std::array kinds{turns ? FamilyBifurcation::fold : FamilyBifurcation::branch,
                               FamilyBifurcation::period_doubling, FamilyBifurcation::krein};
        for (std::size_t test = 0; test < 3; ++test) {
            if ((before.at(test) > 0.0) == (after.at(test) > 0.0)) {
                continue;
            }
            const auto [jacobi, period] =
                turns ? std::pair{0.5 * (a.jacobi + b.jacobi), 0.5 * (a.period + b.period)}
                      : refined(a, b, mu, test);
            out.push_back({kinds.at(test), k, jacobi, period});
        }
    }
    return out;
}

}  // namespace

auto continue_orbit_family(const PeriodicOrbit& orbit, double mu, const FamilyOptions& options)
    -> Result<OrbitFamily> {
    using Out = OrbitFamily;
    if (!valid_mu(mu) || !finite_state(orbit.state) || !(orbit.period > 0.0) || !finite(orbit.jacobi) ||
        !(options.step > 0.0 && options.step <= options.max_step && options.max_step <= 1.0) ||
        options.members == 0 || options.members > 200 || (options.direction != 1 && options.direction != -1)) {
        return make_error<Out>(MathError::domain_error);
    }
    return periodic_orbit(orbit.state, orbit.period, mu).and_then([&](const auto&) -> Result<Out> {
        const auto start = flat(orbit.state);
        const std::array<double, 2> parameters{mu, orbit.jacobi};
        return steered_system()
            .and_then([&](const SymbolicSystem& system) {
                return continue_periodic_orbits(system, start, orbit.period, parameters, 1,
                                                {.step = options.step,
                                                 .min_step = 0.125 * options.step,
                                                 .max_step = options.max_step,
                                                 .max_points = options.members + 1,
                                                 .direction = options.direction});
            })
            .and_then([&](const OrbitBranch& branch) -> Result<Out> {
                Out out;
                for (const OrbitPoint& point : branch.points) {
                    const State at = state_at(point.point, 0);
                    const auto member = correct_orbit(at, point.period, mu, 4, point.parameter);
                    // At a fold the constant alone does not fix the orbit.
                    const auto kept = member ? member : periodic_orbit(at, point.period, mu);
                    if (!kept) {
                        break;
                    }
                    out.members.push_back(*kept);
                }
                if (out.members.size() < 2) {
                    return make_error<Out>(MathError::not_converged);
                }
                out.events = events_of(out.members, mu);
                return out;
            });
    });
}

// --- Invariant tori ------------------------------------------------------------------------------

namespace {

// Trigonometric interpolation on n equally spaced points, n odd: the weight of point k at angle a,
// and its derivative.
auto weight(double a, std::size_t k, std::size_t n) -> std::pair<double, double> {
    const double d = a - 2.0 * kPi * static_cast<double>(k) / static_cast<double>(n);
    double value = 1.0;
    double slope = 0.0;
    for (std::size_t m = 1; 2 * m < n; ++m) {
        const double order = static_cast<double>(m);
        value += 2.0 * std::cos(order * d);
        slope -= 2.0 * order * std::sin(order * d);
    }
    return {value / static_cast<double>(n), slope / static_cast<double>(n)};
}

struct Centre {
    std::array<double, 6> real{};
    std::array<double, 6> imaginary{};
    double angle = 0.0;
};

// A multiplier on the unit circle away from 1 and -1, and its eigenvector.
auto centre_of(const PeriodicOrbit& orbit) -> Result<Centre> {
    Values m;
    for (const auto& row : orbit.monodromy) {
        m.insert(m.end(), row.begin(), row.end());
    }
    return floquet_multipliers(m, 6).and_then([&](const std::vector<std::complex<double>>& values)
                                                  -> Result<Centre> {
        const auto found = std::ranges::find_if(values, [](std::complex<double> z) {
            return std::abs(std::abs(z) - 1.0) < 1e-5 && z.imag() > 1e-3;
        });
        if (found == values.end()) {
            return make_error<Centre>(MathError::domain_error);
        }
        // Inverse iteration with a shift a little off the eigenvalue.
        const ComplexDouble shift = *found * ComplexDouble{1.0 + 1e-9, 1e-9};
        DenseMatrix a(6, 6);
        for (std::size_t i = 0; i < 6; ++i) {
            for (std::size_t j = 0; j < 6; ++j) {
                a(i, j) = orbit.monodromy.at(i).at(j) - (i == j ? shift : ComplexDouble{0.0});
            }
        }
        Result<ComplexVector> vector = ComplexVector(6, ComplexDouble{1.0, 0.5});
        for (int pass = 0; pass < 3; ++pass) {
            vector = vector.and_then([&](const ComplexVector& v) { return solve_linear(a, v); })
                         .and_then([](ComplexVector v) -> Result<ComplexVector> {
                             double size = 0.0;
                             for (const ComplexDouble& entry : v) {
                                 size = std::hypot(size, std::abs(entry));
                             }
                             if (!(size > 0.0) || !finite(size)) {
                                 return make_error<ComplexVector>(MathError::not_converged);
                             }
                             for (ComplexDouble& entry : v) {
                                 entry /= size;
                             }
                             return v;
                         });
        }
        return vector.and_then([&](const auto& vector) -> Result<Centre> {
            Centre out;
            out.angle = std::arg(*found);
            for (std::size_t i = 0; i < 6; ++i) {
                out.real.at(i) = vector.at(i).real();
                out.imaginary.at(i) = vector.at(i).imag();
            }
            return std::move(out);
        });
    });
}

}  // namespace

auto torus_state(const InvariantTorus& torus, double angle) -> Result<State> {
    const std::size_t n = torus.curve.size();
    if (n % 2 == 0 || n > 1001 || !finite(angle)) {
        return make_error<State>(MathError::domain_error);
    }
    State out;
    for (std::size_t k = 0; k < n; ++k) {
        const double w = weight(std::remainder(angle, 2.0 * kPi), k, n).first;
        for (std::size_t c = 0; c < 3; ++c) {
            out.r.at(c) += w * torus.curve.at(k).r.at(c);
            out.v.at(c) += w * torus.curve.at(k).v.at(c);
        }
    }
    if (!finite_state(out)) {
        return make_error<State>(MathError::overflow);
    }
    return out;
}

auto quasi_periodic_orbit(const PeriodicOrbit& orbit, double mu, double amplitude, std::size_t nodes)
    -> Result<InvariantTorus> {
    using Out = InvariantTorus;
    if (!valid_mu(mu) || !finite_state(orbit.state) || !(orbit.period > 0.0 && orbit.period <= 20.0) ||
        !(amplitude > 0.0 && amplitude <= 0.2) || nodes < 5 || nodes > 41 || nodes % 2 == 0) {
        return make_error<Out>(MathError::domain_error);
    }
    return periodic_orbit(orbit.state, orbit.period, mu).and_then(centre_of).and_then([&](const auto& centre) -> Result<Out> {
        const std::size_t n = nodes;
        const std::size_t unknowns = 6 * n + 2;
        const std::size_t rows = 6 * n + 4;
        const std::size_t time = 6 * n;
        const std::size_t turn = 6 * n + 1;
        const std::array<double, 6> base = flat(orbit.state);

        // The linear torus: base + amplitude (a cos - b sin), with |a|^2 + |b|^2 = 2.
        double size = 0.0;
        for (std::size_t i = 0; i < 6; ++i) {
            size = std::hypot(size, centre.real.at(i), centre.imaginary.at(i));
        }
        const double scale = std::numbers::sqrt2 / size;
        Values start(unknowns, 0.0);
        Values wave(6 * n, 0.0);   // the departure of the linear torus
        Values slope(6 * n, 0.0);  // its derivative in the angle
        Values flow(6 * n, 0.0);
        return try_for_each(std::views::iota(0UZ, n), [&](std::size_t k) -> Result<void> {
            const double theta = 2.0 * kPi * static_cast<double>(k) / static_cast<double>(n);
            for (std::size_t i = 0; i < 6; ++i) {
                const std::size_t at = 6 * k + i;
                const double a = scale * centre.real.at(i);
                const double b = scale * centre.imaginary.at(i);
                wave.at(at) = a * std::cos(theta) - b * std::sin(theta);
                slope.at(at) = -a * std::sin(theta) - b * std::cos(theta);
                start.at(at) = base.at(i) + amplitude * wave.at(at);
            }
            return cr3bp_rate(state_at(start, k), mu).transform([&](const auto& rate) { std::ranges::copy(rate, std::span<double>{flow}.subspan(6 * k, 6).begin()); });
        }).and_then([&]() -> Result<Out> {
            start.at(time) = orbit.period;
            start.at(turn) = centre.angle;
            const Values guess = start;
            const double share = 1.0 / static_cast<double>(n);

            Problem p;
            p.rows = rows;
            p.residual = [&](std::span<const double> x) -> Result<Values> {
                Values out(rows, 0.0);
                double jacobi = 0.0;
                return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
                    const State node = state_at(x, j);
                    return zip_results(cr3bp_propagate(node, x[time], mu), jacobi_constant(node, mu)).and_then(unpacked([&](const auto& end, const auto& c) -> Result<void> {
                        jacobi += share * c;
                        const std::array<double, 6> reached = flat(end);
                        const double theta = 2.0 * kPi * static_cast<double>(j) * share + x[turn];
                        for (std::size_t i = 0; i < 6; ++i) {
                            const std::size_t row = 6 * j + i;
                            out.at(row) = reached.at(i);
                            for (std::size_t k = 0; k < n; ++k) {
                                const std::size_t at = 6 * k + i;
                                out.at(row) -= weight(theta, k, n).first * x[at];
                            }
                        }
                        return {};
                    }));
                }).and_then([&]() -> Result<Values> {
                    double along_circle = 0.0;
                    double along_flow = 0.0;
                    double reach = 0.0;
                    for (std::size_t at = 0; at < 6 * n; ++at) {
                        along_circle += share * (x[at] - guess.at(at)) * slope.at(at);
                        along_flow += share * (x[at] - guess.at(at)) * flow.at(at);
                        reach += share * x[at] * wave.at(at);
                    }
                    out.at(time) = along_circle;
                    out.at(turn) = along_flow;
                    out.at(rows - 2) = reach - amplitude;
                    out.at(rows - 1) = jacobi - orbit.jacobi;
                    return std::move(out);
                });
            };
            p.jacobian = [&](std::span<const double> x) -> Result<Values> {
                Values out(rows * unknowns, 0.0);
                return try_for_each(std::views::iota(0UZ, n), [&](std::size_t j) -> Result<void> {
                    const State node = state_at(x, j);
                    return zip_results(cr3bp_transition(node, x[time], mu), jacobi_gradient(node, mu)).and_then(unpacked([&](const auto& whole, const auto& gradient) -> Result<void> {
                        return cr3bp_rate(whole.state, mu).transform([&](const auto& rate) {
                            const double theta = 2.0 * kPi * static_cast<double>(j) * share + x[turn];
                            for (std::size_t i = 0; i < 6; ++i) {
                                const std::size_t row = 6 * j + i;
                                for (std::size_t c = 0; c < 6; ++c) {
                                    put(out, unknowns, row, 6 * j + c, whole.transition.at(i).at(c));
                                }
                                put(out, unknowns, row, time, rate.at(i));
                                for (std::size_t k = 0; k < n; ++k) {
                                    const std::size_t at = 6 * k + i;
                                    const auto [w, dw] = weight(theta, k, n);
                                    put(out, unknowns, row, at, -w);
                                    put(out, unknowns, row, turn, -dw * x[at]);
                                }
                                put(out, unknowns, rows - 1, 6 * j + i, share * gradient.at(i));
                            }
                        });
                    }));
                }).and_then([&]() -> Result<Values> {
                    for (std::size_t at = 0; at < 6 * n; ++at) {
                        put(out, unknowns, time, at, share * slope.at(at));
                        put(out, unknowns, turn, at, share * flow.at(at));
                        put(out, unknowns, rows - 2, at, share * wave.at(at));
                    }
                    return std::move(out);
                });
            };
            return least_squares(p, start, 1e-9, 30).and_then([&](const Values& x) -> Result<Out> {
                Out out;
                for (std::size_t k = 0; k < n; ++k) {
                    out.curve.push_back(state_at(x, k));
                }
                out.period = x[time];
                out.rotation = std::remainder(x[turn], 2.0 * kPi);
                out.jacobi = orbit.jacobi;
                // Resolved when the highest harmonic is small beside the first.
                const auto harmonic = [&](std::size_t order) {
                    double total = 0.0;
                    for (std::size_t i = 0; i < 6; ++i) {
                        std::complex<double> sum = 0.0;
                        for (std::size_t k = 0; k < n; ++k) {
                            const std::size_t at = 6 * k + i;
                            sum += x[at] * std::polar(1.0, -2.0 * kPi * static_cast<double>(order * k) * share);
                        }
                        total = std::hypot(total, std::abs(sum) * share);
                    }
                    return total;
                };
                if (!(harmonic(n / 2) <= 1e-4 * harmonic(1))) {
                    return make_error<Out>(MathError::not_converged);
                }
                return out;
            });
        });
    });
}

// --- Manifolds -----------------------------------------------------------------------------------

namespace {

// The flight from a manifold departure to the section, if it arrives.
auto to_section(const State& from, double mu, Manifold which, SectionAxis axis, double value)
    -> std::optional<std::pair<State, double>> {
    const std::size_t c = axis == SectionAxis::x ? 0 : 1;
    const OdeRhs f = [mu](double, std::span<const double> y, std::span<double> d) -> Result<void> {
        return cr3bp_rate(state_at(y, 0), mu).transform([&](const std::array<double, 6>& rate) {
            std::ranges::copy(rate, d.begin());
        });
    };
    OdeOptions o;
    o.method = OdeMethod::dop853;
    o.relative = 1e-12;
    o.absolute = 1e-12;
    o.max_steps = 4000;
    o.continuous = false;
    o.events = {{.g = [c, value](double, std::span<const double> y) -> Result<double> { return y[c] - value; },
                 .terminal = true}};
    const auto run = solve_ivp(f, 0.0, flat(from), which == Manifold::unstable ? 20.0 : -20.0, o);
    if (!run || run->stop_reason() != OdeStop::terminal_event) {
        return std::nullopt;
    }
    const auto end = run->final_state();
    return std::pair{state_at(end, 0), run->final_time()};
}

constexpr double kLargestOffset = 0.1;  // beyond it the linear approximation has no meaning

// A point of a periodic orbit and the eigenvector of its manifold there, of unit length in position.
struct Anchor {
    double phase = 0.0;
    State state;
    std::array<double, 6> direction{};
};

// The anchor `time` later (or earlier).
auto carried(const Anchor& from, double time, double mu) -> Result<Anchor> {
    return cr3bp_transition(from.state, time, mu).and_then([&](const Propagation& there) -> Result<Anchor> {
        Anchor out{.phase = from.phase + time, .state = there.state};
        for (std::size_t i = 0; i < 6; ++i) {
            for (std::size_t j = 0; j < 6; ++j) {
                out.direction.at(i) += there.transition.at(i).at(j) * from.direction.at(j);
            }
        }
        const double length = std::hypot(out.direction[0], out.direction[1], out.direction[2]);
        if (!(length > 0.0) || !finite(length)) {
            return make_error<Anchor>(MathError::not_converged);
        }
        for (double& v : out.direction) {
            v /= length;
        }
        return out;
    });
}

auto displaced(const Anchor& a, double offset) -> State {
    State s = a.state;
    for (std::size_t i = 0; i < 3; ++i) {
        const std::size_t rate = 3 + i;
        s.r.at(i) += offset * a.direction.at(i);
        s.v.at(i) += offset * a.direction.at(rate);
    }
    return s;
}

// The departures from one manifold of an orbit, at `count` equal phases and at any other. Each is
// integrated from the nearest of those phases, not from the start of the orbit.
class Departures {
public:
    [[nodiscard]] static auto of(const PeriodicOrbit& orbit, double mu, Manifold which, std::size_t count)
        -> Result<Departures> {
        // The eigenvector itself, as a displacement of length one.
        return manifold_states(orbit, mu, which, 1.0, 1).and_then([&](const std::vector<State>& first) {
            Anchor start{.phase = 0.0, .state = orbit.state};
            const auto from = flat(orbit.state);
            std::ranges::transform(flat(first.front()), from, start.direction.begin(), std::minus{});
            Result<Departures> out = Departures{orbit.period, mu, which, {start}};
            while (out && out->anchors_.size() < count) {
                out = carried(out->anchors_.back(), orbit.period / static_cast<double>(count), mu)
                          .transform([&](const Anchor& next) {
                              out->anchors_.push_back(next);
                              return *std::move(out);
                          });
            }
            return out;
        });
    }

    [[nodiscard]] auto anchors() const -> const std::vector<Anchor>& { return anchors_; }
    [[nodiscard]] auto manifold() const -> Manifold { return which_; }
    [[nodiscard]] auto mass() const -> double { return mu_; }
    [[nodiscard]] auto at(double phase) const -> Result<Anchor> {
        const double time = phase - period_ * std::floor(phase / period_);
        const auto nearest =
            std::ranges::min_element(anchors_, {}, [time](const Anchor& a) { return std::abs(a.phase - time); });
        return carried(*nearest, time - nearest->phase, mu_);
    }

private:
    Departures(double period, double mu, Manifold which, std::vector<Anchor> anchors)
        : period_(period), mu_(mu), which_(which), anchors_(std::move(anchors)) {}

    double period_;
    double mu_;
    Manifold which_;
    std::vector<Anchor> anchors_;
};

// Where the manifold on the side of `offset` meets the section, from every anchor that arrives.
auto section_of(const Departures& departures, double offset, SectionAxis axis, double value)
    -> std::vector<SectionPoint> {
    std::vector<SectionPoint> out;
    for (const Anchor& a : departures.anchors()) {
        if (const auto end = to_section(displaced(a, offset), departures.mass(), departures.manifold(), axis, value)) {
            out.push_back({end->first, a.phase, end->second});
        }
    }
    return out;
}

auto distance(const Vec3& a, const Vec3& b) -> double {
    return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]);
}

}  // namespace

auto manifold_section(const PeriodicOrbit& orbit, double mu, Manifold which, double offset, std::size_t count,
                      SectionAxis axis, double value) -> Result<std::vector<SectionPoint>> {
    using Out = std::vector<SectionPoint>;
    if (!finite(value) || count == 0 || count > 200 || !(std::abs(offset) <= kLargestOffset) || offset == 0.0) {
        return make_error<Out>(MathError::domain_error);
    }
    return Departures::of(orbit, mu, which, count).transform([&](const Departures& departures) {
        return section_of(departures, offset, axis, value);
    });
}

namespace {

// One side of a manifold: its departures, the signed offset and where they meet the section.
struct Branch {
    std::reference_wrapper<const Departures> departures;
    double offset = 0.0;
    std::vector<SectionPoint> points;
};

auto connection_of_branches(const Branch& out_branch, const Branch& in_branch, SectionAxis axis, double value)
    -> Result<ManifoldConnection> {
    using Out = ManifoldConnection;
    struct Pair {
        double cost;
        std::size_t a;
        std::size_t b;
    };
    std::vector<Pair> pairs;
    for (std::size_t a = 0; a < out_branch.points.size(); ++a) {
        for (std::size_t b = 0; b < in_branch.points.size(); ++b) {
            const State& s = out_branch.points.at(a).state;
            const State& e = in_branch.points.at(b).state;
            pairs.push_back({distance(s.r, e.r) * 4.0 + distance(s.v, e.v), a, b});
        }
    }
    std::ranges::sort(pairs, {}, &Pair::cost);
    const std::size_t other = axis == SectionAxis::x ? 1 : 0;
    const auto land = [&](const Branch& branch, double phase) -> Result<SectionPoint> {
        const Departures& departures = branch.departures;
        return departures.at(phase).and_then([&](const Anchor& a) -> Result<SectionPoint> {
            const auto end =
                to_section(displaced(a, branch.offset), departures.mass(), departures.manifold(), axis, value);
            if (!end) {
                return make_error<SectionPoint>(MathError::not_converged);
            }
            return SectionPoint{end->first, phase, end->second};
        });
    };
    // How the place in the section moves with the phase at `here`: the secant to the last point, or
    // where that is no use a difference, which costs an integration.
    const auto slope = [&](const Branch& branch, const SectionPoint& here,
                           const std::optional<SectionPoint>& last) -> Result<std::array<double, 2>> {
        const auto between = [&](const SectionPoint& there) {
            const double step = there.phase - here.phase;
            return std::array{(there.state.r.at(other) - here.state.r.at(other)) / step,
                              (there.state.r[2] - here.state.r[2]) / step};
        };
        constexpr double h = 1e-6;
        const double step = last ? std::abs(last->phase - here.phase) : 0.0;
        if (step >= h && step <= 1e-3) {
            return between(*last);
        }
        return land(branch, here.phase + h).transform(between);
    };
    std::optional<Out> best;
    for (std::size_t pick = 0; pick < std::min<std::size_t>(pairs.size(), 6); ++pick) {
        std::array<double, 2> phase{out_branch.points.at(pairs.at(pick).a).phase, in_branch.points.at(pairs.at(pick).b).phase};
        // Newton on the two positions within the section, with the least change of the phases.
        // A pair whose gap has stopped closing is given up: every step costs two to four integrations.
        double previous = std::numeric_limits<double>::infinity();
        int stalled = 0;
        std::optional<SectionPoint> last_a;
        std::optional<SectionPoint> last_b;
        for (int left = 14; left >= 0; --left) {
            const auto a = land(out_branch, phase[0]);
            const auto b = land(in_branch, phase[1]);
            if (!a || !b) {
                break;
            }
            const std::array<double, 2> miss{a->state.r.at(other) - b->state.r.at(other),
                                             a->state.r[2] - b->state.r[2]};
            const double gap = std::hypot(miss[0], miss[1]);
            stalled = gap < previous ? 0 : stalled + 1;
            previous = gap;
            if (stalled > 2) {
                break;
            }
            if (gap <= 1e-8) {
                const double impulse = distance(a->state.v, b->state.v);
                if (!best || impulse < best->delta_v) {
                    best = Out{*a, *b, distance(a->state.r, b->state.r), impulse};
                }
                break;
            }
            const auto from_a = slope(out_branch, *a, last_a);
            const auto from_b = slope(in_branch, *b, last_b);
            if (!from_a || !from_b) {
                break;
            }
            last_a = *a;
            last_b = *b;
            const std::array<double, 2>& first = *from_a;
            const std::array<double, 2> second{-from_b->at(0), -from_b->at(1)};
            const double det = first[0] * second[1] - second[0] * first[1];
            std::array<double, 2> move{};
            // In the plane z is zero throughout and only one equation remains.
            if (std::abs(det) > 1e-8 * (std::hypot(first[0], first[1]) * std::hypot(second[0], second[1]))) {
                move = {(miss[0] * second[1] - second[0] * miss[1]) / det,
                        (first[0] * miss[1] - miss[0] * first[1]) / det};
            } else {
                const double length = first[0] * first[0] + second[0] * second[0];
                if (!(length > 0.0)) {
                    break;
                }
                move = {miss[0] * first[0] / length, miss[0] * second[0] / length};
            }
            const double largest = std::max(std::abs(move[0]), std::abs(move[1]));
            constexpr double kStride = 0.05;
            // Too far for the steps that are left, even if the problem is half as steep on the way.
            if (largest > 2.0 * kStride * static_cast<double>(left)) {
                break;
            }
            const double damping = largest > kStride ? kStride / largest : 1.0;
            phase[0] -= damping * move[0];
            phase[1] -= damping * move[1];
        }
    }
    if (!best) {
        return make_error<Out>(MathError::not_converged);
    }
    return *best;
}

}  // namespace

auto manifold_connection(const PeriodicOrbit& from, const PeriodicOrbit& to, double mu, double offset,
                         SectionAxis axis, double value, std::size_t count) -> Result<ManifoldConnection> {
    using Out = ManifoldConnection;
    if (!finite(value) || count == 0 || count > 200 || !(std::abs(offset) <= kLargestOffset) || offset == 0.0) {
        return make_error<Out>(MathError::domain_error);
    }
    return Departures::of(from, mu, Manifold::unstable, count).and_then([&](const Departures& leaving) {
        return Departures::of(to, mu, Manifold::stable, count).and_then([&](const Departures& arriving) {
            // The sign of an eigenvector is arbitrary, so both branches of each manifold are tried.
            const auto branches = [&](const Departures& departures) {
                const auto branch = [&](double side) {
                    return Branch{std::cref(departures), side, section_of(departures, side, axis, value)};
                };
                return std::array{branch(offset), branch(-offset)};
            };
            const auto out = branches(leaving);
            const auto in = branches(arriving);
            Result<Out> best = make_error<Out>(MathError::not_converged);
            for (const Branch& first : out) {
                for (const Branch& second : in) {
                    const auto join = connection_of_branches(first, second, axis, value);
                    if (join && (!best || join->delta_v < best->delta_v)) {
                        best = join;
                    }
                }
            }
            return best;
        });
    });
}

}  // namespace nimblecas::astro
