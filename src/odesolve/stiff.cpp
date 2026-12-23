// The implicit methods of nimblecas.odesolve: Radau IIA, NDF/BDF and Rodas4, and the consistent
// start of a differential-algebraic system.
// @author Olumuyiwa Oluwasanmi

module nimblecas.odesolve;

import std;
import nimblecas.core;
import :steppers;

namespace nimblecas {

namespace {

using odesolve_detail::Dense;
using odesolve_detail::kRound;
using odesolve_detail::Lu;
using odesolve_detail::Probed;
using odesolve_detail::Segment;
using odesolve_detail::Stepper;
using odesolve_detail::Stiffness;
using odesolve_detail::System;
using odesolve_detail::Target;
using odesolve_detail::Trial;
using odesolve_detail::Vector;
using Complex = std::complex<double>;

// The mass matrix, the identity if none was given.
class Mass {
public:
    explicit Mass(const System& system) : n_(system.n), values_(system.options.mass) {}
    [[nodiscard]] auto identity() const -> bool { return values_.empty(); }
    [[nodiscard]] auto entry(std::size_t i, std::size_t j) const -> double {
        return identity() ? (i == j ? 1.0 : 0.0) : values_.subspan(i * n_, n_)[j];
    }
    // out += scale * M v
    template <class T>
    auto apply(std::span<const T> v, T scale, std::span<T> out) const -> void {
        for (std::size_t i = 0; i < n_; ++i) {
            if (identity()) {
                out[i] += scale * v[i];
                continue;
            }
            const auto row = values_.subspan(i * n_, n_);
            T sum{};
            for (std::size_t j = 0; j < n_; ++j) {
                sum += row[j] * v[j];
            }
            out[i] += scale * sum;
        }
    }
    // shift * M - scale * J
    template <class T>
    [[nodiscard]] auto pencil(T shift, const Dense<double>& j, double scale = 1.0) const -> Dense<T> {
        Dense<T> a(n_, n_);
        for (std::size_t r = 0; r < n_; ++r) {
            for (std::size_t c = 0; c < n_; ++c) {
                a[r, c] = shift * entry(r, c) - scale * j[r, c];
            }
        }
        return a;
    }

private:
    std::size_t n_;
    std::span<const double> values_;
};

// The rank of a, by elimination with complete pivoting, a pivot below the level of rounding being
// zero. The row operations are applied to `record`, and `order` gets the rows in the order used.
auto rank_of(Dense<double> a, Dense<double>& record, std::vector<std::size_t>& order) -> std::size_t {
    const std::size_t n = a.rows();
    double size = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        for (double v : a.row(i)) {
            size = std::max(size, std::abs(v));
        }
    }
    const double floor = 16.0 * static_cast<double>(n) * kRound * size;
    order.resize(n);
    std::ranges::copy(std::views::iota(std::size_t{0}, n), order.begin());
    std::vector<bool> used(n, false);
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t row = k;
        std::size_t col = 0;
        double best = 0.0;
        for (std::size_t i = k; i < n; ++i) {
            for (std::size_t j = 0; j < n; ++j) {
                if (!used[j] && std::abs(a[i, j]) > best) {
                    best = std::abs(a[i, j]);
                    row = i;
                    col = j;
                }
            }
        }
        if (!(best > floor)) {
            return k;
        }
        used[col] = true;
        std::ranges::swap_ranges(a.row(k), a.row(row));
        std::ranges::swap_ranges(record.row(k), record.row(row));
        std::swap(order[k], order[row]);
        for (std::size_t i = k + 1; i < n; ++i) {
            const double factor = a[i, col] / a[k, col];
            std::ranges::transform(a.row(i), a.row(k), a.row(i).begin(),
                                   [factor](double x, double u) { return x - factor * u; });
            std::ranges::transform(record.row(i), record.row(k), record.row(i).begin(),
                                   [factor](double x, double u) { return x - factor * u; });
            a[i, col] = 0.0;
        }
    }
    return n;
}

// The slope of M y' = f at (t, y), where f is the value of the right-hand side.
auto consistent_slope(System& system, double t, std::span<const double> y, const Vector& f, double t_end) -> Result<Vector> {
    const std::size_t n = system.n;
    const Mass mass(system);
    Dense<double> m(n, n);
    Dense<double> w(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        w[i, i] = 1.0;
        for (std::size_t j = 0; j < n; ++j) {
            m[i, j] = mass.entry(i, j);
        }
    }
    std::vector<std::size_t> order;
    const std::size_t rank = rank_of(m, w, order);
    // Rows: `rank` independent rows of M, then w^T J for the rows w^T with w^T M = 0.
    Dense<double> k(n, n);
    Vector slope(n, 0.0);
    Vector miss(n, 0.0);
    for (std::size_t i = 0; i < rank; ++i) {
        std::ranges::copy(m.row(order[i]), k.row(i).begin());
        slope[i] = f[order[i]];
    }
    const auto algebraic_rows = [&](const Dense<double>& j, const Vector& ft) {
        for (std::size_t i = rank; i < n; ++i) {
            const auto row = w.row(i);
            for (std::size_t r = 0; r < n; ++r) {
                slope[i] -= row[r] * ft[r];
                miss[i] -= row[r] * f[r];
                for (std::size_t c = 0; c < n; ++c) {
                    k[i, c] += row[r] * j[r, c];
                }
            }
        }
    };
    const auto add_algebraic_rows = [&]() -> Result<void> {
        if (rank == n) {
            return {};
        }
        // No step is known yet: a small part of the interval, or of t where that is less.
        const double step = std::max(std::min(1e-5 * std::abs(t_end - t), std::sqrt(kRound) * std::max(std::abs(t), 1.0)),
                                     4.0 * kRound * std::abs(t));
        return system.jacobian(t, y, f).and_then([&](const Dense<double>& j) {
            return system.time_derivative(t, y, f, std::copysign(step, t_end - t)).transform([&](const Vector& ft) { algebraic_rows(j, ft); });
        });
    };
    return add_algebraic_rows()
        .and_then([&] {
            // Each row scaled to 1, which makes the test of rank independent of the units of the equations.
            for (std::size_t i = 0; i < n; ++i) {
                const double size = std::ranges::max(k.row(i) | std::views::transform([](double v) { return std::abs(v); }));
                if (size > 0.0) {
                    std::ranges::for_each(k.row(i), [size](double& v) { v /= size; });
                    slope[i] /= size;
                    miss[i] /= size;
                }
            }
            Dense<double> unused(n, n);
            std::vector<std::size_t> unused_order;
            // Index above 1, or a singular pencil.
            return rank_of(k, unused, unused_order) < n ? make_error<Lu<double>>(MathError::not_implemented)
                                                        : Lu<double>::factor_or(k, MathError::not_implemented);
        })
        .and_then([&](const Lu<double>& lu) -> Result<Vector> {
            lu.solve(miss);
            if (!(system.error_norm(miss, y, y) <= 1.0)) {
                return make_error<Vector>(MathError::domain_error);  // the initial values are not consistent
            }
            lu.solve(slope);
            return std::move(slope);
        });
}

}  // namespace

auto odesolve_detail::initial_slope(System& system, double t, std::span<const double> y, double t_end)
    -> Result<Vector> {
    Vector f(system.n);
    return system.rhs_at(t, y, f).and_then([&] {
        return system.options.mass.empty() ? Result<Vector>{std::move(f)} : consistent_slope(system, t, y, f, t_end);
    });
}

namespace {

// The first step of the implicit methods, for which f is not y' when there is a mass matrix.
auto stiff_first_step(System& system, double t, std::span<const double> y, std::span<const double> slope,
                      int order, double t_end) -> Result<double> {
    if (system.options.mass.empty() || system.options.initial_step > 0.0) {
        return system.first_step(t, y, slope, order, t_end);
    }
    const double d0 = system.error_norm(y, y, y);
    const double d1 = system.error_norm(slope, y, y);
    const double h = d0 < 1e-5 || d1 < 1e-5 ? 1e-6 : 0.01 * d0 / d1;
    return std::min(system.limit(h), std::abs(t_end - t));
}

auto newton_tolerance(const System& system) -> double {
    const double relative = std::max(system.options.relative, 100.0 * kRound);
    return std::max(10.0 * kRound / relative, std::min(0.03, std::sqrt(relative)));
}

// --- Radau IIA of order 5 ----------------------------------------------------
// Hairer and Wanner, Solving Ordinary Differential Equations II, IV.8, in the form of SciPy's
// Radau: the stages Z = y_i - y are solved for in the variables W = TI Z, which separate into one
// real and one complex system.

constexpr std::array<std::array<double, 3>, 3> kT{{{0.09443876248897524, -0.1412552950209542, 0.03002919410514742},
                                                   {0.2502131229653333, 0.20412935229379994, -0.3829421127572619},
                                                   {1.0, 1.0, 0.0}}};
constexpr std::array<std::array<double, 3>, 3> kTi{
    {{4.178718591551904, 0.32768282076106237, 0.5233764454994495},
     {-4.178718591551904, -0.32768282076106237, 0.47662355450055044},
     {0.5028726349457868, -2.571926949855605, 0.5960392048282249}}};
constexpr std::array<std::array<double, 3>, 3> kP{{{10.048809399827414, -25.62959144707664, 15.580782047249224},
                                                   {-1.382142733160748, 10.296258113743303, -8.914115380582556},
                                                   {0.3333333333333333, -2.6666666666666665, 3.3333333333333335}}};
constexpr std::array<double, 3> kE{-10.048809399827414, 1.382142733160748, -0.3333333333333333};
constexpr std::array<double, 3> kC{0.15505102572168222, 0.6449489742783178, 1.0};
constexpr double kMuReal = 3.637834252744496;
constexpr Complex kMuComplex{2.6810828736277523, -3.050430199247411};
constexpr int kRadauIterations = 6;

using Three = std::array<Vector, 3>;

// out_i = sum_j matrix_ij in_j
auto combine(const std::array<std::array<double, 3>, 3>& matrix, const Three& in) -> Three {
    const std::size_t n = in[0].size();
    Three out{Vector(n, 0.0), Vector(n, 0.0), Vector(n, 0.0)};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            const double m = matrix.at(i).at(j);
            std::ranges::transform(out.at(i), in.at(j), out.at(i).begin(),
                                   [m](double a, double b) { return a + m * b; });
        }
    }
    return out;
}

class Radau final : public Stepper {
public:
    Radau(System& system, std::shared_ptr<Stiffness> stiffness, std::shared_ptr<double> next_step)
        : system_(system), mass_(system), stiffness_(std::move(stiffness)), next_(std::move(next_step)) {}

    [[nodiscard]] auto start(double t, std::span<const double> y, double t_end) -> Result<void> override {
        t_ = t;
        end_ = t_end;
        y_.assign(y.begin(), y.end());
        f_.assign(system_.n, 0.0);
        previous_.reset();
        error_before_.reset();
        real_.reset();
        complex_.reset();
        return odesolve_detail::initial_slope(system_, t, y, t_end)
            .and_then([&](const Vector& slope) {
                return system_.rhs_at(t, y_, f_).and_then([&] {
                    return next_ && *next_ > 0.0 ? Result<double>{*next_} : stiff_first_step(system_, t, y_, slope, 3, t_end);
                });
            })
            .transform(assign_to(h_))
            .and_then([&] { return refresh(); });
    }

    [[nodiscard]] auto step() -> Result<Segment> override {
        Trial trial;
        return odesolve_detail::until_found<Segment>([&] {
            return system_.attempt()
                .and_then([&] { return odesolve_detail::target(system_, t_, end_, h_, trial.broken); })
                .and_then([&](const Target& next) { return try_step(next, trial); });
        });
    }

private:
    using Accepted = std::optional<Segment>;

    struct Solved {
        bool converged = false;
        bool finite = true;
        int iterations = 0;
        double rate = 0.0;
    };

    // The step to next.t1, or nothing when it is rejected; h_ is then the length to try next.
    [[nodiscard]] auto try_step(const Target& next, Trial& trial) -> Result<Accepted> {
        const std::size_t n = system_.n;
        const double h = next.t1 - t_;
        if (next.size != factored_) {
            real_.reset();
            complex_.reset();
        }
        if (!real_ || !complex_) {
            real_ = Lu<double>::factor(mass_.pencil(kMuReal / h, j_));
            complex_ = Lu<Complex>::factor(mass_.pencil(kMuComplex / h, j_));
            factored_ = next.size;
            ++system_.statistics.factorizations;
        }
        Three z{Vector(n, 0.0), Vector(n, 0.0), Vector(n, 0.0)};
        if (previous_) {
            // The collocation polynomial of the last step, carried on.
            for (std::size_t i = 0; i < 3; ++i) {
                const double s = 1.0 + kC.at(i) * h / (previous_->t1 - previous_->t0);
                odesolve_detail::evaluate(previous_->polynomial, s, z.at(i));
                std::ranges::transform(z.at(i), y_, z.at(i).begin(), std::minus{});
            }
        }
        return (real_ && complex_ ? collocate(h, z) : Result<Solved>{Solved{}}).and_then([&](const Solved& solved) {
            return solved.converged ? judge(next, z, solved, trial) : not_solved(next, solved, trial);
        });
    }

    // Newton's iteration failed: again with a new Jacobian, or if it was new with half the step.
    [[nodiscard]] auto not_solved(const Target& next, const Solved& solved, Trial& trial) -> Result<Accepted> {
        trial.broken = !solved.finite;
        if (!current_) {
            return refresh().transform([] { return Accepted{}; });
        }
        ++system_.statistics.rejected;
        h_ = 0.5 * next.size;
        real_.reset();
        return std::nullopt;
    }

    // Accepts the stages z for the size of the error, or not.
    [[nodiscard]] auto judge(const Target& next, const Three& z, const Solved& solved, Trial& trial) -> Result<Accepted> {
        const std::size_t n = system_.n;
        const double h = next.t1 - t_;
        Vector y1(n);
        std::ranges::transform(y_, z[2], y1.begin(), std::plus{});
        Vector ze(n, 0.0);
        for (std::size_t i = 0; i < 3; ++i) {
            const double w = kE.at(i) / h;
            std::ranges::transform(ze, z.at(i), ze.begin(), [w](double a, double b) { return a + w * b; });
        }
        Vector carried(n, 0.0);
        mass_.apply<double>(ze, 1.0, carried);
        Vector error(n);
        std::ranges::transform(f_, carried, error.begin(), std::plus{});
        real_->solve(error);
        const double first_size = system_.error_norm(error, y_, y1);
        const double safety = 0.9 * (2 * kRadauIterations + 1) / (2 * kRadauIterations + solved.iterations);
        // After a rejection the error is estimated again from the moved state.
        const auto second_size = [&] {
            Vector moved(n);
            std::ranges::transform(y_, error, moved.begin(), std::plus{});
            return system_.rhs(t_, moved, error).transform([&](bool finite) {
                if (!finite) {
                    return first_size;
                }
                std::ranges::transform(error, carried, error.begin(), std::plus{});
                real_->solve(error);
                return system_.error_norm(error, y_, y1);
            });
        };
        return (trial.rejected && first_size > 1.0 ? second_size() : Result<double>{first_size}).and_then([&](double size) -> Result<Accepted> {
            if (!(size <= 1.0)) {
                ++system_.statistics.rejected;
                const double factor = std::isfinite(size) ? std::max(0.2, safety * predict(next.size, size)) : 0.2;
                h_ = next.size * factor;
                real_.reset();
                trial.rejected = true;
                trial.broken = !std::isfinite(size);
                return std::nullopt;
            }
            Vector f1(n);
            return system_.rhs(next.t1, y1, f1).and_then([&](bool finite) -> Result<Accepted> {
                if (!finite) {
                    ++system_.statistics.rejected;
                    h_ = 0.5 * next.size;
                    real_.reset();
                    trial.rejected = trial.broken = true;
                    return std::nullopt;
                }
                const bool stale = solved.iterations > 2 && solved.rate > 1e-3;
                double factor = std::min(10.0, safety * predict(next.size, size));
                if (trial.rejected) {
                    factor = std::min(factor, 1.0);
                }
                if (!stale && factor >= 1.0 && factor < 1.2) {
                    factor = 1.0;  // keep the factorizations
                } else {
                    real_.reset();
                }
                error_before_ = std::pair{next.size, std::max(size, 1e-10)};
                h_ = next.size * factor;
                return accept(next, z, std::move(y1), std::move(f1), stale);
            });
        });
    }

    [[nodiscard]] auto accept(const Target& next, const Three& z, Vector y1, Vector f1, bool stale) -> Result<Accepted> {
        const std::size_t n = system_.n;
        Segment segment{.t0 = t_, .t1 = next.t1, .y1 = std::move(y1), .polynomial = Dense<double>(4, n)};
        std::ranges::copy(y_, segment.polynomial.row(0).begin());
        for (std::size_t k = 0; k < 3; ++k) {
            const std::size_t power = k + 1;
            auto row = segment.polynomial.row(power);
            for (std::size_t i = 0; i < 3; ++i) {
                const double p = kP.at(i).at(k);
                std::ranges::transform(row, z.at(i), row.begin(), [p](double a, double b) { return a + p * b; });
            }
        }
        if (next_) {
            *next_ = h_;
        }
        if (stiffness_) {
            double norm = 0.0;
            for (std::size_t r = 0; r < n; ++r) {
                double sum = 0.0;
                for (double v : j_.row(r)) {
                    sum += std::abs(v);
                }
                norm = std::max(norm, sum);
            }
            stiffness_->step_times_eigenvalue = next.size * norm;
        }
        t_ = next.t1;
        y_ = segment.y1;
        f_ = std::move(f1);
        previous_ = segment;
        current_ = false;
        return (stale ? refresh() : Result<void>{}).transform([&] {
            ++system_.statistics.steps;
            return Accepted{std::move(segment)};
        });
    }

    [[nodiscard]] auto refresh() -> Result<void> {
        return system_.jacobian(t_, y_, f_).transform([&](Dense<double> j) {
            j_ = std::move(j);
            current_ = true;
            real_.reset();
        });
    }

    [[nodiscard]] auto predict(double h, double error) const -> double {
        if (error == 0.0) {
            return 10.0;
        }
        const double multiplier =
            error_before_ ? h / error_before_->first * std::pow(error_before_->second / error, 0.25) : 1.0;
        return std::min(1.0, multiplier) * std::pow(error, -0.25);
    }

    // f at the three stages; false when a stage or a value is not finite.
    [[nodiscard]] auto stage_slopes(double h, const Three& z, Three& f) -> Result<bool> {
        Vector moved(system_.n);
        return try_find_first(std::views::iota(0UZ, 3UZ), [&](std::size_t i) {
            std::ranges::transform(y_, z.at(i), moved.begin(), std::plus{});
            return (odesolve_detail::all_finite(moved) ? system_.rhs(t_ + kC.at(i) * h, moved, f.at(i)) : Result<bool>{false})
                .transform([](bool finite) { return finite ? std::nullopt : std::optional{false}; });
        }).transform([](const std::optional<bool>& failed) { return !failed; });
    }

    // Simplified Newton for the three stages.
    [[nodiscard]] auto collocate(double h, Three& z) -> Result<Solved> {
        const std::size_t n = system_.n;
        const double tolerance = newton_tolerance(system_);
        const double real_shift = kMuReal / h;
        const Complex complex_shift = kMuComplex / h;
        Three w = combine(kTi, z);
        Three f{Vector(n), Vector(n), Vector(n)};
        // The correction of w for the slopes f.
        const auto correction = [&] {
            const Three g = combine(kTi, f);
            Vector real = g[0];
            mass_.apply<double>(w[0], -real_shift, real);
            std::vector<Complex> pair(n);
            std::vector<Complex> other(n);
            for (std::size_t i = 0; i < n; ++i) {
                pair[i] = {g[1][i], g[2][i]};
                other[i] = {w[1][i], w[2][i]};
            }
            mass_.apply<Complex>(other, -complex_shift, pair);
            real_->solve(real);
            complex_->solve(pair);
            Three dw{std::move(real), Vector(n), Vector(n)};
            for (std::size_t i = 0; i < n; ++i) {
                dw[1][i] = pair[i].real();
                dw[2][i] = pair[i].imag();
            }
            return dw;
        };
        struct Newton {
            Solved out;
            std::optional<double> before = std::nullopt;
            bool done = false;
        };
        const auto finished = [](Newton x) {
            x.done = true;
            return x;
        };
        const auto improve = [&](Newton x) {
            const int k = x.out.iterations++;
            const Three dw = correction();
            double sum = 0.0;
            for (const Vector& d : dw) {
                const double e = system_.error_norm(d, y_, y_);
                sum += e * e;
            }
            const double norm = std::sqrt(sum / 3.0);
            // A correction this small is rounding, and its rate of decrease means nothing.
            const bool negligible = norm <= 1e-2 * tolerance;
            const std::optional<double> rate = x.before.transform([norm](double before) { return norm / before; });
            if (rate) {
                x.out.rate = negligible ? 0.0 : *rate;
            }
            if (!std::isfinite(norm) ||
                (!negligible && rate && (*rate >= 1.0 ||
                          std::pow(*rate, kRadauIterations - k) / (1.0 - *rate) * norm > tolerance))) {
                return finished(x);
            }
            for (std::size_t i = 0; i < 3; ++i) {
                std::ranges::transform(w.at(i), dw.at(i), w.at(i).begin(), std::plus{});
            }
            z = combine(kT, w);
            x.before = norm;
            x.out.converged = negligible || (rate && *rate / (1.0 - *rate) * norm < tolerance);
            return x.out.converged ? finished(x) : x;
        };
        return try_while(Newton{}, [](const Newton& x) { return !x.done && x.out.iterations < kRadauIterations; }, [&](Newton x) {
            return stage_slopes(h, z, f).transform([&](bool finite) {
                if (!finite) {
                    ++x.out.iterations;
                    x.out.finite = false;
                    return finished(x);
                }
                return improve(x);
            });
        }).transform([](const Newton& x) { return x.out; });
    }

    System& system_;
    Mass mass_;
    std::shared_ptr<Stiffness> stiffness_;
    std::shared_ptr<double> next_;
    Vector y_;
    Vector f_;
    Dense<double> j_;
    bool current_ = false;  // j_ belongs to the present state
    std::optional<Lu<double>> real_;
    std::optional<Lu<Complex>> complex_;
    double factored_ = 0.0;
    std::optional<Segment> previous_;
    std::optional<std::pair<double, double>> error_before_;  // step and error
    double t_ = 0.0;
    double end_ = 0.0;
    double h_ = 0.0;
};

// --- NDF / BDF of orders 1 to 5 ----------------------------------------------
// Shampine and Reichelt's quasi-constant step NDF with backward differences, as in SciPy's BDF.

constexpr std::size_t kMaxOrder = 5;
constexpr std::array<double, kMaxOrder + 1> kKappa{0.0, -0.1850, -1.0 / 9.0, -0.0823, -0.0415, 0.0};
constexpr std::array<double, kMaxOrder + 1> kGamma{0.0, 1.0, 1.5, 11.0 / 6.0, 25.0 / 12.0, 137.0 / 60.0};
constexpr int kBdfIterations = 4;

auto error_constant(std::size_t order) -> double {
    return kKappa.at(order) * kGamma.at(order) + 1.0 / static_cast<double>(order + 1);
}
auto alpha(std::size_t order) -> double { return (1.0 - kKappa.at(order)) * kGamma.at(order); }

// R(factor) of the change of the step.
auto step_matrix(std::size_t order, double factor) -> Dense<double> {
    Dense<double> m(order + 1, order + 1);
    for (std::size_t j = 0; j <= order; ++j) {
        m[0, j] = 1.0;
    }
    for (std::size_t i = 1; i <= order; ++i) {
        for (std::size_t j = 1; j <= order; ++j) {
            const double ratio = (static_cast<double>(i) - 1.0 - factor * static_cast<double>(j)) /
                                 static_cast<double>(i);
            const std::size_t above = i - 1;
            m[i, j] = m[above, j] * ratio;
        }
    }
    return m;
}

class Bdf final : public Stepper {
public:
    explicit Bdf(System& system) : system_(system), mass_(system) {}

    [[nodiscard]] auto start(double t, std::span<const double> y, double t_end) -> Result<void> override {
        const std::size_t n = system_.n;
        t_ = t;
        end_ = t_end;
        order_ = 1;
        equal_ = 0;
        lu_.reset();
        Vector f(n);
        return odesolve_detail::initial_slope(system_, t, y, t_end)
            .and_then([&](const Vector& slope) {
                return stiff_first_step(system_, t, y, slope, 1, t_end).transform([&](double h) {
                    h_ = h;
                    d_ = Dense<double>(kMaxOrder + 3, n);
                    std::ranges::copy(y, d_.row(0).begin());
                    const double step = std::copysign(h_, t_end - t);
                    std::ranges::transform(slope, d_.row(1).begin(), [step](double v) { return v * step; });
                });
            })
            .and_then([&] { return system_.rhs_at(t, y, f); })
            .and_then([&] { return system_.jacobian(t, y, f); })
            .transform(assign_to(j_));
    }

    [[nodiscard]] auto step() -> Result<Segment> override {
        Trial trial;
        bool current = false;  // j_ belongs to a prediction of this step
        return odesolve_detail::until_found<Segment>([&] {
            return system_.attempt()
                .and_then([&] { return odesolve_detail::target(system_, t_, end_, h_, trial.broken); })
                .and_then([&](const Target& next) { return try_step(next, trial, current); });
        });
    }

private:
    using Accepted = std::optional<Segment>;

    struct Solved {
        bool converged = false;
        bool finite = true;
        int iterations = 0;
        Vector y;
        Vector correction;  // y - predicted
    };

    // The step to next.t1, or nothing when it is rejected; h_ is then the length to try next.
    [[nodiscard]] auto try_step(const Target& next, Trial& trial, bool& current) -> Result<Accepted> {
        const std::size_t n = system_.n;
        if (next.size != h_) {
            rescale(next.size / h_);
            h_ = next.size;
        }
        const double h = next.t1 - t_;
        Vector predicted(n, 0.0);
        Vector psi(n, 0.0);
        for (std::size_t k = 0; k <= order_; ++k) {
            const double w = kGamma.at(k) / alpha(order_);
            for (std::size_t i = 0; i < n; ++i) {
                predicted[i] += d_[k, i];
                psi[i] += w * d_[k, i];
            }
        }
        const double c = h / alpha(order_);
        if (!lu_ || factored_ != c) {
            lu_ = Lu<double>::factor(mass_.pencil(1.0, j_, c));
            factored_ = c;
            ++system_.statistics.factorizations;
        }
        return (lu_ ? correct(next.t1, predicted, psi, c) : Result<Solved>{Solved{}}).and_then([&](const Solved& solved) {
            if (solved.converged) {
                return Result<Accepted>{judge(next, solved)};
            }
            trial.broken = !solved.finite;
            return (current ? Result<bool>{false} : renewed(next.t1, predicted)).transform([&](bool with_new) {
                current = current || with_new;
                if (!with_new) {
                    ++system_.statistics.rejected;
                    rescale(0.5);
                    h_ *= 0.5;
                }
                return Accepted{};
            });
        });
    }

    // Takes the Jacobian at the prediction, if there is one: whether it did.
    [[nodiscard]] auto renewed(double t, const Vector& predicted) -> Result<bool> {
        Vector f(system_.n);
        return system_.rhs(t, predicted, f).and_then([&](bool finite) -> Result<bool> {
            if (!finite) {
                return false;
            }
            return system_.jacobian(t, predicted, f)
                .transform([&](Dense<double> j) {
                    j_ = std::move(j);
                    lu_.reset();
                    return true;
                })
                .or_else([](MathError why) { return why == MathError::undefined_value ? Result<bool>{false} : make_error<bool>(why); });
        });
    }

    // Accepts the solution for the size of the error, or not.
    [[nodiscard]] auto judge(const Target& next, const Solved& solved) -> Accepted {
        const double safety = 0.9 * (2 * kBdfIterations + 1) / (2 * kBdfIterations + solved.iterations);
        const double size = norm_of(error_constant(order_), solved.correction, solved.y);
        if (!(size <= 1.0)) {
            ++system_.statistics.rejected;
            const double factor =
                std::max(0.2, safety * std::pow(size, -1.0 / static_cast<double>(order_ + 1)));
            rescale(factor);
            h_ *= factor;
            return std::nullopt;
        }
        // The differences of the accepted point.
        const std::size_t first = order_ + 1;
        const std::size_t second = order_ + 2;
        std::ranges::transform(solved.correction, d_.row(first), d_.row(second).begin(), std::minus{});
        std::ranges::copy(solved.correction, d_.row(first).begin());
        for (std::size_t k = order_ + 1; k-- > 0;) {
            std::ranges::transform(d_.row(k), d_.row(k + 1), d_.row(k).begin(), std::plus{});
        }
        Segment segment{.t0 = t_, .t1 = next.t1, .y1 = Vector(d_.row(0).begin(), d_.row(0).end()),
                        .polynomial = output()};
        t_ = next.t1;
        ++equal_;
        ++system_.statistics.steps;
        if (equal_ >= order_ + 1) {
            choose_order(segment.y1, size, safety);
        }
        return segment;
    }

    [[nodiscard]] auto norm_of(double scale, std::span<const double> v, std::span<const double> y) const
        -> double {
        Vector scaled(v.begin(), v.end());
        std::ranges::for_each(scaled, [scale](double& x) { x *= scale; });
        return system_.error_norm(scaled, y, y);
    }

    // Simplified Newton for M (psi + d) = c f(y), y = predicted + d.
    [[nodiscard]] auto correct(double t, const Vector& predicted, const Vector& psi, double c)
        -> Result<Solved> {
        const std::size_t n = system_.n;
        const double tolerance = newton_tolerance(system_);
        Solved out{.y = predicted, .correction = Vector(n, 0.0)};
        Vector f(n);
        struct Newton {
            int k = 0;
            std::optional<double> before = std::nullopt;
            bool done = false;
        };
        const auto improve = [&](const Newton& x) {
            Vector dy(n);
            std::ranges::transform(f, dy.begin(), [c](double v) { return c * v; });
            Vector sum(n);
            std::ranges::transform(psi, out.correction, sum.begin(), std::plus{});
            mass_.apply<double>(sum, -1.0, dy);
            lu_->solve(dy);
            const double norm = system_.error_norm(dy, predicted, predicted);
            const bool negligible = norm <= 1e-2 * tolerance;
            const std::optional<double> rate = x.before.transform([norm](double before) { return norm / before; });
            if (!std::isfinite(norm) ||
                (!negligible && rate && (*rate >= 1.0 ||
                          std::pow(*rate, kBdfIterations - x.k) / (1.0 - *rate) * norm > tolerance))) {
                return Newton{x.k + 1, norm, true};
            }
            std::ranges::transform(out.y, dy, out.y.begin(), std::plus{});
            std::ranges::transform(out.correction, dy, out.correction.begin(), std::plus{});
            out.converged = negligible || (rate && *rate / (1.0 - *rate) * norm < tolerance);
            return Newton{x.k + 1, norm, out.converged};
        };
        return try_while(Newton{}, [](const Newton& x) { return !x.done && x.k < kBdfIterations; }, [&](const Newton& x) {
            out.iterations = x.k + 1;
            return system_.rhs(t, out.y, f).transform([&](bool finite) {
                out.finite = finite;
                return finite ? improve(x) : Newton{x.k + 1, x.before, true};
            });
        }).transform([&](const Newton&) { return std::move(out); });
    }

    // The differences for a step `factor` times as long: D <- (R(factor) R(1))^T D.
    auto rescale(double factor) -> void {
        const Dense<double> r = step_matrix(order_, factor);
        const Dense<double> u = step_matrix(order_, 1.0);
        Dense<double> ru(order_ + 1, order_ + 1);
        for (std::size_t i = 0; i <= order_; ++i) {
            for (std::size_t j = 0; j <= order_; ++j) {
                for (std::size_t k = 0; k <= order_; ++k) {
                    ru[i, j] += r[i, k] * u[k, j];
                }
            }
        }
        const Dense<double> old = d_;
        for (std::size_t j = 0; j <= order_; ++j) {
            std::ranges::fill(d_.row(j), 0.0);
            for (std::size_t i = 0; i <= order_; ++i) {
                const double w = ru[i, j];
                std::ranges::transform(d_.row(j), old.row(i), d_.row(j).begin(),
                                       [w](double a, double b) { return a + w * b; });
            }
        }
        equal_ = 0;
        lu_.reset();
    }

    // The interpolant through the last order + 1 points: sum over k of D_k prod_{j<k} (s - 1 + j)/(j + 1).
    [[nodiscard]] auto output() const -> Dense<double> {
        const std::size_t n = system_.n;
        Dense<double> p(order_ + 1, n);
        Vector basis{1.0};
        for (std::size_t k = 0; k <= order_; ++k) {
            for (std::size_t power = 0; power < basis.size(); ++power) {
                const double w = basis[power];
                std::ranges::transform(p.row(power), d_.row(k), p.row(power).begin(),
                                       [w](double a, double b) { return a + w * b; });
            }
            const double j = static_cast<double>(k);
            Vector next(basis.size() + 1, 0.0);
            for (std::size_t power = 0; power < basis.size(); ++power) {
                next.at(power) += basis[power] * (j - 1.0) / (j + 1.0);
                next.at(power + 1) += basis[power] / (j + 1.0);
            }
            basis = std::move(next);
        }
        return p;
    }

    auto choose_order(const Vector& y, double size, double safety) -> void {
        const double inf = std::numeric_limits<double>::infinity();
        const std::array<double, 3> errors{
            order_ > 1 ? norm_of(error_constant(order_ - 1), d_.row(order_), y) : inf, size,
            order_ < kMaxOrder ? norm_of(error_constant(order_ + 1), d_.row(order_ + 2), y) : inf};
        std::array<double, 3> factors{};
        for (std::size_t i = 0; i < 3; ++i) {
            const double power = static_cast<double>(order_ + i);
            factors.at(i) = errors.at(i) == 0.0 ? 10.0 : std::pow(errors.at(i), -1.0 / power);
        }
        const auto best = static_cast<std::size_t>(std::ranges::max_element(factors) - factors.begin());
        order_ = order_ + best - 1;
        const double factor = std::min(10.0, safety * factors.at(best));
        rescale(factor);
        h_ *= factor;
    }

    System& system_;
    Mass mass_;
    Dense<double> d_;
    Dense<double> j_;
    std::optional<Lu<double>> lu_;
    double factored_ = 0.0;
    std::size_t order_ = 1;
    std::size_t equal_ = 0;  // steps of the same length
    double t_ = 0.0;
    double end_ = 0.0;
    double h_ = 0.0;
};

// --- Rodas4 -------------------------------------------------------------------
// The six stage Rosenbrock method of order 4 with an embedded method of order 3 of Hairer and
// Wanner, Solving Ordinary Differential Equations II, IV.7 (the code rodas), in the variables
// that avoid products with J: (M/(gamma h) - J) k_i = f(t + c_i h, y + sum a_ij k_j)
// + h d_i df/dt + M sum (C_ij / h) k_j.

constexpr double kRodasGamma = 0.25;
constexpr std::array<double, 6> kRodasC{0.0, 0.386, 0.21, 0.63, 1.0, 1.0};
constexpr std::array<double, 6> kRodasD{0.25, -0.1043, 0.1035, -0.03620000000000023, 0.0, 0.0};
constexpr std::array<std::array<double, 5>, 6> kRodasA{{
    {0.0, 0.0, 0.0, 0.0, 0.0},
    {1.544, 0.0, 0.0, 0.0, 0.0},
    {0.9466785280815826, 0.2557011698983284, 0.0, 0.0, 0.0},
    {3.314825187068521, 2.896124015972201, 0.9986419139977817, 0.0, 0.0},
    {1.221224509226641, 6.019134481288629, 12.53708332932087, -0.687886036105895, 0.0},
    {1.221224509226641, 6.019134481288629, 12.53708332932087, -0.687886036105895, 1.0},
}};
constexpr std::array<std::array<double, 5>, 6> kRodasCoupling{{
    {0.0, 0.0, 0.0, 0.0, 0.0},
    {-5.6688, 0.0, 0.0, 0.0, 0.0},
    {-2.430093356833875, -0.2063599157091915, 0.0, 0.0, 0.0},
    {-0.1073529058151375, -9.594562251023355, -20.47028614809616, 0.0, 0.0},
    {7.496443313967647, -10.24680431464352, -33.99990352819905, 11.70890893206160, 0.0},
    {8.083246795921522, -7.981132988064893, -31.52159432874371, 16.31930543123136, -6.058818238834054},
}};
// y1 = y + sum m_i k_i; the error is k_6.
constexpr std::array<double, 6> kRodasM{1.221224509226641, 6.019134481288629, 12.53708332932087,
                                        -0.687886036105895, 1.0, 1.0};
constexpr std::array<std::array<double, 5>, 2> kRodasDense{{
    {10.12623508344586, -7.487995877610167, -34.80091861555747, -7.992771707568823, 1.025137723295662},
    {-0.6762803392801253, 6.087714651680015, 16.43084320892478, 24.76722511418386, -6.594389125716872},
}};

class Rodas final : public Stepper {
public:
    explicit Rodas(System& system) : system_(system), mass_(system) {}

    [[nodiscard]] auto start(double t, std::span<const double> y, double t_end) -> Result<void> override {
        t_ = t;
        end_ = t_end;
        y_.assign(y.begin(), y.end());
        return odesolve_detail::initial_slope(system_, t, y, t_end)
            .and_then([&](const Vector& slope) { return stiff_first_step(system_, t, y_, slope, 3, t_end); })
            .transform(assign_to(h_));
    }

    [[nodiscard]] auto step() -> Result<Segment> override {
        Start start{.f = Vector(system_.n)};
        Trial trial;
        return system_.rhs_at(t_, y_, start.f)
            .and_then([&] { return system_.jacobian(t_, y_, start.f); })
            .transform(assign_to(start.j))
            .and_then([&] {
                return odesolve_detail::until_found<Segment>([&] {
                    return system_.attempt()
                        .and_then([&] { return odesolve_detail::target(system_, t_, end_, h_, trial.broken); })
                        .and_then([&](const Target& next) {
                            return differentiate_time(next.t1 - t_, start).and_then([&] { return try_step(next, start, trial); });
                        });
                });
            });
    }

private:
    using Stages = std::array<Vector, 6>;

    // f and its derivatives at the start of the step.
    struct Start {
        Vector f;
        Dense<double> j = {};
        Vector ft = {};
        double taken_for = std::numeric_limits<double>::infinity();  // the step for which ft was taken
    };

    // f may vary as fast as the step h, whatever the size of t. The derivative is taken over
    // 1e-4 h, and again when h has shrunk to less than a tenth of what it was taken for.
    [[nodiscard]] auto differentiate_time(double h, Start& start) -> Result<void> {
        if (!(std::abs(h) < 0.1 * start.taken_for)) {
            return {};
        }
        const double step = std::max(1e-4 * std::abs(h), 2.0 * kRound * std::abs(t_));
        return system_.time_derivative(t_, y_, start.f, std::copysign(step, h)).transform([&](Vector slope) {
            start.ft = std::move(slope);
            start.taken_for = std::abs(h);
        });
    }

    // The step to next.t1, or nothing when it is rejected; h_ is then the length to try next.
    [[nodiscard]] auto try_step(const Target& next, const Start& start, Trial& trial) -> Result<std::optional<Segment>> {
        const double h = next.t1 - t_;
        const auto lu = Lu<double>::factor(mass_.pencil(1.0 / (h * kRodasGamma), start.j));
        ++system_.statistics.factorizations;
        Stages k;
        return (lu ? stages(*lu, next, start, k) : Result<bool>{false}).transform([&](bool finite) { return judge(next, finite, k, trial); });
    }

    // The six stages; false when a value of f is not finite.
    [[nodiscard]] auto stages(const Lu<double>& lu, const Target& next, const Start& start, Stages& k) -> Result<bool> {
        const std::size_t n = system_.n;
        const double h = next.t1 - t_;
        return try_find_first(std::views::iota(0UZ, 6UZ), [&](std::size_t i) {
            Vector argument = y_;
            Vector coupled(n, 0.0);
            for (std::size_t m = 0; m < std::min<std::size_t>(i, 5); ++m) {
                const double a = kRodasA.at(i).at(m);
                const double c = kRodasCoupling.at(i).at(m) / h;
                for (std::size_t r = 0; r < n; ++r) {
                    argument[r] += a * k.at(m)[r];
                    coupled[r] += c * k.at(m)[r];
                }
            }
            Vector value = start.f;
            const double at = kRodasC.at(i) == 1.0 ? next.t1 : t_ + kRodasC.at(i) * h;
            return (i > 0 ? system_.rhs(at, argument, value) : Result<bool>{true}).transform([&](bool finite) {
                if (!finite) {
                    return std::optional{false};
                }
                const double d = h * kRodasD.at(i);
                std::ranges::transform(value, start.ft, value.begin(),
                                       [d](double v, double slope) { return v + d * slope; });
                mass_.apply<double>(coupled, 1.0, value);
                lu.solve(value);
                k.at(i) = std::move(value);
                return std::optional<bool>{};
            });
        }).transform([](const std::optional<bool>& failed) { return !failed; });
    }

    // Accepts the stages for the size of the error, or not.
    [[nodiscard]] auto judge(const Target& next, bool finite, const Stages& k, Trial& trial) -> std::optional<Segment> {
        const std::size_t n = system_.n;
        Vector y1 = y_;
        double size = std::numeric_limits<double>::infinity();
        if (finite) {
            for (std::size_t i = 0; i < 6; ++i) {
                const double m = kRodasM.at(i);
                std::ranges::transform(y1, k.at(i), y1.begin(), [m](double v, double x) { return v + m * x; });
            }
            finite = odesolve_detail::all_finite(y1);
            size = system_.error_norm(k[5], y_, y1);
        }
        if (!finite || !std::isfinite(size)) {
            ++system_.statistics.rejected;
            h_ = 0.25 * next.size;
            trial.rejected = trial.broken = true;
            return std::nullopt;
        }
        const double factor = size == 0.0 ? 6.0 : std::clamp(0.9 * std::pow(size, -0.25), 0.2, 6.0);
        if (size > 1.0) {
            ++system_.statistics.rejected;
            h_ = next.size * factor;
            trial.rejected = true;
            trial.broken = false;
            return std::nullopt;
        }
        Segment segment{.t0 = t_, .t1 = next.t1, .y1 = y1, .polynomial = Dense<double>(4, n)};
        for (std::size_t r = 0; r < n; ++r) {
            double third = 0.0;
            double fourth = 0.0;
            for (std::size_t i = 0; i < 5; ++i) {
                third += kRodasDense[0].at(i) * k.at(i)[r];
                fourth += kRodasDense[1].at(i) * k.at(i)[r];
            }
            segment.polynomial[0, r] = y_[r];
            segment.polynomial[1, r] = y1[r] - y_[r] + third;
            segment.polynomial[2, r] = fourth - third;
            segment.polynomial[3, r] = -fourth;
        }
        h_ = next.size * (trial.rejected ? std::min(factor, 1.0) : factor);
        t_ = next.t1;
        y_ = std::move(y1);
        ++system_.statistics.steps;
        return segment;
    }

    System& system_;
    Mass mass_;
    Vector y_;
    double t_ = 0.0;
    double end_ = 0.0;
    double h_ = 0.0;
};

}  // namespace

auto odesolve_detail::make_radau(System& system) -> std::unique_ptr<Stepper> {
    return std::make_unique<Radau>(system, std::shared_ptr<Stiffness>{}, std::shared_ptr<double>{});
}
auto odesolve_detail::make_probed_radau(System& system) -> Probed {
    auto stiffness = std::make_shared<Stiffness>();
    auto next = std::make_shared<double>(0.0);
    return {std::make_unique<Radau>(system, stiffness, next), stiffness, next};
}
auto odesolve_detail::make_bdf(System& system) -> std::unique_ptr<Stepper> {
    return std::make_unique<Bdf>(system);
}
auto odesolve_detail::make_rodas(System& system) -> std::unique_ptr<Stepper> {
    return std::make_unique<Rodas>(system);
}

auto rodas4_tableau() -> RosenbrockTableau {
    constexpr std::size_t s = 6;
    RosenbrockTableau t{.stages = s,
                        .gamma = kRodasGamma,
                        .alpha = std::vector<double>(s * s, 0.0),
                        .gammas = std::vector<double>(s * s, 0.0),
                        .b = std::vector<double>(s, 0.0),
                        .b_embedded = std::vector<double>(s, 0.0),
                        .c = {kRodasC.begin(), kRodasC.end()},
                        .d = {kRodasD.begin(), kRodasD.end()}};
    // Gamma is the inverse of I / gamma - C, alpha = A Gamma and b = m Gamma.
    Dense<double> g(s, s);
    for (std::size_t j = 0; j < s; ++j) {
        g[j, j] = kRodasGamma;
        for (std::size_t i = j + 1; i < s; ++i) {
            double sum = 0.0;
            for (std::size_t m = j; m < i; ++m) {
                sum += kRodasCoupling.at(i).at(m) * g[m, j];
            }
            g[i, j] = kRodasGamma * sum;
        }
    }
    for (std::size_t i = 0; i < s; ++i) {
        for (std::size_t j = 0; j < s; ++j) {
            t.gammas.at(i * s + j) = g[i, j];
            for (std::size_t m = j; m < std::min<std::size_t>(i, 5); ++m) {
                t.alpha.at(i * s + j) += kRodasA.at(i).at(m) * g[m, j];
            }
        }
    }
    for (std::size_t j = 0; j < s; ++j) {
        for (std::size_t m = j; m < s; ++m) {
            t.b.at(j) += kRodasM.at(m) * g[m, j];
            t.b_embedded.at(j) += (m < 5 ? kRodasM.at(m) : 0.0) * g[m, j];
        }
    }
    return t;
}

}  // namespace nimblecas
