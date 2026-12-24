// The fixed step geometric methods of nimblecas.odesolve (Gauss collocation and the compositions of
// Stoermer-Verlet) and the automatic choice of a method.
// @author Olumuyiwa Oluwasanmi

module nimblecas.odesolve;

import std;
import nimblecas.core;
import nimblecas.railway;
import :steppers;

namespace nimblecas {

namespace {

using odesolve_detail::add_scaled;
using odesolve_detail::Dense;
using odesolve_detail::Grid;
using odesolve_detail::kRound;
using odesolve_detail::Lu;
using odesolve_detail::Probed;
using odesolve_detail::Segment;
using odesolve_detail::Stepper;
using odesolve_detail::System;
using odesolve_detail::update;
using odesolve_detail::Vector;

// --- Gauss-Legendre collocation ----------------------------------------------

constexpr int kMaxNewton = 50;

class Collocation final : public Stepper {
public:
    Collocation(System& system, const ButcherTableau& tableau)
        : system_(system), a_(tableau.stages, tableau.stages), dense_(tableau.stages, tableau.degree) {
        for (std::size_t i = 0; i < tableau.stages; ++i) {
            for (std::size_t j = 0; j < tableau.stages; ++j) {
                a_[i, j] = tableau.a.at(i * tableau.stages + j).value();
            }
            for (std::size_t j = 0; j < tableau.degree; ++j) {
                dense_[i, j] = tableau.dense.at(i * tableau.degree + j).value();
            }
            b_.push_back(tableau.b.at(i).value());
            c_.push_back(tableau.c.at(i).value());
        }
    }

    [[nodiscard]] auto start(double t, std::span<const double> y, double t_end) -> Result<void> override {
        y_.assign(y.begin(), y.end());
        return Grid::over(t, t_end, system_.options.initial_step).transform(assign_to(grid_));
    }

    [[nodiscard]] auto step() -> Result<Segment> override {
        const std::size_t n = system_.n;
        const std::size_t s = c_.size();
        const double t = grid_.node(grid_.taken);
        const double t1 = grid_.node(grid_.taken + 1);
        const double h = t1 - t;
        Vector f0(n);
        Dense<double> z(s, n);  // the stages minus y
        Dense<double> f(s, n);
        return system_.attempt()
            .and_then([&] { return system_.rhs_at(t, y_, f0); })
            .and_then([&] { return system_.jacobian(t, y_, f0); })
            .and_then([&](const Dense<double>& j) {
                ++system_.statistics.factorizations;
                return Lu<double>::factor_or(newton_matrix(j, h), MathError::not_converged);
            })
            .and_then([&](const Lu<double>& lu) {
                for (std::size_t i = 0; const double node : c_) {
                    const double c = h * node;
                    std::ranges::transform(f0, z.row(i++).begin(), [c](double v) { return c * v; });
                }
                return solve_stages(lu, t, h, z, f);
            })
            .and_then([&] { return slopes(t, h, z, f); })
            .and_then([&] { return finish(t, t1, f); });
    }

private:
    // I - h (a x J)
    [[nodiscard]] auto newton_matrix(const Dense<double>& j, double h) const -> Dense<double> {
        const std::size_t n = system_.n;
        const std::size_t s = c_.size();
        Dense<double> m(s * n, s * n);
        for (std::size_t i = 0; i < s; ++i) {
            for (std::size_t k = 0; k < s; ++k) {
                const double a = h * a_[i, k];
                const std::size_t first = k * n;
                for (std::size_t r = 0; r < n; ++r) {
                    const std::size_t at = i * n + r;
                    std::ranges::transform(j.row(r), m.row(at).subspan(first, n).begin(),
                                           [a](double v) { return -a * v; });
                }
            }
        }
        for (std::size_t i = 0; i < s * n; ++i) {
            m[i, i] += 1.0;
        }
        return m;
    }

    // One simplified Newton correction of the stages z, whose slopes are f: its relative size.
    [[nodiscard]] auto correct(const Lu<double>& lu, double h, Dense<double>& z, const Dense<double>& f) const -> double {
        const std::size_t n = system_.n;
        const std::size_t s = c_.size();
        Vector residual(s * n, 0.0);
        for (std::size_t i = 0; i < s; ++i) {
            const auto part = std::span<double>{residual}.subspan(i * n, n);
            std::ranges::transform(z.row(i), part.begin(), std::negate{});
            for (const auto& [a, slope] : std::views::zip(a_.row(i), f.by_rows())) {
                add_scaled(part, h * a, slope);
            }
        }
        lu.solve(residual);
        double change = 0.0;
        for (std::size_t i = 0; i < s; ++i) {
            const auto part = std::span<const double>{residual}.subspan(i * n, n);
            const auto row = z.row(i);
            update<double>(row, part, std::plus{});
            for (std::size_t r = 0; const auto& [y, stage, moved] : std::views::zip(y_, row, part)) {
                const double scale = std::max(std::abs(y) + std::abs(stage), system_.absolute(r++));
                change = std::max(change, std::abs(moved) / scale);
            }
        }
        return change;
    }

    [[nodiscard]] auto solve_stages(const Lu<double>& lu, double t, double h, Dense<double>& z, Dense<double>& f) -> Result<void> {
        struct Newton {
            int iteration = 0;
            double before = std::numeric_limits<double>::infinity();
            bool done = false;
        };
        return try_while(Newton{}, [](const Newton& x) { return !x.done; }, [&](const Newton& x) {
            return slopes(t, h, z, f).and_then([&]() -> Result<Newton> {
                const double change = correct(lu, h, z, f);
                // To the level of rounding, where the correction stops falling.
                if (change <= 8.0 * kRound || (change < 1e-10 && change >= x.before)) {
                    return Newton{x.iteration, change, true};
                }
                if (x.iteration == kMaxNewton || !std::isfinite(change)) {
                    return make_error<Newton>(MathError::not_converged);
                }
                return Newton{x.iteration + 1, change, false};
            });
        }).transform([](const Newton&) {});
    }

    // The step from t to t1 with the slopes f of the stages.
    [[nodiscard]] auto finish(double t, double t1, const Dense<double>& f) -> Result<Segment> {
        const double h = t1 - t;
        Segment segment{.t0 = t, .t1 = t1, .y1 = y_, .polynomial = Dense<double>(dense_.cols() + 1, system_.n)};
        std::ranges::copy(y_, segment.polynomial.row(0).begin());
        for (const auto& [b, weights, slope] : std::views::zip(b_, dense_.by_rows(), f.by_rows())) {
            add_scaled(segment.y1, h * b, slope);
            for (std::size_t power = 1; const double w : weights) {
                add_scaled(segment.polynomial.row(power++), h * w, slope);
            }
        }
        if (!odesolve_detail::all_finite(segment.y1)) {
            return make_error<Segment>(MathError::undefined_value);
        }
        y_ = segment.y1;
        ++grid_.taken;
        ++system_.statistics.steps;
        return segment;
    }

    [[nodiscard]] auto slopes(double t, double h, const Dense<double>& z, Dense<double>& f) -> Result<void> {
        Vector moved(system_.n);
        return try_for_each(std::views::iota(0UZ, c_.size()), [&](std::size_t i) {
            std::ranges::transform(y_, z.row(i), moved.begin(), std::plus{});
            return system_.rhs_at(t + c_[i] * h, moved, f.row(i));
        });
    }

    System& system_;
    // The tableau.
    Dense<double> a_;
    Dense<double> dense_;
    Vector b_;
    Vector c_;
    Vector y_;
    Grid grid_;
};

// --- Compositions of Stoermer-Verlet -----------------------------------------

// The weights of the steps of H. Yoshida, "Construction of higher order symplectic integrators",
// Physics Letters A 150 (1990) 262: his triple jump for order 4, solution A of order 6 and solution
// A of order 8. Each composition is symmetric: the listed weights, the middle one, and back.
auto weights(OdeMethod method) -> Vector {
    Vector outer;
    switch (method) {
        case OdeMethod::yoshida4: outer = {1.0 / (2.0 - std::cbrt(2.0))}; break;
        case OdeMethod::yoshida6:
            outer = {0.784513610477560, 0.235573213359357, -1.17767998417887};
            break;
        case OdeMethod::yoshida8:
            outer = {1.04242620869991,  1.82020630970714, 0.157739928123617, 2.44002732616735,
                     -0.00716989419708120, -2.44699182370524, -1.61582374150097};
            break;
        default: return {1.0};
    }
    double middle = 1.0;
    for (double w : outer) {
        middle -= 2.0 * w;
    }
    Vector all = outer;
    all.push_back(middle);
    all.insert(all.end(), outer.rbegin(), outer.rend());
    return all;
}

class Composition final : public Stepper {
public:
    Composition(System& system, const SeparableSystem& separable, OdeMethod method)
        : system_(system), separable_(separable), weights_(weights(method)) {}

    [[nodiscard]] auto start(double t, std::span<const double> y, double t_end) -> Result<void> override {
        const std::size_t half = y.size() / 2;
        q_.assign(y.begin(), y.begin() + static_cast<std::ptrdiff_t>(half));
        p_.assign(y.begin() + static_cast<std::ptrdiff_t>(half), y.end());
        force_.assign(half, 0.0);
        velocity_.assign(half, 0.0);
        return Grid::over(t, t_end, system_.options.initial_step)
            .transform(assign_to(grid_))
            .and_then([&] { return call(separable_.force, t, q_, force_); })
            .and_then([&] { return call(separable_.velocity, t, p_, velocity_); });
    }

    [[nodiscard]] auto step() -> Result<Segment> override {
        const double t = grid_.node(grid_.taken);
        const double t1 = grid_.node(grid_.taken + 1);
        const double h = t1 - t;
        const Vector y0 = joined(q_, p_);
        const Vector f0 = joined(velocity_, force_);
        double now = t;
        Vector v(q_.size());
        const auto verlet = [&](double weight) {
            const double part = weight * h;
            kick(0.5 * part);
            return call(separable_.velocity, now + 0.5 * part, p_, v)
                .and_then([&] {
                    std::ranges::transform(q_, v, q_.begin(), [part](double q, double x) { return q + part * x; });
                    now += part;
                    return call(separable_.force, now, q_, force_);
                })
                .transform([&] { kick(0.5 * part); });
        };
        return system_.attempt()
            .and_then([&] { return try_for_each(weights_, verlet); })
            .and_then([&] { return call(separable_.velocity, t1, p_, velocity_); })
            .and_then([&]() -> Result<Segment> {
                const Vector y1 = joined(q_, p_);
                if (!odesolve_detail::all_finite(y1)) {
                    return make_error<Segment>(MathError::undefined_value);
                }
                ++grid_.taken;
                ++system_.statistics.steps;
                return odesolve_detail::hermite(t, t1, y0, y1, f0, joined(velocity_, force_));
            });
    }

private:
    [[nodiscard]] static auto joined(const Vector& a, const Vector& b) -> Vector {
        Vector out = a;
        out.insert(out.end(), b.begin(), b.end());
        return out;
    }
    [[nodiscard]] auto call(const OdeRhs& f, double t, std::span<const double> x, std::span<double> out)
        -> Result<void> {
        ++system_.statistics.evaluations;
        std::ranges::fill(out, 0.0);
        return f(t, x, out).and_then([&] {
            return odesolve_detail::all_finite(out) ? Result<void>{} : make_error<void>(MathError::undefined_value);
        });
    }
    auto kick(double h) -> void {
        std::ranges::transform(p_, force_, p_.begin(), [h](double p, double f) { return p + h * f; });
    }

    System& system_;
    const SeparableSystem& separable_;
    Vector weights_;
    Vector q_;
    Vector p_;
    Vector force_;
    Vector velocity_;
    Grid grid_;
};

// --- The automatic choice -----------------------------------------------------
// dormand_prince54 is left after 15 steps at the edge of its stability region, h lambda > 3.25
// (the test of Hairer and Wanner, II, IV.2, as in the code dopri5); radau5 is left after 20 steps
// with h ||J|| < 1, where the explicit method is stable with room to spare.

class Automatic final : public Stepper {
public:
    explicit Automatic(System& system)
        : system_(system),
          explicit_(odesolve_detail::make_probed_explicit(system)),
          implicit_(odesolve_detail::make_probed_radau(system)) {}

    [[nodiscard]] auto start(double t, std::span<const double> y, double t_end) -> Result<void> override {
        end_ = t_end;
        stiff_ = false;
        count_ = 0;
        calm_ = 0;
        *explicit_.next_step = 0.0;
        return explicit_.stepper->start(t, y, t_end);
    }

    [[nodiscard]] auto step() -> Result<Segment> override {
        const Probed& active = stiff_ ? implicit_ : explicit_;
        return active.stepper->step().and_then([&](Segment segment) -> Result<Segment> {
            if (segment.t1 == end_ || !leaves(active.stiffness->step_times_eigenvalue)) {
                return segment;
            }
            const Probed& other = stiff_ ? explicit_ : implicit_;
            *other.next_step = *active.next_step;
            return other.stepper->start(segment.t1, segment.y1, end_).transform([&] {
                stiff_ = !stiff_;
                count_ = 0;
                calm_ = 0;
                ++system_.statistics.method_switches;
                return std::move(segment);
            });
        });
    }

private:
    // Counts a step with this h times the largest eigenvalue: whether to change the method now.
    [[nodiscard]] auto leaves(double measure) -> bool {
        if (stiff_) {
            count_ = measure < 1.0 ? count_ + 1 : 0;
            return count_ >= 20;
        }
        if (measure > 3.25) {
            calm_ = 0;
            return ++count_ >= 15;
        }
        if (count_ > 0 && ++calm_ >= 6) {
            count_ = 0;
        }
        return false;
    }

    System& system_;
    Probed explicit_;
    Probed implicit_;
    bool stiff_ = false;
    int count_ = 0;
    int calm_ = 0;
    double end_ = 0.0;
};

}  // namespace

auto odesolve_detail::make_collocation(System& system, OdeMethod method) -> Result<std::unique_ptr<Stepper>> {
    return butcher_tableau(method).transform([&](ButcherTableau tableau) -> std::unique_ptr<Stepper> {
        return std::make_unique<Collocation>(system, tableau);
    });
}
auto odesolve_detail::make_composition(System& system, const SeparableSystem& separable, OdeMethod method)
    -> std::unique_ptr<Stepper> {
    return std::make_unique<Composition>(system, separable, method);
}
auto odesolve_detail::make_automatic(System& system) -> std::unique_ptr<Stepper> {
    return std::make_unique<Automatic>(system);
}

}  // namespace nimblecas
