// The fixed step geometric methods of nimblecas.odesolve (Gauss collocation and the compositions of
// Stoermer-Verlet) and the automatic choice of a method.
// @author Olumuyiwa Oluwasanmi

module nimblecas.odesolve;

import std;
import nimblecas.core;

namespace nimblecas {

namespace {

using odesolve_detail::Dense;
using odesolve_detail::Grid;
using odesolve_detail::kRound;
using odesolve_detail::Lu;
using odesolve_detail::Probed;
using odesolve_detail::Segment;
using odesolve_detail::Stepper;
using odesolve_detail::System;
using odesolve_detail::Vector;

// --- Gauss-Legendre collocation ----------------------------------------------

constexpr int kMaxNewton = 50;

class Collocation final : public Stepper {
public:
    Collocation(System& system, ButcherTableau tableau) : system_(system), tableau_(std::move(tableau)) {}

    [[nodiscard]] auto start(double t, std::span<const double> y, double t_end) -> Result<void> override {
        y_.assign(y.begin(), y.end());
        const auto grid = Grid::over(t, t_end, system_.options.initial_step);
        if (!grid) {
            return std::unexpected(grid.error());
        }
        grid_ = *grid;
        return {};
    }

    [[nodiscard]] auto step() -> Result<Segment> override {
        if (auto ok = system_.attempt(); !ok) {
            return std::unexpected(ok.error());
        }
        const std::size_t n = system_.n;
        const std::size_t s = tableau_.stages;
        const double t = grid_.node(grid_.taken);
        const double t1 = grid_.node(grid_.taken + 1);
        const double h = t1 - t;
        Vector f0(n);
        if (auto ok = system_.rhs_at(t, y_, f0); !ok) {
            return std::unexpected(ok.error());
        }
        const auto j = system_.jacobian(t, y_, f0);
        if (!j) {
            return std::unexpected(j.error());
        }
        // I - h (a x J)
        Dense<double> m(s * n, s * n);
        for (std::size_t i = 0; i < s; ++i) {
            for (std::size_t k = 0; k < s; ++k) {
                const double a = h * tableau_.a.at(i * s + k).value();
                const std::size_t first = k * n;
                for (std::size_t r = 0; r < n; ++r) {
                    const std::size_t at = i * n + r;
                    std::ranges::transform((*j).row(r), m.row(at).subspan(first, n).begin(),
                                           [a](double v) { return -a * v; });
                }
            }
        }
        for (std::size_t i = 0; i < s * n; ++i) {
            m[i, i] += 1.0;
        }
        const auto lu = Lu<double>::factor(std::move(m));
        ++system_.statistics.factorizations;
        if (!lu) {
            return make_error<Segment>(MathError::not_converged);
        }
        Dense<double> z(s, n);  // the stages minus y
        for (std::size_t i = 0; i < s; ++i) {
            const double c = h * tableau_.c.at(i).value();
            std::ranges::transform(f0, z.row(i).begin(), [c](double v) { return c * v; });
        }
        Dense<double> f(s, n);
        double before = std::numeric_limits<double>::infinity();
        for (int iteration = 0;; ++iteration) {
            if (auto ok = slopes(t, h, z, f); !ok) {
                return std::unexpected(ok.error());
            }
            Vector residual(s * n, 0.0);
            for (std::size_t i = 0; i < s; ++i) {
                const auto part = std::span<double>{residual}.subspan(i * n, n);
                std::ranges::transform(z.row(i), part.begin(), std::negate{});
                for (std::size_t k = 0; k < s; ++k) {
                    const double a = h * tableau_.a.at(i * s + k).value();
                    std::ranges::transform(part, f.row(k), part.begin(),
                                           [a](double r, double v) { return r + a * v; });
                }
            }
            lu->solve(residual);
            double change = 0.0;
            for (std::size_t i = 0; i < s; ++i) {
                const auto part = std::span<const double>{residual}.subspan(i * n, n);
                auto row = z.row(i);
                std::ranges::transform(row, part, row.begin(), std::plus{});
                for (std::size_t r = 0; r < n; ++r) {
                    const double scale = std::max(std::abs(y_[r]) + std::abs(row[r]), system_.absolute(r));
                    change = std::max(change, std::abs(part[r]) / scale);
                }
            }
            // To the level of rounding, where the correction stops falling.
            if (change <= 8.0 * kRound || (change < 1e-10 && change >= before)) {
                break;
            }
            if (iteration == kMaxNewton || !std::isfinite(change)) {
                return make_error<Segment>(MathError::not_converged);
            }
            before = change;
        }
        if (auto ok = slopes(t, h, z, f); !ok) {
            return std::unexpected(ok.error());
        }
        Segment segment{.t0 = t, .t1 = t1, .y1 = y_, .polynomial = Dense<double>(tableau_.degree + 1, n)};
        std::ranges::copy(y_, segment.polynomial.row(0).begin());
        for (std::size_t i = 0; i < s; ++i) {
            const double b = h * tableau_.b.at(i).value();
            std::ranges::transform(segment.y1, f.row(i), segment.y1.begin(),
                                   [b](double y, double v) { return y + b * v; });
            for (std::size_t k = 0; k < tableau_.degree; ++k) {
                const double w = h * tableau_.dense.at(i * tableau_.degree + k).value();
                const std::size_t power = k + 1;
                auto row = segment.polynomial.row(power);
                std::ranges::transform(row, f.row(i), row.begin(), [w](double a, double v) { return a + w * v; });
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

private:
    [[nodiscard]] auto slopes(double t, double h, const Dense<double>& z, Dense<double>& f) -> Result<void> {
        Vector moved(system_.n);
        for (std::size_t i = 0; i < tableau_.stages; ++i) {
            std::ranges::transform(y_, z.row(i), moved.begin(), std::plus{});
            if (auto ok = system_.rhs_at(t + tableau_.c.at(i).value() * h, moved, f.row(i)); !ok) {
                return ok;
            }
        }
        return {};
    }

    System& system_;
    ButcherTableau tableau_;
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
        const auto grid = Grid::over(t, t_end, system_.options.initial_step);
        if (!grid) {
            return std::unexpected(grid.error());
        }
        grid_ = *grid;
        force_.assign(half, 0.0);
        velocity_.assign(half, 0.0);
        if (auto ok = call(separable_.force, t, q_, force_); !ok) {
            return ok;
        }
        return call(separable_.velocity, t, p_, velocity_);
    }

    [[nodiscard]] auto step() -> Result<Segment> override {
        if (auto ok = system_.attempt(); !ok) {
            return std::unexpected(ok.error());
        }
        const double t = grid_.node(grid_.taken);
        const double t1 = grid_.node(grid_.taken + 1);
        const double h = t1 - t;
        const Vector y0 = joined(q_, p_);
        const Vector f0 = joined(velocity_, force_);
        double now = t;
        Vector v(q_.size());
        for (double w : weights_) {
            const double part = w * h;
            kick(0.5 * part);
            if (auto ok = call(separable_.velocity, now + 0.5 * part, p_, v); !ok) {
                return std::unexpected(ok.error());
            }
            std::ranges::transform(q_, v, q_.begin(), [part](double q, double x) { return q + part * x; });
            now += part;
            if (auto ok = call(separable_.force, now, q_, force_); !ok) {
                return std::unexpected(ok.error());
            }
            kick(0.5 * part);
        }
        if (auto ok = call(separable_.velocity, t1, p_, velocity_); !ok) {
            return std::unexpected(ok.error());
        }
        const Vector y1 = joined(q_, p_);
        if (!odesolve_detail::all_finite(y1)) {
            return make_error<Segment>(MathError::undefined_value);
        }
        ++grid_.taken;
        ++system_.statistics.steps;
        return odesolve_detail::hermite(t, t1, y0, y1, f0, joined(velocity_, force_));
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
        if (auto ok = f(t, x, out); !ok) {
            return ok;
        }
        if (!odesolve_detail::all_finite(out)) {
            return std::unexpected(MathError::undefined_value);
        }
        return {};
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
        auto segment = active.stepper->step();
        if (!segment || segment->t1 == end_) {
            return segment;
        }
        const double measure = active.stiffness->step_times_eigenvalue;
        bool change = false;
        if (!stiff_) {
            if (measure > 3.25) {
                calm_ = 0;
                change = ++count_ >= 15;
            } else if (count_ > 0 && ++calm_ >= 6) {
                count_ = 0;
            }
        } else {
            count_ = measure < 1.0 ? count_ + 1 : 0;
            change = count_ >= 20;
        }
        if (change) {
            const Probed& other = stiff_ ? explicit_ : implicit_;
            *other.next_step = *active.next_step;
            if (auto ok = other.stepper->start(segment->t1, segment->y1, end_); !ok) {
                return std::unexpected(ok.error());
            }
            stiff_ = !stiff_;
            count_ = 0;
            calm_ = 0;
            ++system_.statistics.method_switches;
        }
        return segment;
    }

private:
    System& system_;
    Probed explicit_;
    Probed implicit_;
    bool stiff_ = false;
    int count_ = 0;
    int calm_ = 0;
    double end_ = 0.0;
};

}  // namespace

auto odesolve_detail::make_collocation(System& system, OdeMethod method) -> std::unique_ptr<Stepper> {
    return std::make_unique<Collocation>(system, *butcher_tableau(method));
}
auto odesolve_detail::make_composition(System& system, const SeparableSystem& separable, OdeMethod method)
    -> std::unique_ptr<Stepper> {
    return std::make_unique<Composition>(system, separable, method);
}
auto odesolve_detail::make_automatic(System& system) -> std::unique_ptr<Stepper> {
    return std::make_unique<Automatic>(system);
}

}  // namespace nimblecas
