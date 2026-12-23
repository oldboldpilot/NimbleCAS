// The Adams-Bashforth-Moulton method of nimblecas.odesolve, in variable step and order. The weights
// of each step are the integrals of the polynomial that interpolates the past slopes, computed for
// the actual step lengths.
// @author Olumuyiwa Oluwasanmi

module nimblecas.odesolve;

import std;
import nimblecas.core;

namespace nimblecas {

namespace {

using odesolve_detail::Dense;
using odesolve_detail::Segment;
using odesolve_detail::Stepper;
using odesolve_detail::System;
using odesolve_detail::Vector;

constexpr std::size_t kMaxOrder = 8;  // of the predictor; the corrector is one higher

struct Past {
    double t;
    Vector f;
};

class Adams final : public Stepper {
public:
    explicit Adams(System& system) : system_(system) {}

    [[nodiscard]] auto start(double t, std::span<const double> y, double t_end) -> Result<void> override {
        t_ = t;
        end_ = t_end;
        y_.assign(y.begin(), y.end());
        Vector f(system_.n);
        if (auto ok = system_.rhs_at(t, y_, f); !ok) {
            return ok;
        }
        const auto h = system_.first_step(t, y_, f, 1, t_end);
        if (!h) {
            return std::unexpected(h.error());
        }
        h_ = *h;
        history_.assign(1, Past{t, std::move(f)});
        order_ = 1;
        steady_ = 0;
        return {};
    }

    [[nodiscard]] auto step() -> Result<Segment> override {
        const std::size_t n = system_.n;
        const double direction = end_ >= t_ ? 1.0 : -1.0;
        int failures = 0;
        bool broken = false;
        while (true) {
            if (auto ok = system_.attempt(); !ok) {
                return std::unexpected(ok.error());
            }
            const double size = system_.limit(h_);
            const bool last = size * 1.01 >= std::abs(end_ - t_);
            if (!last) {
                if (auto ok = system_.resolve(t_, size); !ok) {
                    return std::unexpected(broken ? MathError::undefined_value : ok.error());
                }
            }
            const double t1 = last ? end_ : t_ + direction * size;
            const double h = t1 - t_;
            const Vector predicted = advance(integral(h, order_, std::nullopt), 1.0);
            Vector slope(n);
            bool finite = odesolve_detail::all_finite(predicted);
            if (finite) {
                const auto ok = system_.rhs(t1, predicted, slope);
                if (!ok) {
                    return std::unexpected(ok.error());
                }
                finite = *ok;
            }
            Segment segment{.t0 = t_, .t1 = t1, .y1 = {}, .polynomial = {}};
            double error = 0.0;
            if (finite) {
                segment.polynomial = integral(h, order_, slope);
                segment.y1 = advance(segment.polynomial, 1.0);
                error = difference(segment.y1, advance(integral(h, order_ - 1, slope), 1.0));
            }
            Vector f1(n);
            if (finite && std::isfinite(error) && error <= 1.0) {
                const auto ok = system_.rhs(t1, segment.y1, f1);
                if (!ok) {
                    return std::unexpected(ok.error());
                }
                finite = *ok;
            }
            if (!finite || !std::isfinite(error)) {
                ++system_.statistics.rejected;
                h_ = 0.25 * std::abs(h);
                order_ = 1;
                steady_ = 0;
                broken = true;
                continue;
            }
            if (error > 1.0) {
                ++system_.statistics.rejected;
                const double q = static_cast<double>(order_);
                h_ = std::abs(h) * std::clamp(0.9 * std::pow(error, -1.0 / (q + 1.0)), 0.2, 0.9);
                if (++failures >= 2) {
                    order_ = failures >= 3 ? 1 : std::max<std::size_t>(1, order_ - 1);
                    steady_ = 0;
                }
                broken = false;
                continue;
            }
            choose(h, segment.y1, slope, error, failures > 0);
            history_.insert(history_.begin(), Past{t1, std::move(f1)});
            if (history_.size() > kMaxOrder + 1) {
                history_.pop_back();
            }
            t_ = t1;
            y_ = segment.y1;
            ++system_.statistics.steps;
            return segment;
        }
    }

private:
    // y + h times the integral from 0 to s of the polynomial through the last `count` slopes and,
    // if given, the one at the end of the step, as a polynomial in s.
    [[nodiscard]] auto integral(double h, std::size_t count, const std::optional<Vector>& end) const
        -> Dense<double> {
        const std::size_t n = system_.n;
        const std::size_t points = count + (end ? 1 : 0);
        Vector nodes;
        Dense<double> values(points, n);
        for (std::size_t j = 0; j < count; ++j) {
            nodes.push_back((history_.at(j).t - t_) / h);
            std::ranges::copy(history_.at(j).f, values.row(j).begin());
        }
        if (end) {
            nodes.push_back(1.0);
            std::ranges::copy(*end, values.row(count).begin());
        }
        const Dense<double> slopes = odesolve_detail::interpolating(nodes, values);
        Dense<double> p(points + 1, n);
        std::ranges::copy(y_, p.row(0).begin());
        for (std::size_t m = 0; m < points; ++m) {
            const double w = h / static_cast<double>(m + 1);
            const std::size_t power = m + 1;
            std::ranges::transform(slopes.row(m), p.row(power).begin(), [w](double v) { return w * v; });
        }
        return p;
    }

    [[nodiscard]] auto advance(const Dense<double>& p, double s) const -> Vector {
        Vector out(system_.n);
        odesolve_detail::evaluate(p, s, out);
        return out;
    }

    [[nodiscard]] auto difference(const Vector& a, const Vector& b) const -> double {
        Vector d(a.size());
        std::ranges::transform(a, b, d.begin(), std::minus{});
        return system_.error_norm(d, y_, a);
    }

    // The order and the length of the next step, from the errors the neighbouring orders would have.
    auto choose(double h, const Vector& y1, const Vector& slope, double error, bool failed) -> void {
        const auto factor = [](double e, std::size_t q) {
            return e == 0.0 ? 10.0 : std::pow(e, -1.0 / static_cast<double>(q + 1));
        };
        std::size_t best = order_;
        double gain = factor(error, order_);
        ++steady_;
        if (order_ > 1) {
            const double lower = difference(advance(integral(h, order_ - 1, slope), 1.0),
                                            advance(integral(h, order_ - 2, slope), 1.0));
            if (std::isfinite(lower) && factor(lower, order_ - 1) > gain) {
                best = order_ - 1;
                gain = factor(lower, order_ - 1);
            }
        }
        if (!failed && steady_ > order_ && order_ < kMaxOrder && history_.size() > order_) {
            const double higher = difference(advance(integral(h, order_ + 1, slope), 1.0), y1);
            if (std::isfinite(higher) && factor(higher, order_ + 1) > gain) {
                best = order_ + 1;
                gain = factor(higher, order_ + 1);
            }
        }
        if (best != order_) {
            order_ = best;
            steady_ = 0;
        }
        h_ = std::abs(h) * std::clamp(0.9 * gain, 0.5, failed ? 1.0 : 2.0);
    }

    System& system_;
    Vector y_;
    std::vector<Past> history_;  // newest first
    std::size_t order_ = 1;
    std::size_t steady_ = 0;  // steps at this order
    double t_ = 0.0;
    double end_ = 0.0;
    double h_ = 0.0;
};

}  // namespace

auto odesolve_detail::make_adams(System& system) -> std::unique_ptr<Stepper> {
    return std::make_unique<Adams>(system);
}

}  // namespace nimblecas
