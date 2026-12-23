// The driver of nimblecas.odesolve: the problem, the accepted steps, the events and the solution.
// @author Olumuyiwa Oluwasanmi

module nimblecas.odesolve;

import std;
import nimblecas.core;
import :steppers;

namespace nimblecas {

namespace odesolve_detail {

auto all_finite(std::span<const double> values) -> bool {
    for (const double v : values) {
        if (!std::isfinite(v)) {
            return false;
        }
    }
    return true;
}

auto add_scaled(std::span<double> y, double weight, std::span<const double> k) -> void {
    const std::size_t n = y.size();
    for (std::size_t i = 0; i < n; ++i) {
        y[i] += weight * k[i];
    }
}

auto scale_and_add(std::span<double> y, double s, std::span<const double> c) -> void {
    const std::size_t n = y.size();
    for (std::size_t i = 0; i < n; ++i) {
        y[i] = y[i] * s + c[i];
    }
}

auto System::rhs(double t, std::span<const double> y, std::span<double> out) -> Result<bool> {
    ++statistics.evaluations;
    std::ranges::fill(out, 0.0);
    return f(t, y, out).transform([&] { return all_finite(out); });
}

auto System::rhs_at(double t, std::span<const double> y, std::span<double> out) -> Result<void> {
    return rhs(t, y, out).and_then([](bool finite) { return finite ? Result<void>{} : make_error<void>(MathError::undefined_value); });
}

auto System::jacobian(double t, std::span<const double> y, std::span<const double> f0)
    -> Result<Dense<double>> {
    ++statistics.jacobians;
    Dense<double> j(n, n);
    if (options.jacobian) {
        Vector values(n * n, 0.0);
        return options.jacobian(t, y, values).and_then([&]() -> Result<Dense<double>> {
            if (!all_finite(values)) {
                return make_error<Dense<double>>(MathError::undefined_value);
            }
            for (std::size_t i = 0; i < n; ++i) {
                std::ranges::copy(std::span<const double>{values}.subspan(i * n, n), j.row(i).begin());
            }
            return std::move(j);
        });
    }
    Vector moved(y.begin(), y.end());
    Vector out(n);
    return try_for_each(std::views::iota(0UZ, n), [&](std::size_t c) {
        const double step = std::sqrt(kRound) * std::max(std::abs(y[c]), 1e-5);
        moved[c] = y[c] + step;
        const double exact = moved[c] - y[c];
        return rhs_at(t, moved, out).transform([&] {
            for (std::size_t r = 0; r < n; ++r) {
                j[r, c] = (out[r] - f0[r]) / exact;
            }
            moved[c] = y[c];
        });
    }).transform([&] { return std::move(j); });
}

auto System::time_derivative(double t, std::span<const double> y, std::span<const double> f0, double step)
    -> Result<Vector> {
    const double near = t + step;
    const double far = near + step;
    const double h = near - t;
    const double k = far - t;
    Vector first(n);
    Vector second(n);
    return rhs_at(near, y, first).and_then([&] { return rhs_at(far, y, second); }).transform([&] {
        // The slope at t of the parabola through the three points; h and k are the rounded distances.
        Vector out(n);
        for (std::size_t i = 0; i < n; ++i) {
            const double a = (first[i] - f0[i]) / h;
            const double b = (second[i] - f0[i]) / k;
            out[i] = a + (a - b) * (h / (k - h));
        }
        return out;
    });
}

auto System::attempt() -> Result<void> {
    if (attempts >= options.max_steps) {
        return std::unexpected(MathError::not_converged);
    }
    ++attempts;
    return {};
}

auto System::resolve(double t, double h) const -> Result<void> {
    const double size = std::abs(h);
    if (!(size > 10.0 * kRound * std::abs(t)) || !(size > std::numeric_limits<double>::min()) ||
        size < options.min_step) {
        return std::unexpected(MathError::not_converged);
    }
    return {};
}

auto System::absolute(std::size_t i) const -> double {
    return options.absolute_by_component.empty() ? options.absolute : options.absolute_by_component.at(i);
}

auto System::error_norm(std::span<const double> error, std::span<const double> y0,
                        std::span<const double> y1) const -> double {
    double sum = 0.0;
    for (std::size_t i = 0; i < error.size(); ++i) {
        const double scale = absolute(i) + options.relative * std::max(std::abs(y0[i]), std::abs(y1[i]));
        const double e = error[i] / scale;
        sum += e * e;
    }
    return std::sqrt(sum / static_cast<double>(error.size()));
}

auto System::limit(double h) const -> double {
    return options.max_step > 0.0 ? std::min(std::abs(h), options.max_step) : std::abs(h);
}

auto System::first_step(double t, std::span<const double> y, std::span<const double> f0, int order,
                        double t_end) -> Result<double> {
    const double span = std::abs(t_end - t);
    if (options.initial_step > 0.0) {
        return std::min(limit(options.initial_step), span);
    }
    const double direction = t_end >= t ? 1.0 : -1.0;
    const double d0 = error_norm(y, y, y);
    const double d1 = error_norm(f0, y, y);
    double h0 = d0 < 1e-5 || d1 < 1e-5 ? 1e-6 : 0.01 * d0 / d1;
    h0 = std::min(limit(h0), span);
    if (!(h0 > 0.0) || !std::isfinite(h0)) {
        h0 = std::min(1e-6, span);
    }
    Vector y1(y.begin(), y.end());
    std::ranges::transform(y1, f0, y1.begin(),
                           [&](double v, double k) { return v + direction * h0 * k; });
    Vector f1(n);
    return rhs(t + direction * h0, y1, f1).transform([&](bool finite) {
        if (!finite) {
            return h0;  // the first step will shrink as it needs to
        }
        std::ranges::transform(f1, f0, f1.begin(), std::minus{});
        const double d2 = error_norm(f1, y, y) / h0;
        const double top = std::max(d1, d2);
        const double h1 = top <= 1e-15 ? std::max(1e-6, h0 * 1e-3)
                                       : std::pow(0.01 / top, 1.0 / static_cast<double>(order + 1));
        double h = std::min({100.0 * h0, limit(h1), span});
        if (!(h > 0.0) || !std::isfinite(h)) {
            h = h0;
        }
        return std::max(h, std::min(span, 100.0 * kRound * std::abs(t)));
    });
}

auto target(const System& system, double t, double end, double h, bool broken) -> Result<Target> {
    const double direction = end >= t ? 1.0 : -1.0;
    const double size = system.limit(h);
    if (size * 1.01 >= std::abs(end - t)) {
        return Target{end, std::abs(end - t)};
    }
    return system.resolve(t, size)
        .transform([&] {
            const double t1 = t + direction * size;
            return Target{t1, std::abs(t1 - t)};
        })
        .transform_error([broken](MathError e) { return broken ? MathError::undefined_value : e; });
}

auto Grid::over(double t0, double t1, double h) -> Result<Grid> {
    const double ratio = std::abs(t1 - t0) / h;
    if (!(ratio < 1e12)) {
        return make_error<Grid>(MathError::not_converged);
    }
    const auto count = std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(ratio * (1.0 - 1e-12))));
    return Grid{.start = t0, .end = t1, .h = (t1 - t0) / static_cast<double>(count), .count = count};
}

auto evaluate(const Dense<double>& polynomial, double s, std::span<double> out) -> void {
    std::ranges::fill(out, 0.0);
    for (std::size_t k = polynomial.rows(); k-- > 0;) {
        scale_and_add(out, s, polynomial.row(k));
    }
}

auto hermite(double t0, double t1, std::span<const double> y0, std::span<const double> y1,
             std::span<const double> f0, std::span<const double> f1) -> Segment {
    const std::size_t n = y0.size();
    const double h = t1 - t0;
    Segment s{.t0 = t0, .t1 = t1, .y1 = Vector(y1.begin(), y1.end()), .polynomial = Dense<double>(4, n)};
    for (std::size_t i = 0; i < n; ++i) {
        const double rise = y1[i] - y0[i];
        s.polynomial[0, i] = y0[i];
        s.polynomial[1, i] = h * f0[i];
        s.polynomial[2, i] = 3.0 * rise - h * (2.0 * f0[i] + f1[i]);
        s.polynomial[3, i] = -2.0 * rise + h * (f0[i] + f1[i]);
    }
    return s;
}

auto interpolating(std::span<const double> nodes, const Dense<double>& values) -> Dense<double> {
    const std::size_t count = nodes.size();
    const std::size_t n = values.cols();
    // Newton's divided differences, then the Newton form multiplied out.
    Dense<double> d = values;
    for (std::size_t level = 1; level < count; ++level) {
        for (std::size_t i = count - 1; i >= level; --i) {
            const std::size_t before = i - level;
            const double width = nodes[i] - nodes[before];
            const std::size_t above = i - 1;
            auto row = d.row(i);
            std::ranges::transform(row, d.row(above), row.begin(),
                                   [width](double a, double b) { return (a - b) / width; });
        }
    }
    Dense<double> p(count, n);
    for (std::size_t k = count; k-- > 0;) {
        // p = p * (s - nodes[k]) + d[k]
        const auto constant = d.row(k);
        for (std::size_t power = count; power-- > 0;) {
            const std::size_t below = power == 0 ? 0 : power - 1;
            const std::span<const double> lower = power == 0 ? constant : std::span<const double>{p.row(below)};
            const double node = nodes[k];
            auto row = p.row(power);
            std::ranges::transform(lower, row, row.begin(),
                                   [node](double a, double b) { return a - node * b; });
        }
    }
    return p;
}

struct Recorder {
    OdeSolution solution;
    bool continuous;
    // continuous: the polynomials are kept, for at().
    Recorder(double t0, std::span<const double> y0, bool continuous_) : continuous(continuous_) {
        solution.dimension_ = y0.size();
        solution.times_.push_back(t0);
        solution.states_.assign(y0.begin(), y0.end());
    }
    // The segment up to the fraction `fraction` of it, ending in the state y.
    auto add(const Segment& segment, double from, double to, double t, std::span<const double> y)
        -> void {
        const double previous = solution.times_.back();
        if (t == previous) {
            std::ranges::copy(y, std::span<double>{solution.states_}.last(y.size()).begin());
            return;
        }
        // Re-expand the polynomial about `from`: s = from + (to - from) u.
        const std::size_t degree = continuous ? segment.polynomial.rows() : 0;
        const std::size_t n = segment.polynomial.cols();
        std::vector<double> c(degree * n);
        for (std::size_t k = 0; k < degree; ++k) {
            std::ranges::copy(segment.polynomial.row(k), std::span<double>{c}.subspan(k * n, n).begin());
        }
        const auto row = [&c, n](std::size_t k) { return std::span<double>{c}.subspan(k * n, n); };
        if (from != 0.0) {
            for (std::size_t pass = 0; pass + 1 < degree; ++pass) {
                for (std::size_t k = degree - 1; k-- > pass;) {
                    add_scaled(row(k), from, row(k + 1));
                }
            }
        }
        if (to - from != 1.0) {
            double power = 1.0;
            for (std::size_t k = 0; k < degree; ++k, power *= to - from) {
                std::ranges::for_each(row(k), [power](double& v) { v *= power; });
            }
        }
        solution.times_.push_back(t);
        solution.states_.insert(solution.states_.end(), y.begin(), y.end());
        solution.widths_.push_back(t - previous);
        solution.polynomials_.push_back(std::move(c));
    }
    [[nodiscard]] auto time() const -> double { return solution.final_time(); }
    [[nodiscard]] auto state() const -> Vector { return solution.final_state(); }
    auto event(OdeEventRecord record) -> void { solution.events_.push_back(std::move(record)); }
    [[nodiscard]] auto events() const -> std::size_t { return solution.events_.size(); }
    [[nodiscard]] auto finish(const OdeStatistics& statistics, OdeStop stop) -> OdeSolution {
        solution.statistics_ = statistics;
        solution.stop_ = stop;
        return std::move(solution);
    }
};

namespace {

constexpr std::size_t kSamples = 8;  // of each event function in each step

struct Watch {
    int side = 0;          // the sign g has on the way to its next crossing; 0 when not known
    bool fresh = true;     // to be found on the next step
    double zero = 1e3 * kRound;  // |g| at most this is a zero
    std::optional<double> last = std::nullopt;  // the time it last occurred
};

auto sign_of(double v) -> int { return v > 0.0 ? 1 : v < 0.0 ? -1 : 0; }

// What the events of one step did. Without a stop or a restart, the step remains to be recorded
// from the fraction `done` of it.
struct Outcome {
    std::optional<OdeStop> stop = std::nullopt;
    bool restart = false;
    double done = 0.0;
};

class Events {
public:
    Events(System& system, const std::vector<OdeEvent>& events)
        : system_(system), events_(events), watches_(events.size()), sampled_(system.n) {}

    [[nodiscard]] auto value(std::size_t index, double t, std::span<const double> y) const
        -> Result<double> {
        return events_.at(index).g(t, y).and_then([](double v) {
            return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::undefined_value);
        });
    }

    // Records the events of one step, truncating it at a reset or a terminal event.
    [[nodiscard]] auto step(const Segment& segment, Recorder& record) -> Result<Outcome> {
        double done = 0.0;  // the fraction of the step already recorded
        return wake(segment).and_then([&] {
            return until_found<Outcome>([&] {
                return crossings(segment, done).and_then([&](const Crossings& next) { return pass(segment, record, next, done); });
            });
        });
    }

private:
    // The next crossing of each event in a step.
    struct Crossings {
        std::vector<std::optional<double>> roots;  // the fraction of the step
        std::vector<int> sides;                    // the sign before it, or at the end
        double first = 2.0;                        // the least root; above 1 when there is none
    };

    [[nodiscard]] auto crossings(const Segment& segment, double done) const -> Result<Crossings> {
        Crossings out{.roots = std::vector<std::optional<double>>(events_.size()), .sides = std::vector<int>(events_.size())};
        return try_for_each(std::views::iota(0UZ, events_.size()), [&](std::size_t i) {
            return locate(i, segment, done, out.sides[i]).transform([&](const std::optional<double>& root) {
                out.roots[i] = root;
                out.first = std::min(out.first, root.value_or(2.0));
            });
        }).transform([&] { return std::move(out); });
    }

    // Goes on to the first of the crossings, or to the end of the step. Empty when there may be more
    // of them after that; `done` is then where the search goes on.
    [[nodiscard]] auto pass(const Segment& segment, Recorder& record, const Crossings& next, double& done)
        -> Result<std::optional<Outcome>> {
        const double first = next.first;
        if (first > 1.0) {
            for (std::size_t i = 0; i < events_.size(); ++i) {
                watches_[i].side = next.sides[i];
            }
            return Outcome{.done = done};
        }
        const double t = time(segment, first);
        Vector before(system_.n);
        at(segment, first, before);
        Vector after = before;
        std::vector<std::size_t> fired;
        return try_for_each(std::views::iota(0UZ, events_.size()),
                            [&](std::size_t i) {
                                return value(i, t, before).and_then([&](double v) { return update(i, segment, next, t, v, fired); });
                            })
            .and_then([&] { return record_events(fired, t, after, record); })
            .transform([&]() -> std::optional<Outcome> {
                const bool terminal = std::ranges::any_of(fired, [&](std::size_t i) { return events_[i].terminal; });
                const bool reset = std::ranges::any_of(fired, [&](std::size_t i) { return static_cast<bool>(events_[i].reset); });
                if (reset || terminal) {
                    record.add(segment, done, first, t, after);
                    if (terminal) {
                        return Outcome{.stop = OdeStop::terminal_event};
                    }
                    for (Watch& watch : watches_) {
                        watch.fresh = true;
                    }
                    return Outcome{.restart = true};
                }
                record.add(segment, done, first, t, before);
                done = first;
                return done >= 1.0 ? std::optional{Outcome{.done = done}} : std::nullopt;
            });
    }

    // The watch of event i, whose function has the value v at the time t of the first crossing; an
    // event that crosses there is added to `fired`.
    [[nodiscard]] auto update(std::size_t i, const Segment& segment, const Crossings& next, double t, double v,
                              std::vector<std::size_t>& fired) -> Result<void> {
        Watch& watch = watches_[i];
        if (next.roots[i].value_or(2.0) - next.first > 8.0 * kRound) {
            if (v != 0.0) {
                watch.side = sign_of(v);
            }
            return {};
        }
        if (watch.last && std::abs(t - *watch.last) <= 1e3 * kRound * std::max(1.0, std::abs(t))) {
            return make_error<void>(MathError::not_converged);
        }
        watch.last = t;
        watch.zero = std::max(1e3 * kRound, 4.0 * std::abs(v));
        fired.push_back(i);
        if (v != 0.0) {
            watch.side = -next.sides[i];  // the sign before the crossing is sides[i]
            return {};
        }
        if (next.first < 1.0) {
            // g may only touch zero here: the sign it leaves with is that of a step of
            // 1e-7 further on.
            return sample(i, segment, std::min(next.first + 1e-7, 1.0)).transform([&](double ahead) { watch.side = sign_of(ahead); });
        }
        watch.fresh = true;  // the next step shows it
        return {};
    }

    // Records the events that fired at t and applies their resets to `after`.
    [[nodiscard]] auto record_events(const std::vector<std::size_t>& fired, double t, Vector& after, Recorder& record) const
        -> Result<void> {
        return try_for_each(fired, [&](std::size_t i) -> Result<void> {
            if (record.events() >= system_.options.max_events) {
                return make_error<void>(MathError::not_converged);
            }
            OdeEventRecord entry{.event = i, .t = t, .before = after, .after = {}};
            return (events_[i].reset ? events_[i].reset(t, after) : Result<void>{}).and_then([&]() -> Result<void> {
                if (events_[i].reset && !all_finite(after)) {
                    return make_error<void>(MathError::undefined_value);
                }
                entry.after = after;
                record.event(std::move(entry));
                return {};
            });
        });
    }

    static auto at(const Segment& segment, double s, std::span<double> y) -> void {
        if (s >= 1.0) {
            std::ranges::copy(segment.y1, y.begin());
        } else {
            evaluate(segment.polynomial, s, y);
        }
    }
    static auto time(const Segment& segment, double s) -> double {
        return s >= 1.0 ? segment.t1 : segment.t0 + s * (segment.t1 - segment.t0);
    }
    [[nodiscard]] auto sample(std::size_t i, const Segment& segment, double s) const -> Result<double> {
        at(segment, s, sampled_);
        return value(i, time(segment, s), sampled_);
    }

    // The signs at a start: g itself, or where that is zero, the way it is leaving.
    [[nodiscard]] auto wake(const Segment& segment) -> Result<void> {
        return try_for_each(std::views::iota(0UZ, events_.size()), [&](std::size_t i) -> Result<void> {
            Watch& watch = watches_[i];
            if (!watch.fresh) {
                return {};
            }
            watch.fresh = false;
            return sample(i, segment, 0.0).and_then([&](double v) -> Result<void> {
                if (std::abs(v) > watch.zero) {
                    watch.side = sign_of(v);
                    return {};
                }
                // A step of 1e-7 along the slope of the continuous output at its start.
                Vector y(segment.polynomial.row(0).begin(), segment.polynomial.row(0).end());
                std::ranges::transform(y, segment.polynomial.row(1), y.begin(),
                                       [](double a, double b) { return a + 1e-7 * b; });
                return value(i, time(segment, 1e-7), y).transform([&](double moved) { watch.side = sign_of(moved - v); });
            });
        });
    }

    // Where side g is least on [a, b], by golden section, stopping as soon as it is not positive.
    [[nodiscard]] auto dip(std::size_t i, const Segment& segment, double a, double b, int side) const
        -> Result<std::optional<double>> {
        constexpr double shrink = 0.6180339887498949;
        const auto at_point = [&](double s) {
            return sample(i, segment, s).transform([&](double v) { return side * v; });
        };
        struct Bracket {
            double a;
            double b;
            double c;  // inside, with the value fc
            double d;
            double fc;
            double fd;
            int count = 0;
            std::optional<double> found = std::nullopt;
        };
        const auto open = [](const Bracket& x) { return !x.found && x.count < 60 && x.b - x.a > 1e-10; };
        const auto narrow = [&](Bracket x) -> Result<Bracket> {
            ++x.count;
            if (x.fc <= 0.0 || x.fd <= 0.0) {
                x.found = x.fc <= 0.0 ? x.c : x.d;
                return x;
            }
            if (x.fc < x.fd) {
                x.b = x.d;
                x.d = x.c;
                x.fd = x.fc;
                x.c = x.b - shrink * (x.b - x.a);
                return at_point(x.c).transform([&](double v) {
                    x.fc = v;
                    return x;
                });
            }
            x.a = x.c;
            x.c = x.d;
            x.fc = x.fd;
            x.d = x.a + shrink * (x.b - x.a);
            return at_point(x.d).transform([&](double v) {
                x.fd = v;
                return x;
            });
        };
        const double c = b - shrink * (b - a);
        const double d = a + shrink * (b - a);
        return at_point(c)
            .and_then([&](double fc) { return at_point(d).transform([&](double fd) { return Bracket{a, b, c, d, fc, fd}; }); })
            .and_then([&](const Bracket& start) { return try_while(start, open, narrow); })
            .transform([](const Bracket& x) { return x.found; });
    }

    // Whether side g has a minimum inside [a, b]: it falls from a and rises into b.
    [[nodiscard]] auto turns(std::size_t i, const Segment& segment, double a, double b, int side,
                             double at_a, double at_b) const -> Result<bool> {
        const double step = 1e-6 * (b - a);
        return sample(i, segment, a + step).and_then([&](double after) {
            return sample(i, segment, b - step).transform([&, after](double before) {
                return side * after < side * at_a && side * before < side * at_b;
            });
        });
    }

    // The crossing between a, where g has the sign side, and b, where it does not.
    [[nodiscard]] auto bisect(std::size_t i, const Segment& segment, double a, double b,
                              int side) const -> Result<double> {
        using Bracket = std::pair<double, double>;
        const auto middle = [](const Bracket& x) { return 0.5 * (x.first + x.second); };
        const auto open = [&](const Bracket& x) {
            const double mid = middle(x);
            return !(mid <= x.first || mid >= x.second || x.second - x.first <= 4.0 * kRound);
        };
        return try_while(Bracket{a, b}, open, [&](const Bracket& x) {
            const double mid = middle(x);
            return sample(i, segment, mid).transform([&](double m) { return sign_of(m) == side ? Bracket{mid, x.second} : Bracket{x.first, mid}; });
        }).transform([](const Bracket& x) { return x.second; });
    }

    // The values of g at `from` and at the samples after it: where, g.
    [[nodiscard]] auto samples(std::size_t i, const Segment& segment, double from) const
        -> Result<std::vector<std::pair<double, double>>> {
        std::vector<double> at_s{from};
        const std::size_t looks = std::clamp<std::size_t>(events_[i].samples, 1, kSamples);
        for (std::size_t k = 1; k <= looks; ++k) {
            const double s = static_cast<double>(k) / static_cast<double>(looks);
            if (s > from) {
                at_s.push_back(s);
            }
        }
        return try_transform(at_s, [&](double s) { return sample(i, segment, s).transform([s](double g) { return std::pair{s, g}; }); });
    }

    // The first crossing of event i after the fraction `from`, if any. `side` is left as the sign
    // before that crossing, or at the end of the step when there is none. Between samples of one sign, where they show g turning back from
    // zero, its extremum is searched for a pair of crossings.
    [[nodiscard]] auto locate(std::size_t i, const Segment& segment, double from, int& side) const
        -> Result<std::optional<double>> {
        using Point = std::pair<double, double>;  // where, g
        using Found = Result<std::optional<double>>;
        side = watches_[i].side;
        const int direction = events_[i].direction;
        const auto wanted = [&](int before) {
            return direction == 0 || direction == -before;
        };
        const auto crossing = [&](double a, double b, int before) -> Found {
            return bisect(i, segment, a, b, before).transform([](double root) { return std::optional{root}; });
        };
        return samples(i, segment, from).and_then([&](const std::vector<Point>& g) {
            // The two samples before the present one.
            std::optional<Point> older;
            Point last = g.front();
            return try_find_first(std::views::iota(1UZ, g.size()), [&](std::size_t k) -> Found {
                const Point here = g.at(k);
                const int now = sign_of(here.second);
                // A change of sign between the last sample and this one, or on to the next one.
                const auto change = [&]() -> Found {
                    if (side != 0 && now != side && wanted(side)) {
                        return crossing(last.first, here.first, side);
                    }
                    if (now != 0) {
                        side = now;
                    } else if (side != 0 && direction != 0) {
                        side = 0;
                    }
                    older = last;
                    last = here;
                    return std::nullopt;
                };
                // A dip between samples of one sign: it is inside (older, here) when `last` is nearer
                // zero than both, and may be in an end interval of the step.
                if (!events_[i].dips || side == 0 || now != side || sign_of(last.second) != side) {
                    return change();
                }
                const bool turn = older && sign_of(older->second) == side &&
                                  side * last.second < side * older->second &&
                                  side * last.second <= side * here.second;
                const double low = turn ? older->first : last.first;
                const bool at_end = !turn && (k == 1 || k + 1 == g.size());
                return (at_end ? turns(i, segment, last.first, here.first, side, last.second, here.second) : Result<bool>{turn})
                    .and_then([&](bool search) { return search ? dip(i, segment, low, here.first, side) : Found{std::nullopt}; })
                    .and_then([&](const std::optional<double>& inside) {
                        if (!inside) {
                            return change();
                        }
                        // Out and back: the first crossing leaves side, the second returns.
                        return crossing(low, *inside, side).and_then([&](const std::optional<double>& first) {
                            if (wanted(side)) {
                                return Found{first};
                            }
                            side = -side;
                            return crossing(*inside, here.first, side);
                        });
                    });
            });
        });
    }

    System& system_;
    const std::vector<OdeEvent>& events_;
    std::vector<Watch> watches_;
    mutable Vector sampled_;  // the state that sample() asks about
};

}  // namespace

auto integrate(System& system, Stepper& stepper, double t0, std::span<const double> y0, double t1)
    -> Result<OdeSolution> {
    Recorder record(t0, y0, system.options.continuous);
    if (t0 == t1) {
        return record.finish(system.statistics, OdeStop::end_reached);
    }
    Events events(system, system.options.events);
    const bool watching = !system.options.events.empty();
    const auto finished = [&](OdeStop stop) { return std::optional{record.finish(system.statistics, stop)}; };
    // Records an accepted step; the solution when it was the last one.
    const auto take = [&](const Segment& segment, const Outcome& outcome) -> Result<std::optional<OdeSolution>> {
        if (outcome.stop) {
            return finished(*outcome.stop);
        }
        if (outcome.restart) {
            const double t = record.time();
            if (t == t1) {
                return finished(OdeStop::end_reached);
            }
            const Vector y = record.state();
            return stepper.start(t, y, t1).transform([] { return std::optional<OdeSolution>{}; });
        }
        if (outcome.done < 1.0) {
            record.add(segment, outcome.done, 1.0, segment.t1, segment.y1);
        }
        return segment.t1 == t1 ? finished(OdeStop::end_reached) : std::nullopt;
    };
    return stepper.start(t0, y0, t1).and_then([&] {
        return until_found<OdeSolution>([&] {
            return stepper.step().and_then([&](const Segment& segment) {
                return (watching ? events.step(segment, record) : Result<Outcome>{Outcome{}})
                    .and_then([&](const Outcome& outcome) { return take(segment, outcome); });
            });
        });
    });
}

}  // namespace odesolve_detail

// --- OdeSolution -------------------------------------------------------------

auto OdeSolution::state(std::size_t node) const -> Result<std::vector<double>> {
    if (node >= times_.size()) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const auto row = std::span<const double>{states_}.subspan(node * dimension_, dimension_);
    return std::vector<double>(row.begin(), row.end());
}

auto OdeSolution::final_state() const -> std::vector<double> {
    const auto row = std::span<const double>{states_}.last(dimension_);
    return {row.begin(), row.end()};
}

auto OdeSolution::at(double t) const -> Result<std::vector<double>> {
    const bool forward = times_.back() >= times_.front();
    const double low = forward ? times_.front() : times_.back();
    const double high = forward ? times_.back() : times_.front();
    if (!(t >= low && t <= high)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    // The first node not before t in the order of integration.
    const auto it = std::ranges::lower_bound(times_, t, [forward](double a, double b) {
        return forward ? a < b : a > b;
    });
    const auto node = static_cast<std::size_t>(std::ranges::distance(times_.begin(), it));
    if (*it == t) {
        return state(node);
    }
    const std::size_t step = node - 1;
    const double s = (t - times_.at(step)) / widths_.at(step);
    const std::span<const double> c{polynomials_.at(step)};
    if (c.empty()) {  // solved without continuous output
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> out(dimension_, 0.0);
    for (std::size_t k = c.size() / dimension_; k-- > 0;) {
        odesolve_detail::scale_and_add(out, s, c.subspan(k * dimension_, dimension_));
    }
    return out;
}

// --- The solvers -------------------------------------------------------------

namespace {

auto positive_or_zero(double v) -> bool { return v >= 0.0 && std::isfinite(v); }

auto needs_fixed_step(OdeMethod m) -> bool {
    using enum OdeMethod;
    return m == rk4 || m == implicit_midpoint || m == gauss4 || m == gauss6 || m == verlet ||
           m == yoshida4 || m == yoshida6 || m == yoshida8;
}
auto takes_mass(OdeMethod m) -> bool {
    return m == OdeMethod::radau5 || m == OdeMethod::bdf || m == OdeMethod::rodas4;
}

auto valid(const OdeOptions& o, std::span<const double> y0, double t0, double t1) -> bool {
    const std::size_t n = y0.size();
    const auto positive = [](double v) { return v > 0.0 && std::isfinite(v); };
    return n > 0 && std::isfinite(t0) && std::isfinite(t1) && std::isfinite(t1 - t0) &&
           odesolve_detail::all_finite(y0) && positive_or_zero(o.relative) &&
           (o.absolute_by_component.empty()
                ? positive(o.absolute)
                : o.absolute_by_component.size() == n &&
                      std::ranges::all_of(o.absolute_by_component, positive)) &&
           positive_or_zero(o.initial_step) && positive_or_zero(o.min_step) && o.max_step >= 0.0 &&
           o.max_steps > 0 && (!needs_fixed_step(o.method) || o.initial_step > 0.0) &&
           std::ranges::all_of(o.events,
                               [](const OdeEvent& e) {
                                   return e.g && e.direction >= -1 && e.direction <= 1;
                               }) &&
           (o.mass.empty() || (takes_mass(o.method) && o.mass.size() == n * n &&
                               odesolve_detail::all_finite(o.mass)));
}

}  // namespace

auto solve_ivp(const OdeRhs& f, double t0, std::span<const double> y0, double t1,
               const OdeOptions& options) -> Result<OdeSolution> {
    using enum OdeMethod;
    const OdeMethod m = options.method;
    if (!f || !valid(options, y0, t0, t1) || m == verlet || m == yoshida4 || m == yoshida6 ||
        m == yoshida8) {
        return make_error<OdeSolution>(MathError::domain_error);
    }
    odesolve_detail::System system{.f = f, .options = options, .n = y0.size()};
    if (m == automatic && !options.mass.empty()) {
        return make_error<OdeSolution>(MathError::domain_error);
    }
    using Made = Result<std::unique_ptr<odesolve_detail::Stepper>>;
    const auto stepper = [&]() -> Made {
        switch (m) {
            case dormand_prince54:
            case dop853:
            case rk4: return odesolve_detail::make_explicit(system, m);
            case radau5: return odesolve_detail::make_radau(system);
            case bdf: return odesolve_detail::make_bdf(system);
            case rodas4: return odesolve_detail::make_rodas(system);
            case adams: return odesolve_detail::make_adams(system);
            case implicit_midpoint:
            case gauss4:
            case gauss6: return odesolve_detail::make_collocation(system, m);
            case automatic: return odesolve_detail::make_automatic(system);
            default: return Made{std::unexpect, MathError::domain_error};
        }
    };
    return stepper().and_then([&](const std::unique_ptr<odesolve_detail::Stepper>& made) {
        return odesolve_detail::integrate(system, *made, t0, y0, t1);
    });
}

auto solve_separable(const SeparableSystem& separable, double t0, std::span<const double> q0,
                     std::span<const double> p0, double t1, const OdeOptions& options)
    -> Result<OdeSolution> {
    using enum OdeMethod;
    const OdeMethod m = options.method;
    std::vector<double> y0(q0.begin(), q0.end());
    y0.insert(y0.end(), p0.begin(), p0.end());
    if (!separable.velocity || !separable.force || q0.size() != p0.size() || !valid(options, y0, t0, t1) ||
        (m != verlet && m != yoshida4 && m != yoshida6 && m != yoshida8)) {
        return make_error<OdeSolution>(MathError::domain_error);
    }
    const std::size_t half = q0.size();
    // The whole system, for the event functions' slope and the differencing of nothing else.
    const OdeRhs whole = [&separable, half](double t, std::span<const double> y, std::span<double> d)
        -> Result<void> {
        return separable.velocity(t, y.subspan(half), d.first(half)).and_then([&] {
            return separable.force(t, y.first(half), d.subspan(half));
        });
    };
    odesolve_detail::System system{.f = whole, .options = options, .n = y0.size()};
    const auto stepper = odesolve_detail::make_composition(system, separable, m);
    return odesolve_detail::integrate(system, *stepper, t0, y0, t1);
}

}  // namespace nimblecas
