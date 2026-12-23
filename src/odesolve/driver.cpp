// The driver of nimblecas.odesolve: the problem, the accepted steps, the events and the solution.
// @author Olumuyiwa Oluwasanmi

module nimblecas.odesolve;

import std;
import nimblecas.core;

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
    if (auto ok = f(t, y, out); !ok) {
        return std::unexpected(ok.error());
    }
    return all_finite(out);
}

auto System::rhs_at(double t, std::span<const double> y, std::span<double> out) -> Result<void> {
    const auto finite = rhs(t, y, out);
    if (!finite) {
        return std::unexpected(finite.error());
    }
    if (!*finite) {
        return std::unexpected(MathError::undefined_value);
    }
    return {};
}

auto System::jacobian(double t, std::span<const double> y, std::span<const double> f0)
    -> Result<Dense<double>> {
    ++statistics.jacobians;
    Dense<double> j(n, n);
    if (options.jacobian) {
        Vector values(n * n, 0.0);
        if (auto ok = options.jacobian(t, y, values); !ok) {
            return std::unexpected(ok.error());
        }
        if (!all_finite(values)) {
            return make_error<Dense<double>>(MathError::undefined_value);
        }
        for (std::size_t i = 0; i < n; ++i) {
            std::ranges::copy(std::span<const double>{values}.subspan(i * n, n), j.row(i).begin());
        }
        return j;
    }
    Vector moved(y.begin(), y.end());
    Vector out(n);
    for (std::size_t c = 0; c < n; ++c) {
        const double step = std::sqrt(kRound) * std::max(std::abs(y[c]), 1e-5);
        moved[c] = y[c] + step;
        const double exact = moved[c] - y[c];
        if (auto ok = rhs_at(t, moved, out); !ok) {
            return std::unexpected(ok.error());
        }
        for (std::size_t r = 0; r < n; ++r) {
            j[r, c] = (out[r] - f0[r]) / exact;
        }
        moved[c] = y[c];
    }
    return j;
}

auto System::time_derivative(double t, std::span<const double> y, std::span<const double> f0, double step)
    -> Result<Vector> {
    const double near = t + step;
    const double far = near + step;
    const double h = near - t;
    const double k = far - t;
    Vector first(n);
    Vector second(n);
    if (auto ok = rhs_at(near, y, first); !ok) {
        return std::unexpected(ok.error());
    }
    if (auto ok = rhs_at(far, y, second); !ok) {
        return std::unexpected(ok.error());
    }
    // The slope at t of the parabola through the three points; h and k are the rounded distances.
    Vector out(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double a = (first[i] - f0[i]) / h;
        const double b = (second[i] - f0[i]) / k;
        out[i] = a + (a - b) * (h / (k - h));
    }
    return out;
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
    const auto finite = rhs(t + direction * h0, y1, f1);
    if (!finite) {
        return std::unexpected(finite.error());
    }
    if (!*finite) {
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
        const auto v = events_.at(index).g(t, y);
        if (v && !std::isfinite(*v)) {
            return make_error<double>(MathError::undefined_value);
        }
        return v;
    }

    // Records the events of one step, truncating it at a reset or a terminal event.
    [[nodiscard]] auto step(const Segment& segment, Recorder& record) -> Result<Outcome> {
        double done = 0.0;  // the fraction of the step already recorded
        if (auto ok = wake(segment); !ok) {
            return std::unexpected(ok.error());
        }
        while (true) {
            std::vector<std::optional<double>> roots(events_.size());
            std::vector<int> sides(events_.size());
            double first = 2.0;
            for (std::size_t i = 0; i < events_.size(); ++i) {
                const auto root = locate(i, segment, done, sides[i]);
                if (!root) {
                    return std::unexpected(root.error());
                }
                roots[i] = *root;
                if (*root) {
                    first = std::min(first, **root);
                }
            }
            if (first > 1.0) {
                for (std::size_t i = 0; i < events_.size(); ++i) {
                    watches_[i].side = sides[i];
                }
                return Outcome{.done = done};
            }
            const double t = first >= 1.0 ? segment.t1 : segment.t0 + first * (segment.t1 - segment.t0);
            Vector before(system_.n);
            at(segment, first, before);
            Vector after = before;
            bool terminal = false;
            std::vector<std::size_t> fired;
            for (std::size_t i = 0; i < events_.size(); ++i) {
                const auto v = value(i, t, before);
                if (!v) {
                    return std::unexpected(v.error());
                }
                if (!roots[i] || *roots[i] - first > 8.0 * kRound) {
                    if (*v != 0.0) {
                        watches_[i].side = sign_of(*v);
                    }
                    continue;
                }
                Watch& watch = watches_[i];
                if (watch.last && std::abs(t - *watch.last) <= 1e3 * kRound * std::max(1.0, std::abs(t))) {
                    return make_error<Outcome>(MathError::not_converged);
                }
                watch.last = t;
                watch.zero = std::max(1e3 * kRound, 4.0 * std::abs(*v));
                if (*v != 0.0) {
                    watch.side = -sides[i];  // sides[i] is the sign before the crossing
                } else if (first < 1.0) {
                    // g may only touch zero here: the sign it leaves with is that of a step of
                    // 1e-7 further on.
                    const auto ahead = sample(i, segment, std::min(first + 1e-7, 1.0));
                    if (!ahead) {
                        return std::unexpected(ahead.error());
                    }
                    watch.side = sign_of(*ahead);
                } else {
                    watch.fresh = true;  // the next step shows it
                }
                fired.push_back(i);
                terminal = terminal || events_[i].terminal;
            }
            bool reset = false;
            for (std::size_t i : fired) {
                if (record.events() >= system_.options.max_events) {
                    return make_error<Outcome>(MathError::not_converged);
                }
                OdeEventRecord entry{.event = i, .t = t, .before = after, .after = {}};
                if (events_[i].reset) {
                    if (auto ok = events_[i].reset(t, after); !ok) {
                        return std::unexpected(ok.error());
                    }
                    if (!all_finite(after)) {
                        return make_error<Outcome>(MathError::undefined_value);
                    }
                    reset = true;
                }
                entry.after = after;
                record.event(std::move(entry));
            }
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
            if (done >= 1.0) {
                return Outcome{.done = done};
            }
        }
    }

private:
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
        for (std::size_t i = 0; i < events_.size(); ++i) {
            Watch& watch = watches_[i];
            if (!watch.fresh) {
                continue;
            }
            watch.fresh = false;
            const auto v = sample(i, segment, 0.0);
            if (!v) {
                return std::unexpected(v.error());
            }
            if (std::abs(*v) > watch.zero) {
                watch.side = sign_of(*v);
                continue;
            }
            // A step of 1e-7 along the slope of the continuous output at its start.
            Vector y(segment.polynomial.row(0).begin(), segment.polynomial.row(0).end());
            std::ranges::transform(y, segment.polynomial.row(1), y.begin(),
                                   [](double a, double b) { return a + 1e-7 * b; });
            const auto moved = value(i, time(segment, 1e-7), y);
            if (!moved) {
                return std::unexpected(moved.error());
            }
            watch.side = sign_of(*moved - *v);
        }
        return {};
    }

    // Where side g is least on [a, b], by golden section, stopping as soon as it is not positive.
    [[nodiscard]] auto dip(std::size_t i, const Segment& segment, double a, double b, int side) const
        -> Result<std::optional<double>> {
        constexpr double shrink = 0.6180339887498949;
        const auto at_point = [&](double s) {
            return sample(i, segment, s).transform([&](double v) { return side * v; });
        };
        double c = b - shrink * (b - a);
        double d = a + shrink * (b - a);
        auto fc = at_point(c);
        auto fd = at_point(d);
        for (int it = 0; it < 60 && fc && fd && b - a > 1e-10; ++it) {
            if (*fc <= 0.0 || *fd <= 0.0) {
                return std::optional<double>{*fc <= 0.0 ? c : d};
            }
            if (*fc < *fd) {
                b = d;
                d = c;
                fd = std::move(fc);
                c = b - shrink * (b - a);
                fc = at_point(c);
            } else {
                a = c;
                c = d;
                fc = std::move(fd);
                d = a + shrink * (b - a);
                fd = at_point(d);
            }
        }
        if (!fc) {
            return std::unexpected(fc.error());
        }
        if (!fd) {
            return std::unexpected(fd.error());
        }
        return std::optional<double>{};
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
                              int side) const -> Result<std::optional<double>> {
        while (true) {
            const double mid = 0.5 * (a + b);
            if (mid <= a || mid >= b || b - a <= 4.0 * kRound) {
                return std::optional<double>{b};
            }
            const auto m = sample(i, segment, mid);
            if (!m) {
                return std::unexpected(m.error());
            }
            (sign_of(*m) == side ? a : b) = mid;
        }
    }

    // The first crossing of event i after the fraction `from`, if any. `side` is left as the sign
    // before that crossing, or at the end of the step when there is none. Between samples of one sign, where they show g turning back from
    // zero, its extremum is searched for a pair of crossings.
    [[nodiscard]] auto locate(std::size_t i, const Segment& segment, double from, int& side) const
        -> Result<std::optional<double>> {
        side = watches_[i].side;
        const int direction = events_[i].direction;
        std::vector<double> at_s{from};
        std::vector<double> g;
        const auto begin = sample(i, segment, from);
        if (!begin) {
            return std::unexpected(begin.error());
        }
        g.push_back(*begin);
        const std::size_t looks = std::clamp<std::size_t>(events_[i].samples, 1, kSamples);
        for (std::size_t k = 1; k <= looks; ++k) {
            const double s = static_cast<double>(k) / static_cast<double>(looks);
            if (s <= from) {
                continue;
            }
            const auto v = sample(i, segment, s);
            if (!v) {
                return std::unexpected(v.error());
            }
            at_s.push_back(s);
            g.push_back(*v);
        }
        const auto wanted = [&](int before) {
            return direction == 0 || direction == -before;
        };
        // The two samples before the present one.
        std::optional<std::pair<double, double>> older;  // where, g
        std::pair<double, double> last{from, g.front()};
        for (std::size_t k = 1; k < g.size(); ++k) {
            const std::pair<double, double> here{at_s.at(k), g.at(k)};
            const int now = sign_of(here.second);
            // A dip between samples of one sign: it is inside (older, here) when `last` is nearer
            // zero than both, and may be in an end interval of the step.
            if (events_[i].dips && side != 0 && now == side && sign_of(last.second) == side) {
                const bool turn = older && sign_of(older->second) == side &&
                                  side * last.second < side * older->second &&
                                  side * last.second <= side * here.second;
                const double low = turn ? older->first : last.first;
                bool search = turn;
                if (!search && (k == 1 || k + 1 == g.size())) {
                    const auto inside =
                        turns(i, segment, last.first, here.first, side, last.second, here.second);
                    if (!inside) {
                        return std::unexpected(inside.error());
                    }
                    search = *inside;
                }
                if (search) {
                    const auto inside = dip(i, segment, low, here.first, side);
                    if (!inside) {
                        return std::unexpected(inside.error());
                    }
                    if (*inside) {
                        // Out and back: the first crossing leaves side, the second returns.
                        const auto first = bisect(i, segment, low, **inside, side);
                        if (!first || wanted(side)) {
                            return first;
                        }
                        side = -side;
                        return bisect(i, segment, **inside, here.first, side);
                    }
                }
            }
            if (side != 0 && now != side && wanted(side)) {
                return bisect(i, segment, last.first, here.first, side);
            }
            if (now != 0) {
                side = now;
            } else if (side != 0 && direction != 0) {
                side = 0;
            }
            older = last;
            last = here;
        }
        return std::optional<double>{};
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
    if (auto ok = stepper.start(t0, y0, t1); !ok) {
        return std::unexpected(ok.error());
    }
    Events events(system, system.options.events);
    const bool watching = !system.options.events.empty();
    while (true) {
        const auto segment = stepper.step();
        if (!segment) {
            return std::unexpected(segment.error());
        }
        Outcome outcome;
        if (watching) {
            const auto seen = events.step(*segment, record);
            if (!seen) {
                return std::unexpected(seen.error());
            }
            outcome = *seen;
        }
        if (outcome.stop) {
            return record.finish(system.statistics, *outcome.stop);
        }
        if (outcome.restart) {
            const double t = record.time();
            if (t == t1) {
                return record.finish(system.statistics, OdeStop::end_reached);
            }
            const Vector y = record.state();
            if (auto ok = stepper.start(t, y, t1); !ok) {
                return std::unexpected(ok.error());
            }
            continue;
        }
        if (outcome.done < 1.0) {
            record.add(*segment, outcome.done, 1.0, segment->t1, segment->y1);
        }
        if (segment->t1 == t1) {
            return record.finish(system.statistics, OdeStop::end_reached);
        }
    }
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
    std::unique_ptr<odesolve_detail::Stepper> stepper;
    switch (m) {
        case dormand_prince54:
        case dop853:
        case rk4: stepper = odesolve_detail::make_explicit(system, m); break;
        case radau5: stepper = odesolve_detail::make_radau(system); break;
        case bdf: stepper = odesolve_detail::make_bdf(system); break;
        case rodas4: stepper = odesolve_detail::make_rodas(system); break;
        case adams: stepper = odesolve_detail::make_adams(system); break;
        case implicit_midpoint:
        case gauss4:
        case gauss6: stepper = odesolve_detail::make_collocation(system, m); break;
        case automatic: stepper = odesolve_detail::make_automatic(system); break;
        default: return make_error<OdeSolution>(MathError::domain_error);
    }
    return odesolve_detail::integrate(system, *stepper, t0, y0, t1);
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
        if (auto ok = separable.velocity(t, y.subspan(half), d.first(half)); !ok) {
            return ok;
        }
        return separable.force(t, y.first(half), d.subspan(half));
    };
    odesolve_detail::System system{.f = whole, .options = options, .n = y0.size()};
    const auto stepper = odesolve_detail::make_composition(system, separable, m);
    return odesolve_detail::integrate(system, *stepper, t0, y0, t1);
}

}  // namespace nimblecas
