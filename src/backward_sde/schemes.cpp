// The numerical part of nimblecas.backward_sde.
// @author Olumuyiwa Oluwasanmi

module nimblecas.backward_sde;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.quadrature;
import nimblecas.rng;
import nimblecas.special;
import nimblecas.statbase;

namespace nimblecas {

namespace {

auto valid(const BackwardProblem& p) -> bool {
    return p.drift && p.noise && p.driver && p.terminal && std::isfinite(p.start) && std::isfinite(p.horizon) && p.horizon > 0.0;
}

struct Pair {
    double y;
    double z;
};

// The nodes and weights of a standard normal law.
struct NormalRule {
    std::vector<double> nodes;
    std::vector<double> weights;
};
auto normal_rule() -> Result<NormalRule> {
    return gauss_hermite(8).transform([](const GaussRule& rule) {
        NormalRule out;
        std::ranges::transform(rule.nodes, std::back_inserter(out.nodes), [](double x) { return std::numbers::sqrt2 * x; });
        std::ranges::transform(rule.weights, std::back_inserter(out.weights), [](double w) { return w * std::numbers::inv_sqrtpi; });
        return out;
    });
}

// Values on equal steps, with cubic interpolation inside and a line outside.
class Curve {
public:
    Curve(double first, double step, std::vector<double> values) : first_(first), step_(step), values_(std::move(values)) {}
    [[nodiscard]] auto at(double x) const -> double {
        const double place = (x - first_) / step_;
        const double last = static_cast<double>(values_.size() - 1);
        if (place <= 0.0) {
            return values_.front() + place * (values_.at(1) - values_.front());
        }
        if (place >= last) {
            return values_.back() + (place - last) * (values_.back() - values_.at(values_.size() - 2));
        }
        // Four points around x, moved inside at the ends.
        const double left = std::clamp(std::floor(place) - 1.0, 0.0, last - 3.0);
        const double s = place - left;
        const auto four = std::span<const double>{values_}.subspan(static_cast<std::size_t>(left)).first<4>();
        const auto [a, b, c, d] = std::array{four.front(), *std::next(four.begin()), *std::next(four.begin(), 2), four.back()};
        return -a * (s - 1) * (s - 2) * (s - 3) / 6 + b * s * (s - 2) * (s - 3) / 2 - c * s * (s - 1) * (s - 3) / 2 + d * s * (s - 1) * (s - 2) / 6;
    }

private:
    double first_;
    double step_;
    std::vector<double> values_;
};

// One run: the values at the start.
auto run_grid(const BackwardProblem& p, const NormalRule& rule, std::size_t steps, std::size_t points, double half_width) -> Result<Pair> {
    const double h = p.horizon / static_cast<double>(steps);
    const double dx = 2.0 * half_width / static_cast<double>(points - 1);
    const double first = p.start - half_width;
    const auto place = [&](std::size_t i) { return first + dx * static_cast<double>(i); };

    std::vector<double> values;
    for (std::size_t i = 0; i < points; ++i) {
        values.push_back(p.terminal(place(i)));
    }
    if (!std::ranges::all_of(values, [](double v) { return std::isfinite(v); })) {
        return make_error<Pair>(MathError::undefined_value);
    }
    const auto step_back = [&](double t, double x, const auto& next) -> Pair {
        const double centre = x + p.drift(t, x) * h;
        const double spread = p.noise(t, x) * std::sqrt(h);
        double mean = 0.0;
        double slope = 0.0;
        for (const auto& [node, weight] : std::views::zip(rule.nodes, rule.weights)) {
            const double v = next(centre + spread * node);
            mean += weight * v;
            slope += weight * node * v;
        }
        const double z = slope / std::sqrt(h);
        return {.y = mean + h * p.driver(t, x, mean, z), .z = z};
    };
    // The terminal value is taken from the function, so that a kink in it is not smoothed by the interpolation.
    const std::function<double(double)> terminal = p.terminal;
    for (std::size_t n = steps - 1; n > 0; --n) {
        const double t = h * static_cast<double>(n);
        const Curve curve(first, dx, std::move(values));
        std::vector<double> earlier;
        for (std::size_t i = 0; i < points; ++i) {
            const double y = n == steps - 1 ? step_back(t, place(i), terminal).y : step_back(t, place(i), [&](double x) { return curve.at(x); }).y;
            if (!std::isfinite(y)) {
                return make_error<Pair>(MathError::undefined_value);
            }
            earlier.push_back(y);
        }
        values = std::move(earlier);
    }
    const Curve curve(first, dx, std::move(values));
    const Pair out = steps == 1 ? step_back(0.0, p.start, terminal) : step_back(0.0, p.start, [&](double x) { return curve.at(x); });
    return std::isfinite(out.y) && std::isfinite(out.z) ? Result<Pair>{out} : make_error<Pair>(MathError::undefined_value);
}

auto draw_normal(Rng& rng) -> double {
    double u = 0.0;
    while (u <= 0.0) {
        u = rng.next_unit();
    }
    return normal_quantile(u).value_or(0.0);  // u is inside (0, 1)
}

// The fitted values of the regression of each response on the powers of x.
auto regressed(std::span<const double> x, const std::vector<std::vector<double>>& responses, std::size_t degree) -> Result<std::vector<std::vector<double>>> {
    const double n = static_cast<double>(x.size());
    const double mean = std::ranges::fold_left(x, 0.0, std::plus{}) / n;
    const double spread = std::sqrt(std::ranges::fold_left(x, 0.0, [&](double s, double v) { return s + (v - mean) * (v - mean); }) / n);
    // Without noise all paths are at one point, and the mean is the regression.
    const std::size_t used = spread > 1e-12 * (1.0 + std::abs(mean)) ? degree : 0;
    RealMatrix basis(x.size(), used + 1);
    for (const auto& [i, v] : std::views::enumerate(x)) {
        double power = 1.0;
        for (double& entry : basis.row(static_cast<std::size_t>(i))) {
            entry = power;
            power *= used == 0 ? 0.0 : (v - mean) / spread;
        }
    }
    std::vector<std::vector<double>> out;
    return try_for_each(responses, [&](const auto& y) -> Result<void> {
        return householder_least_squares(basis, y).transform([&](const auto& fit) {
            auto& fitted = out.emplace_back();
            for (std::size_t i = 0; i < x.size(); ++i) {
                fitted.push_back(std::inner_product(fit.coefficients.begin(), fit.coefficients.end(), basis.row(i).begin(), 0.0));
            }
        });
    }).and_then([&]() -> Result<std::vector<std::vector<double>>> { return std::move(out); });
}

auto run_batch(const BackwardProblem& p, const BackwardRegression& o, Rng& rng) -> Result<Pair> {
    const double h = p.horizon / static_cast<double>(o.steps);
    const auto finite = [](double v) { return std::isfinite(v); };
    std::vector<std::vector<double>> states{std::vector<double>(o.paths, p.start)};
    std::vector<std::vector<double>> increments;
    for (std::size_t n = 0; n < o.steps; ++n) {
        const double t = h * static_cast<double>(n);
        std::vector<double> next;
        auto& dw = increments.emplace_back();
        for (const double x : states.back()) {
            dw.push_back(std::sqrt(h) * draw_normal(rng));
            next.push_back(x + p.drift(t, x) * h + p.noise(t, x) * dw.back());
        }
        if (!std::ranges::all_of(next, finite)) {
            return make_error<Pair>(MathError::undefined_value);
        }
        states.push_back(std::move(next));
    }
    std::vector<double> y;
    std::ranges::transform(states.back(), std::back_inserter(y), p.terminal);
    std::size_t n = o.steps;
    std::optional<Result<Pair>> decided;
    return try_repeat([&] { return !decided && n-- > 0; }, [&]() -> Result<void> {
        const double t = h * static_cast<double>(n);
        if (!std::ranges::all_of(y, finite)) {
            return make_error<void>(MathError::undefined_value);
        }
        // Taking the fitted mean off Y before the product with dW leaves the mean and lowers the variance.
        const auto& x = states.at(n);
        return regressed(x, {y}, o.degree).and_then([&](auto mean) -> Result<void> {
            std::vector<double> slope;
            for (const auto& [v, m, dw] : std::views::zip(y, mean.front(), increments.at(n))) {
                slope.push_back((v - m) * dw / h);
            }
            return regressed(x, {slope}, o.degree).and_then([&](auto control) -> Result<void> {
                for (auto&& [out, state, m, z] : std::views::zip(y, x, mean.front(), control.front())) {
                    out = m + h * p.driver(t, state, m, z);
                }
                if (n == 0) {
                    const Pair out{.y = y.front(), .z = control.front().front()};
                    decided = finite(out.y) && finite(out.z) ? Result<Pair>{out} : make_error<Pair>(MathError::undefined_value);
                    return {};
                }
                return {};
            });
        });
    }).and_then([&]() -> Result<Pair> {
        if (decided) {
            return *std::move(decided);
        }
        return make_error<Pair>(MathError::domain_error);  // no step
    });
}

}  // namespace

auto solve_backward_grid(const BackwardProblem& problem, const BackwardGrid& grid) -> Result<BackwardValue> {
    if (!valid(problem) || grid.steps == 0 || grid.steps > 10000 || grid.points < 5 || grid.points > 100000 || !(grid.width >= 1.0 && grid.width <= 100.0)) {
        return make_error<BackwardValue>(MathError::domain_error);
    }
    if (grid.steps * grid.points > 10000000) {
        return make_error<BackwardValue>(MathError::not_implemented);
    }
    const double noise = std::abs(problem.noise(0.0, problem.start));
    const double drift = std::abs(problem.drift(0.0, problem.start));
    const double reach = std::max(grid.width * noise * std::sqrt(problem.horizon) + drift * problem.horizon, 1e-3 * (1.0 + std::abs(problem.start)));
    if (!std::isfinite(reach)) {
        return make_error<BackwardValue>(MathError::undefined_value);
    }
    return normal_rule().and_then([&](const NormalRule& rule) -> Result<BackwardValue> {
        const std::size_t steps = grid.steps;
        const std::size_t points = grid.points;
        return zip_results(run_grid(problem, rule, steps, points, reach), run_grid(problem, rule, 2 * steps, points, reach),
                           run_grid(problem, rule, 4 * steps, points, reach), run_grid(problem, rule, 4 * steps, 2 * points, reach),
                           run_grid(problem, rule, steps, points + points / 2, 1.5 * reach))
            .transform([](const auto& runs) {
                const auto& [coarse, half, quarter, fine, wide] = runs;
                // The error in the time is of order 1. Two extrapolations are compared, because the difference of two runs
                // alone may be small by chance; the changes with the grid are added as they are.
                const auto value = [&](auto part) { return fine.*part + quarter.*part - half.*part; };
                const auto error = [&](auto part) {
                    const double first = 2.0 * half.*part - coarse.*part;
                    const double second = 2.0 * quarter.*part - half.*part;
                    return std::abs(second - first) + std::abs(quarter.*part - half.*part) + 2.0 * std::abs(fine.*part - quarter.*part) +
                           std::abs(wide.*part - coarse.*part);
                };
                return BackwardValue{.value = value(&Pair::y), .control = value(&Pair::z), .value_error = error(&Pair::y), .control_error = error(&Pair::z)};
            });
    });
}

auto solve_backward_regression(const BackwardProblem& problem, const BackwardRegression& options, Rng& rng) -> Result<BackwardSample> {
    if (!valid(problem) || options.paths < 50 || options.paths > 1000000 || options.batches < 2 || options.batches > 1000 || options.steps == 0 ||
        options.steps > 1000 || options.degree > 10) {
        return make_error<BackwardSample>(MathError::domain_error);
    }
    if (options.paths * options.steps * options.batches > 100000000) {
        return make_error<BackwardSample>(MathError::not_implemented);
    }
    std::vector<double> values;
    std::vector<double> controls;
    return try_for_each(std::views::iota(0UZ, options.batches), [&](std::size_t b) -> Result<void> {
        return run_batch(problem, options, rng).transform([&](const auto& run) {
            values.push_back(run.y);
            controls.push_back(run.z);
        });
    }).and_then([&]() -> Result<BackwardSample> {
        const auto summary = [](const std::vector<double>& v) {
            const double n = static_cast<double>(v.size());
            const double mean = std::ranges::fold_left(v, 0.0, std::plus{}) / n;
            const double squares = std::ranges::fold_left(v, 0.0, [&](double s, double x) { return s + (x - mean) * (x - mean); });
            return std::pair{mean, std::sqrt(squares / (n - 1.0) / n)};
        };
        const auto [value, value_error] = summary(values);
        const auto [control, control_error] = summary(controls);
        return BackwardSample{.value = value, .control = control, .value_error = value_error, .control_error = control_error};
    });
}

}  // namespace nimblecas
