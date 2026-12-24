// One system on [0, 1] for all intervals together, with the parameters as constant functions.
// @author Olumuyiwa Oluwasanmi

module nimblecas.parametric_bvp;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.odesolve;

namespace nimblecas {

namespace {

auto finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}
auto largest_of(std::span<const double> x) -> double {
    return std::ranges::fold_left(x, 0.0, [](double m, double v) { return std::max(m, std::abs(v)); });
}

}  // namespace

auto ParametricBvpSolution::at(double t) const -> Result<std::vector<double>> {
    if (!(points_.front() <= t && t <= points_.back())) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const auto after = std::ranges::upper_bound(points_ | std::views::drop(1) | std::views::take(points_.size() - 2), t);
    const auto interval = static_cast<std::size_t>(after - points_.begin()) - 1;
    const auto ends = std::span{points_}.subspan(interval, 2);
    return pieces_.at(std::clamp((t - ends[0]) / (ends[1] - ends[0]), 0.0, 1.0)).transform([&](const std::vector<double>& all) {
        const auto part = std::span{all}.subspan(interval * dimension_, dimension_);
        return std::vector<double>(part.begin(), part.end());
    });
}

auto solve_parametric_bvp(const ParametricBvp& problem, const BvpOptions& options) -> Result<ParametricBvpSolution> {
    using Failure = std::unexpected<MathError>;
    const auto& points = problem.points;
    if (points.size() < 2 || !finite(points) || !finite(problem.parameters) || std::ranges::adjacent_find(points, std::greater_equal{}) != points.end() ||
        !problem.rhs || !problem.conditions || !problem.guess) {
        return Failure{MathError::domain_error};
    }
    const std::size_t n = problem.guess(points.front()).size();
    if (n == 0) {
        return Failure{MathError::domain_error};
    }
    const std::size_t intervals = points.size() - 1;
    const std::size_t states = n * intervals;

    const OdeRhs rhs = [&](double s, std::span<const double> y, std::span<double> dydt) -> Result<void> {
        std::ranges::fill(dydt.subspan(states), 0.0);
        std::size_t k = 0;
        for (const auto [a, b] : points | std::views::adjacent<2>) {
            const auto slope = dydt.subspan(k, n);
            // f may jump at an inner point, so it is asked for just beside it, on the side of this interval.
            const double low = k == 0 ? a : std::nextafter(a, b);
            const double high = k + n == states ? b : std::nextafter(b, a);
            if (const auto done = problem.rhs(std::clamp(a + s * (b - a), low, high), y.subspan(k, n), y.subspan(states), slope); !done) {
                return done;
            }
            for (double& v : slope) {
                v *= b - a;
            }
            k += n;
        }
        return {};
    };
    const BoundaryResidual boundary = [&](std::span<const double> ya, std::span<const double> yb, std::span<double> residual) -> Result<void> {
        // Each interval ends where the next one starts.
        const std::size_t joints = states - n;
        for (auto [r, end, start] : std::views::zip(residual.first(joints), yb.first(joints), ya.subspan(n, joints))) {
            r = end - start;
        }
        std::vector<double> at(ya.begin(), std::next(ya.begin(), static_cast<std::ptrdiff_t>(states)));
        at.append_range(yb.subspan(joints, n));
        return problem.conditions(at, ya.subspan(states), residual.subspan(joints));
    };
    const BvpGuess guess = [&](double s) {
        std::vector<double> y;
        for (const auto [a, b] : points | std::views::adjacent<2>) {
            auto part = problem.guess(std::clamp(a + s * (b - a), a, b));
            part.resize(n, std::numeric_limits<double>::quiet_NaN());  // refused below
            y.append_range(part);
        }
        y.append_range(problem.parameters);
        return y;
    };
    if (!finite(guess(0.0)) || !finite(guess(0.5)) || !finite(guess(1.0))) {
        return Failure{MathError::domain_error};
    }
    const auto rough = solve_bvp_collocation(rhs, boundary, 0.0, 1.0, guess, options);
    if (!rough) {
        return Failure{rough.error()};
    }
    BvpOptions finer = options;
    finer.tolerance = options.tolerance / 16.0;
    const BvpGuess again = [&](double s) { return rough->at(s).value_or(guess(s)); };
    return solve_bvp_collocation(rhs, boundary, 0.0, 1.0, again, finer).and_then([&](BvpSolution fine) -> Result<ParametricBvpSolution> {
        ParametricBvpSolution solution(points, n, std::move(fine));
        double size = 1.0;
        for (const double s : solution.pieces_.mesh()) {
            const auto both = zip_results(rough->at(s), solution.pieces_.at(s));
            if (!both) {
                return Failure{both.error()};
            }
            const auto& [first, second] = *both;
            const auto change = std::views::zip_transform(std::minus{}, first, second) | std::ranges::to<std::vector>();
            solution.error_ = std::max(solution.error_, largest_of(std::span{change}.first(states)));
            size = std::max(size, 1.0 + largest_of(second));
            if (s == 0.0) {
                solution.parameters_.assign_range(second | std::views::drop(states));
                solution.parameter_errors_.assign_range(change | std::views::drop(states) | std::views::transform([](double v) { return std::abs(v); }));
            }
        }
        const double most = std::max(solution.error_, largest_of(solution.parameter_errors_));
        return most <= 1000.0 * options.tolerance * size ? Result<ParametricBvpSolution>{std::move(solution)} : Failure{MathError::not_converged};
    });
}

}  // namespace nimblecas
