// Internal partition of nimblecas.processes: what its implementation units share.
// @author Olumuyiwa Oluwasanmi

module nimblecas.processes:tools;

import std;
import nimblecas.core;
import nimblecas.distributions;
import nimblecas.rng;

namespace nimblecas {

constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
constexpr double kPi = std::numbers::pi;

[[nodiscard]] inline auto finite(double v) -> Result<double> {
    return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::overflow);
}
// For values inside callbacks that can only return a number.
[[nodiscard]] inline auto number(const Result<double>& r) -> double { return r.value_or(kNan); }
[[nodiscard]] inline auto positive(double v) -> bool { return v > 0.0 && std::isfinite(v); }
[[nodiscard]] inline auto not_negative(double v) -> bool { return v >= 0.0 && std::isfinite(v); }
// The start of a chain: a value if the arguments are right.
[[nodiscard]] inline auto require(bool right, MathError error = MathError::domain_error) -> Result<void> {
    return right ? Result<void>{} : make_error<void>(error);
}

// exp(a) P(Z <= z) for a standard normal Z, where exp(a) alone may overflow.
[[nodiscard]] auto tilted_normal(double a, double z) -> double;
// (1 - exp(-x)) / x.
[[nodiscard]] inline auto decay_mean(double x) -> double { return x == 0.0 ? 1.0 : -std::expm1(-x) / x; }
// (exp(k u) - 1) / (exp(k length) - 1) for 0 <= u <= length: a scale function between two barriers.
[[nodiscard]] auto barrier_share(double k, double u, double length) -> double;
// (length barrier_share(k, u, length) - u) / -k, which stays accurate as k tends to 0.
[[nodiscard]] auto barrier_time(double k, double u, double length) -> double;

// Times that increase from 0 on, as the steps between them.
[[nodiscard]] auto steps_of(std::span<const double> times) -> Result<std::vector<double>>;

// A path from `start`: `move(previous, step, index)` gives each next value; a step of 0 changes nothing.
template <class Move>
[[nodiscard]] auto walk_path(std::span<const double> times, double start, Move move) -> Result<std::vector<double>> {
    return steps_of(times).and_then([&](const std::vector<double>& steps) {
        Result<std::vector<double>> path{std::in_place};
        double at = start;
        for (const double step : steps) {
            path = std::move(path).and_then([&](std::vector<double> sofar) {
                return (step == 0.0 ? Result<double>{at} : Result<double>{move(at, step)}).transform([&](double next) {
                    at = next;
                    sofar.push_back(next);
                    return std::move(sofar);
                });
            });
        }
        return path;
    });
}

// One standard normal variate.
[[nodiscard]] auto draw_standard(Rng& rng) -> double;

}  // namespace nimblecas
