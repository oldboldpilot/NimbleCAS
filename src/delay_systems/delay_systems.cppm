// Systems of delay equations: several delays, delays that depend on time and state, and neutral equations.
// @author Olumuyiwa Oluwasanmi
//
// nimblecas.dde solves one equation with one constant delay exactly, as power series.

export module nimblecas.delay_systems;

import std;
import nimblecas.core;

export namespace nimblecas {

// The time a(t, y) <= t at which a delayed value is taken: t - tau for a constant delay.
using DelayedTime = std::function<Result<double>(double t, std::span<const double> y)>;
[[nodiscard]] auto constant_delay(double tau) -> DelayedTime;

// y'(t) = rhs(t, y(t), y(a_1), y(a_2), .., y'(b_1), y'(b_2), ..) for t > start and y = history before.
struct DelayedValues {
    std::span<const std::vector<double>> values;  // y(a_k)
    std::span<const std::vector<double>> slopes;  // y'(b_k)
};
using DelayRhs = std::function<Result<void>(double t, std::span<const double> y, const DelayedValues& late, std::span<double> slope)>;
struct DelayProblem {
    DelayRhs rhs;
    std::vector<DelayedTime> values_at;       // a_k
    std::vector<DelayedTime> slopes_at = {};  // b_k; not empty makes the equation neutral
    std::function<std::vector<double>(double)> history;
    std::function<std::vector<double>(double)> history_slope = {};  // needed for a neutral equation
    double start = 0.0;
    std::vector<double> initial = {};         // y(start) when it is not history(start)
    std::vector<double> history_jumps = {};   // the times before start at which the history jumps or bends
};

struct DelayOptions {
    double relative = 1e-9;
    double absolute = 1e-11;
    double max_step = std::numeric_limits<double>::infinity();
    std::size_t max_steps = 100'000;  // refused ones included
};

struct BreakingPoint {
    double time;
    int order;  // the lowest derivative of y that may jump there
};

class DelaySolution {
public:
    [[nodiscard]] auto dimension() const -> std::size_t { return dimension_; }
    [[nodiscard]] auto final_time() const -> double;
    // y(t) and y'(t) up to final_time(), before the start from the history; domain_error beyond, and for
    // y' before the start when no history_slope was given. At a breaking point: the value after it.
    [[nodiscard]] auto at(double t) const -> Result<std::vector<double>>;
    [[nodiscard]] auto slope(double t) const -> Result<std::vector<double>>;
    // The points up to derivative 5 that were found and stepped on, in ascending order, the start included.
    [[nodiscard]] auto breaking_points() const -> std::span<const BreakingPoint> { return breaks_; }
    [[nodiscard]] auto steps() const -> std::size_t { return steps_.size(); }
    // The largest distance, over the ends of the steps and all components, from a second solution with tolerances
    // 30 times as large: an estimate of the global error that is usually too large.
    [[nodiscard]] auto error() const -> double { return error_; }

    // One step: y = value + the integral of the slope, a sum of Legendre polynomials on [from, from + width].
    struct Step {
        double from;
        double width;
        std::vector<double> value;
        std::vector<std::vector<double>> slope;  // by degree, then by component
    };

private:
    friend class DelaySolver;
    std::size_t dimension_ = 0;
    std::vector<Step> steps_;
    std::vector<BreakingPoint> breaks_;
    std::function<std::vector<double>(double)> history_;
    std::function<std::vector<double>(double)> history_slope_;
    double error_ = 0.0;
};

// The solution from problem.start to `end` by collocation at 8 Gauss points with step control. The jumps of the
// derivatives that travel through the delays are found while solving, for delays that depend on the state too, and
// steps end at them. A delay may vanish at a point or be shorter than a step. For equations that are not stiff: the
// collocation equations are solved by iteration, which needs steps shorter than about 1 / |df/dy|.
//
// domain_error for end <= start, sizes that do not fit, a missing or non-finite value, a tolerance that is not
// positive, a constant_delay that is negative or not finite, a delayed time after t, or a neutral equation without
// history_slope; not_converged when the step becomes too small, as at a singularity or where a state-dependent
// equation ceases to have a solution, or when max_steps is reached. Errors of rhs and the delayed times are passed on.
[[nodiscard]] auto solve_delay_system(const DelayProblem& problem, double end, const DelayOptions& options = {}) -> Result<DelaySolution>;

}  // namespace nimblecas
