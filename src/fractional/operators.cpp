// Discretised fractional operators, the Adams predictor-corrector and linear initial value
// problems.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fractional;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;

namespace nimblecas {
namespace {

constexpr std::size_t kMaxSteps = 1'000'000;
constexpr std::size_t kMaxIvpSteps = 20'000;

auto finite_result(double v) -> Result<double> {
    return std::isfinite(v) ? Result<double>{v} : make_error<double>(MathError::overflow);
}

// Differences of nearly equal samples divided by a power of a small step can be rounding noise.
auto drowned(double rounding, double result, std::span<const double> values) -> bool {
    const double largest = std::abs(std::ranges::max(values, {}, [](double v) {
        return std::abs(v);
    }));
    return rounding > 1e-3 * (std::abs(result) + largest);
}

auto valid(const UniformSamples& f, std::size_t at_least) -> bool {
    return f.step > 0.0 && std::isfinite(f.step) && f.values.size() >= at_least &&
           f.values.size() <= kMaxSteps + 1 &&
           std::ranges::all_of(f.values, [](double v) { return std::isfinite(v); });
}

auto sample(const std::function<double(double)>& f, Interval interval)
    -> Result<std::pair<std::vector<double>, double>> {
    using Out = std::pair<std::vector<double>, double>;
    if (!f || !(interval.end > 0.0) || !std::isfinite(interval.end) || interval.steps == 0 ||
        interval.steps > kMaxSteps) {
        return make_error<Out>(MathError::domain_error);
    }
    const double h = interval.end / static_cast<double>(interval.steps);
    std::vector<double> values(interval.steps + 1);
    for (auto&& [k, v] : std::views::enumerate(values)) {
        v = f(std::cmp_equal(k, interval.steps) ? interval.end : static_cast<double>(k) * h);
    }
    return Out{std::move(values), h};
}

template <class Operator>
auto on_function(const std::function<double(double)>& f, double alpha, Interval interval,
                 Operator op) -> Result<double> {
    return sample(f, interval).and_then([&](const auto& s) {
        return op(UniformSamples{s.first, s.second}, alpha);
    });
}

// (m+1)^p + (m-1)^p - 2 m^p for m >= 1, without the cancellation of the direct form.
auto second_difference(double m, double p) -> double {
    const double up = std::expm1(p * std::log1p(1.0 / m));
    const double down = std::expm1(p * std::log1p(-1.0 / m));
    return std::pow(m, p) * (up + down);
}

// The product trapezoidal rule for I^alpha on a uniform grid of up to `nodes` steps:
//   I^alpha g(t_N) = h^alpha / Gamma(alpha+2) (first(N) g_0 + sum_{k=1}^{N-1} mid(N-k) g_k + g_N)
class Trapezoid {
public:
    Trapezoid(double alpha, std::size_t nodes) : alpha_(alpha), middle_(nodes, 0.0) {
        for (auto&& [m, w] : std::views::enumerate(middle_) | std::views::drop(1)) {
            w = second_difference(static_cast<double>(m), alpha + 1.0);
        }
    }

    // The sum without the factor in h, for the history g_0 .. g_{N-1} and the end value g_N.
    [[nodiscard]] auto sum(std::span<const double> history, double last) const -> double {
        const auto steps = static_cast<double>(history.size());
        const double first =
            std::pow(steps, alpha_) *
            (steps * std::expm1((alpha_ + 1.0) * std::log1p(-1.0 / steps)) + 1.0 + alpha_);
        const auto weights = std::span{middle_}.subspan(1, history.size() - 1);
        const auto inner = history.subspan(1);
        return std::inner_product(inner.begin(), inner.end(), weights.rbegin(),
                                  first * history.front() + last);
    }

private:
    double alpha_;
    std::vector<double> middle_;
};

}  // namespace

auto grunwald_letnikov(UniformSamples f, double alpha) -> Result<double> {
    if (!valid(f, 2) || !(alpha >= 0.0 && alpha <= 20.0)) {
        return make_error<double>(MathError::domain_error);
    }
    double weight = 1.0;
    double sum = 0.0;
    double magnitude = 0.0;
    double k = 0.0;
    for (const double v : f.values | std::views::reverse) {
        sum += weight * v;
        magnitude += std::abs(weight * v);
        k += 1.0;
        weight *= 1.0 - (alpha + 1.0) / k;
    }
    const double scale = std::pow(f.step, -alpha);
    const double rounding = std::numeric_limits<double>::epsilon() * magnitude * scale;
    if (drowned(rounding, sum * scale, f.values)) {
        return make_error<double>(MathError::not_converged);
    }
    return finite_result(sum * scale);
}

auto product_integral(UniformSamples f, double alpha) -> Result<double> {
    if (!valid(f, 2) || !(alpha > 0.0 && alpha <= 20.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const std::size_t n = f.values.size() - 1;
    const Trapezoid rule(alpha, n);
    const double sum = rule.sum(f.values.first(n), f.values.back());
    return finite_result(sum * std::pow(f.step, alpha) / std::tgamma(alpha + 2.0));
}

auto caputo_l1(UniformSamples f, double alpha) -> Result<double> {
    if (!valid(f, 2) || !(alpha > 0.0 && alpha < 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const double p = 1.0 - alpha;
    double sum = 0.0;
    double j = 0.0;
    double lower = 0.0;
    const auto differences = f.values | std::views::adjacent_transform<2>(
                                            [](double a, double b) { return b - a; });
    for (const double d : differences | std::views::reverse) {
        j += 1.0;
        const double upper = std::pow(j, p);
        sum += (upper - lower) * d;
        lower = upper;
    }
    return finite_result(sum * std::pow(f.step, -alpha) / std::tgamma(2.0 - alpha));
}

auto caputo_l2(UniformSamples f, double alpha) -> Result<double> {
    if (!valid(f, 4) || !(alpha > 1.0 && alpha < 2.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const auto one_sided = [](const auto& v) {
        auto it = v.begin();
        const double a = *it++;
        const double b = *it++;
        const double c = *it++;
        const double d = *it;
        return 2.0 * a - 5.0 * b + 4.0 * c - d;
    };
    std::vector<double> second;
    second.reserve(f.values.size());
    second.push_back(one_sided(f.values));
    std::ranges::copy(f.values | std::views::adjacent_transform<3>(
                                     [](double a, double b, double c) { return a - 2.0 * b + c; }),
                      std::back_inserter(second));
    second.push_back(one_sided(f.values | std::views::reverse));
    for (double& d : second) {
        d = d / f.step / f.step;
        if (!std::isfinite(d)) {
            return make_error<double>(MathError::overflow);
        }
    }
    const auto result = product_integral(UniformSamples{second, f.step}, 2.0 - alpha);
    const double largest = std::abs(std::ranges::max(f.values, {}, [](double v) {
        return std::abs(v);
    }));
    const double rounding =
        4.0 * std::numeric_limits<double>::epsilon() * largest / f.step / f.step;
    if (result && drowned(rounding, *result, f.values)) {
        return make_error<double>(MathError::not_converged);
    }
    return result;
}

auto grunwald_letnikov(const std::function<double(double)>& f, double alpha, Interval interval)
    -> Result<double> {
    return on_function(f, alpha, interval, [](UniformSamples s, double a) {
        return grunwald_letnikov(s, a);
    });
}

auto product_integral(const std::function<double(double)>& f, double alpha, Interval interval)
    -> Result<double> {
    return on_function(f, alpha, interval, [](UniformSamples s, double a) {
        return product_integral(s, a);
    });
}

auto caputo_l1(const std::function<double(double)>& f, double alpha, Interval interval)
    -> Result<double> {
    return on_function(f, alpha, interval,
                       [](UniformSamples s, double a) { return caputo_l1(s, a); });
}

auto caputo_l2(const std::function<double(double)>& f, double alpha, Interval interval)
    -> Result<double> {
    return on_function(f, alpha, interval,
                       [](UniformSamples s, double a) { return caputo_l2(s, a); });
}

namespace {

// One run of the predictor-corrector.
auto adams(const std::function<double(double, double)>& rhs, const FractionalIvp& problem,
           std::size_t steps) -> Result<std::vector<double>> {
    using Out = std::vector<double>;
    const double alpha = problem.alpha;
    const double h = problem.t_end / static_cast<double>(steps);
    const Trapezoid corrector(alpha, steps);
    // Rectangle weights of the predictor by lag: (m+1)^alpha - m^alpha.
    std::vector<double> predictor(steps);
    for (auto&& [m, w] : std::views::enumerate(predictor)) {
        const auto lag = static_cast<double>(m);
        w = m == 0 ? 1.0 : std::pow(lag, alpha) * std::expm1(alpha * std::log1p(1.0 / lag));
    }
    const double predictor_scale = std::pow(h, alpha) / std::tgamma(alpha + 1.0);
    const double corrector_scale = std::pow(h, alpha) / std::tgamma(alpha + 2.0);

    const double y0 = problem.initial.front();
    const double slope = problem.initial.size() > 1 ? problem.initial.back() : 0.0;
    Out y{y0};
    Out f;
    y.reserve(steps + 1);
    f.reserve(steps);
    f.push_back(rhs(0.0, y0));
    for (std::size_t n = 1; n <= steps; ++n) {
        if (!std::isfinite(f.back())) {
            return make_error<Out>(MathError::undefined_value);
        }
        const double t = n == steps ? problem.t_end : static_cast<double>(n) * h;
        const double taylor = y0 + slope * t;
        const auto weights = std::span{predictor}.first(n);
        const double predicted =
            taylor + predictor_scale * std::inner_product(f.begin(), f.end(),
                                                          weights.rbegin(), 0.0);
        if (!std::isfinite(predicted)) {
            return make_error<Out>(MathError::overflow);
        }
        const double slope_at_end = rhs(t, predicted);
        const double corrected = taylor + corrector_scale * corrector.sum(f, slope_at_end);
        if (!std::isfinite(slope_at_end)) {
            return make_error<Out>(MathError::undefined_value);
        }
        if (!std::isfinite(corrected)) {
            return make_error<Out>(MathError::overflow);
        }
        y.push_back(corrected);
        if (n < steps) {
            f.push_back(rhs(t, corrected));
        }
    }
    return y;
}

auto valid(const LinearFractionalIvp& p) -> bool {
    const std::int64_t n = p.alpha.numerator();
    const std::int64_t d = p.alpha.denominator();
    return n > 0 && (n <= d || n - d <= d) && (n > d || p.y1.is_zero());
}

auto to_double(const Rational& r) -> double {
    return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
}

}  // namespace

auto solve_fractional_ivp(const std::function<double(double, double)>& rhs,
                          const FractionalIvp& problem) -> Result<FractionalSolution> {
    using Out = FractionalSolution;
    const std::size_t wanted = problem.alpha > 1.0 ? 2 : 1;
    if (!rhs || !(problem.alpha > 0.0 && problem.alpha <= 2.0) ||
        problem.initial.size() != wanted ||
        !std::ranges::all_of(problem.initial, [](double v) { return std::isfinite(v); }) ||
        !(problem.t_end > 0.0) || !std::isfinite(problem.t_end) || problem.steps < 2 ||
        problem.steps % 2 != 0 || problem.steps > kMaxIvpSteps || !(problem.tolerance > 0.0)) {
        return make_error<Out>(MathError::domain_error);
    }
    return adams(rhs, problem, problem.steps).and_then([&](auto fine) -> Result<Out> {
        return adams(rhs, problem, problem.steps / 2).and_then([&](auto coarse) -> Result<Out> {
            Out out;
            double largest = 0.0;
            for (auto&& [value, k] : std::views::zip(fine, std::views::iota(std::size_t{0}))) {
                largest = std::max(largest, std::abs(value));
                out.times.push_back(k == problem.steps ? problem.t_end
                                                       : problem.t_end * static_cast<double>(k) /
                                                             static_cast<double>(problem.steps));
            }
            for (auto&& [half, full] : std::views::zip(coarse, fine | std::views::stride(2))) {
                out.error_estimate = std::max(out.error_estimate, std::abs(half - full));
            }
            if (!(out.error_estimate <= problem.tolerance * (1.0 + largest))) {
                return make_error<Out>(MathError::not_converged);
            }
            out.values = std::move(fine);
            return std::move(out);
        });
    });
}

auto linear_series(const LinearFractionalIvp& problem, std::size_t terms) -> Result<PowerSum> {
    if (!valid(problem) || terms == 0 || terms > 200) {
        return make_error<PowerSum>(MathError::domain_error);
    }
    const Rational one = Rational::from_int(1);
    // c t^p / Gamma(p+1) is the integral of order p of the constant c.
    const auto power = [&](const Rational& c, const Rational& p) -> Result<PowerSum> {
        const std::array constant{PowerTerm{c, Rational{}}};
        return PowerSum::make(constant).and_then(
            [&](const PowerSum& s) { return s.integral(p); });
    };
    PowerSum sum;
    Rational lambda_k = one;
    Rational at = Rational{};  // alpha k
    return try_for_each(std::views::iota(0UZ, terms), [&](std::size_t k) -> Result<void> {
        const auto next = at.add(problem.alpha);
        const auto plus_one = at.add(one);
        if (!next || !plus_one) {
            return make_error<void>(MathError::overflow);
        }
        return try_for_each(std::array{std::pair{problem.y0, at}, std::pair{problem.y1, *plus_one},
              std::pair{problem.forcing, *next}}, [&](const auto& entry) -> Result<void> {
            const auto& [start, exponent] = entry;
            return start.multiply(lambda_k).and_then([&](const auto& c) { return power(c, exponent); }).and_then([&](const auto& term) { return sum.add(term); }).transform(assign_to(sum));
        }).and_then([&]() -> Result<void> {
            return k + 1 < terms ? lambda_k.multiply(problem.lambda).transform([&](const auto& product) {
                    lambda_k = product;
                    at = *next;
                }) : Result<void>{};
        });
    }).and_then([&]() -> Result<PowerSum> { return std::move(sum); });
}

auto linear_solution(const LinearFractionalIvp& problem, double t) -> Result<double> {
    if (!valid(problem) || !(t >= 0.0) || !std::isfinite(t)) {
        return make_error<double>(MathError::domain_error);
    }
    const double alpha = to_double(problem.alpha);
    const double power = std::pow(t, alpha);
    const double z = to_double(problem.lambda) * power;
    if (!std::isfinite(power) || !std::isfinite(z)) {
        return make_error<double>(MathError::overflow);
    }
    struct Part {
        double factor;
        double beta;
    };
    double value = 0.0;
    double error = 0.0;
    return try_for_each(std::array{Part{to_double(problem.y0), 1.0},
                            Part{to_double(problem.y1) * t, 2.0},
                            Part{to_double(problem.forcing) * power, alpha + 1.0}}, [&](const Part part) -> Result<void> {
        if (part.factor == 0.0) {
            return {};
        }
        return mittag_leffler_estimate({.alpha = alpha, .beta = part.beta}, z).transform([&](const auto& e) {
            value += part.factor * e.value;
            error += std::abs(part.factor) * e.error;
        });
    }).and_then([&]() -> Result<double> {
        if (error > 1e-9 * std::abs(value)) {
            return make_error<double>(MathError::not_converged);
        }
        return finite_result(value);
    });
}

}  // namespace nimblecas
