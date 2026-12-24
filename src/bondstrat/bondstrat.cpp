// The return of nimblecas.bondstrat that nimblecas.mmstrat computes.
// @author Olumuyiwa Oluwasanmi

module nimblecas.bondstrat;

import std;
import nimblecas.core;
import nimblecas.mmstrat;

namespace nimblecas::bondstrat {

namespace {
// A value that is not a number comes from inputs outside the formula; an infinite one from a
// result too large for a double.
[[nodiscard]] auto finite_result(double value) -> Result<double> {
    if (std::isnan(value)) { return make_error<double>(MathError::domain_error); }
    if (std::isinf(value)) { return make_error<double>(MathError::overflow); }
    return value;
}

[[nodiscard]] auto all_finite(std::initializer_list<double> values) -> bool {
    return std::ranges::all_of(values, [](double v) { return std::isfinite(v); });
}
}  // namespace

auto weighted_average(std::span<const double> weights, std::span<const double> values)
    -> Result<double> {
    if (weights.empty() || weights.size() != values.size()) {
        return make_error<double>(MathError::domain_error);
    }
    double acc = 0.0;
    for (std::size_t i = 0; i < weights.size(); ++i) { acc += weights[i] * values[i]; }
    return finite_result(acc);
}

auto barbell_weights(double target_duration, double dur_short, double dur_long)
    -> Result<std::array<double, 2>> {
    const double denom = dur_long - dur_short;
    if (denom == 0.0) { return make_error<std::array<double, 2>>(MathError::division_by_zero); }
    const double w_long = (target_duration - dur_short) / denom;
    if (!all_finite({w_long, 1.0 - w_long, denom})) {
        return make_error<std::array<double, 2>>(MathError::domain_error);
    }
    return std::array<double, 2>{1.0 - w_long, w_long};
}

auto duration_hedge_ratio(double dur_a, double price_a, double dur_b, double price_b)
    -> Result<double> {
    const double denom = dur_b * price_b;
    if (denom == 0.0) { return make_error<double>(MathError::division_by_zero); }
    if (!all_finite({dur_a, price_a, denom})) { return make_error<double>(MathError::domain_error); }
    return finite_result((dur_a * price_a) / denom);
}

auto butterfly_weights(double dur_lo, double dur_body, double dur_hi)
    -> Result<std::array<double, 2>> {
    // Solve { w_lo + w_hi = 1 ; w_lo·D_lo + w_hi·D_hi = D_body }.
    // -> w_hi = (D_body − D_lo)/(D_hi − D_lo), w_lo = 1 − w_hi.
    const double denom = dur_hi - dur_lo;
    if (denom == 0.0) { return make_error<std::array<double, 2>>(MathError::division_by_zero); }
    const double w_hi = (dur_body - dur_lo) / denom;
    if (!all_finite({w_hi, 1.0 - w_hi, denom})) {
        return make_error<std::array<double, 2>>(MathError::domain_error);
    }
    return std::array<double, 2>{1.0 - w_hi, w_hi};
}

auto duration_convexity_pnl(double modified_duration, double convexity, double dy) noexcept
    -> double {
    return -modified_duration * dy + 0.5 * convexity * dy * dy;
}

}  // namespace nimblecas::bondstrat

namespace nimblecas::bondstrat {

auto carry_roll_return(double price_now, double price_rolled, double coupon_income) -> Result<double> {
    return mmstrat::holding_period_return(price_now, price_rolled, coupon_income);
}

}  // namespace nimblecas::bondstrat
