// Implementation of nimblecas.fxstrat.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fxstrat;

import std;
import nimblecas.core;
import nimblecas.pricing;

namespace nimblecas::fxstrat {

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

auto garman_kohlhagen(bool is_call, double spot, double strike, double rate_domestic,
                      double rate_foreign, double vol, double time) -> Result<double> {
    // GK == Black-Scholes with q := foreign rate. Reuse pricing wholesale.
    const auto spec = pricing::OptionSpec{}
                          .with_spot(spot)
                          .with_strike(strike)
                          .with_rate(rate_domestic)
                          .with_dividend(rate_foreign)
                          .with_volatility(vol)
                          .with_expiry(time)
                          .with_type(is_call ? pricing::OptionType::call : pricing::OptionType::put);
    return pricing::black_scholes_price(spec);
}

auto cip_forward(double spot, double rate_domestic, double rate_foreign, double time)
    -> Result<double> {
    if (!(spot > 0.0) || !(time >= 0.0) ||
        !all_finite({spot, time, rate_domestic, rate_foreign})) {
        return make_error<double>(MathError::domain_error);
    }
    return finite_result(spot * std::exp((rate_domestic - rate_foreign) * time));
}

auto forward_points(double spot, double rate_domestic, double rate_foreign, double time)
    -> Result<double> {
    return cip_forward(spot, rate_domestic, rate_foreign, time)
        .and_then([spot](double f) { return finite_result(f - spot); });
}

auto covered_interest_arbitrage(double spot, double forward_market, double rate_domestic,
                                double rate_foreign, double time) -> Result<double> {
    return cip_forward(spot, rate_domestic, rate_foreign, time)
        .and_then([forward_market](double f) { return finite_result(forward_market - f); });
}

}  // namespace nimblecas::fxstrat
