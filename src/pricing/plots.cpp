// Implementation of nimblecas.pricing.plots.
// @author Olumuyiwa Oluwasanmi

module nimblecas.pricing.plots;

import std;
import nimblecas.core;
import nimblecas.svgplot;
import nimblecas.pricing;

namespace nimblecas::pricing {

auto terminal_density_svg(const OptionSpec& spec, double s_min, double s_max, int samples,
                          const PlotOptions& opt) -> Result<std::string> {
    if (spec.spot <= 0.0 || spec.volatility <= 0.0 || spec.time_to_expiry <= 0.0) {
        return make_error<std::string>(MathError::domain_error);
    }
    const double T = spec.time_to_expiry;
    const double mu = std::log(spec.spot) +
                      (spec.rate - spec.dividend_yield - 0.5 * spec.volatility * spec.volatility) * T;
    const double sd = spec.volatility * std::sqrt(T);
    const auto density = [=](double s) -> double {
        if (s <= 0.0) { return 0.0; }
        const double z = (std::log(s) - mu) / sd;
        return norm_pdf(z) / (s * sd);
    };
    return plot_function(density, s_min, s_max, samples, opt);
}

auto payoff_diagram_svg(const OptionSpec& spec, double s_min, double s_max, int samples,
                        const PlotOptions& opt, double premium) -> Result<std::string> {
    const auto f = [=](double s) -> double { return spec.payoff(s) - premium; };
    return plot_function(f, s_min, s_max, samples, opt);
}

auto portfolio_pnl_svg(const Portfolio& book, double s_min, double s_max, int samples,
                       const PlotOptions& opt) -> Result<std::string> {
    return book.value().and_then([&](double cost) {
        return plot_function([&book, cost](double s) -> double { return book.payoff_at(s) - cost; }, s_min, s_max, samples, opt);
    });
}

auto price_vs_spot_svg(const OptionSpec& spec, double s_min, double s_max, int samples,
                       const PlotOptions& opt) -> Result<std::string> {
    const auto f = [spec](double s) -> double {
        auto p = black_scholes_price(spec.with_spot(s));
        return p ? *p : std::numeric_limits<double>::quiet_NaN();
    };
    return plot_function(f, s_min, s_max, samples, opt);
}

}  // namespace nimblecas::pricing
