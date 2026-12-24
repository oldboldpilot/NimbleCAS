// Densities, payoffs and prices of nimblecas.pricing as SVG curves.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.pricing.plots;

import std;
import nimblecas.core;
import nimblecas.svgplot;
import nimblecas.pricing;

export namespace nimblecas::pricing {

// Risk-neutral terminal density of S_T (lognormal) over [s_min, s_max].
[[nodiscard]] auto terminal_density_svg(const OptionSpec& spec, double s_min, double s_max,
                                        int samples, const PlotOptions& opt) -> Result<std::string>;
// Option payoff at expiry over [s_min, s_max] (optionally net of a premium for a P&L line).
[[nodiscard]] auto payoff_diagram_svg(const OptionSpec& spec, double s_min, double s_max,
                                      int samples, const PlotOptions& opt,
                                      double premium = 0.0) -> Result<std::string>;
// Portfolio P&L at expiry over [s_min, s_max], net of the portfolio's current BS value.
[[nodiscard]] auto portfolio_pnl_svg(const Portfolio& book, double s_min, double s_max,
                                     int samples, const PlotOptions& opt) -> Result<std::string>;
// Black-Scholes price as spot sweeps [s_min, s_max] (the price curve).
[[nodiscard]] auto price_vs_spot_svg(const OptionSpec& spec, double s_min, double s_max,
                                     int samples, const PlotOptions& opt) -> Result<std::string>;

}  // namespace nimblecas::pricing
