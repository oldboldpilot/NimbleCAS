// Tests for nimblecas.pricing: options & instrument pricing.
// @author Olumuyiwa Oluwasanmi
//
// Because this layer is numerical, the suite checks it against ANALYTIC ORACLES and
// structural invariants rather than lone magic numbers: Black-Scholes matches its textbook
// value and satisfies put-call parity; the trinomial tree converges to Black-Scholes for
// European exercise; American >= European (and American call == European call with no
// dividend); the geometric-Asian closed form reduces EXACTLY to Black-Scholes at one
// averaging date; Monte Carlo lands within a few standard errors of the oracle AND is
// bit-reproducible under a fixed seed; the control variate shrinks the MC standard error.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.pricing;
import nimblecas.pricing.plots;
import nimblecas.svgplot;
import nimblecas.testing;

using namespace nimblecas::pricing;
using nimblecas::PlotOptions;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::zip_results;

namespace {
[[nodiscard]] auto close(double a, double b, double tol) -> bool { return std::abs(a - b) < tol; }
// The canonical at-the-money one-year option used across several checks.
[[nodiscard]] auto atm() -> OptionSpec {
    return OptionSpec{}.with_spot(100).with_strike(100).with_rate(0.05)
        .with_volatility(0.2).with_expiry(1.0);
}
}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.pricing")
        .test("Black-Scholes value, parity and Greeks",
              [](TestContext& t) {
                  const auto call = atm();
                  const auto put = atm().with_type(OptionType::put);
                  const auto c_r = black_scholes_price(call);
                  t.expect(c_r.has_value(), "c has a value");
                  if (!c_r) { return; }
                  const auto c = *c_r;
                  const auto p_r = black_scholes_price(put);
                  t.expect(p_r.has_value(), "p has a value");
                  if (!p_r) { return; }
                  const auto p = *p_r;
                  t.expect(close(c, 10.450583572, 1e-6), "ATM 1y call == 10.4506");
                  // Put-call parity: C - P == S e^{-qT} - K e^{-rT}.
                  const double parity = 100.0 - 100.0 * std::exp(-0.05);
                  t.expect(close(c - p, parity, 1e-9), "put-call parity holds");
                  // Delta of the call == N(d1) == N(0.35) == 0.63683.
                  t.expect(close(black_scholes_greeks(call).value_or(nimblecas::pricing::Greeks{.delta = std::numeric_limits<double>::quiet_NaN()}).delta, 0.636831, 1e-5),
                           "call delta == 0.6368");
                  // norm_cdf / inverse sanity.
                  t.expect(close(norm_cdf(0.0), 0.5, 1e-12), "Phi(0) == 0.5");
                  t.expect(close(inverse_norm_cdf(0.5).value_or(std::numeric_limits<double>::quiet_NaN()), 0.0, 1e-9), "Phi^-1(0.5) == 0");
                  t.expect(close(norm_cdf(1.959963985), 0.975, 1e-6), "Phi(1.96) == 0.975");
              })
        .test("a drift beyond the range of the exponential",
              [](TestContext& t) {
                  // The log of the price falls by about 800: every path ends at nothing, and a put
                  // is worth its strike.
                  const auto put = OptionSpec{}.with_spot(100).with_strike(100).with_rate(0.0).with_volatility(4.0)
                                       .with_expiry(100.0).with_type(OptionType::put);
                  t.expect_that(monte_carlo_european(put, 1000, 1), [](const auto& r) { return std::abs(r.price - 100.0) < 1e-9; },
                                "the strike");
              })
        .test("trinomial tree converges to Black-Scholes; American >= European",
              [](TestContext& t) {
                  const auto call = atm();
                  const auto bs_r = black_scholes_price(call);
                  t.expect(bs_r.has_value(), "bs has a value");
                  if (!bs_r) { return; }
                  const auto bs = *bs_r;
                  const auto tri_r = trinomial_price(call, 400, Exercise::european);
                  t.expect(tri_r.has_value(), "tri has a value");
                  if (!tri_r) { return; }
                  const auto tri = *tri_r;
                  t.expect(close(tri, bs, 0.02), "trinomial European call ~ BS");
                  // No dividend: American call == European call.
                  const auto amc_r = trinomial_price(call, 400, Exercise::american);
                  t.expect(amc_r.has_value(), "amc has a value");
                  if (!amc_r) { return; }
                  const auto amc = *amc_r;
                  t.expect(close(amc, bs, 0.02), "American call (no div) == European call");
                  // American put has early-exercise premium: >= European put.
                  const auto put = atm().with_type(OptionType::put);
                  const auto eup_r = trinomial_price(put, 400, Exercise::european);
                  t.expect(eup_r.has_value(), "eup has a value");
                  if (!eup_r) { return; }
                  const auto eup = *eup_r;
                  const auto amp_r = trinomial_price(put, 400, Exercise::american);
                  t.expect(amp_r.has_value(), "amp has a value");
                  if (!amp_r) { return; }
                  const auto amp = *amp_r;
                  t.expect(amp >= eup - 1e-6, "American put >= European put");
              })
        .test("geometric Asian reduces to Black-Scholes at one averaging date",
              [](TestContext& t) {
                  const auto call = atm();
                  const auto bs_r = black_scholes_price(call);
                  t.expect(bs_r.has_value(), "bs has a value");
                  if (!bs_r) { return; }
                  const auto bs = *bs_r;
                  const auto geo1_r = geometric_asian_price(call, 1);
                  t.expect(geo1_r.has_value(), "geo1 has a value");
                  if (!geo1_r) { return; }
                  const auto geo1 = *geo1_r;
                  t.expect(close(geo1, bs, 1e-9), "geometric Asian (n=1) == BS exactly");
                  // Averaging lowers effective volatility, so a multi-date geometric Asian call
                  // is worth strictly less than the vanilla.
                  const auto geo50_r = geometric_asian_price(call, 50);
                  t.expect(geo50_r.has_value(), "geo50 has a value");
                  if (!geo50_r) { return; }
                  const auto geo50 = *geo50_r;
                  t.expect(geo50 < bs, "geometric Asian (n=50) < vanilla");
              })
        .test("Monte Carlo: accuracy, reproducibility, control-variate variance reduction",
              [](TestContext& t) {
                  const auto call = atm();
                  const auto bs_r = black_scholes_price(call);
                  t.expect(bs_r.has_value(), "bs has a value");
                  if (!bs_r) { return; }
                  const auto bs = *bs_r;
                  const auto mc_r = monte_carlo_european(call, 200000, 12345);
                  t.expect(mc_r.has_value(), "mc has a value");
                  if (!mc_r) { return; }
                  const auto mc = *mc_r;
                  t.expect(std::abs(mc.price - bs) < 4.0 * mc.std_error + 1e-9,
                           "European MC within 4 standard errors of BS");
                  // Bit-reproducible: identical seed -> identical price.
                  const auto mc2_r = monte_carlo_european(call, 200000, 12345);
                  t.expect(mc2_r.has_value(), "mc2 has a value");
                  if (!mc2_r) { return; }
                  const auto mc2 = *mc2_r;
                  t.expect(mc.price == mc2.price, "MC is bit-reproducible under a fixed seed");
                  // Control variate shrinks the standard error vs. plain MC on the Asian.
                  const auto cv_r = monte_carlo_asian(call, 50000, 20, 999, true);
                  t.expect(cv_r.has_value(), "cv has a value");
                  if (!cv_r) { return; }
                  const auto cv = *cv_r;
                  const auto plain_r = monte_carlo_asian(call, 50000, 20, 999, false);
                  t.expect(plain_r.has_value(), "plain has a value");
                  if (!plain_r) { return; }
                  const auto plain = *plain_r;
                  t.expect(cv.std_error < plain.std_error, "geometric CV reduces MC std error");
                  t.expect(cv.price > 0.0 && cv.price < bs, "arithmetic Asian call < vanilla");
              })
        .test("Parallel European MC: deterministic and agrees with the serial pricer",
              [](TestContext& t) {
                  const auto call = atm();
                  const auto bs_r = black_scholes_price(call);
                  t.expect(bs_r.has_value(), "bs has a value");
                  if (!bs_r) { return; }
                  const auto bs = *bs_r;
                  const auto ser_r = monte_carlo_european(call, 500000, 2024);
                  t.expect(ser_r.has_value(), "ser has a value");
                  if (!ser_r) { return; }
                  const auto ser = *ser_r;
                  const auto par_r = monte_carlo_european_parallel(call, 500000, 2024);
                  t.expect(par_r.has_value(), "par has a value");
                  if (!par_r) { return; }
                  const auto par = *par_r;
                  // Deterministic: repeated calls are bit-identical (a FIXED block decomposition,
                  // combined in index order, so the result is independent of thread count).
                  const auto par2_r = monte_carlo_european_parallel(call, 500000, 2024);
                  t.expect(par2_r.has_value(), "par2 has a value");
                  if (!par2_r) { return; }
                  const auto par2 = *par2_r;
                  t.expect(par.price == par2.price && par.std_error == par2.std_error,
                           "parallel MC is deterministic (bit-identical across calls)");
                  // Numerically equal to the serial running sum — the only difference is FP
                  // non-associativity of the reduction, orders of magnitude below the MC error.
                  t.expect(std::abs(par.price - ser.price) < 1e-6,
                           "parallel price agrees with the serial pricer to FP tolerance");
                  t.expect(par.paths == ser.paths, "same path count as the serial pricer");
                  // Accurate: within a few standard errors of the Black-Scholes closed form.
                  t.expect(std::abs(par.price - bs) < 4.0 * par.std_error + 1e-9,
                           "parallel European MC within 4 standard errors of BS");
                  // Domain guards mirror the serial pricer.
                  t.expect(!monte_carlo_european_parallel(call, 0, 1).has_value(),
                           "zero paths -> domain_error");
              })
        .test("Longstaff-Schwartz American MC is a sensible lower bound",
              [](TestContext& t) {
                  const auto put = atm().with_type(OptionType::put);
                  const auto eup_r = black_scholes_price(put);
                  t.expect(eup_r.has_value(), "eup has a value");
                  if (!eup_r) { return; }
                  const auto eup = *eup_r;
                  const auto lsm_r = longstaff_schwartz_american(put, 40000, 40, 777);
                  t.expect(lsm_r.has_value(), "lsm has a value");
                  if (!lsm_r) { return; }
                  const auto lsm = *lsm_r;
                  t.expect(std::isfinite(lsm.price), "LSM price is finite");
                  // American put is worth at least the European put (allow MC noise).
                  t.expect(lsm.price > eup - 0.15, "LSM American put >= European put (within noise)");
                  t.expect(lsm.price >= put.payoff(put.spot), "LSM >= immediate exercise value");
              })
        .test("composable Portfolio aggregates value, Greeks and payoff",
              [](TestContext& t) {
                  const auto call = atm();
                  const auto put = atm().with_type(OptionType::put);
                  const auto straddle = Portfolio::create().add(call, 1.0).add(put, 1.0);
                  const auto c_r = black_scholes_price(call);
                  t.expect(c_r.has_value(), "c has a value");
                  if (!c_r) { return; }
                  const auto c = *c_r;
                  const auto p_r = black_scholes_price(put);
                  t.expect(p_r.has_value(), "p has a value");
                  if (!p_r) { return; }
                  const auto p = *p_r;
                  t.expect(close(straddle.value().value_or(std::numeric_limits<double>::quiet_NaN()), c + p, 1e-9), "straddle value == C + P");
                  // A long straddle is delta-light near ATM (call delta + put delta ~ small).
                  t.expect(std::abs(straddle.greeks().value_or(nimblecas::pricing::Greeks{.delta = std::numeric_limits<double>::quiet_NaN()}).delta) < 0.3, "straddle ~ delta-neutral");
                  // Payoff at expiry: |S - K|.
                  t.expect(close(straddle.payoff_at(120.0), 20.0, 1e-12), "straddle payoff at 120 == 20");
              })
        .test("extended Greeks match finite differences",
              [](TestContext& t) {
                  const auto s = atm();
                  const auto eg_r = black_scholes_extended_greeks(s);
                  t.expect(eg_r.has_value(), "eg has a value");
                  if (!eg_r) { return; }
                  const auto eg = *eg_r;
                  const double h = 1e-4;
                  // vanna == d delta / d vol.
                  t.with(zip_results(black_scholes_greeks(s.with_volatility(0.2 + h)), black_scholes_greeks(s.with_volatility(0.2 - h))), "black_scholes_greeks gives a value", [&](const auto& made) {
                      const auto& [first, second] = made;
                      const double dd_dvol =
                          (first.delta -
                           second.delta) / (2 * h);
                      t.expect(close(eg.vanna, dd_dvol, 1e-3), "vanna == d delta/d vol");
                  });
                  // vomma == d vega / d vol.
                  t.with(zip_results(black_scholes_greeks(s.with_volatility(0.2 + h)), black_scholes_greeks(s.with_volatility(0.2 - h))), "black_scholes_greeks gives a value", [&](const auto& made) {
                      const auto& [first, second] = made;
                      const double dvega_dvol =
                          (first.vega -
                           second.vega) / (2 * h);
                      t.expect(close(eg.vomma, dvega_dvol, 1e-2), "vomma == d vega/d vol");
                  });
                  // speed == d gamma / d spot.
                  t.with(zip_results(black_scholes_greeks(s.with_spot(100 + h)), black_scholes_greeks(s.with_spot(100 - h))), "black_scholes_greeks gives a value", [&](const auto& made) {
                      const auto& [first, second] = made;
                      const double dg_ds =
                          (first.gamma -
                           second.gamma) / (2 * h);
                      t.expect(close(eg.speed, dg_ds, 1e-4), "speed == d gamma/d spot");
                  });
                  // dual_delta == d price / d strike.
                  t.with(zip_results(black_scholes_price(s.with_strike(100 + h)), black_scholes_price(s.with_strike(100 - h))), "black_scholes_price gives a value", [&](const auto& made) {
                      const auto& [first, second] = made;
                      const double dp_dk =
                          (first -
                           second) / (2 * h);
                      t.expect(close(eg.dual_delta, dp_dk, 1e-4), "dual_delta == d price/d strike");
                  });
                  // veta/color are per CALENDAR time (decay) == -d/d(time-to-expiry).
                  const double ht = 1e-4;
                  t.with(zip_results(black_scholes_greeks(s.with_expiry(1.0 + ht)), black_scholes_greeks(s.with_expiry(1.0 - ht))), "black_scholes_greeks gives a value", [&](const auto& made) {
                      const auto& [first, second] = made;
                      const double dvega_dT =
                          (first.vega -
                           second.vega) / (2 * ht);
                      t.expect(close(eg.veta, -dvega_dT, 1e-2), "veta == -d vega/d time-to-expiry");
                  });
                  t.with(zip_results(black_scholes_greeks(s.with_expiry(1.0 + ht)), black_scholes_greeks(s.with_expiry(1.0 - ht))), "black_scholes_greeks gives a value", [&](const auto& made) {
                      const auto& [first, second] = made;
                      const double dgamma_dT =
                          (first.gamma -
                           second.gamma) / (2 * ht);
                      t.expect(close(eg.color, -dgamma_dT, 1e-2), "color == -d gamma/d time-to-expiry");
                  });
                  // epsilon == d price / d dividend_yield.
                  t.with(zip_results(black_scholes_price(s.with_dividend(0.0 + h)), black_scholes_price(s.with_dividend(0.0 - h))), "black_scholes_price gives a value", [&](const auto& made) {
                      const auto& [first, second] = made;
                      const double dp_dq =
                          (first -
                           second) / (2 * h);
                      t.expect(close(eg.epsilon, dp_dq, 1e-3), "epsilon == d price/d dividend");
                  });
                  // vera == d rho / d vol.
                  t.with(zip_results(black_scholes_greeks(s.with_volatility(0.2 + h)), black_scholes_greeks(s.with_volatility(0.2 - h))), "black_scholes_greeks gives a value", [&](const auto& made) {
                      const auto& [first, second] = made;
                      const double drho_dvol =
                          (first.rho -
                           second.rho) / (2 * h);
                      t.expect(close(eg.vera, drho_dvol, 1e-2), "vera == d rho/d vol");
                  });
                  // ultima == d vomma / d vol (compare closed form to a vomma finite difference).
                  t.with(zip_results(black_scholes_extended_greeks(s.with_volatility(0.2 + h)), black_scholes_extended_greeks(s.with_volatility(0.2 - h))), "black_scholes_extended_greeks gives a value", [&](const auto& made) {
                      const auto& [first, second] = made;
                      const double dvomma_dvol =
                          (first.vomma -
                           second.vomma) / (2 * h);
                      t.expect(close(eg.ultima, dvomma_dvol, 1.0), "ultima == d vomma/d vol");
                  });
              })
        .test("Black-76, digitals, option P&L, and barrier in/out parity",
              [](TestContext& t) {
                  // Black-76 on the forward F = S e^{(r-q)T} equals Black-Scholes (q=0).
                  const auto s = atm();
                  const double fwd = s.spot * std::exp(s.rate * s.time_to_expiry);
                  const auto b76_r = black76_price(true, fwd, s.strike, s.rate, s.volatility,
                                                   s.time_to_expiry);
                  t.expect(b76_r.has_value(), "b76 has a value");
                  if (!b76_r) { return; }
                  const auto b76 = *b76_r;
                  t.expect(close(b76, black_scholes_price(s).value_or(std::numeric_limits<double>::quiet_NaN()), 1e-9),
                           "Black-76(F) == Black-Scholes");
                  // Vanilla call == asset-or-nothing - K * cash-or-nothing(1).
                  const auto aon_r = digital_asset_or_nothing(s);
                  t.expect(aon_r.has_value(), "aon has a value");
                  if (!aon_r) { return; }
                  const auto aon = *aon_r;
                  const auto con_r = digital_cash_or_nothing(s, 1.0);
                  t.expect(con_r.has_value(), "con has a value");
                  if (!con_r) { return; }
                  const auto con = *con_r;
                  t.expect(close(black_scholes_price(s).value_or(std::numeric_limits<double>::quiet_NaN()), aon - s.strike * con, 1e-9),
                           "call == AON - K*CON");
                  // Option P&L at expiry: long ATM call, S_T = 120, premium 10 -> profit 10.
                  t.expect(close(option_pnl_at_expiry(s, 10.0, 120.0), 10.0, 1e-12), "call P&L == 10");
                  // Barrier in/out parity: knock-in + knock-out == vanilla (same path engine).
                  const auto in_r = barrier_option_mc(s, 90.0, true, 100000, 50, 2024);
                  t.expect(in_r.has_value(), "in has a value");
                  if (!in_r) { return; }
                  const auto in = *in_r;
                  const auto out_r = barrier_option_mc(s, 90.0, false, 100000, 50, 2024);
                  t.expect(out_r.has_value(), "out has a value");
                  if (!out_r) { return; }
                  const auto out = *out_r;
                  t.expect(std::abs((in.price + out.price) - black_scholes_price(s).value_or(std::numeric_limits<double>::quiet_NaN())) < 0.3,
                           "barrier in + out == vanilla (within MC error)");
                  t.expect_that(black_scholes_price(s), [&](const auto& value) { return out.price <= value + 1e-9; }, "knock-out <= vanilla");
                  // DoS regression: the batched path engines allocate an O(steps) draw buffer, so
                  // `steps` is now capped independently of the paths*steps product. A single path
                  // with 1e9 steps (which passes the product guard) must be refused, not attempt a
                  // ~16 GB allocation.
                  t.expect(!barrier_option_mc(s, 90.0, false, 1, 1'000'000'000, 2024).has_value(),
                           "barrier_option_mc: 1e9 steps -> domain_error (no giant buffer)");
                  t.expect(!monte_carlo_asian(atm(), 1, 1'000'000'000, 7, false).has_value(),
                           "monte_carlo_asian: 1e9 steps -> domain_error (no giant buffer)");
              })
        .test("plotting produces SVG",
              [](TestContext& t) {
                  PlotOptions opt{};
                  opt.title = "payoff";
                  auto svg = payoff_diagram_svg(atm(), 50.0, 150.0, 64, opt);
                  t.expect(svg.has_value() && svg->contains("<svg"),
                           "payoff diagram is SVG");
                  auto dens = terminal_density_svg(atm(), 40.0, 200.0, 128, opt);
                  t.expect(dens.has_value() && dens->contains("<svg"),
                           "terminal density is SVG");
                  const auto curve = price_vs_spot_svg(atm(), 50.0, 150.0, 64, opt);
                  t.expect(curve.has_value(), "price-vs-spot curve renders");
              })
        .test("sensitivities_of_a_certain_payoff",
              [](TestContext& t) {
                  // No volatility left and in the money: S e^{-qT} - K e^{-rT}, differentiated.
                  const auto spec = nimblecas::pricing::OptionSpec{}
                                        .with_spot(120.0)
                                        .with_strike(100.0)
                                        .with_rate(0.05)
                                        .with_volatility(0.0)
                                        .with_expiry(2.0);
                  const auto g = nimblecas::pricing::black_scholes_greeks(spec);
                  const double cash = 100.0 * std::exp(-0.1);
                  t.expect(g && std::abs(g->rho - 2.0 * cash) < 1e-12 &&
                               std::abs(g->theta + 0.05 * cash) < 1e-12,
                           "rho and theta are not zero");
                  const auto kink =
                      nimblecas::pricing::black_scholes_greeks(spec.with_rate(0.0).with_spot(100.0));
                  t.expect(kink == std::unexpected(nimblecas::MathError::domain_error),
                           "no derivative at the kink");
                  const auto nothing = nimblecas::pricing::black_scholes_price(
                      spec.with_rate(0.0).with_spot(100.0));
                  t.expect(nothing && *nothing == 0.0, "but a price");
              })
        .test("a_price_that_names_no_volatility",
              [](TestContext& t) {
                  const auto deep = nimblecas::pricing::OptionSpec{}.with_strike(1.0);
                  const auto v = nimblecas::pricing::implied_volatility(deep, 99.0);
                  t.expect(v == std::unexpected(nimblecas::MathError::not_converged),
                           "every small volatility gives 99");
              })
        .test("a_barrier_at_the_spot_is_already_touched",
              [](TestContext& t) {
                  const auto r = nimblecas::pricing::barrier_option_mc(
                      nimblecas::pricing::OptionSpec{}, 100.0, false, 100, 4, 1);
                  t.expect(r && r->price == 0.0, "knocked out at once");
              })
        .test("normal_distribution_of_special",
              [](TestContext& t) {
                  constexpr double inf = std::numeric_limits<double>::infinity();
                  t.expect(nimblecas::pricing::norm_cdf(inf) == 1.0 && nimblecas::pricing::norm_cdf(-inf) == 0.0 &&
                               nimblecas::pricing::norm_cdf(0.0) == 0.5 &&
                               std::isnan(nimblecas::pricing::norm_cdf(std::numeric_limits<double>::quiet_NaN())),
                           "infinities, 0 and a NaN");
                  // 1 - 2^-40: the digits of the upper tail were lost before.
                  t.expect_that(nimblecas::pricing::inverse_norm_cdf(1.0 - 0x1p-40),
                                [](double z) { return std::abs(z - 7.047700256664409) < 1e-14; }, "the upper tail");
              })
        .test("arithmetic Asian against a recursion for its density",
              [](TestContext& t) {
                  // The density of log(1 + e^X8 (1 + ...)), step by step on a grid of 6001 points in Python; its
                  // total is 1 and its mean the exact one to 1e-12.
                  struct Known {
                      OptionSpec spec;
                      int steps;
                      double price;
                  };
                  const OptionSpec far{.spot = 39.5, .strike = 10.0, .rate = 0.03775, .dividend_yield = 0.01, .volatility = 0.50125,
                                       .time_to_expiry = 2.2875, .type = OptionType::put};
                  const OptionSpec near{.spot = 100.0, .strike = 100.0, .rate = 0.05, .dividend_yield = 0.0, .volatility = 0.2,
                                        .time_to_expiry = 1.0, .type = OptionType::call};
                  for (const auto& [spec, steps, price] :
                       {Known{far, 8, 0.0011969}, Known{far.with_strike(40.0).with_type(OptionType::call), 8, 7.46210}, Known{near, 12, 6.15606}}) {
                      t.expect_that(monte_carlo_asian(spec, 1'000'000, steps, 5, true),
                                    [price](const auto& r) { return std::abs(r.price - price) <= 4.0 * r.std_error && r.std_error < 0.06 * price; },
                                    std::format("the price {}", price));
                  }
                  // Few paths pay. With a weight of 1 the control variate gave -0.0005 for the third seed, and an
                  // error three times that of the plain estimate.
                  for (const std::uint64_t seed : {1U, 2U, 3U, 354U}) {
                      t.expect(nimblecas::zip_results(monte_carlo_asian(far, 20'000, 8, seed, true), monte_carlo_asian(far, 20'000, 8, seed, false))
                                   .transform([](const auto& two) {
                                       const auto& [controlled, plain] = two;
                                       return controlled.price >= 0.0 && controlled.std_error <= plain.std_error;
                                   })
                                   .value_or(false),
                               std::format("seed {}: not negative, no larger error", seed));
                  }
              })
        .run();
}
