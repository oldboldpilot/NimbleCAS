// Tests for nimblecas.exotics: exotic-derivatives pricing.
// @author Olumuyiwa Oluwasanmi
//
// Like the pricing suite, this layer is numerical, so the checks are ANALYTIC ORACLES and
// structural invariants rather than lone magic numbers: the CRR binomial converges to
// Black-Scholes as steps grow; barrier knock-in + knock-out equals the vanilla (in/out
// parity) for all eight single-barrier types and the analytic barrier agrees with the
// existing barrier Monte Carlo; Crank-Nicolson (with Rannacher startup) matches
// Black-Scholes for a European and prices an American put above its European counterpart;
// Margrabe with one asset's volatility set to zero collapses to a vanilla; Kirk with a zero
// strike collapses to Margrabe; the bivariate-normal CDF factorises at rho = 0 and equals
// Phi(min(a,b)) at rho = 1; a floating-strike lookback dominates the vanilla; the chooser
// sits between max(call, put) and the straddle; the Geske compound collapses to the
// underlying call as its first strike vanishes; and a one-asset basket Monte Carlo lands
// within a few standard errors of Black-Scholes.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.pricing;
import nimblecas.exotics;
import nimblecas.testing;

using namespace nimblecas::exotics;
using nimblecas::pricing::OptionSpec;
using nimblecas::pricing::OptionType;
using nimblecas::pricing::Exercise;
using nimblecas::pricing::black_scholes_price;
using nimblecas::pricing::barrier_option_mc;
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
    return TestSuite("nimblecas.exotics")
        .test("CRR binomial converges to Black-Scholes; American vs European",
              [](TestContext& t) {
                  const auto call = atm();
                  t.with(black_scholes_price(call), "black_scholes_price gives a value", [&](double bs) {
                      // Even/odd oscillation of the ATM CRR tree is damped by averaging
                      // consecutive step counts -> ~1e-3 accuracy against Black-Scholes.
                      t.with(zip_results(crr_binomial(call, 1000, Exercise::european), crr_binomial(call, 1001, Exercise::european)), "crr_binomial gives a value", [&](const auto& made) {
                          const auto& [c1000, c1001] = made;
                          t.expect(close(0.5 * (c1000 + c1001), bs, 0.01),
                                   "CRR European call (averaged) ~ BS");
                          t.expect(close(c1000, bs, 0.1), "single CRR European call within envelope");
                          // No dividend: American call == European call.
                          t.with(crr_binomial(call, 1000, Exercise::american), "crr_binomial gives a value", [&](double amc) {
                              t.expect(close(amc, c1000, 1e-9), "American call (no div) == European call");
                          });
                      });
                  });
                  // American put carries an early-exercise premium over the European put.
                  const auto put = atm().with_type(OptionType::put);
                  t.with(zip_results(crr_binomial(put, 1000, Exercise::european), crr_binomial(put, 1000, Exercise::american)), "crr_binomial gives a value", [&](const auto& made) {
                      const auto& [eup, amp] = made;
                      t.expect(amp >= eup - 1e-9, "American put >= European put");
                      t.expect(amp > eup + 1e-4, "American put strictly above European (r>0)");
                  });
              })
        .test("CRR discrete dividends (escrowed spot)",
              [](TestContext& t) {
                  const auto call = atm();
                  // An empty dividend schedule reproduces the plain CRR price exactly.
                  const std::array<CashDividend, 0> none{};
                  t.with(zip_results(crr_binomial(call, 500, Exercise::european), crr_binomial_discrete_div(call, 500, Exercise::european, none)), "crr_binomial and crr_binomial_discrete_div give values", [&](const auto& made) {
                      const auto& [plain, via_div] = made;
                      t.expect(close(plain, via_div, 1e-12), "no dividends == plain CRR");
                      // A mid-life cash dividend lowers a call (escrowed spot drops).
                      const std::array<CashDividend, 1> divs{CashDividend{0.5, 5.0}};
                      t.with(crr_binomial_discrete_div(call, 500, Exercise::european, divs), "crr_binomial_discrete_div gives a value", [&](double with_div) {
                          t.expect(with_div < plain, "cash dividend lowers the call");
                          t.expect(with_div > 0.0, "dividend-adjusted call stays positive");
                      });
                  });
                  // Escrowing more than the whole spot is a domain error.
                  const std::array<CashDividend, 1> huge{CashDividend{0.5, 200.0}};
                  t.expect(!crr_binomial_discrete_div(call, 500, Exercise::european, huge)
                                .has_value(),
                           "over-escrowed spot -> error");
              })
        .test("early exercise just before a cash dividend",
              [](TestContext& t) {
                  // Spot and strike 100, rate 0.05, volatility 0.3, one year, 8 paid at half time. A call
                  // is exercised just before the dividend or not at all, so its price is one integral
                  // over the spot there of max(S + 8 - 100, call of half a year). By quadrature with
                  // mpmath at 30 digits: 10.557024807; the European call is 9.764927451.
                  const auto call = atm().with_volatility(0.3);
                  const std::array<CashDividend, 1> paid{CashDividend{0.5, 8.0}};
                  t.expect_that(crr_binomial_discrete_div(call, 4000, Exercise::american, paid),
                                [](double v) { return close(v, 10.557024807, 2e-3); }, "American call");
                  t.expect_that(crr_binomial_discrete_div(call, 4000, Exercise::european, paid),
                                [](double v) { return close(v, 9.764927451, 2e-3); }, "European call");
                  // Whoever exercises now has the share with its dividend: no less than 100 - 50.
                  t.expect_that(crr_binomial_discrete_div(call.with_strike(50.0), 500, Exercise::american, paid),
                                [](double v) { return v >= 50.0; }, "a call is worth what exercise gives");
              })
        .test("barrier analytic in/out parity == vanilla (all 8 types)",
              [](TestContext& t) {
                  const auto call = atm();
                  const auto put = atm().with_type(OptionType::put);
                  t.with(zip_results(black_scholes_price(call), black_scholes_price(put)), "black_scholes_price gives a value", [&](const auto& made) {
                      const auto& [bc, bp] = made;
                      // Down-barrier at 90 (< spot), up-barrier at 110 (> spot).
                      const double dn = 90.0;
                      const double up = 110.0;
                      const auto parity = [&](const OptionSpec& s, double h, Barrier side, double vanilla,
                                        std::string_view label) {
                          t.with(zip_results(barrier_analytic(s, h, side, true), barrier_analytic(s, h, side, false)), "barrier_analytic gives a value", [&](const auto& made) {
                              const auto& [in, out] = made;
                              t.expect(close(in + out, vanilla, 1e-8), label);
                              t.expect(out <= vanilla + 1e-9 && out >= -1e-12, "knock-out in [0, vanilla]");
                              t.expect(in >= -1e-12, "knock-in >= 0");
                          });
                      };
                      parity(call, dn, Barrier::down, bc, "down call in+out == vanilla");
                      parity(call, up, Barrier::up, bc, "up call in+out == vanilla");
                      parity(put, dn, Barrier::down, bp, "down put in+out == vanilla");
                      parity(put, up, Barrier::up, bp, "up put in+out == vanilla");
                  });
                  // Spot on the wrong side of the barrier is a domain error.
                  t.expect(!barrier_analytic(call, 120.0, Barrier::down, false).has_value(),
                           "down barrier above spot -> error");
              })
        .test("barrier analytic agrees with the barrier Monte Carlo",
              [](TestContext& t) {
                  // A far down-and-out call (barrier 80, spot 100): knock-out is rare, so the
                  // continuous closed form and the discretely-monitored MC nearly coincide.
                  const auto call = atm();
                  t.with(zip_results(barrier_analytic(call, 80.0, Barrier::down, false), barrier_option_mc(call, 80.0, false, 200000, 1000, 4242)), "barrier_analytic and barrier_option_mc give values", [&](const auto& made) {
                      const auto& [analytic, mc] = made;
                      t.expect(std::abs(analytic - mc.price) < 5.0 * mc.std_error + 0.15,
                               "analytic down-out call ~ MC (within error + monitoring bias)");
                      t.expect(analytic > 0.0, "analytic barrier price positive");
                  });
              })
        .test("Crank-Nicolson PDE matches Black-Scholes; American put premium",
              [](TestContext& t) {
                  const auto call = atm();
                  const auto put = atm().with_type(OptionType::put);
                  t.with(zip_results(black_scholes_price(call), black_scholes_price(put), fd_pde_price(call, 400, 400, Exercise::european), fd_pde_price(put, 400, 400, Exercise::european)), "black_scholes_price and fd_pde_price give values", [&](const auto& made) {
                      const auto& [bc, bp, fdc, fdp] = made;
                      t.expect(close(fdc, bc, 0.05), "CN European call ~ BS");
                      t.expect(close(fdp, bp, 0.05), "CN European put ~ BS");
                      // American put priced by PSOR is at least the European put.
                      t.with(fd_pde_price(put, 400, 400, Exercise::american), "fd_pde_price gives a value", [&](double amp) {
                          t.expect(amp >= fdp - 0.02, "PSOR American put >= European put");
                      });
                  });
                  // Grid bounds are enforced.
                  t.expect(!fd_pde_price(call, 3, 10, Exercise::european).has_value(),
                           "too-small grid -> error");
              })
        .test("Margrabe reduces to a vanilla; Kirk reduces to Margrabe",
              [](TestContext& t) {
                  // Exchange with asset 2 deterministic (vol2 = 0) and its yield equal to the
                  // risk-free rate reproduces a Black-Scholes call on asset 1.
                  t.with(zip_results(black_scholes_price(atm()), margrabe_exchange(100.0, 100.0, 0.0, 0.05, 0.2, 0.0, 0.0, 1.0)), "black_scholes_price and margrabe_exchange give values", [&](const auto& made) {
                      const auto& [bs, mg] = made;
                      t.expect(close(mg, bs, 1e-9), "Margrabe (vol2=0, q2=r) == BS call");
                      t.expect(mg > 0.0, "Margrabe value positive");
                  });
                  // Kirk with zero strike is exactly a Margrabe exchange.
                  t.with(zip_results(kirk_spread(100.0, 90.0, 0.0, 0.05, 0.0, 0.0, 0.2, 0.3, 0.5, 1.0), margrabe_exchange(100.0, 90.0, 0.0, 0.0, 0.2, 0.3, 0.5, 1.0)), "kirk_spread and margrabe_exchange give values", [&](const auto& made) {
                      const auto& [kirk0, marg] = made;
                      t.expect(close(kirk0, marg, 1e-9), "Kirk (K=0) == Margrabe");
                      // Kirk with a positive strike is worth less than the zero-strike spread.
                      t.with(kirk_spread(100.0, 90.0, 10.0, 0.05, 0.0, 0.0, 0.2, 0.3, 0.5, 1.0), "kirk_spread gives a value", [&](double kirkK) {
                          t.expect(kirkK < kirk0 && kirkK > 0.0, "Kirk decreases with strike");
                      });
                  });
                  // |rho| > 1 is a domain error.
                  t.expect(!margrabe_exchange(100.0, 100.0, 0.0, 0.0, 0.2, 0.2, 1.5, 1.0)
                                .has_value(),
                           "|rho|>1 -> error");
              })
        .test("bivariate-normal CDF: factorisation, comonotone limit, monotonicity",
              [](TestContext& t) {
                  const double a = 0.3;
                  const double b = -0.2;
                  // rho = 0 factorises to Phi(a) Phi(b).
                  const double na = nimblecas::pricing::norm_cdf(a);
                  const double nb = nimblecas::pricing::norm_cdf(b);
                  t.expect(close(bivariate_normal_cdf(a, b, 0.0), na * nb, 1e-12),
                           "rho=0 factorises");
                  // rho = 1 gives Phi(min(a,b)).
                  t.expect(close(bivariate_normal_cdf(0.5, 1.0, 1.0),
                                 nimblecas::pricing::norm_cdf(0.5), 1e-12),
                           "rho=1 == Phi(min)");
                  // rho = -1 gives max(Phi(a)+Phi(b)-1, 0).
                  t.expect(close(bivariate_normal_cdf(0.5, 0.5, -1.0),
                                 std::max(2.0 * nimblecas::pricing::norm_cdf(0.5) - 1.0, 0.0),
                                 1e-12),
                           "rho=-1 comonotone-opposite");
                  // Symmetric in its two arguments and monotone increasing in each.
                  t.expect(close(bivariate_normal_cdf(0.4, -0.1, 0.5),
                                 bivariate_normal_cdf(-0.1, 0.4, 0.5), 1e-12),
                           "symmetric in (a,b)");
                  t.expect(bivariate_normal_cdf(1.0, 0.0, 0.5) > bivariate_normal_cdf(0.0, 0.0, 0.5),
                           "monotone increasing in a");
                  // Deep in the joint tail approaches 1.
                  t.expect(bivariate_normal_cdf(8.0, 8.0, 0.3) > 0.999999, "joint upper tail ~ 1");
              })
        .test("Geske compound collapses to the underlying call",
              [](TestContext& t) {
                  const auto spec = atm();  // T2 = 1
                  t.with(black_scholes_price(spec), "black_scholes_price gives a value", [&](double inner) {
                      // A zero-premium compound option is exactly the underlying call.
                      t.with(geske_compound(spec, 0.0, 100.0, 0.5), "geske_compound gives a value", [&](double zero) {
                          t.expect(close(zero, inner, 1e-9), "strike1=0 compound == underlying call");
                      });
                      // A tiny first premium is still close to the underlying call (exercises the
                      // bivariate-normal path and the critical-price root).
                      t.with(geske_compound(spec, 0.01, 100.0, 0.5), "geske_compound gives a value", [&](double tiny) {
                          t.expect(close(tiny, inner, 0.3), "tiny strike1 ~ underlying call");
                      });
                      // A meaningful first premium is worth strictly less than the underlying call.
                      t.with(geske_compound(spec, 5.0, 100.0, 0.5), "geske_compound gives a value", [&](double comp) {
                          t.expect(comp > 0.0 && comp < inner, "compound in (0, underlying call)");
                      });
                  });
              })
        .test("floating-strike lookback dominates the vanilla",
              [](TestContext& t) {
                  const auto call = atm();
                  const auto put = atm().with_type(OptionType::put);
                  t.with(zip_results(black_scholes_price(call), black_scholes_price(put), lookback_price(call)), "black_scholes_price and lookback_price give values", [&](const auto& made) {  // fresh: min = spot
                      const auto& [bc, bp, lc] = made;
                      t.with(lookback_price(put), "lookback_price gives a value", [&](double lp) {  // fresh: max = spot
                          t.expect(lc >= bc - 1e-9, "lookback call >= vanilla call");
                          t.expect(lp >= bp - 1e-9, "lookback put >= vanilla put");
                      });
                      t.expect(std::isfinite(lc) && lc > 0.0, "lookback call finite & positive");
                  });
              })
        .test("simple chooser sits between max(call,put) and the straddle",
              [](TestContext& t) {
                  const auto call = atm();
                  const auto put = atm().with_type(OptionType::put);
                  t.with(zip_results(black_scholes_price(call), black_scholes_price(put), chooser_price(call, 0.5)), "black_scholes_price and chooser_price give values", [&](const auto& made) {
                      const auto& [c, p, ch] = made;
                      t.expect(ch >= std::max(c, p) - 1e-9, "chooser >= max(call, put)");
                      t.expect(ch <= c + p + 1e-9, "chooser <= straddle (call + put)");
                      // Choosing later (t1 -> T2) is worth more (approaches the straddle).
                      t.with(chooser_price(call, 0.99), "chooser_price gives a value", [&](double ch_late) {
                          t.expect(ch_late >= ch - 1e-9, "later choice is worth at least as much");
                      });
                  });
              })
        .test("basket Monte Carlo: single asset matches Black-Scholes; reproducible",
              [](TestContext& t) {
                  t.with(black_scholes_price(atm()), "black_scholes_price gives a value", [&](double bs) {
                      const std::array<BasketAsset, 1> one{
                          BasketAsset{100.0, 0.2, 0.0, 1.0}};
                      const std::array<double, 1> corr{1.0};
                      t.with(basket_mc(one, corr, 100.0, 0.05, 1.0, OptionType::call,
                                                200000, 20260718), "basket_mc gives a value", [&](const auto& mc) {
                          t.expect(std::abs(mc.price - bs) < 4.0 * mc.std_error + 1e-6,
                                   "one-asset basket call within 4 std errors of BS");
                          // Bit-reproducible under a fixed seed.
                          t.with(basket_mc(one, corr, 100.0, 0.05, 1.0, OptionType::call,
                                                     200000, 20260718), "basket_mc gives a value", [&](const auto& mc2) {
                              t.expect(mc.price == mc2.price, "basket MC is bit-reproducible");
                          });
                      });
                  });
                  // A non-positive-definite correlation is rejected.
                  const std::array<BasketAsset, 2> two{
                      BasketAsset{100.0, 0.2, 0.0, 0.5}, BasketAsset{100.0, 0.3, 0.0, 0.5}};
                  const std::array<double, 4> bad{1.0, 1.5, 1.5, 1.0};  // |rho|>1: not PD
                  t.expect(!basket_mc(two, bad, 100.0, 0.05, 1.0, OptionType::call, 1000, 7)
                                .has_value(),
                           "non-PD correlation -> error");
                  // A well-formed two-asset basket prices positively.
                  const std::array<double, 4> good{1.0, 0.5, 0.5, 1.0};
                  t.with(basket_mc(two, good, 100.0, 0.05, 1.0, OptionType::call,
                                             50000, 99), "basket_mc gives a value", [&](const auto& mcb) {
                      t.expect(mcb.price > 0.0 && std::isfinite(mcb.price), "two-asset basket positive");
                  });
              })
        .test("an argument that is not a finite number is refused",
              [](TestContext& t) {
                  for (const double bad : {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
                      const std::array specs{atm().with_spot(bad), atm().with_strike(bad), atm().with_rate(bad), atm().with_dividend(bad),
                                             atm().with_volatility(bad), atm().with_expiry(bad)};
                      for (std::size_t i = 0; i < specs.size(); ++i) {
                          const OptionSpec& s = specs.at(i);
                          const auto refused = [&](const nimblecas::Result<double>& r, std::string_view what) {
                              t.expect(r == std::unexpected(nimblecas::MathError::domain_error), std::format("{}, field {}, {}", what, i, bad));
                          };
                          refused(crr_binomial(s, 10, Exercise::american), "crr_binomial");
                          refused(barrier_analytic(s, 90.0, Barrier::down, false), "barrier_analytic");
                          refused(fd_pde_price(s, 20, 5, Exercise::european), "fd_pde_price");
                          refused(chooser_price(s, 0.5), "chooser_price");
                          if (i != 1) { refused(lookback_price(s), "lookback_price"); refused(geske_compound(s, 5.0, 100.0, 0.5), "geske_compound"); }
                      }
                      t.expect(margrabe_exchange(bad, 90.0, 0.0, 0.0, 0.2, 0.3, 0.5, 1.0) == std::unexpected(nimblecas::MathError::domain_error), "margrabe_exchange");
                      t.expect(kirk_spread(100.0, 90.0, bad, 0.05, 0.0, 0.0, 0.2, 0.3, 0.5, 1.0) == std::unexpected(nimblecas::MathError::domain_error), "kirk_spread");
                  }
              })
        .test("bivariate normal and compound options near full correlation",
              [](TestContext& t) {
                  // The integral of n(x) N((b - rho x)/sqrt(1 - rho^2)) up to a, with mpmath at 30 digits, for
                  // the doubles that the arguments are: 1e-8 in 1 - rho counts.
                  t.expect(close(bivariate_normal_cdf(0.5, 0.3, 0.5), 0.499488100819142215, 3e-15), "0.5");
                  t.expect(close(bivariate_normal_cdf(0.3, -0.2, -0.95), 0.0706886473336829323, 3e-15), "-0.95");
                  t.expect(close(bivariate_normal_cdf(1.0, 1.2, 0.9999), 0.841344746068542949, 3e-15), "0.9999");
                  t.expect(close(bivariate_normal_cdf(1.0, 1.0001, 0.99999999), 0.841339915576785541, 3e-15), "0.99999999");
                  t.expect(std::isnan(bivariate_normal_cdf(1.0, 1.0, 1.5)), "no correlation");
                  // The mean over the price at the first date of max(call - premium, 0), with mpmath too.
                  t.expect_that(geske_compound(atm(), 5.0, 100.0, 0.5), [](double v) { return close(v, 6.54741928876757779, 1e-11); }, "half way");
                  t.expect_that(geske_compound(atm(), 2.0, 100.0, 0.9999), [](double v) { return close(v, 9.42297351437071392, 1e-10); }, "just before expiry");
              })
        .test("cash at a knock-out when the rate is very negative",
              [](TestContext& t) {
                  // The mean of exp(-r t) over the first time t at the barrier, with mpmath in t itself.
                  const auto cash = [&](const OptionSpec& s, double barrier, Barrier side) {
                      return zip_results(barrier_analytic(s, barrier, side, false, 1.0), barrier_analytic(s, barrier, side, false)).transform([](const auto& two) {
                          return std::get<0>(two) - std::get<1>(two);
                      });
                  };
                  t.expect_that(cash(atm().with_rate(-0.1).with_dividend(-0.08), 90.0, Barrier::down), [](double v) { return close(v, 0.682947975520111232, 1e-12); }, "down");
                  t.expect_that(cash(atm().with_rate(-0.2).with_dividend(-0.18).with_expiry(2.0), 120.0, Barrier::up),
                                [](double v) { return close(v, 0.499810502239791846, 1e-12); }, "up");
              })
        .test("lookbacks without a cost of carry",
              [](TestContext& t) {
                  // From the chance that the price passes each level, integrated over the levels with mpmath.
                  const auto still = atm().with_dividend(0.05);
                  t.expect_that(lookback_price(still), [](double v) { return close(v, 14.2534824092038364, 1e-9); }, "call");
                  t.expect_that(lookback_price(still.with_type(OptionType::put)), [](double v) { return close(v, 16.1559412582052644, 1e-9); }, "put");
                  const auto wide = still.with_volatility(0.3).with_expiry(2.0);
                  t.expect_that(lookback_price(wide, 90.0), [](double v) { return close(v, 27.4730176531677373, 1e-9); }, "call with a lower price behind it");
                  t.expect_that(lookback_price(wide.with_dividend(0.0500001).with_type(OptionType::put), 115.0),
                                [](double v) { return close(v, 37.1600165472081125, 1e-9); }, "a carry of -1e-7");
              })
        .test("basket_mc takes nothing but a correlation matrix",
              [](TestContext& t) {
                  const std::array<BasketAsset, 2> two{BasketAsset{}, BasketAsset{}};
                  const auto run = [&](const std::array<double, 4>& c) { return basket_mc(two, c, 200.0, 0.05, 1.0, OptionType::call, 100, 7); };
                  t.expect(run({1.0, 0.5, 0.4, 1.0}) == std::unexpected(nimblecas::MathError::domain_error), "not symmetric");
                  t.expect(run({2.0, 0.5, 0.5, 1.0}) == std::unexpected(nimblecas::MathError::domain_error), "a variance of 2");
                  t.expect(run({1.0, 0.5, 0.5, 1.0}).has_value(), "a correlation");
              })
        .test("finite differences for an American put at a negative rate",
              [](TestContext& t) {
                  // The strike paid later is worth more, so nobody exercises early: the European price, also
                  // between the first two nodes, where the value at 0 counts.
                  const auto put = atm().with_type(OptionType::put).with_rate(-0.1).with_expiry(2.0).with_volatility(0.3);
                  for (const double spot : {0.5, 100.0}) {
                      const auto spec = put.with_spot(spot);
                      t.expect_that(zip_results(fd_pde_price(spec, 800, 200, Exercise::american), black_scholes_price(spec)),
                                    [](const auto& both) { return close(std::get<0>(both), std::get<1>(both), 0.03); }, std::format("spot {}", spot));
                  }
              })
        .test("adversarial inputs are refused on the railway, never a NaN/inf value",
              [](TestContext& t) {
                  // Extreme-parameter overflow must surface as an error, not a NaN price that
                  // slips through std::max (NaN < 0 is false). Regression for the honesty audit.
                  const auto tiny_vol_up = atm().with_volatility(0.001);
                  const auto ba = barrier_analytic(tiny_vol_up, 150.0, Barrier::up, false);
                  t.expect(ba.transform([](double x) { return std::isfinite(x); }).value_or(true),
                           "barrier_analytic: extreme params -> error or finite, never NaN");

                  const auto lb_spec = atm().with_volatility(0.01).with_rate(0.0).with_dividend(0.05);
                  const auto lb = lookback_price(lb_spec, 50.0);
                  t.expect(lb.transform([](double x) { return std::isfinite(x); }).value_or(true),
                           "lookback_price: small vol/adverse carry -> error or finite");

                  const auto huge_vol = atm().with_volatility(1000.0);
                  const auto cr = crr_binomial(huge_vol, 1, Exercise::european);
                  t.expect(cr.transform([](double x) { return std::isfinite(x); }).value_or(true),
                           "crr_binomial: overflowing up-factor -> error, never NaN");
                  const auto fd = fd_pde_price(huge_vol, 100, 100, Exercise::european);
                  t.expect(fd.transform([](double x) { return std::isfinite(x); }).value_or(true),
                           "fd_pde_price: overflowing grid ceiling -> error, never NaN");

                  // A non-finite correlation entry must be rejected before the Cholesky pivot.
                  std::array<BasketAsset, 1> one{BasketAsset{}};
                  const std::array<double, 1> nan_corr{std::numeric_limits<double>::quiet_NaN()};
                  t.expect(!basket_mc(one, nan_corr, 100.0, 0.05, 1.0, OptionType::call, 100, 7)
                                .has_value(),
                           "basket_mc: NaN correlation -> domain_error, never a NaN McResult");
              })
        .run();
}
