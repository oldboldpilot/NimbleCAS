// Tests for nimblecas.yieldcurve: the zero-curve / term-structure toolkit.
// @author Olumuyiwa Oluwasanmi
//
// Every oracle here is either hand-computed or self-consistent:
//   * a flat 5% continuous curve has DF(t)=exp(-0.05 t) and forward == 5% everywhere;
//   * zero2disc . disc2zero and zero2fwd . fwd2zero are the identity;
//   * par2zero . zero2par is the identity (plus a hand par-yield value);
//   * bootstrapping a set of bonds then re-pricing them reproduces the input prices;
//   * a Nelson-Siegel fit of points sampled FROM a known NS curve recovers those betas;
//   * a Hull-White lattice calibrated to a curve reprices that curve's discount factors.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.finance;
import nimblecas.finance.date;
import nimblecas.yieldcurve;
import nimblecas.testing;

using nimblecas::MathError;
using namespace nimblecas::yieldcurve;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::Result;
using nimblecas::zip_results;

namespace {

[[nodiscard]] auto close(const Result<double>& a, double b, double tol = 1e-9) -> bool {
    return a.transform([&](double value) { return std::abs(value - b) < tol; }).value_or(false);
}

// A flat continuously-compounded 5% curve on a wide grid.
[[nodiscard]] auto flat5() -> Result<Curve> {
    return Curve::create({0.25, 1.0, 2.0, 3.0, 4.0, 5.0}, {0.05, 0.05, 0.05, 0.05, 0.05, 0.05},
                         Interp::linear_zero, Compounding::continuous)
        ;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.yieldcurve")
        .test("flat continuous curve: DF=exp(-0.05 t), zero=5%, forward=5%",
              [](TestContext& t) {
                  t.with(flat5(), "flat5 gives a value", [&](const Curve& c) {
                      t.expect(close(c.discount_factor(1.0), std::exp(-0.05)),
                               "DF(1) == exp(-0.05)");
                      t.expect(close(c.discount_factor(2.5), std::exp(-0.05 * 2.5)),
                               "DF(2.5) == exp(-0.125)");
                      t.expect(close(c.zero_rate(1.5), 0.05), "zero(1.5) == 5%");
                      t.expect(close(c.zero_rate(3.7), 0.05), "zero(3.7) == 5%");
                      t.expect(close(c.forward_rate(1.0, 2.0), 0.05), "fwd(1,2) == 5%");
                      t.expect(close(c.forward_rate(0.5, 4.0), 0.05), "fwd(0.5,4) == 5%");
                      // Out of range and degenerate inputs are honest errors, not extrapolations.
                      t.expect(!c.discount_factor(0.1).has_value() &&
                                   c.discount_factor(0.1) == std::unexpected(MathError::domain_error),
                               "DF below first pillar -> domain_error");
                      t.expect(!c.discount_factor(6.0).has_value(), "DF beyond last pillar -> error");
                      t.expect(!c.forward_rate(2.0, 1.0).has_value(), "fwd with t2<=t1 -> error");
                  });
                  t.expect(!Curve::create({}, {}, Interp::linear_zero, Compounding::continuous)
                                .has_value(),
                           "empty curve -> error");
                  t.expect(!Curve::create({1.0, 1.0}, {0.03, 0.04}, Interp::linear_zero,
                                          Compounding::continuous)
                                .has_value(),
                           "non-increasing times -> error");
              })
        .test("point conversions and zero2disc . disc2zero identity",
              [](TestContext& t) {
                  // Hand values under each compounding at t == 1.
                  t.expect(close(discount_from_zero(0.05, 1.0, Compounding::annual),
                                 1.0 / 1.05, 1e-12),
                           "annual DF(5%,1) == 1/1.05");
                  t.expect(close(discount_from_zero(0.06, 1.0, Compounding::semiannual),
                                 1.0 / (1.03 * 1.03), 1e-12),
                           "semiannual DF(6%,1) == 1/1.03^2");
                  t.expect(close(discount_from_zero(0.08, 1.0, Compounding::k_per_year, 4),
                                 1.0 / std::pow(1.02, 4.0), 1e-12),
                           "quarterly DF(8%,1) == 1/1.02^4");
                  t.expect(close(discount_from_zero(0.05, 0.0, Compounding::continuous), 1.0),
                           "DF at t=0 == 1");
                  // Round trip zero -> disc -> zero on an arbitrary grid.
                  const std::vector<double> times{0.5, 1.0, 2.0, 5.0, 10.0};
                  const std::vector<double> zeros{0.02, 0.025, 0.03, 0.035, 0.04};
                  auto disc = zero2disc(times, zeros, Compounding::semiannual, 2);
                  t.expect(disc.has_value(), "zero2disc ok");
                  t.with(disc, "disc has a value", [&](const auto& value) {
                      auto back = disc2zero(times, value, Compounding::semiannual, 2);
                      t.with(back, "disc2zero ok", [&](const auto& again) {
                          bool id = true;
                          for (std::size_t i = 0; i < zeros.size(); ++i) {
                              id = id && close(again[i], zeros[i], 1e-10);
                          }
                          t.expect(id, "disc2zero . zero2disc == identity");
                      });
                  });
              })
        .test("zero2fwd . fwd2zero identity, and flat forward == zero",
              [](TestContext& t) {
                  const std::vector<double> times{1.0, 2.0, 3.0, 4.0};
                  const std::vector<double> zeros{0.03, 0.035, 0.04, 0.045};
                  auto fwd = zero2fwd(times, zeros, Compounding::continuous);
                  t.expect(fwd.has_value(), "zero2fwd ok");
                  t.with(fwd, "fwd has a value", [&](const auto& value) {
                      auto back = fwd2zero(times, value, Compounding::continuous);
                      t.with(back, "fwd2zero ok", [&](const auto& again) {
                          bool id = true;
                          for (std::size_t i = 0; i < zeros.size(); ++i) {
                              id = id && close(again[i], zeros[i], 1e-10);
                          }
                          t.expect(id, "fwd2zero . zero2fwd == identity");
                      });
                  });
                  // Flat continuous curve: every interval forward equals the flat zero.
                  const std::vector<double> flat{0.05, 0.05, 0.05, 0.05};
                  t.with(zero2fwd(times, flat, Compounding::continuous), "zero2fwd gives a value", [&](const auto& ff) {
                      bool allflat = true;
                      for (const double f : ff) { allflat = allflat && close(f, 0.05, 1e-10); }
                      t.expect(allflat, "flat curve forwards all == 5%");
                  });
              })
        .test("bootstrap zbtprice reproduces input bond prices",
              [](TestContext& t) {
                  // Instruments on a half-year grid so all coupon dates fall on pillar times.
                  const std::vector<CouponBond> bonds{
                      {0.5, 0.00, 2, 100.0},  // 6-month bill
                      {1.0, 0.04, 2, 100.0},  // 1y, 4% semiannual
                      {1.5, 0.04, 2, 100.0},  // 1.5y
                      {2.0, 0.05, 2, 100.0},  // 2y, 5% semiannual
                  };
                  const std::vector<double> prices{98.0, 99.37, 98.73, 99.4125};
                  auto curve = zbtprice(bonds, prices, Compounding::continuous);
                  t.expect(curve.has_value(), "zbtprice bootstraps");
                  // Re-price each bond on the bootstrapped curve; must match the inputs.
                  t.with(curve, "curve has a value", [&](const Curve& cv) {
                      const auto reprice = [&](const CouponBond& b) -> double {
                          const double f = static_cast<double>(b.frequency);
                          const int np = static_cast<int>(std::llround(b.maturity * f));
                          double price = 0.0;
                          if (b.coupon_rate == 0.0) {
                              return b.face * cv.discount_factor(b.maturity).value_or(std::nan(""));
                          }
                          const double coupon = b.face * b.coupon_rate / f;
                          for (int k = 1; k <= np; ++k) {
                              const double tk = b.maturity - static_cast<double>(np - k) / f;
                              price += (coupon + (k == np ? b.face : 0.0)) *
                                       cv.discount_factor(tk).value_or(std::nan(""));
                          }
                          return price;
                      };
                      bool ok = true;
                      for (std::size_t i = 0; i < bonds.size(); ++i) {
                          ok = ok && close(reprice(bonds[i]), prices[i], 1e-6);
                      }
                      t.expect(ok, "re-priced bonds == input prices");
                      // Discount factors strictly decrease across the bootstrapped pillars.
                      const auto df = cv.pillar_times();
                      bool mono = true;
                      double prev = 1.0;
                      for (const double tt : df) {
                          t.with(cv.discount_factor(tt), "discount_factor gives a value", [&](double d) {
                              mono = mono && (d < prev) && (d > 0.0);
                              prev = d;
                          });
                      }
                      t.expect(mono, "bootstrapped discount factors decrease in (0,1)");
                  });
              })
        .test("bootstrap zbtyield from zero-coupon yields",
              [](TestContext& t) {
                  // Pure discount bills: DF(m) = (1+y)^-m, so the recovered curve DF must match.
                  const std::vector<CouponBond> bonds{
                      {1.0, 0.0, 1, 100.0}, {2.0, 0.0, 1, 100.0}, {3.0, 0.0, 1, 100.0}};
                  const std::vector<double> yields{0.03, 0.035, 0.04};
                  auto curve = zbtyield(bonds, yields, Compounding::continuous);
                  t.expect(curve.has_value(), "zbtyield bootstraps");
                  t.with(curve, "curve has a value", [&](const Curve& cv) {
                      bool ok = true;
                      for (std::size_t i = 0; i < bonds.size(); ++i) {
                          const double expected = std::pow(1.0 + yields[i], -bonds[i].maturity);
                          ok = ok && close(cv.discount_factor(bonds[i].maturity), expected, 1e-9);
                      }
                      t.expect(ok, "zbtyield DF == (1+y)^-m for bills");
                  });
              })
        .test("par2zero . zero2par identity and hand par value",
              [](TestContext& t) {
                  // Single-pillar hand check: par yield == exp(z)-1 for annual coupons at t=1.
                  auto par1 = zero2par(std::vector<double>{1.0}, std::vector<double>{0.05},
                                       Compounding::continuous, 1, 1);
                  t.expect_that(par1, [&](const auto& value) { return close(value[0], std::exp(0.05) - 1.0, 1e-12); }, "par(1y, z=5%) == exp(0.05)-1");
                  // Round trip zeros -> par -> zeros on an annual grid.
                  const std::vector<double> times{1.0, 2.0, 3.0, 4.0};
                  const std::vector<double> zeros{0.03, 0.035, 0.04, 0.042};
                  auto par = zero2par(times, zeros, Compounding::continuous, 1, 1);
                  t.expect(par.has_value(), "zero2par ok");
                  t.with(par, "par has a value", [&](const auto& value) {
                      auto back = par2zero(times, value, Compounding::continuous, 1, 1);
                      t.with(back, "par2zero ok", [&](const auto& again) {
                          bool id = true;
                          for (std::size_t i = 0; i < zeros.size(); ++i) {
                              id = id && close(again[i], zeros[i], 1e-9);
                          }
                          t.expect(id, "par2zero . zero2par == identity");
                      });
                  });
              })
        .test("Nelson-Siegel fit recovers betas of a sampled NS curve",
              [](TestContext& t) {
                  const NelsonSiegel truth{0.05, -0.02, 0.03, 1.5};
                  // t -> 0 limit is beta0 + beta1.
                  t.expect(close(truth.zero_rate(0.0), 0.05 - 0.02, 1e-12),
                           "NS(0) == beta0 + beta1");
                  const std::vector<double> times{0.25, 0.5, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0};
                  std::vector<double> zeros;
                  zeros.reserve(times.size());
                  for (const double tt : times) {
                      t.with(truth.zero_rate(tt), "zero_rate gives a value", [&](const auto& value) {
                          zeros.push_back(value);
                      });
                  }
                  auto fit = fit_nelson_siegel(times, zeros);
                  t.expect(fit.has_value(), "NS fit converges");
                  t.with(fit, "fit has a value", [&](const NelsonSiegel& f) {
                      t.expect(close(f.beta0, 0.05, 5e-3) && close(f.beta1, -0.02, 5e-3) &&
                                   close(f.beta2, 0.03, 5e-3) && close(f.tau, 1.5, 5e-2),
                               "recovered betas ~ truth");
                      // Reproduction of the sampled zeros is tight.
                      bool repro = true;
                      for (std::size_t i = 0; i < times.size(); ++i) {
                          repro = repro && close(f.zero_rate(times[i]), zeros[i], 1e-3);
                      }
                      t.expect(repro, "NS fit reproduces sampled zeros");
                  });
                  // Too few points is a domain error (4 params).
                  t.expect(!fit_nelson_siegel(std::vector<double>{1.0, 2.0},
                                              std::vector<double>{0.03, 0.04})
                                .has_value(),
                           "NS with <4 points -> error");
              })
        .test("Svensson fit reproduces a sampled Svensson curve",
              [](TestContext& t) {
                  const Svensson truth{0.04, -0.02, 0.02, 0.01, 1.0, 5.0};
                  const std::vector<double> times{0.25, 0.5, 1.0, 2.0, 3.0,
                                                  5.0,  7.0, 10.0, 15.0, 20.0};
                  std::vector<double> zeros;
                  zeros.reserve(times.size());
                  for (const double tt : times) {
                      t.with(truth.zero_rate(tt), "zero_rate gives a value", [&](const auto& value) {
                          zeros.push_back(value);
                      });
                  }
                  auto fit = fit_svensson(times, zeros);
                  t.expect(fit.has_value(), "Svensson fit converges");
                  t.with(fit, "fit has a value", [&](const Svensson& f) {
                      bool repro = true;
                      for (std::size_t i = 0; i < times.size(); ++i) {
                          repro = repro && close(f.zero_rate(times[i]), zeros[i], 1e-2);
                      }
                      t.expect(repro, "Svensson fit reproduces sampled zeros (betas non-unique)");
                  });
              })
        .test("interpolation modes and Hull-White lattice reprices the curve",
              [](TestContext& t) {
                  // Linear-on-zero vs log-linear-on-DF at an interior point.
                  t.with(Curve::create({1.0, 2.0}, {0.03, 0.05}, Interp::linear_zero,
                                          Compounding::continuous), "create gives a value", [&](const auto& lz) {
                      t.expect(close(lz.zero_rate(1.5), 0.04, 1e-9), "linear zero(1.5)==4%");
                      t.expect(close(lz.discount_factor(1.5), std::exp(-0.04 * 1.5), 1e-9),
                               "linear DF(1.5)==exp(-0.06)");
                  });
                  t.with(Curve::create({1.0, 2.0}, {0.03, 0.05}, Interp::loglinear_df,
                                          Compounding::continuous), "create gives a value", [&](const auto& ld) {
                      // ln DF at pillars are -0.03 and -0.10; midpoint is -0.065.
                      t.expect(close(ld.discount_factor(1.5), std::exp(-0.065), 1e-9),
                               "loglinear DF(1.5)==exp(-0.065)");
                      // Pillars are reproduced exactly under both modes.
                      t.expect(close(ld.discount_factor(2.0), std::exp(-0.10), 1e-9),
                               "loglinear DF(2) exact at pillar");
                  });

                  // Hull-White calibrated to the flat 5% curve reprices its discount factors.
                  t.with(flat5(), "flat5 gives a value", [&](const Curve& c) {
                      auto lat = build_hull_white(c, 0.1, 0.01, 0.5, 8);
                      t.expect(lat.has_value(), "Hull-White builds");
                      t.with(lat, "lat has a value", [&](const HullWhiteLattice& hw) {
                          bool ok = true;
                          for (const int i : {1, 2, 4, 6, 8}) {
                              const double tT = static_cast<double>(i) * 0.5;
                              ok = ok && close(hw.discount(tT), std::exp(-0.05 * tT), 1e-7);
                          }
                          t.expect(ok, "lattice discount == curve DF (reprice by construction)");
                          // A dated cashflow priced on the lattice matches manual discounting.
                          const std::vector<double> ct{1.0, 2.0};
                          const std::vector<double> ca{3.0, 103.0};
                          const double expected =
                              3.0 * std::exp(-0.05) + 103.0 * std::exp(-0.10);
                          t.expect(close(hw.bond_price(ct, ca), expected, 1e-6),
                                   "lattice bond_price matches manual discount");
                          // Degenerate parameters are honest errors.
                          t.expect(!build_hull_white(c, 0.0, 0.01, 0.5, 8).has_value(),
                                   "a==0 -> error");
                          t.expect(!hw.discount(0.3).has_value(), "off-node maturity -> error");
                      });
                  });
              })
        .test("callable-bond pricing and option-adjusted spread",
              [](TestContext& t) {
                  // A 5-year 6% annual bond on the flat 5% curve trades at a premium (~103.77),
                  // so a par call is in the money and the issuer's call is valuable.
                  t.with(flat5(), "flat5 gives a value", [&](const Curve& c) {
                      auto lat = build_hull_white(c, 0.1, 0.01, 0.5, 10);
                      t.expect(lat.has_value(), "Hull-White (10 steps) builds");
                      t.with(lat, "lat has a value", [&](const HullWhiteLattice& hw) {
                          const std::vector<double> ct{1.0, 2.0, 3.0, 4.0, 5.0};
                          const std::vector<double> ca{6.0, 6.0, 6.0, 6.0, 106.0};
                          t.with(hw.bond_price(ct, ca), "bond_price gives a value", [&](double straight) {
                              // (1) No call schedule reproduces the straight-bond price at oas=0.
                              const std::vector<double> none{};
                              t.with(hw.callable_bond_price(ct, ca, none, none, 0.0), "callable_bond_price gives a value", [&](double no_call) {
                                  t.expect(close(no_call, straight, 1e-9),
                                           "callable(no calls, oas=0) == straight bond_price");
                              });

                              // (2) A par call from years 2-4 caps the premium: callable < straight, > 0.
                              const std::vector<double> cxt{2.0, 3.0, 4.0};
                              const std::vector<double> par{100.0, 100.0, 100.0};
                              t.with(hw.callable_bond_price(ct, ca, cxt, par, 0.0), "callable_bond_price gives a value", [&](double callable) {
                                  t.expect(callable > 0.0 && callable < straight - 0.5,
                                           "callable (par call) is materially below the straight bond");

                                  // (3) A deeply out-of-the-money call (price 200) is never exercised.
                                  const std::vector<double> deep{200.0, 200.0, 200.0};
                                  t.with(hw.callable_bond_price(ct, ca, cxt, deep, 0.0), "callable_bond_price gives a value", [&](double otm) {
                                      t.expect(close(otm, straight, 1e-9),
                                               "unreachable call price -> callable == straight");
                                  });

                                  // (4) OAS round-trips: the spread that reprices the oas=0 model price is ~0.
                                  t.with(callable_bond_oas(hw, ct, ca, cxt, par, callable), "callable_bond_oas gives a value", [&](double oas0) {
                                      t.expect(std::abs(oas0) < 1e-7, "OAS of the model price is ~0");

                                      // (5) A cheaper market price implies a strictly positive (wider) OAS, and OAS
                                      //     is monotone: lower price -> higher spread.
                                      t.with(callable_bond_oas(hw, ct, ca, cxt, par, callable * 0.97), "callable_bond_oas gives a value", [&](double oas_cheap) {
                                          t.expect(oas_cheap > oas0, "a cheaper bond has a wider OAS");
                                          t.expect(close(hw.callable_bond_price(ct, ca, cxt, par, oas_cheap),
                                                         callable * 0.97, 1e-6),
                                                   "the solved OAS reprices the cheaper market price");
                                      });
                                  });
                              });

                              // (6) Honest errors: mismatched schedule, off-node time, unreachable price.
                              t.expect(hw.callable_bond_price(ct, ca, cxt, par, 0.0).has_value(),
                                       "well-formed callable prices");
                              const std::vector<double> bad_len{2.0};
                              t.expect(!hw.callable_bond_price(ct, ca, bad_len, par, 0.0).has_value(),
                                       "call_times/call_prices length mismatch -> error");
                              const std::vector<double> off{2.3};
                              const std::vector<double> offp{100.0};
                              t.expect(!hw.callable_bond_price(ct, ca, off, offp, 0.0).has_value(),
                                       "off-node call time -> error");
                              t.expect(!callable_bond_oas(hw, ct, ca, cxt, par, 1.0e6).has_value(),
                                       "unreachable market price -> not_converged");
                              // A negative cashflow would break monotonicity in oas -> rejected.
                              const std::vector<double> neg{6.0, 6.0, 6.0, 6.0, -106.0};
                              t.expect(!hw.callable_bond_price(ct, neg, none, none, 0.0).has_value(),
                                       "negative cashflow -> error (monotonicity precondition)");
                          });
                          // Two call prices on the same node is an order-ambiguous schedule -> rejected.
                          const std::vector<double> dup_t{2.0, 2.0};
                          const std::vector<double> dup_p{100.0, 90.0};
                          t.expect(!hw.callable_bond_price(ct, ca, dup_t, dup_p, 0.0).has_value(),
                                   "duplicate call node -> error");
                      });
                  });
              })
        .test("calendar bridge reuses finance Date/DayCount",
              [](TestContext& t) {
                  using nimblecas::finance::Date;
                  using nimblecas::finance::DayCount;
                  t.with(Date::of(2020, 1, 1), "of gives a value", [&](const Date& settle) {
                      t.with(zip_results(Date::of(2021, 1, 1), Date::of(2022, 1, 1), Date::of(2025, 1, 1)), "of gives a value", [&](const auto& made) {
                          const auto& [first, second, third] = made;
                          const std::vector<Date> pillars{first,
                                                          second,
                                                          third};
                          auto times = times_from_dates(settle, pillars, DayCount::actual_365);
                          t.expect(times.has_value(), "times_from_dates ok");
                          // 2020 is a leap year: 366 days / 365 for the first pillar under actual/365.
                          t.expect_that(times, [&](const auto& value) { return close(value[0], 366.0 / 365.0, 1e-12); }, "first year fraction == 366/365");
                          // Non-increasing / pre-settlement dates are rejected.
                          t.with(Date::of(2019, 1, 1), "of gives a value", [&](const auto& value) {
                              const std::vector<Date> bad{value};
                              t.expect(!times_from_dates(settle, bad, DayCount::actual_365).has_value(),
                                       "pillar before settlement -> error");
                          });
                          // The resulting times build a valid curve.
                          t.with(times, "times has a value", [&](const auto& value) {
                              const auto curve = Curve::create(value, {0.02, 0.025, 0.03},
                                                         Interp::loglinear_df, Compounding::annual);
                              t.expect(curve.has_value(), "curve from dated pillars ok");
                          });
                      });
                  });
              })
        .run();
}
