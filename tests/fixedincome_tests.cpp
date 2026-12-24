// Tests for nimblecas.fixedincome: sensitivities, cashflow schedules, coupon-date functions,
// odd-period pricing, maturity-paying securities, z-spread, yield adapters, FRNs, amortization.
// @author Olumuyiwa Oluwasanmi
//
// ORACLES. Each group pins a hand-checked invariant: a par bond prices at 100 and its DV01 ≈
// modified_duration * price * 1e-4; coup_days for a semiannual 30/360 bond == 180 and the
// before/after day counts sum to it; ODDFPRICE/ODDLPRICE with a REGULAR stub reproduce
// finance::bond_price on a 30/360 basis; z-spread against the bond's own flat curve is ~0; the
// key-rate durations sum to the effective duration; the amortization principal sums to the loan
// and the closing balance is exactly zero; a par floater values to par.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.finance;
import nimblecas.finance.date;
import nimblecas.fixedincome;
import nimblecas.testing;

using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::Result;
using nimblecas::zip_results;
namespace fin = nimblecas::finance;
namespace fi = nimblecas::fixedincome;

namespace {

[[nodiscard]] auto D(int y, int m, int d) -> Result<fin::Date> { return fin::Date::of(y, m, d); }
[[nodiscard]] auto close(double a, double b, double tol = 1e-7) -> bool { return std::abs(a - b) < tol; }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.fixedincome")
        .test("par bond, DV01/PV01 and effective duration match modified duration",
              [](TestContext& t) {
                  t.with(zip_results(D(2020, 1, 1), D(2030, 1, 1)), "D gives a value", [&](const auto& made) {
                      const auto& [s, m] = made;
                      const double c = 0.05;
                      // Par bond: coupon == yield priced on a coupon date == 100.
                      const auto price_r = fin::bond_price(s, m, c, c, 100.0, 2, fin::DayCount::thirty_360);
                      t.expect(price_r.has_value(), "price has a value");
                      if (!price_r) { return; }
                      const auto price = *price_r;
                      t.expect(close(price, 100.0, 1e-9), "par bond prices at 100");
                      const auto mdur_r = fin::bond_mduration(s, m, c, c, 2, fin::DayCount::thirty_360);
                      t.expect(mdur_r.has_value(), "mdur has a value");
                      if (!mdur_r) { return; }
                      const auto mdur = *mdur_r;
                      const auto dv_r = fi::dv01(s, m, c, c, 100.0, 2, fin::DayCount::thirty_360);
                      t.expect(dv_r.has_value(), "dv has a value");
                      if (!dv_r) { return; }
                      const auto dv = *dv_r;
                      const auto pv_r = fi::pv01(s, m, c, c, 100.0, 2, fin::DayCount::thirty_360);
                      t.expect(pv_r.has_value(), "pv has a value");
                      if (!pv_r) { return; }
                      const auto pv = *pv_r;
                      // DV01/PV01 ≈ modified_duration * price * 1e-4.
                      t.expect(close(dv, mdur * price * 1e-4, 5e-4), "DV01 ~ mdur*price*1e-4");
                      t.expect(close(pv, mdur * price * 1e-4, 5e-4), "PV01 ~ mdur*price*1e-4");
                      t.expect(dv > 0.0, "DV01 positive for an ordinary bond");
                      const auto eff_r = fi::duration_from_price(s, m, c, c, 100.0, 2, fin::DayCount::thirty_360);
                      t.expect(eff_r.has_value(), "eff has a value");
                      if (!eff_r) { return; }
                      const auto eff = *eff_r;
                      t.expect(close(eff, mdur, 1e-3), "effective duration ~ modified duration");
                  });
              })
        .test("cfdates / cfamounts schedule",
              [](TestContext& t) {
                  t.with(zip_results(D(2020, 1, 1), D(2022, 1, 1)), "D gives a value", [&](const auto& made) {
                      const auto& [s, m] = made;
                      const auto dates_r = fi::cfdates(s, m, 2);
                      t.expect(dates_r.has_value(), "dates has a value");
                      if (!dates_r) { return; }
                      const auto dates = *dates_r;
                      t.expect(dates.size() == 4, "semiannual 2y schedule has 4 payment dates");
                      t.expect(fin::coupon_num(s, m, 2) == 4, "matches COUPNUM");
                      t.expect(dates.back() == m, "last payment is at maturity");
                      const auto cf_r = fi::cfamounts(s, m, 0.06, 2, fin::DayCount::thirty_360, 100.0);
                      t.expect(cf_r.has_value(), "cf has a value");
                      if (!cf_r) { return; }
                      const auto cf = *cf_r;
                      t.expect(cf.amounts.size() == 4 && cf.dates.size() == 4, "4 parallel cashflows");
                      t.expect(close(cf.amounts[0], 3.0) && close(cf.amounts[1], 3.0), "regular coupon == 3");
                      t.expect(close(cf.amounts.back(), 103.0), "final = coupon + redemption");
                      double sum = 0.0;
                      for (const double a : cf.amounts) { sum += a; }
                      t.expect(close(sum, 112.0), "total cashflow == 4*3 + 100");
                      // Short first stub: an issue mid-period prorates the first coupon below the regular.
                      t.with(D(2020, 5, 1), "D gives a value", [&](const auto& value) {
                          const auto stub_r = fi::cfamounts(s, m, 0.06, 2, fin::DayCount::thirty_360, 100.0, 100.0,
                                                    value);
                          t.expect(stub_r.has_value(), "stub has a value");
                          if (!stub_r) { return; }
                          const auto stub = *stub_r;
                          t.expect(stub.amounts[0] < 3.0 && stub.amounts[0] > 0.0, "short stub coupon < regular");
                      });
                  });
              })
        .test("coupon-date functions (exact integer days)",
              [](TestContext& t) {
                  t.with(zip_results(D(2020, 3, 15), D(2025, 1, 1)), "D gives a value", [&](const auto& made) {
                      const auto& [s, m] = made;
                      t.expect_that(D(2020, 1, 1), [&](const auto& value) { return fi::coup_pcd(s, m, 2) == value; }, "COUPPCD == 2020-01-01");
                      t.expect_that(D(2020, 7, 1), [&](const auto& value) { return fi::coup_ncd(s, m, 2) == value; }, "COUPNCD == 2020-07-01");
                      const auto bs_r = fi::coup_days_bs(s, m, 2, fin::DayCount::thirty_360);
                      t.expect(bs_r.has_value(), "bs has a value");
                      if (!bs_r) { return; }
                      const auto bs = *bs_r;
                      const auto nc_r = fi::coup_days_nc(s, m, 2, fin::DayCount::thirty_360);
                      t.expect(nc_r.has_value(), "nc has a value");
                      if (!nc_r) { return; }
                      const auto nc = *nc_r;
                      const auto full_r = fi::coup_days(s, m, 2, fin::DayCount::thirty_360);
                      t.expect(full_r.has_value(), "full has a value");
                      if (!full_r) { return; }
                      const auto full = *full_r;
                      t.expect(full == 180, "COUPDAYS 30/360 semiannual == 180");
                      t.expect(bs == 74, "COUPDAYBS == 74");
                      t.expect(nc == 106, "COUPDAYSNC == 106");
                      t.expect(bs + nc == full, "days_bs + days_nc == days");
                      // Actual/365 reports true calendar days for the period around settlement.
                      const auto full_act_r = fi::coup_days(s, m, 2, fin::DayCount::actual_365);
                      t.expect(full_act_r.has_value(), "full_act has a value");
                      if (!full_act_r) { return; }
                      const auto full_act = *full_act_r;
                      t.expect_that(zip_results(D(2020, 7, 1), D(2020, 1, 1)), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return full_act == first.serial - second.serial;
                      }, "COUPDAYS actual == calendar days");
                  });
              })
        .test("ODDFPRICE with a regular first period equals the standard bond price",
              [](TestContext& t) {
                  t.with(zip_results(D(2020, 4, 1), D(2025, 1, 1), D(2020, 1, 1)), "D gives a value", [&](const auto& made) {  // == first_coupon - one period (regular)
                      const auto& [s, m, issue] = made;
                      t.with(D(2020, 7, 1), "D gives a value", [&](const auto& first) {
                          const auto std_price_r = fin::bond_price(s, m, 0.06, 0.05, 100.0, 2, fin::DayCount::thirty_360);
                          t.expect(std_price_r.has_value(), "std_price has a value");
                          if (!std_price_r) { return; }
                          const auto std_price = *std_price_r;
                          const auto oddf_r = fi::odd_first_price(s, m, issue, first, 0.06, 0.05, 100.0, 2,
                                                  fin::DayCount::thirty_360);
                          t.expect(oddf_r.has_value(), "oddf has a value");
                          if (!oddf_r) { return; }
                          const auto oddf = *oddf_r;
                          t.expect(close(oddf, std_price, 1e-6), "ODDFPRICE(regular stub) == bond_price");
                          // Odd (short) first stub round-trips through ODDFYIELD.
                          t.with(D(2020, 3, 1), "D gives a value", [&](const auto& issue2) {  // 4-month short stub to first coupon
                              const auto p_r = fi::odd_first_price(s, m, issue2, first, 0.06, 0.05, 100.0, 2,
                                                                   fin::DayCount::thirty_360);
                              t.expect(p_r.has_value(), "p has a value");
                              if (!p_r) { return; }
                              const auto p = *p_r;
                              const auto y_r = fi::odd_first_yield(s, m, issue2, first, 0.06, p, 100.0, 2,
                                                                   fin::DayCount::thirty_360);
                              t.expect(y_r.has_value(), "y has a value");
                              if (!y_r) { return; }
                              const auto y = *y_r;
                              t.expect(close(y, 0.05, 1e-7), "ODDFYIELD inverts ODDFPRICE");
                          });
                      });
                  });
              })
        .test("ODDLPRICE with a regular last period equals the standard bond price",
              [](TestContext& t) {
                  t.with(zip_results(D(2020, 4, 1), D(2025, 1, 1), D(2024, 7, 1)), "D gives a value", [&](const auto& made) {  // == maturity - one period (regular last)
                      const auto& [s, m, last_int] = made;
                      const auto std_price_r = fin::bond_price(s, m, 0.06, 0.05, 100.0, 2, fin::DayCount::thirty_360);
                      t.expect(std_price_r.has_value(), "std_price has a value");
                      if (!std_price_r) { return; }
                      const auto std_price = *std_price_r;
                      const auto oddl_r = fi::odd_last_price(s, m, last_int, 0.06, 0.05, 100.0, 2,
                                                             fin::DayCount::thirty_360);
                      t.expect(oddl_r.has_value(), "oddl has a value");
                      if (!oddl_r) { return; }
                      const auto oddl = *oddl_r;
                      t.expect(close(oddl, std_price, 1e-6), "ODDLPRICE(regular stub) == bond_price");
                      // Odd (short) last stub round-trips through ODDLYIELD.
                      t.with(zip_results(D(2025, 4, 1), D(2025, 1, 1)), "D gives a value", [&](const auto& made) {  // 3-month final stub
                          const auto& [m2, last2] = made;
                          const auto p_r = fi::odd_last_price(s, m2, last2, 0.06, 0.05, 100.0, 2,
                                                              fin::DayCount::thirty_360);
                          t.expect(p_r.has_value(), "p has a value");
                          if (!p_r) { return; }
                          const auto p = *p_r;
                          const auto y_r = fi::odd_last_yield(s, m2, last2, 0.06, p, 100.0, 2,
                                                              fin::DayCount::thirty_360);
                          t.expect(y_r.has_value(), "y has a value");
                          if (!y_r) { return; }
                          const auto y = *y_r;
                          t.expect(close(y, 0.05, 1e-7), "ODDLYIELD inverts ODDLPRICE");
                      });
                  });
              })
        .test("maturity-paying securities: PRICEMAT / YIELDMAT / ACCRINTM",
              [](TestContext& t) {
                  t.with(zip_results(D(2020, 1, 1), D(2020, 7, 1), D(2021, 1, 1)), "D gives a value", [&](const auto& made) {
                      const auto& [issue, s, m] = made;
                      const auto price_r = fi::price_mat(s, m, issue, 0.05, 0.06, fin::DayCount::thirty_360);
                      t.expect(price_r.has_value(), "price has a value");
                      if (!price_r) { return; }
                      const auto price = *price_r;
                      t.expect(close(price, 99.44174757, 1e-6), "PRICEMAT hand value");
                      const auto y_r = fi::yield_mat(s, m, issue, 0.05, price, fin::DayCount::thirty_360);
                      t.expect(y_r.has_value(), "y has a value");
                      if (!y_r) { return; }
                      const auto y = *y_r;
                      t.expect(close(y, 0.06, 1e-9), "YIELDMAT inverts PRICEMAT");
                      const auto ai_r = fi::accrint_mat(issue, s, 0.05, fin::DayCount::thirty_360);
                      t.expect(ai_r.has_value(), "ai has a value");
                      if (!ai_r) { return; }
                      const auto ai = *ai_r;
                      t.expect(close(ai, 2.5), "ACCRINTM == 100*rate*yearfrac == 2.5");
                  });
              })
        .test("z-spread against the bond's own flat curve is ~0, and key-rate durations sum",
              [](TestContext& t) {
                  const std::array<double, 5> times{1, 2, 3, 4, 5};
                  const std::array<double, 5> amounts{5, 5, 5, 5, 105};
                  const std::function<double(double)> flat = [](double tt) {
                      return std::exp(-0.05 * tt);
                  };
                  double target = 0.0;
                  for (std::size_t i = 0; i < 5; ++i) { target += amounts[i] * flat(times[i]); }
                  const auto s_r = fi::z_spread(times, amounts, flat, target);
                  t.expect(s_r.has_value(), "s has a value");
                  if (!s_r) { return; }
                  const auto s = *s_r;
                  t.expect(close(s, 0.0, 1e-7), "z-spread against own flat curve ~ 0");
                  // A richer (higher) target price implies a negative spread.
                  const auto s2_r = fi::z_spread(times, amounts, flat, target + 2.0);
                  t.expect(s2_r.has_value(), "s2 has a value");
                  if (!s2_r) { return; }
                  const auto s2 = *s2_r;
                  t.expect(s2 < 0.0, "higher price -> negative z-spread");

                  const auto eff_r = fi::effective_duration(times, amounts, flat);
                  t.expect(eff_r.has_value(), "eff has a value");
                  if (!eff_r) { return; }
                  const auto eff = *eff_r;
                  const std::array<double, 5> keys{1, 2, 3, 4, 5};
                  const auto krd_r = fi::key_rate_durations(times, amounts, flat, keys);
                  t.expect(krd_r.has_value(), "krd has a value");
                  if (!krd_r) { return; }
                  const auto krd = *krd_r;
                  t.expect(krd.size() == 5, "one duration per key tenor");
                  double sum = 0.0;
                  for (const double k : krd) { sum += k; }
                  t.expect(close(sum, eff, 1e-6), "sum of key-rate durations == effective duration");
                  // A single key tenor (flat tent) equals the parallel effective duration.
                  const std::array<double, 1> onekey{2.5};
                  const auto one_r = fi::key_rate_durations(times, amounts, flat, onekey);
                  t.expect(one_r.has_value(), "one has a value");
                  if (!one_r) { return; }
                  const auto one = *one_r;
                  t.expect(close(one[0], eff, 1e-6), "single key tenor == effective duration");
              })
        .test("yield-convention adapters round-trip and hit known values",
              [](TestContext& t) {
                  // simple<->compound over t periods.
                  const auto simp_r = fi::compound_to_simple(0.05, 2.0);
                  t.expect(simp_r.has_value(), "simp has a value");
                  if (!simp_r) { return; }
                  const auto simp = *simp_r;
                  t.expect(close(simp, 0.05125), "compound 5% over 2 -> simple 0.05125");
                  t.expect(close(fi::simple_to_compound(simp, 2.0).value_or(std::numeric_limits<double>::quiet_NaN()), 0.05, 1e-12),
                           "simple->compound inverts");
                  // annual<->semiannual nominal.
                  const auto semi_r = fi::annual_to_semiannual_nominal(0.10);
                  t.expect(semi_r.has_value(), "semi has a value");
                  if (!semi_r) { return; }
                  const auto semi = *semi_r;
                  t.expect(close(semi, 0.09761769634, 1e-9), "annual 10% -> semi nominal");
                  t.expect(close(fi::semiannual_to_annual_nominal(semi).value_or(std::numeric_limits<double>::quiet_NaN()), 0.10, 1e-12),
                           "semi->annual inverts");
                  // nominal_convert with equal frequencies is the identity.
                  t.expect(close(fi::nominal_convert(0.08, 2, 2).value_or(std::numeric_limits<double>::quiet_NaN()), 0.08, 1e-12),
                           "nominal_convert(m,m) == identity");
                  t.expect(!fi::nominal_convert(0.05, 0, 2).has_value(), "invalid frequency -> error");
              })
        .test("FRN par floater and level-payment amortization",
              [](TestContext& t) {
                  const std::array<double, 4> acc{0.5, 0.5, 0.5, 0.5};
                  const std::array<double, 4> fwd{0.04, 0.045, 0.05, 0.055};
                  std::array<double, 4> df{};
                  double p = 1.0;
                  for (std::size_t i = 0; i < 4; ++i) {
                      p /= (1.0 + fwd[i] * acc[i]);
                      df[i] = p;
                  }
                  // A par floater (margin 0) discounted off its own forwards values to par.
                  const auto v_r = fi::frn_value(acc, fwd, df, 0.0, 100.0);
                  t.expect(v_r.has_value(), "v has a value");
                  if (!v_r) { return; }
                  const auto v = *v_r;
                  t.expect(close(v, 100.0, 1e-9), "par floater values to notional");
                  const auto vp_r = fi::frn_value(acc, fwd, df, 0.01, 100.0);
                  t.expect(vp_r.has_value(), "vp has a value");
                  if (!vp_r) { return; }
                  const auto vp = *vp_r;
                  t.expect(vp > v, "positive margin raises FRN value");

                  const auto sched_r = fi::amortizing_schedule(10000.0, 0.01, 12);
                  t.expect(sched_r.has_value(), "sched has a value");
                  if (!sched_r) { return; }
                  const auto sched = *sched_r;
                  t.expect(sched.interest.size() == 12, "12 periods");
                  t.expect(close(sched.interest[0], 100.0), "first interest == 10000*1%");
                  double prin_sum = 0.0;
                  for (const double pr : sched.principal) { prin_sum += pr; }
                  t.expect(close(prin_sum, 10000.0, 1e-6), "principal sums to the loan amount");
                  t.expect(sched.balance.back() == 0.0, "final balance is exactly zero");
                  t.expect(sched.balance.front() < 10000.0, "balance decreases");
                  // Zero-rate loan is straight-line principal.
                  const auto zero_r = fi::amortizing_schedule(1200.0, 0.0, 12);
                  t.expect(zero_r.has_value(), "zero has a value");
                  if (!zero_r) { return; }
                  const auto zero = *zero_r;
                  t.expect(close(zero.payment, 100.0) && close(zero.principal[0], 100.0),
                           "zero-rate amortization is straight line");
                  t.expect(!fi::amortizing_schedule(1000.0, 0.05, 200001).has_value(),
                           "DoS-sized period count -> error");
              })
        .test("price_mat rejects a non-positive discount denominator",
              [](TestContext& t) {
                  // A deeply negative yield drives 1 + yield*t_to_maturity <= 0; the old code
                  // returned a large negative "price" as a valid value. It must now be refused.
                  t.with(zip_results(D(2020, 6, 1), D(2021, 1, 1), D(2020, 1, 1)), "D gives a value", [&](const auto& made) {
                      const auto& [s, m, iss] = made;
                      const auto bad = fi::price_mat(s, m, iss, 0.06, -3.0, fin::DayCount::thirty_360);
                      t.expect(!bad.has_value(), "price_mat(den <= 0) -> error, not a negative price");
                      // A normal yield still prices fine.
                      const auto ok = fi::price_mat(s, m, iss, 0.06, 0.05, fin::DayCount::thirty_360);
                      t.expect_that(ok, [&](const auto& value) { return value > 0.0; }, "price_mat(normal yield) prices > 0");
                  });
              })
        .test("a_long_loan_at_a_high_rate_keeps_its_balance",
              [](TestContext& t) {
                  // Halfway through, the balance of an annuity is principal * (1 - v^50) / (1 - v^100)
                  // with v = 1/1.5, which is 1000 to within 2e-6.
                  const auto s = nimblecas::fixedincome::amortizing_schedule(1000.0, 0.5, 100);
                  t.expect(s && std::abs(s->balance.at(49) - 1000.0) < 1e-5, "balance at 50");
                  t.expect(s && s->balance.back() == 0.0, "repaid");
              })
        .test("values_that_are_not_numbers_are_refused",
              [](TestContext& t) {
                  using nimblecas::finance::Date;
                  const auto d = nimblecas::fixedincome::duration_from_price(
                      Date{45'000}, Date{46'000}, 1e-300, 1e-300, 1e-300, 2,
                      nimblecas::finance::DayCount::actual_365, 1e-300);
                  t.expect(!d, "0 / 0 is not a duration");
                  const auto c = nimblecas::fixedincome::coup_pcd(
                      Date{0}, Date{std::numeric_limits<std::int64_t>::max()}, 2);
                  t.expect(!c, "a serial off the calendar");
              })
        .run();
}
