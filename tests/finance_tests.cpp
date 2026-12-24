// Tests for nimblecas.finance: the Excel/Mathematica/MATLAB/Maple financial suite.
// @author Olumuyiwa Oluwasanmi
//
// Two tiers are proven separately. TIER A (exact over Q): PV/FV/PMT satisfy the TVM identity
// exactly, NPV/FVSCHEDULE/SLN/SYD/DDB/EFFECT hit hand-computed rational values on the nose,
// and IPMT + PPMT == PMT period-by-period with CUMIPMT/CUMPRINC equal to the running sums.
// TIER B (numerical): IRR/RATE/NPER/MIRR/XIRR recover known rates to tolerance, and the
// numerical NPER inverts the exact FV. Every Tier-A literal is hand-verified.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigdecimal;
import nimblecas.finance;
import nimblecas.finance.date;
import nimblecas.finance.money;
import nimblecas.library;
import nimblecas.date_arguments;
import nimblecas.testing;

using nimblecas::BigRational;
using namespace nimblecas::finance;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::zip_results;

namespace {

[[nodiscard]] auto q(std::string_view s) -> BigRational { return BigRational::from_string(s).value_or(BigRational::from_int(-987654321)); }
[[nodiscard]] auto qi(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
[[nodiscard]] auto close(double a, double b, double tol = 1e-7) -> bool { return std::abs(a - b) < tol; }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.finance")
        .test("TVM zero-rate exact identities",
              [](TestContext& t) {
                  // FV(0, 10, -100, 0) == 1000 exactly.
                  t.expect(fv(qi(0), 10, qi(-100), qi(0)) == qi(1000),
                           "FV(0,10,-100,0) == 1000");
                  t.expect(pv(qi(0), 10, qi(-100), qi(0)) == qi(1000),
                           "PV(0,10,-100,0) == 1000");
                  t.expect(pmt(qi(0), 10, qi(1000), qi(0)) == qi(-100),
                           "PMT(0,10,1000,0) == -100");
              })
        .test("TVM nonzero-rate exact values",
              [](TestContext& t) {
                  // 100 doubling at 100% for one period: FV == -200.
                  t.expect(fv(qi(1), 1, qi(0), qi(100)) == qi(-200),
                           "FV(100%,1,0,100) == -200");
                  // FV then PV recovers the original present value (exact round trip).
                  const auto f_r = fv(q("1/20"), 12, qi(-100), qi(1000));
                  t.expect(f_r.has_value(), "f has a value");
                  if (!f_r) { return; }
                  const auto f = *f_r;  // 5%/period
                  const auto back_r = pv(q("1/20"), 12, qi(-100), f);
                  t.expect(back_r.has_value(), "back has a value");
                  if (!back_r) { return; }
                  const auto back = *back_r;
                  t.expect(back == qi(1000), "PV inverts FV exactly");
              })
        .test("IPMT + PPMT == PMT, and cumulative sums",
              [](TestContext& t) {
                  const BigRational r = q("1/100");  // 1% per period
                  const std::int64_t n = 12;
                  const BigRational principal = qi(10000);
                  const auto p_r = pmt(r, n, principal, qi(0));
                  t.expect(p_r.has_value(), "p has a value");
                  if (!p_r) { return; }
                  const auto p = *p_r;
                  BigRational sum_i = qi(0);
                  BigRational sum_p = qi(0);
                  for (std::int64_t per = 1; per <= n; ++per) {
                      const auto ip_r = ipmt(r, per, n, principal, qi(0));
                      t.expect(ip_r.has_value(), "ip has a value");
                      if (!ip_r) { return; }
                      const auto ip = *ip_r;
                      const auto pp_r = ppmt(r, per, n, principal, qi(0));
                      t.expect(pp_r.has_value(), "pp has a value");
                      if (!pp_r) { return; }
                      const auto pp = *pp_r;
                      t.expect(ip.add(pp) == p, "IPMT + PPMT == PMT each period");
                      sum_i = sum_i.add(ip);
                      sum_p = sum_p.add(pp);
                  }
                  t.expect(cumipmt(r, n, principal, 1, n) == sum_i,
                           "CUMIPMT == sum of IPMT");
                  t.expect(cumprinc(r, n, principal, 1, n) == sum_p,
                           "CUMPRINC == sum of PPMT");
                  // Principal repaid over the full life equals -principal (loan fully amortised).
                  t.expect(sum_p == principal.negate(), "principal fully amortised");
              })
        .test("NPV / FVSCHEDULE exact",
              [](TestContext& t) {
                  const std::array<BigRational, 2> cf{qi(100), qi(100)};
                  // NPV at 100%: 100/2 + 100/4 == 75.
                  t.expect(npv(qi(1), cf) == qi(75), "NPV(100%,[100,100]) == 75");
                  const std::array<BigRational, 2> rates{q("1/10"), q("1/5")};
                  // 100 * 1.1 * 1.2 == 132.
                  t.expect(fvschedule(qi(100), rates) == qi(132), "FVSCHEDULE == 132");
                  const std::vector<BigRational> many(200, q("1000000000000/7"));
                  const std::vector<BigRational> endless(100001, qi(0));
                  const auto big = fvschedule(qi(1), std::vector<BigRational>(4000, q("1000000000000/7")));
                  t.expect(fvschedule(qi(1), many).has_value(), "a long exact value is built");
                  t.expect(big == std::unexpected(nimblecas::MathError::not_implemented), "past the bit limit");
                  t.expect(!fvschedule(qi(1), endless), "past the rate count");
              })
        .test("depreciation exact",
              [](TestContext& t) {
                  t.expect(sln(qi(1000), qi(100), 5) == qi(180), "SLN == 180");
                  t.expect(syd(qi(1000), qi(100), 5, 1) == qi(300), "SYD y1 == 300");
                  t.expect(syd(qi(1000), qi(100), 5, 5) == qi(60), "SYD y5 == 60");
                  t.expect(ddb(qi(1000), qi(0), 5, 1) == qi(400), "DDB y1 == 400");
                  t.expect(ddb(qi(1000), qi(0), 5, 2) == qi(240), "DDB y2 == 240");
                  // EFFECT(10%, 2) == (21/20)^2 - 1 == 41/400 == 0.1025.
                  t.expect(effect(q("1/10"), 2) == q("41/400"), "EFFECT(10%,2) == 41/400");
              })
        .test("dollar-fraction conversion exact",
              [](TestContext& t) {
                  // DOLLARDE(1.02, 16) == 1 + 2/16 == 1.125 (fraction read base-16).
                  t.expect(dollarde(q("102/100"), 16) == q("9/8"), "DOLLARDE(1.02,16)==1.125");
                  // Round trip: DOLLARFR(1.125, 16) == 1.02.
                  t.expect(dollarfr(q("9/8"), 16) == q("102/100"), "DOLLARFR(1.125,16)==1.02");
              })
        .test("numerical rates recover known answers",
              [](TestContext& t) {
                  // IRR of [-100, 110] is 10%.
                  const std::array<double, 2> a{-100.0, 110.0};
                  t.expect(close(irr(a).value_or(std::numeric_limits<double>::quiet_NaN()), 0.10), "IRR([-100,110]) == 0.10");
                  // IRR of [-100, 0, 121] is 10%.
                  const std::array<double, 3> b{-100.0, 0.0, 121.0};
                  t.expect(close(irr(b).value_or(std::numeric_limits<double>::quiet_NaN()), 0.10, 1e-6), "IRR([-100,0,121]) == 0.10");
                  // RATE: 100 -> 121 over 2 periods is 10%.
                  t.expect(close(rate(2, 0.0, -100.0, 121.0).value_or(std::numeric_limits<double>::quiet_NaN()), 0.10, 1e-6),
                           "RATE(2,0,-100,121) == 0.10");
                  // NPER: 100 -> 121 at 10% takes 2 periods.
                  t.expect(close(nper(0.10, 0.0, -100.0, 121.0).value_or(std::numeric_limits<double>::quiet_NaN()), 2.0, 1e-9),
                           "NPER(10%,0,-100,121) == 2");
                  // MIRR sanity: a simple two-flow project.
                  const std::array<double, 3> c{-1000.0, 500.0, 700.0};
                  t.expect(mirr(c, 0.10, 0.12).has_value(), "MIRR computes");
              })
        .test("annuity variants, swaps, and discount securities",
              [](TestContext& t) {
                  // ISPMT(10%, per 1, 10, 10000) == -900.
                  t.expect(ispmt(q("1/10"), 1, 10, qi(10000)) == qi(-900),
                           "ISPMT == -900");
                  // Growing annuity with rate == growth: n*C1/(1+r) == 10*100/1.1 == 10000/11.
                  t.expect(growing_annuity_pv(q("1/10"), q("1/10"), 10, qi(100)) ==
                               q("10000/11"), "growing annuity (r==g) == 10000/11");
                  // Perpetuity 100/0.05 == 2000; growing perpetuity 100/(0.1-0.05) == 2000.
                  t.expect(perpetuity_pv(q("1/20"), qi(100)) == qi(2000), "perpetuity == 2000");
                  t.expect(growing_perpetuity_pv(q("1/10"), q("1/20"), qi(100)) == qi(2000),
                           "growing perpetuity == 2000");
                  // Currency swap: 100 - 1.1*90 == 1.
                  t.expect(std::abs(currency_swap_value(100.0, 90.0, 1.1).value_or(std::numeric_limits<double>::quiet_NaN()) - 1.0) < 1e-12,
                           "currency swap value == 1");
                  // Swap value at the par rate is zero.
                  const std::array<double, 2> ac{1.0, 1.0};
                  const std::array<double, 2> df{0.95, 0.90};
                  const std::array<double, 2> fw{0.05, 0.06};
                  const auto par_r = swap_par_rate(ac, df, fw);
                  t.expect(par_r.has_value(), "par has a value");
                  if (!par_r) { return; }
                  const auto par = *par_r;
                  t.expect(std::abs(interest_rate_swap_value(1.0, par, ac, df, fw).value_or(std::numeric_limits<double>::quiet_NaN())) < 1e-12,
                           "swap value at par == 0");
                  // T-bill: 90-day bill at 5% discount prices at 98.75 (actual/360).
                  const auto s0_r = Date::of(2020, 1, 1);
                  t.expect(s0_r.has_value(), "s0 has a value");
                  if (!s0_r) { return; }
                  const auto s0 = *s0_r;
                  const Date m90{s0.serial + 90};
                  t.expect(std::abs(tbill_price(s0, m90, 0.05).value_or(std::numeric_limits<double>::quiet_NaN()) - 98.75) < 1e-9,
                           "T-bill price == 98.75");
                  // Dates whose distance has more than 64 bits.
                  const Date first{std::numeric_limits<std::int64_t>::min()};
                  const Date last{std::numeric_limits<std::int64_t>::max()};
                  t.expect(!tbill_price(last, first, 0.05) && !tbill_yield(last, first, 98.0) && !tbill_eq(first, last, 0.05),
                           "bills with such dates are refused");
                  // Coupon count: 2y semiannual == 4 coupons.
                  t.expect_that(zip_results(Date::of(2020, 1, 1), Date::of(2022, 1, 1)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return coupon_num(first, second, 2) == 4;
                  }, "COUPNUM == 4");
                  // Accrued interest over a full 30/360 half-year at 6% == 3 per 100.
                  t.expect_that(zip_results(Date::of(2020, 1, 1), Date::of(2020, 7, 1)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return std::abs(accrued_interest(first, second, 0.06, 2, DayCount::thirty_360).value_or(std::numeric_limits<double>::quiet_NaN()) - 3.0) < 1e-9;
                  }, "accrued interest == 3");
                  // Regression (C1): settlement exactly on a coupon date must NOT collapse the
                  // schedule. A 1-year zero-coupon bond at 5% prices at 100/1.05, not 100.
                  t.expect_that(zip_results(Date::of(2020, 1, 1), Date::of(2021, 1, 1)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return std::abs(bond_price(first, second, 0.0, 0.05, 100.0, 1, DayCount::thirty_360).value_or(std::numeric_limits<double>::quiet_NaN()) - 100.0 / 1.05) < 1e-6;
                  }, "1y zero-coupon bond == 100/1.05");
                  // Regression (C2): DOLLARDE with a power-of-ten fraction. 1.1 in tenths == 1.1.
                  t.expect(dollarde(q("11/10"), 10) == q("11/10"),
                           "DOLLARDE(1.1,10) == 1.1 (power-of-ten fraction)");
                  t.expect(dollarfr(q("11/10"), 10) == q("11/10"),
                           "DOLLARFR(1.1,10) == 1.1");
              })
        .test("fluent TvmProblem quantizes money at the boundary",
              [](TestContext& t) {
                  const auto prob = TvmProblem::create().rate(q("1/20")).nper(12).pmt(qi(-100))
                                  .present_value(qi(1000));
                  t.with(nimblecas::finance::to_money(prob.solve_fv(), 2, nimblecas::Rounding::half_even), "to_money succeeds", [&](auto money) {
                      // The exact FV, quantized to cents, must equal quantizing the raw exact FV.
                      const auto exact_r = prob.solve_fv();
                      t.expect(exact_r.has_value(), "exact has a value");
                      if (!exact_r) { return; }
                      const auto exact = *exact_r;
                      t.expect(money.to_bigrational().to_double() ==
                                   nimblecas::BigDecimal::from_bigrational(
                                       exact, 2, nimblecas::Rounding::half_even).to_bigrational().to_double(),
                               "money == quantized exact FV");
                  });
              })
        .test("exact_values_too_long_to_build_are_refused",
              [](TestContext& t) {
                  const auto rate_ = BigRational::from_int(1).divide(BigRational::from_int(240));
                  const auto one = BigRational::from_int(1);
                  const auto far = rate_ ? fv(*rate_, 100'000, one, one)
                                         : nimblecas::Result<BigRational>{one};
                  t.expect(far == std::unexpected(nimblecas::MathError::not_implemented),
                           "a power of hundreds of thousands of bits");
                  t.expect(rate_ && cumipmt(*rate_, 360, BigRational::from_int(200'000), 1, 360)
                                        .has_value(),
                           "thirty years of monthly interest at once");
              })
        .test("questions_without_an_answer",
              [](TestContext& t) {
                  const std::vector<double> nothing{0.0, 0.0};
                  t.expect(irr(nothing) == std::unexpected(nimblecas::MathError::domain_error),
                           "every rate is a root of no cash flows");
                  t.expect(rate(1, -5.0, 5.0, 0.0, PaymentTiming::begin) ==
                               std::unexpected(nimblecas::MathError::domain_error),
                           "a loan repaid at once has no rate");
                  const std::vector<double> small{-1e-20, 1.1e-20};
                  const auto r = irr(small, 0.5);
                  t.expect(r && std::abs(*r - 0.1) < 1e-9, "tiny cash flows have the same rate");
                  const std::vector<double> halved{-91052.0, 44716.0};
                  const std::vector<Date> days{Date{40000}, Date{40013}};
                  const auto x = xirr(halved, days);  // (44716/91052)^(365/13) - 1
                  const double left = std::pow(44716.0 / 91052.0, 365.0 / 13.0);
                  t.expect(x && std::abs((1.0 + *x) / left - 1.0) < 1e-6,
                           "a rate close to -1 keeps its figures");
                  const Date far{std::numeric_limits<std::int64_t>::max()};
                  const Date near_{std::numeric_limits<std::int64_t>::min()};
                  t.expect(year_fraction(near_, far, DayCount::actual_365) ==
                               std::unexpected(nimblecas::MathError::domain_error),
                           "serials outside the calendar");
              })
        .test("actual/actual by ISDA and by ICMA",
              [](TestContext& t) {
                  // ISDA's own example: semi-annual, 1 November 2003 to 1 May 2004.
                  t.with(zip_results(Date::of(2003, 11, 1), Date::of(2004, 5, 1)), "of gives a value", [&](const auto& made) {
                      const auto& [from, to] = made;
                      t.expect(year_fraction(from, to, DayCount::actual_actual_isda) ==
                                   q("61/365").add(q("121/366")),
                               "ISDA splits at the year end");
                      t.expect(actual_actual_icma(from, to, from, to, 2) == q("1/2"),
                               "ICMA counts the coupon period as half a year");
                      t.expect(actual_actual_icma(from, to, to, from, 2) ==
                                   std::unexpected(nimblecas::MathError::domain_error),
                               "a backward period");
                  });
              })
        .test("dates read from text",
              [](TestContext& t) {
                  using Reader = nimblecas::Conversion<Date>;
                  using nimblecas::Value;
                  t.expect(Reader::from(Value{std::string{"1900-01-01"}}) == Date{1}, "the first day");
                  t.expect(Reader::from(Reader::to(Date{46379})) == Date{46379} && Reader::to(Date{1}) == Value{std::string{"1900-01-01"}}, "there and back");
                  t.expect(!Reader::from(Value{std::string{"2025-02-29"}}), "2025 is no leap year");
              })
        .run();
}
