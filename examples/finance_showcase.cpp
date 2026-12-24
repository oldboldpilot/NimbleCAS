// @author Olumuyiwa Oluwasanmi
//
// finance_showcase.cpp — a comprehensive, self-contained demonstration of the NimbleCAS
// financial-mathematics stack: exact decimals (BigDecimal), the Excel-suite finance module
// (TVM, cashflows, depreciation, fixed income, swaps), currency/FX graphs, derivatives
// pricing (Black-Scholes + full Greeks, trees, Monte Carlo, LSM), portfolio & risk
// analytics, mean-variance optimization — plus a few symbolic-CAS examples to show
// end-to-end integration with the core.
//
// Every example prints its computed result; the expected value (hand-computed from the
// underlying formula) is stated in an inline comment so the output can be verified.
// Exact (Tier A) results are EXACT over Q; numerical (Tier B) results match to the stated
// tolerance; Monte Carlo results are reported with their standard error.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigdecimal;
import nimblecas.finance;
import nimblecas.finance.date;
import nimblecas.finance.money;
import nimblecas.currency;
import nimblecas.pricing;
import nimblecas.analytics;
import nimblecas.portfolio;
import nimblecas.symbolic;
import nimblecas.diff;
import nimblecas.simplify;

using nimblecas::BigDecimal;
using nimblecas::BigRational;
using nimblecas::Expr;
using nimblecas::Rounding;
using nimblecas::to_string_view;
using nimblecas::zip_results;

namespace fin = nimblecas::finance;
namespace cur = nimblecas::currency;
namespace pr  = nimblecas::pricing;
namespace an  = nimblecas::analytics;
namespace pf  = nimblecas::portfolio;

namespace {

// Exact rational from "num/den" or integer text (BigRational::from_string syntax).
[[nodiscard]] auto q(std::string_view s) -> BigRational {
    return BigRational::from_string(s).value_or(BigRational::from_int(-987654321));
}
[[nodiscard]] auto qi(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
// Exact decimal literal.
[[nodiscard]] auto bd(std::string_view s) -> BigDecimal {
    return BigDecimal::from_string(s).value_or(BigDecimal::from_i64(-987654321));
}
// Quantize an exact rational to a money string at `scale` decimals (banker's rounding).
[[nodiscard]] auto money(const BigRational& r, std::int32_t scale = 2) -> std::string {
    return BigDecimal::from_bigrational(r, scale, Rounding::half_even).to_string();
}

auto header(std::string_view title) -> void { std::println("\n=== {} ===", title); }

// Shows what a result holds. A result without a value is named with its error, and the program ends
// with the code 1.
class Report {
public:
    template <class R, class Show>
    auto with(const R& result, std::string_view what, const Show& show) -> void {
        if (!result) {
            std::println("{}: {}", what, to_string_view(result.error()));
            complete_ = false;
            return;
        }
        show(*result);
    }
    [[nodiscard]] auto complete() const -> bool { return complete_; }

private:
    bool complete_{true};
};

// Render the error of a Result that is EXPECTED to fail (an intentional honest-failure demo).
// Guards the .error()-on-a-success UB: if the call unexpectedly succeeded, say so instead.
template <class R>
[[nodiscard]] auto err_of(const R& r) -> std::string {
    if (r.has_value()) { return "SOLVED (unexpected)"; }
    return std::string(to_string_view(r.error()));
}

}  // namespace

auto main() -> int {
    Report report;
    std::println("NimbleCAS financial-mathematics showcase");

    // =======================================================================
    header("1. BigDecimal — exact base-10 arithmetic");
    // =======================================================================
    [&](Report& report) {
        // The classic binary-float failure: in IEEE double, 0.1 + 0.2 != 0.3.
        const BigDecimal sum = bd("0.1").add(bd("0.2"));
        std::println("0.1 + 0.2                = {}  (== 0.3 ? {})", sum.to_string(),
                     sum == bd("0.3"));                       // expect 0.3, true (exact)

        // 2.675 rounded to 2 places. In double, 2.675 is stored as 2.67499...,
        // so double-based rounding gives 2.67; exact decimal gives 2.68.
        std::println("round(2.675, 2) half_up  = {}",
                     bd("2.675").round(2, Rounding::half_up).to_string());   // expect 2.68
        std::println("round(2.675, 2) half_even= {}",
                     bd("2.675").round(2, Rounding::half_even).to_string()); // expect 2.68 (268 even)
        std::println("round(2.675, 2) half_down= {}",
                     bd("2.675").round(2, Rounding::half_down).to_string()); // expect 2.67

        // divide_exact: succeeds iff the quotient terminates in base 10 (honesty invariant).
        report.with(bd("1").divide_exact(bd("8")), "divide_exact", [&](const auto& value) {
            std::println("1 / 8 exact              = {}",
                         value.to_string());     // expect 0.125
        });
        const auto inexact = bd("1").divide_exact(bd("3"));
        std::println("1 / 3 exact              -> error: {}",
                     err_of(inexact));  // expect "inexact (rounding mode required)"
        report.with(bd("1").divide(bd("3"), 6, Rounding::half_even), "divide", [&](const auto& value) {
            std::println("1 / 3 at scale 6         = {}",
                         value.to_string());  // expect 0.333333
        });
        // Currency-scale quantize: ties resolved under an explicit policy.
        std::println("10.005 -> cents half_even= {}",
                     bd("10.005").quantize(2, Rounding::half_even).to_string()); // expect 10.00
        std::println("10.005 -> cents half_up  = {}",
                     bd("10.005").quantize(2, Rounding::half_up).to_string());   // expect 10.01

        // Exact integer-power compounding: 1.05^10 with every digit exact.
        report.with(bd("1.05").pow(10), "pow", [&](const auto& value) {
            std::println("1.05^10 exact            = {}",
                         value.to_string()); // expect 1.62889462677744140625
        });

        // What a double literal really is: the exact dyadic value of 0.1.
        report.with(BigDecimal::from_double(0.1, 20, Rounding::half_even), "from_double", [&](const auto& value) {
            std::println("double 0.1 at 20 places  = {}",
                         value.to_string());  // expect 0.10000000000000000555
        });
    }(report);

    // =======================================================================
    header("2. Finance TVM — a 30-year mortgage (exact over Q)");
    // =======================================================================
    [&](Report& report) {
        // $300,000 at 6% nominal annual, monthly payments: r = 0.005 = 1/200, n = 360.
        const BigRational r = q("1/200");
        const std::int64_t n = 360;
        const BigRational principal = qi(300000);

        report.with(fin::pmt(r, n, principal, qi(0)), "pmt", [&](const BigRational& payment) {
            std::println("PMT                      = {}", money(payment));   // expect ~ -1798.65

            // Amortization: interest + principal split, first three months and the last.
            for (std::int64_t per : {std::int64_t{1}, std::int64_t{2}, std::int64_t{3},
                                     std::int64_t{360}}) {
                report.with(zip_results(fin::ipmt(r, per, n, principal, qi(0)), fin::ppmt(r, per, n, principal, qi(0))), "ipmt and ppmt", [&](const auto& made) {
                    const auto& [i, p] = made;
                    std::println("  month {:>3}: IPMT {}  PPMT {}", per, money(i), money(p));
                });
            }
            // month 1: IPMT -1500.00, PPMT -298.65; month 360: IPMT ~ -8.95, PPMT ~ -1789.70

            // IPMT + PPMT == PMT, exactly, every period.
            report.with(zip_results(fin::ipmt(r, 1, n, principal, qi(0)), fin::ppmt(r, 1, n, principal, qi(0))), "ipmt and ppmt", [&](const auto& made) {
                const auto& [i1, p1] = made;
                std::println("IPMT+PPMT == PMT exactly ? {}", i1.add(p1) == payment);  // expect true
            });
        });

        // Cumulative principal over the full term repays the loan exactly.
        report.with(fin::cumprinc(r, n, principal, 1, 360), "cumprinc", [&](const BigRational& cp) {
            std::println("CUMPRINC(1..360)         = {}", money(cp));        // expect -300000.00 exactly
        });
        report.with(fin::cumipmt(r, n, principal, 1, 360), "cumipmt", [&](const BigRational& ci) {
            std::println("CUMIPMT(1..360)          = {}", money(ci));        // expect ~ -347514.57
        });

        // The same problem through the fluent TvmProblem builder, quantized to cents.
        report.with(fin::to_money(fin::TvmProblem::create()
                                          .rate(q("1/200"))
                                          .nper(360)
                                          .present_value(qi(300000)).solve_pmt(), 2, Rounding::half_even), "solve_pmt", [&](const BigDecimal& fluent_pmt) {
            std::println("fluent PMT (money)       = {}", fluent_pmt.to_string()); // expect -1798.65
        });

        // FV of a savings plan: $500/month for 10 years at 6%/12.
        report.with(fin::fv(q("1/200"), 120, qi(-500), qi(0)), "fv", [&](const BigRational& fv_save) {
            std::println("FV(0.5%,120,-500,0)      = {}", money(fv_save));   // expect ~ 81939.67
        });

        // PV of a $10,000 lump sum in 5 years at 8%.
        report.with(fin::pv(q("2/25"), 5, qi(0), qi(10000)), "pv", [&](const BigRational& pv_lump) {
            std::println("PV(8%,5,0,10000)         = {}", money(pv_lump));   // expect ~ -6805.83
        });

        // Annuity due (payments at the START of the period, Excel type 1).
        report.with(fin::fv(q("7/100"), 10, qi(-2000), qi(0), fin::PaymentTiming::begin), "fv", [&](const BigRational& fv_due) {
            std::println("FV due(7%,10,-2000)      = {}", money(fv_due));    // expect ~ 29567.20
        });

        // NPER (Tier B, numerical): how long to double money at 5%?
        report.with(fin::nper(0.05, 0.0, -1000.0, 2000.0), "nper", [&](const auto& value) {
            std::println("NPER(5%, doubling)       = {:.4f}", value);  // expect ~ 14.2067 (= ln 2 / ln 1.05)
        });
    }(report);

    // =======================================================================
    header("3. Cashflow analysis — NPV, IRR, XIRR, MIRR");
    // =======================================================================
    [&](Report& report) {
        // Excel's NPV convention (first value discounted one period), exact over Q.
        const std::vector<BigRational> flows{qi(-10000), qi(3000), qi(4200), qi(6800)};
        report.with(fin::npv(q("1/10"), flows), "npv", [&](const BigRational& npv_x) {
            std::println("NPV(10%; -10k,3k,4.2k,6.8k) = {}", money(npv_x));  // expect ~ 1188.44
        });

        // IRR (numerical) — the Excel documentation example.
        const std::vector<double> irr_flows{-70000, 12000, 15000, 18000, 21000, 26000};
        report.with(fin::irr(irr_flows), "irr", [&](const auto& value) {
            std::println("IRR                      = {:.6f}", value);  // expect ~ 0.086630
        });
        // MIRR with 10% finance and 12% reinvestment rates.
        const std::vector<double> mirr_flows{-1000, 300, 400, 400, 300};
        report.with(fin::mirr(mirr_flows, 0.10, 0.12), "mirr", [&](const auto& value) {
            std::println("MIRR(10%,12%)            = {:.6f}",
                         value);         // expect ~ 0.1370
        });

        // Dated flows through the fluent CashflowSchedule -> XIRR.
        report.with(zip_results(fin::Date::of(2025, 1, 1), fin::Date::of(2025, 7, 1), fin::Date::of(2026, 1, 1)), "of", [&](const auto& made) {
            const auto& [d0, d1, d2] = made;
            auto sched = fin::CashflowSchedule::create();
            report.with(sched.at(d0, qi(-10000)).at(d1, qi(2500)).at(d2, qi(8500)).extended_irr(), "extended_irr", [&](double xirr_v) {
                std::println("XIRR (dated schedule)    = {:.4f}", xirr_v);       // expect ~ 0.114
            });
        });

        // Undated fluent schedule: NPV discounts flow 0 at period 0 (IRR convention).
        auto sched2 = fin::CashflowSchedule::create();
        report.with(sched2.flow(qi(-10000)).flow(qi(3000)).flow(qi(4200))
                                     .flow(qi(6800)).net_present_value(q("1/10")), "net_present_value", [&](const BigRational& npv0) {
            std::println("schedule NPV at t=0      = {}", money(npv0));      // expect ~ 1307.29
        });
                                            // (= 1188.44 * 1.1 — the two conventions differ by one period)
    }(report);

    // =======================================================================
    header("4. Rate conversion & annuity variants");
    // =======================================================================
    [&](Report& report) {
        // EFFECT: 5.25% nominal compounded quarterly — exact rational, then quantized.
        report.with(fin::effect(q("21/400"), 4), "effect", [&](const BigRational& eff) {
            std::println("EFFECT(5.25%, 4) exact   = {}", eff.to_string());
            std::println("EFFECT(5.25%, 4)         = {}", money(eff, 7));    // expect ~ 0.0535427
        });
        report.with(fin::nominal(0.0535427, 4), "nominal", [&](const auto& value) {
            std::println("NOMINAL(back)            = {:.6f}",
                         value);                // expect ~ 0.052500
        });

        report.with(fin::rri(10, 1000, 2000), "rri", [&](const auto& value) {
            std::println("RRI(10, 1000->2000)      = {:.6f}", value);  // expect ~ 0.071773 (= 2^(1/10)-1)
        });

        // Growing annuity: first payment 1000, r=8%, g=3%, 20 years.
        report.with(fin::growing_annuity_pv(q("2/25"), q("3/100"), 20, qi(1000)), "growing_annuity_pv", [&](const BigRational& gpv) {
            std::println("growing annuity PV       = {}", money(gpv));       // expect ~ 12250.05
        });

        // Growing perpetuity: 100/(8% - 3%) = 2000 exactly.
        report.with(fin::growing_perpetuity_pv(q("2/25"), q("3/100"), qi(100)), "growing_perpetuity_pv", [&](const BigRational& perp) {
            std::println("growing perpetuity PV    = {}", money(perp));      // expect 2000.00 exactly
        });

        // Honest failure: growth >= rate diverges -> domain_error, never a number.
        const auto diverge = fin::growing_perpetuity_pv(q("3/100"), q("1/20"), qi(100));
        std::println("g>r perpetuity           -> error: {}", err_of(diverge));
                                                             // expect "domain error"
        // DOLLARDE / DOLLARFR: 1.02 read in 32nds -> 1 + 2/32 = 1.0625 exactly.
        report.with(fin::dollarde(q("51/50"), 32), "dollarde", [&](const auto& value) {
            std::println("DOLLARDE(1.02, 32)       = {}", money(value, 4));  // expect 1.0625 exactly
        });
        report.with(fin::dollarfr(q("17/16"), 32), "dollarfr", [&](const auto& value) {
            std::println("DOLLARFR(1.0625, 32)     = {}", money(value, 2));  // expect 1.02 exactly
        });
    }(report);

    // =======================================================================
    header("5. Depreciation schedule — cost 10000, salvage 1000, life 5");
    // =======================================================================
    [&](Report& report) {
        const BigRational cost = qi(10000);
        const BigRational salv = qi(1000);
        report.with(fin::sln(cost, salv, 5), "sln", [&](const auto& value) {
            std::println("SLN per year             = {}", money(value));  // expect 1800.00 exactly
        });
        // Full SYD and DDB schedules, exact over Q.
        for (std::int64_t per = 1; per <= 5; ++per) {
            report.with(zip_results(fin::syd(cost, salv, 5, per), fin::ddb(cost, salv, 5, per)), "syd and ddb", [&](const auto& made) {
                const auto& [s, d] = made;
                std::println("  year {}: SYD {}   DDB {}", per, money(s), money(d));
            });
        }
        // SYD: 3000, 2400, 1800, 1200, 600 (sum 9000 exactly)
        // DDB: 4000, 2400, 1440, 864, 296  (year 5 capped at salvage floor)

        // DB (Excel hybrid: rate rounded to 3 decimals -> 0.369).
        report.with(fin::db(10000, 1000, 5, 1), "db", [&](const auto& value) {
            std::println("DB year 1                = {:.2f}", value);  // expect 3690.00
        });
        report.with(fin::db(10000, 1000, 5, 2), "db", [&](const auto& value) {
            std::println("DB year 2                = {:.2f}", value);  // expect ~ 2328.39
        });
        // VDB: DDB-with-SL-switch totals over sub-ranges.
        report.with(fin::vdb(cost, salv, 5, 0, 3), "vdb", [&](const auto& value) {
            std::println("VDB periods 0..3         = {}", money(value));  // expect 7840.00 exactly
        });
        report.with(fin::vdb(cost, salv, 5, 0, 5), "vdb", [&](const auto& value) {
            std::println("VDB periods 0..5         = {}", money(value));  // expect 9000.00 exactly
        });
    }(report);

    // =======================================================================
    header("6. Fixed income — bond analytics & T-bills");
    // =======================================================================
    [&](Report& report) {
        // 5-year 5% semiannual bond at 6% yield, settled on a coupon date, 30/360.
        report.with(zip_results(fin::Date::of(2026, 1, 15), fin::Date::of(2031, 1, 15)), "of", [&](const auto& made) {
            const auto& [settle, mature] = made;
            report.with(fin::bond_price(settle, mature, 0.05, 0.06, 100.0, 2,
                                              fin::DayCount::thirty_360), "bond_price", [&](double px) {
                std::println("bond price               = {:.4f}", px);           // expect ~ 95.7349
                report.with(fin::bond_yield(settle, mature, 0.05, px, 100.0, 2,
                                             fin::DayCount::thirty_360), "bond_yield", [&](const auto& value) {
                    std::println("bond yield (from price)  = {:.6f}",
                                 value);  // expect ~ 0.060000
                });
            });
            report.with(fin::bond_duration(settle, mature, 0.05, 0.06, 2,
                                            fin::DayCount::thirty_360), "bond_duration", [&](const auto& value) {
                std::println("Macaulay duration        = {:.4f}",
                             value); // expect ~ 4.4717 yrs
            });
            report.with(fin::bond_mduration(settle, mature, 0.05, 0.06, 2,
                                             fin::DayCount::thirty_360), "bond_mduration", [&](const auto& value) {
                std::println("modified duration        = {:.4f}",
                             value); // expect ~ 4.3415 yrs
            });
            report.with(fin::bond_convexity(settle, mature, 0.05, 0.06, 2,
                                             fin::DayCount::thirty_360), "bond_convexity", [&](const auto& value) {
                std::println("convexity                = {:.3f}",
                             value); // expect ~ 22.3 yrs^2
            });
            report.with(fin::coupon_num(settle, mature, 2), "coupon_num", [&](const auto& value) {
                std::println("coupons remaining        = {}",
                             value);        // expect 10 exactly
            });
        });

        // Accrued interest 60/360 of a year after the last coupon at 5%.
        report.with(zip_results(fin::Date::of(2026, 1, 15), fin::Date::of(2026, 3, 15)), "of", [&](const auto& made) {
            const auto& [last_cpn, mid] = made;
            report.with(fin::accrued_interest(last_cpn, mid, 0.05, 2,
                                               fin::DayCount::thirty_360), "accrued_interest", [&](const auto& value) {
                std::println("accrued interest         = {:.6f}",
                             value); // expect ~ 0.833333
            });
        });

        // T-bill: 180 days at a 4.5% discount rate (actual/360).
        report.with(zip_results(fin::Date::of(2026, 2, 1), fin::Date::of(2026, 7, 31)), "of", [&](const auto& made) {
            const auto& [ts, tm] = made;
            report.with(fin::tbill_price(ts, tm, 0.045), "tbill_price", [&](double tp) {
                std::println("T-bill price             = {:.4f}", tp);           // expect 97.7500 exactly
                report.with(fin::tbill_yield(ts, tm, tp), "tbill_yield", [&](const auto& value) {
                    std::println("T-bill yield             = {:.6f}", value);
                });  // expect ~ 0.046036
            });
            report.with(fin::tbill_eq(ts, tm, 0.045), "tbill_eq", [&](const auto& value) {
                std::println("T-bill bond-equiv yield  = {:.6f}", value);
            });  // expect ~ 0.046675
        });
    }(report);

    // =======================================================================
    header("7. Interest-rate & currency swaps");
    // =======================================================================
    [&](Report& report) {
        // 3-year annual payer swap: accruals 1.0; curve dfs; forwards.
        const std::vector<double> accr{1.0, 1.0, 1.0};
        const std::vector<double> dfs{0.97, 0.94, 0.91};
        const std::vector<double> fwd{0.030, 0.032, 0.034};
        report.with(fin::swap_par_rate(accr, dfs, fwd), "swap_par_rate", [&](double par) {
            std::println("swap par rate            = {:.6f}", par);          // expect ~ 0.032312
            report.with(fin::interest_rate_swap_value(1'000'000.0, 0.03, accr, dfs, fwd), "interest_rate_swap_value", [&](double sv) {
                std::println("payer swap value @3%     = {:.2f}", sv);           // expect 5520.00 exactly
            });
            // At the par rate the swap values to zero (by construction).
            report.with(fin::interest_rate_swap_value(1'000'000.0, par, accr, dfs, fwd), "interest_rate_swap_value", [&](const auto& value) {
                std::println("payer swap value @par    = {:.6f}",
                             value);
            });  // expect ~ 0.000000
        });
        report.with(fin::currency_swap_value(1'000'000.0, 850'000.0, 1.10), "currency_swap_value", [&](const auto& value) {
            std::println("ccy swap value           = {:.2f}",
                         value);  // expect 65000.00 (= 1e6 - 1.10*850e3)
        });
    }(report);

    // =======================================================================
    header("8. Currency & FX — exact rate graph");
    // =======================================================================
    [&](Report& report) {
        auto fx = cur::RateTable::create();
        (void)fx.add("EUR", "USD", q("11/10"));   // 1 EUR = 1.10 USD (+ reciprocal)
        (void)fx.add("USD", "JPY", qi(150));      // 1 USD = 150 JPY
        (void)fx.add("GBP", "USD", q("5/4"));     // 1 GBP = 1.25 USD

        // Direct conversion, quantized to the target's minor unit.
        report.with(cur::Money::parse("100.00", "EUR"), "parse", [&](const cur::Money& m100) {
            report.with(fx.convert(m100, "USD", 2, Rounding::half_even), "convert", [&](const auto& value) {
                std::println("100.00 EUR -> USD        = {}",
                             value.to_string());  // expect 110.00 USD
            });
            // Cross rate via the graph: EUR -> USD -> JPY = 1.10 * 150 = 165 exactly.
            report.with(fx.cross_rate("EUR", "JPY"), "cross_rate", [&](const auto& value) {
                std::println("cross EUR->JPY           = {}",
                             value.to_string());   // expect 165
            });
            report.with(fx.convert(m100, "JPY", 0, Rounding::half_even), "convert", [&](const auto& value) {
                std::println("100.00 EUR -> JPY        = {}",
                             value.to_string());  // expect 16500 JPY
            });
            // Cross through the reciprocal edge: GBP -> JPY = 1.25 * 150 = 187.5.
            report.with(fx.cross_rate("GBP", "JPY"), "cross_rate", [&](const auto& value) {
                std::println("cross GBP->JPY           = {}",
                             value.to_string());   // expect 375/2
            });

            // Honest failure: no quoted route -> not_implemented, never a fabricated rate.
            const auto no_route = fx.convert(m100, "CHF", 2, Rounding::half_even);
            std::println("EUR -> CHF               -> error: {}", err_of(no_route));  // expect "not implemented"
        });
        // Money refuses cross-currency arithmetic.
        report.with(zip_results(cur::Money::parse("1.00", "USD"), cur::Money::parse("1.00", "EUR")), "parse", [&](const auto& made) {
            const auto& [first, second] = made;
            const auto bad_add = first
                                     .add(second);
            std::println("1 USD + 1 EUR            -> error: {}", err_of(bad_add));  // expect "domain error"
        });

        // Triangular arbitrage on DIRECT quotes only (no auto-reciprocals):
        // EUR->USD 1.10, USD->GBP 0.80, GBP->EUR 1.15: product 1.012 -> 1.2% gross profit.
        auto tri = cur::RateTable::create();
        (void)tri.add("EUR", "USD", q("11/10"), false);
        (void)tri.add("USD", "GBP", q("4/5"), false);
        (void)tri.add("GBP", "EUR", q("23/20"), false);
        report.with(tri.triangular_product("EUR", "USD", "GBP"), "triangular_product", [&](const BigRational& loop) {
            std::println("triangular product       = {} (= {})", loop.to_string(), money(loop, 4));  // expect 253/250 = 1.012
        });
        report.with(tri.has_triangular_arbitrage("EUR", "USD", "GBP", q("1/1000")), "has_triangular_arbitrage", [&](const auto& value) {
            std::println("arbitrage (tol 1/1000)?  = {}",
                         value);  // expect true
        });

        // Covered-interest-parity forward: S=1.10 USD/EUR, r_EUR=2%, r_USD=5%, t=1/2.
        report.with(cur::forward_rate(q("11/10"), q("1/50"), q("1/20"), q("1/2")), "forward_rate", [&](const BigRational& f) {
            std::println("CIP 6m forward           = {} (= {})", f.to_string(), money(f, 6));  // expect 451/404 = ~1.116337 (USD at a
        });
                                                     // forward discount to the higher-rate leg)
    }(report);

    // =======================================================================
    header("9. Options — Black-Scholes, full Greeks, implied vol");
    // =======================================================================
    // Reference contract: S=100, K=100, r=5%, q=0, sigma=20%, T=1 (d1=0.35, d2=0.15).
    const pr::OptionSpec call = pr::OptionSpec{}
                                    .with_spot(100.0).with_strike(100.0).with_rate(0.05)
                                    .with_volatility(0.20).with_expiry(1.0)
                                    .with_type(pr::OptionType::call);
    const pr::OptionSpec put = call.with_type(pr::OptionType::put);
    [&](Report& report) {
        report.with(zip_results(pr::black_scholes_price(call), pr::black_scholes_price(put)), "black_scholes_price", [&](const auto& made) {
            const auto& [c, p] = made;
            std::println("BS call                  = {:.4f}", c);            // expect ~ 10.4506
            std::println("BS put                   = {:.4f}", p);            // expect ~ 5.5735
            // Put-call parity: C - P == S - K e^{-rT} = 100 - 95.1229 = 4.8771.
            std::println("C - P                    = {:.4f} (parity S-Ke^-rT = {:.4f})",
                         c - p, 100.0 - 100.0 * std::exp(-0.05));            // expect both ~ 4.8771

            report.with(pr::black_scholes_greeks(call), "black_scholes_greeks", [&](const pr::Greeks& g) {
                std::println("delta                    = {:.6f}", g.delta);      // expect ~ 0.636831
                std::println("gamma                    = {:.6f}", g.gamma);      // expect ~ 0.018762
                std::println("vega                     = {:.4f}", g.vega);       // expect ~ 37.5240
                std::println("theta                    = {:.4f}", g.theta);      // expect ~ -6.4140
                std::println("rho                      = {:.4f}", g.rho);        // expect ~ 53.2325
            });

            report.with(pr::black_scholes_extended_greeks(call), "black_scholes_extended_greeks", [&](const pr::ExtendedGreeks& x) {
                std::println("vanna                    = {:.6f}", x.vanna);      // expect ~ -0.281430
                std::println("charm                    = {:.6f}", x.charm);      // expect ~ +0.065667
                                                            // (this codebase: -dDelta/d calendar time)
                std::println("vomma                    = {:.4f}", x.vomma);      // expect ~ 9.8500
                std::println("veta                     = {:.4f}", x.veta);       // expect ~ -16.464
                std::println("speed                    = {:.6f}", x.speed);      // expect ~ -0.000516
                std::println("zomma                    = {:.6f}", x.zomma);      // expect ~ -0.088885
                std::println("color                    = {:.6f}", x.color);      // expect ~ +0.010530
                std::println("lambda (elasticity)      = {:.4f}", x.lambda);     // expect ~ 6.0937
                std::println("dual delta               = {:.6f}", x.dual_delta); // expect ~ -0.532323
                std::println("dual gamma               = {:.6f}", x.dual_gamma); // expect ~ 0.018762
                std::println("epsilon (psi)            = {:.4f}", x.epsilon);    // expect ~ -63.6831
                std::println("vera                     = {:.4f}", x.vera);       // expect ~ -65.667
                std::println("ultima                   = {:.3f}", x.ultima);     // expect ~ -182.69
            });

            // Implied volatility inverts the price back to sigma.
            report.with(pr::implied_volatility(call, c), "implied_volatility", [&](const auto& value) {
                std::println("implied vol at BS price  = {:.6f}",
                             value);           // expect ~ 0.200000
            });
        });
    }(report);

    // =======================================================================
    header("10. Lattices & Monte Carlo");
    // =======================================================================
    [&](Report& report) {
        // Kamrad-Ritchken trinomial: European converges to Black-Scholes.
        report.with(pr::trinomial_price(call, 500, pr::Exercise::european), "trinomial_price", [&](const auto& value) {
            std::println("trinomial Euro call 500  = {:.4f}",
                         value);  // expect ~ 10.45
        });
        // American put carries an early-exercise premium over the European 5.5735.
        report.with(pr::trinomial_price(put, 500, pr::Exercise::american), "trinomial_price", [&](const auto& value) {
            std::println("trinomial Amer put 500   = {:.4f}",
                         value);  // expect ~ 6.09
        });
        // Bermudan (exercise only at t=0.5) sits between European and American.
        const std::array<double, 1> berm{0.5};
        report.with(pr::trinomial_price(put, 500, pr::Exercise::bermudan, berm), "trinomial_price", [&](const auto& value) {
            std::println("trinomial Berm put (0.5) = {:.4f}",
                         value);  // expect between 5.5735 and ~6.09
        });
        // Monte Carlo European (antithetic, reproducible).
        report.with(pr::monte_carlo_european(call, 200'000, 12345), "monte_carlo_european", [&](const pr::McResult& mc) {
            std::println("MC Euro call             = {:.4f} +/- {:.4f} ({} paths)",
                         mc.price, mc.std_error, mc.paths);   // expect ~ 10.45 within ~2 SE
        });

        // Asian: geometric closed form (oracle) vs arithmetic MC with control variate.
        report.with(pr::geometric_asian_price(call, 50), "geometric_asian_price", [&](const auto& value) {
            std::println("geometric Asian (50)     = {:.4f}",
                         value);       // expect ~ 5.5 (≈ vol/sqrt3)
        });
        report.with(pr::monte_carlo_asian(call, 100'000, 50, 42, true), "monte_carlo_asian", [&](const pr::McResult& asian) {
            std::println("arithmetic Asian MC+CV   = {:.4f} +/- {:.4f}", asian.price, asian.std_error);  // expect ~ 5.75 (slightly above geometric)
        });
        // Longstaff-Schwartz American put (least-squares MC).
        report.with(pr::longstaff_schwartz_american(put, 100'000, 50, 7), "longstaff_schwartz_american", [&](const pr::McResult& lsm) {
            std::println("LSM American put         = {:.4f} +/- {:.4f}", lsm.price, lsm.std_error);  // expect ~ 6.09 (matches the lattice)
        });
    }(report);

    // =======================================================================
    header("11. Black-76, digitals, barriers, a straddle book");
    // =======================================================================
    [&](Report& report) {
        // Black-76 on a forward F=100 (options on futures).
        report.with(pr::black76_price(true, 100.0, 100.0, 0.05, 0.20, 1.0), "black76_price", [&](const auto& value) {
            std::println("Black-76 call F=K=100    = {:.4f}",
                         value);  // expect ~ 7.5770
        });
        // Digitals: cash-or-nothing pays e^{-rT} N(d2); asset-or-nothing pays S N(d1).
        report.with(pr::digital_cash_or_nothing(call, 1.0), "digital_cash_or_nothing", [&](const auto& value) {
            std::println("digital cash (pays 1)    = {:.6f}",
                         value);    // expect ~ 0.532323
        });
        report.with(pr::digital_asset_or_nothing(call), "digital_asset_or_nothing", [&](const auto& value) {
            std::println("digital asset            = {:.4f}",
                         value);        // expect ~ 63.6831
        });
        // In/out barrier parity: down-and-in + down-and-out == vanilla (up to MC error).
        report.with(zip_results(pr::barrier_option_mc(call, 90.0, true, 100'000, 50, 2024), pr::barrier_option_mc(call, 90.0, false, 100'000, 50, 2024)), "barrier_option_mc", [&](const auto& made) {
            const auto& [b_in, b_out] = made;
            std::println("down-in call MC          = {:.4f} +/- {:.4f}", b_in.price, b_in.std_error);
            std::println("down-out call MC         = {:.4f} +/- {:.4f}", b_out.price, b_out.std_error);
            std::println("in + out (parity check)  = {:.4f}", b_in.price + b_out.price);  // expect ~ 10.45 (the vanilla BS call)
        });

        // A long straddle as a composable Portfolio: value/Greeks/payoff aggregate legs.
        auto book = pr::Portfolio::create();
        const auto& straddle = book.add(call, 1.0).add(put, 1.0);
        report.with(straddle.value(), "straddle value", [&](const auto& value) {
            std::println("straddle value           = {:.4f}", value);  // expect ~ 16.0242 (10.4506 + 5.5735)
        });
        report.with(straddle.greeks(), "greeks", [&](const pr::Greeks& sg) {
            std::println("straddle delta           = {:.6f}", sg.delta);     // expect ~ 0.273662
            std::println("straddle gamma           = {:.6f}", sg.gamma);     // expect ~ 0.037524
            std::println("straddle vega            = {:.4f}", sg.vega);      // expect ~ 75.0479
        });
        std::println("straddle payoff at 80    = {:.2f}", straddle.payoff_at(80.0));  // expect 20.00
        std::println("straddle payoff at 100   = {:.2f}", straddle.payoff_at(100.0)); // expect 0.00
        std::println("straddle payoff at 125   = {:.2f}", straddle.payoff_at(125.0)); // expect 25.00
    }(report);

    // =======================================================================
    header("12. Analytics — returns, ratios, drawdown, VaR");
    // =======================================================================
    // A 12-period return series and its market benchmark (used again in section 13).
    const std::vector<double> rets{0.02, -0.01, 0.03, 0.015, -0.005, 0.025,
                                   0.01, -0.02, 0.04, 0.005, 0.02, -0.015};
    const std::vector<double> mkt{0.015, -0.005, 0.02, 0.01, 0.0, 0.02,
                                  0.005, -0.015, 0.03, 0.0, 0.015, -0.01};
    [&](Report& report) {
        // Returns from a price path.
        const std::vector<double> prices{100, 102, 101, 105, 107, 110, 108, 112};
        report.with(an::simple_returns(prices), "simple_returns", [&](const auto& sr) {
            std::println("simple returns[0..2]     = {:.6f}, {:.6f}, {:.6f}", sr[0], sr[1], sr[2]);
                                                // expect 0.020000, -0.009804, 0.039604
            report.with(an::mean(sr), "mean", [&](const auto& value) {
                std::println("mean(returns)            = {:.6f}", value);   // expect ~ 0.016534
            });
            report.with(an::stddev(sr), "stddev", [&](const auto& value) {
                std::println("stddev(returns)          = {:.6f}", value); // expect ~ 0.022369
            });
        });
        report.with(an::max_drawdown(prices), "max_drawdown", [&](const auto& value) {
            std::println("max drawdown             = {:.6f}", value);  // expect ~ 0.018182 (110 -> 108)
        });

        // Statistics on the 12-period series vs its benchmark.
        report.with(zip_results(an::mean(rets), an::stddev(rets)), "mean and stddev", [&](const auto& made) {
            const auto& [first, second] = made;
            std::println("mean / std (12-series)   = {:.6f} / {:.6f}",
                         first, second);  // expect ~ 0.009583 / 0.018885
        });
        report.with(an::covariance(rets, mkt), "covariance", [&](const auto& value) {
            std::println("covariance(a, m)         = {:.8f}", value);  // expect ~ 0.00025322
        });
        report.with(an::correlation(rets, mkt), "correlation", [&](const auto& value) {
            std::println("correlation(a, m)        = {:.6f}", value);  // expect ~ 0.99 (highly correlated by construction)
        });
        report.with(an::sharpe_ratio(rets, 0.0), "sharpe_ratio", [&](const auto& value) {
            std::println("Sharpe (rf=0)            = {:.4f}", value);  // expect ~ 0.5074
        });
        report.with(an::sharpe_ratio(rets, 0.0, an::Annualisation{12.0}), "sharpe_ratio", [&](const auto& value) {
            std::println("Sharpe annualised (12/y) = {:.4f}",
                         value);  // expect ~ 1.7577 (= 0.5074 * sqrt 12)
        });
        report.with(an::sortino_ratio(rets, 0.0), "sortino_ratio", [&](const auto& value) {
            std::println("Sortino (mar=0)          = {:.4f}", value);  // expect ~ 1.2122
        });
        report.with(an::beta(rets, mkt), "beta", [&](const auto& value) {
            std::println("beta                     = {:.4f}", value);  // expect ~ 1.3770
        });
        report.with(an::alpha(rets, mkt, 0.0), "alpha", [&](const auto& value) {
            std::println("Jensen alpha (rf=0)      = {:.6f}", value);  // expect ~ -0.000171
        });
        report.with(an::treynor_ratio(rets, mkt, 0.0), "treynor_ratio", [&](const auto& value) {
            std::println("Treynor (rf=0)           = {:.6f}", value);  // expect ~ 0.006960
        });
        report.with(an::information_ratio(rets, mkt), "information_ratio", [&](const auto& value) {
            std::println("information ratio        = {:.4f}", value);  // expect ~ 0.4282
        });

        // Tail risk: historical (order statistic) and parametric (Gaussian).
        report.with(an::value_at_risk_historical(rets, 0.95), "value_at_risk_historical", [&](const auto& value) {
            std::println("hist VaR 95%             = {:.6f}",
                         value);  // expect 0.020000
        });
        report.with(an::conditional_var_historical(rets, 0.95), "conditional_var_historical", [&](const auto& value) {
            std::println("hist CVaR 95%            = {:.6f}",
                         value); // expect 0.020000
        });
                                            // (n=12 -> ceil(0.05*12)=1 tail observation: -0.02)
        report.with(an::value_at_risk_gaussian(0.001, 0.02, 0.95), "value_at_risk_gaussian", [&](const auto& value) {
            std::println("Gaussian VaR 95%         = {:.6f}",
                         value);  // expect ~ 0.031897 (= 1.64485*0.02 - 0.001)
        });
        report.with(an::conditional_var_gaussian(0.001, 0.02, 0.95), "conditional_var_gaussian", [&](const auto& value) {
            std::println("Gaussian CVaR 95%        = {:.6f}",
                         value);  // expect ~ 0.040254 (= 0.02*phi(z)/0.05 - 0.001)
        });
    }(report);

    // =======================================================================
    header("13. Portfolio optimization & integrated risk report");
    // =======================================================================
    [&](Report& report) {
        // Two assets: sigma1=20%, sigma2=30%, cov=0.01 (rho=1/6); mu=[8%,12%]; rf=2%.
        const std::vector<std::vector<double>> cov{{0.04, 0.01}, {0.01, 0.09}};
        const std::vector<double> mu{0.08, 0.12};

        report.with(an::min_variance_weights(cov), "min_variance_weights", [&](const auto& mv) {
            std::println("min-variance weights     = [{:.6f}, {:.6f}]", mv[0], mv[1]);
                                                // expect [0.727273, 0.272727] (= 8/11, 3/11)
            report.with(an::portfolio_variance(mv, cov), "portfolio_variance", [&](const auto& value) {
                std::println("min-variance risk        = {:.6f}",
                             std::sqrt(value)); // expect ~ 0.178377
            });
            report.with(an::portfolio_return(mv, mu), "portfolio_return", [&](const auto& value) {
                std::println("min-variance return      = {:.6f}",
                             value);              // expect ~ 0.090909 (= 1/11)
            });
        });

        report.with(an::tangency_weights(cov, mu, 0.02), "tangency_weights", [&](const auto& tw) {
            std::println("tangency weights         = [{:.6f}, {:.6f}]", tw[0], tw[1]);  // expect [0.564103, 0.435897] (= 22/39, 17/39)
        });

        // Efficient frontier: 3 points from the min-variance return up to max(mu).
        report.with(an::efficient_frontier(cov, mu, 3), "efficient_frontier", [&](const auto& frontier) {
            for (const auto& pt : frontier) {
                std::println("  frontier: ret {:.4f}  risk {:.4f}  w=[{:.4f}, {:.4f}]",
                             pt.ret, pt.risk, pt.weights[0], pt.weights[1]);
            }
        });
        // expect: (0.0909, 0.1784, [0.7273,0.2727]), (~0.1055, ~0.21, ...),
        //         (0.1200, 0.3000, [0.0000,1.0000]) — the top point is 100% asset 2.

        // A singular covariance (two identical assets): the Cholesky path refuses honestly...
        const std::vector<std::vector<double>> singular{{0.04, 0.04}, {0.04, 0.04}};
        const auto refused = an::min_variance_weights(singular);
        std::println("singular cov (Cholesky)  -> error: {}", err_of(refused));
                                                             // expect "error: domain error"
        // ...while the ridge-regularized LU path solves it (Sigma + lambda*I).
        report.with(pf::min_variance_weights(singular, 1e-8), "min_variance_weights", [&](const auto& ridge_w) {
            std::println("ridge min-var weights    = [{:.6f}, {:.6f}]", ridge_w[0], ridge_w[1]);  // expect [0.500000, 0.500000] by symmetry
        });
        const auto x = pf::lu_solve_ridge(singular, std::vector<double>{1.0, 1.0}, 1e-8);
        if (x) {
            std::println("lu_solve_ridge x         = [{:.4f}, {:.4f}]", (*x)[0], (*x)[1]);
        } else {
            std::println("lu_solve_ridge x         -> refused");
        }
                                            // expect ~ [12.5, 12.5] (= 1/(0.08+lambda) each)
        report.with(pf::tangency_weights(cov, mu, 0.02, 0.0), "tangency_weights", [&](const auto& ridge_tan) {
            std::println("ridge tangency (l=0)     = [{:.6f}, {:.6f}]", ridge_tan[0], ridge_tan[1]);  // expect [0.564103, 0.435897] (matches Cholesky path)
        });

        // The one-call integrated risk report over the section-12 series.
        report.with(pf::analyze(rets, mkt, 0.0, 0.95), "analyze", [&](const pf::RiskReport& rr) {
            std::println("RiskReport:");
            std::println("  sharpe        = {:.4f}", rr.sharpe);          // expect ~ 0.5074
            std::println("  sortino       = {:.4f}", rr.sortino);         // expect ~ 1.2122
            std::println("  treynor       = {:.6f}", rr.treynor);         // expect ~ 0.006960
            std::println("  jensen alpha  = {:.6f}", rr.jensen_alpha);    // expect ~ -0.000171
            std::println("  beta          = {:.4f}", rr.beta);            // expect ~ 1.3770
            std::println("  max drawdown  = {:.4f}", rr.max_drawdown);    // expect 0.0200
            std::println("  hist VaR/CVaR = {:.4f} / {:.4f}", rr.var_historical, rr.cvar_historical);
                                                                          // expect 0.0200 / 0.0200
            std::println("  parm VaR/CVaR = {:.4f} / {:.4f}", rr.var_parametric, rr.cvar_parametric);  // expect ~ 0.0215 / ~ 0.0294
        });
    }(report);

    // =======================================================================
    header("14. Symbolic CAS core — differentiate & simplify");
    // =======================================================================
    [&](Report& report) {
        const Expr x = Expr::symbol("x");
        const Expr y = Expr::symbol("y");

        // d/dx (x^3 + 2x) = 3x^2 + 2.
        const Expr poly = Expr::sum({x.pow(Expr::integer(3)), Expr::integer(2).mul(x)});
        report.with(nimblecas::differentiate(poly, "x").and_then([&](const auto& value) { return nimblecas::simplify(value); }), "differentiate", [&](const Expr& dpoly) {
            std::println("d/dx (x^3 + 2x)          = {}", dpoly.to_string());  // expect 2 + 3*x^2 (term order may vary)
        });

        // d/dx sin(x) = cos(x).
        report.with(nimblecas::differentiate(Expr::apply("sin", {x}), "x").and_then([&](const auto& value) { return nimblecas::simplify(value); }), "differentiate", [&](const Expr& dsin) {
            std::println("d/dx sin(x)              = {}", dsin.to_string());  // expect cos(x)
        });

        // d/dx (x * exp(x)) = exp(x) + x*exp(x) (product rule).
        report.with(nimblecas::differentiate(x.mul(Expr::apply("exp", {x})), "x").and_then([&](const auto& value) { return nimblecas::simplify(value); }), "differentiate", [&](const Expr& dxex) {
            std::println("d/dx (x*exp(x))          = {}", dxex.to_string());  // expect exp(x) + x*exp(x) (form may vary)
        });

        // simplify(x + x + 0*y) = 2x.
        const Expr messy = Expr::sum({x, x, Expr::integer(0).mul(y)});
        report.with(nimblecas::simplify(messy), "simplify", [&](const auto& value) {
            std::println("simplify(x + x + 0*y)    = {}",
                         value.to_string());     // expect 2*x
        });
    }(report);

    if (!report.complete()) {
        std::println("\nA result is missing: see above.");
        return 1;
    }
    std::println("\nAll 14 sections completed — NimbleCAS finance stack showcase done.");
    return 0;
}
