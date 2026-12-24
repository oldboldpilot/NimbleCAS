// Fuzz tests for nimblecas.fixedincome.
// @author Olumuyiwa Oluwasanmi
//
// Coupon dates against std::chrono, prices and yields put back into each other, durations
// against what a zero-coupon bond has, and the schedule of a loan against exact annuity
// arithmetic.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.finance;
import nimblecas.finance.date;
import nimblecas.fixedincome;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::fixedincome;
using finance::Date;
using finance::DayCount;

namespace {

using Doubles = std::vector<double>;

[[nodiscard]] auto close(double a, double b, double tol) -> bool {
    return std::abs(a - b) <= tol * (1.0 + std::abs(a) + std::abs(b));
}

[[nodiscard]] auto basis_of(std::int64_t b) -> DayCount {
    constexpr std::array<DayCount, 5> all{DayCount::thirty_360, DayCount::actual_actual_isda,
                                          DayCount::actual_360, DayCount::actual_365,
                                          DayCount::thirty_360e};
    return all.at(static_cast<std::size_t>(b));
}

[[nodiscard]] auto frequency_of(std::int64_t f) -> int { return f == 0 ? 1 : f == 1 ? 2 : 4; }

// `months` months before an end-of-period date, keeping the day where the month has it.
[[nodiscard]] auto back(std::chrono::year_month_day at, int months) -> std::chrono::year_month_day {
    const std::chrono::year_month ym =
        std::chrono::year_month{at.year(), at.month()} - std::chrono::months{months};
    const auto last = std::chrono::year_month_day_last{ym.year(), ym.month() / std::chrono::last};
    return {ym.year(), ym.month(), std::min(at.day(), last.day())};
}

[[nodiscard]] auto to_date(std::chrono::year_month_day d) -> Date {
    return Date::of(static_cast<int>(d.year()), static_cast<int>(static_cast<unsigned>(d.month())),
                    static_cast<int>(static_cast<unsigned>(d.day())))
        .value_or(Date{0});
}

auto coupons(std::int64_t day, std::int64_t life, std::int64_t which, std::int64_t basis)
    -> fuzz::Verdict {
    const Date settle{day};
    const Date mature{day + life};
    const int f = frequency_of(which);
    const auto [y, m, d] = mature.ymd();
    const std::chrono::year_month_day end{std::chrono::year{y} /
                                          static_cast<unsigned>(m) / static_cast<unsigned>(d)};
    std::vector<Date> want;
    int k = 0;
    while (to_date(back(end, k * 12 / f)).serial > settle.serial) {
        want.push_back(to_date(back(end, k * 12 / f)));
        ++k;
    }
    std::ranges::reverse(want);
    const Date previous = to_date(back(end, k * 12 / f));
    const auto dates = cfdates(settle, mature, f);
    const auto pcd = coup_pcd(settle, mature, f);
    const auto ncd = coup_ncd(settle, mature, f);
    if (!dates || *dates != want || !pcd || !(*pcd == previous) || !ncd ||
        !(*ncd == want.front())) {
        return "coupon dates";
    }
    const DayCount b = basis_of(basis);
    const auto since = coup_days_bs(settle, mature, f, b);
    const auto until = coup_days_nc(settle, mature, f, b);
    const auto length = coup_days(settle, mature, f, b);
    const bool thirty = b == DayCount::thirty_360 || b == DayCount::thirty_360e;
    if (!since || !until || !length || *length != (thirty ? 360 / f : ncd->serial - pcd->serial) ||
        (!thirty && (*since != settle.serial - pcd->serial || *since + *until != *length))) {
        return "coupon days";
    }
    const auto flows = cfamounts(settle, mature, 0.08, f, b);
    if (!flows || flows->dates != want || flows->amounts.size() != want.size() ||
        !close(flows->amounts.back(), 100.0 + 8.0 / f, 1e-12) ||
        (want.size() > 1 && !close(flows->amounts.front(), 8.0 / f, 1e-12))) {
        return "cash flows";
    }
    return fuzz::pass();
}

// Regular quarters on a 30/360 calendar, where an odd first period is not odd at all.
auto odd_periods(std::int64_t years, std::int64_t c, std::int64_t y, std::int64_t which)
    -> fuzz::Verdict {
    const int f = frequency_of(which);
    const std::chrono::year_month_day issue{std::chrono::year{2030} / 3 / 15};
    const Date start = to_date(issue);
    const Date first = to_date(back(issue, -12 / f));
    const Date mature = to_date(back(issue, -12 * static_cast<int>(years)));
    const double coupon = static_cast<double>(c) / 100.0;
    const double yld = static_cast<double>(y) / 100.0;
    const auto basis = DayCount::thirty_360;
    const auto plain = finance::bond_price(start, mature, coupon, yld, 100.0, f, basis);
    const auto head = odd_first_price(start, mature, start, first, coupon, yld, 100.0, f, basis);
    const Date last = to_date(back(issue, -12 * static_cast<int>(years) + 12 / f));
    const auto tail = odd_last_price(start, mature, last, coupon, yld, 100.0, f, basis);
    if (!plain || !head || !tail || !close(*head, *plain, 1e-10) || !close(*tail, *plain, 1e-10)) {
        return std::format("odd {} {} against {}", head.value_or(-1), tail.value_or(-1),
                           plain.value_or(-1));
    }
    const auto y1 = odd_first_yield(start, mature, start, first, coupon, *head, 100.0, f, basis);
    const auto y2 = odd_last_yield(start, mature, last, coupon, *tail, 100.0, f, basis);
    if (!y1 || !y2 || !close(*y1, yld, 1e-9) || !close(*y2, yld, 1e-9)) {
        return "odd yields";
    }
    const auto down = finance::bond_price(start, mature, coupon, yld - 5e-5, 100.0, f, basis);
    const auto up = finance::bond_price(start, mature, coupon, yld + 5e-5, 100.0, f, basis);
    const auto one = dv01(start, mature, coupon, yld, 100.0, f, basis);
    const auto other = pv01(start, mature, coupon, yld, 100.0, f, basis);
    const auto duration = duration_from_price(start, mature, coupon, yld, 100.0, f, basis);
    const auto modified = finance::bond_mduration(start, mature, coupon, yld, f, basis);
    return down && up && one && other && close(*one, *down - *up, 1e-10) && *other > 0.0 &&
                   std::abs(*other - *one) <= 1e-2 * *one && duration && modified &&
                   close(*duration, *modified, 1e-5)
               ? fuzz::pass()
               : fuzz::Verdict{"sensitivities"};
}

auto curves(std::int64_t rate_, const std::vector<std::int64_t>& v, std::int64_t spread)
    -> fuzz::Verdict {
    const double r = static_cast<double>(rate_) / 1000.0;
    const auto df = [r](double t) { return std::exp(-r * t); };
    Doubles times;
    Doubles amounts;
    double t = 0.0;
    for (const std::int64_t x : v) {
        t += 0.5;
        times.push_back(t);
        amounts.push_back(static_cast<double>(x));
    }
    const auto all = effective_duration(times, amounts, df);
    const Doubles keys{1.0, 2.0, 5.0};
    const auto parts = key_rate_durations(times, amounts, df, keys);
    double value = 0.0;
    double weighted = 0.0;
    for (std::size_t i = 0; i < times.size(); ++i) {
        value += amounts.at(i) * df(times.at(i));
        weighted += times.at(i) * amounts.at(i) * df(times.at(i));
    }
    if (!all || !parts || !close(*all, weighted / value, 1e-6) ||
        !close(parts->at(0) + parts->at(1) + parts->at(2), *all, 1e-6)) {
        return "duration";
    }
    const double s = static_cast<double>(spread) / 1000.0;
    double target = 0.0;
    for (std::size_t i = 0; i < times.size(); ++i) {
        target += amounts.at(i) * df(times.at(i)) * std::exp(-s * times.at(i));
    }
    const auto z = z_spread(times, amounts, df, target);
    return z && std::abs(*z - s) <= 1e-9 ? fuzz::pass()
                                         : fuzz::Verdict{std::format("spread {} for {}",
                                                                     z.value_or(-9), s)};
}

auto at_maturity(std::int64_t held, std::int64_t left, std::int64_t c, std::int64_t y)
    -> fuzz::Verdict {
    const Date issue{45'000};
    const Date settle{issue.serial + held};
    const Date mature{settle.serial + left};
    const double coupon = static_cast<double>(c) / 1000.0;
    const double yld = static_cast<double>(y) / 1000.0;
    const auto basis = DayCount::actual_365;
    const auto price = price_mat(settle, mature, issue, coupon, yld, basis);
    const auto accrued = accrint_mat(issue, settle, coupon, basis);
    if (!price || !accrued ||
        !close(*accrued, 100.0 * coupon * static_cast<double>(held) / 365.0, 1e-12)) {
        return "accrued";
    }
    const double redeem = 100.0 * (1.0 + coupon * static_cast<double>(held + left) / 365.0);
    if (!close((*price + *accrued) * (1.0 + yld * static_cast<double>(left) / 365.0), redeem,
               1e-12)) {
        return "price_mat";
    }
    const auto back_ = yield_mat(settle, mature, issue, coupon, *price, basis);
    return back_ && std::abs(*back_ - yld) <= 1e-9 ? fuzz::pass() : fuzz::Verdict{"yield_mat"};
}

auto conversions(std::int64_t rate_, std::int64_t time, std::int64_t from, std::int64_t to)
    -> fuzz::Verdict {
    const double r = static_cast<double>(rate_) / 1000.0;
    const double t = static_cast<double>(time) / 4.0;
    const int m = static_cast<int>(from);
    const int k = static_cast<int>(to);
    const auto compound = simple_to_compound(r, t);
    const auto converted = nominal_convert(r, m, k);
    if (!compound || !converted) {
        return "refused";
    }
    const auto simple = compound_to_simple(*compound, t);
    if (!simple || std::abs(*simple - r) > 1e-9 ||
        !close(std::pow(1.0 + *compound, t), 1.0 + r * t, 1e-12) ||
        !close(std::pow(1.0 + *converted / k, k), std::pow(1.0 + r / m, m), 1e-10)) {
        return "not the same growth";
    }
    const auto semi = annual_to_semiannual_nominal(r);
    const auto yearly = semi ? semiannual_to_annual_nominal(*semi) : Result<double>{};
    return yearly && std::abs(*yearly - r) <= 1e-12 ? fuzz::pass() : fuzz::Verdict{"semiannual"};
}

auto floating(const Doubles& forwards, std::int64_t margin) -> fuzz::Verdict {
    const Doubles accruals(forwards.size(), 0.25);
    Doubles factors;
    double d = 1.0;
    double annuity = 0.0;
    for (const double f : forwards) {
        d /= 1.0 + 0.25 * f;
        factors.push_back(d);
        annuity += 0.25 * d;
    }
    const double m = static_cast<double>(margin) / 1000.0;
    const auto value = frn_value(accruals, forwards, factors, m);
    // At no margin a floater is worth its face; a margin adds its annuity.
    return value && close(*value, 100.0 * (1.0 + m * annuity), 1e-12)
               ? fuzz::pass()
               : fuzz::Verdict{"floating rate note"};
}

auto loans(std::int64_t r, std::int64_t n, std::int64_t p) -> fuzz::Verdict {
    const auto exact_rate = BigRational::from_int(r).divide(BigRational::from_int(1000));
    if (!exact_rate) {
        return "rate";
    }
    const double rate_ = static_cast<double>(r) / 1000.0;
    const double loan = static_cast<double>(p);
    const auto s = amortizing_schedule(loan, rate_, n);
    const auto payment =
        finance::pmt(*exact_rate, n, BigRational::from_int(p), BigRational::from_int(0));
    if (!s || !payment || !close(s->payment, -payment->to_double(), 1e-10)) {
        return "payment";
    }
    for (std::int64_t k = 1; k <= n; ++k) {
        const auto interest = finance::ipmt(*exact_rate, k, n, BigRational::from_int(p),
                                            BigRational::from_int(0));
        const auto principal = finance::ppmt(*exact_rate, k, n, BigRational::from_int(p),
                                             BigRational::from_int(0));
        const auto i = static_cast<std::size_t>(k - 1);
        if (!interest || !principal ||
            std::abs(s->interest.at(i) + interest->to_double()) > 1e-9 * loan ||
            std::abs(s->principal.at(i) + principal->to_double()) > 1e-9 * loan) {
            return std::format("period {}", k);
        }
    }
    return s->balance.back() == 0.0 ? fuzz::pass() : fuzz::Verdict{"not repaid"};
}

}  // namespace

auto main() -> int {
    constexpr double inf = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const auto serials = fuzz::one_of(std::vector<std::int64_t>{
        std::numeric_limits<std::int64_t>::min(), -693'594, 0, 45'000, 45'090, 45'400, 46'000,
        60'000, 2'958'465, std::numeric_limits<std::int64_t>::max()});
    const auto frequencies = fuzz::one_of(std::vector<std::int64_t>{0, 1, 2, 4});
    const auto reals = fuzz::one_of(Doubles{-inf, inf, nan, -1e300, 1e300, -1.0, -0.5, 0.0,
                                            1e-300, 0.05, 0.5, 1.0, 100.0});
    const auto lists = fuzz::vectors_of(reals, 0, 4);
    const auto ordered = fuzz::vectors_of(fuzz::one_of(Doubles{0.5, 1.0, 2.0, 5.0, nan, 1e300}),
                                          0, 4);
    const auto counts = fuzz::one_of(std::vector<std::int64_t>{
        std::numeric_limits<std::int64_t>::min(), 0, 1, 2, 12, 360, 100'000, 100'001});
    const auto bases = fuzz::integers(0, 4);

    // Dates only, then dates and a few numbers.
    const auto dated = [](auto f) {
        return [f](std::int64_t s, std::int64_t m, std::int64_t fr, std::int64_t b) {
            return f(Date{s}, Date{m}, static_cast<int>(fr), basis_of(b));
        };
    };
    const auto discounting = [](double r) {
        return std::function<double(double)>{[r](double t) { return std::exp(-r * t); }};
    };
    const auto serial_of = [](const Result<Date>& d) {
        return d.transform([](const Date& x) { return x.serial; });
    };

    return fuzz::Suite("fuzz: nimblecas.fixedincome", 200)
        .function("dv01", dated([](auto s, auto m, int f, DayCount b) {
                      return dv01(s, m, 0.05, 0.04, 100.0, f, b);
                  }),
                  serials, serials, frequencies, bases)
        .function("pv01", dated([](auto s, auto m, int f, DayCount b) {
                      return pv01(s, m, 0.05, 0.04, 100.0, f, b);
                  }),
                  serials, serials, frequencies, bases)
        .function("duration_from_price",
                  [](double c, double y, double red, double dy) {
                      return duration_from_price(Date{45'000}, Date{46'000}, c, y, red, 2,
                                                 DayCount::actual_365, dy);
                  },
                  reals, reals, reals, reals)
        .function("effective_duration",
                  [discounting](const Doubles& t, double a, std::int64_t extra, double r,
                                double bump) {
                      const Doubles amounts(t.size() + static_cast<std::size_t>(extra), a);
                      return effective_duration(t, amounts, discounting(r), bump);
                  },
                  ordered, reals, fuzz::one_of(std::vector<std::int64_t>{0, 0, 0, 1}),
                  fuzz::one_of(Doubles{0.0, 0.05, -1e300}),
                  fuzz::one_of(Doubles{1e-4, 1e-4, 0.0, nan, 1e300}))
        .function("key_rate_durations",
                  [discounting](const Doubles& t, double a, double r, const Doubles& k) {
                      return key_rate_durations(t, Doubles(t.size(), a), discounting(r), k);
                  },
                  ordered, reals, fuzz::one_of(Doubles{0.0, 0.05, nan}), ordered)
        .function("cfdates",
                  [](std::int64_t s, std::int64_t m, std::int64_t f) {
                      return cfdates(Date{s}, Date{m}, static_cast<int>(f))
                          .transform([](const std::vector<Date>& d) { return d.size(); });
                  },
                  serials, serials, frequencies)
        .function("cfamounts",
                  [](std::int64_t s, std::int64_t m, double c, double face, double red,
                     std::int64_t issue) {
                      return cfamounts(Date{s}, Date{m}, c, 2, DayCount::actual_365, face, red,
                                       Date{issue})
                          .transform([](const DatedCashflows& d) { return d.amounts; });
                  },
                  serials, serials, reals, reals, reals, serials)
        .function("coup_pcd",
                  [serial_of](std::int64_t s, std::int64_t m, std::int64_t f) {
                      return serial_of(coup_pcd(Date{s}, Date{m}, static_cast<int>(f)));
                  },
                  serials, serials, frequencies)
        .function("coup_ncd",
                  [serial_of](std::int64_t s, std::int64_t m, std::int64_t f) {
                      return serial_of(coup_ncd(Date{s}, Date{m}, static_cast<int>(f)));
                  },
                  serials, serials, frequencies)
        .function("coup_days_bs", dated([](auto s, auto m, int f, DayCount b) {
                      return coup_days_bs(s, m, f, b);
                  }),
                  serials, serials, frequencies, bases)
        .function("coup_days_nc", dated([](auto s, auto m, int f, DayCount b) {
                      return coup_days_nc(s, m, f, b);
                  }),
                  serials, serials, frequencies, bases)
        .function("coup_days", dated([](auto s, auto m, int f, DayCount b) {
                      return coup_days(s, m, f, b);
                  }),
                  serials, serials, frequencies, bases)
        .function("odd_first_price",
                  [](std::int64_t s, std::int64_t m, std::int64_t i, std::int64_t fc, double c,
                     double y) {
                      return odd_first_price(Date{s}, Date{m}, Date{i}, Date{fc}, c, y, 100.0, 2,
                                             DayCount::actual_365);
                  },
                  // 2023-04-20; maturity 2025-09-15; issue 2023-03-15; first coupon 2023-09-15.
                  fuzz::one_of(std::vector<std::int64_t>{45'036, 45'036, 0, 2'958'465}),
                  fuzz::one_of(std::vector<std::int64_t>{45'915, 45'915, 45'000, 2'958'465}),
                  fuzz::one_of(std::vector<std::int64_t>{45'000, 45'000, -693'594}),
                  fuzz::one_of(std::vector<std::int64_t>{45'184, 45'184, 45'050}), reals, reals)
        .function("odd_first_yield",
                  [](std::int64_t s, std::int64_t m, double c, double p) {
                      return odd_first_yield(Date{s}, Date{m}, Date{45'000}, Date{45'200}, c, p,
                                             100.0, 2, DayCount::actual_365);
                  },
                  serials, serials, reals, reals)
        .function("odd_last_price",
                  [](std::int64_t s, std::int64_t m, std::int64_t l, double c, double y) {
                      return odd_last_price(Date{s}, Date{m}, Date{l}, c, y, 100.0, 2,
                                            DayCount::actual_365);
                  },
                  serials, serials, serials, reals, reals)
        .function("odd_last_yield",
                  [](std::int64_t s, std::int64_t m, double c, double p) {
                      return odd_last_yield(Date{s}, Date{m}, Date{45'000}, c, p, 100.0, 2,
                                            DayCount::actual_365);
                  },
                  serials, serials, reals, reals)
        .function("price_mat",
                  [](std::int64_t s, std::int64_t m, std::int64_t i, double c, double y) {
                      return price_mat(Date{s}, Date{m}, Date{i}, c, y, DayCount::actual_365);
                  },
                  serials, serials, serials, reals, reals)
        .function("yield_mat",
                  [](std::int64_t s, std::int64_t m, std::int64_t i, double c, double p) {
                      return yield_mat(Date{s}, Date{m}, Date{i}, c, p, DayCount::actual_365);
                  },
                  serials, serials, serials, reals, reals)
        .function("accrint_mat",
                  [](std::int64_t i, std::int64_t s, double c, double par) {
                      return accrint_mat(Date{i}, Date{s}, c, DayCount::thirty_360, par);
                  },
                  serials, serials, reals, reals)
        .function("z_spread",
                  [discounting](const Doubles& t, double a, double target) {
                      return z_spread(t, Doubles(t.size(), a), discounting(0.03), target);
                  },
                  ordered, reals, reals)
        .function("simple_to_compound",
                  [](double a, double b) { return simple_to_compound(a, b); }, reals, reals)
        .function("compound_to_simple",
                  [](double a, double b) { return compound_to_simple(a, b); }, reals, reals)
        .function("nominal_convert",
                  [](double r, std::int64_t a, std::int64_t b) {
                      return nominal_convert(r, static_cast<int>(a), static_cast<int>(b));
                  },
                  reals, fuzz::integers(-1, 12), fuzz::integers(-1, 12))
        .function("annual_to_semiannual_nominal",
                  [](double r) { return annual_to_semiannual_nominal(r); }, reals)
        .function("semiannual_to_annual_nominal",
                  [](double r) { return semiannual_to_annual_nominal(r); }, reals)
        .function("frn_value",
                  [](const Doubles& a, const Doubles& f, double margin, double notional) {
                      return frn_value(a, f, a, margin, notional);
                  },
                  lists, lists, reals, reals)
        .function("amortizing_schedule",
                  [](double p, double r, std::int64_t n) {
                      return amortizing_schedule(p, r, n).transform(
                          [](const AmortizationSchedule& s) {
                              return s.balance.empty()
                                         ? Doubles{}
                                         : Doubles{s.payment, s.interest.back(),
                                                   s.principal.front(), s.balance.front()};
                          });
                  },
                  reals, reals, counts)
        .law("coupons", coupons, fuzz::integers(1000, 100'000), fuzz::integers(1, 4000),
             fuzz::integers(0, 2), bases)
        .law("odd_periods", odd_periods, fuzz::integers(2, 30), fuzz::integers(0, 15),
             fuzz::integers(1, 20), fuzz::integers(0, 2))
        .law("curves", curves, fuzz::integers(-20, 150),
             fuzz::vectors_of(fuzz::integers(1, 1000), 1, 20), fuzz::integers(-50, 500))
        .law("at_maturity", at_maturity, fuzz::integers(0, 500), fuzz::integers(1, 500),
             fuzz::integers(0, 200), fuzz::integers(0, 200))
        .law("conversions", conversions, fuzz::integers(1, 500), fuzz::integers(1, 120),
             fuzz::integers(1, 12), fuzz::integers(1, 12))
        .law("floating", floating,
             fuzz::vectors_of(fuzz::one_of(Doubles{0.0, 0.01, 0.05, 0.2}), 1, 12),
             fuzz::integers(-20, 50))
        .law("loans", loans, fuzz::integers(1, 300), fuzz::integers(1, 18),
             fuzz::integers(1, 1'000'000))
        .run();
}
