// The implementation of nimblecas.fixedincome.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fixedincome;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.finance;
import nimblecas.finance.date;

namespace nimblecas::fixedincome {

// Reuse finance's calendar types throughout the implementation (they are exported from
// nimblecas.finance; the interface above already spells them out as finance::Date / DayCount).
using finance::Date;
using finance::DayCount;

namespace {

// DoS guards. kMaxPeriods bounds vector-producing loops (amortization, cashflow counts); a bond
// with > 100000 coupons (or an absurd tenor) is refused rather than allocated. kMaxCoupons bounds
// the schedule-generation walk (250 years of monthly coupons is already absurd for a bond).
inline constexpr std::int64_t kMaxPeriods = 100'000;
inline constexpr int kMaxCoupons = 4000;

[[nodiscard]] auto is_leap(int y) -> bool { return (y % 4 == 0 && y % 100 != 0) || y % 400 == 0; }

[[nodiscard]] auto days_in_month(int y, int m) -> int {
    static constexpr std::array<int, 12> base{31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    if (m == 2 && is_leap(y)) { return 29; }
    return base[static_cast<std::size_t>(m - 1)];
}

// Add `months` (may be negative) to a date, clamping the day to the target month length. Mirrors
// finance's internal add_months so quasi-coupon anchors never drift through a short month.
[[nodiscard]] auto add_months(const Date& d, int months) -> Date {
    const auto [y, m, day] = d.ymd();
    const int total = (y * 12 + (m - 1)) + months;
    int ny = total / 12;
    int nm = total % 12;
    if (nm < 0) { nm += 12; --ny; }
    const int clamped = std::min(day, days_in_month(ny, nm + 1));
    return Date::of(ny, nm + 1, clamped).value_or(Date{d.serial});
}

[[nodiscard]] auto on_calendar(std::initializer_list<Date> dates) -> bool {
    const auto first = Date::of(1, 1, 1);
    const auto last = Date::of(9999, 12, 31);
    return first && last && std::ranges::all_of(dates, [&](const Date& d) {
        return d.serial >= first->serial && d.serial <= last->serial;
    });
}

[[nodiscard]] auto all_finite(std::initializer_list<double> values) -> bool {
    return std::ranges::all_of(values, [](double v) { return std::isfinite(v); });
}

[[nodiscard]] auto finite_result(double value) -> Result<double> {
    if (std::isnan(value)) { return make_error<double>(MathError::domain_error); }
    if (std::isinf(value)) { return make_error<double>(MathError::overflow); }
    return value;
}

[[nodiscard]] auto valid_frequency(int f) -> bool { return f == 1 || f == 2 || f == 4; }
[[nodiscard]] auto step_months(int frequency) -> int { return 12 / frequency; }

// year_fraction(a, b, basis) as a double, propagating the finance error. Requires b >= a.
[[nodiscard]] auto yf(const Date& a, const Date& b, DayCount basis) -> Result<double> {
    return finance::year_fraction(a, b, basis).and_then([&](const auto& r) -> Result<double> { return r.to_double(); });
}

// The coupon period [pcd, ncd) containing `settlement` on the grid anchored at `anchor` stepping
// `step` months, with pcd <= settlement < ncd. The scan is bounded by kMaxCoupons each way.
[[nodiscard]] auto period_around(const Date& anchor, int step, const Date& settlement)
    -> Result<std::pair<Date, Date>> {
    if (add_months(anchor, 0).serial <= settlement.serial) {
        int k = 0;
        while (add_months(anchor, step * (k + 1)).serial <= settlement.serial) {
            if (++k > kMaxCoupons) { return make_error<std::pair<Date, Date>>(MathError::domain_error); }
        }
        return std::pair<Date, Date>{add_months(anchor, step * k), add_months(anchor, step * (k + 1))};
    }
    int k = 0;
    while (add_months(anchor, step * k).serial > settlement.serial) {
        if (-(--k) > kMaxCoupons) { return make_error<std::pair<Date, Date>>(MathError::domain_error); }
    }
    return std::pair<Date, Date>{add_months(anchor, step * k), add_months(anchor, step * (k + 1))};
}

// Ascending regular coupon dates strictly after `settlement`, up to and including `maturity`, on
// the grid anchored at `maturity` stepping back `step` months.
[[nodiscard]] auto regular_dates_after(const Date& settlement, const Date& maturity, int step)
    -> Result<std::vector<Date>> {
    std::vector<Date> dates{};
    int k = 0;
    Date c = maturity;
    while (c.serial > settlement.serial) {
        dates.push_back(c);
        if (++k > kMaxCoupons) { return make_error<std::vector<Date>>(MathError::domain_error); }
        c = add_months(maturity, -step * k);
    }
    std::ranges::reverse(dates);
    return dates;
}

// Dirty price per 100 (or absolute) of dated cashflows discounted at yield `yield` compounded
// `frequency`/yr, with the "uniform-period" exponent year_fraction(settlement, date)*frequency.
[[nodiscard]] auto dirty_price(std::span<const Date> dates, std::span<const double> amounts,
                               const Date& settlement, double yield, int frequency, DayCount basis)
    -> Result<double> {
    const double periodic = yield / static_cast<double>(frequency);
    const double base = 1.0 + periodic;
    if (base <= 0.0) { return make_error<double>(MathError::domain_error); }  // (1+y/f)^t undefined
    double price = 0.0;
    return try_for_each(std::views::iota(0UZ, dates.size()), [&](std::size_t i) -> Result<void> {
        if (dates[i].serial < settlement.serial) { return make_error<void>(MathError::domain_error); }
        return yf(settlement, dates[i], basis).and_then([&](const auto& t) -> Result<void> {
            const double exponent = t * static_cast<double>(frequency);
            const double pw = std::pow(base, exponent);
            if (!std::isfinite(pw) || pw == 0.0) { return make_error<void>(MathError::domain_error); }
            price += amounts[i] / pw;
            return {};
        });
    }).and_then([&]() -> Result<double> {
        if (!std::isfinite(price)) { return make_error<double>(MathError::domain_error); }
        return std::move(price);
    });
}

// 30/360-family day count as an exact integer (mirrors finance::year_fraction's 30/360 numerator).
[[nodiscard]] auto days_thirty_360(const Date& a, const Date& b, bool european) -> std::int64_t {
    const auto [y1, m1, d1raw] = a.ymd();
    const auto [y2, m2, d2raw] = b.ymd();
    const int d1 = std::min(d1raw, 30);
    int d2 = d2raw;
    if (european) {
        d2 = std::min(d2, 30);
    } else if (d2 == 31 && d1 == 30) {
        d2 = 30;
    }
    return 360LL * (y2 - y1) + 30LL * (m2 - m1) + (d2 - d1);
}

// Period-boundary days (bs = to settlement, nc = from settlement) under a basis. 30/360 uses the
// exact 30/360 count; actual bases use calendar days. Both give exact integers.
[[nodiscard]] auto period_days_bs(const Date& pcd, const Date& settlement, DayCount basis)
    -> std::int64_t {
    switch (basis) {
        case DayCount::thirty_360:  return days_thirty_360(pcd, settlement, false);
        case DayCount::thirty_360e: return days_thirty_360(pcd, settlement, true);
        default:                    return settlement.serial - pcd.serial;  // actual calendar days
    }
}

[[nodiscard]] auto period_days_nc(const Date& settlement, const Date& ncd, DayCount basis)
    -> std::int64_t {
    switch (basis) {
        case DayCount::thirty_360:  return days_thirty_360(settlement, ncd, false);
        case DayCount::thirty_360e: return days_thirty_360(settlement, ncd, true);
        default:                    return ncd.serial - settlement.serial;
    }
}

// --- Bracketed root-finder (local copies of finance's private Brent + bracket search) ----------

template <typename F>
[[nodiscard]] auto brent(F&& f, double a, double b, double tol, int max_iter) -> Result<double> {
    double fa = f(a);
    double fb = f(b);
    if (!std::isfinite(fa) || !std::isfinite(fb)) { return make_error<double>(MathError::domain_error); }
    if (fa == 0.0) { return a; }
    if (fb == 0.0) { return b; }
    if ((fa > 0.0) == (fb > 0.0)) { return make_error<double>(MathError::not_converged); }
    if (std::abs(fa) < std::abs(fb)) { std::swap(a, b); std::swap(fa, fb); }
    double c = a;
    double fc = fa;
    double d = b - a;
    double e = d;
    for (int iter = 0; iter < max_iter; ++iter) {
        if (std::abs(fc) < std::abs(fb)) {
            a = b; b = c; c = a;
            fa = fb; fb = fc; fc = fa;
        }
        const double tol1 = 2.0 * std::numeric_limits<double>::epsilon() * std::abs(b) + 0.5 * tol;
        const double xm = 0.5 * (c - b);
        if (std::abs(xm) <= tol1 || fb == 0.0) { return b; }
        if (std::abs(e) >= tol1 && std::abs(fa) > std::abs(fb)) {
            const double s = fb / fa;
            double p = 0.0;
            double q = 0.0;
            if (a == c) {
                p = 2.0 * xm * s;
                q = 1.0 - s;
            } else {
                const double qq = fa / fc;
                const double r = fb / fc;
                p = s * (2.0 * xm * qq * (qq - r) - (b - a) * (r - 1.0));
                q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if (p > 0.0) { q = -q; }
            p = std::abs(p);
            if (2.0 * p < std::min(3.0 * xm * q - std::abs(tol1 * q), std::abs(e * q))) {
                e = d; d = p / q;
            } else {
                d = xm; e = d;
            }
        } else {
            d = xm; e = d;
        }
        a = b; fa = fb;
        b += (std::abs(d) > tol1) ? d : (xm > 0.0 ? tol1 : -tol1);
        fb = f(b);
        if (!std::isfinite(fb)) { return make_error<double>(MathError::domain_error); }
        if ((fb > 0.0) == (fc > 0.0)) { c = a; fc = fa; d = b - a; e = d; }
    }
    return make_error<double>(MathError::not_converged);
}

template <typename F>
[[nodiscard]] auto bracket_and_solve(F&& f, double guess) -> Result<double> {
    const double f0 = f(guess);
    if (!std::isfinite(f0)) { return make_error<double>(MathError::domain_error); }
    if (f0 == 0.0) { return guess; }
    for (int i = 0; i < 128; ++i) {
        const double stepv = 1e-4 * std::exp2(static_cast<double>(i) * 0.5);
        const double lo = std::max(guess - stepv, -0.999999999);
        const double hi = guess + stepv;
        const double flo = f(lo);
        if (std::isfinite(flo) && (flo > 0.0) != (f0 > 0.0)) {
            return brent(f, lo, guess, 1e-15, 200);
        }
        const double fhi = f(hi);
        if (std::isfinite(fhi) && (fhi > 0.0) != (f0 > 0.0)) {
            return brent(f, guess, hi, 1e-15, 200);
        }
    }
    return make_error<double>(MathError::not_converged);
}

// Triangular (tent) weight of key tenor `j` at time t: 1 at key_tenors[j], linear to 0 at the
// neighbours, and FLAT (==1) beyond the first/last tenor. Over strictly-increasing tenors the
// tents form a partition of unity (sum_j == 1 for every t).
[[nodiscard]] auto tent_weight(double t, std::span<const double> key_tenors, std::size_t j)
    -> double {
    const std::size_t n = key_tenors.size();
    const double kj = key_tenors[j];
    if (n == 1) { return 1.0; }
    if (j == 0) {
        if (t <= kj) { return 1.0; }
        const double right = key_tenors[1];
        return t >= right ? 0.0 : (right - t) / (right - kj);
    }
    if (j == n - 1) {
        if (t >= kj) { return 1.0; }
        const double left = key_tenors[j - 1];
        return t <= left ? 0.0 : (t - left) / (kj - left);
    }
    const double left = key_tenors[j - 1];
    const double right = key_tenors[j + 1];
    if (t <= left || t >= right) { return 0.0; }
    return t <= kj ? (t - left) / (kj - left) : (right - t) / (right - kj);
}

}  // namespace

// --- A. Sensitivities -------------------------------------------------------

auto dv01(const Date& settlement, const Date& maturity, double coupon_rate, double yield,
          double redemption, int frequency, DayCount basis) -> Result<double> {
    constexpr double half_bp = 0.5e-4;
    return finance::bond_price(settlement, maturity, coupon_rate, yield + half_bp, redemption,
                                    frequency, basis).and_then([&](const auto& p_up) -> Result<double> {
        return finance::bond_price(settlement, maturity, coupon_rate, yield - half_bp, redemption,
                                        frequency, basis).and_then([&](const auto& p_dn) -> Result<double> {
            // Central ±½bp reprice spans exactly 1bp, so -(dP/dy)*1e-4 == P(y-½bp) - P(y+½bp).
            return finite_result(p_dn - p_up);
        });
    });
}

auto pv01(const Date& settlement, const Date& maturity, double coupon_rate, double yield,
          double redemption, int frequency, DayCount basis) -> Result<double> {
    return finance::bond_price(settlement, maturity, coupon_rate, yield, redemption, frequency,
                                  basis).and_then([&](const auto& p0) -> Result<double> {
        return finance::bond_price(settlement, maturity, coupon_rate, yield + 1e-4, redemption,
                                      frequency, basis).and_then([&](const auto& p1) -> Result<double> {
            return finite_result(p0 - p1);  // one-sided price value of +1bp
        });
    });
}

auto duration_from_price(const Date& settlement, const Date& maturity, double coupon_rate,
                         double yield, double redemption, int frequency, DayCount basis, double dy)
    -> Result<double> {
    if (!(dy > 0.0)) { return make_error<double>(MathError::domain_error); }
    return finance::bond_price(settlement, maturity, coupon_rate, yield, redemption, frequency,
                                  basis).and_then([&](const auto& p0) -> Result<double> {
        if (p0 == 0.0) { return make_error<double>(MathError::division_by_zero); }
        return finance::bond_price(settlement, maturity, coupon_rate, yield + dy, redemption,
                                        frequency, basis).and_then([&](const auto& p_up) -> Result<double> {
            return finance::bond_price(settlement, maturity, coupon_rate, yield - dy, redemption,
                                            frequency, basis).and_then([&](const auto& p_dn) -> Result<double> {
                return finite_result((p_dn - p_up) / (2.0 * p0 * dy));  // effective duration, years
            });
        });
    });
}

auto effective_duration(std::span<const double> times, std::span<const double> amounts,
                        const std::function<double(double)>& df, double bump) -> Result<double> {
    if (!df) {
        return make_error<double>(MathError::domain_error);
    }
    if (times.size() != amounts.size() || times.empty() ||
        static_cast<std::int64_t>(times.size()) > kMaxPeriods || !(bump > 0.0)) {
        return make_error<double>(MathError::domain_error);
    }
    double base = 0.0;
    double up = 0.0;
    double dn = 0.0;
    for (std::size_t i = 0; i < times.size(); ++i) {
        const double d = df(times[i]);
        if (!std::isfinite(d)) { return make_error<double>(MathError::domain_error); }
        base += amounts[i] * d;
        up += amounts[i] * d * std::exp(-bump * times[i]);
        dn += amounts[i] * d * std::exp(+bump * times[i]);
    }
    if (base == 0.0) { return make_error<double>(MathError::division_by_zero); }
    const double result = -(up - dn) / (2.0 * base * bump);
    if (!std::isfinite(result)) { return make_error<double>(MathError::domain_error); }
    return result;
}

auto key_rate_durations(std::span<const double> times, std::span<const double> amounts,
                        const std::function<double(double)>& df, std::span<const double> key_tenors,
                        double bump) -> Result<std::vector<double>> {
    if (!df) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    if (times.size() != amounts.size() || times.empty() || key_tenors.empty() ||
        static_cast<std::int64_t>(times.size()) > kMaxPeriods ||
        static_cast<std::int64_t>(key_tenors.size()) > kMaxPeriods || !(bump > 0.0)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    for (std::size_t j = 1; j < key_tenors.size(); ++j) {
        if (!(key_tenors[j] > key_tenors[j - 1])) {  // strictly increasing (partition of unity)
            return make_error<std::vector<double>>(MathError::domain_error);
        }
    }
    // Precompute base discount factors once.
    std::vector<double> dfs(times.size());
    double base = 0.0;
    for (std::size_t i = 0; i < times.size(); ++i) {
        const double d = df(times[i]);
        if (!std::isfinite(d)) { return make_error<std::vector<double>>(MathError::domain_error); }
        dfs[i] = d;
        base += amounts[i] * d;
    }
    if (base == 0.0) { return make_error<std::vector<double>>(MathError::division_by_zero); }
    std::vector<double> krd(key_tenors.size());
    for (std::size_t j = 0; j < key_tenors.size(); ++j) {
        double up = 0.0;
        double dn = 0.0;
        for (std::size_t i = 0; i < times.size(); ++i) {
            const double w = tent_weight(times[i], key_tenors, j);
            const double shift = w * bump * times[i];
            up += amounts[i] * dfs[i] * std::exp(-shift);
            dn += amounts[i] * dfs[i] * std::exp(+shift);
        }
        const double val = -(up - dn) / (2.0 * base * bump);
        if (!std::isfinite(val)) { return make_error<std::vector<double>>(MathError::domain_error); }
        krd[j] = val;
    }
    return krd;
}

// --- B. Dated cashflow schedule ---------------------------------------------

auto cfdates(const Date& settlement, const Date& maturity, int frequency)
    -> Result<std::vector<Date>> {
    if (!on_calendar({settlement, maturity})) {
        return make_error<std::vector<Date>>(MathError::domain_error);
    }
    if (!valid_frequency(frequency) || maturity.serial <= settlement.serial) {
        return make_error<std::vector<Date>>(MathError::domain_error);
    }
    return regular_dates_after(settlement, maturity, step_months(frequency));
}

auto cfamounts(const Date& settlement, const Date& maturity, double coupon_rate, int frequency,
               DayCount basis, double face, double redemption, std::optional<Date> issue)
    -> Result<DatedCashflows> {
    if (!on_calendar({settlement, maturity, issue.value_or(settlement)}) ||
        !all_finite({coupon_rate, face, redemption})) {
        return make_error<DatedCashflows>(MathError::domain_error);
    }
    if (!valid_frequency(frequency) || maturity.serial <= settlement.serial || face < 0.0) {
        return make_error<DatedCashflows>(MathError::domain_error);
    }
    const int step = step_months(frequency);
    return regular_dates_after(settlement, maturity, step).and_then([&](const auto& dates) -> Result<DatedCashflows> {
        if (dates.empty()) { return make_error<DatedCashflows>(MathError::domain_error); }
        const double redeem = redemption < 0.0 ? face : redemption;
        const double regular = face * coupon_rate / static_cast<double>(frequency);
        DatedCashflows out{};
        out.dates = dates;
        out.amounts.assign(dates.size(), regular);
        // Odd first (stub) coupon: prorate over its accrual start → first payment. accrual_start is the
        // issue date when it falls after the prior quasi-coupon (a genuine stub), else the quasi-coupon.
        const auto branch = [&]() -> Result<void> {
            if (issue.has_value()) {
                const Date first = dates.front();
                const Date prior_quasi = add_months(first, -step);
                const Date accrual_start = issue->serial > prior_quasi.serial ? *issue : prior_quasi;
                if (accrual_start.serial > first.serial) {
                    return make_error<void>(MathError::domain_error);  // issue after first coupon
                }
                return yf(accrual_start, first, basis).transform([&](const auto& frac) { out.amounts.front() = face * coupon_rate * frac; });
            }
            return {};
        };
        return branch().and_then([&]() -> Result<DatedCashflows> {
            out.amounts.back() += redeem;
            if (!std::ranges::all_of(out.amounts, [](double v) { return std::isfinite(v); })) {
                return make_error<DatedCashflows>(MathError::overflow);
            }
            return std::move(out);
        });
    });
}

// --- C. Coupon-date functions -----------------------------------------------

auto coup_pcd(const Date& settlement, const Date& maturity, int frequency) -> Result<Date> {
    if (!on_calendar({settlement, maturity})) {
        return make_error<Date>(MathError::domain_error);
    }
    if (!valid_frequency(frequency) || maturity.serial <= settlement.serial) {
        return make_error<Date>(MathError::domain_error);
    }
    return period_around(maturity, step_months(frequency), settlement).and_then([&](const auto& p) -> Result<Date> { return p.first; });
}

auto coup_ncd(const Date& settlement, const Date& maturity, int frequency) -> Result<Date> {
    if (!on_calendar({settlement, maturity})) {
        return make_error<Date>(MathError::domain_error);
    }
    if (!valid_frequency(frequency) || maturity.serial <= settlement.serial) {
        return make_error<Date>(MathError::domain_error);
    }
    return period_around(maturity, step_months(frequency), settlement).and_then([&](const auto& p) -> Result<Date> {
        // A settlement exactly on a coupon date has pcd == settlement; the "next" coupon is ncd.
        return p.second;
    });
}

auto coup_days_bs(const Date& settlement, const Date& maturity, int frequency, DayCount basis)
    -> Result<std::int64_t> {
    if (!on_calendar({settlement, maturity})) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    return coup_pcd(settlement, maturity, frequency).and_then([&](const auto& pcd) -> Result<std::int64_t> { return period_days_bs(pcd, settlement, basis); });
}

auto coup_days_nc(const Date& settlement, const Date& maturity, int frequency, DayCount basis)
    -> Result<std::int64_t> {
    if (!on_calendar({settlement, maturity})) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    return coup_ncd(settlement, maturity, frequency).and_then([&](const auto& ncd) -> Result<std::int64_t> { return period_days_nc(settlement, ncd, basis); });
}

auto coup_days(const Date& settlement, const Date& maturity, int frequency, DayCount basis)
    -> Result<std::int64_t> {
    if (!on_calendar({settlement, maturity})) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    if (!valid_frequency(frequency) || maturity.serial <= settlement.serial) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    // 30/360 makes every coupon period exactly 360/frequency days by construction; actual bases
    // report the calendar length of the period around settlement.
    if (basis == DayCount::thirty_360 || basis == DayCount::thirty_360e) {
        return static_cast<std::int64_t>(360 / frequency);
    }
    return period_around(maturity, step_months(frequency), settlement).and_then([&](const auto& p) -> Result<std::int64_t> { return p.second.serial - p.first.serial; });
}

// --- D. Odd-period pricing ---------------------------------------------------

auto odd_first_price(const Date& settlement, const Date& maturity, const Date& issue,
                     const Date& first_coupon, double coupon_rate, double yield, double redemption,
                     int frequency, DayCount basis) -> Result<double> {
    if (!on_calendar({settlement, maturity, issue, first_coupon}) ||
        !all_finite({coupon_rate, yield, redemption})) {
        return make_error<double>(MathError::domain_error);
    }
    if (!valid_frequency(frequency) || maturity.serial <= settlement.serial ||
        first_coupon.serial <= issue.serial || maturity.serial < first_coupon.serial ||
        settlement.serial < issue.serial) {
        return make_error<double>(MathError::domain_error);
    }
    const int step = step_months(frequency);
    const double regular = 100.0 * coupon_rate / static_cast<double>(frequency);
    // Cashflow dates: first_coupon, first_coupon+step, ..., maturity — those strictly after
    // settlement. (For a well-formed bond maturity == first_coupon + k*step.)
    std::vector<Date> dates{};
    std::vector<double> amounts{};
    int k = 0;
    Date c = first_coupon;
    while (c.serial <= maturity.serial) {
        if (c.serial > settlement.serial) {
            dates.push_back(c);
            // The first payment (issue→first_coupon) is the odd/stub coupon.
            if (c.serial == first_coupon.serial) {
                auto frac = yf(issue, first_coupon, basis);
                if (!frac) { return frac; }
                amounts.push_back(100.0 * coupon_rate * *frac);
            } else {
                amounts.push_back(regular);
            }
        }
        if (++k > kMaxCoupons) { return make_error<double>(MathError::domain_error); }
        c = add_months(first_coupon, step * k);
    }
    if (dates.empty()) { return make_error<double>(MathError::domain_error); }
    amounts.back() += redemption;
    return dirty_price(dates, amounts, settlement, yield, frequency, basis).and_then([&](const auto& dirty) -> Result<double> {
        // Accrued: inside the odd first period accrual runs from issue; otherwise from the regular
        // previous coupon (grid anchored at first_coupon).
        Date accrual_start = issue;
        return (settlement.serial >= first_coupon.serial ? period_around(first_coupon, step, settlement).transform([&](const auto& p) { accrual_start = p.first; }) : Result<void>{}).and_then([&] { return yf(accrual_start, settlement, basis); }).and_then([&](const auto& acc) -> Result<double> {
            return finite_result(dirty - 100.0 * coupon_rate * acc);  // clean price
        });
    });
}

auto odd_first_yield(const Date& settlement, const Date& maturity, const Date& issue,
                     const Date& first_coupon, double coupon_rate, double clean_price,
                     double redemption, int frequency, DayCount basis) -> Result<double> {
    if (!std::isfinite(clean_price)) {
        return make_error<double>(MathError::domain_error);
    }
    const auto f = [&](double y) -> double {
        auto p = odd_first_price(settlement, maturity, issue, first_coupon, coupon_rate, y,
                                 redemption, frequency, basis);
        return p ? (*p - clean_price) : std::numeric_limits<double>::quiet_NaN();
    };
    return bracket_and_solve(f, coupon_rate > 0.0 ? coupon_rate : 0.05);
}

auto odd_last_price(const Date& settlement, const Date& maturity, const Date& last_interest,
                    double coupon_rate, double yield, double redemption, int frequency,
                    DayCount basis) -> Result<double> {
    if (!on_calendar({settlement, maturity, last_interest}) ||
        !all_finite({coupon_rate, yield, redemption})) {
        return make_error<double>(MathError::domain_error);
    }
    if (!valid_frequency(frequency) || maturity.serial <= settlement.serial ||
        maturity.serial <= last_interest.serial) {
        return make_error<double>(MathError::domain_error);
    }
    const int step = step_months(frequency);
    const double regular = 100.0 * coupon_rate / static_cast<double>(frequency);
    // Regular coupon dates strictly after settlement, up to and including last_interest (grid
    // anchored at last_interest stepping back), then the odd final payment at maturity.
    std::vector<Date> dates{};
    std::vector<double> amounts{};
    int k = 0;
    Date c = last_interest;
    while (c.serial > settlement.serial) {
        dates.push_back(c);
        amounts.push_back(regular);
        if (++k > kMaxCoupons) { return make_error<double>(MathError::domain_error); }
        c = add_months(last_interest, -step * k);
    }
    std::ranges::reverse(dates);
    std::ranges::reverse(amounts);
    // Odd final coupon covers last_interest → maturity.
    return yf(last_interest, maturity, basis).and_then([&](const auto& final_frac) -> Result<double> {
        dates.push_back(maturity);
        amounts.push_back(100.0 * coupon_rate * final_frac + redemption);
        return dirty_price(dates, amounts, settlement, yield, frequency, basis).and_then([&](const auto& dirty) -> Result<double> {
            // Accrued: within the odd final period accrual runs from last_interest; otherwise from the
            // regular previous coupon on the last_interest-anchored grid.
            Date accrual_start = last_interest;
            return (settlement.serial < last_interest.serial ? period_around(last_interest, step, settlement).transform([&](const auto& p) { accrual_start = p.first; }) : Result<void>{}).and_then([&] { return yf(accrual_start, settlement, basis); }).and_then([&](const auto& acc) -> Result<double> { return finite_result(dirty - 100.0 * coupon_rate * acc); });
        });
    });
}

auto odd_last_yield(const Date& settlement, const Date& maturity, const Date& last_interest,
                    double coupon_rate, double clean_price, double redemption, int frequency,
                    DayCount basis) -> Result<double> {
    if (!std::isfinite(clean_price)) {
        return make_error<double>(MathError::domain_error);
    }
    const auto f = [&](double y) -> double {
        auto p = odd_last_price(settlement, maturity, last_interest, coupon_rate, y, redemption,
                                frequency, basis);
        return p ? (*p - clean_price) : std::numeric_limits<double>::quiet_NaN();
    };
    return bracket_and_solve(f, coupon_rate > 0.0 ? coupon_rate : 0.05);
}

// --- E. Maturity-paying securities ------------------------------------------

auto price_mat(const Date& settlement, const Date& maturity, const Date& issue, double coupon_rate,
               double yield, DayCount basis) -> Result<double> {
    if (!on_calendar({settlement, maturity, issue}) || !all_finite({coupon_rate, yield})) {
        return make_error<double>(MathError::domain_error);
    }
    if (maturity.serial <= settlement.serial || settlement.serial < issue.serial) {
        return make_error<double>(MathError::domain_error);
    }
    // total life issue→maturity
    return yf(issue, maturity, basis).and_then([&](const auto& life) -> Result<double> {
        // settlement→maturity
        return yf(settlement, maturity, basis).and_then([&](const auto& s2m) -> Result<double> {
            // accrued term issue→settlement
            return yf(issue, settlement, basis).and_then([&](const auto& i2s) -> Result<double> {
                const double den = 1.0 + yield * s2m;
                // A non-positive discount denominator (yield below -1/s2m) has no economic meaning and
                // would return a large *negative* "price" as a valid value; refuse it on the railway.
                if (den <= 0.0) { return make_error<double>(MathError::domain_error); }
                const double redemption_plus_interest = 100.0 * (1.0 + coupon_rate * life);
                return finite_result(redemption_plus_interest / den - 100.0 * coupon_rate * i2s);  // clean
            });
        });
    });
}

auto yield_mat(const Date& settlement, const Date& maturity, const Date& issue, double coupon_rate,
               double price, DayCount basis) -> Result<double> {
    if (!on_calendar({settlement, maturity, issue}) || !all_finite({coupon_rate, price})) {
        return make_error<double>(MathError::domain_error);
    }
    if (maturity.serial <= settlement.serial || settlement.serial < issue.serial) {
        return make_error<double>(MathError::domain_error);
    }
    return yf(issue, maturity, basis).and_then([&](const auto& life) -> Result<double> {
        return yf(settlement, maturity, basis).and_then([&](const auto& s2m) -> Result<double> {
            return yf(issue, settlement, basis).and_then([&](const auto& i2s) -> Result<double> {
                if (s2m == 0.0) { return make_error<double>(MathError::division_by_zero); }
                // Invert price_mat: dirty = price + accrued, then yield = (RPI/dirty - 1) / s2m.
                const double dirty = price + 100.0 * coupon_rate * i2s;
                if (dirty == 0.0) { return make_error<double>(MathError::division_by_zero); }
                const double redemption_plus_interest = 100.0 * (1.0 + coupon_rate * life);
                return finite_result((redemption_plus_interest / dirty - 1.0) / s2m);
            });
        });
    });
}

auto accrint_mat(const Date& issue, const Date& settlement, double coupon_rate, DayCount basis,
                 double par) -> Result<double> {
    if (!all_finite({coupon_rate, par})) {
        return make_error<double>(MathError::domain_error);
    }
    return yf(issue, settlement, basis).and_then([&](const auto& frac) -> Result<double> { return finite_result(par * coupon_rate * frac); });
}

// --- F. Z-spread -------------------------------------------------------------

auto z_spread(std::span<const double> times, std::span<const double> amounts,
              const std::function<double(double)>& df, double target_price) -> Result<double> {
    if (!df || !std::isfinite(target_price)) {
        return make_error<double>(MathError::domain_error);
    }
    if (times.size() != amounts.size() || times.empty() ||
        static_cast<std::int64_t>(times.size()) > kMaxPeriods) {
        return make_error<double>(MathError::domain_error);
    }
    // Precompute base discounted cashflows so the root objective is a cheap sum of exponentials.
    std::vector<double> pv0(times.size());
    for (std::size_t i = 0; i < times.size(); ++i) {
        const double d = df(times[i]);
        if (!std::isfinite(d)) { return make_error<double>(MathError::domain_error); }
        pv0[i] = amounts[i] * d;
    }
    const auto f = [&](double s) -> double {
        double acc = 0.0;
        for (std::size_t i = 0; i < times.size(); ++i) { acc += pv0[i] * std::exp(-s * times[i]); }
        return acc - target_price;
    };
    return bracket_and_solve(f, 0.0);  // brent inside bounds iterations
}

// --- G. Yield-convention adapters -------------------------------------------

auto simple_to_compound(double simple_rate, double t) -> Result<double> {
    if (!all_finite({simple_rate, t})) {
        return make_error<double>(MathError::domain_error);
    }
    if (t == 0.0) { return make_error<double>(MathError::division_by_zero); }
    const double growth = 1.0 + simple_rate * t;
    if (growth <= 0.0) { return make_error<double>(MathError::domain_error); }  // fractional power
    return finite_result(std::pow(growth, 1.0 / t) - 1.0);
}

auto compound_to_simple(double compound_rate, double t) -> Result<double> {
    if (!all_finite({compound_rate, t})) {
        return make_error<double>(MathError::domain_error);
    }
    if (t == 0.0) { return make_error<double>(MathError::division_by_zero); }
    if (compound_rate <= -1.0) { return make_error<double>(MathError::domain_error); }
    return finite_result((std::pow(1.0 + compound_rate, t) - 1.0) / t);
}

auto nominal_convert(double rate, int from_m, int to_m) -> Result<double> {
    if (!std::isfinite(rate)) {
        return make_error<double>(MathError::domain_error);
    }
    if (from_m < 1 || to_m < 1) { return make_error<double>(MathError::domain_error); }
    const double mf = static_cast<double>(from_m);
    const double mt = static_cast<double>(to_m);
    const double per = 1.0 + rate / mf;
    if (per <= 0.0) { return make_error<double>(MathError::domain_error); }  // fractional power base
    // (1 + rate/from_m)^from_m == (1 + r'/to_m)^to_m  ->  r' = to_m*((...)^(from_m/to_m) - 1).
    return finite_result(mt * std::expm1(std::log1p(rate / mf) * (mf / mt)));
}

auto annual_to_semiannual_nominal(double annual_rate) -> Result<double> {
    return nominal_convert(annual_rate, 1, 2);
}

auto semiannual_to_annual_nominal(double semi_rate) -> Result<double> {
    return nominal_convert(semi_rate, 2, 1);
}

// --- H. FRN valuation and amortization --------------------------------------

auto frn_value(std::span<const double> accruals, std::span<const double> forward_rates,
               std::span<const double> discount_factors, double margin, double notional)
    -> Result<double> {
    const std::size_t n = accruals.size();
    if (n == 0 || forward_rates.size() != n || discount_factors.size() != n ||
        static_cast<std::int64_t>(n) > kMaxPeriods) {
        return make_error<double>(MathError::domain_error);
    }
    double coupons = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        coupons += (forward_rates[i] + margin) * accruals[i] * discount_factors[i];
    }
    const double value = notional * (coupons + discount_factors[n - 1]);  // + principal at last DF
    if (!std::isfinite(value)) { return make_error<double>(MathError::domain_error); }
    return value;
}

auto amortizing_schedule(double principal, double rate_per_period, std::int64_t nper)
    -> Result<AmortizationSchedule> {
    if (nper < 1 || nper > kMaxPeriods || !(rate_per_period > -1.0) ||
        !all_finite({principal, rate_per_period})) {
        return make_error<AmortizationSchedule>(MathError::domain_error);
    }
    const auto n = static_cast<double>(nper);
    const double growth = std::log1p(rate_per_period);
    // The balance after k payments as a share of the loan. Rolling it forward instead would
    // multiply each rounding error by (1 + rate) every period.
    const auto share = [&](std::int64_t k) -> double {
        const auto left = static_cast<double>(nper - k);
        if (growth == 0.0) { return left / n; }
        if (growth > 0.0) { return std::expm1(-left * growth) / std::expm1(-n * growth); }
        return std::exp(static_cast<double>(k) * growth) * std::expm1(left * growth) /
               std::expm1(n * growth);
    };
    const double payment = growth == 0.0
                               ? principal / n
                               : principal * (rate_per_period / -std::expm1(-n * growth));
    if (!std::isfinite(payment)) { return make_error<AmortizationSchedule>(MathError::overflow); }
    AmortizationSchedule out{};
    out.payment = payment;
    double balance = principal;
    for (std::int64_t k = 1; k <= nper; ++k) {
        const double next = k == nper ? 0.0 : principal * share(k);
        const double interest = balance * rate_per_period;
        if (!all_finite({next, interest, balance - next})) {
            return make_error<AmortizationSchedule>(MathError::overflow);
        }
        out.interest.push_back(interest);
        out.principal.push_back(balance - next);
        out.balance.push_back(next);
        balance = next;
    }
    return out;
}

}  // namespace nimblecas::fixedincome
