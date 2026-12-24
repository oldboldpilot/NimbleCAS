// The implementation of nimblecas.finance.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>

module nimblecas.finance;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigdecimal;

namespace nimblecas::finance {
namespace {

// --- Exact rational helpers -------------------------------------------------

[[nodiscard]] auto q_int(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
[[nodiscard]] auto q_one() -> BigRational { return BigRational::from_int(1); }

// Unwrap a rational operation that is proven not to fail here (divisor already checked).
[[nodiscard]] auto q_div_checked(const BigRational& a, const BigRational& b) -> BigRational {
    auto r = a.divide(b);
    assert(r.has_value() && "q_div_checked requires a non-zero divisor");
    return *r;
}

// Largest period/exponent count we will raise (1+r) to. (1+r)^n on BigRational grows the
// numerator and denominator by ~n*log10(1+r) digits each, so n is a direct OOM/CPU lever on
// untrusted TVM inputs (fv/pv/pmt/effect all route a caller int64 into pow). 100k periods
// (>8000 years monthly) is beyond any real use; larger is refused, not allocated.
inline constexpr std::int64_t kMaxPeriods = 100'000;
// The largest exact value that is built, in bits; larger ones take too long to reduce.
inline constexpr std::int64_t kMaxExactBits = 100'000;

[[nodiscard]] auto bits_above_one(const BigInt& n) -> std::int64_t {
    const auto& limbs = n.limbs();
    if (limbs.empty()) {
        return 0;
    }
    return static_cast<std::int64_t>(32 * (limbs.size() - 1)) + std::bit_width(limbs.back()) - 1;
}

// How much each further power of x adds to its size; 0 for 0, 1 and -1.
[[nodiscard]] auto growth_bits(const BigRational& x) -> std::int64_t {
    return bits_above_one(x.numerator()) + bits_above_one(x.denominator());
}

[[nodiscard]] auto too_long(const BigRational& x, std::int64_t times) -> bool {
    const std::int64_t each = growth_bits(x);
    return each > 0 && (times > kMaxExactBits / each || times < -(kMaxExactBits / each));
}

[[nodiscard]] auto all_finite(std::initializer_list<double> values) -> bool {
    return std::ranges::all_of(values, [](double v) { return std::isfinite(v); });
}

[[nodiscard]] auto finite_result(double value) -> Result<double> {
    if (std::isnan(value)) {
        return make_error<double>(MathError::domain_error);
    }
    if (std::isinf(value)) {
        return make_error<double>(MathError::overflow);
    }
    return value;
}

// (1+r)^n for integer n with |n| <= kMaxPeriods, exact. Only the MAGNITUDE is bounded (a DoS
// guard, not a mathematical limit): BigRational::pow handles negative n exactly — the
// discounting behavior fv/pv/pmt have always relied on — so a negative n is preserved, while
// pow(|n|) is prevented from materializing an ~|n|-digit rational from one attacker int.
[[nodiscard]] auto growth(const BigRational& rate, std::int64_t n) -> Result<BigRational> {
    if (n < -kMaxPeriods || n > kMaxPeriods) { return make_error<BigRational>(MathError::domain_error); }
    const BigRational base = q_one().add(rate);
    if (too_long(base, n)) { return make_error<BigRational>(MathError::not_implemented); }
    return base.pow(n);
}

// Annuity accumulation factor ((1+r)^n - 1)/r for r != 0, or its limit n for r == 0. Exact.
[[nodiscard]] auto annuity_factor(const BigRational& rate, std::int64_t n) -> Result<BigRational> {
    if (rate.is_zero()) {
        return q_int(n);
    }
    return growth(rate, n).and_then([&](const auto& g) -> Result<BigRational> {
        return g.subtract(q_one()).divide(rate);  // rate != 0 checked above
    });
}

// (1 + r*t): the annuity-due multiplier (t == 1) or 1 (t == 0).
[[nodiscard]] auto due_factor(const BigRational& rate, PaymentTiming timing) -> BigRational {
    return timing == PaymentTiming::begin ? q_one().add(rate) : q_one();
}

// --- Numerical helpers ------------------------------------------------------

// Bracketed Brent root-finder on double. Returns not_converged if [a,b] does not bracket a
// sign change or the iteration budget is exhausted. Deterministic (no randomness).
template <typename F>
[[nodiscard]] auto brent(F&& f, double a, double b, double tol, int max_iter) -> Result<double> {
    double fa = f(a);
    double fb = f(b);
    if (!std::isfinite(fa) || !std::isfinite(fb)) {
        return make_error<double>(MathError::domain_error);
    }
    if (fa == 0.0) { return a; }
    if (fb == 0.0) { return b; }
    if ((fa > 0.0) == (fb > 0.0)) {
        return make_error<double>(MathError::not_converged);  // no bracketed sign change
    }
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
        if (std::abs(xm) <= tol1 || fb == 0.0) {
            return b;
        }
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

// Scan outward from a guess to find a bracketing sign change for a monotone-ish objective,
// then Brent-polish. Used by RATE/IRR/XIRR/YIELD. Search window is documented and bounded.
template <typename F>
[[nodiscard]] auto bracket_and_solve(F&& f, double guess) -> Result<double> {
    const double f0 = f(guess);
    if (!std::isfinite(f0)) { return make_error<double>(MathError::domain_error); }
    if (f0 == 0.0) { return guess; }
    for (int i = 0; i < 128; ++i) {
        const double step = 1e-4 * std::exp2(static_cast<double>(i) * 0.5);
        const double lo = std::max(guess - step, -0.999999999);
        const double hi = guess + step;
        // Each side on its own: a value that overflows near -1 must not hide a root above.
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

// --- Date helpers -----------------------------------------------------------

[[nodiscard]] auto is_leap(int y) -> bool { return (y % 4 == 0 && y % 100 != 0) || y % 400 == 0; }

[[nodiscard]] auto days_in_month(int y, int m) -> int {
    static constexpr std::array<int, 12> base{31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    if (m == 2 && is_leap(y)) { return 29; }
    return base[static_cast<std::size_t>(m - 1)];
}

// Days since 1899-12-31 (serial 1 == 1900-01-01), proleptic Gregorian throughout — this is
// the astronomical count, WITHOUT Excel's 1900-leap-year bug (documented divergence).
[[nodiscard]] auto to_serial(int y, int m, int d) -> std::int64_t {
    long long days = 0;
    if (y >= 1900) {
        for (int yy = 1900; yy < y; ++yy) { days += is_leap(yy) ? 366 : 365; }
    } else {
        for (int yy = y; yy < 1900; ++yy) { days -= is_leap(yy) ? 366 : 365; }
    }
    for (int mm = 1; mm < m; ++mm) { days += days_in_month(y, mm); }
    days += d;  // serial(1900-01-01) = 1
    return days;
}

// Whether a serial lies in the years 1 to 9999, which is what Date::of produces.
[[nodiscard]] auto on_calendar(const Date& d) -> bool {
    return d.serial >= to_serial(1, 1, 1) && d.serial <= to_serial(9999, 12, 31);
}

}  // namespace

auto Date::of(int year, int month, int day) -> Result<Date> {
    // Bound the year to the proleptic-Gregorian spreadsheet range. to_serial walks year-by-year
    // from the 1900 epoch, so an unbounded year (e.g. 2'000'000'000) is a ~2-billion-iteration
    // CPU-exhaustion DoS. 1..9999 also keeps the 360*(y2-y1) day-count products within int.
    if (year < 1 || year > 9999 || month < 1 || month > 12 || day < 1 ||
        day > days_in_month(year, month)) {
        return make_error<Date>(MathError::domain_error);
    }
    return Date{to_serial(year, month, day)};
}

auto Date::ymd() const -> std::tuple<int, int, int> {
    // Walk the calendar from the 1900 epoch. For serial <= 0 (pre-1900 dates, which
    // to_serial supports) step BACKWARD first so `rem` lands in [1, days_in_year] before the
    // forward month walk — otherwise the forward loop exits immediately and yields day 0.
    std::int64_t rem = serial;
    int y = 1900;
    // `serial` is a public field, so a hostile out-of-range value (bypassing Date::of) could
    // otherwise drive the year walk for billions of iterations. Years 1..9999 span serials
    // roughly [-693593, 2958465]; clamp beyond that to keep the walk bounded.
    constexpr std::int64_t kMinSerial = -700'000;
    constexpr std::int64_t kMaxSerial = 3'000'000;
    if (rem < kMinSerial) { rem = kMinSerial; } else if (rem > kMaxSerial) { rem = kMaxSerial; }
    while (rem <= 0) { --y; rem += is_leap(y) ? 366 : 365; }
    while (true) {
        const std::int64_t yd = is_leap(y) ? 366 : 365;
        if (rem > yd) { rem -= yd; ++y; } else { break; }
    }
    int m = 1;
    while (true) {
        const int md = days_in_month(y, m);
        if (rem > md) { rem -= md; ++m; } else { break; }
    }
    return {y, m, static_cast<int>(rem)};
}

auto year_fraction(const Date& start, const Date& end, DayCount basis) -> Result<BigRational> {
    if (!on_calendar(start) || !on_calendar(end) || end.serial < start.serial) { return make_error<BigRational>(MathError::domain_error); }
    const auto [y1, m1, d1raw] = start.ymd();
    const auto [y2, m2, d2raw] = end.ymd();
    const auto rat = [](std::int64_t num, std::int64_t den) -> Result<BigRational> {
        return BigRational::make(BigInt::from_i64(num), BigInt::from_i64(den));
    };
    switch (basis) {
        case DayCount::actual_360:
            return rat(end.serial - start.serial, 360);
        case DayCount::actual_365:
            return rat(end.serial - start.serial, 365);
        case DayCount::actual_actual_isda: {
            const auto length = [](int year) -> std::int64_t { return is_leap(year) ? 366 : 365; };
            if (y1 == y2) {
                return rat(end.serial - start.serial, length(y1));
            }
            // The rest of the first year, the whole years between, the start of the last.
            const auto head = rat(to_serial(y1 + 1, 1, 1) - start.serial, length(y1));
            const auto tail = rat(end.serial - to_serial(y2, 1, 1), length(y2));
            if (!head || !tail) {
                return head ? tail : head;
            }
            return head->add(BigRational::from_int(y2 - y1 - 1)).add(*tail);
        }
        case DayCount::thirty_360: {
            const int d1 = std::min(d1raw, 30);
            int d2 = d2raw;
            if (d2 == 31 && d1 == 30) { d2 = 30; }
            const std::int64_t num =
                360LL * (y2 - y1) + 30LL * (m2 - m1) + (d2 - d1);
            return rat(num, 360);
        }
        case DayCount::thirty_360e: {
            const int d1 = std::min(d1raw, 30);
            const int d2 = std::min(d2raw, 30);
            const std::int64_t num =
                360LL * (y2 - y1) + 30LL * (m2 - m1) + (d2 - d1);
            return rat(num, 360);
        }
    }
    return make_error<BigRational>(MathError::not_implemented);
}

auto actual_actual_icma(const Date& start, const Date& end, const Date& period_start,
                        const Date& period_end, std::int64_t frequency) -> Result<BigRational> {
    const bool ordered = on_calendar(period_start) && on_calendar(period_end) &&
                         period_start.serial <= start.serial && start.serial <= end.serial &&
                         end.serial <= period_end.serial && period_start.serial < period_end.serial;
    if (!ordered || frequency < 1) {
        return make_error<BigRational>(MathError::domain_error);
    }
    return BigRational::make(BigInt::from_i64(end.serial - start.serial),
                             BigInt::from_i64(frequency).multiply(
                                 BigInt::from_i64(period_end.serial - period_start.serial)));
}

// --- TVM (Tier A) -----------------------------------------------------------

auto fv(const BigRational& rate, std::int64_t nper, const BigRational& pmt_,
        const BigRational& pv_, PaymentTiming timing) -> Result<BigRational> {
    return growth(rate, nper).and_then([&](const auto& g) -> Result<BigRational> {
        return annuity_factor(rate, nper).and_then([&](const auto& af) -> Result<BigRational> {
            // fv = -(pv*g + pmt*(1+r*t)*af)
            const BigRational annuity = pmt_.multiply(due_factor(rate, timing)).multiply(af);
            return pv_.multiply(g).add(annuity).negate();
        });
    });
}

auto pv(const BigRational& rate, std::int64_t nper, const BigRational& pmt_,
        const BigRational& fv_, PaymentTiming timing) -> Result<BigRational> {
    auto g = growth(rate, nper);
    if (!g) { return g;
    }
    return annuity_factor(rate, nper).and_then([&](const auto& af) -> Result<BigRational> {
        const BigRational annuity = pmt_.multiply(due_factor(rate, timing)).multiply(af);
        // pv = -(fv + annuity) / g
        return fv_.add(annuity).negate().divide(*g);  // g = (1+r)^n != 0
    });
}

auto pmt(const BigRational& rate, std::int64_t nper, const BigRational& pv_,
         const BigRational& fv_, PaymentTiming timing) -> Result<BigRational> {
    if (nper == 0) { return make_error<BigRational>(MathError::division_by_zero); }
    return growth(rate, nper).and_then([&](const auto& g) -> Result<BigRational> {
        return annuity_factor(rate, nper).and_then([&](const auto& af) -> Result<BigRational> {
            const BigRational denom = due_factor(rate, timing).multiply(af);
            if (denom.is_zero()) { return make_error<BigRational>(MathError::division_by_zero); }
            // pmt = -(pv*g + fv) / ((1+r*t)*af)
            return pv_.multiply(g).add(fv_).negate().divide(denom);
        });
    });
}

auto ipmt(const BigRational& rate, std::int64_t per, std::int64_t nper, const BigRational& pv_,
          const BigRational& fv_, PaymentTiming timing) -> Result<BigRational> {
    if (per < 1 || per > nper) { return make_error<BigRational>(MathError::domain_error); }
    return pmt(rate, nper, pv_, fv_, timing).and_then([&](const auto& payment) -> Result<BigRational> {
        // LibreOffice/Excel reference decomposition (ScIpmt): the interest in period `per` is
        // the rate applied to the outstanding balance at the start of that period.
        BigRational interest = BigRational::from_int(0);
        const auto branch = [&]() -> Result<void> {
            if (per == 1) {
                interest = (timing == PaymentTiming::begin) ? BigRational::from_int(0) : pv_.negate();
            } else if (timing == PaymentTiming::begin) {
                return fv(rate, per - 2, payment, pv_, PaymentTiming::begin).transform([&](const auto& bal) { interest = bal.subtract(payment); });
            } else {
                return fv(rate, per - 1, payment, pv_, PaymentTiming::end).transform(assign_to(interest));
            }
            return {};
        };
        return branch().and_then([&]() -> Result<BigRational> { return interest.multiply(rate); });
    });
}

auto ppmt(const BigRational& rate, std::int64_t per, std::int64_t nper, const BigRational& pv_,
          const BigRational& fv_, PaymentTiming timing) -> Result<BigRational> {
    return pmt(rate, nper, pv_, fv_, timing).and_then([&](const auto& payment) -> Result<BigRational> {
        return ipmt(rate, per, nper, pv_, fv_, timing).and_then([&](const auto& i) -> Result<BigRational> { return payment.subtract(i); });
    });
}

auto cumipmt(const BigRational& rate, std::int64_t nper, const BigRational& pv_,
             std::int64_t start, std::int64_t end, PaymentTiming timing) -> Result<BigRational> {
    return cumprinc(rate, nper, pv_, start, end, timing).and_then([&](const auto& principal) -> Result<BigRational> {
        return pmt(rate, nper, pv_, BigRational::from_int(0), timing)
            .transform([&](const BigRational& payment) {
                return payment.multiply(q_int(end - start + 1)).subtract(principal);
            });
    });
}

auto cumprinc(const BigRational& rate, std::int64_t nper, const BigRational& pv_,
              std::int64_t start, std::int64_t end, PaymentTiming timing) -> Result<BigRational> {
    if (start < 1 || end < start || end > nper) {
        return make_error<BigRational>(MathError::domain_error);
    }
    const BigRational zero = BigRational::from_int(0);
    return pmt(rate, nper, pv_, zero, timing).and_then([&](const auto& payment) -> Result<BigRational> {
        // Each period's principal is the difference of two successive balances, so the sum over
        // a range is the difference of its two ends. Paid in advance, the balances lag by one
        // period and the first payment is all principal.
        const bool advance = timing == PaymentTiming::begin;
        const bool from_first = advance && start == 1;
        const std::int64_t before = from_first ? 0 : (advance ? start - 2 : start - 1);
        const std::int64_t after = advance ? end - 1 : end;
        return fv(rate, before, payment, pv_, timing).and_then([&](const auto& first) -> Result<BigRational> {
            return fv(rate, after, payment, pv_, timing).and_then([&](const auto& last) -> Result<BigRational> {
                const BigRational paid = first.subtract(last);
                return from_first ? paid.add(payment) : paid;
            });
        });
    });
}

// --- Cashflow (Tier A exact + Tier B numerical) -----------------------------

auto npv(const BigRational& rate, std::span<const BigRational> cashflows) -> Result<BigRational> {
    const BigRational base = q_one().add(rate);
    if (base.is_zero()) { return make_error<BigRational>(MathError::division_by_zero); }
    if (too_long(base, static_cast<std::int64_t>(cashflows.size()))) {
        return make_error<BigRational>(MathError::not_implemented);
    }
    BigRational acc = BigRational::from_int(0);
    return try_for_each(std::views::iota(0UZ, cashflows.size()), [&](std::size_t i) -> Result<void> {
        // discount at period i+1
        return base.pow(static_cast<std::int64_t>(i) + 1).and_then([&](const auto& disc_pow) { return cashflows[i].divide(disc_pow); }).transform([&](const auto& term) { acc = acc.add(term); });
    }).and_then([&]() -> Result<BigRational> { return std::move(acc); });
}

auto fvschedule(const BigRational& principal, std::span<const BigRational> rates)
    -> Result<BigRational> {
    if (rates.size() > static_cast<std::size_t>(kMaxPeriods)) {
        return make_error<BigRational>(MathError::not_implemented);
    }
    BigRational acc = principal;
    for (const auto& r : rates) {
        const BigRational factor = q_one().add(r);
        if (growth_bits(acc) + growth_bits(factor) > kMaxExactBits) {
            return make_error<BigRational>(MathError::not_implemented);
        }
        acc = acc.multiply(factor);
    }
    return acc;
}

auto nper(double rate, double pmt_, double pv_, double fv_, PaymentTiming timing)
    -> Result<double> {
    if (!all_finite({rate, pmt_, pv_, fv_}) || rate <= -1.0) {
        return make_error<double>(MathError::domain_error);  // log(1+rate) undefined
    }
    if (rate == 0.0) {
        if (pmt_ == 0.0) { return make_error<double>(MathError::division_by_zero); }
        return finite_result(-(pv_ + fv_) / pmt_);
    }
    const double t = timing == PaymentTiming::begin ? 1.0 : 0.0;
    const double adj = pmt_ * (1.0 + rate * t);
    const double num = adj - fv_ * rate;
    const double den = adj + pv_ * rate;
    if (den == 0.0) { return make_error<double>(MathError::division_by_zero); }
    const double ratio = num / den;
    // The logarithm requires a positive argument; num and den may share a sign (e.g. a pure
    // lump-sum growth, pmt == 0), so test the RATIO, not each term.
    if (!(ratio > 0.0)) { return make_error<double>(MathError::domain_error); }
    return finite_result(std::log(ratio) / std::log1p(rate));
}

auto rate(std::int64_t nper_, double pmt_, double pv_, double fv_, PaymentTiming timing,
          double guess) -> Result<double> {
    // With no periods, or nothing paid at all, every rate is a root.
    if (nper_ < 1 || !all_finite({pmt_, pv_, fv_, guess}) || guess <= -1.0 ||
        (pmt_ == 0.0 && pv_ == 0.0 && fv_ == 0.0)) {
        return make_error<double>(MathError::domain_error);
    }
    const double t = timing == PaymentTiming::begin ? 1.0 : 0.0;
    // One payment in advance that equals the loan leaves no interest to find.
    if (nper_ == 1 && timing == PaymentTiming::begin && fv_ == 0.0 && pv_ + pmt_ == 0.0) {
        return make_error<double>(MathError::domain_error);
    }
    const auto n = static_cast<double>(nper_);
    const auto f = [=](double r) -> double {
        if (r == 0.0) { return pv_ + pmt_ * n + fv_; }
        const double g = std::pow(1.0 + r, n);
        return pv_ * g + pmt_ * (1.0 + r * t) * (g - 1.0) / r + fv_;
    };
    return bracket_and_solve(f, guess);
}

auto irr(std::span<const double> values, double guess) -> Result<double> {
    if (values.size() < 2 || !std::isfinite(guess) || guess <= -1.0 ||
        std::ranges::all_of(values, [](double v) { return v == 0.0; })) {
        return make_error<double>(MathError::domain_error);
    }
    const auto f = [=](double r) -> double {
        const double base = 1.0 + r;
        double acc = 0.0;
        double disc = 1.0;
        for (const double v : values) { acc += v / disc; disc *= base; }
        return acc;
    };
    return bracket_and_solve(f, guess);
}

auto xnpv(double rate_, std::span<const double> values, std::span<const Date> dates)
    -> Result<double> {
    if (values.size() != dates.size() || values.empty() || !std::isfinite(rate_) || rate_ <= -1.0 ||
        !std::ranges::all_of(dates, on_calendar)) {
        return make_error<double>(MathError::domain_error);  // (1+rate)^t undefined for rate<=-1
    }
    const double d0 = static_cast<double>(dates[0].serial);
    double acc = 0.0;
    for (std::size_t i = 0; i < values.size(); ++i) {
        const double t = (static_cast<double>(dates[i].serial) - d0) / 365.0;
        acc += values[i] / std::pow(1.0 + rate_, t);
    }
    return finite_result(acc);
}

auto xirr(std::span<const double> values, std::span<const Date> dates, double guess)
    -> Result<double> {
    if (values.size() != dates.size() || values.size() < 2 || !std::isfinite(guess) ||
        guess <= -1.0 || std::ranges::all_of(values, [](double v) { return v == 0.0; })) {
        return make_error<double>(MathError::domain_error);
    }
    const auto f = [=](double r) -> double {
        auto v = xnpv(r, values, dates);
        return v ? *v : std::numeric_limits<double>::quiet_NaN();
    };
    return bracket_and_solve(f, guess);
}

auto mirr(std::span<const double> values, double finance_rate, double reinvest_rate)
    -> Result<double> {
    const std::size_t n = values.size();
    if (n < 2 || !all_finite({finance_rate, reinvest_rate}) || finance_rate <= -1.0 ||
        reinvest_rate <= -1.0 ||
        !std::ranges::all_of(values, [](double v) { return std::isfinite(v); })) {
        return make_error<double>(MathError::domain_error);
    }
    double pv_neg = 0.0;   // present value of outflows at the finance rate
    double fv_pos = 0.0;   // future value of inflows at the reinvest rate
    for (std::size_t i = 0; i < n; ++i) {
        if (values[i] < 0.0) {
            pv_neg += values[i] / std::pow(1.0 + finance_rate, static_cast<double>(i));
        } else {
            fv_pos += values[i] * std::pow(1.0 + reinvest_rate,
                                           static_cast<double>(n - 1 - i));
        }
    }
    if (pv_neg == 0.0 || fv_pos == 0.0) { return make_error<double>(MathError::division_by_zero); }
    const double ratio = -fv_pos / pv_neg;
    if (ratio <= 0.0) { return make_error<double>(MathError::domain_error); }
    return finite_result(std::pow(ratio, 1.0 / static_cast<double>(n - 1)) - 1.0);
}

// --- Rate conversion --------------------------------------------------------

auto effect(const BigRational& nominal_rate, std::int64_t npery) -> Result<BigRational> {
    // npery drives (1 + nominal/npery)^npery; cap it against the DoS bound (an attacker-scale
    // npery would raise a rational to a billion-plus power). kMaxPeriods is well past any real
    // compounding frequency (daily is 365).
    if (npery < 1 || npery > kMaxPeriods) { return make_error<BigRational>(MathError::domain_error); }
    // (1 + nominal/npery)^npery - 1, exact (integer power).
    return nominal_rate.divide(q_int(npery)).and_then([&](const auto& per) -> Result<BigRational> {
        const BigRational base = q_one().add(per);
        if (too_long(base, npery)) { return make_error<BigRational>(MathError::not_implemented); }
        return base.pow(npery).and_then([&](const auto& g) -> Result<BigRational> { return g.subtract(q_one()); });
    });
}

auto nominal(double effect_rate, std::int64_t npery) -> Result<double> {
    if (npery < 1 || !std::isfinite(effect_rate)) {
        return make_error<double>(MathError::domain_error);
    }
    if (effect_rate <= -1.0) { return make_error<double>(MathError::domain_error); }
    const auto m = static_cast<double>(npery);
    return finite_result(m * std::expm1(std::log1p(effect_rate) / m));
}

auto rri(double nper_, double pv_, double fv_) -> Result<double> {
    if (!all_finite({nper_, pv_, fv_})) { return make_error<double>(MathError::domain_error); }
    if (nper_ == 0.0 || pv_ == 0.0) { return make_error<double>(MathError::division_by_zero); }
    const double ratio = fv_ / pv_;
    if (ratio <= 0.0) { return make_error<double>(MathError::domain_error); }
    return finite_result(std::pow(ratio, 1.0 / nper_) - 1.0);
}

auto pduration(double rate_, double pv_, double fv_) -> Result<double> {
    if (!all_finite({rate_, pv_, fv_}) || rate_ <= 0.0 || pv_ <= 0.0 || fv_ <= 0.0) {
        return make_error<double>(MathError::domain_error);
    }
    return finite_result((std::log(fv_) - std::log(pv_)) / std::log1p(rate_));
}

// --- Depreciation -----------------------------------------------------------

auto sln(const BigRational& cost, const BigRational& salvage, std::int64_t life)
    -> Result<BigRational> {
    if (life <= 0) { return make_error<BigRational>(MathError::division_by_zero); }
    return cost.subtract(salvage).divide(q_int(life));
}

auto syd(const BigRational& cost, const BigRational& salvage, std::int64_t life,
         std::int64_t per) -> Result<BigRational> {
    if (life <= 0) { return make_error<BigRational>(MathError::division_by_zero); }
    if (per < 1 || per > life) { return make_error<BigRational>(MathError::domain_error); }
    // (cost - salvage) * (life - per + 1) * 2 / (life * (life + 1))
    const BigRational num = cost.subtract(salvage)
                                .multiply(q_int(life - per + 1))
                                .multiply(q_int(2));
    return num.divide(q_int(life).multiply(q_int(life).add(q_one())));
}

auto ddb(const BigRational& cost, const BigRational& salvage, std::int64_t life,
         std::int64_t per, const BigRational& factor) -> Result<BigRational> {
    if (life <= 0) { return make_error<BigRational>(MathError::division_by_zero); }
    if (life > kMaxPeriods || per < 1 || per > life) {
        return make_error<BigRational>(MathError::domain_error);  // life cap is a DoS guard, not a div-by-zero
    }
    // factor/life
    return factor.divide(q_int(life)).and_then([&](const auto& per_rate) -> Result<BigRational> {
        if (too_long(q_one().subtract(per_rate), per)) {
            return make_error<BigRational>(MathError::not_implemented);
        }
        BigRational book = cost;
        BigRational dep = BigRational::from_int(0);
        for (std::int64_t p = 1; p <= per; ++p) {
            dep = book.multiply(per_rate);
            // Never depreciate below salvage.
            const BigRational floor = book.subtract(salvage);
            if (dep.subtract(floor).sign() > 0) { dep = floor.sign() > 0 ? floor : BigRational::from_int(0); }
            book = book.subtract(dep);
        }
        return std::move(dep);
    });
}

auto vdb(const BigRational& cost, const BigRational& salvage, std::int64_t life,
         std::int64_t start_period, std::int64_t end_period, const BigRational& factor,
         bool no_switch) -> Result<BigRational> {
    if (life <= 0) { return make_error<BigRational>(MathError::division_by_zero); }
    if (life > kMaxPeriods || start_period < 0 || end_period < start_period || end_period > life) {
        return make_error<BigRational>(MathError::domain_error);
    }
    return factor.divide(q_int(life)).and_then([&](const auto& per_rate) -> Result<BigRational> {
        if (too_long(q_one().subtract(per_rate), end_period)) {
            return make_error<BigRational>(MathError::not_implemented);
        }
        // Roll the book value forward period by period, summing depreciation in [start,end).
        BigRational book = cost;
        BigRational total = BigRational::from_int(0);
        for (std::int64_t p = 1; p <= end_period; ++p) {
            BigRational ddb_dep = book.multiply(per_rate);
            const BigRational floor = book.subtract(salvage);
            if (ddb_dep.subtract(floor).sign() > 0) {
                ddb_dep = floor.sign() > 0 ? floor : BigRational::from_int(0);
            }
            BigRational dep = ddb_dep;
            if (!no_switch) {
                // Switch to straight line over the remaining life when it depreciates more.
                const std::int64_t remaining = life - (p - 1);
                if (remaining > 0) {
                    auto sl = book.subtract(salvage).divide(q_int(remaining));
                    if (sl && sl->subtract(ddb_dep).sign() > 0) { dep = *sl; }
                }
            }
            book = book.subtract(dep);
            if (p > start_period) { total = total.add(dep); }
            else if (p == start_period + 1) { /* handled by p > start_period */ }
        }
        return std::move(total);
    });
}

auto db(double cost, double salvage, std::int64_t life, std::int64_t period, std::int64_t month)
    -> Result<double> {
    if (!all_finite({cost, salvage}) || cost <= 0.0 || salvage < 0.0 || life <= 0 || life > kMaxPeriods || period < 1 || period > life + 1 ||
        month < 1 || month > 12) {
        return make_error<double>(MathError::domain_error);
    }
    // Excel: rate = 1 - (salvage/cost)^(1/life), ROUNDED to 3 decimals (half_up).
    const double raw = 1.0 - std::pow(salvage / cost, 1.0 / static_cast<double>(life));
    return BigDecimal::from_double(raw, 3, Rounding::half_up).and_then([&](const auto& rate_bd) -> Result<double> {
        const double rate3 = rate_bd.to_bigrational().to_double();
        const double m = static_cast<double>(month);
        // First (partial) year, then full years, then a partial final year — Excel's schedule.
        const double dep = cost * rate3 * m / 12.0;
        if (period == 1) { return finite_result(dep); }
        double total = dep;
        double result = 0.0;
        for (std::int64_t p = 2; p <= period; ++p) {
            result = (cost - total) * rate3;
            if (p == life + 1) { result = (cost - total) * rate3 * (12.0 - m) / 12.0; }
            total += result;
        }
        return finite_result(result);
    });
}

// --- Dollar fractions -------------------------------------------------------

auto dollarde(const BigRational& fractional_dollar, std::int64_t fraction) -> Result<BigRational> {
    if (fraction < 1) { return make_error<BigRational>(MathError::domain_error); }
    // integer part + (fractional part scaled from /fraction to /(power of ten of digits)).
    // Excel: dollar.fraction where the fraction is read as base-`fraction`. We interpret the
    // rational's fractional part f as f digits over 10^k; exact: value = int + frac*10^k/frac.
    // Simpler exact reading: DOLLARDE(x, f) = trunc(x) + (x - trunc(x)) * 10^ceil(log10 f)/f
    // is Excel's; we implement the widely-used exact form int + frac/fraction*100... To stay
    // exact and match the common definition we use: integer + fractional_part * (10^d)/fraction
    // where d = number of digits of `fraction`. That equals Excel for standard fractions.
    const BigInt whole = fractional_dollar.numerator().divide(fractional_dollar.denominator())
                             .value_or(BigInt::from_i64(0));
    const BigRational int_part = BigRational::from_bigint(whole);
    const BigRational frac_part = fractional_dollar.subtract(int_part);
    // Scale = 10^ceil(log10(fraction)) == digit count of (fraction - 1): 16->2, 10->1, 100->2,
    // 1->0. Using digits of `fraction` itself is wrong for powers of ten (DOLLARDE(1.1,10)).
    std::int64_t d = 0;
    for (std::int64_t f = fraction - 1; f > 0; f /= 10) { ++d; }
    return frac_part.multiply(BigRational::from_bigint(BigInt::from_u64(10).pow(
                                         static_cast<std::uint64_t>(d))))
                      .divide(q_int(fraction)).and_then([&](const auto& scaled) -> Result<BigRational> { return int_part.add(scaled); });
}

auto dollarfr(const BigRational& decimal_dollar, std::int64_t fraction) -> Result<BigRational> {
    if (fraction < 1) { return make_error<BigRational>(MathError::domain_error); }
    const BigInt whole = decimal_dollar.numerator().divide(decimal_dollar.denominator())
                             .value_or(BigInt::from_i64(0));
    const BigRational int_part = BigRational::from_bigint(whole);
    const BigRational frac_part = decimal_dollar.subtract(int_part);
    std::int64_t d = 0;
    for (std::int64_t f = fraction - 1; f > 0; f /= 10) { ++d; }  // 10^ceil(log10(fraction))
    return frac_part.multiply(q_int(fraction))
                      .divide(BigRational::from_bigint(
                          BigInt::from_u64(10).pow(static_cast<std::uint64_t>(d)))).and_then([&](const auto& scaled) -> Result<BigRational> { return int_part.add(scaled); });
}

// --- Fixed income (numerical) ----------------------------------------------

namespace {

// Number of whole coupon periods and the fractional first period, via the day-count basis.
// Returns (total periods including fractional, year fraction to settlement in first period).
[[nodiscard]] auto coupon_geometry(const Date& settlement, const Date& maturity, int frequency,
                                   DayCount basis) -> Result<std::pair<double, double>> {
    if (frequency != 1 && frequency != 2 && frequency != 4) {
        return make_error<std::pair<double, double>>(MathError::domain_error);
    }
    if (maturity.serial <= settlement.serial) {
        return make_error<std::pair<double, double>>(MathError::domain_error);
    }
    return year_fraction(settlement, maturity, basis).and_then([&](const auto& yf) -> Result<std::pair<double, double>> {
        const double years = yf.to_double();
        const double periods = years * static_cast<double>(frequency);
        double frac = periods - std::floor(periods);
        // Settlement exactly on a coupon date: the current period is a FULL one (frac -> 1),
        // so the k-th coupon discounts at t = k (not k-1), the redemption at t = n, and accrued
        // interest is zero. Without this, an integer `periods` collapses the schedule by one
        // period and subtracts a spurious full coupon as accrued.
        if (frac < 1e-9) { frac = 1.0; }
        return std::pair<double, double>{periods, frac};
    });
}

}  // namespace

auto bond_price(const Date& settlement, const Date& maturity, double coupon_rate, double yield,
                double redemption, int frequency, DayCount basis) -> Result<double> {
    return coupon_geometry(settlement, maturity, frequency, basis).and_then([&](const auto& geom) -> Result<double> {
        const auto [periods, frac] = geom;
        const double f = static_cast<double>(frequency);
        const double coupon = 100.0 * coupon_rate / f;
        const double y = yield / f;
        if (!all_finite({coupon_rate, yield, redemption}) || !(1.0 + y > 0.0)) {
            return make_error<double>(MathError::domain_error);
        }
        const int n = static_cast<int>(std::ceil(periods - 1e-9));
        // Discount each coupon at its (fractional) period offset, plus redemption at maturity.
        double price = 0.0;
        for (int k = 1; k <= n; ++k) {
            const double t = static_cast<double>(k) - (1.0 - frac);  // offset to k-th coupon
            price += coupon / std::pow(1.0 + y, t);
        }
        const double t_final = static_cast<double>(n) - (1.0 - frac);
        price += redemption / std::pow(1.0 + y, t_final);
        // Subtract accrued interest for the clean price.
        const double accrued = coupon * (1.0 - frac);
        return finite_result(price - accrued);
    });
}

auto bond_yield(const Date& settlement, const Date& maturity, double coupon_rate,
                double clean_price, double redemption, int frequency, DayCount basis)
    -> Result<double> {
    const auto f = [&](double y) -> double {
        auto p = bond_price(settlement, maturity, coupon_rate, y, redemption, frequency, basis);
        return p ? (*p - clean_price) : std::numeric_limits<double>::quiet_NaN();
    };
    return bracket_and_solve(f, coupon_rate > 0.0 ? coupon_rate : 0.05);
}

auto bond_duration(const Date& settlement, const Date& maturity, double coupon_rate, double yield,
                   int frequency, DayCount basis) -> Result<double> {
    return coupon_geometry(settlement, maturity, frequency, basis).and_then([&](const auto& geom) -> Result<double> {
        const auto [periods, frac] = geom;
        const double f = static_cast<double>(frequency);
        const double coupon = 100.0 * coupon_rate / f;
        const double y = yield / f;
        if (!all_finite({coupon_rate, yield}) || !(1.0 + y > 0.0)) {
            return make_error<double>(MathError::domain_error);
        }
        const int n = static_cast<int>(std::ceil(periods - 1e-9));
        double weighted = 0.0;
        double pvsum = 0.0;
        for (int k = 1; k <= n; ++k) {
            const double t = static_cast<double>(k) - (1.0 - frac);
            const double cf = coupon + (k == n ? 100.0 : 0.0);
            const double pvcf = cf / std::pow(1.0 + y, t);
            weighted += (t / f) * pvcf;  // time in years
            pvsum += pvcf;
        }
        if (pvsum == 0.0) { return make_error<double>(MathError::division_by_zero); }
        return finite_result(weighted / pvsum);  // Macaulay duration in years
    });
}

auto bond_mduration(const Date& settlement, const Date& maturity, double coupon_rate,
                    double yield, int frequency, DayCount basis) -> Result<double> {
    return bond_duration(settlement, maturity, coupon_rate, yield, frequency, basis).and_then([&](const auto& mac) -> Result<double> {
        const double f = static_cast<double>(frequency);
        return mac / (1.0 + yield / f);
    });
}

auto disc(const Date& settlement, const Date& maturity, double price, double redemption,
          DayCount basis) -> Result<double> {
    return year_fraction(settlement, maturity, basis).and_then([&](const auto& yf) -> Result<double> {
        const double t = yf.to_double();
        if (t == 0.0 || redemption == 0.0) { return make_error<double>(MathError::division_by_zero); }
        return finite_result((redemption - price) / redemption / t);
    });
}

auto intrate(const Date& settlement, const Date& maturity, double investment, double redemption,
             DayCount basis) -> Result<double> {
    return year_fraction(settlement, maturity, basis).and_then([&](const auto& yf) -> Result<double> {
        const double t = yf.to_double();
        if (t == 0.0 || investment == 0.0) { return make_error<double>(MathError::division_by_zero); }
        return finite_result((redemption - investment) / investment / t);
    });
}

auto received(const Date& settlement, const Date& maturity, double investment, double discount,
              DayCount basis) -> Result<double> {
    return year_fraction(settlement, maturity, basis).and_then([&](const auto& yf) -> Result<double> {
        const double t = yf.to_double();
        const double den = 1.0 - discount * t;
        if (den == 0.0) { return make_error<double>(MathError::division_by_zero); }
        if (den < 0.0) { return make_error<double>(MathError::domain_error); }  // discounts past zero
        return finite_result(investment / den);
    });
}

// --- Additional TVM & annuity variants (exact) ------------------------------

auto ispmt(const BigRational& rate, std::int64_t per, std::int64_t nper, const BigRational& pv_)
    -> Result<BigRational> {
    if (nper == 0) { return make_error<BigRational>(MathError::division_by_zero); }
    if (per < 1 || per > nper) { return make_error<BigRational>(MathError::domain_error); }
    // -pv * rate * (nper - per) / nper.
    return pv_.multiply(rate).multiply(q_int(nper - per)).divide(q_int(nper))
        .transform([](const BigRational& x) { return x.negate(); });
}

auto growing_annuity_pv(const BigRational& rate, const BigRational& growth, std::int64_t nper,
                        const BigRational& first_payment) -> Result<BigRational> {
    // nper feeds ratio->pow(nper) below; bound it against the same exponent-bomb DoS as growth().
    if (nper < 0 || nper > kMaxPeriods) { return make_error<BigRational>(MathError::domain_error); }
    const BigRational one_plus_r = q_one().add(rate);
    const BigRational one_plus_g = q_one().add(growth);
    if (one_plus_r.is_zero()) { return make_error<BigRational>(MathError::division_by_zero); }
    if (rate == growth) {
        // Limit: n * C1 / (1+r).
        return first_payment.multiply(q_int(nper)).divide(one_plus_r);
    }
    // C1/(r-g) * (1 - ((1+g)/(1+r))^n).
    return one_plus_g.divide(one_plus_r).and_then([&](const auto& ratio) -> Result<BigRational> {
        if (too_long(ratio, nper)) { return make_error<BigRational>(MathError::not_implemented); }
        return ratio.pow(nper).and_then([&](const auto& ratio_n) -> Result<BigRational> {
            const BigRational bracket = q_one().subtract(ratio_n);
            return first_payment.divide(rate.subtract(growth))
                .transform([&](const BigRational& x) { return x.multiply(bracket); });
        });
    });
}

auto perpetuity_pv(const BigRational& rate, const BigRational& payment) -> Result<BigRational> {
    return payment.divide(rate);  // rate == 0 -> division_by_zero
}

auto growing_perpetuity_pv(const BigRational& rate, const BigRational& growth,
                           const BigRational& payment) -> Result<BigRational> {
    const BigRational spread = rate.subtract(growth);
    if (spread.sign() <= 0) { return make_error<BigRational>(MathError::domain_error); }  // diverges
    return payment.divide(spread);
}

// --- Additional fixed income ------------------------------------------------

namespace {
// Add `months` (can be negative) to a date, clamping the day to the target month length.
[[nodiscard]] auto add_months(const Date& d, int months) -> Date {
    const auto [y, m, day] = d.ymd();
    const int total = (y * 12 + (m - 1)) + months;
    int ny = total / 12;
    int nm = total % 12;
    if (nm < 0) { nm += 12; --ny; }
    const int clamped = std::min(day, days_in_month(ny, nm + 1));
    return Date::of(ny, nm + 1, clamped).value_or(Date{d.serial});
}
}  // namespace

auto coupon_num(const Date& settlement, const Date& maturity, int frequency) -> Result<std::int64_t> {
    if ((frequency != 1 && frequency != 2 && frequency != 4) || !on_calendar(settlement) ||
        !on_calendar(maturity) || maturity.serial <= settlement.serial) {
        return make_error<std::int64_t>(MathError::domain_error);
    }
    const int step = 12 / frequency;
    // Coupon dates are maturity, maturity-step, maturity-2*step, ...; count those strictly
    // after settlement. Each date is computed FROM maturity (add_months(maturity, -step*k))
    // rather than iteratively, so the anchor day never drifts through a short month.
    std::int64_t count = 0;
    int k = 0;
    Date c = maturity;
    while (c.serial > settlement.serial) {
        ++count;
        ++k;
        if (k > 4000) { return make_error<std::int64_t>(MathError::domain_error); }  // absurd tenor
        c = add_months(maturity, -step * k);
    }
    return count;
}

auto accrued_interest(const Date& last_coupon, const Date& settlement, double coupon_rate,
                      int frequency, DayCount basis, double par) -> Result<double> {
    if (frequency != 1 && frequency != 2 && frequency != 4) {
        return make_error<double>(MathError::domain_error);
    }
    return year_fraction(last_coupon, settlement, basis).and_then([&](const auto& yf) -> Result<double> {
        // Accrue at the annual coupon rate over the elapsed year fraction.
        return finite_result(par * coupon_rate * yf.to_double());
    });
}

auto bond_convexity(const Date& settlement, const Date& maturity, double coupon_rate, double yield,
                    int frequency, DayCount basis) -> Result<double> {
    if ((frequency != 1 && frequency != 2 && frequency != 4) ||
        maturity.serial <= settlement.serial) {
        return make_error<double>(MathError::domain_error);
    }
    return year_fraction(settlement, maturity, basis).and_then([&](const auto& yf) -> Result<double> {
        const double f = static_cast<double>(frequency);
        const double periods = yf.to_double() * f;
        double frac = periods - std::floor(periods);
        if (frac < 1e-9) { frac = 1.0; }  // settlement on a coupon date (see coupon_geometry)
        const int n = static_cast<int>(std::ceil(periods - 1e-9));
        const double coupon = 100.0 * coupon_rate / f;
        const double y = yield / f;
        if (!all_finite({coupon_rate, yield}) || !(1.0 + y > 0.0)) {
            return make_error<double>(MathError::domain_error);
        }
        double price = 0.0;
        double conv = 0.0;
        for (int k = 1; k <= n; ++k) {
            const double t = static_cast<double>(k) - (1.0 - frac);
            const double cf = coupon + (k == n ? 100.0 : 0.0);
            const double pv = cf / std::pow(1.0 + y, t);
            price += pv;
            conv += t * (t + 1.0) * pv;
        }
        if (price == 0.0) { return make_error<double>(MathError::division_by_zero); }
        // Convexity in years^2: divide by (1+y)^2 and the frequency squared.
        return finite_result(conv / (price * std::pow(1.0 + y, 2.0) * f * f));
    });
}

auto price_disc(const Date& settlement, const Date& maturity, double discount_rate,
                double redemption, DayCount basis) -> Result<double> {
    return year_fraction(settlement, maturity, basis).and_then([&](const auto& yf) -> Result<double> { return finite_result(redemption * (1.0 - discount_rate * yf.to_double())); });
}

auto yield_disc(const Date& settlement, const Date& maturity, double price, double redemption,
                DayCount basis) -> Result<double> {
    return year_fraction(settlement, maturity, basis).and_then([&](const auto& yf) -> Result<double> {
        const double t = yf.to_double();
        if (t == 0.0 || price == 0.0) { return make_error<double>(MathError::division_by_zero); }
        return finite_result((redemption - price) / price / t);
    });
}

namespace {
// The days that a bill runs, 1 to 366.
auto bill_days(const Date& settlement, const Date& maturity) -> Result<double> {
    if (!on_calendar(settlement) || !on_calendar(maturity)) {
        return make_error<double>(MathError::domain_error);
    }
    const std::int64_t days = maturity.serial - settlement.serial;
    return days > 0 && days <= 366 ? Result<double>{static_cast<double>(days)} : make_error<double>(MathError::domain_error);
}
}  // namespace

auto tbill_price(const Date& settlement, const Date& maturity, double discount_rate)
    -> Result<double> {
    return bill_days(settlement, maturity).and_then([&](double dsm) {
        return finite_result(100.0 * (1.0 - discount_rate * dsm / 360.0));  // actual/360 discount
    });
}

auto tbill_yield(const Date& settlement, const Date& maturity, double price) -> Result<double> {
    return bill_days(settlement, maturity).and_then([&](double dsm) {
        return price <= 0.0 ? make_error<double>(MathError::domain_error)
                            : finite_result((100.0 - price) / price * 360.0 / dsm);
    });
}

auto tbill_eq(const Date& settlement, const Date& maturity, double discount_rate) -> Result<double> {
    // Bond-equivalent yield. Excel's exact form is piecewise (>182 days uses a quadratic);
    // this uses the ≤182-day simple form, which diverges from Excel for longer bills — a
    // documented convention divergence (see docs/reference/finance.md).
    return bill_days(settlement, maturity).and_then([&](double dsm) {
        const double den = 360.0 - discount_rate * dsm;
        return den == 0.0 ? make_error<double>(MathError::division_by_zero)
                          : finite_result(365.0 * discount_rate / den);
    });
}

// --- Swaps (numerical, discount-factor based) -------------------------------

auto interest_rate_swap_value(double notional, double fixed_rate, std::span<const double> accruals,
                              std::span<const double> discount_factors,
                              std::span<const double> forward_rates) -> Result<double> {
    const std::size_t n = accruals.size();
    if (n == 0 || discount_factors.size() != n || forward_rates.size() != n) {
        return make_error<double>(MathError::domain_error);
    }
    double value = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        value += discount_factors[i] * accruals[i] * (forward_rates[i] - fixed_rate);
    }
    return finite_result(notional * value);  // payer swap (pay fixed, receive floating)
}

auto swap_par_rate(std::span<const double> accruals, std::span<const double> discount_factors,
                   std::span<const double> forward_rates) -> Result<double> {
    const std::size_t n = accruals.size();
    if (n == 0 || discount_factors.size() != n || forward_rates.size() != n) {
        return make_error<double>(MathError::domain_error);
    }
    double float_pv = 0.0;
    double annuity = 0.0;
    for (std::size_t i = 0; i < n; ++i) {
        float_pv += discount_factors[i] * accruals[i] * forward_rates[i];
        annuity += discount_factors[i] * accruals[i];
    }
    if (annuity == 0.0) { return make_error<double>(MathError::division_by_zero); }
    return finite_result(float_pv / annuity);
}

auto currency_swap_value(double domestic_leg_pv, double foreign_leg_pv, double fx_spot)
    -> Result<double> {
    return finite_result(domestic_leg_pv - fx_spot * foreign_leg_pv);
}

// --- Fluent layer -----------------------------------------------------------

auto CashflowSchedule::at(const Date& when, const BigRational& amount) -> CashflowSchedule& {
    dated_ = true;
    dates_.push_back(when);
    amounts_.push_back(amount);
    return *this;
}

auto CashflowSchedule::flow(const BigRational& amount) -> CashflowSchedule& {
    amounts_.push_back(amount);
    return *this;
}

auto CashflowSchedule::net_present_value(const BigRational& rate_) const -> Result<BigRational> {
    // Discount flow i by i periods (flow 0 undiscounted) — the IRR/NPV-at-time-0 convention.
    const BigRational base = q_one().add(rate_);
    if (base.is_zero()) { return make_error<BigRational>(MathError::division_by_zero); }
    if (too_long(base, static_cast<std::int64_t>(amounts_.size()))) {
        return make_error<BigRational>(MathError::not_implemented);
    }
    BigRational acc = BigRational::from_int(0);
    return try_for_each(std::views::iota(0UZ, amounts_.size()), [&](std::size_t i) -> Result<void> {
        return base.pow(static_cast<std::int64_t>(i)).and_then([&](const auto& disc_pow) { return amounts_[i].divide(disc_pow); }).transform([&](const auto& term) { acc = acc.add(term); });
    }).and_then([&]() -> Result<BigRational> { return std::move(acc); });
}

auto CashflowSchedule::internal_rate_of_return(double guess) const -> Result<double> {
    std::vector<double> v;
    v.reserve(amounts_.size());
    for (const auto& a : amounts_) { v.push_back(a.to_double()); }
    return irr(v, guess);
}

auto CashflowSchedule::extended_irr(double guess) const -> Result<double> {
    if (!dated_) { return make_error<double>(MathError::domain_error); }
    std::vector<double> v;
    v.reserve(amounts_.size());
    for (const auto& a : amounts_) { v.push_back(a.to_double()); }
    return xirr(v, dates_, guess);
}

}  // namespace nimblecas::finance
