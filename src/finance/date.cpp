// Implementation of nimblecas.finance.date.
// @author Olumuyiwa Oluwasanmi

module nimblecas.finance.date;

import std;
import nimblecas.core;

namespace nimblecas::finance {

namespace {

[[nodiscard]] auto is_leap(int y) -> bool { return (y % 4 == 0 && y % 100 != 0) || y % 400 == 0; }

[[nodiscard]] auto days_in_month(int y, int m) -> int {
    return static_cast<int>(static_cast<unsigned>((std::chrono::year{y} / m / std::chrono::last).day()));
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

auto Date::on_calendar() const -> bool { return serial >= to_serial(1, 1, 1) && serial <= to_serial(9999, 12, 31); }

}  // namespace nimblecas::finance
