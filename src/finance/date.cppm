// Calendar dates and the conventions that count their days.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.finance.date;

import std;
import nimblecas.core;

export namespace nimblecas::finance {

// Day-count conventions for the fixed-income layer. Year fractions are EXACT rationals
// because calendar dates are integers; only the subsequent power (1+y)^t with fractional
// t is numerical.
enum class DayCount : std::uint8_t {
    thirty_360,   // US (NASD) 30/360 — Excel basis 0
    // ISDA 2006: the days that fall in leap years over 366 plus the others over 365. This is
    // not Excel's basis-1 average-year rule. The ICMA rule needs the coupon period as well as
    // the two dates, so it is a function of its own: actual_actual_icma.
    actual_actual_isda,
    actual_360,   // Excel basis 2
    actual_365,   // Excel basis 3
    thirty_360e,  // European 30E/360 — Excel basis 4
};

// A proleptic Gregorian calendar date, stored as a serial day number so differences are
// exact integers. Construction validates the calendar (bad y/m/d -> domain_error).
struct Date {
    std::int64_t serial{0};  // days since 1899-12-31 (Excel-compatible epoch, day 1 = 1900-01-01)

    [[nodiscard]] static auto of(int year, int month, int day) -> Result<Date>;
    [[nodiscard]] auto ymd() const -> std::tuple<int, int, int>;
    // Whether the day lies in the years 1 to 9999, as every one made by `of` does.
    [[nodiscard]] auto on_calendar() const -> bool;
    [[nodiscard]] auto operator<=>(const Date& o) const noexcept -> std::strong_ordering {
        return serial <=> o.serial;
    }
    [[nodiscard]] auto operator==(const Date& o) const noexcept -> bool {
        return serial == o.serial;
    }
};

}  // namespace nimblecas::finance
