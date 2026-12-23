// Calendars, time scales, Earth orientation and coordinates.
// @author Olumuyiwa Oluwasanmi

module nimblecas.astro_time;

import std;
import nimblecas.core;
import nimblecas.astrodynamics;

namespace nimblecas::astro {
namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kTwoPi = 2.0 * std::numbers::pi;
constexpr double kArcsec = std::numbers::pi / 648000.0;
constexpr double kDay = 86400.0;
constexpr double kJ2000 = 2451545.0;
constexpr double kCentury = 36525.0;
constexpr double kTtMinusTai = 32.184;

auto finite(double v) -> bool { return std::isfinite(v); }
auto finite3(const Vec3& v) -> bool { return std::ranges::all_of(v, [](double x) { return std::isfinite(x); }); }

// Within the span of dates that the functions accept at all.
auto usable(const JulianDate& d) -> bool {
    return finite(d.day) && finite(d.fraction) && std::abs(d.day) <= 1e8 && std::abs(d.fraction) <= 1e8;
}

// Julian centuries from J2000, or nothing when the date is unusable or beyond 100 centuries.
auto centuries(const JulianDate& d) -> Result<double> {
    if (!usable(d)) {
        return make_error<double>(MathError::domain_error);
    }
    const double t = ((d.day - kJ2000) + d.fraction) / kCentury;
    if (!(std::abs(t) <= 100.0)) {
        return make_error<double>(MathError::not_implemented);
    }
    return t;
}

// c0 + c1 t + c2 t^2 + ...
template <std::size_t N>
auto polynomial(const std::array<double, N>& c, double t) -> double {
    double sum = 0.0;
    for (const double k : c | std::views::reverse) {
        sum = sum * t + k;
    }
    return sum;
}

// --- Calendars -----------------------------------------------------------------------------------

auto leap_year(int year, CalendarKind kind) -> bool {
    if (kind == CalendarKind::julian) {
        return year % 4 == 0;
    }
    return year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
}

auto month_length(int year, int month, CalendarKind kind) -> int {
    constexpr std::array<int, 12> kLength{31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
    return kLength.at(static_cast<std::size_t>(month - 1)) + (month == 2 && leap_year(year, kind) ? 1 : 0);
}

// The Julian day number of the noon of a date.
auto day_number(int year, int month, int day, CalendarKind kind) -> long long {
    const long long a = (14 - month) / 12;
    const long long y = static_cast<long long>(year) + 4800 - a;
    const long long m = month + 12 * a - 3;
    const long long common = day + (153 * m + 2) / 5 + 365 * y + y / 4;
    return kind == CalendarKind::gregorian ? common - y / 100 + y / 400 - 32045 : common - 32083;
}

struct Date {
    int year;
    int month;
    int day;
};

// The inverse of day_number, for day numbers >= 0.
auto date_of(long long number, CalendarKind kind) -> Date {
    long long b = 0;
    long long c = number + 32082;
    if (kind == CalendarKind::gregorian) {
        const long long a = number + 32044;
        b = (4 * a + 3) / 146097;
        c = a - 146097 * b / 4;
    }
    const long long d = (4 * c + 3) / 1461;
    const long long e = c - 1461 * d / 4;
    const long long m = (5 * e + 2) / 153;
    return {static_cast<int>(100 * b + d - 4800 + m / 10), static_cast<int>(m + 3 - 12 * (m / 10)),
            static_cast<int>(e - (153 * m + 2) / 5 + 1)};
}

auto valid_date(int year, int month, int day, CalendarKind kind) -> bool {
    return year >= -4712 && year <= 100000 && month >= 1 && month <= 12 && day >= 1 &&
           day <= month_length(year, month, kind);
}

// --- Leap seconds --------------------------------------------------------------------------------

struct Leap {
    int year;
    int month;
    int seconds;  // TAI - UTC from the first day of this month
};

// From the file Leap_Second.dat of the IERS ("Updated through IERS Bulletin 72 issued in July
// 2026", "File expires on 28 June 2027"), as distributed with astropy_iers_data.
constexpr std::array<Leap, 28> kLeaps{{
    {1972, 1, 10}, {1972, 7, 11}, {1973, 1, 12}, {1974, 1, 13}, {1975, 1, 14}, {1976, 1, 15},
    {1977, 1, 16}, {1978, 1, 17}, {1979, 1, 18}, {1980, 1, 19}, {1981, 7, 20}, {1982, 7, 21},
    {1983, 7, 22}, {1985, 7, 23}, {1988, 1, 24}, {1990, 1, 25}, {1991, 1, 26}, {1992, 7, 27},
    {1993, 7, 28}, {1994, 7, 29}, {1996, 1, 30}, {1997, 7, 31}, {1999, 1, 32}, {2006, 1, 33},
    {2009, 1, 34}, {2012, 7, 35}, {2015, 7, 36}, {2017, 1, 37},
}};

auto first_leap_day() -> long long { return day_number(1972, 1, 1, CalendarKind::gregorian); }
auto last_leap_day() -> long long { return day_number(2027, 6, 28, CalendarKind::gregorian); }

// TAI - UTC on the day number, which lies inside the table.
auto offset_on(long long number) -> int {
    int seconds = kLeaps.front().seconds;
    for (const Leap& l : kLeaps) {
        if (number >= day_number(l.year, l.month, 1, CalendarKind::gregorian)) {
            seconds = l.seconds;
        }
    }
    return seconds;
}

auto day_length(long long number) -> double {
    return number < last_leap_day() ? kDay + (offset_on(number + 1) - offset_on(number)) : kDay;
}

// The UTC time whose second count since 0h is `seconds`.
auto clock_time(const Date& date, double seconds) -> CalendarTime {
    CalendarTime out{date.year, date.month, date.day};
    out.hour = std::min(23, static_cast<int>(seconds / 3600.0));
    out.minute = std::min(59, static_cast<int>((seconds - 3600.0 * out.hour) / 60.0));
    out.second = seconds - 3600.0 * out.hour - 60.0 * out.minute;
    return out;
}

// --- Rotations -----------------------------------------------------------------------------------

// The frame rotations of SOFA: the coordinates of a fixed vector when the axes turn by `angle`.
auto frame_rotation(std::size_t axis, double angle) -> Matrix3 {
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    Matrix3 m{{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
    const std::size_t i = (axis + 1) % 3;
    const std::size_t j = (axis + 2) % 3;
    m.at(i).at(i) = c;
    m.at(i).at(j) = s;
    m.at(j).at(i) = -s;
    m.at(j).at(j) = c;
    return m;
}

auto product(const Matrix3& a, const Matrix3& b) -> Matrix3 {
    Matrix3 out{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            out.at(i).at(j) = a.at(i)[0] * b[0].at(j) + a.at(i)[1] * b[1].at(j) + a.at(i)[2] * b[2].at(j);
        }
    }
    return out;
}

auto times(const Matrix3& m, const Vec3& v) -> Vec3 {
    Vec3 out{};
    for (std::size_t i = 0; i < 3; ++i) {
        out.at(i) = m.at(i)[0] * v[0] + m.at(i)[1] * v[1] + m.at(i)[2] * v[2];
    }
    return out;
}
auto times_transposed(const Matrix3& m, const Vec3& v) -> Vec3 {
    Vec3 out{};
    for (std::size_t i = 0; i < 3; ++i) {
        out.at(i) = m[0].at(i) * v[0] + m[1].at(i) * v[1] + m[2].at(i) * v[2];
    }
    return out;
}
auto checked(const Vec3& v) -> Result<Vec3> {
    if (!finite3(v)) {
        return make_error<Vec3>(MathError::overflow);
    }
    return v;
}

// --- Precession and nutation ---------------------------------------------------------------------

auto obliquity_at(double t) -> double {
    return polynomial(std::array{84381.406, -46.836769, -0.0001831, 0.00200340, -0.000000576,
                                 -0.0000000434}, t) * kArcsec;
}

struct FukushimaWilliams {
    double gamma;
    double phi;
    double psi;
    double epsilon;
};
auto precession_angles(double t) -> FukushimaWilliams {
    return {polynomial(std::array{-0.052928, 10.556378, 0.4932044, -0.00031238, -0.000002788,
                                  0.0000000260}, t) * kArcsec,
            polynomial(std::array{84381.412819, -46.811016, 0.0511268, 0.00053289, -0.000000440,
                                  -0.0000000176}, t) * kArcsec,
            polynomial(std::array{-0.041775, 5038.481484, 1.5584175, -0.00018522, -0.000026452,
                                  -0.0000000148}, t) * kArcsec,
            obliquity_at(t)};
}

// R1(-epsilon) R3(-psi) R1(phi) R3(gamma)
auto from_angles(double gamma, double phi, double psi, double epsilon) -> Matrix3 {
    return product(frame_rotation(0, -epsilon),
                   product(frame_rotation(2, -psi),
                           product(frame_rotation(0, phi), frame_rotation(2, gamma))));
}

// IAU 2000B: 77 luni-solar terms and a constant in place of the planetary ones.
auto nutation_at(double t) -> Nutation {
    const auto argument = [t](double at_epoch, double rate) {
        return std::fmod(at_epoch + rate * t, 1296000.0) * kArcsec;
    };
    const std::array<double, 5> delaunay{argument(485868.249036, 1717915923.2178),
                                         argument(1287104.79305, 129596581.0481),
                                         argument(335779.526232, 1739527262.8478),
                                         argument(1072260.70369, 1602961601.2090),
                                         argument(450160.398036, -6962890.5431)};
    double longitude = 0.0;
    double obliquity = 0.0;
    for (const auto& term : detail::nutation_terms | std::views::reverse) {
        double angle = 0.0;
        for (std::size_t k = 0; k < 5; ++k) {
            angle += term.at(k) * delaunay.at(k);
        }
        angle = std::fmod(angle, kTwoPi);
        const double s = std::sin(angle);
        const double c = std::cos(angle);
        longitude += (term[5] + term[6] * t) * s + term[7] * c;
        obliquity += (term[8] + term[9] * t) * c + term[10] * s;
    }
    const double unit = kArcsec / 1e7;
    return {longitude * unit - 0.135e-3 * kArcsec, obliquity * unit + 0.388e-3 * kArcsec};
}

auto turn(double angle) -> double {
    const double r = std::fmod(angle, kTwoPi);
    const double positive = r < 0.0 ? r + kTwoPi : r;
    return positive < kTwoPi ? positive : 0.0;
}

auto era_at(const JulianDate& ut1) -> double {
    const double d1 = std::min(ut1.day, ut1.fraction);
    const double d2 = std::max(ut1.day, ut1.fraction);
    const double t = d1 + (d2 - kJ2000);
    const double f = std::fmod(d1, 1.0) + std::fmod(d2, 1.0);
    return turn(kTwoPi * (f + 0.7790572732640 + 0.00273781191135448 * t));
}

auto gmst_at(const JulianDate& ut1, double t) -> double {
    return turn(era_at(ut1) + polynomial(std::array{0.014506, 4612.156534, 1.3915817, -0.00000044,
                                                    -0.000029956, -0.0000000368}, t) * kArcsec);
}

auto valid_shape(const Ellipsoid& e) -> bool {
    return finite(e.radius) && e.radius > 0.0 && e.flattening >= 0.0 && e.flattening < 0.5;
}

// ICRS to galactic (SOFA iauIcrs2g).
constexpr Matrix3 kGalactic{{{-0.054875560416215368492398900454, -0.873437090234885048760383168409,
                              -0.483835015548713226831774175116},
                             {+0.494109427875583673525222371358, -0.444829629960011178146614061616,
                              +0.746982244497218890527388004556},
                             {-0.867666149019004701181616534570, -0.198076373431201528180486091412,
                              +0.455983776175066922272100478348}}};

}  // namespace

auto julian_date(const CalendarTime& c, CalendarKind kind) -> Result<JulianDate> {
    if (!valid_date(c.year, c.month, c.day, kind) || c.hour < 0 || c.hour > 23 || c.minute < 0 ||
        c.minute > 59 || !(c.second >= 0.0) || !(c.second < 60.0)) {
        return make_error<JulianDate>(MathError::domain_error);
    }
    return JulianDate{static_cast<double>(day_number(c.year, c.month, c.day, kind)) - 0.5,
                      (3600.0 * c.hour + 60.0 * c.minute + c.second) / kDay};
}

auto calendar_from_julian(const JulianDate& d, CalendarKind kind) -> Result<CalendarTime> {
    if (!usable(d)) {
        return make_error<CalendarTime>(MathError::domain_error);
    }
    // Split both parts into whole days from a midnight and a fraction, so that neither is rounded.
    const double first = d.day + 0.5;
    const double whole = std::floor(first) + std::floor(d.fraction);
    double fraction = (first - std::floor(first)) + (d.fraction - std::floor(d.fraction));
    const double carry = std::floor(fraction);
    fraction -= carry;
    const double number = whole + carry;
    if (!(number >= 0.0) || !(number < 4e7)) {
        return make_error<CalendarTime>(MathError::domain_error);
    }
    const Date date = date_of(static_cast<long long>(number), kind);
    return clock_time(date, fraction * kDay);
}

auto add_seconds(const JulianDate& d, double seconds) -> Result<JulianDate> {
    if (!usable(d) || !finite(seconds)) {
        return make_error<JulianDate>(MathError::domain_error);
    }
    const double days = seconds / kDay;
    const double whole = std::floor(days);
    const JulianDate out{d.day + whole, d.fraction + (days - whole)};
    if (!usable(out)) {
        return make_error<JulianDate>(MathError::domain_error);
    }
    return out;
}

auto seconds_between(const JulianDate& earlier, const JulianDate& later) -> Result<double> {
    if (!usable(earlier) || !usable(later)) {
        return make_error<double>(MathError::domain_error);
    }
    return ((later.day - earlier.day) + (later.fraction - earlier.fraction)) * kDay;
}

auto delta_at(int year, int month, int day) -> Result<int> {
    if (!valid_date(year, month, day, CalendarKind::gregorian)) {
        return make_error<int>(MathError::domain_error);
    }
    const long long number = day_number(year, month, day, CalendarKind::gregorian);
    if (number < first_leap_day() || number > last_leap_day()) {
        return make_error<int>(MathError::not_implemented);
    }
    return offset_on(number);
}

auto utc_to_tai(const CalendarTime& utc) -> Result<JulianDate> {
    const auto offset = delta_at(utc.year, utc.month, utc.day);
    if (!offset) {
        return make_error<JulianDate>(offset.error());
    }
    const long long number = day_number(utc.year, utc.month, utc.day, CalendarKind::gregorian);
    const bool last_minute = utc.hour == 23 && utc.minute == 59;
    const double limit = last_minute ? 60.0 + (day_length(number) - kDay) : 60.0;
    if (utc.hour < 0 || utc.hour > 23 || utc.minute < 0 || utc.minute > 59 || !(utc.second >= 0.0) ||
        !(utc.second < limit)) {
        return make_error<JulianDate>(MathError::domain_error);
    }
    const double seconds = 3600.0 * utc.hour + 60.0 * utc.minute + utc.second + *offset;
    return JulianDate{static_cast<double>(number) - 0.5, seconds / kDay};
}

auto tai_to_utc(const JulianDate& tai) -> Result<CalendarTime> {
    if (!usable(tai)) {
        return make_error<CalendarTime>(MathError::domain_error);
    }
    const double approximate = std::floor((tai.day + 0.5) + tai.fraction);
    if (!(approximate >= static_cast<double>(first_leap_day()) - 1.0 &&
          approximate <= static_cast<double>(last_leap_day()) + 1.0)) {
        return make_error<CalendarTime>(MathError::not_implemented);
    }
    // The UTC day is this one or a neighbour: find the one whose seconds contain the instant.
    const auto guess = static_cast<long long>(approximate);
    for (long long number = guess + 1; number >= guess - 1; --number) {
        if (number < first_leap_day() || number > last_leap_day()) {
            continue;
        }
        const double seconds = ((tai.day - (static_cast<double>(number) - 0.5)) + tai.fraction) * kDay -
                               offset_on(number);
        // An instant within the rounding before midnight is midnight: seen from the day before, its second
        // can round to the length of that day.
        if (seconds > -2e-11 && seconds < day_length(number)) {
            return clock_time(date_of(number, CalendarKind::gregorian), std::max(0.0, seconds));
        }
    }
    return make_error<CalendarTime>(MathError::not_implemented);
}

auto tai_to_tt(const JulianDate& tai) -> Result<JulianDate> { return add_seconds(tai, kTtMinusTai); }
auto tt_to_tai(const JulianDate& tt) -> Result<JulianDate> { return add_seconds(tt, -kTtMinusTai); }

namespace {

auto tdb_minus_tt(const JulianDate& date) -> Result<double> {
    const auto t = centuries(date);
    if (!t) {
        return make_error<double>(t.error());
    }
    // 1600 to 2200
    if (!(*t >= -4.01 && *t <= 2.01)) {
        return make_error<double>(MathError::not_implemented);
    }
    const double c = *t;
    return 0.001657 * std::sin(628.3076 * c + 6.2401) + 0.000022 * std::sin(575.3385 * c + 4.2970) +
           0.000014 * std::sin(1256.6152 * c + 6.1969) + 0.000005 * std::sin(606.9777 * c + 4.0212) +
           0.000005 * std::sin(52.9691 * c + 0.4444) + 0.000002 * std::sin(21.3299 * c + 5.5431) +
           0.000010 * c * std::sin(628.3076 * c + 4.2490);
}

}  // namespace

auto tt_to_tdb(const JulianDate& tt) -> Result<JulianDate> {
    return tdb_minus_tt(tt).and_then([&](double s) { return add_seconds(tt, s); });
}
// The difference changes by less than 1e-12 s over its own size, so TDB serves as its argument.
auto tdb_to_tt(const JulianDate& tdb) -> Result<JulianDate> {
    return tdb_minus_tt(tdb).and_then([&](double s) { return add_seconds(tdb, -s); });
}

auto utc_to_ut1(const CalendarTime& utc, double dut1) -> Result<JulianDate> {
    if (!finite(dut1) || std::abs(dut1) > 1.0) {
        return make_error<JulianDate>(MathError::domain_error);
    }
    const auto tai = utc_to_tai(utc);
    if (!tai) {
        return tai;
    }
    const auto offset = delta_at(utc.year, utc.month, utc.day);
    return add_seconds(*tai, dut1 - offset.value_or(0));
}

auto earth_rotation_angle(const JulianDate& ut1) -> Result<double> {
    return centuries(ut1).transform([&](double) { return era_at(ut1); });
}

auto mean_sidereal_time(const JulianDate& ut1, const JulianDate& tt) -> Result<double> {
    const auto t = centuries(tt);
    if (!t || !centuries(ut1)) {
        return make_error<double>(t ? centuries(ut1).error() : t.error());
    }
    return gmst_at(ut1, *t);
}

auto apparent_sidereal_time(const JulianDate& ut1, const JulianDate& tt) -> Result<double> {
    const auto mean = mean_sidereal_time(ut1, tt);
    if (!mean) {
        return mean;
    }
    const double t = *centuries(tt);
    const Nutation n = nutation_at(t);
    const double node = std::fmod(450160.398036 - 6962890.5431 * t, 1296000.0) * kArcsec;
    const double complementary = (2640.96e-6 * std::sin(node) + 63.52e-6 * std::sin(2.0 * node)) * kArcsec;
    return turn(*mean + n.longitude * std::cos(obliquity_at(t)) + complementary);
}

auto mean_obliquity(const JulianDate& tt) -> Result<double> {
    return centuries(tt).transform(obliquity_at);
}

auto nutation(const JulianDate& tt) -> Result<Nutation> { return centuries(tt).transform(nutation_at); }

auto bias_precession_matrix(const JulianDate& tt) -> Result<Matrix3> {
    return centuries(tt).transform([](double t) {
        const auto a = precession_angles(t);
        return from_angles(a.gamma, a.phi, a.psi, a.epsilon);
    });
}

auto precession_nutation_matrix(const JulianDate& tt) -> Result<Matrix3> {
    return centuries(tt).transform([](double t) {
        const auto a = precession_angles(t);
        const Nutation n = nutation_at(t);
        return from_angles(a.gamma, a.phi, a.psi + n.longitude, a.epsilon + n.obliquity);
    });
}

auto polar_motion_matrix(double xp, double yp, const JulianDate& tt) -> Result<Matrix3> {
    if (!finite(xp) || !finite(yp) || std::abs(xp) > 1e-4 || std::abs(yp) > 1e-4) {
        return make_error<Matrix3>(MathError::domain_error);
    }
    return centuries(tt).transform([&](double t) {
        const double locator = -47e-6 * t * kArcsec;
        return product(frame_rotation(0, -yp),
                       product(frame_rotation(1, -xp), frame_rotation(2, locator)));
    });
}

auto terrestrial_matrix(const JulianDate& tt, const JulianDate& ut1, double xp, double yp)
    -> Result<Matrix3> {
    const auto pole = polar_motion_matrix(xp, yp, tt);
    const auto theta = apparent_sidereal_time(ut1, tt);
    const auto npb = precession_nutation_matrix(tt);
    if (!pole || !theta || !npb) {
        return make_error<Matrix3>(!pole ? pole.error() : (!theta ? theta.error() : npb.error()));
    }
    return product(*pole, product(frame_rotation(2, *theta), *npb));
}

auto rotate_vector(const Matrix3& m, const Vec3& v) -> Result<Vec3> {
    if (!finite3(v) || !finite3(m[0]) || !finite3(m[1]) || !finite3(m[2])) {
        return make_error<Vec3>(MathError::domain_error);
    }
    return checked(times(m, v));
}
auto rotate_back(const Matrix3& m, const Vec3& v) -> Result<Vec3> {
    if (!finite3(v) || !finite3(m[0]) || !finite3(m[1]) || !finite3(m[2])) {
        return make_error<Vec3>(MathError::domain_error);
    }
    return checked(times_transposed(m, v));
}

auto wgs84() -> Ellipsoid { return {6378137.0, 1.0 / 298.257223563}; }
auto grs80() -> Ellipsoid { return {6378137.0, 1.0 / 298.257222101}; }

auto geocentric_from_geodetic(const Geodetic& place, const Ellipsoid& shape) -> Result<Vec3> {
    if (!valid_shape(shape) || !finite(place.longitude) || !finite(place.height) ||
        !(std::abs(place.latitude) <= 0.5 * kPi)) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const double s = std::sin(place.latitude);
    const double c = std::cos(place.latitude);
    const double e2 = shape.flattening * (2.0 - shape.flattening);
    const double n = shape.radius / std::sqrt(1.0 - e2 * s * s);
    const double across = (n + place.height) * c;
    return checked({across * std::cos(place.longitude), across * std::sin(place.longitude),
                    (n * (1.0 - e2) + place.height) * s});
}

auto geodetic_from_geocentric(const Vec3& r, const Ellipsoid& shape) -> Result<Geodetic> {
    if (!valid_shape(shape) || !finite3(r) || !(std::hypot(r[0], r[1], r[2]) >= 0.5 * shape.radius)) {
        return make_error<Geodetic>(MathError::domain_error);
    }
    const double e2 = shape.flattening * (2.0 - shape.flattening);
    const double p = std::hypot(r[0], r[1]);
    double latitude = std::atan2(r[2], p * (1.0 - e2));
    for (int i = 0; i < 200; ++i) {
        const double s = std::sin(latitude);
        const double n = shape.radius / std::sqrt(1.0 - e2 * s * s);
        const double next = std::atan2(r[2] + e2 * n * s, p);
        const bool done = std::abs(next - latitude) <= 2e-16;
        latitude = next;
        if (done) {
            break;
        }
    }
    const double s = std::sin(latitude);
    const double height = p * std::cos(latitude) + r[2] * s - shape.radius * std::sqrt(1.0 - e2 * s * s);
    if (!finite(height)) {
        return make_error<Geodetic>(MathError::overflow);
    }
    // The iteration contracts by e^2 a / r; check what it claims.
    const auto back = geocentric_from_geodetic({latitude, std::atan2(r[1], r[0]), height}, shape);
    const double scale = std::hypot(r[0], r[1], r[2]);
    if (!back || !(std::hypot((*back)[0] - r[0], (*back)[1] - r[1], (*back)[2] - r[2]) <= 1e-11 * scale)) {
        return make_error<Geodetic>(MathError::not_converged);
    }
    return Geodetic{latitude, std::atan2(r[1], r[0]), height};
}

auto look_angles(const Geodetic& station, const Vec3& target, const Ellipsoid& shape)
    -> Result<Horizontal> {
    const auto here = geocentric_from_geodetic(station, shape);
    if (!here || !finite3(target)) {
        return make_error<Horizontal>(here ? MathError::domain_error : here.error());
    }
    const Vec3 d{target[0] - (*here)[0], target[1] - (*here)[1], target[2] - (*here)[2]};
    const double sp = std::sin(station.latitude);
    const double cp = std::cos(station.latitude);
    const double sl = std::sin(station.longitude);
    const double cl = std::cos(station.longitude);
    const double east = -sl * d[0] + cl * d[1];
    const double north = -sp * cl * d[0] - sp * sl * d[1] + cp * d[2];
    const double up = cp * cl * d[0] + cp * sl * d[1] + sp * d[2];
    const double range = std::hypot(east, north, up);
    if (!(range > 0.0) || !finite(range)) {
        return make_error<Horizontal>(range == 0.0 ? MathError::domain_error : MathError::overflow);
    }
    const double level = std::hypot(east, north);
    const double azimuth = level > 0.0 ? turn(std::atan2(east, north)) : 0.0;
    return Horizontal{azimuth, std::atan2(up, level), range};
}

auto spherical_from_vector(const Vec3& v) -> Result<Spherical> {
    const double radius = std::hypot(v[0], v[1], v[2]);
    if (!finite3(v) || radius == 0.0) {
        return make_error<Spherical>(MathError::domain_error);
    }
    if (!finite(radius)) {
        return make_error<Spherical>(MathError::overflow);
    }
    const double level = std::hypot(v[0], v[1]);
    return Spherical{level > 0.0 ? turn(std::atan2(v[1], v[0])) : 0.0, std::atan2(v[2], level), radius};
}

auto vector_from_spherical(const Spherical& s) -> Result<Vec3> {
    if (!finite(s.longitude) || !(std::abs(s.latitude) <= 0.5 * kPi) || !finite(s.radius) || s.radius < 0.0) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const double level = s.radius * std::cos(s.latitude);
    return checked({level * std::cos(s.longitude), level * std::sin(s.longitude),
                    s.radius * std::sin(s.latitude)});
}

auto ecliptic_from_equatorial(const Vec3& v, double obliquity) -> Result<Vec3> {
    if (!finite3(v) || !finite(obliquity)) {
        return make_error<Vec3>(MathError::domain_error);
    }
    return checked(times(frame_rotation(0, obliquity), v));
}
auto equatorial_from_ecliptic(const Vec3& v, double obliquity) -> Result<Vec3> {
    return ecliptic_from_equatorial(v, -obliquity);
}

auto galactic_from_icrs(const Vec3& v) -> Result<Vec3> { return rotate_vector(kGalactic, v); }
auto icrs_from_galactic(const Vec3& v) -> Result<Vec3> { return rotate_back(kGalactic, v); }

}  // namespace nimblecas::astro
