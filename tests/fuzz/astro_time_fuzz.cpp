// Fuzz tests for nimblecas.astro_time (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.astro_time;

using namespace nimblecas;
using namespace nimblecas::astro;

namespace {

constexpr double kPi = std::numbers::pi;

auto bad_or(fuzz::Domain<double> d) -> fuzz::Domain<double> {
    return fuzz::mixed(std::move(d), fuzz::any_real(), 0.08);
}
auto small_int(int lo, int hi) -> fuzz::Domain<int> {
    return fuzz::mapped(fuzz::integers(lo, hi), [](std::int64_t v) { return static_cast<int>(v); });
}
// Julian dates: mostly the present, the whole accepted span, month ends and leap-second days.
auto dates() -> fuzz::Domain<JulianDate> {
    return {.draw = [](fuzz::Source& s) {
        const double unit = s.unit();
        double day = std::floor(2441317.0 + unit * 20500.0) + 0.5;
        if (s.chance(0.2)) {
            day = std::floor((unit - 0.3) * 6e6) + 0.5;
        }
        if (s.chance(0.1)) {
            constexpr std::array<double, 4> leaps{2457754.5, 2457204.5, 2456109.5, 2441499.5};
            day = leaps.at(s.below(4)) - 1.0;
        }
        double fraction = s.chance(0.1) ? (s.chance(0.5) ? 0.0 : 1.0 - 1e-6 * s.unit()) : s.unit() * 1.001;
        if (s.chance(0.05)) {
            day = fuzz::any_real().draw(s);
        }
        if (s.chance(0.03)) {
            fraction = fuzz::any_real().draw(s);
        }
        return JulianDate{day, fraction};
    }};
}
auto calendar_times() -> fuzz::Domain<CalendarTime> {
    return {.draw = [](fuzz::Source& s) {
        const auto pick = [&](int lo, int hi) {
            return lo + static_cast<int>(s.below(static_cast<std::uint64_t>(hi - lo + 1)));
        };
        CalendarTime c{pick(1968, 2030), pick(1, 12), pick(1, 31), pick(0, 23), pick(0, 59), s.unit() * 60.0};
        if (s.chance(0.15)) {
            c.year = pick(-4800, 3000);
        }
        if (s.chance(0.1)) {
            c = {2016, 12, 31, 23, 59, 59.0 + 2.1 * s.unit()};
        }
        if (s.chance(0.08)) {
            c.month = pick(-1, 14);
            c.day = pick(-1, 33);
        }
        if (s.chance(0.05)) {
            c.second = fuzz::any_real().draw(s);
        }
        return c;
    }};
}
auto vectors() -> fuzz::Domain<Vec3> {
    return {.draw = [](fuzz::Source& s) {
        Vec3 v{};
        const double scale = std::pow(10.0, 8.0 * s.unit() - 1.0);
        for (double& x : v) {
            x = scale * (2.0 * s.unit() - 1.0);
        }
        if (s.chance(0.1)) {
            v.at(s.below(3)) = fuzz::any_real().draw(s);
        }
        if (s.chance(0.05)) {
            v = {0.0, 0.0, s.chance(0.5) ? 0.0 : 7e6};
        }
        return v;
    }};
}
auto matrices() -> fuzz::Domain<Matrix3> {
    return {.draw = [](fuzz::Source& s) {
        return Matrix3{vectors().draw(s), vectors().draw(s), vectors().draw(s)};
    }};
}
auto kinds() -> fuzz::Domain<CalendarKind> {
    return fuzz::one_of(std::vector{CalendarKind::gregorian, CalendarKind::julian});
}

auto flat(const JulianDate& d) -> std::array<double, 2> { return {d.day, d.fraction}; }
auto flat(const CalendarTime& c) -> std::vector<double> {
    return {double(c.year), double(c.month), double(c.day), double(c.hour), double(c.minute), c.second};
}
auto flat(const Matrix3& m) -> std::vector<double> {
    std::vector<double> out;
    for (const Vec3& row : m) {
        out.insert(out.end(), row.begin(), row.end());
    }
    return out;
}
auto plain(double v) -> std::array<double, 1> { return {v}; }
auto plain(const JulianDate& d) -> std::array<double, 2> { return flat(d); }
auto plain(const Matrix3& m) -> std::vector<double> { return flat(m); }
auto plain(const Nutation& n) -> std::array<double, 2> { return {n.longitude, n.obliquity}; }
// A function of a date, with a result the fuzzer can look into.
template <class F>
auto flattened(F& f) {
    return [&f](const JulianDate& d) { return f(d).transform([](const auto& x) { return plain(x); }); };
}
auto length(const Vec3& a) -> double { return std::hypot(a[0], a[1], a[2]); }
auto gap(const Vec3& a, const Vec3& b) -> double { return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]); }

// --- Laws ----------------------------------------------------------------------------------------

auto calendar_round_trip(const JulianDate& d, CalendarKind kind) -> fuzz::Verdict {
    const auto c = calendar_from_julian(d, kind);
    if (!c) {
        return fuzz::skip();
    }
    if (c->year > 100000 || c->year < -4712) {
        return fuzz::skip();
    }
    const auto back = julian_date(*c, kind);
    if (!back) {
        return std::format("{}-{}-{} {}:{}:{} is refused", c->year, c->month, c->day, c->hour, c->minute, c->second);
    }
    const auto apart = seconds_between(d, *back);
    // Each part of the date is a double, good to its own last bit.
    const double allowed = 86400.0 * 4e-16 * (std::abs(d.fraction) + 1.0) + 1e-9;
    return apart && std::abs(*apart) <= allowed ? fuzz::pass()
                                                : fuzz::Verdict{std::format("{} s away", apart.value_or(-1))};
}

auto days_follow(const JulianDate& d) -> fuzz::Verdict {
    const auto one = calendar_from_julian({std::floor(d.day) + 0.5, 0.5}, CalendarKind::gregorian);
    const auto two = calendar_from_julian({std::floor(d.day) + 1.5, 0.5}, CalendarKind::gregorian);
    if (!one || !two) {
        return fuzz::skip();
    }
    const bool next = (two->year == one->year && two->month == one->month && two->day == one->day + 1) ||
                      (two->year == one->year && two->month == one->month + 1 && two->day == 1) ||
                      (two->year == one->year + 1 && two->month == 1 && two->day == 1 && one->month == 12);
    return next ? fuzz::pass() : fuzz::Verdict{"the next day is not the next date"};
}

auto utc_round_trip(const CalendarTime& c) -> fuzz::Verdict {
    const auto tai = utc_to_tai(c);
    if (!tai) {
        return fuzz::skip();
    }
    const auto back = tai_to_utc(*tai);
    if (!back) {
        return "TAI has no UTC";
    }
    const auto again = utc_to_tai(*back);
    const auto apart = again ? seconds_between(*tai, *again) : Result<double>{make_error<double>(MathError::domain_error)};
    return apart && std::abs(*apart) <= 1e-9 ? fuzz::pass() : fuzz::Verdict{"not the same instant"};
}

auto midnights_have_a_date(std::int64_t year, std::int64_t month, std::int64_t day, std::int64_t hour) -> fuzz::Verdict {
    // Mostly midnight, where the day changes.
    return utc_round_trip({static_cast<int>(year), static_cast<int>(month), static_cast<int>(day),
                           hour < 18 ? 0 : static_cast<int>(hour), 0, 0.0});
}

auto tai_round_trip(const JulianDate& tai) -> fuzz::Verdict {
    const auto utc = tai_to_utc(tai);
    if (!utc) {
        return fuzz::skip();
    }
    const auto back = utc_to_tai(*utc);
    if (!back) {
        // The first and last instants of the table round to a day outside it.
        return std::format("{}-{}-{} {}:{}:{} is refused", utc->year, utc->month, utc->day, utc->hour,
                           utc->minute, utc->second);
    }
    const auto apart = seconds_between(tai, *back);
    return apart && std::abs(*apart) <= 86400.0 * 4e-16 * (std::abs(tai.fraction) + 1.0) + 1e-9
               ? fuzz::pass()
               : fuzz::Verdict{std::format("{} s away", apart.value_or(-1))};
}

auto tdb_round_trip(const JulianDate& d) -> fuzz::Verdict {
    const auto tdb = tt_to_tdb(d);
    if (!tdb) {
        return fuzz::skip();
    }
    const auto back = tdb_to_tt(*tdb);
    if (!back) {
        return fuzz::skip();
    }
    const auto apart = seconds_between(d, *back);
    const auto offset = seconds_between(d, *tdb);
    return apart && std::abs(*apart) <= 1e-9 && offset && std::abs(*offset) < 0.0018
               ? fuzz::pass()
               : fuzz::Verdict{"TDB and back"};
}

auto rotations_are_orthogonal(const JulianDate& d, double xp, double yp) -> fuzz::Verdict {
    const auto m = terrestrial_matrix(d, d, xp, yp);
    if (!m) {
        return fuzz::skip();
    }
    const Vec3 v{1.0, -2.0, 3.0};
    const auto there = rotate_vector(*m, v);
    const auto back = there ? rotate_back(*m, *there) : there;
    if (!back || gap(*back, v) > 1e-13 || std::abs(length(*there) - length(v)) > 1e-13) {
        return "not a rotation";
    }
    const Vec3& a = (*m)[0];
    const Vec3& b = (*m)[1];
    const Vec3& c = (*m)[2];
    const double det = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) +
                       a[2] * (b[0] * c[1] - b[1] * c[0]);
    return std::abs(det - 1.0) <= 1e-13 ? fuzz::pass() : fuzz::Verdict{"a reflection"};
}

// The sidereal time advances by about 1.0027379 turns a day.
auto the_earth_turns(const JulianDate& d) -> fuzz::Verdict {
    const auto a = apparent_sidereal_time(d, d);
    const JulianDate later{d.day, d.fraction + 0.01};
    const auto b = apparent_sidereal_time(later, later);
    if (!a || !b || std::abs(d.day - 2451545.0) > 40000.0 || std::abs(d.fraction) > 10.0) {
        return fuzz::skip();
    }
    const double turned = std::remainder(*b - *a, 2.0 * kPi);
    return std::abs(turned - 0.01 * 1.0027378 * 2.0 * kPi) <= 1e-6 ? fuzz::pass()
                                                                     : fuzz::Verdict{std::format("{}", turned)};
}

auto geodetic_round_trip(double latitude, double longitude, double height) -> fuzz::Verdict {
    const auto r = geocentric_from_geodetic({latitude, longitude, height}, wgs84());
    if (!r || height < -1e6 || height > 1e12) {
        return fuzz::skip();
    }
    const auto g = geodetic_from_geocentric(*r, wgs84());
    if (!g) {
        return "refused: " + std::string{to_string_view(g.error())};
    }
    const bool angles = std::abs(g->latitude - latitude) <= 1e-12 &&
                        std::abs(std::remainder(g->longitude - longitude, 2.0 * kPi)) * std::cos(latitude) <= 1e-9;
    return angles && std::abs(g->height - height) <= 1e-8 + 1e-14 * std::abs(height)
               ? fuzz::pass()
               : fuzz::Verdict{std::format("{} {} {}", g->latitude, g->longitude, g->height)};
}

auto coordinates_round_trip(const Vec3& v, double obliquity) -> fuzz::Verdict {
    const auto s = spherical_from_vector(v);
    if (!s || !(length(v) < 1e150) || !(length(v) > 1e-150)) {
        return fuzz::skip();
    }
    const auto back = vector_from_spherical(*s);
    if (!back || gap(*back, v) > 1e-14 * length(v)) {
        return "spherical";
    }
    const auto g = galactic_from_icrs(v);
    const auto h = g ? icrs_from_galactic(*g) : g;
    if (!h || gap(*h, v) > 1e-14 * length(v)) {
        return "galactic";
    }
    const auto e = ecliptic_from_equatorial(v, obliquity);
    const auto f = e ? equatorial_from_ecliptic(*e, obliquity) : e;
    return !e || (f && gap(*f, v) <= 1e-14 * length(v)) ? fuzz::pass() : fuzz::Verdict{"ecliptic"};
}

// The velocity of a planet is the derivative of its position to the accuracy of the model, whose
// velocities leave out the derivatives of the periodic terms.
auto planets_move_as_they_say(int index, const JulianDate& d) -> fuzz::Verdict {
    const auto planet = static_cast<Planet>(index);
    const auto s = planet_state(planet, d);
    const auto a = planet_state(planet, {d.day, d.fraction - 0.5});
    const auto b = planet_state(planet, {d.day, d.fraction + 0.5});
    if (!s || !a || !b || std::abs(d.fraction) > 10.0) {
        return fuzz::skip();
    }
    const Vec3 rate{b->r[0] - a->r[0], b->r[1] - a->r[1], b->r[2] - a->r[2]};
    return gap(rate, s->v) <= 1e-2 * length(s->v) ? fuzz::pass()
                                                   : fuzz::Verdict{std::format("off by {}", gap(rate, s->v) / length(s->v))};
}

}  // namespace

auto main() -> int {
    fuzz::Suite suite("nimblecas.astro_time", 600);
    const auto date = dates();
    const auto real = fuzz::any_real();
    const auto angle = bad_or(fuzz::reals(-7.0, 7.0));
    const auto latitude = bad_or(fuzz::reals(-1.5708, 1.5708));
    const auto pole = bad_or(fuzz::reals(-5e-6, 5e-6));
    const auto length_like = bad_or(fuzz::magnitudes(-1.0, 8.0, true));
    const auto shape = fuzz::Domain<Ellipsoid>{.draw = [](fuzz::Source& s) {
        if (s.chance(0.2)) {
            return Ellipsoid{fuzz::any_real().draw(s), fuzz::any_real().draw(s)};
        }
        return Ellipsoid{6378137.0, 0.4 * s.unit() * s.unit()};
    }};
    suite.function("julian_date",
                   [](const CalendarTime& c, CalendarKind k) {
                       return julian_date(c, k).transform([](const JulianDate& d) { return flat(d); });
                   },
                   calendar_times(), kinds())
        .function("calendar_from_julian",
                  [](const JulianDate& d, CalendarKind k) {
                      return calendar_from_julian(d, k).transform([](const CalendarTime& c) { return flat(c); });
                  },
                  date, kinds())
        .function("add_seconds",
                  [](const JulianDate& d, double s) {
                      return add_seconds(d, s).transform([](const JulianDate& x) { return flat(x); });
                  },
                  date, bad_or(fuzz::magnitudes(-3.0, 9.0, true)))
        .function("seconds_between", seconds_between, date, date)
        .function("delta_at", delta_at, small_int(1960, 2035), small_int(-1, 14), small_int(-1, 33))
        .function("utc_to_tai",
                  [](const CalendarTime& c) {
                      return utc_to_tai(c).transform([](const JulianDate& d) { return flat(d); });
                  },
                  calendar_times())
        .function("tai_to_utc",
                  [](const JulianDate& d) {
                      return tai_to_utc(d).transform([](const CalendarTime& c) { return flat(c); });
                  },
                  date)
        .function("utc_to_ut1",
                  [](const CalendarTime& c, double dut1) {
                      return utc_to_ut1(c, dut1).transform([](const JulianDate& d) { return flat(d); });
                  },
                  calendar_times(), bad_or(fuzz::reals(-1.0, 1.0)))
        .function("mean_sidereal_time", mean_sidereal_time, date, date)
        .function("apparent_sidereal_time", apparent_sidereal_time, date, date)
        .function("polar_motion_matrix",
                  [](double x, double y, const JulianDate& d) {
                      return polar_motion_matrix(x, y, d).transform([](const Matrix3& m) { return flat(m); });
                  },
                  pole, pole, date)
        .function("terrestrial_matrix",
                  [](const JulianDate& tt, const JulianDate& ut1, double x, double y) {
                      return terrestrial_matrix(tt, ut1, x, y).transform([](const Matrix3& m) { return flat(m); });
                  },
                  date, date, pole, pole)
        .function("rotate_vector", rotate_vector, matrices(), vectors())
        .function("rotate_back", rotate_back, matrices(), vectors())
        .function("wgs84", [](bool) { const auto e = wgs84(); return std::array{e.radius, e.flattening}; },
                  fuzz::Arbitrary<bool>::make())
        .function("grs80", [](bool) { const auto e = grs80(); return std::array{e.radius, e.flattening}; },
                  fuzz::Arbitrary<bool>::make())
        .function("geocentric_from_geodetic",
                  [](double a, double b, double h, const Ellipsoid& e) {
                      return geocentric_from_geodetic({a, b, h}, e);
                  },
                  latitude, angle, length_like, shape)
        .function("geodetic_from_geocentric",
                  [](const Vec3& r, const Ellipsoid& e) {
                      return geodetic_from_geocentric(r, e).transform(
                          [](const Geodetic& g) { return std::array{g.latitude, g.longitude, g.height}; });
                  },
                  vectors(), shape)
        .function("look_angles",
                  [](double a, double b, double h, const Vec3& target, const Ellipsoid& e) {
                      return look_angles({a, b, h}, target, e).transform(
                          [](const Horizontal& x) { return std::array{x.azimuth, x.elevation, x.range}; });
                  },
                  latitude, angle, length_like, vectors(), shape)
        .function("spherical_from_vector",
                  [](const Vec3& v) {
                      return spherical_from_vector(v).transform(
                          [](const Spherical& s) { return std::array{s.longitude, s.latitude, s.radius}; });
                  },
                  vectors())
        .function("vector_from_spherical",
                  [](double a, double b, double r) { return vector_from_spherical({a, b, r}); }, angle, latitude,
                  length_like)
        .function("ecliptic_from_equatorial", ecliptic_from_equatorial, vectors(), angle)
        .function("equatorial_from_ecliptic", equatorial_from_ecliptic, vectors(), angle)
        .function("galactic_from_icrs", galactic_from_icrs, vectors())
        .function("icrs_from_galactic", icrs_from_galactic, vectors())
        .function("planet_state",
                  [](int p, const JulianDate& d) {
                      return planet_state(static_cast<Planet>(p), d).transform(
                          [](const State& s) { return std::array{s.r, s.v}; });
                  },
                  small_int(-1, 9), date)
        .function("sun_position", [](const JulianDate& d) { return sun_position(d); }, date)
        .function("moon_position", [](const JulianDate& d) { return moon_position(d); }, date);
    suite.function("tai_to_tt", flattened(tai_to_tt), date)
        .function("tt_to_tai", flattened(tt_to_tai), date)
        .function("tt_to_tdb", flattened(tt_to_tdb), date)
        .function("tdb_to_tt", flattened(tdb_to_tt), date)
        .function("earth_rotation_angle", flattened(earth_rotation_angle), date)
        .function("mean_obliquity", flattened(mean_obliquity), date)
        .function("nutation", flattened(nutation), date)
        .function("bias_precession_matrix", flattened(bias_precession_matrix), date)
        .function("precession_nutation_matrix", flattened(precession_nutation_matrix), date);

    suite.law("calendar_round_trip", calendar_round_trip, date, kinds())
        .law("days_follow", days_follow, date)
        .law("utc_round_trip", utc_round_trip, calendar_times())
        .law("midnights_have_a_date", midnights_have_a_date, fuzz::integers(1972, 2027), fuzz::integers(1, 12),
             fuzz::integers(1, 28), fuzz::integers(0, 23))
        .law("tai_round_trip", tai_round_trip, date)
        .law("tdb_round_trip", tdb_round_trip, date)
        .law("rotations_are_orthogonal", rotations_are_orthogonal, date, fuzz::reals(-5e-6, 5e-6),
             fuzz::reals(-5e-6, 5e-6))
        .law("the_earth_turns", the_earth_turns, date)
        .law("geodetic_round_trip", geodetic_round_trip, fuzz::reals(-1.5707, 1.5707), fuzz::reals(-3.0, 3.0),
             fuzz::magnitudes(-1.0, 8.0, true))
        .law("coordinates_round_trip", coordinates_round_trip, vectors(), angle)
        .law("planets_move_as_they_say", planets_move_as_they_say, small_int(0, 7), date);
    return suite.run();
}
