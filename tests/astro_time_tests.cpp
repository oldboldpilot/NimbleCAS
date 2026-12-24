// Tests for nimblecas.astro_time. Reference values were computed with pyerfa 2.0.1.5 (era00,
// gmst06, nut00b, obl06, pfw06 with fw2m, moon98, plan94, pom00, gd2gc, gc2gd, icrs2g, dtf2d with
// utctai); the leap seconds are those of the IERS file, and TDB - TT is USNO Circular 179, 2.6.
// Against astropy (ERFA c2t06a, IAU 2006/2000A), GCRS to ITRS built from these models differs by
// at most 0.73 mas at 54 dates from 1996 to 2050.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.astro_time;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::astro;
using testing::TestContext;
using testing::TestSuite;
using std::numbers::pi;

namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

auto close(double a, double b, double tolerance) -> bool { return std::abs(a - b) <= tolerance; }
auto near(const Vec3& a, const Vec3& b, double tolerance) -> bool {
    return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) <= tolerance;
}
auto same(const Matrix3& a, const Matrix3& b, double tolerance) -> bool {
    return near(a[0], b[0], tolerance) && near(a[1], b[1], tolerance) && near(a[2], b[2], tolerance);
}

constexpr JulianDate kFirst{2460000.5, 0.25};
constexpr JulianDate kSecond{2440000.5, 0.75};

auto calendars(TestContext& t) -> void {
    const auto d = julian_date({2024, 2, 29}, CalendarKind::gregorian);
    t.expect(d && d->day == 2400000.5 + 60369.0 && d->fraction == 0.0, "29 February 2024");
    // The reform: 4 October 1582 (Julian) is followed by 15 October 1582 (Gregorian).
    const auto before = julian_date({1582, 10, 4}, CalendarKind::julian);
    const auto after = julian_date({1582, 10, 15}, CalendarKind::gregorian);
    t.expect(before && after && after->day - before->day == 1.0, "the calendar reform");
    const auto start = julian_date({-4712, 1, 1, 12}, CalendarKind::julian);
    t.expect(start && start->day + start->fraction == 0.0, "Julian date zero");
    const auto back = calendar_from_julian({2451545.0, 0.0}, CalendarKind::gregorian);
    t.expect(back && back->year == 2000 && back->month == 1 && back->day == 1 && back->hour == 12 &&
                 back->minute == 0 && back->second == 0.0,
             "J2000");
    t.expect(!julian_date({2023, 2, 29}, CalendarKind::gregorian) &&
                 julian_date({1900, 2, 29}, CalendarKind::julian) &&
                 !julian_date({1900, 2, 29}, CalendarKind::gregorian) &&
                 !julian_date({2000, 1, 1, 24}, CalendarKind::gregorian),
             "dates that do not exist");
    const auto moved = add_seconds({2451545.0, 0.0}, 86400.0 * 1.5);
    t.expect(moved && close(*seconds_between({2451545.0, 0.0}, *moved), 129600.0, 1e-9), "seconds");
}

auto time_scales(TestContext& t) -> void {
    t.expect(delta_at(1972, 1, 1).value_or(0) == 10 && delta_at(2016, 12, 31).value_or(0) == 36 &&
                 delta_at(2017, 1, 1).value_or(0) == 37 && delta_at(2027, 6, 28).value_or(0) == 37,
             "leap seconds");
    t.expect(!delta_at(2027, 6, 29) && !delta_at(1971, 12, 31), "outside the table");
    struct Case {
        CalendarTime utc;
        double day;
        double seconds;
    };
    for (const Case& c : {Case{{2016, 12, 31, 23, 59, 60.5}, 2457754.5, 36.5},
                          {{2015, 6, 30, 12, 0, 0.0}, 2457203.5, 43235.0},
                          {{1972, 1, 1, 0, 0, 0.0}, 2441317.5, 10.0},
                          {{2023, 3, 15, 6, 7, 8.25}, 2460018.5, 22065.25}}) {
        const auto tai = utc_to_tai(c.utc);
        t.expect(tai && close(*seconds_between({c.day, 0.0}, *tai), c.seconds, 1e-9), "UTC to TAI");
        if (tai) {
            const auto utc = tai_to_utc(*tai);
            t.expect(utc && utc->year == c.utc.year && utc->month == c.utc.month && utc->day == c.utc.day &&
                         utc->hour == c.utc.hour && utc->minute == c.utc.minute &&
                         close(utc->second, c.utc.second, 1e-9),
                     "TAI to UTC");
        }
    }
    for (int year = 1973; year < 2027; ++year) {
        const auto utc = utc_to_tai({year, 12, 31, 0, 0, 0.0}).and_then(tai_to_utc);
        t.expect(utc && utc->year == year && utc->month == 12 && utc->day == 31 && utc->hour == 0 &&
                     utc->minute == 0 && close(utc->second, 0.0, 1e-10),
                 std::format("midnight of {}-12-31", year));
    }
    t.expect(!utc_to_tai({2016, 12, 30, 23, 59, 60.5}) && !utc_to_tai({2016, 12, 31, 22, 59, 60.5}),
             "no leap second there");
    const auto tt = tai_to_tt({2451545.0, 0.0});
    t.expect(tt && close(*seconds_between({2451545.0, 0.0}, *tt), 32.184, 1e-9), "TT - TAI");
    // USNO 179 at T = 0: the sum of the seven terms.
    const double expected = 0.001657 * std::sin(6.2401) + 0.000022 * std::sin(4.2970) +
                            0.000014 * std::sin(6.1969) + 0.000005 * std::sin(4.0212) +
                            0.000005 * std::sin(0.4444) + 0.000002 * std::sin(5.5431);
    const auto tdb = tt_to_tdb({2451545.0, 0.0});
    t.expect(tdb && close(*seconds_between({2451545.0, 0.0}, *tdb), expected, 1e-11), "TDB - TT");
    t.expect(tdb && close(*seconds_between({2451545.0, 0.0}, *tdb_to_tt(*tdb)), 0.0, 1e-11), "and back");
    t.expect(!tt_to_tdb({2200000.0, 0.0}), "before 1600");
    const auto ut1 = utc_to_ut1({2023, 3, 15, 6, 7, 8.25}, -0.02);
    t.expect(ut1 && close(*seconds_between({2460018.5, 0.0}, *ut1), 22028.23, 1e-9), "UT1");
    t.expect(!utc_to_ut1({2023, 3, 15}, 1.5), "UT1 - UTC too large");
}

auto orientation(TestContext& t) -> void {
    t.expect(close(earth_rotation_angle(kFirst).value_or(0), 4.2682327642655196, 1e-12) &&
                 close(earth_rotation_angle(kSecond).value_or(0), 2.666841590466035, 1e-12),
             "Earth rotation angle");
    t.expect(close(mean_sidereal_time(kFirst, {2460000.5, 0.2508}).value_or(0), 4.2734097514547145, 1e-12) &&
                 close(mean_sidereal_time(kSecond, {2440000.5, 0.7508}).value_or(0), 2.6597753270105784, 1e-12),
             "mean sidereal time");
    // ERFA gst06a uses the 2000A nutation; the difference is within the accuracy of 2000B.
    t.expect(close(apparent_sidereal_time(kFirst, {2460000.5, 0.2508}).value_or(0), 4.2733684555478817, 1e-8),
             "apparent sidereal time");
    const auto n = nutation(kFirst);
    t.expect(n && close(n->longitude, -4.5018741263139603e-05, 1e-18) &&
                 close(n->obliquity, 3.7496839967836085e-05, 1e-18),
             "nutation");
    const auto m = nutation(kSecond);
    t.expect(m && close(m->longitude, -2.8330956354794055e-05, 1e-18) &&
                 close(m->obliquity, 4.1016484449081377e-05, 1e-18),
             "nutation");
    t.expect(close(mean_obliquity(kFirst).value_or(0), 0.40904003240113285, 1e-15), "obliquity");
    const auto bp = bias_precession_matrix(kFirst);
    t.expect(bp && same(*bp, {{{0.99998406984445076, -0.0051769639076278936, -0.0022492447683060603},
                               {0.0051769640471422762, 0.99998659941524981, -5.760148806821519e-06},
                               {0.0022492444471933944, -5.8842022519489667e-06, 0.99999747042919707}}}, 1e-15),
             "bias and precession");
    const auto npb = precession_nutation_matrix(kSecond);
    t.expect(npb && same(*npb, {{{0.99997009916834467, 0.0070921910314891553, 0.0030824658349419155},
                                 {-0.0070920645742361642, 0.99997484964418637, -5.19534562747892e-05},
                                 {-0.0030827567736660304, 3.0090856073916594e-05, 0.99999524784131588}}}, 1e-15),
             "precession and nutation");
    const auto pole = polar_motion_matrix(2e-6, -1.5e-6, kFirst);
    t.expect(pole && same(*pole, {{{0.99999999999800004, -5.2751478261351604e-11, 1.9999999999986667e-06},
                                   {4.9751478261400883e-11, 0.99999999999887501, 1.4999999999964376e-06},
                                   {-2.0000000000755438e-06, -1.4999999998939346e-06, 0.99999999999687506}}},
                          1e-15),
             "polar motion");
    t.expect(!polar_motion_matrix(0.1, 0.0, kFirst) && !nutation({kNan, 0.0}) && !nutation({1e7, 0.0}),
             "bad arguments");
}

auto coordinates(TestContext& t) -> void {
    const auto x = geocentric_from_geodetic({-1.2, 0.7, 1234.5}, wgs84());
    t.expect(x && near(*x, {1773182.861161419, 1493531.3203925409, -5923272.5049021188}, 1e-8),
             "geodetic to geocentric");
    const auto g = geodetic_from_geocentric({2e6, -3e6, 5.5e6}, wgs84());
    t.expect(g && close(g->longitude, -0.98279372324732905, 1e-15) &&
                 close(g->latitude, 0.99350218686368619, 1e-14) && close(g->height, 213314.78427393342, 1e-7),
             "geocentric to geodetic");
    // mpmath at 40 digits; ERFA gc2gd, a single step of Fukushima, is 2.4e-13 rad off here.
    const auto high = geodetic_from_geocentric({4e7, 1e7, -2e7}, wgs84());
    t.expect(high && close(high->latitude, -0.45199975871338111, 1e-14) &&
                 close(high->height, 39451690.764577366, 1e-6),
             "far out");
    const auto pole = geodetic_from_geocentric({0.0, 0.0, 6.4e6}, wgs84());
    t.expect(pole && close(pole->latitude, pi / 2.0, 1e-15) &&
                 close(pole->height, 6.4e6 - 6378137.0 * (1.0 - 1.0 / 298.257223563), 1e-8),
             "over the pole");
    t.expect(!geodetic_from_geocentric({1.0, 0.0, 0.0}, wgs84()), "near the centre");

    // A station on the equator at longitude 0: x is up, y east, z north.
    const Geodetic station{0.0, 0.0, 0.0};
    const auto up = look_angles(station, {6378137.0 + 500.0, 0.0, 0.0}, wgs84());
    t.expect(up && close(up->elevation, pi / 2.0, 1e-15) && close(up->range, 500.0, 1e-9), "zenith");
    const auto east = look_angles(station, {6378137.0, 1000.0, 0.0}, wgs84());
    t.expect(east && close(east->azimuth, pi / 2.0, 1e-15) && close(east->elevation, 0.0, 1e-12), "east");
    const auto south = look_angles(station, {6378137.0 + 1000.0, 0.0, -1000.0}, wgs84());
    t.expect(south && close(south->azimuth, pi, 1e-15) && close(south->elevation, pi / 4.0, 1e-12), "south");

    const auto galactic = galactic_from_icrs(*vector_from_spherical({1.0, 0.5, 1.0}));
    const auto angles = spherical_from_vector(*galactic);
    t.expect(angles && close(angles->longitude, 2.857236581032955, 1e-14) &&
                 close(angles->latitude, -0.34593213747920565, 1e-14),
             "galactic coordinates");
    const auto pole_of_ecliptic = equatorial_from_ecliptic({0.0, 0.0, 1.0}, 0.4);
    t.expect(pole_of_ecliptic && near(*pole_of_ecliptic, {0.0, -std::sin(0.4), std::cos(0.4)}, 1e-16),
             "ecliptic pole");
}

auto ephemerides(TestContext& t) -> void {
    struct Case {
        Planet planet;
        JulianDate date;
        Vec3 r;
        Vec3 v;
    };
    for (const Case& c : {
             Case{Planet::mercury, kFirst, {0.10719502860645197, -0.38478131734073201, -0.21666042536416125},
                  {0.021690590061837857, 0.0079656884124048154, 0.0020070772039444832}},
             {Planet::earth_moon_barycentre, kFirst,
              {-0.90448385023526634, 0.36874700429583301, 0.15985308049142807},
              {-0.0072661485267409781, -0.014484763652232337, -0.0062789720979311682}},
             {Planet::jupiter, kFirst, {4.7269029485482408, 1.392034639173086, 0.48167803871727949},
              {-0.0023320171232293486, 0.0069359092707534003, 0.0030297143212209411}},
             {Planet::saturn, kSecond, {8.9324204585298528, 2.7503729244018342, 0.75138071282055718},
              {-0.0019919164826964716, 0.0048719774976732867, 0.0020974503198066558}},
             {Planet::neptune, kSecond, {-17.101773528550659, -23.322399913818991, -9.1203965383080945},
              {0.0025687958851980369, -0.0015978227743162223, -0.0007179412636989271}}}) {
        const auto s = planet_state(c.planet, c.date);
        t.expect(s && near(s->r, c.r, 1e-12) && near(s->v, c.v, 1e-14), "planet");
    }
    const auto sun = sun_position(kFirst);
    t.expect(sun && near(*sun, {0.90448385023526634, -0.36874700429583301, -0.15985308049142807}, 1e-12), "Sun");
    const auto moon = moon_position(kFirst);
    t.expect(moon && near(*moon, {0.0019166351828044288, 0.0015521155744299951, 0.0006991606263815574}, 1e-15),
             "Moon");
    const auto older = moon_position(kSecond);
    t.expect(older && near(*older, {0.0021854340932723959, 0.0014393669055852757, 0.00070535592939511334}, 1e-14),
             "Moon in 1968");
    t.expect(!moon_position({2400000.0, 0.0}) && !planet_state(Planet::mars, {3e6, 0.0}) &&
                 !sun_position({kNan, 0.0}),
             "outside the span");
}

}  // namespace

// The remaining frames and scales against pyerfa 2.0.1.5 (SOFA 2023-10-11): tttai, eform, g2icrs.
auto frames(TestContext& t) -> void {
    t.expect_that(tt_to_tai({2451545.0, 0.0}), [](const JulianDate& d) { return close((d.day - 2451545.0) + d.fraction, -32.184 / 86400.0, 1e-15); }, "TAI is 32.184 s behind TT");
    t.expect(grs80().radius == 6378137.0 && close(1.0 / grs80().flattening, 298.257222101, 1e-9), "GRS 80");
    t.expect_that(icrs_from_galactic({0.0, 0.0, 1.0}), [](const Vec3& v) { return near(v, {-0.8676661490190047, -0.1980763734312013, 0.4559837761750669}, 1e-15); }, "galactic pole");
    t.expect_that(icrs_from_galactic({1.0, 0.0, 0.0}), [](const Vec3& v) { return near(v, {-0.05487556041621565, -0.873437090234885, -0.4838350155487133}, 1e-15); }, "galactic centre");
    t.expect_that(vector_from_spherical({1.0, 0.5, 1.0}).and_then(icrs_from_galactic),
                  [](const Vec3& v) { return near(v, {-0.07712092219740277, -0.8376007048185882, 0.5408118181464108}, 1e-15); }, "longitude 1 and latitude 0.5");
    t.expect_that(ecliptic_from_equatorial({0.0, 1.0, 0.0}, 0.4), [](const Vec3& v) { return near(v, {0.0, std::cos(0.4), -std::sin(0.4)}, 1e-16); }, "a rotation about x");
    const Matrix3 turn{{{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}}};
    t.expect_that(rotate_vector(turn, {1.0, 2.0, 3.0}), [](const Vec3& v) { return v == Vec3{2.0, 3.0, 1.0}; }, "m v");
    t.expect_that(rotate_back(turn, {2.0, 3.0, 1.0}), [](const Vec3& v) { return v == Vec3{1.0, 2.0, 3.0}; }, "transposed m v");
    // The same models put together from pyerfa: c2teqx of pn06 with nut00b, gst06 and pom00. gst06 has
    // every complementary term, of which the largest left out here is 12 microarcseconds, 6e-11.
    const Matrix3 erfa{{{-0.4342407559088103, -0.9007962979136839, 0.0009977839177759834},
                        {0.9007940828803853, -0.4342419011213504, -0.0019978884355223553},
                        {0.0022329700917264523, 3.1233264663114874e-05, 0.9999975064314174}}};
    t.expect_that(terrestrial_matrix(kFirst, {2460000.5, 0.2492}, 2e-7, 1.5e-6), [&](const Matrix3& m) { return same(m, erfa, 2e-10); }, "GCRS to ITRS");
}

auto main() -> int {
    return TestSuite("nimblecas.astro_time")
        .test("calendars", calendars)
        .test("time scales", time_scales)
        .test("Earth orientation", orientation)
        .test("coordinates", coordinates)
        .test("ephemerides", ephemerides)
        .test("frames", frames)
        .run();
}
