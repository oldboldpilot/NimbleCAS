// Time scales, Earth orientation, coordinate frames and low-precision ephemerides.
// @author Olumuyiwa Oluwasanmi
//
// Everything is double precision. The models are IAU 2006 precession (with frame bias, in the
// Fukushima-Williams form), IAU 2000B nutation and the IAU 2000 Earth rotation angle, as in
// ERFA 2.0.1 (the open form of IAU SOFA). Angles are radians.
//
// Errors:
//   domain_error     a non-finite argument, a date or time that does not exist, a bad ellipsoid
//   not_implemented  a date outside the span for which the function has data or a stated accuracy
//   overflow         a result is not finite

export module nimblecas.astro_time;

import std;
import nimblecas.core;
export import nimblecas.astrodynamics;

export namespace nimblecas::astro {

// --- Calendar and Julian dates -------------------------------------------------------------------

// A Julian date in two parts, whose sum is the date, so that a time of day keeps its digits.
struct JulianDate {
    double day = 0.0;
    double fraction = 0.0;
};

struct CalendarTime {
    int year = 2000;
    int month = 1;
    int day = 1;
    int hour = 0;
    int minute = 0;
    double second = 0.0;  // below 60, or below 61 in a UTC leap second
};

enum class CalendarKind : std::uint8_t { gregorian, julian };

// Proleptic in both calendars; years -4712 to 100000. The result is the Julian date of 0h (ending
// in .5) and the fraction of the day since then.
[[nodiscard]] auto julian_date(const CalendarTime& time, CalendarKind kind)
    -> Result<JulianDate>;
// The second is that of the date to rounding: about 1e-11 s of the fraction of the day.
[[nodiscard]] auto calendar_from_julian(const JulianDate& date, CalendarKind kind)
    -> Result<CalendarTime>;
[[nodiscard]] auto add_seconds(const JulianDate& date, double seconds) -> Result<JulianDate>;
// later - earlier, in seconds of the same uniform scale.
[[nodiscard]] auto seconds_between(const JulianDate& earlier, const JulianDate& later)
    -> Result<double>;

// --- Time scales ---------------------------------------------------------------------------------

// TAI - UTC in whole seconds on a UTC day of the Gregorian calendar. The table runs from
// 1972-01-01 to 2027-06-28, the day to which the source vouches that it is complete (IERS
// Bulletin C 72, July 2026); outside it the result is not_implemented. Before 1972 UTC ran at a
// different rate, which is not modelled.
[[nodiscard]] auto delta_at(int year, int month, int day) -> Result<int>;
// The second may reach 61 only in the last minute of a day that ends with a leap second.
[[nodiscard]] auto utc_to_tai(const CalendarTime& utc) -> Result<JulianDate>;
[[nodiscard]] auto tai_to_utc(const JulianDate& tai) -> Result<CalendarTime>;
[[nodiscard]] auto tai_to_tt(const JulianDate& tai) -> Result<JulianDate>;
[[nodiscard]] auto tt_to_tai(const JulianDate& tt) -> Result<JulianDate>;
// TDB at the geocentre by the seven terms of USNO Circular 179, equation 2.6: within about 10
// microseconds from 1600 to 2200, not_implemented outside.
[[nodiscard]] auto tt_to_tdb(const JulianDate& tt) -> Result<JulianDate>;
[[nodiscard]] auto tdb_to_tt(const JulianDate& tdb) -> Result<JulianDate>;
// UT1 from UTC and the published UT1 - UTC in seconds, |dut1| <= 1.
[[nodiscard]] auto utc_to_ut1(const CalendarTime& utc, double dut1) -> Result<JulianDate>;

// --- Earth orientation ---------------------------------------------------------------------------
//
// Dates within 100 centuries of J2000 are accepted; the series are accurate near the present and
// degrade far from it (IAU 2000B: about 1 mas from 1995 to 2050).

[[nodiscard]] auto earth_rotation_angle(const JulianDate& ut1) -> Result<double>;  // [0, 2 pi)
[[nodiscard]] auto mean_sidereal_time(const JulianDate& ut1, const JulianDate& tt)
    -> Result<double>;  // Greenwich, IAU 2006
// Mean sidereal time plus dpsi cos(eps) and the two largest complementary terms.
[[nodiscard]] auto apparent_sidereal_time(const JulianDate& ut1, const JulianDate& tt)
    -> Result<double>;
[[nodiscard]] auto mean_obliquity(const JulianDate& tt) -> Result<double>;

struct Nutation {
    double longitude = 0.0;  // dpsi
    double obliquity = 0.0;  // deps
};
[[nodiscard]] auto nutation(const JulianDate& tt) -> Result<Nutation>;

// Rotations are matrices to apply to column vectors.
// GCRS to the mean equator and equinox of date (frame bias included).
[[nodiscard]] auto bias_precession_matrix(const JulianDate& tt) -> Result<Matrix3>;
// GCRS to the true equator and equinox of date.
[[nodiscard]] auto precession_nutation_matrix(const JulianDate& tt) -> Result<Matrix3>;
// xp, yp are the coordinates of the pole in radians (|.| <= 1e-4).
[[nodiscard]] auto polar_motion_matrix(double xp, double yp, const JulianDate& tt)
    -> Result<Matrix3>;
// GCRS to ITRS: polar motion, apparent sidereal time, precession and nutation.
[[nodiscard]] auto terrestrial_matrix(const JulianDate& tt, const JulianDate& ut1, double xp,
                                      double yp) -> Result<Matrix3>;
[[nodiscard]] auto rotate_vector(const Matrix3& m, const Vec3& v) -> Result<Vec3>;
[[nodiscard]] auto rotate_back(const Matrix3& m, const Vec3& v) -> Result<Vec3>;  // transpose

// --- Geodetic coordinates ------------------------------------------------------------------------

struct Ellipsoid {
    double radius = 0.0;      // equatorial
    double flattening = 0.0;  // 0 <= f < 0.5
};
[[nodiscard]] auto wgs84() -> Ellipsoid;  // metres
[[nodiscard]] auto grs80() -> Ellipsoid;  // metres

struct Geodetic {
    double latitude = 0.0;
    double longitude = 0.0;  // east
    double height = 0.0;     // above the ellipsoid, in the unit of its radius
};
[[nodiscard]] auto geocentric_from_geodetic(const Geodetic& place, const Ellipsoid& shape)
    -> Result<Vec3>;
// Points nearer the centre than half the equatorial radius are domain_error.
[[nodiscard]] auto geodetic_from_geocentric(const Vec3& position, const Ellipsoid& shape)
    -> Result<Geodetic>;

struct Horizontal {
    double azimuth = 0.0;  // from north through east, [0, 2 pi); 0 at the zenith
    double elevation = 0.0;
    double range = 0.0;
};
// The direction of an Earth-fixed target from a station, without refraction or aberration.
[[nodiscard]] auto look_angles(const Geodetic& station, const Vec3& target, const Ellipsoid& shape)
    -> Result<Horizontal>;

// --- Celestial coordinates -----------------------------------------------------------------------

struct Spherical {
    double longitude = 0.0;  // [0, 2 pi)
    double latitude = 0.0;
    double radius = 0.0;
};
[[nodiscard]] auto spherical_from_vector(const Vec3& v) -> Result<Spherical>;
[[nodiscard]] auto vector_from_spherical(const Spherical& s) -> Result<Vec3>;
// Rotation about the x axis by the obliquity (mean_obliquity of the date of the equator used).
[[nodiscard]] auto ecliptic_from_equatorial(const Vec3& equatorial, double obliquity)
    -> Result<Vec3>;
[[nodiscard]] auto equatorial_from_ecliptic(const Vec3& ecliptic, double obliquity)
    -> Result<Vec3>;
// Galactic axes (IAU 1958, on the ICRS as in the Hipparcos catalogue).
[[nodiscard]] auto galactic_from_icrs(const Vec3& icrs) -> Result<Vec3>;
[[nodiscard]] auto icrs_from_galactic(const Vec3& galactic) -> Result<Vec3>;

// --- Low-precision ephemerides -------------------------------------------------------------------
//
// Positions in astronomical units, velocities in au per day, on the mean equator and equinox of
// J2000 (the GCRS to within 23 mas). The date is TDB; TT is indistinguishable at this accuracy.

enum class Planet : std::uint8_t {
    mercury,
    venus,
    earth_moon_barycentre,
    mars,
    jupiter,
    saturn,
    uranus,
    neptune,
};

// Heliocentric state from the mean elements of Simon et al. (1994), years 1000 to 3000. The errors
// stated by ERFA plan94.c range from a few arcseconds (inner planets) to about 80 (Saturn); the
// reference page has the table.
[[nodiscard]] auto planet_state(Planet planet, const JulianDate& tdb) -> Result<State>;
// The geocentric Sun, taken as minus the barycentre: the Earth stands up to 4700 km (6.5 arcsec)
// from it, which is not corrected.
[[nodiscard]] auto sun_position(const JulianDate& tdb) -> Result<Vec3>;
// The geocentric Moon from Meeus's truncation of ELP 2000-82 (ERFA moon98.c), 1950 to 2100: RMS
// 2.9 arcsec and 6.1 km, at worst 18.3 arcsec and 31.7 km against ELP/MPP02.
[[nodiscard]] auto moon_position(const JulianDate& tt) -> Result<Vec3>;

}  // namespace nimblecas::astro

// Internal: the coefficient tables of data.cpp.
namespace nimblecas::astro::detail {

extern const std::array<double, 8> planet_inverse_mass;
extern const std::array<std::array<double, 3>, 8> planet_a;
extern const std::array<std::array<double, 3>, 8> planet_l;
extern const std::array<std::array<double, 3>, 8> planet_e;
extern const std::array<std::array<double, 3>, 8> planet_peri;
extern const std::array<std::array<double, 3>, 8> planet_inc;
extern const std::array<std::array<double, 3>, 8> planet_node;
extern const std::array<std::array<double, 9>, 8> planet_kp;
extern const std::array<std::array<double, 9>, 8> planet_ca;
extern const std::array<std::array<double, 9>, 8> planet_sa;
extern const std::array<std::array<double, 10>, 8> planet_kq;
extern const std::array<std::array<double, 10>, 8> planet_cl;
extern const std::array<std::array<double, 10>, 8> planet_sl;
extern const std::array<std::array<double, 6>, 60> moon_longitude;
extern const std::array<std::array<double, 5>, 60> moon_latitude;
extern const std::array<std::array<double, 11>, 77> nutation_terms;

}  // namespace nimblecas::astro::detail
