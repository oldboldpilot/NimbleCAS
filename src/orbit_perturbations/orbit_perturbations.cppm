// Perturbing accelerations, perturbed propagation, element rates, lifetime and SGP4.
// @author Olumuyiwa Oluwasanmi
//
// Everything is double precision. Units are free but must agree, except in SGP4, which is defined
// in kilometres and minutes.
//
// Errors:
//   domain_error     bad input
//   overflow         a result is not finite
//   not_converged    a numerical integration exhausted its steps
//   inexact          cowell, gauss_variation: a passage so close to the centre that the energy was lost
//   undefined_value  SGP4: the model has no state at that time (decay, eccentricity out of range)
//   any other        returned by an acceleration of the caller, which stops the integration

export module nimblecas.orbit_perturbations;

import std;
import nimblecas.core;
export import nimblecas.astrodynamics;
import nimblecas.odesolve;

export namespace nimblecas::astro {

// --- Accelerations -------------------------------------------------------------------------------
//
// Each is the disturbing part only, to be added to -mu r / r^3.

// Fully normalized coefficients, c[n][m] and s[n][m] for 0 <= m <= n, as geodetic models publish
// them. Terms of degree 0 are ignored: mu is the central term. Degree at most 360.
struct GravityField {
    double mu = 0.0;
    double radius = 0.0;
    std::vector<std::vector<double>> c;
    std::vector<std::vector<double>> s;
};
// The field of the unnormalized zonal coefficients J2, J3, ... in that order.
[[nodiscard]] auto zonal_field(double mu, double radius, std::span<const double> j)
    -> Result<GravityField>;
// r is in the frame fixed in the body, z along its axis. Points nearer the centre than half the
// reference radius are domain_error.
[[nodiscard]] auto harmonic_acceleration(const GravityField& field, const Vec3& r) -> Result<Vec3>;
[[nodiscard]] auto harmonic_potential(const GravityField& field, const Vec3& r) -> Result<double>;

// A body at `body` (from the central one), its direct pull minus its pull on the central body,
// without cancellation when it is far (Battin).
[[nodiscard]] auto third_body(const Vec3& r, const Vec3& body, double body_mu) -> Result<Vec3>;

// density = reference_density exp(-(altitude - reference_altitude) / scale_height)
struct Atmosphere {
    double reference_density = 0.0;
    double reference_altitude = 0.0;
    double scale_height = 0.0;
    double body_radius = 0.0;    // altitude = |r| - body_radius: a spherical body
    double rotation_rate = 0.0;  // about z; the air turns with the body
};
[[nodiscard]] auto air_density(const Atmosphere& air, double altitude) -> Result<double>;
// ballistic = Cd A / m.
[[nodiscard]] auto drag(const State& state, double ballistic, const Atmosphere& air) -> Result<Vec3>;

// Radiation pressure away from the sun, scaled by the inverse square of the distance from it and by
// the lit fraction of its disc (shadow_fraction). coefficient = Cr A / m, pressure is that at
// `unit_distance` (1 au).
struct Radiation {
    double pressure = 0.0;
    double unit_distance = 0.0;
    double body_radius = 0.0;
    double sun_radius = 0.0;
};
[[nodiscard]] auto solar_pressure(const Vec3& r, const Vec3& sun, double coefficient,
                                  const Radiation& radiation) -> Result<Vec3>;

// The Schwarzschild term of general relativity (IERS Conventions 10.12 with beta = gamma = 1).
[[nodiscard]] auto relativity(const State& state, double mu, double light_speed) -> Result<Vec3>;

// Radial, transverse (in the plane, towards the motion) and normal components.
[[nodiscard]] auto local_components(const State& state, const Vec3& acceleration) -> Result<Vec3>;

// --- Propagation ---------------------------------------------------------------------------------

using Acceleration = std::function<Result<Vec3>(double time, const State& state)>;

struct Integration {
    double tolerance = 1e-12;  // relative local error of a step, in [1e-14, 1e-2]
    std::size_t max_steps = 100'000;
};

// Three formulations of the same motion, integrated by dop853 from time t0 to t1.
// Cowell: the whole acceleration.
[[nodiscard]] auto cowell(const State& state, double t0, double t1, double mu,
                          const Acceleration& disturbing, const Integration& how)
    -> Result<State>;
// Encke: the difference from a two-body orbit, renewed when it passes 1 per cent of the radius.
[[nodiscard]] auto encke(const State& state, double t0, double t1, double mu,
                         const Acceleration& disturbing, const Integration& how) -> Result<State>;
// Gauss: the variation of the modified equinoctial elements. Singular at i = pi.
[[nodiscard]] auto gauss_variation(const State& state, double t0, double t1, double mu,
                                   const Acceleration& disturbing, const Integration& how)
    -> Result<State>;
// The rates of the modified equinoctial elements under an acceleration (radial, transverse,
// normal), two-body motion included in the rate of l.
[[nodiscard]] auto gauss_rates(const EquinoctialElements& elements, const Vec3& local, double mu)
    -> Result<EquinoctialElements>;

struct KeplerElements {
    double a = 0.0;
    double e = 0.0;
    double i = 0.0;
    double raan = 0.0;
    double argp = 0.0;
    double mean_anomaly = 0.0;
};
// Lagrange's planetary equations. `gradient` holds the partial derivative of the disturbing
// function (V with acceleration +grad V) by each element, in the same members. 0 < e < 1 and
// sin i != 0.
[[nodiscard]] auto lagrange_rates(const KeplerElements& elements, const KeplerElements& gradient,
                                  double mu) -> Result<KeplerElements>;

// Mean elements by numerical averaging: p, f, g, h, k averaged over one osculating period centred
// on the state, at `samples` (8..4096) equal times; l is the mean of l - n t, at the epoch. This is
// a definition of its own, not Brouwer's nor SGP4's.
[[nodiscard]] auto averaged_elements(const State& state, double mu, const Acceleration& disturbing,
                                     int samples, const Integration& how)
    -> Result<EquinoctialElements>;

// --- Lifetime ------------------------------------------------------------------------------------

struct DecayRates {
    double a = 0.0;
    double e = 0.0;
};
// Drag averaged over an orbit, the air at rest, by quadrature in the eccentric anomaly. a e may be
// at most 1000 scale heights.
[[nodiscard]] auto decay_rates(double a, double e, double mu, double ballistic,
                               const Atmosphere& air) -> Result<DecayRates>;
// The time until the periapsis altitude falls to `reentry_altitude`, from the averaged rates. The
// accuracy is that of the density model. not_converged when it has not happened by max_time.
[[nodiscard]] auto orbital_lifetime(double a, double e, double mu, double ballistic,
                                    const Atmosphere& air, double reentry_altitude,
                                    double max_time) -> Result<double>;

// --- SGP4 ----------------------------------------------------------------------------------------
//
// The model of Spacetrack Report 3 as revised by Vallado, Crawford, Hujsak and Kelso, "Revisiting
// Spacetrack Report #3" (AIAA 2006-6753), deep space included. Ported from python-sgp4 2.27
// (Brandon Rhodes, MIT licence), a port of their code, and checked against their verification set.

struct Tle {
    std::string number;
    int epoch_year = 2000;
    double epoch_day = 1.0;  // of the year, 1.0 being 1 January 0h UTC
    double ndot = 0.0;       // rev/day^2, as printed
    double nddot = 0.0;      // rev/day^3, as printed
    double bstar = 0.0;      // 1 / Earth radii
    double inclination = 0.0;  // radians, as are the next three
    double raan = 0.0;
    double eccentricity = 0.0;
    double argp = 0.0;
    double mean_anomaly = 0.0;
    double mean_motion = 0.0;  // radians per minute (the Kozai mean motion)
};
// The two lines, each of at least 68 columns; a checksum in column 69 must be right.
[[nodiscard]] auto parse_tle(std::string_view line1, std::string_view line2) -> Result<Tle>;

enum class Sgp4Gravity : std::uint8_t { wgs72_old, wgs72, wgs84 };
// `afspc` reproduces the operational code where it differs from the improved one.
enum class Sgp4Mode : std::uint8_t { improved, afspc };

namespace detail {
struct Sgp4Record;
}
struct Sgp4 {
    std::shared_ptr<const detail::Sgp4Record> record;
    bool deep_space = false;
};
[[nodiscard]] auto sgp4_initialize(const Tle& elements, Sgp4Gravity gravity, Sgp4Mode mode)
    -> Result<Sgp4>;
// The state `minutes` after the epoch, in km and km/s, in the true equator, mean equinox frame of
// SGP4 (TEME). |minutes| <= 5.3e7.
[[nodiscard]] auto sgp4(const Sgp4& satellite, double minutes) -> Result<State>;

}  // namespace nimblecas::astro
