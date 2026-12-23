// Numerical astrodynamics of two bodies, transfers and mission geometry.
// @author Olumuyiwa Oluwasanmi
//
// Everything here is double precision. nimblecas.celestial has the symbolic theory.
//
// Units are free but must agree: mu carries length^3 / time^2. Angles are radians.
// An orbit is measured in a right-handed inertial frame whose x-y plane is the reference plane.
//
// Errors:
//   domain_error     a non-finite or out-of-range argument, a zero position, a rectilinear orbit
//                    (angular momentum below 1e-12 r v), a case the function does not cover
//   overflow         a result is not finite
//   not_converged    an iteration exhausted its budget

export module nimblecas.astrodynamics;

import std;
import nimblecas.core;

export namespace nimblecas::astro {

using Vec3 = std::array<double, 3>;
using Matrix3 = std::array<Vec3, 3>;          // by rows
using Matrix6 = std::array<std::array<double, 6>, 6>;  // by rows; position first, then velocity

struct State {
    Vec3 r{};
    Vec3 v{};
};

// --- Kepler's equation ---------------------------------------------------------------------------
//
// One convention for every eccentricity e >= 0. The "eccentric anomaly" is E for e < 1, the
// hyperbolic anomaly F for e > 1 and D = tan(nu/2) for e == 1 exactly. The "mean anomaly" is
// E - e sin E, e sinh F - F and Barker's D + D^3/3. Near e = 1 the differences are formed without
// cancellation, so the solution is good to a few units of rounding at any e.

// The eccentric anomaly of a mean anomaly. For e < 1 the winding of M is kept (E - M is at most e)
// and |M| above 1e15 is domain_error, because the angle is no longer resolved.
[[nodiscard]] auto eccentric_from_mean(double mean, double e) -> Result<double>;
[[nodiscard]] auto mean_from_eccentric(double eccentric, double e) -> Result<double>;
// For e < 1 the winding is kept. For e >= 1, nu lies in (-pi, pi) inside the asymptotes.
[[nodiscard]] auto true_from_eccentric(double eccentric, double e) -> Result<double>;
// domain_error for e >= 1 when nu is on or beyond an asymptote (1 + e cos nu <= 0).
[[nodiscard]] auto eccentric_from_true(double nu, double e) -> Result<double>;
[[nodiscard]] auto true_from_mean(double mean, double e) -> Result<double>;
[[nodiscard]] auto mean_from_true(double nu, double e) -> Result<double>;

// --- Stumpff functions ---------------------------------------------------------------------------

struct Stumpff {
    double c0 = 0.0;
    double c1 = 0.0;
    double c2 = 0.0;
    double c3 = 0.0;
};
// c_k(z) = sum over n of (-z)^n / (2n + k)!. overflow for z below about -5e5.
[[nodiscard]] auto stumpff(double z) -> Result<Stumpff>;

// --- Element sets --------------------------------------------------------------------------------

// Classical elements with the semi-latus rectum p in place of a, so that parabolas are included.
// Singular orbits: when the orbit is equatorial (the angle of the angular momentum from +-z is at
// most 1e-12) raan = 0 and argp is measured from the x axis in the sense of the motion; when it is
// circular (e <= 1e-12) argp = 0 and nu is measured from the ascending node, or from the x axis when
// also equatorial. i lies in [0, pi]; raan, argp and nu in (-pi, pi].
struct ClassicalElements {
    double p = 0.0;
    double e = 0.0;
    double i = 0.0;
    double raan = 0.0;
    double argp = 0.0;
    double nu = 0.0;
};
[[nodiscard]] auto state_from_classical(const ClassicalElements& elements, double mu)
    -> Result<State>;
[[nodiscard]] auto classical_from_state(const State& state, double mu) -> Result<ClassicalElements>;

// Modified equinoctial elements: f = e cos(argp + raan), g = e sin(argp + raan),
// h = tan(i/2) cos raan, k = tan(i/2) sin raan, l = raan + argp + nu. Regular for circular and
// equatorial orbits. Singular at i = pi: domain_error within 1e-7 rad of it.
struct EquinoctialElements {
    double p = 0.0;
    double f = 0.0;
    double g = 0.0;
    double h = 0.0;
    double k = 0.0;
    double l = 0.0;
};
[[nodiscard]] auto state_from_equinoctial(const EquinoctialElements& elements, double mu)
    -> Result<State>;
[[nodiscard]] auto equinoctial_from_state(const State& state, double mu)
    -> Result<EquinoctialElements>;

// Delaunay variables of an elliptic orbit: the angles l = mean anomaly, g = argp, h = raan and the
// actions L = sqrt(mu a), G = L sqrt(1 - e^2), H = G cos i. The singular conventions are those of
// the classical elements. Open orbits are domain_error.
struct DelaunayElements {
    double l = 0.0;
    double g = 0.0;
    double h = 0.0;
    double big_l = 0.0;
    double big_g = 0.0;
    double big_h = 0.0;
};
[[nodiscard]] auto delaunay_from_classical(const ClassicalElements& elements, double mu)
    -> Result<DelaunayElements>;
[[nodiscard]] auto classical_from_delaunay(const DelaunayElements& elements, double mu)
    -> Result<ClassicalElements>;

// --- Propagation ---------------------------------------------------------------------------------

// The two-body state dt later (or earlier), by the universal anomaly reckoned from periapsis, for
// every conic. An elliptic orbit is reduced by whole periods; the error of the phase grows in
// proportion to their number, and more than 1e12 of them is domain_error.
[[nodiscard]] auto propagate(const State& state, double dt, double mu) -> Result<State>;

struct Propagation {
    State state;
    Matrix6 transition{};  // d(state at dt) / d(state at 0)
};
[[nodiscard]] auto propagate_with_transition(const State& state, double dt, double mu)
    -> Result<Propagation>;

// --- Lambert's problem ---------------------------------------------------------------------------

struct LambertSolution {
    int revolutions = 0;
    // 0 for no complete revolution. Otherwise there are two solutions for each number of
    // revolutions: 1 (the smaller Izzo x, the longer path near periapsis) and 2.
    int branch = 0;
    Vec3 v1{};
    Vec3 v2{};
};
// All the orbits from r1 to r2 in the time tof with at most max_revolutions complete turns
// (0..1000), by Izzo's formulation with bisection. The motion is prograde (h_z >= 0) unless
// retrograde; when the transfer plane contains the z axis, prograde is the short way.
// domain_error when the two positions are within 1e-8 rad of parallel or opposite, where the plane
// of the transfer is not determined, and for tof <= 0.
[[nodiscard]] auto lambert(const Vec3& r1, const Vec3& r2, double tof, double mu,
                           int max_revolutions, bool retrograde)
    -> Result<std::vector<LambertSolution>>;

// --- Impulsive transfers -------------------------------------------------------------------------

struct Transfer {
    double first = 0.0;   // magnitudes of the impulses
    double second = 0.0;
    double third = 0.0;   // 0 for two impulses
    double total = 0.0;
    double time = 0.0;
};
// Between circular coplanar orbits of radii r1 and r2.
[[nodiscard]] auto hohmann(double r1, double r2, double mu) -> Result<Transfer>;
// Through the apoapsis radius rb, which must be at least max(r1, r2).
[[nodiscard]] auto bielliptic(double r1, double r2, double rb, double mu) -> Result<Transfer>;
// The impulse that turns a velocity of magnitude v1 into one of magnitude v2 at `angle` to it.
[[nodiscard]] auto combined_maneuver(double v1, double v2, double angle) -> Result<double>;
[[nodiscard]] auto plane_change(double v, double angle) -> Result<double>;
// Phasing on a circular orbit of radius r: a target ahead by `lead` radians (negative: behind) is
// met after `revolutions` (>= 1) turns of an ellipse tangent at r. first and second are the equal
// impulses that enter and leave it.
[[nodiscard]] auto phasing(double r, double lead, int revolutions, double mu) -> Result<Transfer>;

// --- Patched conics ------------------------------------------------------------------------------

// Laplace's sphere of influence a (body_mu / central_mu)^(2/5).
[[nodiscard]] auto sphere_of_influence(double a, double body_mu, double central_mu)
    -> Result<double>;
// The impulse at periapsis of radius r that joins a circular or elliptic parking orbit of
// eccentricity e to a hyperbola of excess speed v_infinity: departure or capture.
[[nodiscard]] auto hyperbolic_impulse(double v_infinity, double r, double e, double mu)
    -> Result<double>;
// The turn of the excess velocity in a flyby of periapsis radius rp: 2 asin(1 / (1 + rp v^2/mu)).
[[nodiscard]] auto turn_angle(double v_infinity, double rp, double mu) -> Result<double>;
// The outgoing excess velocity. b_angle turns the plane of the flyby about the incoming asymptote:
// at 0 the velocity is bent towards the reference direction `pole` x v_in, at pi/2 about it.
// domain_error when v_in is zero or parallel to pole.
[[nodiscard]] auto flyby(const Vec3& v_in, double rp, double b_angle, const Vec3& pole, double mu)
    -> Result<Vec3>;

// The time between like configurations of two circular orbits: 2 pi / |n1 - n2|.
[[nodiscard]] auto synodic_period(double r1, double r2, double mu) -> Result<double>;
// The angle by which the target on radius r2 must lead at departure from r1 for a Hohmann transfer.
[[nodiscard]] auto hohmann_phase_angle(double r1, double r2) -> Result<double>;

struct PorkchopPoint {
    double departure = 0.0;
    double arrival = 0.0;
    bool solved = false;  // false: arrival <= departure, a body unknown then, or no orbit
    double c3 = 0.0;      // departure excess speed squared
    double v_infinity = 0.0;  // at arrival
};
using Ephemeris = std::function<Result<State>(double time)>;
// Single-revolution prograde Lambert transfers over every pair of the two lists, departures in the
// outer loop. At most 250000 pairs.
[[nodiscard]] auto porkchop(const Ephemeris& from, const Ephemeris& to,
                            std::span<const double> departures, std::span<const double> arrivals,
                            double mu) -> Result<std::vector<PorkchopPoint>>;

// A flyby with one tangential impulse at periapsis, between the excess velocities `v_in` and `v_out`
// relative to the body: the periapsis radius at which the two hyperbolas turn the one into the
// other, and the impulse there (zero for equal speeds). domain_error for a zero velocity and for
// parallel ones, where no finite radius gives no turn.
struct PoweredFlyby {
    double periapsis = 0.0;
    double delta_v = 0.0;
    double turn = 0.0;  // the angle between the velocities
};
[[nodiscard]] auto powered_flyby(const Vec3& v_in, const Vec3& v_out, double mu) -> Result<PoweredFlyby>;

// A tour by patched conics: single-revolution prograde Lambert legs between the bodies met at the
// given times (2 to 100, increasing), a powered flyby at each body between the first and the last.
// The periapsis radii are not checked against the bodies' sizes; compare them yourself.
struct Encounter {
    Ephemeris ephemeris;
    double time = 0.0;
    double mu = 0.0;  // of the body; not used for the first and the last
};
struct Tour {
    double departure_v_infinity = 0.0;
    double arrival_v_infinity = 0.0;
    std::vector<PoweredFlyby> flybys;  // one for each intermediate body
};
[[nodiscard]] auto gravity_assist_tour(std::span<const Encounter> encounters, double central_mu) -> Result<Tour>;

// --- Relative motion -----------------------------------------------------------------------------
//
// The frame turns with the chief: x radial, y along the track in the sense of motion, z along the
// angular momentum. A relative state is position and the velocity seen in that frame.

// The Clohessy-Wiltshire solution about a circular orbit of mean motion n.
[[nodiscard]] auto clohessy_wiltshire(double n, double t) -> Result<Matrix6>;
// The linear relative motion about a Keplerian chief of any eccentricity (the solution of the
// Tschauner-Hempel equations), formed from the two-body transition matrix.
[[nodiscard]] auto relative_transition(const State& chief, double t, double mu) -> Result<Matrix6>;

// --- Ground tracks, shadow and visibility --------------------------------------------------------

struct SubPoint {
    double latitude = 0.0;   // geocentric
    double longitude = 0.0;  // east, in (-pi, pi]
    double radius = 0.0;
};
// The point of a spherical body under r, when the body has turned by `rotation` radians about z
// since its prime meridian lay on the x axis.
[[nodiscard]] auto sub_point(const Vec3& r, double rotation) -> Result<SubPoint>;

// The fraction of the disc of the sun that a spherical body hides from a satellite: 0 in sunlight,
// 1 in the umbra, between them in the penumbra or an annular shadow. Positions are from the centre
// of the body. domain_error inside the body or the sun, when the two overlap, and when either disc
// is smaller than 1e-12 rad, which is below what the directions resolve.
[[nodiscard]] auto shadow_fraction(const Vec3& satellite, const Vec3& sun, double body_radius,
                                   double sun_radius) -> Result<double>;
// Whether the segment between two points misses a sphere of the given radius about the origin.
[[nodiscard]] auto line_of_sight(const Vec3& a, const Vec3& b, double radius) -> Result<bool>;
// The half angle at the centre of a spherical body of the cap that sees a satellite at `altitude`
// at least `elevation` above the horizon (0 <= elevation < pi/2).
[[nodiscard]] auto coverage_angle(double altitude, double elevation, double body_radius)
    -> Result<double>;

// --- Secular effects of oblateness, design of orbits ---------------------------------------------

struct SecularRates {
    double raan = 0.0;          // d raan / dt
    double argp = 0.0;          // d argp / dt
    double mean_anomaly = 0.0;  // d M / dt, the two-body mean motion included
};
// First-order averaged J2 rates of an elliptic orbit.
[[nodiscard]] auto j2_secular_rates(double a, double e, double i, double mu, double j2,
                                    double body_radius) -> Result<SecularRates>;
// The inclination at which the node turns at `node_rate` (the mean rate of the sun for a
// sun-synchronous orbit). domain_error when no inclination does.
[[nodiscard]] auto sun_synchronous_inclination(double a, double e, double node_rate, double mu,
                                               double j2, double body_radius) -> Result<double>;
// The semi-major axis whose ground track repeats after `revolutions` nodal periods in `days` nodal
// days: revolutions * (rotation - d raan/dt) = days * (d argp/dt + dM/dt), with first-order J2.
[[nodiscard]] auto repeat_ground_track(int revolutions, int days, double e, double i,
                                       double rotation_rate, double mu, double j2,
                                       double body_radius) -> Result<double>;

struct WalkerSlot {
    int plane = 0;
    int slot = 0;
    double raan = 0.0;
    double argument_of_latitude = 0.0;
};
// Walker's delta pattern i: total/planes/phasing (the star pattern spreads the planes over pi
// instead of 2 pi). planes divides total, 0 <= phasing < planes, total <= 100000.
[[nodiscard]] auto walker(int total, int planes, int phasing, bool star)
    -> Result<std::vector<WalkerSlot>>;

}  // namespace nimblecas::astro

// ---------------------------------------------------------------------------
// Internal to the module: shared by its implementation units.
// ---------------------------------------------------------------------------
namespace nimblecas::astro::detail {

[[nodiscard]] auto finite(double v) -> bool;
[[nodiscard]] auto finite(const Vec3& a) -> bool;
[[nodiscard]] auto checked(double v) -> Result<double>;  // overflow unless finite
[[nodiscard]] auto dot(const Vec3& a, const Vec3& b) -> double;
[[nodiscard]] auto cross(const Vec3& a, const Vec3& b) -> Vec3;
[[nodiscard]] auto norm(const Vec3& a) -> double;
[[nodiscard]] auto combine(double s, const Vec3& a, double t, const Vec3& b) -> Vec3;
[[nodiscard]] auto scaled(double s, const Vec3& a) -> Vec3;
// x - sin x without cancellation for small x.
[[nodiscard]] auto x_minus_sin(double x) -> double;

}  // namespace nimblecas::astro::detail
