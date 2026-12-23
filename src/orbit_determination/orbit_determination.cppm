// Initial orbit determination, batch least squares and sequential filtering.
// @author Olumuyiwa Oluwasanmi
//
// Double precision, two-body dynamics, inertial coordinates, any consistent units. Times are
// seconds from a common origin; no light-time, aberration or refraction is applied.
//
// Errors:
//   domain_error     bad input, or observations that do not determine an orbit (coplanar lines of
//                    sight, collinear positions, a singular normal matrix)
//   not_converged    an iteration did not settle
//   not_implemented  positions too close together (Gibbs) or too far apart (Herrick-Gibbs)
//   overflow         a result is not finite

export module nimblecas.orbit_determination;

import std;
import nimblecas.core;
export import nimblecas.astrodynamics;
export import nimblecas.kalman;

export namespace nimblecas::astro {

// --- Three positions -----------------------------------------------------------------------------
//
// The velocity at the second of three positions of one orbit, given in time order and less than
// one revolution apart (positions out of that order give the velocity of the reverse motion). Both
// refuse
// vectors more than `tolerance` radians out of a common plane.

// Gibbs: exact for any spacing, refused below 1 degree where it loses its digits.
[[nodiscard]] auto gibbs(const Vec3& r1, const Vec3& r2, const Vec3& r3, double mu, double tolerance)
    -> Result<Vec3>;
// Herrick-Gibbs: a Taylor series in the times, refused above 5 degrees and below 1e-6 radian.
[[nodiscard]] auto herrick_gibbs(const Vec3& r1, const Vec3& r2, const Vec3& r3, double t1, double t2,
                                 double t3, double mu, double tolerance) -> Result<Vec3>;

// --- Angles only ---------------------------------------------------------------------------------

struct Sighting {
    double time = 0.0;
    Vec3 station{};    // of the observer
    Vec3 direction{};  // towards the object, any length
};
// right ascension and declination to a direction.
[[nodiscard]] auto line_of_sight_direction(double right_ascension, double declination) -> Result<Vec3>;

// Each returns every orbit found, the state at the second time. All are refined by Newton's method
// until the three directions are reproduced, so an answer is a two-body orbit through the
// observations, but not necessarily the only one.

// Gauss: the roots of the eighth-degree polynomial in the middle radius.
[[nodiscard]] auto gauss_angles(const std::array<Sighting, 3>& sightings, double mu)
    -> Result<std::vector<State>>;
// Laplace: derivatives of the direction from the three observations, so the arc must be short.
[[nodiscard]] auto laplace_angles(const std::array<Sighting, 3>& sightings, double mu)
    -> Result<std::vector<State>>;
// Double r: Newton on the distances at the first and last times, joined by Lambert's problem
// (less than one revolution), from the guesses given.
[[nodiscard]] auto double_r(const std::array<Sighting, 3>& sightings, double range1, double range3,
                            double mu, bool retrograde) -> Result<State>;

// --- Batch least squares -------------------------------------------------------------------------

enum class Measurement : std::uint8_t {
    direction,   // value, value2: right ascension and declination
    range,       // value
    range_rate,  // value
};
struct Observation {
    double time = 0.0;
    Measurement kind = Measurement::range;
    Vec3 station{};
    Vec3 station_velocity{};  // used by range_rate
    double value = 0.0;
    double value2 = 0.0;
    double sigma = 1.0;  // of one component; directions: radians on the sky
};
// What an observation of `state` would read (value, value2); value2 is 0 except for directions.
[[nodiscard]] auto predicted_observation(const State& state, const Observation& observation)
    -> Result<std::array<double, 2>>;

struct Fit {
    State state;           // at the epoch
    Matrix6 covariance{};  // for the sigmas given; not rescaled by the residuals
    double rms = 0.0;      // of the weighted residuals
    int iterations = 0;
};
// Gauss-Newton with step halving from `initial` at `epoch`, at most `max_iterations`.
[[nodiscard]] auto batch_least_squares(std::span<const Observation> observations, const State& initial,
                                       double epoch, double mu, int max_iterations) -> Result<Fit>;

// --- Sequential filtering ------------------------------------------------------------------------
//
// The filters of nimblecas.kalman on a state (position, velocity) with two-body motion. Q is the
// 6 by 6 process noise by rows, added at each prediction.

[[nodiscard]] auto orbit_estimate(const State& state, const Matrix6& covariance)
    -> Result<kalman::KalmanState>;
enum class Filter : std::uint8_t { extended, unscented };
[[nodiscard]] auto orbit_predict(const kalman::KalmanState& estimate, double dt, double mu,
                                 const Matrix6& q, Filter filter) -> Result<kalman::KalmanState>;
[[nodiscard]] auto orbit_update(const kalman::KalmanState& estimate, const Observation& observation,
                                Filter filter) -> Result<kalman::KalmanUpdateResult>;

}  // namespace nimblecas::astro
