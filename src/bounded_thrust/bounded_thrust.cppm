// Transfers with an engine of bounded thrust: the least fuel in a given time, and the least time.
// @author Olumuyiwa Oluwasanmi
//
// By Pontryagin's principle: the thrust points against the costate of the velocity, and the engine is on or off by the
// sign of a switching function. The costates at the start are found by Newton's method, led to the answer from the orbit
// without thrust through easier problems (Bertrand and Epenoy; Haberkorn, Martinon and Gergaud). The answer satisfies the
// necessary conditions of a minimum and reaches the target; that no other transfer is better is not proven.
// Double precision, any consistent units: mu in length^3 / time^2, thrust in mass length / time^2.
//
// Errors:
//   domain_error   a number that is not finite or out of range, a start or target whose orbit has no elements (see
//                  astrodynamics), or a target orbit that turns the opposite way of the start
//   not_converged  no transfer was found: the time or the thrust is too small for one, or the search failed
//   overflow       a result is not finite

export module nimblecas.bounded_thrust;

import std;
import nimblecas.core;
export import nimblecas.astrodynamics;

export namespace nimblecas::astro {

struct ThrustProblem {
    State start;   // at time 0
    State target;  // at time 0; from there it moves freely in the same field, and the transfer meets it
    double mu = 0.0;      // of the centre at the origin, or 0 for free space
    double mass = 1.0;    // at the start
    double thrust = 0.0;  // the largest, positive
    double exhaust_speed = std::numeric_limits<double>::infinity();  // the mass falls by thrust / exhaust_speed; infinite: it stays
};
struct ThrustOptions {
    // How many whole turns the spacecraft makes round the centre, counted by the true longitude in the plane of the start orbit.
    // Empty: the number closest to what the mean of the two orbits makes in that time.
    std::optional<int> revolutions = {};
    std::size_t samples = 101;  // 2 to 1e6, spread evenly over the time
};
struct ThrustPoint {
    double time = 0.0;
    State state;
    double mass = 0.0;
    Vec3 thrust{};
};
struct ThrustTransfer {
    double duration = 0.0;
    double final_mass = 0.0;
    double impulse = 0.0;          // the integral of the thrust over the mass, a change of speed
    std::vector<double> switches;  // the times at which the engine goes on or off
    std::vector<ThrustPoint> points;
    // At the start, of position, velocity and mass. The cost is the integral of the size of the thrust, which is the exhaust speed
    // times the mass spent, or the time.
    Vec3 position_costate{};
    Vec3 velocity_costate{};
    double mass_costate = 0.0;
};

// Meets the target at the time `duration` with the most mass left.
[[nodiscard]] auto minimum_fuel_transfer(const ThrustProblem& problem, double duration, const ThrustOptions& options = {})
    -> Result<ThrustTransfer>;
// Meets the target as early as possible, with full thrust all the way. `within` is a time in which a transfer exists, and
// the search goes down from there; the revolutions are those of a transfer in that time. There can be several minima, one
// for each way round: this one is the first below `within`.
[[nodiscard]] auto minimum_time_transfer(const ThrustProblem& problem, double within, const ThrustOptions& options = {})
    -> Result<ThrustTransfer>;

}  // namespace nimblecas::astro
