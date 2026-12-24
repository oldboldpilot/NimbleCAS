// The rotation of a rigid spacecraft with wheels, and the torques that turn it, hold it and slow it down.
// @author Olumuyiwa Oluwasanmi
//
// Attitudes and frames as in nimblecas.attitude. Every vector here is in body axes unless it says otherwise. Double
// precision.
//
// Errors:
//   domain_error   numbers that are not finite, an inertia that is not symmetric and positive definite, or a value
//                  outside the range given at the function
//   not_converged  the integration needs too many steps
//   overflow       a result is not finite

export module nimblecas.attitude_control;

import std;
import nimblecas.core;
export import nimblecas.attitude;

export namespace nimblecas::astro {

// --- Motion --------------------------------------------------------------------------------------

struct AttitudeMotion {
    Attitude attitude;
    Vec3 rate{};    // the angular velocity against the reference frame
    Vec3 wheels{};  // the angular momentum of the wheels from their own spin
};
using TorqueLaw = std::function<Vec3(double time, const AttitudeMotion& motion)>;
struct TorqueLaws {
    TorqueLaw external = {};  // changes the total angular momentum; empty for none
    TorqueLaw wheels = {};    // what the wheels exert on the body: they take up the opposite
};

// J w' = external + wheels - w x (J w + h) with h the momentum of the wheels, from times.front() on: the motion at
// each of the times, which increase. The inertia J is that with the wheels at rest in the body. The local error is
// held near `relative` (1e-13 to 1e-2), against 1 for the attitude.
[[nodiscard]] auto propagate_attitude(const Matrix3& inertia, const AttitudeMotion& start, const TorqueLaws& laws,
                                      std::span<const double> times, double relative = 1e-9) -> Result<std::vector<AttitudeMotion>>;
// The total angular momentum in the reference frame, which stays as it is without external torque.
[[nodiscard]] auto angular_momentum(const Matrix3& inertia, const AttitudeMotion& motion) -> Result<Vec3>;

// --- Torques from outside -----------------------------------------------------------------------------

// 3 mu / r^5 r x J r of a body at `position` (reference frame) from the centre.
[[nodiscard]] auto gravity_gradient_torque(const Matrix3& inertia, const Attitude& attitude, const Vec3& position, double mu)
    -> Result<Vec3>;
// The magnetic dipole whose torque in the field is -gain times the part of `momentum` across the field: with J w it
// stops a tumbling body, with h it unloads the wheels. Scaled down as a whole when an element would exceed
// `limit` > 0. domain_error for a field of 0 or a gain that is not positive.
[[nodiscard]] auto damping_dipole(const Vec3& momentum, const Vec3& field, double gain, double limit) -> Result<Vec3>;
// dipole x field
[[nodiscard]] auto magnetic_torque(const Vec3& dipole, const Vec3& field) -> Vec3;

// The torques along the axes of the wheels, any length of them, that add up to `torque` with the least sum of squares.
// domain_error when the axes do not span space.
[[nodiscard]] auto wheel_torques(std::span<const Vec3> axes, const Vec3& torque) -> Result<std::vector<double>>;

// --- Control -----------------------------------------------------------------------------------------

struct PointingGains {
    Matrix3 attitude{};
    Matrix3 rate{};
};
// For errors that behave as e'' + 2 damping frequency e' + frequency^2 e = 0 about each axis when they are small.
// Both positive.
[[nodiscard]] auto pointing_gains(const Matrix3& inertia, double frequency, double damping) -> Result<PointingGains>;

// Where the body should be: its angular velocity and acceleration in its own axes there.
struct AttitudeTarget {
    Attitude attitude;
    Vec3 rate{};
    Vec3 acceleration{};
};
// The torque that brings the motion to the target and keeps it there: feedback of twice the vector part of the error
// quaternion, the shorter way round, and of the error of the rate, with the torque that the target's motion needs
// itself. With the gains of pointing_gains the error vanishes from every attitude but one at half a turn at rest.
[[nodiscard]] auto pointing_torque(const Matrix3& inertia, const PointingGains& gains, const AttitudeMotion& motion,
                                   const AttitudeTarget& target) -> Result<Vec3>;

struct SlewLimits {
    double rate = 0.0;          // of the rotation, positive; may be infinite
    double acceleration = 0.0;  // positive
};
// The fastest turn about one fixed axis from rest to rest: full acceleration, the largest rate if it is reached, full
// deceleration. The fastest turn of all is a little shorter and leaves the axis.
class AxisSlew {
public:
    [[nodiscard]] static auto make(const Attitude& from, const Attitude& to, const SlewLimits& limits) -> Result<AxisSlew>;
    [[nodiscard]] auto duration() const -> double { return 2.0 * ramp_ + coast_; }
    [[nodiscard]] auto angle() const -> double { return angle_; }
    // At a time from the start; before it the start and after the duration the end, both at rest. domain_error for a
    // time that is not a number.
    [[nodiscard]] auto at(double time) const -> Result<AttitudeTarget>;

private:
    AxisSlew() = default;
    Attitude from_;
    Vec3 axis_{};
    double angle_ = 0.0;
    double acceleration_ = 0.0;
    double ramp_ = 0.0;   // the time of the acceleration, and of the deceleration
    double coast_ = 0.0;  // between them
};

}  // namespace nimblecas::astro
