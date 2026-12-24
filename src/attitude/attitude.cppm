// The attitude of a spacecraft from directions that it sees, at one time and filtered with gyroscopes.
// @author Olumuyiwa Oluwasanmi
//
// Double precision, radians.
//
// Errors:
//   domain_error  numbers that are not finite, directions of length 0, a sigma that is not positive, directions
//                 that do not determine an attitude
//   overflow      a result is not finite

export module nimblecas.attitude;

import std;
import nimblecas.core;
export import nimblecas.astrodynamics;

export namespace nimblecas::astro {

// The rotation from coordinates along the axes of the body to those of the reference frame, kept as a unit
// quaternion w + x i + y j + z k. Without arguments the axes are the same.
class Attitude {
public:
    Attitude() = default;
    // The quaternion is divided by its length; domain_error for 0.
    [[nodiscard]] static auto make(double w, double x, double y, double z) -> Result<Attitude>;
    // The body turned from the reference axes by an angle about an axis of any length, right-handed; domain_error for the axis 0.
    [[nodiscard]] static auto about(const Vec3& axis, double angle) -> Result<Attitude>;
    // The columns are the axes of the body in the reference frame. domain_error unless they are orthonormal within 1e-8
    // and right-handed.
    [[nodiscard]] static auto from_matrix(const Matrix3& m) -> Result<Attitude>;
    [[nodiscard]] auto matrix() const -> Matrix3;
    [[nodiscard]] auto quaternion() const -> const std::array<double, 4>& { return q_; }

    [[nodiscard]] auto to_reference(const Vec3& body) const -> Vec3;
    [[nodiscard]] auto to_body(const Vec3& reference) const -> Vec3;
    // Turned further by |rotation| about `rotation`, in body axes.
    [[nodiscard]] auto turned(const Vec3& rotation) const -> Attitude;
    // The rotation that turns this attitude into the other one: *this = other for 0, and at most pi long.
    [[nodiscard]] auto rotation_to(const Attitude& other) const -> Vec3;

private:
    std::array<double, 4> q_{1.0, 0.0, 0.0, 0.0};
};

// One direction in both frames, for example of a star or of the Sun; the lengths do not matter.
struct DirectionPair {
    Vec3 body{};       // as measured
    Vec3 reference{};  // as known
    double sigma = 1.0;   // of the measurement, in radians, in each of the two axes across the direction
};

// The attitude that has the first direction exactly and the second one in its plane (Black's triad). domain_error
// for directions less than 1e-9 apart, or from the opposite, in one of the frames.
[[nodiscard]] auto triad(const DirectionPair& first, const DirectionPair& second) -> Result<Attitude>;

struct AttitudeFix {
    Attitude attitude;
    // Of the rotation from the true attitude to this one, in body axes, for small errors and the sigmas given.
    Matrix3 covariance{};
    // The sum of the squared distances of the unit directions over sigma^2. With the right sigmas and n
    // directions it is about 2 n - 3.
    double misfit = 0.0;
};
// The attitude of the least misfit (Wahba's problem), from two directions on, by Davenport's matrix.
[[nodiscard]] auto attitude_from_directions(std::span<const DirectionPair> directions) -> Result<AttitudeFix>;

struct GyroErrors {
    double angle_walk = 0.0;  // of the angle, in radians per root of the time unit
    double bias_walk = 0.0;   // of the bias, in radians per time unit and per root of the time unit
};
using Covariance6 = std::array<std::array<double, 6>, 6>;

// A Kalman filter for the attitude and the bias of three gyroscopes, with the error of the attitude as a small
// rotation in body axes (the multiplicative filter of Lefferts, Markley and Shuster).
class AttitudeFilter {
public:
    // The covariance is that of the rotation from the estimate to the truth and of the error of the bias: symmetric, with a
    // diagonal that is not negative (domain_error otherwise).
    [[nodiscard]] static auto make(const Attitude& attitude, const Vec3& bias, const Covariance6& covariance, const GyroErrors& errors)
        -> Result<AttitudeFilter>;

    // Over dt > 0 with the angular velocity that the gyroscopes read, in body axes, constant over it. The noise is that for
    // a rotation of much less than a radian in dt.
    auto turn(const Vec3& measured_rate, double dt) -> Result<void>;
    // Takes in one direction. The number returned is the squared error of its prediction over the variance expected
    // for it, summed over the two axes: about 2 on the average for a filter that fits. A direction that is refused
    // leaves the filter as it was.
    auto observe(const DirectionPair& direction) -> Result<double>;

    [[nodiscard]] auto attitude() const -> const Attitude& { return attitude_; }
    [[nodiscard]] auto bias() const -> const Vec3& { return bias_; }
    [[nodiscard]] auto covariance() const -> const Covariance6& { return covariance_; }

private:
    AttitudeFilter() = default;
    Attitude attitude_;
    Vec3 bias_{};
    Covariance6 covariance_{};
    GyroErrors errors_;
};

}  // namespace nimblecas::astro
