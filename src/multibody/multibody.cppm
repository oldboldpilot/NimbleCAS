// Rigid bodies in space joined into mechanisms: Newton-Euler equations with the joints as
// constraints, orientations as unit quaternions.
// @author Olumuyiwa Oluwasanmi
//
// Coordinates are those of each body itself (position and velocity of the centre of mass in the
// world, orientation, angular velocity in the body), so closed loops need nothing special. At each
// instant the accelerations and joint forces solve a linear system; equations that repeat others,
// as in a planar linkage built in space, are found and left out. The constraints are held by
// Baumgarte stabilisation, so they are met to about the integration tolerance, not exactly. There
// are no contacts, collisions, friction or joint limits, and no flexible bodies.

export module nimblecas.multibody;

import std;
import nimblecas.core;
import nimblecas.quaternion;
import nimblecas.simulation;

export namespace nimblecas::sim {

// Body to world: world = rotate(orientation, body).
struct RigidBody {
    std::string name;
    double mass = 1.0;
    // About the centre of mass, in the body frame; symmetric positive definite.
    RotationMatrix inertia{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    Vector3 position{};  // of the centre of mass, in the world
    Vector3 velocity{};  // of the centre of mass, in the world
    std::array<double, 4> orientation{1, 0, 0, 0};  // w x y z, of unit length
    Vector3 angular_velocity{};                     // in the body frame
};

enum class JointType : std::uint8_t {
    spherical,    // the two points meet
    revolute,     // and turn about one axis
    universal,    // the points meet and the two axes stay perpendicular
    cylindrical,  // turns about and slides along the axis of a
    prismatic,    // slides along the axis of a without turning
    fixed,        // one rigid piece
};

constexpr std::size_t world_body = std::numeric_limits<std::size_t>::max();

// Points are in the frame of their body, from its centre of mass, or in the world for
// world_body; axes likewise. axis_b is the axis of b: for revolute, cylindrical, prismatic and
// fixed joints it must start parallel to axis_a, for a universal joint perpendicular.
struct Joint {
    JointType type = JointType::spherical;
    std::size_t a = world_body;
    std::size_t b = 0;
    Vector3 point_a{};
    Vector3 point_b{};
    Vector3 axis_a{0, 0, 1};
    Vector3 axis_b{0, 0, 1};
};

struct BodyState {
    Vector3 position{};
    Vector3 velocity{};
    std::array<double, 4> orientation{1, 0, 0, 0};
    Vector3 angular_velocity{};  // in the body frame
};

// A force at a point of a body and a torque on it, in the body frame or the world frame. The
// point is always in the body frame.
struct Wrench {
    Vector3 force{};
    Vector3 torque{};
    Vector3 point{};
    bool body_frame = false;
};

// A load on one body that may depend on time and on every body: springs, dampers, motors.
struct Load {
    std::size_t body = 0;
    std::function<Wrench(double, std::span<const BodyState>)> wrench;
};

struct Mechanism {
    std::vector<RigidBody> bodies;
    std::vector<Joint> joints;
    std::vector<Load> loads;
    Vector3 gravity{0, 0, -9.81};
};

struct MotionOptions {
    double relative = 1e-9;
    double absolute = 1e-11;
    std::size_t samples = 101;
    double stabilisation = 5.0;  // rate at which a constraint error dies out; 0 to leave it
};

struct Motion {
    std::vector<double> times;
    std::vector<std::vector<BodyState>> states;  // per time, per body
    std::vector<double> energy;                  // kinetic and of gravity
    std::vector<double> work;                    // done by the loads so far
    double drift = 0.0;          // the largest constraint error at the samples
    std::size_t redundant = 0;   // constraint equations that repeat others, at the start
};

// From time 0 to end. domain_error for a body without mass or a positive definite inertia, an
// orientation that is not of unit length, a joint between a body and itself or with a body out of
// range, axes that do not fit the joint, or a start that does not satisfy the joints and their
// velocities, more than 200 bodies, or a gravity that is not finite; not_converged when the integration fails.
[[nodiscard]] auto simulate_mechanism(const Mechanism& mechanism, double end,
                                      const MotionOptions& options = {}) -> Checked<Motion>;

// The angular momentum of the bodies about the origin of the world.
[[nodiscard]] auto angular_momentum(const Mechanism& mechanism, std::span<const BodyState> states)
    -> Result<Vector3>;

}  // namespace nimblecas::sim
