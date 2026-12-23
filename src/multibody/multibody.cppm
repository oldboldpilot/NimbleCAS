// Rigid bodies in space joined into mechanisms: Newton-Euler equations with the joints as
// constraints, orientations as unit quaternions.
// @author Olumuyiwa Oluwasanmi
//
// Coordinates are those of each body itself (position and velocity of the centre of mass in the
// world, orientation, angular velocity in the body), so closed loops need nothing special. At each
// instant the accelerations and joint forces solve a linear system; equations that repeat others,
// as in a planar linkage built in space, are found and left out. The constraints are held by
// Baumgarte stabilisation, so they are met to about the integration tolerance, not exactly.
// Contact of a point of a body with a fixed plane, and the ends of a joint's travel, are impacts:
// located as events and answered by an impulse with Newton's restitution. Flexible connections are
// springs and dampers. Not modelled: resting or sliding contact (a motion that comes to rest on a
// plane or a limit is refused), contact between bodies, shapes, friction that depends on the
// force a joint carries, sticking in a joint, and flexible bodies.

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

// A spring and damper between a point of a and a point of b, and one against their relative
// turning from that at the start, of one stiffness in all directions. a or b may be world_body.
struct Bushing {
    std::size_t a = world_body;
    std::size_t b = 0;
    Vector3 point_a{};
    Vector3 point_b{};
    double stiffness = 0.0;  // force per distance of the points
    double damping = 0.0;    // force per speed
    double torsional_stiffness = 0.0;  // torque per angle
    double torsional_damping = 0.0;    // torque per angular speed
};

// The travel of a joint: of a revolute joint the angle of b against a about the axis, in radians,
// within [-3, 3]; of a prismatic joint the distance along the axis from point_a to point_b. The
// angle is 0 at the start. The start lies strictly inside. 0 < restitution <= 1.
struct Limit {
    std::size_t joint = 0;
    double lower = -1.0;
    double upper = 1.0;
    double restitution = 1.0;
};

// Friction in a revolute or prismatic joint against its motion: coulomb tanh(rate / slip) +
// viscous rate, a torque or a force. coulomb is given, not found from the joint's load. With
// slip > 0 there is no sticking: a joint under a smaller load creeps at a speed below slip. With
// slip = 0 the friction is exact: the joint holds while that needs at most coulomb, and else
// slides against coulomb.
struct JointFriction {
    std::size_t joint = 0;
    double coulomb = 0.0;
    double viscous = 0.0;
    double slip = 1e-3;  // the speed below which the Coulomb part falls off, or 0 to stick
};

// A point of a body against the fixed half space normal . x < offset. At an impact the speed
// along the normal is turned to restitution times itself, away from the plane, and the impulse
// along the plane stops the sliding unless that needs more than friction times the normal
// impulse, which is then what acts, in the direction that sticking would have taken.
//
// A point that would leave an impact no faster than rest_speed, or starts on the plane that slow,
// rests on it: the plane holds it with a force that only pushes, its friction holds the point
// still within friction times that force and else opposes its sliding, and it leaves when the
// force would have to pull. A limit is rested on in the same way. What is held is chosen by
// these conditions at every change. Where bodies are carried by more points than they need, the
// forces of least size are taken. A sliding speed below 1e-5 turns the friction towards the way
// in which the sliding began.
struct Contact {
    std::size_t body = 0;
    Vector3 point{};  // in the body frame
    Vector3 normal{0, 0, 1};
    double offset = 0.0;
    double restitution = 1.0;  // 0 < restitution <= 1
    double friction = 0.0;
};

struct Mechanism {
    std::vector<RigidBody> bodies;
    std::vector<Joint> joints;
    std::vector<Load> loads;
    Vector3 gravity{0, 0, -9.81};
    std::vector<Bushing> bushings;
    std::vector<Limit> limits;
    std::vector<JointFriction> frictions;
    std::vector<Contact> contacts;
};

struct MotionOptions {
    double relative = 1e-9;
    double absolute = 1e-11;
    std::size_t samples = 101;
    double stabilisation = 5.0;  // rate at which a constraint error dies out; 0 to leave it
    // An impact that would leave a smaller speed than this ends in rest instead.
    double rest_speed = 1e-6;
    std::size_t max_impacts = 1000;
};

struct Impact {
    double time = 0.0;
    bool at_limit = false;      // of a joint's travel, else of a contact
    std::size_t index = 0;      // into limits or contacts
    double impulse = 0.0;       // along the normal, or about the axis; positive
    double friction = 0.0;      // the size of the impulse along the plane
};

struct Motion {
    std::vector<double> times;
    std::vector<std::vector<BodyState>> states;  // per time, per body
    std::vector<double> energy;                  // kinetic, of gravity and of the bushings
    // Done so far by the loads, the dampers, the frictions and (negative) the impacts.
    std::vector<double> work;
    std::vector<Impact> impacts;
    double drift = 0.0;          // the largest constraint error at the samples
    std::size_t redundant = 0;   // constraint equations that repeat others, at the start
};

// From time 0 to end. domain_error for a body without mass or a positive definite inertia, an
// orientation that is not of unit length, a joint between a body and itself or with a body out of
// range, axes that do not fit the joint, or a start that does not satisfy the joints and their
// velocities, more than 200 bodies, or a gravity that is not finite; a bushing, limit, friction or
// contact that does not fit; a start beyond a plane or a limit. not_converged when the integration
// fails, above max_impacts impacts, or above 20 max_impacts changes of what is held.
// not_implemented when the impact law would give the bodies energy (friction, or contacts at
// several points at once, can do this), or when no consistent choice of holding, sliding and
// leaving is found.
[[nodiscard]] auto simulate_mechanism(const Mechanism& mechanism, double end,
                                      const MotionOptions& options = {}) -> Checked<Motion>;

// The angular momentum of the bodies about the origin of the world.
[[nodiscard]] auto angular_momentum(const Mechanism& mechanism, std::span<const BodyState> states)
    -> Result<Vector3>;

}  // namespace nimblecas::sim
