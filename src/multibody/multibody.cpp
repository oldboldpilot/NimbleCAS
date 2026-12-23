// @author Olumuyiwa Oluwasanmi

module nimblecas.multibody;

import std;
import nimblecas.core;
import nimblecas.quaternion;
import nimblecas.simulation;
import nimblecas.odesolve;

namespace nimblecas::sim {

namespace {

constexpr std::size_t kPerBody = 13;  // position, orientation, velocity, angular velocity
constexpr std::size_t kMaxBodies = 200;

auto operator+(const Vector3& a, const Vector3& b) -> Vector3 {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
auto operator-(const Vector3& a, const Vector3& b) -> Vector3 {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
auto operator*(double s, const Vector3& a) -> Vector3 { return {s * a[0], s * a[1], s * a[2]}; }
auto dot(const Vector3& a, const Vector3& b) -> double {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
auto cross(const Vector3& a, const Vector3& b) -> Vector3 {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
auto length(const Vector3& a) -> double { return std::hypot(a[0], a[1], a[2]); }
auto times(const RotationMatrix& m, const Vector3& v) -> Vector3 {
    return {dot(m[0], v), dot(m[1], v), dot(m[2], v)};
}
auto back(const RotationMatrix& m, const Vector3& v) -> Vector3 {  // transposed
    return v[0] * m[0] + v[1] * m[1] + v[2] * m[2];
}
auto finite(const Vector3& v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}

auto rotation_of(const std::array<double, 4>& q) -> Result<RotationMatrix> {
    return Quaternion<double>::make(q[0], q[1], q[2], q[3]).and_then([](const auto& held) {
        return held.to_rotation_matrix();
    });
}

auto failed(MathError code, std::string message) -> std::unexpected<ModelError> {
    return std::unexpected(ModelError{.code = code, .message = std::move(message)});
}

// The inverse of a symmetric positive definite 3 by 3 matrix.
auto inverted(const RotationMatrix& m) -> std::optional<RotationMatrix> {
    const Vector3 c0 = cross(m[1], m[2]);
    const Vector3 c1 = cross(m[2], m[0]);
    const Vector3 c2 = cross(m[0], m[1]);
    const double det = dot(m[0], c0);
    const bool symmetric = m[0][1] == m[1][0] && m[0][2] == m[2][0] && m[1][2] == m[2][1];
    if (!symmetric || !(m[0][0] > 0.0) || !(m[0][0] * m[1][1] - m[0][1] * m[1][0] > 0.0) ||
        !(det > 0.0) || !std::isfinite(det)) {
        return std::nullopt;
    }
    return RotationMatrix{(1.0 / det) * c0, (1.0 / det) * c1, (1.0 / det) * c2};
}

// What one body is at an instant; the world is a body that does not move.
struct Frame {
    Vector3 r{};
    Vector3 v{};
    Vector3 w{};  // body frame
    RotationMatrix turn{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};

    [[nodiscard]] auto point(const Vector3& s) const -> Vector3 { return r + times(turn, s); }
    [[nodiscard]] auto point_speed(const Vector3& s) const -> Vector3 {
        return v + times(turn, cross(w, s));
    }
    [[nodiscard]] auto axis_speed(const Vector3& u) const -> Vector3 {
        return times(turn, cross(w, u));
    }
    // The part of the second derivative of turn u that the accelerations are not in.
    [[nodiscard]] auto swing(const Vector3& u) const -> Vector3 {
        return times(turn, cross(w, cross(w, u)));
    }
};

using Six = std::array<double, 6>;  // on the velocity and the angular velocity of a body

auto joined(const Vector3& linear, const Vector3& angular) -> Six {
    return {linear[0], linear[1], linear[2], angular[0], angular[1], angular[2]};
}

// One scalar constraint: value and rate, and ja . accelerations of a + jb . those of b = target.
struct Row {
    std::size_t a = world_body;
    std::size_t b = world_body;
    Six ja{};
    Six jb{};
    double value = 0.0;
    double rate = 0.0;
    double bias = 0.0;  // the second derivative without the accelerations
};

// A joint with what is fixed at the start.
struct Held {
    Joint joint;
    Vector3 first_a{};  // two directions of a across its axis
    Vector3 second_a{};
    Vector3 across_b{};  // a direction of b across the axis, for prismatic and fixed
};

auto two_across(const Vector3& axis) -> std::pair<Vector3, Vector3> {
    const Vector3 other = std::abs(axis[0]) < 0.6 ? Vector3{1, 0, 0} : Vector3{0, 1, 0};
    const Vector3 first = cross(axis, other);
    const Vector3 unit = (1.0 / length(first)) * first;
    return {unit, cross(axis, unit)};
}

// The points meet: three equations.
auto coincide(const Held& h, const Frame& a, const Frame& b, std::vector<Row>& rows) -> void {
    const Vector3 gap = a.point(h.joint.point_a) - b.point(h.joint.point_b);
    const Vector3 speed = a.point_speed(h.joint.point_a) - b.point_speed(h.joint.point_b);
    const Vector3 bias = a.swing(h.joint.point_a) - b.swing(h.joint.point_b);
    const std::array<Vector3, 3> units{Vector3{1, 0, 0}, Vector3{0, 1, 0}, Vector3{0, 0, 1}};
    auto g = gap.begin();
    auto s = speed.begin();
    auto c = bias.begin();
    for (const Vector3& e : units) {
        rows.push_back({.a = h.joint.a,
                        .b = h.joint.b,
                        .ja = joined(e, cross(h.joint.point_a, back(a.turn, e))),
                        .jb = joined(-1.0 * e, -1.0 * cross(h.joint.point_b, back(b.turn, e))),
                        .value = *g++,
                        .rate = *s++,
                        .bias = *c++});
    }
}

// The direction u of a stays perpendicular to the direction t of b.
auto perpendicular(const Held& h, const Frame& a, const Frame& b, const Vector3& u,
                   const Vector3& t, std::vector<Row>& rows) -> void {
    const Vector3 da = times(a.turn, u);
    const Vector3 db = times(b.turn, t);
    rows.push_back({.a = h.joint.a,
                    .b = h.joint.b,
                    .ja = joined({}, cross(u, back(a.turn, db))),
                    .jb = joined({}, cross(t, back(b.turn, da))),
                    .value = dot(da, db),
                    .rate = dot(a.axis_speed(u), db) + dot(da, b.axis_speed(t)),
                    .bias = dot(a.swing(u), db) + 2.0 * dot(a.axis_speed(u), b.axis_speed(t)) +
                            dot(da, b.swing(t))});
}

// The point of b stays on the plane through the point of a with the normal u of a.
auto on_plane(const Held& h, const Frame& a, const Frame& b, const Vector3& u,
              std::vector<Row>& rows) -> void {
    const Vector3 normal = times(a.turn, u);
    const Vector3 gap = b.point(h.joint.point_b) - a.point(h.joint.point_a);
    const Vector3 gap_speed = b.point_speed(h.joint.point_b) - a.point_speed(h.joint.point_a);
    const Vector3 normal_speed = a.axis_speed(u);
    rows.push_back(
        {.a = h.joint.a,
         .b = h.joint.b,
         .ja = joined(-1.0 * normal, cross(u, back(a.turn, gap)) -
                                         cross(h.joint.point_a, back(a.turn, normal))),
         .jb = joined(normal, cross(h.joint.point_b, back(b.turn, normal))),
         .value = dot(normal, gap),
         .rate = dot(normal_speed, gap) + dot(normal, gap_speed),
         .bias = dot(a.swing(u), gap) + 2.0 * dot(normal_speed, gap_speed) +
                 dot(normal, b.swing(h.joint.point_b) - a.swing(h.joint.point_a))});
}

auto rows_of(const std::vector<Held>& joints, const std::vector<Frame>& frames) -> std::vector<Row> {
    const Frame world;
    std::vector<Row> rows;
    for (const Held& h : joints) {
        const Frame& a = h.joint.a == world_body ? world : frames.at(h.joint.a);
        const Frame& b = h.joint.b == world_body ? world : frames.at(h.joint.b);
        const JointType type = h.joint.type;
        if (type == JointType::cylindrical || type == JointType::prismatic) {
            on_plane(h, a, b, h.first_a, rows);
            on_plane(h, a, b, h.second_a, rows);
        } else {
            coincide(h, a, b, rows);
        }
        if (type == JointType::revolute || type == JointType::cylindrical ||
            type == JointType::prismatic || type == JointType::fixed) {
            perpendicular(h, a, b, h.first_a, h.joint.axis_b, rows);
            perpendicular(h, a, b, h.second_a, h.joint.axis_b, rows);
        }
        if (type == JointType::universal) {
            perpendicular(h, a, b, h.joint.axis_a, h.joint.axis_b, rows);
        }
        if (type == JointType::prismatic || type == JointType::fixed) {
            perpendicular(h, a, b, h.second_a, h.across_b, rows);
        }
    }
    return rows;
}

// s x = right for a symmetric positive semidefinite s, by Cholesky's method taking the largest
// remaining pivot; equations that depend on those taken get x = 0. The number taken is returned
// with x.
auto solve_semidefinite(std::vector<std::vector<double>> s, const std::vector<double>& right)
    -> std::pair<std::vector<double>, std::size_t> {
    const std::size_t n = right.size();
    std::vector<std::size_t> order;
    std::vector<char> taken(n, 0);
    std::vector<double> diagonal;
    for (std::size_t i = 0; i < n; ++i) {
        diagonal.push_back(s.at(i).at(i));
    }
    const double scale = diagonal.empty() ? 0.0 : std::ranges::max(diagonal);
    std::vector<std::vector<double>> factor;  // one column per pivot
    std::vector<double> remaining = diagonal;
    while (order.size() < n) {
        std::size_t pivot = n;
        for (std::size_t i = 0; i < n; ++i) {
            if (taken.at(i) == 0 && remaining.at(i) > 1e-10 * scale &&
                (pivot == n || remaining.at(i) > remaining.at(pivot))) {
                pivot = i;
            }
        }
        if (pivot == n) {
            break;
        }
        const double root = std::sqrt(remaining.at(pivot));
        std::vector<double> column(n, 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            if (taken.at(i) != 0) {
                continue;
            }
            double v = s.at(i).at(pivot);
            for (const auto& earlier : factor) {
                v -= earlier.at(i) * earlier.at(pivot);
            }
            column.at(i) = i == pivot ? root : v / root;
            remaining.at(i) -= column.at(i) * column.at(i);
        }
        taken.at(pivot) = 1;
        order.push_back(pivot);
        factor.push_back(std::move(column));
    }
    std::vector<double> y;
    for (std::size_t k = 0; k < order.size(); ++k) {
        double v = right.at(order.at(k));
        for (std::size_t j = 0; j < k; ++j) {
            v -= factor.at(j).at(order.at(k)) * y.at(j);
        }
        y.push_back(v / factor.at(k).at(order.at(k)));
    }
    std::vector<double> x(n, 0.0);
    for (std::size_t k = order.size(); k-- > 0;) {
        double v = y.at(k);
        for (std::size_t j = k + 1; j < order.size(); ++j) {
            v -= factor.at(k).at(order.at(j)) * x.at(order.at(j));
        }
        x.at(order.at(k)) = v / factor.at(k).at(order.at(k));
    }
    return {std::move(x), order.size()};
}

struct Body {
    double mass = 1.0;
    RotationMatrix inertia{};
    RotationMatrix inverse{};
};

struct Built {
    const Mechanism& mechanism;
    std::vector<Body> bodies;
    std::vector<Held> joints;
    double stabilisation = 0.0;
};

auto unpack(std::span<const double> y, std::size_t bodies) -> std::vector<BodyState> {
    std::vector<BodyState> out(bodies);
    auto at = y.begin();
    const auto take = [&at](auto& into) {
        for (double& v : into) {
            v = *at++;
        }
    };
    for (BodyState& s : out) {
        take(s.position);
        take(s.orientation);
        take(s.velocity);
        take(s.angular_velocity);
        const double size = std::hypot(std::hypot(s.orientation[0], s.orientation[1]),
                                       std::hypot(s.orientation[2], s.orientation[3]));
        for (double& v : s.orientation) {
            v /= size;
        }
    }
    return out;
}

auto frames_of(const std::vector<BodyState>& states) -> Result<std::vector<Frame>> {
    std::vector<Frame> out;
    for (const BodyState& s : states) {
        const auto turn = rotation_of(s.orientation);
        if (!turn) {
            return make_error<std::vector<Frame>>(turn.error());
        }
        out.push_back({.r = s.position, .v = s.velocity, .w = s.angular_velocity, .turn = *turn});
    }
    return out;
}

struct Accelerations {
    std::vector<Six> of;  // per body
    double power = 0.0;   // of the loads
    std::size_t independent = 0;
    std::size_t equations = 0;
};

auto accelerate(const Built& built, double t, const std::vector<BodyState>& states)
    -> Result<Accelerations> {
    const auto frames = frames_of(states);
    if (!frames) {
        return make_error<Accelerations>(frames.error());
    }
    Accelerations out;
    out.of.resize(built.bodies.size());
    // Without the joints.
    std::vector<Vector3> force;
    std::vector<Vector3> torque;  // body frame
    auto frame = frames->begin();
    for (const Body& body : built.bodies) {
        force.push_back(body.mass * built.mechanism.gravity);
        torque.push_back(-1.0 * cross(frame->w, times(body.inertia, frame->w)));
        ++frame;
    }
    for (const Load& load : built.mechanism.loads) {
        const Wrench w = load.wrench(t, states);
        const Frame& f = frames->at(load.body);
        const Vector3 pushed = w.body_frame ? times(f.turn, w.force) : w.force;
        const Vector3 twisted = w.body_frame ? w.torque : back(f.turn, w.torque);
        if (!finite(pushed) || !finite(twisted) || !finite(w.point)) {
            return make_error<Accelerations>(MathError::undefined_value);
        }
        force.at(load.body) = force.at(load.body) + pushed;
        torque.at(load.body) =
            torque.at(load.body) + twisted + cross(w.point, back(f.turn, pushed));
        out.power += dot(pushed, f.point_speed(w.point)) + dot(twisted, f.w);
    }
    auto body_force = force.begin();
    auto body_torque = torque.begin();
    auto body = built.bodies.begin();
    for (Six& a : out.of) {
        a = joined((1.0 / body->mass) * *body_force++, times(body->inverse, *body_torque++));
        ++body;
    }
    const std::vector<Row> rows = rows_of(built.joints, *frames);
    out.equations = rows.size();
    if (rows.empty()) {
        return out;
    }
    // inverse mass times the transposed Jacobian, by row.
    const auto moved = [&](std::size_t at, const Six& j) -> Six {
        if (at == world_body) {
            return {};
        }
        const Body& b = built.bodies.at(at);
        return joined((1.0 / b.mass) * Vector3{j[0], j[1], j[2]},
                      times(b.inverse, Vector3{j[3], j[4], j[5]}));
    };
    const auto six = [](const Six& x, const Six& y) {
        return std::inner_product(x.begin(), x.end(), y.begin(), 0.0);
    };
    std::vector<std::pair<Six, Six>> response;
    for (const Row& row : rows) {
        response.emplace_back(moved(row.a, row.ja), moved(row.b, row.jb));
    }
    std::vector<std::vector<double>> matrix;
    std::vector<double> right;
    const double k = built.stabilisation;
    for (const Row& row : rows) {
        std::vector<double> line;
        auto other = response.begin();
        for (const Row& second : rows) {
            double v = 0.0;
            if (row.a != world_body) {
                v += row.a == second.a ? six(row.ja, other->first) : 0.0;
                v += row.a == second.b ? six(row.ja, other->second) : 0.0;
            }
            if (row.b != world_body) {
                v += row.b == second.a ? six(row.jb, other->first) : 0.0;
                v += row.b == second.b ? six(row.jb, other->second) : 0.0;
            }
            line.push_back(v);
            ++other;
        }
        matrix.push_back(std::move(line));
        double free = 0.0;
        if (row.a != world_body) {
            free += six(row.ja, out.of.at(row.a));
        }
        if (row.b != world_body) {
            free += six(row.jb, out.of.at(row.b));
        }
        right.push_back(-row.bias - 2.0 * k * row.rate - k * k * row.value - free);
    }
    const auto [multipliers, independent] = solve_semidefinite(std::move(matrix), right);
    out.independent = independent;
    auto lambda = multipliers.begin();
    auto answer = response.begin();
    for (const Row& row : rows) {
        const double l = *lambda++;
        const auto add = [&](std::size_t at, const Six& by) {
            if (at != world_body) {
                std::ranges::transform(out.of.at(at), by, out.of.at(at).begin(),
                                       [l](double a, double r) { return a + l * r; });
            }
        };
        add(row.a, answer->first);
        add(row.b, answer->second);
        ++answer;
    }
    return out;
}

auto kinetic_and_height(const Built& built, const std::vector<BodyState>& states) -> double {
    double out = 0.0;
    auto s = states.begin();
    for (const Body& b : built.bodies) {
        out += 0.5 * b.mass * dot(s->velocity, s->velocity) +
               0.5 * dot(s->angular_velocity, times(b.inertia, s->angular_velocity)) -
               b.mass * dot(built.mechanism.gravity, s->position);
        ++s;
    }
    return out;
}

auto check_joint(const Mechanism& m, const Joint& j) -> Checked<Held> {
    const std::size_t n = m.bodies.size();
    const auto known = [n](std::size_t i) { return i == world_body || i < n; };
    if (!known(j.a) || !known(j.b) || j.a == j.b || !finite(j.point_a) || !finite(j.point_b)) {
        return failed(MathError::domain_error, "a joint needs two different bodies and points");
    }
    Held out{.joint = j};
    if (j.type == JointType::spherical) {
        return out;
    }
    const double la = length(j.axis_a);
    const double lb = length(j.axis_b);
    if (!(la > 0.0) || !(lb > 0.0) || !std::isfinite(la + lb)) {
        return failed(MathError::domain_error, "a joint needs two axes that are not zero");
    }
    out.joint.axis_a = (1.0 / la) * j.axis_a;
    out.joint.axis_b = (1.0 / lb) * j.axis_b;
    std::tie(out.first_a, out.second_a) = two_across(out.joint.axis_a);
    const auto turn = [&](std::size_t i) -> Result<RotationMatrix> {
        return rotation_of(i == world_body ? std::array<double, 4>{1, 0, 0, 0}
                                           : m.bodies.at(i).orientation);
    };
    const auto a = turn(j.a);
    const auto b = turn(j.b);
    if (!a || !b) {
        return failed(MathError::domain_error, "a body has no orientation");
    }
    const double along = dot(times(*a, out.joint.axis_a), times(*b, out.joint.axis_b));
    const bool fits = j.type == JointType::universal ? std::abs(along) <= 1e-8 : along >= 1.0 - 1e-8;
    if (!fits) {
        return failed(MathError::domain_error, "the axes of a joint do not start as it needs");
    }
    out.across_b = back(*b, times(*a, out.first_a));
    return out;
}

auto build(const Mechanism& m, const MotionOptions& options) -> Checked<Built> {
    if (m.bodies.empty() || m.bodies.size() > kMaxBodies || !finite(m.gravity)) {
        return failed(MathError::domain_error, "1 to 200 bodies and a finite gravity are needed");
    }
    Built out{.mechanism = m, .bodies = {}, .joints = {},
              .stabilisation = options.stabilisation};
    for (const RigidBody& b : m.bodies) {
        const auto inverse = inverted(b.inertia);
        const auto& q = b.orientation;
        const double size = std::hypot(std::hypot(q[0], q[1]), std::hypot(q[2], q[3]));
        if (!(b.mass > 0.0) || !std::isfinite(b.mass) || !inverse ||
            !(std::abs(size - 1.0) <= 1e-9) || !finite(b.position) || !finite(b.velocity) ||
            !finite(b.angular_velocity)) {
            return failed(MathError::domain_error,
                          "body " + b.name +
                              " needs a positive mass, a positive definite symmetric inertia, a "
                              "unit orientation and finite values");
        }
        out.bodies.push_back({.mass = b.mass, .inertia = b.inertia, .inverse = *inverse});
    }
    if (std::ranges::any_of(m.loads, [&](const Load& l) {
            return l.body >= m.bodies.size() || !l.wrench;
        })) {
        return failed(MathError::domain_error, "a load needs a body and a function");
    }
    for (const Joint& j : m.joints) {
        auto held = check_joint(m, j);
        if (!held) {
            return std::unexpected(held.error());
        }
        out.joints.push_back(std::move(*held));
    }
    return out;
}

}  // namespace

auto simulate_mechanism(const Mechanism& mechanism, double end, const MotionOptions& options)
    -> Checked<Motion> {
    if (!(end > 0.0) || !std::isfinite(end) || options.samples < 2 || options.samples > 1'000'000 ||
        !(options.relative > 0.0) || !(options.absolute > 0.0) ||
        !(options.stabilisation >= 0.0) || !std::isfinite(options.stabilisation)) {
        return failed(MathError::domain_error, "bad end time or options");
    }
    auto built = build(mechanism, options);
    if (!built) {
        return std::unexpected(built.error());
    }
    const std::size_t n = mechanism.bodies.size();
    std::vector<double> y;
    for (const RigidBody& b : mechanism.bodies) {
        y.append_range(b.position);
        y.append_range(b.orientation);
        y.append_range(b.velocity);
        y.append_range(b.angular_velocity);
    }
    y.push_back(0.0);  // the work of the loads

    Motion out;
    const auto start = unpack(y, n);
    const auto frames = frames_of(start);
    if (!frames) {
        return failed(MathError::domain_error, "a body has no orientation");
    }
    for (const Row& row : rows_of(built->joints, *frames)) {
        if (!(std::abs(row.value) <= 1e-8) || !(std::abs(row.rate) <= 1e-7)) {
            return failed(MathError::domain_error,
                          std::format("the start does not satisfy a joint: error {} and rate {}",
                                      row.value, row.rate));
        }
    }
    const auto first = accelerate(*built, 0.0, start);
    if (!first) {
        return failed(first.error(), "the accelerations at the start cannot be found");
    }
    out.redundant = first->equations - first->independent;

    const OdeRhs rhs = [&](double t, std::span<const double> state,
                           std::span<double> rate) -> Result<void> {
        const auto states = unpack(state, n);
        const auto found = accelerate(*built, t, states);
        if (!found) {
            return make_error<void>(found.error());
        }
        auto into = rate.begin();
        const auto put = [&into](const auto& values) {
            for (const double v : values) {
                *into++ = v;
            }
        };
        auto raw = state.begin();
        auto a = found->of.begin();
        for (const BodyState& s : states) {
            std::array<double, 4> u{};  // the orientation as integrated, not yet normalised
            std::ranges::copy_n(raw + 3, 4, u.begin());
            const auto& w = s.angular_velocity;
            // q' = q (0, w) / 2, with a pull towards unit length.
            const double pull = 1.0 - (u[0] * u[0] + u[1] * u[1] + u[2] * u[2] + u[3] * u[3]);
            put(s.velocity);
            put(std::array<double, 4>{
                0.5 * (-u[1] * w[0] - u[2] * w[1] - u[3] * w[2]) + pull * u[0],
                0.5 * (u[0] * w[0] + u[2] * w[2] - u[3] * w[1]) + pull * u[1],
                0.5 * (u[0] * w[1] - u[1] * w[2] + u[3] * w[0]) + pull * u[2],
                0.5 * (u[0] * w[2] + u[1] * w[1] - u[2] * w[0]) + pull * u[3]});
            put(*a++);
            raw += static_cast<std::ptrdiff_t>(kPerBody);
        }
        *into = found->power;
        return {};
    };
    OdeOptions solver;
    solver.method = OdeMethod::dop853;
    solver.relative = options.relative;
    solver.absolute = options.absolute;
    solver.max_steps = 1'000'000;
    const auto solved = solve_ivp(rhs, 0.0, y, end, solver);
    if (!solved) {
        return failed(MathError::not_converged, "the integration failed");
    }
    for (std::size_t k = 0; k < options.samples; ++k) {
        const double t = k + 1 == options.samples ? end
                                                  : end * static_cast<double>(k) /
                                                        static_cast<double>(options.samples - 1);
        const auto at = solved->at(t);
        if (!at) {
            return failed(at.error(), "no value at a sample");
        }
        auto states = unpack(*at, n);
        const auto there = frames_of(states);
        if (!there) {
            return failed(there.error(), "no orientation at a sample");
        }
        for (const Row& row : rows_of(built->joints, *there)) {
            out.drift = std::max(out.drift, std::abs(row.value));
        }
        out.times.push_back(t);
        out.energy.push_back(kinetic_and_height(*built, states));
        out.work.push_back(at->back());
        out.states.push_back(std::move(states));
    }
    return out;
}

auto angular_momentum(const Mechanism& mechanism, std::span<const BodyState> states)
    -> Result<Vector3> {
    if (states.size() != mechanism.bodies.size()) {
        return make_error<Vector3>(MathError::domain_error);
    }
    Vector3 out{};
    auto s = states.begin();
    for (const RigidBody& b : mechanism.bodies) {
        const auto turn = rotation_of(s->orientation);
        if (!turn) {
            return make_error<Vector3>(turn.error());
        }
        out = out + times(*turn, times(b.inertia, s->angular_velocity)) +
              b.mass * cross(s->position, s->velocity);
        ++s;
    }
    if (!finite(out)) {
        return make_error<Vector3>(MathError::overflow);
    }
    return out;
}

}  // namespace nimblecas::sim
