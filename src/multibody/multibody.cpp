// @author Olumuyiwa Oluwasanmi

module nimblecas.multibody;

import std;
import nimblecas.core;
import nimblecas.railway;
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
    // The solution that is zero outside the pivots.
    const auto solve = [&](const std::vector<double>& b) {
        std::vector<double> y;
        for (std::size_t k = 0; k < order.size(); ++k) {
            double v = b.at(order.at(k));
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
        return x;
    };
    std::vector<double> x = solve(right);
    // Where constraints repeat one another, the forces of least size: what lies along the
    // directions that have no effect is taken out. A body on more points than it needs is then
    // carried by all of them and not by an arbitrary few.
    std::vector<std::vector<double>> idle;
    const auto take_out = [&idle](std::vector<double>& v) {
        for (const auto& z : idle) {
            const double part = std::inner_product(z.begin(), z.end(), v.begin(), 0.0);
            std::ranges::transform(v, z, v.begin(),
                                   [part](double a, double b) { return a - part * b; });
        }
    };
    for (std::size_t j = 0; j < n; ++j) {
        if (taken.at(j) != 0) {
            continue;
        }
        std::vector<double> column;
        for (const auto& line : s) {
            column.push_back(-line.at(j));
        }
        std::vector<double> z = solve(column);
        z.at(j) = 1.0;
        take_out(z);
        const double size = std::sqrt(std::inner_product(z.begin(), z.end(), z.begin(), 0.0));
        std::ranges::transform(z, z.begin(), [size](double v) { return v / size; });
        idle.push_back(std::move(z));
    }
    take_out(x);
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
    double rest = 0.0;  // speed
    std::vector<std::array<double, 4>> rests{};  // of each bushing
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
    return try_for_each(states, [&](const BodyState& s) -> Result<void> {
        return rotation_of(s.orientation).transform([&](const auto& turn) { out.push_back({.r = s.position, .v = s.velocity, .w = s.angular_velocity, .turn = turn}); });
    }).and_then([&]() -> Result<std::vector<Frame>> { return std::move(out); });
}

auto six(const Six& x, const Six& y) -> double {
    return std::inner_product(x.begin(), x.end(), y.begin(), 0.0);
}

struct Response {
    std::vector<double> multipliers;  // per row
    std::size_t independent = 0;
};

// The forces (or impulses) of the rows that change J . by by `right`, added to `by` through the
// masses: by += M^-1 J^T multipliers with (J M^-1 J^T) multipliers = right.
auto respond(const Built& built, const std::vector<Row>& rows, const std::vector<double>& right,
             std::vector<Six>& by) -> Response {
    // inverse mass times the transposed Jacobian, by row.
    const auto moved = [&](std::size_t at, const Six& j) -> Six {
        if (at == world_body) {
            return {};
        }
        const Body& b = built.bodies.at(at);
        return joined((1.0 / b.mass) * Vector3{j[0], j[1], j[2]},
                      times(b.inverse, Vector3{j[3], j[4], j[5]}));
    };
    std::vector<std::pair<Six, Six>> response;
    for (const Row& row : rows) {
        response.emplace_back(moved(row.a, row.ja), moved(row.b, row.jb));
    }
    std::vector<std::vector<double>> matrix;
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
    }
    auto [multipliers, independent] = solve_semidefinite(std::move(matrix), right);
    auto lambda = multipliers.begin();
    auto answer = response.begin();
    for (const Row& row : rows) {
        const double l = *lambda++;
        const auto add = [&](std::size_t at, const Six& change) {
            if (at != world_body) {
                std::ranges::transform(by.at(at), change, by.at(at).begin(),
                                       [l](double a, double r) { return a + l * r; });
            }
        };
        add(row.a, answer->first);
        add(row.b, answer->second);
        ++answer;
    }
    return {.multipliers = std::move(multipliers), .independent = independent};
}

// The coordinate of a revolute or prismatic joint, as a row: value, rate and Jacobian.
auto coordinate(const Held& h, const std::vector<Frame>& frames) -> Row {
    const Frame world;
    const Frame& a = h.joint.a == world_body ? world : frames.at(h.joint.a);
    const Frame& b = h.joint.b == world_body ? world : frames.at(h.joint.b);
    if (h.joint.type == JointType::prismatic) {
        std::vector<Row> rows;
        on_plane(h, a, b, h.joint.axis_a, rows);
        return rows.front();
    }
    const Vector3 axis = times(a.turn, h.joint.axis_a);
    const Vector3 from = times(a.turn, h.first_a);
    const Vector3 to = times(b.turn, h.across_b);
    return {.a = h.joint.a,
            .b = h.joint.b,
            .ja = joined({}, -1.0 * h.joint.axis_a),
            .jb = joined({}, back(b.turn, axis)),
            .value = std::atan2(dot(cross(from, to), axis), dot(from, to)),
            .rate = dot(times(b.turn, b.w) - times(a.turn, a.w), axis),
            .bias = dot(times(b.turn, b.w) - times(a.turn, a.w),
                        cross(times(a.turn, a.w), axis))};
}

// The rotation vector that turns b from where the bushing wants it to where it is, in the world.
auto twist(const std::array<double, 4>& of_a, const std::array<double, 4>& of_b,
           const std::array<double, 4>& rest) -> Vector3 {
    using Q = std::array<double, 4>;
    const auto product = [](const Q& p, const Q& q) -> Q {
        return {p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3],
                p[0] * q[1] + p[1] * q[0] + p[2] * q[3] - p[3] * q[2],
                p[0] * q[2] - p[1] * q[3] + p[2] * q[0] + p[3] * q[1],
                p[0] * q[3] + p[1] * q[2] - p[2] * q[1] + p[3] * q[0]};
    };
    const auto conjugate = [](const Q& q) -> Q { return {q[0], -q[1], -q[2], -q[3]}; };
    // qb = turn qa rest, so turn = qb rest* qa*.
    const Q turn = product(product(of_b, conjugate(rest)), conjugate(of_a));
    const double sign = turn[0] < 0.0 ? -1.0 : 1.0;
    const Vector3 axis{sign * turn[1], sign * turn[2], sign * turn[3]};
    const double size = length(axis);
    if (!(size > 0.0)) {
        return {};
    }
    return (2.0 * std::atan2(size, sign * turn[0]) / size) * axis;
}

constexpr std::array<double, 4> kNoTurn{1, 0, 0, 0};

auto turned(const std::vector<BodyState>& states, std::size_t i) -> std::array<double, 4> {
    return i == world_body ? kNoTurn : states.at(i).orientation;
}

struct Accelerations {
    std::vector<Six> of;  // per body
    double power = 0.0;   // of the loads
    std::size_t independent = 0;
    std::size_t equations = 0;
    std::vector<double> normal;               // of each hold
    std::vector<std::array<double, 2>> grip;  // of each hold: the friction along two_across
    std::vector<double> stuck;                // of each rub that sticks, about or along its axis
};

// Adds a force at a point (body frame) and a torque, both given in the world, to a body and
// returns the power they put in. Nothing for the world.
auto push(std::size_t at, const std::vector<Frame>& frames, const Vector3& point,
          const Vector3& pushed, const Vector3& twisted, std::vector<Vector3>& force,
          std::vector<Vector3>& torque) -> double {
    if (at == world_body) {
        return 0.0;
    }
    const Frame& f = frames.at(at);
    force.at(at) = force.at(at) + pushed;
    torque.at(at) = torque.at(at) + back(f.turn, twisted) + cross(point, back(f.turn, pushed));
    return dot(pushed, f.point_speed(point)) + dot(twisted, times(f.turn, f.w));
}

// The springs' power is left out of `power`: their energy is counted as stored.
auto apply_bushings(const Built& built, const std::vector<BodyState>& states,
                    const std::vector<Frame>& frames, std::vector<Vector3>& force,
                    std::vector<Vector3>& torque, double& power) -> void {
    const Frame world;
    auto rest = built.rests.begin();
    for (const Bushing& u : built.mechanism.bushings) {
        const Frame& a = u.a == world_body ? world : frames.at(u.a);
        const Frame& b = u.b == world_body ? world : frames.at(u.b);
        const Vector3 gap = b.point(u.point_b) - a.point(u.point_a);
        // The point of b as a sees it, which is where the pair of forces acts on a: the speeds
        // there and the spring's line agree, so energy and angular momentum come out right.
        const Vector3 on_a = back(a.turn, b.point(u.point_b) - a.r);
        const Vector3 speed = b.point_speed(u.point_b) - a.point_speed(on_a);
        const Vector3 turn = twist(turned(states, u.a), turned(states, u.b), *rest++);
        const Vector3 spin = times(b.turn, b.w) - times(a.turn, a.w);
        const Vector3 pulled = -u.stiffness * gap - u.damping * speed;
        const Vector3 turning = -u.torsional_stiffness * turn - u.torsional_damping * spin;
        push(u.b, frames, u.point_b, pulled, turning, force, torque);
        push(u.a, frames, on_a, -1.0 * pulled, -1.0 * turning, force, torque);
        power -= u.damping * dot(speed, speed) + u.torsional_damping * dot(spin, spin);
    }
}

// A torque about the axis of a revolute joint or a force along that of a prismatic one, on b and
// against it on a.
auto along_joint(const Held& h, const std::vector<Frame>& frames, double drag,
                 std::vector<Vector3>& force, std::vector<Vector3>& torque) -> void {
    const Frame world;
    const Frame& a = h.joint.a == world_body ? world : frames.at(h.joint.a);
    const Vector3 axis = times(a.turn, h.joint.axis_a);
    if (h.joint.type == JointType::revolute) {
        push(h.joint.b, frames, h.joint.point_b, {}, drag * axis, force, torque);
        push(h.joint.a, frames, h.joint.point_a, {}, -drag * axis, force, torque);
        return;
    }
    // Both at the point of b, where the two bodies slide.
    const Frame& b = h.joint.b == world_body ? world : frames.at(h.joint.b);
    const Vector3 where = b.point(h.joint.point_b);
    push(h.joint.b, frames, h.joint.point_b, drag * axis, {}, force, torque);
    push(h.joint.a, frames, back(a.turn, where - a.r), -drag * axis, {}, force, torque);
}

auto apply_frictions(const Built& built, const std::vector<Frame>& frames,
                     std::vector<Vector3>& force, std::vector<Vector3>& torque, double& power)
    -> void {
    const Frame world;
    for (const JointFriction& rub : built.mechanism.frictions) {
        const Held& h = built.joints.at(rub.joint);
        const double rate = coordinate(h, frames).rate;
        // With slip 0 the Coulomb part is a mode of its own: it sticks or it has a fixed sign.
        const double smooth = rub.slip > 0.0 ? rub.coulomb * std::tanh(rate / rub.slip) : 0.0;
        const double drag = -smooth - rub.viscous * rate;
        along_joint(h, frames, drag, force, torque);
        power += drag * rate;
    }
}

// Something the motion must not pass: a plane for a point, or an end of a joint's travel. gap is
// positive inside.
struct Barrier {
    bool limit = false;
    std::size_t index = 0;
    double side = 1.0;  // +1: the lower end of a limit, -1: the upper
};

auto barriers(const Mechanism& m) -> std::vector<Barrier> {
    std::vector<Barrier> out;
    for (std::size_t i = 0; i < m.contacts.size(); ++i) {
        out.push_back({.limit = false, .index = i});
    }
    for (std::size_t i = 0; i < m.limits.size(); ++i) {
        out.push_back({.limit = true, .index = i, .side = 1.0});
        out.push_back({.limit = true, .index = i, .side = -1.0});
    }
    return out;
}

struct Approach {
    double gap = 0.0;
    Row row;  // whose rate is the speed away from the barrier
};

auto approach(const Built& built, const Barrier& what, const std::vector<Frame>& frames)
    -> Approach {
    if (what.limit) {
        const Limit& l = built.mechanism.limits.at(what.index);
        Row row = coordinate(built.joints.at(l.joint), frames);
        const double gap = what.side > 0 ? row.value - l.lower : l.upper - row.value;
        const auto turned_round = [&what](double v) { return v * what.side; };
        row.bias *= what.side;
        row.value = gap;
        std::ranges::transform(row.ja, row.ja.begin(), turned_round);
        std::ranges::transform(row.jb, row.jb.begin(), turned_round);
        row.rate *= what.side;
        return {.gap = gap, .row = row};
    }
    const Contact& c = built.mechanism.contacts.at(what.index);
    const Frame& f = frames.at(c.body);
    Row row{.a = world_body,
            .b = c.body,
            .jb = joined(c.normal, cross(c.point, back(f.turn, c.normal))),
            .rate = dot(c.normal, f.point_speed(c.point)),
            .bias = dot(c.normal, times(f.turn, cross(f.w, cross(f.w, c.point))))};
    row.value = dot(c.normal, f.point(c.point)) - c.offset;
    return {.gap = dot(c.normal, f.point(c.point)) - c.offset, .row = row};
}

// The sliding of a contact point along two directions of its plane.
auto along(const Contact& c, const Frame& f, const Vector3& tangent) -> Row {
    return {.a = world_body,
            .b = c.body,
            .jb = joined(tangent, cross(c.point, back(f.turn, tangent))),
            .rate = dot(tangent, f.point_speed(c.point)),
            .bias = dot(tangent, times(f.turn, cross(f.w, cross(f.w, c.point))))};
}

// A barrier that the motion rests on, and how its friction acts: it holds the point still, or
// the point slides towards `way`.
struct Hold {
    Barrier what;
    bool stick = false;
    Vector3 way{};
    std::optional<Vector3> given = std::nullopt;  // a friction force tried out, in the plane
};

// Friction of a joint with slip 0: sticking, or against a motion of the sign given.
struct Rub {
    std::size_t index = 0;  // into frictions
    bool stick = false;
    double sign = 0.0;
};

struct Modes {
    std::vector<Hold> holds;
    std::vector<Rub> rubs;
};

auto friction_of(const Built& built, const Barrier& what) -> double {
    return what.limit ? 0.0 : built.mechanism.contacts.at(what.index).friction;
}

auto restitution_of(const Built& built, const Barrier& what) -> double {
    return what.limit ? built.mechanism.limits.at(what.index).restitution
                      : built.mechanism.contacts.at(what.index).restitution;
}

// The velocity of a contact point in its plane.
auto sliding_speed(const Contact& c, const Frame& f) -> Vector3 {
    const Vector3 v = f.point_speed(c.point);
    return v - dot(v, c.normal) * c.normal;
}

constexpr double kStill = 1e-8;  // a speed of sliding taken for none
constexpr double kSlow = 1e-5;   // below this the way chosen weighs more than the velocity

// The way a sliding point goes: that of its velocity, and near rest the one chosen. Coulomb
// friction turns a body that hardly slides within |v| / (friction g), which no step follows: at
// a speed below kSlow the direction is therefore mixed with the chosen one. A velocity against
// the chosen way is not followed: there the choice is made again.
auto way_of(const Contact& c, const Frame& f, const Vector3& chosen) -> Vector3 {
    const Vector3 v = sliding_speed(c, f);
    if (!(dot(v, chosen) > 0.0)) {
        return chosen;
    }
    const Vector3 mixed = v + kSlow * chosen;
    return (1.0 / length(mixed)) * mixed;
}

// The change of the velocities, or of the accelerations, by `amount` along a row, without the
// joints and holds.
auto kick(const Built& built, const Row& row, double amount, std::vector<Six>& by) -> void {
    const Body& body = built.bodies.at(row.b);
    const Six change = joined((amount / body.mass) * Vector3{row.jb[0], row.jb[1], row.jb[2]},
                              amount * times(body.inverse,
                                             Vector3{row.jb[3], row.jb[4], row.jb[5]}));
    std::ranges::transform(by.at(row.b), change, by.at(row.b).begin(), std::plus{});
}

// The second derivative that a row has with the accelerations `of`.
auto second(const Row& row, const std::vector<Six>& of) -> double {
    return row.bias + (row.a == world_body ? 0.0 : six(row.ja, of.at(row.a))) +
           (row.b == world_body ? 0.0 : six(row.jb, of.at(row.b)));
}

// The joints, the holds as further constraints, and their friction: what a sliding point meets
// depends on the normal forces, which depend on it, so the two are solved in turn.
auto constrain(const Built& built, const std::vector<Frame>& frames, const Modes& modes,
               Accelerations& out) -> Checked<void> {
    std::vector<Row> rows = rows_of(built.joints, frames);
    out.equations = rows.size();
    const std::size_t joints = rows.size();
    for (const Hold& h : modes.holds) {
        rows.push_back(approach(built, h.what, frames).row);
    }
    const double k = built.stabilisation;
    for (const Hold& h : modes.holds) {
        if (!h.stick) {
            continue;
        }
        const Contact& c = built.mechanism.contacts.at(h.what.index);
        const auto [first, other] = two_across(c.normal);
        for (const Vector3& direction : {first, other}) {
            rows.push_back(along(c, frames.at(c.body), direction));
        }
    }
    for (const Rub& r : modes.rubs) {
        if (r.stick) {
            Row row = coordinate(
                built.joints.at(built.mechanism.frictions.at(r.index).joint), frames);
            row.value = 0.0;
            rows.push_back(row);
        }
    }
    out.normal.assign(modes.holds.size(), 0.0);
    out.grip.assign(modes.holds.size(), {0.0, 0.0});
    out.stuck.clear();
    if (rows.empty()) {
        return {};
    }
    const std::vector<Six> free = out.of;
    const bool slides = std::ranges::any_of(modes.holds, [&](const Hold& h) {
        return !h.stick && friction_of(built, h.what) > 0.0;
    });
    std::vector<double> normal(modes.holds.size(), 0.0);
    std::vector<double> multipliers;
    bool settled = false;
    for (int it = 0; it < 200 && !settled; ++it) {
        out.of = free;
        auto n = normal.begin();
        for (const Hold& h : modes.holds) {
            const double mu = friction_of(built, h.what);
            if (h.given) {
                const Contact& c = built.mechanism.contacts.at(h.what.index);
                const double size = length(*h.given);
                if (size > 0.0) {
                    kick(built, along(c, frames.at(c.body), (1.0 / size) * *h.given), size,
                         out.of);
                }
            } else if (!h.stick && mu > 0.0) {
                const Contact& c = built.mechanism.contacts.at(h.what.index);
                const Frame& f = frames.at(c.body);
                kick(built, along(c, f, -1.0 * way_of(c, f, h.way)), mu * std::max(*n, 0.0),
                     out.of);
            }
            ++n;
        }
        std::vector<double> right;
        for (const Row& row : rows) {
            right.push_back(-2.0 * k * row.rate - k * k * row.value - second(row, out.of));
        }
        auto response = respond(built, rows, right, out.of);
        out.independent = response.independent;
        multipliers = std::move(response.multipliers);
        double moved = 0.0;
        double total = 0.0;
        auto found = multipliers.begin() + static_cast<std::ptrdiff_t>(joints);
        for (double& v : normal) {
            moved = std::max(moved, std::abs(*found - v));
            total = std::max(total, std::abs(*found));
            v = *found++;
        }
        settled = !slides || moved <= 1e-13 * total;
    }
    if (!settled) {
        return failed(MathError::not_implemented,
                      "the friction of the contacts has no consistent force here");
    }
    auto found = multipliers.begin() + static_cast<std::ptrdiff_t>(joints);
    for (double& v : out.normal) {
        v = *found++;
    }
    auto grip = out.grip.begin();
    for (const Hold& h : modes.holds) {
        if (h.stick) {
            (*grip)[0] = *found++;
            (*grip)[1] = *found++;
        }
        ++grip;
    }
    out.stuck.assign(found, multipliers.end());
    return {};
}

auto accelerate(const Built& built, double t, const std::vector<BodyState>& states,
                const Modes& modes = {}) -> Result<Accelerations> {
    return frames_of(states).and_then([&](const auto& frames) -> Result<Accelerations> {
        Accelerations out;
        out.of.resize(built.bodies.size());
        // Without the joints.
        std::vector<Vector3> force;
        std::vector<Vector3> torque;  // body frame
        auto frame = frames.begin();
        for (const Body& body : built.bodies) {
            force.push_back(body.mass * built.mechanism.gravity);
            torque.push_back(-1.0 * cross(frame->w, times(body.inertia, frame->w)));
            ++frame;
        }
        for (const Load& load : built.mechanism.loads) {
            const Wrench w = load.wrench(t, states);
            const Frame& f = frames.at(load.body);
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
        apply_bushings(built, states, frames, force, torque, out.power);
        apply_frictions(built, frames, force, torque, out.power);
        for (const Rub& r : modes.rubs) {
            if (!r.stick) {
                const JointFriction& rub = built.mechanism.frictions.at(r.index);
                const Held& h = built.joints.at(rub.joint);
                const double drag = -rub.coulomb * r.sign;
                along_joint(h, frames, drag, force, torque);
                out.power += drag * coordinate(h, frames).rate;
            }
        }
        auto body_force = force.begin();
        auto body_torque = torque.begin();
        auto body = built.bodies.begin();
        for (Six& a : out.of) {
            a = joined((1.0 / body->mass) * *body_force++, times(body->inverse, *body_torque++));
            ++body;
        }
        if (const auto done = constrain(built, frames, modes, out); !done) {
            return make_error<Accelerations>(done.error().code);
        }
        auto normal = out.normal.begin();
        for (const Hold& h : modes.holds) {
            const double mu = friction_of(built, h.what);
            if (!h.stick && mu > 0.0) {
                const Contact& c = built.mechanism.contacts.at(h.what.index);
                const Frame& f = frames.at(c.body);
                out.power -= mu * std::max(*normal, 0.0) *
                             dot(way_of(c, f, h.way), sliding_speed(c, f));
            }
            ++normal;
        }
        return std::move(out);
    });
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
    auto rest = built.rests.begin();
    const auto where = [&states](std::size_t i, const Vector3& point) -> Vector3 {
        if (i == world_body) {
            return point;
        }
        const BodyState& at = states.at(i);
        const auto turn = rotation_of(at.orientation);
        return turn ? at.position + times(*turn, point) : at.position;
    };
    for (const Bushing& u : built.mechanism.bushings) {
        const Vector3 gap = where(u.b, u.point_b) - where(u.a, u.point_a);
        const Vector3 turn = twist(turned(states, u.a), turned(states, u.b), *rest++);
        out += 0.5 * u.stiffness * dot(gap, gap) +
               0.5 * u.torsional_stiffness * dot(turn, turn);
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

auto check_additions(const Mechanism& m, const MotionOptions& options) -> Checked<void> {
    const auto known = [&m](std::size_t i) { return i == world_body || i < m.bodies.size(); };
    const auto from_zero = [](std::initializer_list<double> values) {
        return std::ranges::all_of(values, [](double v) { return v >= 0.0 && std::isfinite(v); });
    };
    const auto restitution = [](double e) { return e > 0.0 && e <= 1.0; };
    for (const Bushing& u : m.bushings) {
        if (!known(u.a) || !known(u.b) || u.a == u.b || !finite(u.point_a) ||
            !finite(u.point_b) ||
            !from_zero({u.stiffness, u.damping, u.torsional_stiffness, u.torsional_damping})) {
            return failed(MathError::domain_error, "a bushing needs two bodies, points and "
                                                   "constants that are not negative");
        }
    }
    const auto sliding = [&m](std::size_t joint) {
        return joint < m.joints.size() && (m.joints.at(joint).type == JointType::revolute ||
                                           m.joints.at(joint).type == JointType::prismatic);
    };
    for (const Limit& l : m.limits) {
        const bool angle = sliding(l.joint) && m.joints.at(l.joint).type == JointType::revolute;
        if (!sliding(l.joint) || !restitution(l.restitution) || !(l.lower < l.upper) ||
            !std::isfinite(l.upper - l.lower) || (angle && !(l.lower >= -3.0 && l.upper <= 3.0))) {
            return failed(MathError::domain_error,
                          "a limit needs a revolute or prismatic joint, a range (within [-3, 3] "
                          "for an angle) and 0 < restitution <= 1");
        }
    }
    for (const JointFriction& f : m.frictions) {
        if (!sliding(f.joint) || !from_zero({f.coulomb, f.viscous, f.slip}) ||
            !std::isfinite(f.slip)) {
            return failed(MathError::domain_error,
                          "friction needs a revolute or prismatic joint, constants that are not "
                          "negative");
        }
    }
    for (const Contact& c : m.contacts) {
        if (c.body >= m.bodies.size() || !finite(c.point) || !finite(c.normal) ||
            !(std::abs(length(c.normal) - 1.0) <= 1e-9) || !std::isfinite(c.offset) ||
            !restitution(c.restitution) || !from_zero({c.friction})) {
            return failed(MathError::domain_error,
                          "a contact needs a body, a unit normal, 0 < restitution <= 1 and a "
                          "friction that is not negative");
        }
    }
    if (!from_zero({options.rest_speed})) {
        return failed(MathError::domain_error, "bad end time or options");
    }
    return {};
}

auto build(const Mechanism& m, const MotionOptions& options) -> Checked<Built> {
    if (m.bodies.empty() || m.bodies.size() > kMaxBodies || !finite(m.gravity)) {
        return failed(MathError::domain_error, "1 to 200 bodies and a finite gravity are needed");
    }
    Built out{.mechanism = m, .bodies = {}, .joints = {},
              .stabilisation = options.stabilisation, .rest = options.rest_speed};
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
    return try_for_each(m.joints, [&](const Joint& j) -> Checked<void> {
        return check_joint(m, j).transform([&](auto held) { out.joints.push_back(std::move(held)); });
    }).and_then([&]() -> Checked<Built> {
        return check_additions(m, options).transform([&] {
            const auto conjugate = [](std::array<double, 4> q) {
                return std::array<double, 4>{q[0], -q[1], -q[2], -q[3]};
            };
            const auto orientation = [&m](std::size_t i) {
                return i == world_body ? kNoTurn : m.bodies.at(i).orientation;
            };
            for (const Bushing& u : m.bushings) {
                const auto a = conjugate(orientation(u.a));
                const auto b = orientation(u.b);
                // rest = qa* qb.
                out.rests.push_back(
                    {a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
                     a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
                     a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
                     a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]});
            }
            return std::move(out);
        });
    });
}

// Changes the velocities at an impact: those barriers of `near` that are being approached are
// left with restitution times their speed, and the joints stay satisfied.
auto strike(const Built& built, double t, const std::vector<Barrier>& near,
            std::vector<BodyState>& states, std::vector<Impact>& impacts,
            std::vector<Barrier>& resting) -> Checked<void> {
    const auto rests = [&resting](const Barrier& what) {
        return std::ranges::any_of(resting, [&](const Barrier& other) {
            return other.limit == what.limit && other.index == what.index &&
                   other.side == what.side;
        });
    };
    const auto frames = frames_of(states);
    if (!frames) {
        return failed(frames.error(), "no orientation at an impact");
    }
    std::vector<Barrier> active;
    for (const Barrier& what : near) {
        if (rests(what) || approach(built, what, *frames).row.rate < 0.0) {
            active.push_back(what);
        }
    }
    // What would leave slower than the speed of rest, or rests already, does not bounce.
    const auto restitution = [&](const Barrier& what) {
        const double e = restitution_of(built, what);
        const double rate = approach(built, what, *frames).row.rate;
        return !rests(what) && -e * rate > built.rest ? e : 0.0;
    };
    const std::vector<Row> joints = rows_of(built.joints, *frames);
    std::vector<Six> change;
    std::vector<double> normal;
    std::vector<double> drag;
    while (!active.empty()) {
        std::vector<Row> rows = joints;
        std::vector<double> right;
        for (const Row& row : joints) {
            right.push_back(-row.rate);
        }
        for (const Barrier& what : active) {
            const Row row = approach(built, what, *frames).row;
            rows.push_back(row);
            right.push_back(-(1.0 + restitution(what)) * row.rate);
        }
        // Sticking first: every contact with friction stops sliding.
        std::vector<std::pair<Vector3, Vector3>> tangents;
        for (const Barrier& what : active) {
            if (what.limit || !(built.mechanism.contacts.at(what.index).friction > 0.0)) {
                continue;
            }
            const Contact& c = built.mechanism.contacts.at(what.index);
            tangents.push_back(two_across(c.normal));
            for (const Vector3& direction : {tangents.back().first, tangents.back().second}) {
                const Row row = along(c, frames->at(c.body), direction);
                rows.push_back(row);
                right.push_back(-row.rate);
            }
        }
        change.assign(built.bodies.size(), Six{});
        const auto stuck = respond(built, rows, right, change);
        auto lambda = stuck.multipliers.begin() + static_cast<std::ptrdiff_t>(joints.size());
        normal.assign(lambda, lambda + static_cast<std::ptrdiff_t>(active.size()));
        lambda += static_cast<std::ptrdiff_t>(active.size());
        drag.assign(active.size(), 0.0);
        // Where that needs more than the friction allows, the friction impulse is that limit,
        // against the direction of sticking, and the normal impulses are found again.
        std::vector<std::optional<Row>> slides;
        bool slipping = false;
        auto pair = tangents.begin();
        auto p = normal.begin();
        auto d = drag.begin();
        for (const Barrier& what : active) {
            std::optional<Row> slide;
            if (!what.limit && built.mechanism.contacts.at(what.index).friction > 0.0) {
                const Contact& c = built.mechanism.contacts.at(what.index);
                const double first = *lambda++;
                const double second = *lambda++;
                const double size = std::hypot(first, second);
                *d = size;
                if (size > c.friction * std::max(*p, 0.0) && size > 0.0) {
                    slipping = true;
                    const Vector3 way =
                        (first / size) * pair->first + (second / size) * pair->second;
                    slide = along(c, frames->at(c.body), way);
                }
                ++pair;
            }
            slides.push_back(slide);
            ++p;
            ++d;
        }
        if (slipping) {
            const std::vector<Row> held(rows.begin(),
                                        rows.begin() + static_cast<std::ptrdiff_t>(
                                                           joints.size() + active.size()));
            const std::vector<double> wanted(right.begin(),
                                             right.begin() + static_cast<std::ptrdiff_t>(
                                                                 held.size()));
            bool settled = false;
            for (int it = 0; it < 100 && !settled; ++it) {
                // What the friction impulses do alone, then what holds the rest.
                change.assign(built.bodies.size(), Six{});
                auto slide = slides.begin();
                auto size = normal.begin();
                auto kept = drag.begin();
                for (const Barrier& what : active) {
                    if (*slide) {
                        const double amount = built.mechanism.contacts.at(what.index).friction *
                                              std::max(*size, 0.0);
                        *kept = amount;
                        const Row& row = **slide;
                        const Body& body = built.bodies.at(row.b);
                        const Six by = joined(
                            (amount / body.mass) * Vector3{row.jb[0], row.jb[1], row.jb[2]},
                            amount * times(body.inverse,
                                           Vector3{row.jb[3], row.jb[4], row.jb[5]}));
                        std::ranges::transform(change.at(row.b), by, change.at(row.b).begin(),
                                               std::plus{});
                    }
                    ++slide;
                    ++size;
                    ++kept;
                }
                std::vector<double> still = wanted;
                auto target = still.begin();
                for (const Row& row : held) {
                    *target++ -= (row.a == world_body ? 0.0 : six(row.ja, change.at(row.a))) +
                                 (row.b == world_body ? 0.0 : six(row.jb, change.at(row.b)));
                }
                const auto answer = respond(built, held, still, change);
                double moved = 0.0;
                double total = 0.0;
                auto old = normal.begin();
                for (auto it2 = answer.multipliers.begin() +
                                static_cast<std::ptrdiff_t>(joints.size());
                     it2 != answer.multipliers.end(); ++it2, ++old) {
                    moved = std::max(moved, std::abs(*it2 - *old));
                    total = std::max(total, std::abs(*it2));
                    *old = *it2;
                }
                settled = moved <= 1e-12 * total;
            }
            if (!settled) {
                return failed(MathError::not_converged, "the friction of an impact does not settle");
            }
        }
        // A barrier that would have to pull is let go of, and the rest solved again.
        const auto pulling = std::ranges::min_element(normal);
        if (*pulling >= 0.0) {
            break;
        }
        active.erase(active.begin() + (pulling - normal.begin()));
    }
    // Those that now neither approach nor leave stay.
    const auto stay = [&](const std::vector<Frame>& there) {
        for (const Barrier& what : near) {
            const Approach at = approach(built, what, there);
            if (at.gap <= 1e-9 && std::abs(at.row.rate) <= built.rest * (1 + 1e-6) &&
                !rests(what)) {
                resting.push_back(what);
            }
        }
        std::erase_if(resting, [&](const Barrier& what) {
            return approach(built, what, there).row.rate > built.rest * (1 + 1e-6);
        });
    };
    if (active.empty()) {
        stay(*frames);
        return {};
    }
    const double before = kinetic_and_height(built, states);
    auto state = states.begin();
    for (const Six& by : change) {
        state->velocity = state->velocity + Vector3{by[0], by[1], by[2]};
        state->angular_velocity = state->angular_velocity + Vector3{by[3], by[4], by[5]};
        ++state;
    }
    auto p = normal.begin();
    auto d = drag.begin();
    for (const Barrier& what : active) {
        const double impulse = *p++;
        const double along_plane = *d++;
        if (!rests(what) || impulse > 1e-9) {
            impacts.push_back({.time = t,
                               .at_limit = what.limit,
                               .index = what.index,
                               .impulse = impulse,
                               .friction = along_plane});
        }
    }
    const auto after = frames_of(states);
    if (!after) {
        return failed(after.error(), "no orientation at an impact");
    }
    // Newton's restitution with Coulomb friction, or at several points at once, can give the
    // bodies more energy than they had. There is then no answer to give.
    if (kinetic_and_height(built, states) > before + 1e-9 * std::abs(before)) {
        return failed(MathError::not_implemented,
                      "the impact law would create energy here: friction or several contacts "
                      "make Newton's restitution inconsistent");
    }
    stay(*after);
    return {};
}

// The friction of points at rest, x with two components for each point. The accelerations along
// their planes and the normal forces are affine in x:
//     pull = pull0 + w x,  normal = normal0 + z x.
// Each force has to be the nearest point of its disc, of radius friction times normal, to the
// force less step times the pull: x_i = P_i(x_i - step pull_i).
struct RestingFriction {
    std::vector<std::vector<double>> w;  // 2 points rows
    std::vector<std::vector<double>> z;  // points rows
    std::vector<double> pull0;
    std::vector<double> normal0;
    std::vector<double> friction;
    double step = 1.0;
};

auto plus_product(double from, const std::vector<double>& row, const std::vector<double>& x)
    -> double {
    return std::inner_product(row.begin(), row.end(), x.begin(), from);
}

// x_i - P_i(x_i - step pull_i), with the matrix of its derivatives.
auto friction_misses(const RestingFriction& q, const std::vector<double>& x,
                     std::vector<std::vector<double>>& derivative) -> std::vector<double> {
    const std::size_t n = x.size();
    std::vector<double> out(n, 0.0);
    for (std::size_t i = 0; i < q.friction.size(); ++i) {
        const std::size_t one = 2 * i;
        const std::size_t two = one + 1;
        const double p1 = plus_product(q.pull0.at(one), q.w.at(one), x);
        const double p2 = plus_product(q.pull0.at(two), q.w.at(two), x);
        const double normal = plus_product(q.normal0.at(i), q.z.at(i), x);
        const double most = q.friction.at(i) * std::max(normal, 0.0);
        const double g1 = x.at(one) - q.step * p1;
        const double g2 = x.at(two) - q.step * p2;
        const double size = std::hypot(g1, g2);
        const bool inside = size <= most;
        const double u1 = size > 0.0 ? g1 / size : 0.0;
        const double u2 = size > 0.0 ? g2 / size : 0.0;
        out.at(one) = inside ? q.step * p1 : x.at(one) - most * u1;
        out.at(two) = inside ? q.step * p2 : x.at(two) - most * u2;
        for (std::size_t k = 0; k < n; ++k) {
            const double w1 = q.step * q.w.at(one).at(k);
            const double w2 = q.step * q.w.at(two).at(k);
            if (inside) {
                derivative.at(one).at(k) = w1;
                derivative.at(two).at(k) = w2;
                continue;
            }
            const double e1 = k == one ? 1.0 : 0.0;
            const double e2 = k == two ? 1.0 : 0.0;
            const double radius = normal > 0.0 ? q.friction.at(i) * q.z.at(i).at(k) : 0.0;
            const double d1 = e1 - w1;
            const double d2 = e2 - w2;
            const double along = u1 * d1 + u2 * d2;
            const double turn = most / size;
            derivative.at(one).at(k) = e1 - u1 * radius - turn * (d1 - u1 * along);
            derivative.at(two).at(k) = e2 - u2 * radius - turn * (d2 - u2 * along);
        }
    }
    return out;
}

// Newton's method on the misses with the damping of Levenberg and Marquardt, which keeps its
// quadratic rate where points that repeat one another leave the forces undetermined. It starts
// from a few projected steps and takes more of them where no Newton step helps. It ends after at
// most 60 Newton steps.
auto solve_resting(const RestingFriction& q, double scale) -> std::optional<std::vector<double>> {
    const std::size_t n = q.pull0.size();
    std::vector<double> x(n, 0.0);
    const auto size_of = [](const std::vector<double>& v) {
        return std::sqrt(std::inner_product(v.begin(), v.end(), v.begin(), 0.0));
    };
    std::vector<std::vector<double>> j(n, std::vector<double>(n, 0.0));
    auto spare = j;
    const auto project = [&] {
        const auto miss = friction_misses(q, x, spare);
        std::ranges::transform(x, miss, x.begin(), std::minus<>{});
    };
    for (int i = 0; i < 20; ++i) {
        project();
    }
    for (int it = 0; it < 60; ++it) {
        const auto miss = friction_misses(q, x, j);
        const double size = size_of(miss);
        if (size <= 1e-13 * scale) {
            return x;
        }
        std::vector<std::vector<double>> normal(n, std::vector<double>(n, 0.0));
        std::vector<double> right(n, 0.0);
        auto m = miss.begin();
        for (const auto& row : j) {
            for (std::size_t a = 0; a < n; ++a) {
                right.at(a) -= row.at(a) * *m;
                for (std::size_t b = 0; b < n; ++b) {
                    normal.at(a).at(b) += row.at(a) * row.at(b);
                }
            }
            ++m;
        }
        const double damping = std::min(1e-3, (size / scale) * (size / scale));
        for (std::size_t a = 0; a < n; ++a) {
            normal.at(a).at(a) += damping;
        }
        const auto move = solve_semidefinite(std::move(normal), right).first;
        double part = 1.0;
        bool better = false;
        std::vector<double> to = x;
        for (int halving = 0; halving < 20 && !better; ++halving, part *= 0.5) {
            std::ranges::transform(x, move, to.begin(),
                                   [part](double a, double d) { return a + part * d; });
            better = size_of(friction_misses(q, to, spare)) < (1.0 - 1e-4 * part) * size;
        }
        if (better) {
            x = std::move(to);
        } else {
            for (int i = 0; i < 100; ++i) {
                project();
            }
        }
    }
    if (size_of(friction_misses(q, x, spare)) <= 1e-11 * scale) {
        return x;
    }
    return std::nullopt;
}

// The friction of the points that are at rest on their planes, all together: each force in the
// disc that its normal force allows, against the acceleration where the point starts to slide.
// Those inside the disc hold, those on its rim slide against the force.
auto at_rest_friction(const Built& built, double t, const std::vector<BodyState>& states,
                      const std::vector<Frame>& frames, Modes& modes, double scale)
    -> Checked<void> {
    std::vector<std::size_t> resting_points;
    RestingFriction q;
    double reach = 0.0;  // a bound on how much the accelerations answer to the forces
    for (std::size_t i = 0; i < modes.holds.size(); ++i) {
        Hold& h = modes.holds.at(i);
        if (friction_of(built, h.what) == 0.0) {
            continue;
        }
        const Contact& c = built.mechanism.contacts.at(h.what.index);
        if (length(sliding_speed(c, frames.at(c.body))) > kStill) {
            continue;
        }
        resting_points.push_back(i);
        q.friction.push_back(friction_of(built, h.what));
        const Body& body = built.bodies.at(c.body);
        double turning = 0.0;
        for (const auto& row : body.inverse) {
            turning += std::abs(row[0]) + std::abs(row[1]) + std::abs(row[2]);
        }
        reach += 1.0 / body.mass + dot(c.point, c.point) * turning;
        h.stick = false;
        h.given = Vector3{};
    }
    if (resting_points.empty()) {
        return {};
    }
    q.step = 1.0 / reach;
    // The pulls and the normal forces at the resting points for the forces now set.
    const auto probe = [&](std::vector<double>& pull, std::vector<double>& normal)
        -> Checked<void> {
        const auto found = accelerate(built, t, states, modes);
        if (!found) {
            return failed(found.error(), "no accelerations for points at rest");
        }
        pull.clear();
        normal.clear();
        for (const std::size_t i : resting_points) {
            const Contact& c = built.mechanism.contacts.at(modes.holds.at(i).what.index);
            const Frame& f = frames.at(c.body);
            const auto [a, b] = two_across(c.normal);
            pull.push_back(second(along(c, f, a), found->of));
            pull.push_back(second(along(c, f, b), found->of));
            normal.push_back(found->normal.at(i));
        }
        return {};
    };
    if (const auto done = probe(q.pull0, q.normal0); !done) {
        return std::unexpected(done.error());
    }
    const std::size_t n = q.pull0.size();
    q.w.assign(n, std::vector<double>(n, 0.0));
    q.z.assign(resting_points.size(), std::vector<double>(n, 0.0));
    std::vector<double> pull;
    std::vector<double> normal;
    std::size_t column = 0;
    return try_for_each(resting_points, [&](const std::size_t i) -> Checked<void> {
        Hold& h = modes.holds.at(i);
        const auto [a, b] = two_across(built.mechanism.contacts.at(h.what.index).normal);
        return try_for_each(std::array{a, b}, [&](const Vector3& way) -> Checked<void> {
            h.given = way;
            return probe(pull, normal).transform([&] {
                for (std::size_t r = 0; r < n; ++r) {
                    q.w.at(r).at(column) = pull.at(r) - q.pull0.at(r);
                }
                for (std::size_t r = 0; r < resting_points.size(); ++r) {
                    q.z.at(r).at(column) = normal.at(r) - q.normal0.at(r);
                }
                ++column;
            });
        }).transform([&] { h.given = Vector3{}; });
    }).and_then([&]() -> Checked<void> {
        const auto solved = solve_resting(q, scale);
        if (!solved) {
            return failed(MathError::not_implemented,
                          "no friction forces were found for the points at rest");
        }
        auto value = solved->begin();
        for (const std::size_t i : resting_points) {
            Hold& h = modes.holds.at(i);
            const auto [a, b] = two_across(built.mechanism.contacts.at(h.what.index).normal);
            const double first = *value++;
            h.given = first * a + *value++ * b;
        }
        // The check, on the accelerations themselves and not on their affine form.
        return probe(pull, normal).and_then([&]() -> Checked<void> {
            auto value_at_point = solved->begin();
            auto pulled = pull.begin();
            std::size_t k = 0;
            for (const std::size_t i : resting_points) {
                Hold& h = modes.holds.at(i);
                const double first = *value_at_point++;
                const double other = *value_at_point++;
                const double most = q.friction.at(k) * std::max(normal.at(k), 0.0);
                ++k;
                double g1 = first - q.step * *pulled++;
                double g2 = other - q.step * *pulled++;
                const double reached = std::hypot(g1, g2);
                if (reached > most) {
                    g1 *= most / reached;
                    g2 *= most / reached;
                }
                if (std::hypot(g1 - first, g2 - other) > 1e-9 * scale) {
                    return failed(MathError::not_implemented,
                                  "the friction forces found for the points at rest do not check");
                }
                const double size = std::hypot(first, other);
                h.stick = !(size > 0.0 && size >= most - 1e-9 * scale);
                if (!h.stick) {
                    h.way = (-1.0 / size) * *h.given;
                }
                h.given.reset();
            }
            return {};
        });
    });
}

// Whether a point at rest that was taken to slide is accelerated against its way or across it.
auto misled(const Built& built, const std::vector<Frame>& frames, const Modes& modes,
            const Accelerations& found, double tolerance) -> bool {
    return std::ranges::any_of(modes.holds, [&](const Hold& h) {
        if (h.stick || friction_of(built, h.what) == 0.0) {
            return false;
        }
        const Contact& c = built.mechanism.contacts.at(h.what.index);
        const Frame& f = frames.at(c.body);
        if (length(sliding_speed(c, f)) > kStill) {
            return false;
        }
        const auto [a, b] = two_across(c.normal);
        const Vector3 pull =
            second(along(c, f, a), found.of) * a + second(along(c, f, b), found.of) * b;
        return length(pull) > 1e-7 && length((1.0 / length(pull)) * pull - h.way) > 1e-5;
    });
}

// What is held from here on, chosen by complementarity: a hold neither pulls nor lets the body
// through, friction that sticks stays within its cone, and beyond it the point slides.
auto choose(const Built& built, double t, const std::vector<BodyState>& states,
            std::vector<Barrier>& resting, double scale) -> Checked<Modes> {
    const auto frames = frames_of(states);
    if (!frames) {
        return failed(frames.error(), "no orientation of a body");
    }
    Modes modes;
    const auto hold_of = [&](const Barrier& what) {
        Hold h{.what = what};
        if (friction_of(built, what) > 0.0) {
            const Contact& c = built.mechanism.contacts.at(what.index);
            const Vector3 v = sliding_speed(c, frames->at(c.body));
            h.stick = length(v) <= kStill;
            if (!h.stick) {
                h.way = (1.0 / length(v)) * v;
            }
        }
        return h;
    };
    for (const Barrier& what : resting) {
        modes.holds.push_back(hold_of(what));
    }
    std::size_t index = 0;
    for (const JointFriction& rub : built.mechanism.frictions) {
        if (rub.slip == 0.0 && rub.coulomb > 0.0) {
            const double rate = coordinate(built.joints.at(rub.joint), *frames).rate;
            const bool stick = std::abs(rate) <= kStill;
            modes.rubs.push_back(
                {.index = index, .stick = stick, .sign = stick ? 0.0 : rate > 0 ? 1.0 : -1.0});
        }
        ++index;
    }
    const std::size_t tries = 4 * (modes.holds.size() + modes.rubs.size()) + 8;
    const double tolerance = 0.5e-9 * scale;
    bool settled_at_rest = false;
    for (std::size_t attempt = 0; attempt < tries; ++attempt) {
        const auto found = accelerate(built, t, states, modes);
        if (!found) {
            return failed(found.error(), "no accelerations for any choice of what is held");
        }
        // The hold that pulls most is let go.
        const auto pulling = std::ranges::min_element(found->normal);
        if (pulling != found->normal.end() && *pulling < -tolerance) {
            modes.holds.erase(modes.holds.begin() + (pulling - found->normal.begin()));
            continue;
        }
        // One that was let go and would be passed through is taken back.
        const auto sinks = std::ranges::find_if(resting, [&](const Barrier& what) {
            const bool held = std::ranges::any_of(modes.holds, [&](const Hold& h) {
                return h.what.limit == what.limit && h.what.index == what.index &&
                       h.what.side == what.side;
            });
            return !held && second(approach(built, what, *frames).row, found->of) < -1e-8;
        });
        if (sinks != resting.end()) {
            modes.holds.push_back(hold_of(*sinks));
            continue;
        }
        // Friction that would need more than its cone allows gives way.
        bool changed = false;
        auto normal = found->normal.begin();
        auto grip = found->grip.begin();
        for (Hold& h : modes.holds) {
            const double n = *normal++;
            const auto [first, other] = *grip++;
            const double size = std::hypot(first, other);
            if (h.stick && size > friction_of(built, h.what) * std::max(n, 0.0) + tolerance) {
                const auto [a, b] =
                    two_across(built.mechanism.contacts.at(h.what.index).normal);
                h.stick = false;
                h.way = (-1.0 / size) * (first * a + other * b);
                changed = true;
                break;
            }
        }
        auto force = found->stuck.begin();
        for (Rub& r : modes.rubs) {
            if (changed || !r.stick) {
                continue;
            }
            const double f = *force++;
            if (std::abs(f) > built.mechanism.frictions.at(r.index).coulomb + tolerance) {
                r.stick = false;
                r.sign = f > 0 ? -1.0 : 1.0;
                changed = true;
            }
        }
        if (changed) {
            continue;
        }
        // What has just been let go of its cone may not go the way it was guessed to.
        if (!settled_at_rest && misled(built, *frames, modes, *found, tolerance)) {
            if (const auto done = at_rest_friction(built, t, states, *frames, modes, scale);
                !done) {
                return std::unexpected(done.error());
            }
            settled_at_rest = true;
            continue;
        }
        std::erase_if(resting, [&](const Barrier& what) {
            return std::ranges::none_of(modes.holds, [&](const Hold& h) {
                return h.what.limit == what.limit && h.what.index == what.index &&
                       h.what.side == what.side;
            });
        });
        return modes;
    }
    return failed(MathError::not_implemented,
                  "no consistent choice of holding, sliding and leaving was found");
}

// The conditions under which the choice holds, each positive while it does.
auto watch(const Built& built, const Modes& modes, std::size_t n, double scale)
    -> std::vector<OdeEvent> {
    const double tolerance = 1e-9 * scale;
    using Value = std::function<double(const std::vector<Frame>&, const Accelerations&)>;
    std::vector<OdeEvent> out;
    const auto add = [&](Value value, bool forces) {
        out.push_back({.g = [&built, &modes, n, value = std::move(value), forces](
                                double t, std::span<const double> state) -> Result<double> {
                           const auto states = unpack(state, n);
                           return frames_of(states).and_then([&](const auto& there) -> Result<double> {
                               if (!forces) {
                                   return value(there, Accelerations{});
                               }
                               return accelerate(built, t, states, modes).and_then([&](const auto& found) -> Result<double> { return value(there, found); });
                           });
                       },
                       .direction = -1,
                       .terminal = true});
    };
    std::size_t i = 0;
    for (const Hold& h : modes.holds) {
        add([i, tolerance](const std::vector<Frame>&,
                           const Accelerations& a) { return a.normal.at(i) + tolerance; },
            true);
        const double mu = friction_of(built, h.what);
        if (h.stick) {
            add(
                [i, mu, tolerance](const std::vector<Frame>&, const Accelerations& a) {
                    const auto [first, other] = a.grip.at(i);
                    return mu * std::max(a.normal.at(i), 0.0) + tolerance -
                           std::hypot(first, other);
                },
                true);
        } else if (mu > 0.0) {
            add(
                [&built, h](const std::vector<Frame>& frames, const Accelerations&) {
                    const Contact& c = built.mechanism.contacts.at(h.what.index);
                    return dot(h.way, sliding_speed(c, frames.at(c.body))) + 0.5 * kStill;
                },
                false);
        }
        ++i;
    }
    std::size_t stuck = 0;
    for (const Rub& r : modes.rubs) {
        const JointFriction& rub = built.mechanism.frictions.at(r.index);
        if (r.stick) {
            add(
                [stuck, limit = rub.coulomb + tolerance](const std::vector<Frame>&,
                                                         const Accelerations& a) {
                    return limit - std::abs(a.stuck.at(stuck));
                },
                true);
            ++stuck;
        } else {
            add(
                [&built, joint = rub.joint, sign = r.sign](const std::vector<Frame>& frames,
                                                           const Accelerations&) {
                    return sign * coordinate(built.joints.at(joint), frames).rate;
                },
                false);
        }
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
    return build(mechanism, options).and_then([&](const auto& built) -> Checked<Motion> {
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
        for (const Row& row : rows_of(built.joints, *frames)) {
            if (!(std::abs(row.value) <= 1e-8) || !(std::abs(row.rate) <= 1e-7)) {
                return failed(MathError::domain_error,
                              std::format("the start does not satisfy a joint: error {} and rate {}",
                                          row.value, row.rate));
            }
        }
        const auto first = accelerate(built, 0.0, start);
        if (!first) {
            return failed(first.error(), "the accelerations at the start cannot be found");
        }
        out.redundant = first->equations - first->independent;

        Modes modes;
        const OdeRhs rhs = [&](double t, std::span<const double> state,
                               std::span<double> rate) -> Result<void> {
            const auto states = unpack(state, n);
            return accelerate(built, t, states, modes).transform([&](const auto& found) {
                auto into = rate.begin();
                const auto put = [&into](const auto& values) {
                    for (const double v : values) {
                        *into++ = v;
                    }
                };
                auto raw = state.begin();
                auto a = found.of.begin();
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
                *into = found.power;
            });
        };
        const std::vector<Barrier> walls = barriers(mechanism);
        std::vector<Barrier> resting;
        for (const Barrier& what : walls) {
            const Approach at = approach(built, what, *frames);
            if (at.gap > 1e-9) {
                continue;
            }
            if (!(at.gap > -1e-9 && at.row.rate >= -options.rest_speed)) {
                return failed(MathError::domain_error, "the start is beyond a plane or a limit");
            }
            if (at.row.rate <= options.rest_speed) {
                resting.push_back(what);
            }
        }
        // The size of a force here, against which pulling and slipping are judged.
        double scale = 1.0;
        for (const RigidBody& b : mechanism.bodies) {
            scale += b.mass * (length(mechanism.gravity) + 1.0);
        }
        OdeOptions solver;
        solver.method = OdeMethod::dop853;
        solver.relative = options.relative;
        solver.absolute = options.absolute;
        solver.max_steps = 1'000'000;

        std::size_t sample = 0;
        const auto sample_time = [&] {
            return sample + 1 == options.samples ? end
                                                 : end * static_cast<double>(sample) /
                                                       static_cast<double>(options.samples - 1);
        };
        const auto record = [&](double t, std::span<const double> state) -> Checked<void> {
            auto states = unpack(state, n);
            const auto there = frames_of(states);
            if (!there) {
                return failed(there.error(), "no orientation at a sample");
            }
            for (const Row& row : rows_of(built.joints, *there)) {
                out.drift = std::max(out.drift, std::abs(row.value));
            }
            out.times.push_back(t);
            out.energy.push_back(kinetic_and_height(built, states));
            out.work.push_back(state.back());
            out.states.push_back(std::move(states));
            ++sample;
            return {};
        };
        double now = 0.0;
        std::size_t switches = 0;
        while (sample < options.samples) {
            const auto chosen = choose(built, now, unpack(y, n), resting, scale);
            if (!chosen) {
                return std::unexpected(chosen.error());
            }
            modes = *chosen;
            // Those not rested on are watched for being reached, and the choice for holding.
            std::vector<Barrier> ahead;
            for (const Barrier& what : walls) {
                if (std::ranges::none_of(resting, [&](const Barrier& other) {
                        return other.limit == what.limit && other.index == what.index &&
                               other.side == what.side;
                    })) {
                    ahead.push_back(what);
                }
            }
            solver.events.clear();
            for (const Barrier& what : ahead) {
                solver.events.push_back(OdeEvent{
                    .g = [&built, what, n](double,
                                           std::span<const double> state) -> Result<double> {
                        return frames_of(unpack(state, n)).and_then([&](const auto& there) -> Result<double> { return approach(built, what, there).gap; });
                    },
                    .direction = -1,
                    .terminal = true});
            }
            solver.events.append_range(watch(built, modes, n, scale));
            const auto solved = solve_ivp(rhs, now, y, end, solver);
            if (!solved) {
                return failed(MathError::not_converged,
                              std::format("the integration failed at or after t = {}", now));
            }
            const bool stopped = solved->stop_reason() == OdeStop::terminal_event;
            const double reached = solved->final_time();
            while (sample < options.samples && (!stopped || sample_time() < reached)) {
                const auto at = solved->at(sample_time());
                if (!at) {
                    return failed(at.error(), "no value at a sample");
                }
                if (const auto done = record(sample_time(), *at); !done) {
                    return std::unexpected(done.error());
                }
            }
            if (!stopped) {
                break;
            }
            now = reached;
            y = solved->final_state();
            auto states = unpack(y, n);
            // All that have been reached at this instant strike together.
            const auto there = frames_of(states);
            if (!there) {
                return failed(there.error(), "no orientation at an impact");
            }
            std::vector<Barrier> near;
            std::set<std::size_t> hit;
            for (const OdeEventRecord& event : solved->events()) {
                hit.insert(event.event);
            }
            std::size_t index = 0;
            for (const Barrier& what : ahead) {
                if (hit.contains(index++) || approach(built, what, *there).gap <= 1e-9) {
                    near.push_back(what);
                }
            }
            if (++switches > 20 * options.max_impacts) {
                return failed(MathError::not_converged, "too many changes of what is held");
            }
            if (near.empty()) {
                continue;  // only what is held changes
            }
            near.append_range(resting);
            const double before = kinetic_and_height(built, states);
            if (const auto done = strike(built, now, near, states, out.impacts, resting); !done) {
                return std::unexpected(done.error());
            }
            if (out.impacts.size() > options.max_impacts) {
                return failed(MathError::not_converged, "too many impacts");
            }
            y.back() += kinetic_and_height(built, states) - before;
            auto into = y.begin();
            for (const BodyState& b : states) {
                into += 7;
                for (const double v : b.velocity) {
                    *into++ = v;
                }
                for (const double v : b.angular_velocity) {
                    *into++ = v;
                }
            }
        }
        return std::move(out);
    });
}

auto angular_momentum(const Mechanism& mechanism, std::span<const BodyState> states)
    -> Result<Vector3> {
    if (states.size() != mechanism.bodies.size()) {
        return make_error<Vector3>(MathError::domain_error);
    }
    Vector3 out{};
    auto s = states.begin();
    return try_for_each(mechanism.bodies, [&](const RigidBody& b) -> Result<void> {
        return rotation_of(s->orientation).transform([&](const auto& turn) {
            out = out + times(turn, times(b.inertia, s->angular_velocity)) +
                  b.mass * cross(s->position, s->velocity);
            ++s;
        });
    }).and_then([&]() -> Result<Vector3> {
        if (!finite(out)) {
            return make_error<Vector3>(MathError::overflow);
        }
        return std::move(out);
    });
}

}  // namespace nimblecas::sim
