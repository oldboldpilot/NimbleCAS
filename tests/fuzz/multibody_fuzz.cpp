// Fuzz laws for nimblecas.multibody: what every motion must keep.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.quaternion;
import nimblecas.simulation;
import nimblecas.multibody;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::sim;
using fuzz::Verdict;

namespace {

auto judged(bool held, std::string_view what) -> Verdict {
    return held ? fuzz::pass() : Verdict{std::string(what)};
}

auto unit(double v) -> double { return std::clamp(v, -1.0, 1.0); }

// A body with principal moments that a real body can have, turned by some rotation.
auto body_of(fuzz::Source& source) -> RigidBody {
    const auto draw = [&source](double low, double high) {
        return low + (high - low) * source.unit();
    };
    const std::array<double, 4> size{draw(0.2, 1), draw(0.2, 1), draw(0.2, 1), draw(0.5, 3)};
    const std::array<double, 3> axis{draw(-1, 1), draw(-1, 1), draw(0.1, 1)};
    const double angle = draw(-3, 3);
    const std::array<double, 3> w{draw(-3, 3), draw(-3, 3), draw(-3, 3)};
    const auto turn = Quaternion<double>::from_axis_angle(axis, angle).and_then(
        [](const auto& q) { return q.to_rotation_matrix(); });
    const RotationMatrix r = turn.value_or(RotationMatrix{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}});
    const std::array<double, 3> moment{size[0] + size[1], size[1] + size[2], size[0] + size[2]};
    RotationMatrix inertia{};
    auto row = inertia.begin();
    for (const auto& left : r) {
        auto cell = row->begin();
        for (const auto& right : r) {
            *cell++ = std::inner_product(
                left.begin(), left.end(), std::views::zip_transform(
                    std::multiplies<>{}, right, moment).begin(), 0.0);
        }
        ++row;
    }
    // Exactly symmetric.
    inertia[1][0] = inertia[0][1];
    inertia[2][0] = inertia[0][2];
    inertia[2][1] = inertia[1][2];
    return {.name = "b", .mass = size[3], .inertia = inertia, .angular_velocity = w};
}

// Free flight keeps the momentum about the centre and the energy of turning, and the centre
// falls as a point does.
auto free_law(std::int64_t seed) -> Verdict {
    fuzz::Source source(static_cast<std::uint64_t>(seed));
    RigidBody b = body_of(source);
    b.velocity = {1, -2, 3};
    const Mechanism m{.bodies = {b}, .joints = {}, .loads = {}, .gravity = {0, 0, -9.81}};
    const auto r = simulate_mechanism(m, 1.0, {.samples = 3});
    if (!r) {
        return Verdict{"a call failed"};
    }
    const auto spin = [&](const BodyState& s) {
        BodyState still = s;
        still.position = {};
        const std::array<BodyState, 1> one{still};
        return angular_momentum(m, one);
    };
    const auto first = spin(r->states.front().front());
    const auto last = spin(r->states.back().front());
    if (!first || !last) {
        return Verdict{"a call failed"};
    }
    const auto& p = r->states.back().front().position;
    return judged(std::abs((*first)[0] - (*last)[0]) < 1e-6 && std::abs((*first)[1] - (*last)[1]) < 1e-6 &&
           std::abs((*first)[2] - (*last)[2]) < 1e-6 && std::abs(p[0] - 1) < 1e-7 &&
           std::abs(p[1] + 2) < 1e-7 && std::abs(p[2] - (3 - 4.905)) < 1e-7 &&
           std::abs(r->energy.back() - r->energy.front()) < 1e-6,
                  "momentum, centre or energy");
}

// Two bodies hung one from the other by any joint, turned as a whole: the joints hold and the
// energy balances.
auto chain_law(std::int64_t type, double tilt, double speed) -> Verdict {
    const auto kind = static_cast<JointType>(type);
    const Vector3 axis{0, 1, 0};
    const Vector3 other = kind == JointType::universal ? Vector3{0, 0, 1} : axis;
    const double a = 1.2 * unit(tilt);
    const Vector3 down{std::sin(a), 0, -std::cos(a)};
    const std::array<double, 4> q{std::cos(a / 2), 0, -std::sin(a / 2), 0};
    Mechanism m;
    const double turning = 2.0 * unit(speed);
    for (const int i : {1, 2}) {
        const double l = 0.5 * (2 * i - 1);
        // Turning about the world y axis through the pivot, as one piece.
        m.bodies.push_back({.name = "b", .inertia = {{{0.02, 0, 0}, {0, 0.1, 0}, {0, 0, 0.1}}},
                            .position = {l * down[0], 0, l * down[2]},
                            .velocity = {turning * l * std::cos(a), 0,
                                         turning * l * std::sin(a)},
                            .orientation = q, .angular_velocity = {0, -turning, 0}});
    }
    // Bodies hang along their -z.
    m.joints = {{.type = kind, .a = world_body, .b = 0, .point_a = {0, 0, 0},
                 .point_b = {0, 0, 0.5}, .axis_a = axis, .axis_b = other},
                {.type = kind, .a = 0, .b = 1, .point_a = {0, 0, -0.5}, .point_b = {0, 0, 0.5},
                 .axis_a = axis, .axis_b = other}};
    // A turning start cannot satisfy a joint that does not turn about y.
    const bool turns = kind == JointType::spherical || kind == JointType::revolute ||
                       kind == JointType::universal || kind == JointType::cylindrical;
    if (!turns) {
        for (RigidBody& b : m.bodies) {
            b.velocity = {};
            b.angular_velocity = {};
        }
    }
    // The axes are given in the world at the pivot and in the bodies: y is the same in both.
    const auto r = simulate_mechanism(m, 0.5, {.samples = 6});
    if (!r) {
        return Verdict{"a call failed"};
    }
    auto w = r->work.begin();
    return judged(r->drift < 1e-6 && std::ranges::all_of(r->energy, [&](double e) {
        return std::abs(e - r->energy.front() - *w++) < 1e-5;
    }), "joints or energy");
}

// Turning every state about the origin turns the momentum.
auto momentum_law(std::int64_t seed, double angle) -> Verdict {
    fuzz::Source source(static_cast<std::uint64_t>(seed));
    const RigidBody b = body_of(source);
    const Mechanism m{.bodies = {b}, .joints = {}, .loads = {}, .gravity = {}};
    const auto turn = Quaternion<double>::from_axis_angle({1, 2, 3}, 3 * unit(angle));
    if (!turn) {
        return Verdict{"a call failed"};
    }
    const BodyState s{.position = {1, 2, -1}, .velocity = {0.5, -1, 2},
                      .angular_velocity = b.angular_velocity};
    BodyState moved = s;
    const auto p = turn->rotate(s.position);
    const auto v = turn->rotate(s.velocity);
    if (!p || !v) {
        return Verdict{"a call failed"};
    }
    moved.position = *p;
    moved.velocity = *v;
    const auto& c = turn->components();
    moved.orientation = {c[0], c[1], c[2], c[3]};
    const std::array<BodyState, 1> one{s};
    const std::array<BodyState, 1> two{moved};
    const auto before = angular_momentum(m, one);
    const auto after = angular_momentum(m, two);
    const auto want = before ? turn->rotate(*before) : before;
    return judged(after && want && std::abs((*after)[0] - (*want)[0]) < 1e-9 &&
           std::abs((*after)[1] - (*want)[1]) < 1e-9 && std::abs((*after)[2] - (*want)[2]) < 1e-9,
                  "momentum did not turn");
}

}  // namespace

auto main() -> int {
    using namespace fuzz;
    return Suite("nimblecas.multibody", 60)
        .function("simulate_mechanism", free_law, integers(0, 1'000'000))
        .function("simulate_mechanism", chain_law, integers(0, 5), reals(-1, 1), reals(-1, 1))
        .function("angular_momentum", momentum_law, integers(0, 1'000'000), reals(-1, 1))
        .run();
}
