// Tests for nimblecas.attitude_control: closed forms, derived at the case, and laws of conservation.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.attitude_control;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::astro;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();
using Times = std::vector<double>;
using Motions = std::vector<AttitudeMotion>;

auto turn(const Vec3& axis, double angle) -> Attitude { return Attitude::about(axis, angle).value_or(Attitude{}); }
auto difference(const Attitude& a, const Attitude& b) -> double {
    const Vec3 v = a.rotation_to(b);
    return std::hypot(v[0], v[1], v[2]);
}
auto near(const Vec3& a, const Vec3& b, double tolerance) -> bool {
    return std::ranges::equal(a, b, [tolerance](double x, double y) { return std::abs(x - y) <= tolerance; });
}
auto diagonal(double a, double b, double c) -> Matrix3 { return {{{a, 0, 0}, {0, b, 0}, {0, 0, c}}}; }

auto free_motion(TestContext& t) -> void {
    // An axis of symmetry z: the rate goes round it with (Jz - Jx) / Jx w_z, and the body's axis round the momentum H
    // with |H| / Jx: q = (turn about H by |H| t / Jx) (start) (turn about z by (1 - Jz / Jx) w_z t).
    const Matrix3 inertia = diagonal(2, 2, 3);
    const Vec3 rate{0.3, 0.0, 0.8};
    const Vec3 momentum{0.6, 0.0, 2.4};
    const double size = std::hypot(0.6, 2.4);
    const AttitudeMotion start{.attitude = turn({0, 0, 1}, 0.0), .rate = rate};
    t.expect_that(propagate_attitude(inertia, start, {}, Times{0, 7, 20}, 1e-12), [&](const Motions& m) {
        const double spin = 0.5 * 0.8 * 20;
        const Attitude want = turn(momentum, size / 2 * 20).turned({0, 0, -0.5 * 0.8 * 20});
        return m.size() == 3 && near(m.back().rate, {0.3 * std::cos(spin), 0.3 * std::sin(spin), 0.8}, 1e-10) && difference(want, m.back().attitude) < 1e-10;
    }, "a symmetric body");
    // Three different moments, about the middle axis: it turns over, and momentum and energy stay.
    const Matrix3 three = {{{1.0, 0.1, 0.0}, {0.1, 2.0, -0.2}, {0.0, -0.2, 3.0}}};
    const AttitudeMotion tumbling{.attitude = turn({1, 2, 3}, 1.0), .rate = {0.01, 1.0, 0.02}, .wheels = {0.05, 0, -0.1}};
    t.with(propagate_attitude(three, tumbling, {}, Times{0, 10, 50}, 1e-12), "three moments", [&](const Motions& m) {
        t.with(angular_momentum(three, tumbling), "momentum", [&](const Vec3& before) {
            for (const AttitudeMotion& now : m) {
                t.expect_that(angular_momentum(three, now), [&](const Vec3& h) { return near(h, before, 1e-9); }, "the momentum stays");
            }
        });
        t.expect(m.back().wheels == tumbling.wheels, "nothing drives the wheels");
    });
}

auto wheels(TestContext& t) -> void {
    // A wheel pushes with 0.5 about z for 4 time units: the body has the rate 2 / 4 and half a turn a little less, the
    // wheel the opposite momentum.
    const TorqueLaws laws{.wheels = [](double, const AttitudeMotion&) { return Vec3{0, 0, 0.5}; }};
    t.expect_that(propagate_attitude(diagonal(1, 2, 4), {.attitude = turn({0, 0, 1}, 0.0)}, laws, Times{0, 4}, 1e-12), [](const Motions& m) {
        return near(m.back().rate, {0, 0, 0.5}, 1e-12) && near(m.back().wheels, {0, 0, -2}, 1e-12) && difference(m.back().attitude, turn({0, 0, 1}, 1.0)) < 1e-11;
    }, "a wheel spins up");
    // Four wheels on the edges of a pyramid: the shares of a torque along its axis are equal, and they add up.
    const std::vector<Vec3> axes{{1, 0, 1}, {0, 1, 1}, {-1, 0, 1}, {0, -1, 1}};
    t.expect_that(wheel_torques(axes, {0, 0, 4}), [](const std::vector<double>& u) { return std::ranges::all_of(u, [](double v) { return std::abs(v - std::numbers::sqrt2) < 1e-15; }); }, "along the axis of the pyramid");
    t.expect_that(wheel_torques(axes, {2, 0, 0}), [](const std::vector<double>& u) { return std::ranges::equal(u, std::array{std::numbers::sqrt2, 0.0, -std::numbers::sqrt2, 0.0}, [](double a, double b) { return std::abs(a - b) < 1e-15; }); }, "across it");
    t.expect_error(wheel_torques(std::vector<Vec3>{{1, 0, 0}, {0, 1, 0}, {1, 1, 0}, {1, -1, 0}}, {0, 0, 1}), MathError::domain_error, "axes in a plane");
}

auto outside(TestContext& t) -> void {
    // At r = 2 (3, 0, 4)/5 with mu = 8: 3 mu / r^3 = 3, times u x J u = (0, 4/5 3/5 (Jx - Jz), 0).
    t.expect_that(gravity_gradient_torque(diagonal(5, 4, 2), turn({0, 0, 1}, 0.0), {1.2, 0, 1.6}, 8), [](const Vec3& v) { return near(v, {0, 3 * 0.48 * 3, 0}, 1e-14); }, "the gradient of gravity");
    // With the longest axis up it is stable: the angle of a small swing about y goes with sqrt(3 mu / r^3 (Jx - Jz) / Jy).
    const Matrix3 inertia = diagonal(5, 4, 2);
    const TorqueLaws laws{.external = [&](double, const AttitudeMotion& m) { return gravity_gradient_torque(inertia, m.attitude, {0, 0, 2}, 8).value_or(Vec3{kNan, kNan, kNan}); }};
    const double frequency = std::sqrt(3.0 * 3.0 / 4.0);
    t.expect_that(propagate_attitude(inertia, {.attitude = turn({0, 1, 0}, 1e-4)}, laws, Times{0, 3}, 1e-12), [&](const Motions& m) {
        return difference(m.back().attitude, turn({0, 1, 0}, 1e-4 * std::cos(3 * frequency))) < 1e-11;
    }, "a pendulum");
    // The torque is -2 times what the momentum has across the field, here along z.
    t.expect_that(damping_dipole({1, 2, 3}, {0, 0, 4e-5}, 2, 1e9), [](const Vec3& d) { return near(magnetic_torque(d, {0, 0, 4e-5}), {-2, -4, 0}, 1e-14); }, "a dipole against a momentum");
    t.expect_that(damping_dipole({1, 2, 3}, {0, 0, 4e-5}, 2, 0.5), [](const Vec3& d) { return near(d, {0.5, -0.25, 0}, 1e-15); }, "no more than the coils give");
    t.expect_error(damping_dipole({1, 2, 3}, {0, 0, 0}, 2, 1), MathError::domain_error, "no field");
}

auto pointing(TestContext& t) -> void {
    // Small errors about each axis: e = e0 (1 + w t) exp(-w t) for the damping 1.
    const Matrix3 inertia = {{{3.0, 0.2, 0.1}, {0.2, 2.0, 0.0}, {0.1, 0.0, 4.0}}};
    t.with(pointing_gains(inertia, 0.5, 1.0), "gains", [&](const PointingGains& gains) {
        const auto held = [&](const auto& target) {
            return TorqueLaws{.wheels = [&, target](double time, const AttitudeMotion& m) {
                return target(time).and_then([&](const AttitudeTarget& to) { return pointing_torque(inertia, gains, m, to); }).value_or(Vec3{kNan, kNan, kNan});
            }};
        };
        const auto still = [](double) -> Result<AttitudeTarget> { return AttitudeTarget{.attitude = turn({0, 0, 1}, 0.0)}; };
        const Vec3 axis{0.6, 0.0, 0.8};
        t.expect_that(propagate_attitude(inertia, {.attitude = turn(axis, 1e-3), .wheels = {1, 2, 3}}, held(still), Times{0, 5}, 1e-12), [&](const Motions& m) {
            return difference(m.back().attitude, turn(axis, 1e-3 * 3.5 * std::exp(-2.5))) < 1e-9;
        }, "a small error");
        t.expect_that(propagate_attitude(inertia, {.attitude = turn({1, 2, -1}, 3.0), .rate = {0.5, -0.4, 0.3}}, held(still), Times{0, 100}, 1e-10), [](const Motions& m) {
            return difference(m.back().attitude, turn({0, 0, 1}, 0.0)) < 1e-7 && near(m.back().rate, {}, 1e-7);
        }, "almost half a turn, and tumbling");
        // On the target from the start: feedback has nothing to do, and the torque of the slew is what is left.
        const Attitude from = turn({1, 0, 0}, 0.3);
        const Attitude to = turn({1, 1, -2}, 2.0);
        t.with(AxisSlew::make(from, to, {.rate = 0.1, .acceleration = 0.01}), "slew", [&](const AxisSlew& slew) {
            t.expect(std::abs(slew.duration() - (slew.angle() / 0.1 + 10.0)) < 1e-12, "with the largest rate reached: angle / rate + rate / acceleration");
            t.expect_that(propagate_attitude(inertia, {.attitude = from, .wheels = {0.1, 0.0, -0.2}}, held([&](double time) { return slew.at(time); }), Times{0, 0.5 * slew.duration(), slew.duration()}, 1e-11), [&](const Motions& m) {
                return difference(m.back().attitude, to) < 1e-8 && near(m.back().rate, {}, 1e-8) && slew.at(0.5 * slew.duration()).transform([&](const AttitudeTarget& half) { return difference(half.attitude, m.at(1).attitude) < 1e-8; }).value_or(false);
            }, "a turn that follows its plan");
        });
    });
}

auto slews(TestContext& t) -> void {
    const Attitude zero = turn({0, 0, 1}, 0.0);
    const Attitude quarter = turn({0, 0, 1}, 0.5 * kPi);
    t.with(AxisSlew::make(zero, quarter, {.rate = 10.0, .acceleration = 2 * kPi}), "short", [&](const AxisSlew& s) {
        // Half the angle in the time 1/2 with the acceleration 2 pi.
        t.expect(std::abs(s.duration() - 1.0) < 1e-15, "acceleration alone limits it");
        t.expect_that(s.at(0.25), [&](const AttitudeTarget& a) { return difference(a.attitude, turn({0, 0, 1}, kPi / 16)) < 1e-15 && near(a.rate, {0, 0, 0.5 * kPi}, 1e-14) && near(a.acceleration, {0, 0, 2 * kPi}, 1e-14); }, "a quarter of the time");
        t.expect_that(s.at(0.75), [&](const AttitudeTarget& a) { return difference(a.attitude, turn({0, 0, 1}, 7 * kPi / 16)) < 1e-15 && near(a.acceleration, {0, 0, -2 * kPi}, 1e-14); }, "three quarters");
        t.expect_that(s.at(2.0), [&](const AttitudeTarget& a) { return difference(a.attitude, quarter) < 1e-15 && a.rate == Vec3{} && a.acceleration == Vec3{}; }, "after the end");
        t.expect_error(s.at(kNan), MathError::domain_error, "no time");
    });
    t.expect_that(AxisSlew::make(zero, zero, {.rate = 1, .acceleration = 1}), [](const AxisSlew& s) { return s.duration() == 0.0 && s.at(1.0).has_value(); }, "nothing to turn");
    t.expect_error(AxisSlew::make(zero, quarter, {.rate = 1, .acceleration = 0}), MathError::domain_error, "no acceleration");
}

auto refusals(TestContext& t) -> void {
    const AttitudeMotion rest{.attitude = turn({0, 0, 1}, 0.0)};
    t.expect_error(propagate_attitude(diagonal(1, 1, -1), rest, {}, Times{0, 1}), MathError::domain_error, "a negative moment");
    t.expect_error(propagate_attitude({{{1, 0.1, 0}, {0, 1, 0}, {0, 0, 1}}}, rest, {}, Times{0, 1}), MathError::domain_error, "an inertia that is not symmetric");
    t.expect_error(propagate_attitude(diagonal(1, 1, 1), rest, {}, Times{0, 1, 1}), MathError::domain_error, "times that do not increase");
    t.expect_error(propagate_attitude(diagonal(1, 1, 1), {.attitude = {}, .rate = {kNan, 0, 0}}, {}, Times{0, 1}), MathError::domain_error, "no rate");
    t.expect_that(propagate_attitude(diagonal(1, 1, 1), rest, {}, Times{3}), [](const Motions& m) { return m.size() == 1; }, "one time");
    t.expect_error(pointing_gains(diagonal(1, 1, 1), 0.0, 1.0), MathError::domain_error, "a frequency of 0");
    t.expect_error(gravity_gradient_torque(diagonal(1, 1, 1), rest.attitude, {}, 1.0), MathError::domain_error, "at the centre");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.attitude_control")
        .test("motion without torque", free_motion)
        .test("wheels", wheels)
        .test("torques from outside", outside)
        .test("pointing", pointing)
        .test("turns from rest to rest", slews)
        .test("what is refused", refusals)
        .run();
}
