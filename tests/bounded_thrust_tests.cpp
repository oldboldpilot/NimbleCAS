// Tests for nimblecas.bounded_thrust: the double integrator in closed form, and a rendezvous solved by
// successive convex programs (cvxpy 1.10 with Clarabel, 100 and 200 pieces of thrust linear in time), without costates.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bounded_thrust;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::astro;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto near(double a, double b, double tolerance) -> bool { return std::abs(a - b) <= tolerance; }
auto apart(const Vec3& a, const Vec3& b) -> double { return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]); }

auto free_space(TestContext& t) -> void {
    // 1 kg over 1 m from rest to rest with 1 N in 2.5 s: at the speed 1/2 after 1/2 s the engine stops, and brakes from
    // 2 s on. In the least time, 2 s, it never stops.
    const ThrustProblem p{.start = {.r = {5, 0, 0}, .v = {0, 1, 0}}, .target = {.r = {5, 0, 1}, .v = {0, 1, 0}}, .mu = 0.0, .mass = 1.0, .thrust = 1.0};
    t.expect_that(minimum_fuel_transfer(p, 2.5, {.samples = 6}), [](const ThrustTransfer& s) {
        return s.switches.size() == 2 && near(s.switches.front(), 0.5, 1e-9) && near(s.switches.back(), 2.0, 1e-9) && near(s.impulse, 1.0, 1e-9) && s.final_mass == 1.0 && s.points.size() == 6 &&
               apart(s.points.at(2).state.r, {5, 1, 0.375}) < 1e-9 && apart(s.points.at(2).state.v, {0, 1, 0.5}) < 1e-9 && apart(s.points.at(2).thrust, {0, 0, 0}) == 0.0 && apart(s.points.front().thrust, {0, 0, 1}) < 1e-9;
    }, "the least fuel over 1 m");
    t.expect_that(minimum_time_transfer(p, 10.0), [](const ThrustTransfer& s) {
        // The thrust turns at half time, so its costate goes from -1 to 1 in 2 s, and at the end it is mass / thrust.
        return near(s.duration, 2.0, 1e-9) && s.switches.empty() && near(s.impulse, 2.0, 1e-9) && apart(s.velocity_costate, {0, 0, -1}) < 1e-7 && apart(s.position_costate, {0, 0, -1}) < 1e-7 && apart(s.points.back().state.r, {5, 2, 1}) < 1e-9;
    }, "the least time over 1 m");
    t.expect_error(minimum_fuel_transfer(p, 1.99), MathError::not_converged, "less than the least time");
    // At the target already: nothing to do.
    t.expect_that(minimum_fuel_transfer({.start = p.start, .target = p.start, .mu = 0.0, .thrust = 1.0}, 3.0), [](const ThrustTransfer& s) { return s.impulse == 0.0 && s.switches.empty(); }, "no way to go");
}

// From a circle of radius 1 to one of radius 1.5, inclined by 0.05 about x, with the target 1.2 ahead: mu = 1, a thrust of
// 0.1 and an exhaust speed of 1.
auto rendezvous(TestContext& t) -> void {
    const double w = std::pow(1.5, -0.5);
    const auto lifted = [](double x, double y) { return Vec3{x, y * std::cos(0.05), y * std::sin(0.05)}; };
    const ThrustProblem p{.start = {.r = {1, 0, 0}, .v = {0, 1, 0}}, .target = {.r = lifted(1.5 * std::cos(1.2), 1.5 * std::sin(1.2)), .v = lifted(-w * std::sin(1.2), w * std::cos(1.2))}, .mu = 1.0, .mass = 1.0, .thrust = 0.1, .exhaust_speed = 1.0};
    t.with(minimum_fuel_transfer(p, 6.0), "fuel", [&](const ThrustTransfer& s) {
        // The convex programs end with 0.8215637 and 0.8215964, from below, as their switches lie between their nodes.
        t.expect(s.final_mass > 0.821596 && s.final_mass < 0.82165, std::format("the final mass {}", s.final_mass));
        t.expect(near(s.impulse, -std::log(s.final_mass), 1e-14), "the change of speed by the rocket equation");
        const std::array times{0.18, 0.93, 2.64, 3.12, 5.43};
        t.expect(std::ranges::equal(s.switches, times, [](double a, double b) { return near(a, b, 0.03); }), "off, and on three times");
        t.expect_that(propagate(p.target, 6.0, 1.0), [&](const State& to) { return apart(s.points.back().state.r, to.r) < 1e-9 && apart(s.points.back().state.v, to.v) < 1e-9; }, "at the target");
    });
    t.with(minimum_time_transfer(p, 6.0), "time", [&](const ThrustTransfer& s) {
        // They end with 4.123212 and 4.123162.
        t.expect(s.duration < 4.123162 && s.duration > 4.1230, std::format("the least time {}", s.duration));
        t.expect(near(s.final_mass, 1.0 - 0.1 * s.duration, 1e-12) && s.switches.empty(), "full thrust");
        t.expect_that(propagate(p.target, s.duration, 1.0), [&](const State& to) { return apart(s.points.back().state.r, to.r) < 1e-9; }, "at the target");
    });
    // The same in kilometres and seconds round the Earth, and turned: the same mass.
    const double mu = 398600.4418;
    const double length = 7000.0;
    const double speed = std::sqrt(mu / length);
    const auto larger = [&](const Vec3& v, double by) { return Vec3{by * v[2], by * v[0], by * v[1]}; };
    const ThrustProblem earth{.start = {.r = larger(p.start.r, length), .v = larger(p.start.v, speed)}, .target = {.r = larger(p.target.r, length), .v = larger(p.target.v, speed)}, .mu = mu, .mass = 500.0, .thrust = 0.1 * 500.0 * speed * speed / length, .exhaust_speed = speed};
    t.with(minimum_fuel_transfer(p, 6.0), "in one unit", [&](const ThrustTransfer& a) {
        t.expect_that(minimum_fuel_transfer(earth, 6.0 * length / speed), [&](const ThrustTransfer& b) { return near(b.final_mass, 500.0 * a.final_mass, 1e-7) && apart(b.velocity_costate, larger(a.velocity_costate, 500.0)) < 1e-5; }, "in other units");
    });
}

auto refusals(TestContext& t) -> void {
    const ThrustProblem p{.start = {.r = {1, 0, 0}, .v = {0, 1, 0}}, .target = {.r = {0, 1.2, 0}, .v = {-0.9, 0, 0}}, .mu = 1.0, .mass = 1.0, .thrust = 0.1};
    const auto changed = [&](const auto& change) {
        ThrustProblem q = p;
        change(q);
        return minimum_fuel_transfer(q, 3.0);
    };
    t.expect_error(changed([](ThrustProblem& q) { q.thrust = 0.0; }), MathError::domain_error, "no thrust");
    t.expect_error(changed([](ThrustProblem& q) { q.mass = -1.0; }), MathError::domain_error, "a negative mass");
    t.expect_error(changed([](ThrustProblem& q) { q.start.v = {2, 0, 0}; }), MathError::domain_error, "a start straight away from the centre");
    t.expect_error(changed([](ThrustProblem& q) { q.target.r = {0, 0, 0}; }), MathError::domain_error, "a target at the centre");
    t.expect_error(changed([](ThrustProblem& q) { q.target.v = {0.9, 0, 0}; }), MathError::domain_error, "a target that goes the other way round");
    t.expect_error(minimum_fuel_transfer(p, 0.0), MathError::domain_error, "no time");
    t.expect_error(minimum_fuel_transfer(p, 3.0, {.samples = 1}), MathError::domain_error, "one sample");
    t.expect_error(minimum_time_transfer(p, 3.0, {.revolutions = -1}), MathError::domain_error, "less than no turn");
    t.expect_error(changed([](ThrustProblem& q) { q.thrust = 1e-4; }), MathError::not_converged, "too little thrust");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.bounded_thrust")
        .test("free space", free_space)
        .test("a rendezvous round a centre", rendezvous)
        .test("what is refused", refusals)
        .run();
}
