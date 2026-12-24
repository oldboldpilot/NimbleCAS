// Tests for nimblecas.attitude: frames known by hand, and Wahba's problem against scipy 1.18.1
// (Rotation.align_vectors, and a general minimizer that gives the same misfit).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.attitude;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::astro;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

auto turn(const Vec3& axis, double angle) -> Attitude { return Attitude::about(axis, angle).value_or(Attitude{}); }
auto difference(const Attitude& a, const Attitude& b) -> double {
    const Vec3 v = a.rotation_to(b);
    return std::hypot(v[0], v[1], v[2]);
}
auto near(const Vec3& a, const Vec3& b, double tolerance) -> bool {
    return std::ranges::equal(a, b, [tolerance](double x, double y) { return std::abs(x - y) <= tolerance; });
}

auto rotations(TestContext& t) -> void {
    const Attitude from = turn({1, 2, 3}, 0.7);
    const Attitude to = from.turned({0, 0, 0.4});
    t.expect(near(from.rotation_to(to), {0, 0, 0.4}, 1e-15), "about an axis of the body");
    const auto [w, x, y, z] = to.quaternion();
    t.expect_that(Attitude::make(-3 * w, -3 * x, -3 * y, -3 * z), [&](const Attitude& q) { return near(from.rotation_to(q), {0, 0, 0.4}, 1e-15); }, "q and -3 q are one attitude");
    t.expect(near(Attitude{}.rotation_to(turn({1, 0, 0}, 3.5)), {3.5 - 2 * std::numbers::pi, 0, 0}, 1e-14), "the shorter way");
    // A quarter of a turn about z: the x axis of the body is the y axis of the reference frame.
    const Attitude quarter = turn({0, 0, 2}, 0.5 * std::numbers::pi);
    t.expect(near(quarter.to_reference({1, 0, 5}), {0, 1, 5}, 1e-15) && near(quarter.to_body({0, 1, 5}), {1, 0, 5}, 1e-15), "coordinates in both frames");
    const Matrix3 m = quarter.matrix();
    t.expect(near(m[0], {0, -1, 0}, 1e-15) && near(m[1], {1, 0, 0}, 1e-15) && near(m[2], {0, 0, 1}, 1e-15), "as a matrix");
    t.expect_that(Attitude::from_matrix(from.matrix()), [&](const Attitude& q) { return difference(q, from) < 1e-15; }, "from a matrix");
    t.expect_error(Attitude::from_matrix({{{1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}), MathError::domain_error, "a mirror");
    t.expect_error(Attitude::make(0, 0, 0, 0), MathError::domain_error, "zero is no attitude");
    t.expect_error(Attitude::about({0, 0, 0}, 1), MathError::domain_error, "no axis");
}

auto two_directions(TestContext& t) -> void {
    // The axes x and y of the body along y and z of the reference frame, so z along x: a third of a turn about (1, 1, 1).
    const DirectionPair x{.body = {2, 0, 0}, .reference = {0, 5, 0}};
    t.expect_that(triad(x, {.body = {0, 1, 0}, .reference = {0, 0, 1}}), [](const Attitude& q) { return difference(q, turn({1, 1, 1}, 2 * std::numbers::pi / 3)) < 1e-15; }, "a cyclic change of the axes");
    // The second direction counts only for its plane.
    t.expect_that(triad(x, {.body = {1, 1, 0}, .reference = {0, -3, 1}}), [](const Attitude& q) { return difference(q, turn({1, 1, 1}, 2 * std::numbers::pi / 3)) < 1e-15; }, "a second one that does not fit");
    t.expect_error(triad(x, {.body = {1, 0, 0}, .reference = {0, 0, 1}}), MathError::domain_error, "one direction twice in the body");
    t.expect_error(triad(x, {.body = {0, 1, 0}, .reference = {0, -1, 0}}), MathError::domain_error, "opposite directions in the reference frame");
    t.expect_error(triad(x, {.body = {0, 0, 0}, .reference = {0, 0, 1}}), MathError::domain_error, "no direction");
}

auto many_directions(TestContext& t) -> void {
    const std::vector<DirectionPair> five{{{2.05, 1.0, -1.95}, {1, 2, 2}, 0.01}, {{3.2, 2.4, -3.0}, {0, 3, 4}, 0.02}, {{0.4, -2.1, 0.55}, {-2, 1, 0.5}, 0.01}, {{0.1, 3.6, -2.2}, {4, -1, 1}, 0.03}, {{-0.6, -0.75, -0.3}, {0.3, 0.2, -1}, 0.02}};
    t.with(Attitude::make(-0.1511479535046644, 0.6993954078290874, 0.6953200312821419, 0.06730834834355592), "scipy", [&](const Attitude& known) {
        t.expect_that(attitude_from_directions(five), [&](const AttitudeFix& f) { return difference(f.attitude, known) < 1e-14 && std::abs(f.misfit - 10424.6631457583) < 1e-9; }, "five directions that do not fit");
    });
    // Three axes with one sigma: every axis of rotation has two of them to show it.
    const Attitude q = turn({3, -1, 2}, 2.5);
    std::vector<DirectionPair> axes;
    for (const Vec3& axis : {Vec3{1, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}) {
        axes.push_back({.body = axis, .reference = q.to_reference(axis), .sigma = 1e-3});
    }
    t.expect_that(attitude_from_directions(axes), [&](const AttitudeFix& f) {
        bool right = difference(f.attitude, q) < 1e-15 && f.misfit < 1e-20;
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                right = right && std::abs(f.covariance[i][j] - (i == j ? 0.5e-6 : 0.0)) < 1e-20;
            }
        }
        return right;
    }, "three axes");
    // One direction a million times better than the other.
    axes.pop_back();
    axes.front().sigma = 1e-9;
    t.expect_that(attitude_from_directions(axes), [&](const AttitudeFix& f) { return difference(f.attitude, q) < 1e-14 && std::abs(f.covariance[0][0] - 1e-6) < 1e-15 && std::abs(f.covariance[1][1] - 1e-18) < 1e-23; }, "very different sigmas");
    axes.back() = axes.front();
    t.expect_error(attitude_from_directions(axes), MathError::domain_error, "one direction twice");
    t.expect_error(attitude_from_directions({}), MathError::domain_error, "none");
    axes.back().sigma = 0.0;
    t.expect_error(attitude_from_directions(axes), MathError::domain_error, "a sigma of 0");
}

auto filtered(TestContext& t) -> void {
    // A body that turns steadily, gyroscopes with a constant bias, and exact stars in turn: the bias is found.
    const Vec3 rate{0.01, -0.02, 0.015};
    const Vec3 bias{1e-3, -2e-3, 5e-4};
    const std::array<Vec3, 3> stars{Vec3{1, 0, 0}, Vec3{0, 0.6, 0.8}, Vec3{-0.5, 0.5, 0.7}};
    Attitude truth = turn({0, 1, 1}, 0.3);
    Covariance6 start{};
    for (std::size_t i = 0; i < 6; ++i) {
        start[i][i] = i < 3 ? 1e-2 : 1e-4;
    }
    t.with(AttitudeFilter::make(turn({0, 1, 1}, 0.35), {}, start, {.angle_walk = 1e-6, .bias_walk = 1e-8}), "filter", [&](AttitudeFilter f) {
        bool taken = true;
        for (std::size_t k = 0; k < 300; ++k) {
            truth = truth.turned(rate);
            const Vec3 star = stars.at(k % 3);
            taken = taken && f.turn({rate[0] + bias[0], rate[1] + bias[1], rate[2] + bias[2]}, 1.0).has_value() &&
                    f.observe({.body = truth.to_body(star), .reference = star, .sigma = 1e-4}).has_value();
        }
        t.expect(taken, "300 steps");
        t.expect(difference(f.attitude(), truth) < 1e-5 && near(f.bias(), bias, 1e-6), std::format("off by {} and the bias {} {} {}", difference(f.attitude(), truth), f.bias()[0], f.bias()[1], f.bias()[2]));
        const Covariance6 before = f.covariance();
        t.expect(before[0][0] < 1e-8 && before[3][3] < 1e-10, "what the filter knows");
        t.expect_error(f.observe({.body = {0, 0, 0}, .reference = {1, 0, 0}, .sigma = 1.0}), MathError::domain_error, "no direction");
        t.expect_error(f.turn({kNan, 0, 0}, 1.0), MathError::domain_error, "no rate");
        t.expect_error(f.turn(rate, 0.0), MathError::domain_error, "no time");
        t.expect(f.covariance() == before, "a refusal changes nothing");
        t.expect(AttitudeFilter::make(f.attitude(), f.bias(), before, {}).has_value(), "the covariance stays symmetric");
    });
    start[0][1] = 1e-3;
    t.expect_error(AttitudeFilter::make(truth, {}, start, {}), MathError::domain_error, "a covariance that is not symmetric");
    t.expect_error(AttitudeFilter::make(truth, {}, Covariance6{}, {.angle_walk = -1.0}), MathError::domain_error, "a negative noise");
}

auto one_update(TestContext& t) -> void {
    // One direction along z, seen turned by 0.001 about x: with a variance of 1e-6 before and 1e-6 of the sight, half of
    // it is believed. The rotation about z stays unknown.
    Covariance6 start{};
    for (std::size_t i = 0; i < 6; ++i) {
        start[i][i] = 1e-6;
    }
    const Attitude straight = turn({1, 0, 0}, 0.0);
    t.with(AttitudeFilter::make(straight, {}, start, {}), "filter", [&](AttitudeFilter f) {
        // The body turned by +0.001 about x sees z at (0, sin, cos).
        t.expect_that(f.observe({.body = {0, std::sin(1e-3), std::cos(1e-3)}, .reference = {0, 0, 1}, .sigma = 1e-3}), [](double s) { return std::abs(s - 0.5) < 1e-6; }, "the squared error over the variance");
        t.expect(near(straight.rotation_to(f.attitude()), {0.5e-3, 0, 0}, 1e-9), "half way");
        t.expect(std::abs(f.covariance()[0][0] - 0.5e-6) < 1e-15 && std::abs(f.covariance()[1][1] - 0.5e-6) < 1e-15 && std::abs(f.covariance()[2][2] - 1e-6) < 1e-15, "the variances");
        // Without noise, over 2 time units at rest: the bias adds 4 of its variances.
        t.expect(f.turn({0, 0, 0}, 2.0).has_value() && std::abs(f.covariance()[2][2] - 5e-6) < 1e-15 && std::abs(f.covariance()[2][5] + 2e-6) < 1e-15, "after a time");
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.attitude")
        .test("the rotation between two attitudes", rotations)
        .test("two directions", two_directions)
        .test("many directions", many_directions)
        .test("a filter finds the bias of the gyroscopes", filtered)
        .test("one step of the filter by hand", one_update)
        .run();
}
