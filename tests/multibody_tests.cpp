// Tests for nimblecas.multibody. Each expected value is a closed form, stated beside it.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.quaternion;
import nimblecas.special;
import nimblecas.simulation;
import nimblecas.multibody;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::sim;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto run(TestContext& t, const Mechanism& m, double end, std::size_t samples = 101) -> Motion {
    const auto r = simulate_mechanism(m, end, {.samples = samples});
    t.expect(r.has_value(), r ? "" : r.error().message);
    return r ? *r : Motion{};
}

auto diagonal(double a, double b, double c) -> RotationMatrix {
    return {{{a, 0, 0}, {0, b, 0}, {0, 0, c}}};
}

auto spread(const std::vector<double>& energy, const std::vector<double>& work) -> double {
    double out = 0.0;
    auto w = work.begin();
    for (const double e : energy) {
        out = std::max(out, std::abs(e - energy.front() - *w++));
    }
    return out;
}

// The quaternion of a turn by `angle` about the y axis.
auto about_y(double angle) -> std::array<double, 4> {
    return {std::cos(angle / 2), 0, std::sin(angle / 2), 0};
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.multibody")
        .test("torque-free symmetric top",
              [](TestContext& t) {
                  // I = diag(2, 2, 3): w3 stays, (w1, w2) turns at (I3 - I1) / I1 w3 = w3 / 2.
                  const Mechanism m{.bodies = {{.name = "top", .inertia = diagonal(2, 2, 3),
                                                .angular_velocity = {0.4, 0, 5}}},
                                    .joints = {}, .loads = {}, .gravity = {0, 0, 0}};
                  const auto r = run(t, m, 4, 9);
                  if (r.states.empty()) {
                      return;
                  }
                  const auto& last = r.states.back().front();
                  t.expect(std::abs(last.angular_velocity[0] - 0.4 * std::cos(2.5 * 4)) < 1e-8 &&
                               std::abs(last.angular_velocity[1] - 0.4 * std::sin(2.5 * 4)) < 1e-8 &&
                               std::abs(last.angular_velocity[2] - 5) < 1e-9,
                           "precession");
                  // The angular momentum keeps its direction in the world.
                  const auto first = angular_momentum(m, r.states.front());
                  const auto end = angular_momentum(m, r.states.back());
                  t.expect(first && end && std::abs((*first)[0] - (*end)[0]) < 1e-8 &&
                               std::abs((*first)[1] - (*end)[1]) < 1e-8 &&
                               std::abs((*first)[2] - (*end)[2]) < 1e-8,
                           "momentum");
                  t.expect(spread(r.energy, r.work) < 1e-9, "energy");
              })
        .test("the intermediate axis",
              [](TestContext& t) {
                  // I = diag(1, 2, 3). Near a spin w about the second axis the small components
                  // grow as exp(s t), s = w sqrt((I2 - I1) (I3 - I2) / (I1 I3)) = w / sqrt 3;
                  // about the first or third they stay small.
                  const auto spin = [&](Vector3 w, double end) {
                      const Mechanism m{.bodies = {{.name = "b", .inertia = diagonal(1, 2, 3),
                                                    .angular_velocity = w}},
                                        .joints = {}, .loads = {}, .gravity = {0, 0, 0}};
                      return run(t, m, end, 201);
                  };
                  const double e = 1e-7;
                  const auto middle = spin({e, 3, 0}, 6);
                  if (middle.states.empty()) {
                      return;
                  }
                  const double s = 3 / std::sqrt(3.0);
                  const double w1 = middle.states.back().front().angular_velocity[0];
                  // w1 = e cosh(s t) while small.
                  t.expect(std::abs(w1 / (e * std::cosh(s * 6)) - 1) < 1e-3,
                           std::format("growth {}", w1 / (e * std::cosh(s * 6))));
                  for (const Vector3& w : {Vector3{3, 0.001, 0}, Vector3{0, 0.001, 3}}) {
                      const auto stable = spin(w, 20);
                      t.expect(std::ranges::all_of(stable.states,
                                                   [](const std::vector<BodyState>& at) {
                                                       return std::abs(
                                                                  at.front().angular_velocity[1]) <
                                                              0.0025;
                                                   }),
                               "stable");
                  }
              })
        .test("heavy symmetric top",
              [](TestContext& t) {
                  // A top on a fixed point, the axis the body z: with u = cos of the tilt,
                  // u'^2 = (a - b u) (1 - u^2) - (p - q u)^2, b = 2 m g l / I, q = I3 w3 / I,
                  // p the vertical momentum / I. Released with no precession at tilt t0:
                  // u(t) = u1 + (u2 - u1) sn^2(k t + K, m), the roots u1 < u2 = cos t0 < u3.
                  const double mass = 1;
                  const double l = 0.5;
                  const double across = 0.02;  // about the centre, across the axis
                  const double axial = 0.01;
                  const double spin = 60;
                  const double tilt = 0.6;
                  const double gravity = 9.81;
                  const std::array<double, 4> q = about_y(tilt);
                  const Vector3 centre{l * std::sin(tilt), 0, l * std::cos(tilt)};
                  // At rest but for the spin, which leaves the centre still.
                  const Mechanism m{
                      .bodies = {{.name = "top", .mass = mass,
                                  .inertia = diagonal(across, across, axial), .position = centre,
                                  .orientation = q, .angular_velocity = {0, 0, spin}}},
                      .joints = {{.type = JointType::spherical, .a = world_body, .b = 0,
                                  .point_a = {0, 0, 0}, .point_b = {0, 0, -l}}},
                      .loads = {}, .gravity = {0, 0, -gravity}};
                  const double i1 = across + mass * l * l;
                  const double b = 2 * mass * gravity * l / i1;
                  const double qq = axial * spin / i1;
                  const double u0 = std::cos(tilt);
                  // Here a = b u0 and p = q u0, so the right side is
                  // (u0 - u) (b (1 - u^2) - q^2 (u0 - u)).
                  const double half = qq * qq / (2 * b);
                  const double u1 = half - std::sqrt(half * half - 2 * half * u0 + 1);
                  const double u3 = half + std::sqrt(half * half - 2 * half * u0 + 1);
                  const double m2 = (u0 - u1) / (u3 - u1);
                  const double rate = std::sqrt(b * (u3 - u1)) / 2;
                  const auto quarter = elliptic_k(m2);
                  t.expect(quarter.has_value(), "modulus");
                  if (!quarter) {
                      return;
                  }
                  const auto r = run(t, m, 1, 21);
                  if (r.states.empty()) {
                      return;
                  }
                  double worst = 0.0;
                  auto at = r.times.begin();
                  for (const auto& states : r.states) {
                      const auto sn = jacobi_elliptic(rate * *at++ + *quarter, m2);
                      const auto& s = states.front();
                      const double u = s.position[2] / l;
                      const double want = u1 + (u0 - u1) * (sn ? sn->sn * sn->sn : 0.0);
                      worst = std::max(worst, std::abs(u - want));
                  }
                  t.expect(worst < 1e-7, std::format("nutation off by {}", worst));
                  t.expect(spread(r.energy, r.work) < 1e-7 && r.drift < 1e-8 && r.redundant == 0,
                           "energy and joint");
              })
        .test("four-bar linkage",
              [](TestContext& t) {
                  // Ground pivots at (0, 0) and (d, 0) in the x-z plane, crank a, coupler b,
                  // follower c. Four revolute joints in space repeat three equations.
                  const double a = 0.4;
                  const double b = 1.0;
                  const double c = 0.8;
                  const double d = 1.0;
                  const double crank = 1.2;
                  // The end of the crank, and the joint of coupler and follower above the line.
                  const std::array<double, 2> p{a * std::cos(crank), a * std::sin(crank)};
                  const auto joint_of = [&](double x, double z) {
                      const double ex = d - x;
                      const double ez = -z;
                      const double f = std::hypot(ex, ez);
                      const double along = (b * b - c * c + f * f) / (2 * f);
                      const double up = std::sqrt(b * b - along * along);
                      return std::array<double, 2>{x + (along * ex - up * ez) / f,
                                                   z + (along * ez + up * ex) / f};
                  };
                  const auto j = joint_of(p[0], p[1]);
                  // A rod along its body x axis from (x0, z0) to (x1, z1).
                  const auto rod = [&](std::string name, double x0, double z0, double x1,
                                       double z1) {
                      const double len = std::hypot(x1 - x0, z1 - z0);
                      const double angle = std::atan2(z1 - z0, x1 - x0);
                      const double thin = len * len / 12;
                      return RigidBody{.name = std::move(name), .mass = len,
                                       .inertia = diagonal(0.001 * len, len * thin, len * thin),
                                       .position = {(x0 + x1) / 2, 0, (z0 + z1) / 2},
                                       .orientation = about_y(-angle)};
                  };
                  const auto revolute = [](std::size_t one, std::size_t two, Vector3 at_one,
                                           Vector3 at_two) {
                      return Joint{.type = JointType::revolute, .a = one, .b = two,
                                   .point_a = at_one, .point_b = at_two, .axis_a = {0, 1, 0},
                                   .axis_b = {0, 1, 0}};
                  };
                  const Mechanism m{
                      .bodies = {rod("crank", 0, 0, p[0], p[1]),
                                 rod("coupler", p[0], p[1], j[0], j[1]),
                                 rod("follower", d, 0, j[0], j[1])},
                      .joints = {revolute(world_body, 0, {0, 0, 0}, {-a / 2, 0, 0}),
                                 revolute(0, 1, {a / 2, 0, 0}, {-b / 2, 0, 0}),
                                 revolute(1, 2, {b / 2, 0, 0}, {c / 2, 0, 0}),
                                 revolute(world_body, 2, {d, 0, 0}, {-c / 2, 0, 0})},
                      .loads = {}, .gravity = {0, 0, -9.81}};
                  const auto r = run(t, m, 2, 41);
                  if (r.states.empty()) {
                      return;
                  }
                  // 4 x 5 equations, 18 coordinates, 1 freedom.
                  t.expect(r.redundant == 3, std::format("redundant {}", r.redundant));
                  double worst = 0.0;
                  double moved = 0.0;
                  for (const auto& states : r.states) {
                      // The follower's centre is where the positions of the crank put it.
                      const double x = 2 * states.at(0).position[0];
                      const double z = 2 * states.at(0).position[2];
                      const auto want = joint_of(x, z);
                      const auto& f = states.at(2).position;
                      worst = std::max({worst, std::abs(f[0] - (d + want[0]) / 2),
                                        std::abs(f[2] - want[1] / 2), std::abs(f[1])});
                      moved = std::max(moved, std::abs(x - p[0]));
                  }
                  t.expect(worst < 1e-7, std::format("closure off by {}", worst));
                  t.expect(moved > 0.1, "it moves");
                  t.expect(spread(r.energy, r.work) < 1e-7, "energy");
              })
        .test("each joint keeps its freedom",
              [](TestContext& t) {
                  // A block at rest under gravity and a force and torque: from each joint only the
                  // motion it allows. The axis is x, gravity is -z, the pull (3, 0, 0), the
                  // torque (2, 0, 0), mass 2, inertia 1: along the axis x = 3 t^2 / 4, about it
                  // the angle is t^2.
                  const auto with = [&](JointType type, Vector3 axis_b) {
                      const Mechanism m{
                          .bodies = {{.name = "b", .mass = 2}},
                          .joints = {{.type = type, .a = world_body, .b = 0, .point_a = {0, 0, 0},
                                      .point_b = {0, 0, 0}, .axis_a = {1, 0, 0},
                                      .axis_b = axis_b}},
                          .loads = {{.body = 0,
                                     .wrench = [](double, std::span<const BodyState>) {
                                         return Wrench{.force = {3, 0, 0}, .torque = {2, 0, 0}};
                                     }}},
                          .gravity = {0, 0, -9.81}};
                      return run(t, m, 1, 3);
                  };
                  const auto moved = [](const Motion& r, double along, double angle) {
                      if (r.states.empty()) {
                          return false;
                      }
                      const auto& s = r.states.back().front();
                      return std::abs(s.position[0] - along) < 1e-8 &&
                             std::abs(s.position[2]) < 1e-8 &&
                             std::abs(s.orientation[0] - std::cos(angle / 2)) < 1e-8 &&
                             std::abs(s.orientation[1] - std::sin(angle / 2)) < 1e-8;
                  };
                  t.expect(moved(with(JointType::revolute, {1, 0, 0}), 0, 1), "revolute");
                  t.expect(moved(with(JointType::prismatic, {1, 0, 0}), 0.75, 0), "prismatic");
                  t.expect(moved(with(JointType::cylindrical, {1, 0, 0}), 0.75, 1), "cylindrical");
                  t.expect(moved(with(JointType::fixed, {1, 0, 0}), 0, 0), "fixed");
                  // The universal joint of x and y lets the turn about x happen.
                  t.expect(moved(with(JointType::universal, {0, 1, 0}), 0, 1), "universal");
                  t.expect(moved(with(JointType::spherical, {1, 0, 0}), 0, 1), "spherical");
                  const auto loaded = with(JointType::prismatic, {1, 0, 0});
                  t.expect(spread(loaded.energy, loaded.work) < 1e-8, "work of the loads");
              })
        .test("forces in the body frame and refusals",
              [](TestContext& t) {
                  // A thrust along the body x of a body turning at 1 rad/s about z:
                  // v = (sin t, 1 - cos t).
                  const Mechanism m{
                      .bodies = {{.name = "r", .angular_velocity = {0, 0, 1}}},
                      .joints = {},
                      .loads = {{.body = 0,
                                 .wrench = [](double, std::span<const BodyState>) {
                                     return Wrench{.force = {1, 0, 0}, .body_frame = true};
                                 }}},
                      .gravity = {0, 0, 0}};
                  const auto r = run(t, m, 2, 3);
                  t.expect(!r.states.empty() &&
                               std::abs(r.states.back()[0].velocity[0] - std::sin(2.0)) < 1e-8 &&
                               std::abs(r.states.back()[0].velocity[1] - (1 - std::cos(2.0))) < 1e-8,
                           "thrust");
                  auto bad = m;
                  bad.bodies[0].mass = 0;
                  t.expect(!simulate_mechanism(bad, 1).has_value(), "mass");
                  auto apart = m;
                  apart.joints = {{.type = JointType::spherical, .a = world_body, .b = 0,
                                   .point_a = {1, 0, 0}}};
                  t.expect(!simulate_mechanism(apart, 1).has_value(), "apart");
              })
        .test("bouncing with restitution",
              [](TestContext& t) {
                  // From height 1 with e = 1/2: first impact at t1 = sqrt(2 / g) with speed g t1,
                  // and each later flight lasts 2 e^k t1.
                  const double g = 9.81;
                  const double t1 = std::sqrt(2 / g);
                  Mechanism m{.bodies = {{.name = "ball", .position = {0, 0, 1}}}};
                  m.contacts = {{.body = 0, .restitution = 0.5}};
                  const auto r = run(t, m, 2.2 * t1, 3);
                  t.expect(r.impacts.size() == 2, "two impacts by 2.2 t1");
                  double when = t1;
                  double speed = g * t1;
                  for (const auto& impact : r.impacts) {
                      t.expect(std::abs(impact.time - when) < 1e-8 &&
                                   std::abs(impact.impulse - 1.5 * speed) < 1e-7,
                               std::format("impact {} {}", impact.time, impact.impulse));
                      speed *= 0.5;
                      when += 2 * speed / g;
                  }
                  // The impacts pile up at 3 t1.
                  t.expect(spread(r.energy, r.work) < 1e-7, "energy");
              })
        .test("an impact with friction",
              [](TestContext& t) {
                  // A centred point, down at 2 and along at vx, e = 1/2, mu = 1/4: the normal
                  // impulse is 3, so friction takes at most 3/4 off vx, and stops it if smaller.
                  for (const double vx : {5.0, 0.5}) {
                      Mechanism m{.bodies = {{.name = "p", .position = {0, 0, 1},
                                              .velocity = {vx, 0, -2}}},
                                  .gravity = {0, 0, 0}};
                      m.contacts = {{.body = 0, .restitution = 0.5, .friction = 0.25}};
                      const auto r = run(t, m, 1, 2);
                      if (r.states.empty()) {
                          return;
                      }
                      const auto& v = r.states.back().front().velocity;
                      t.expect(std::abs(v[0] - std::max(vx - 0.75, 0.0)) < 1e-9 &&
                                   std::abs(v[2] - 1) < 1e-9,
                               std::format("{} {}", v[0], v[2]));
                  }
              })
        .test("a rod striking with one end",
              [](TestContext& t) {
                  // m = 1, length 2, I = 1/3, at 0.3 rad to the plane, falling at 1: the lever is
                  // d = cos 0.3 and the impulse (1 + e) / (1 / m + d^2 / I).
                  Mechanism m{.bodies = {{.name = "rod", .inertia = diagonal(0.01, 1.0 / 3, 1.0 / 3),
                                          .position = {0, 0, 1}, .velocity = {0, 0, -1},
                                          .orientation = about_y(0.3)}},
                              .gravity = {0, 0, 0}};
                  m.contacts = {{.body = 0, .point = {1, 0, 0}}};
                  const auto r = run(t, m, 1, 2);
                  const double d = std::cos(0.3);
                  const double j = 2 / (1 + 3 * d * d);
                  t.expect(r.impacts.size() == 1 && std::abs(r.impacts.front().impulse - j) < 1e-8,
                           "impulse");
                  if (!r.states.empty()) {
                      t.expect(std::abs(r.states.back().front().velocity[2] - (j - 1)) < 1e-8,
                               "speed");
                  }
                  t.expect(spread(r.energy, std::vector<double>(r.energy.size(), 0.0)) < 1e-8,
                           "elastic");
              })
        .test("ends of a joint's travel",
              [](TestContext& t) {
                  // Turning at 2 between -1 and 1 with e = 1/2: at 1 when t = 1/2, back at 1 to
                  // reach -1 when t = 5/2, then on at 1/2, so -3/4 at t = 3. A slider the same.
                  for (const JointType type : {JointType::revolute, JointType::prismatic}) {
                      const bool turning = type == JointType::revolute;
                      Mechanism m{.bodies = {{.name = "b"}}, .gravity = {0, 0, 0}};
                      (turning ? m.bodies.front().angular_velocity
                               : m.bodies.front().velocity) = {0, 0, 2};
                      m.joints = {{.type = type, .b = 0}};
                      m.limits = {{.joint = 0, .lower = -1, .upper = 1, .restitution = 0.5}};
                      const auto r = run(t, m, 3, 2);
                      if (r.states.empty()) {
                          return;
                      }
                      const auto& last = r.states.back().front();
                      const double at = turning ? 2 * std::atan2(last.orientation[3],
                                                                 last.orientation[0])
                                                : last.position[2];
                      t.expect(std::abs(at + 0.75) < 1e-7 && r.impacts.size() == 2,
                               std::format("{} {}", at, r.impacts.size()));
                  }
              })
        .test("friction in a joint",
              [](TestContext& t) {
                  // A unit mass on a slider at 2: with coulomb 1 it is at 3/2 after 1; with
                  // viscous 1 its speed is 2 / e.
                  Mechanism m{.bodies = {{.name = "b", .velocity = {0, 0, 2}}},
                              .joints = {{.type = JointType::prismatic, .b = 0}},
                              .gravity = {0, 0, 0}};
                  m.frictions = {{.joint = 0, .coulomb = 1, .slip = 1e-4}};
                  const auto dry = run(t, m, 1, 2);
                  m.frictions = {{.joint = 0, .viscous = 1}};
                  const auto wet = run(t, m, 1, 2);
                  if (dry.states.empty() || wet.states.empty()) {
                      return;
                  }
                  t.expect(std::abs(dry.states.back().front().position[2] - 1.5) < 1e-6, "coulomb");
                  t.expect(std::abs(wet.states.back().front().velocity[2] - 2 / std::numbers::e) <
                               1e-8,
                           "viscous");
                  t.expect(spread(dry.energy, dry.work) < 1e-7 && spread(wet.energy, wet.work) < 1e-7,
                           "energy");
              })
        .test("flexible connections",
              [](TestContext& t) {
                  // x'' = -4 x: x = cos 2t. About z with inertia 1 and torsional stiffness 9 from
                  // speed 0.3: the angle is 0.1 sin 3t.
                  Mechanism m{.bodies = {{.name = "b", .position = {1, 0, 0},
                                          .angular_velocity = {0, 0, 0.3}}},
                              .gravity = {0, 0, 0}};
                  m.bushings = {{.b = 0, .stiffness = 4, .torsional_stiffness = 9}};
                  const auto r = run(t, m, 2, 2);
                  if (r.states.empty()) {
                      return;
                  }
                  const auto& last = r.states.back().front();
                  t.expect(std::abs(last.position[0] - std::cos(4.0)) < 1e-8, "spring");
                  t.expect(std::abs(2 * std::atan2(last.orientation[3], last.orientation[0]) -
                                    0.1 * std::sin(6.0)) < 1e-8,
                           "torsion");
                  t.expect(spread(r.energy, r.work) < 1e-8, "energy");
                  // Two free bodies joined by a damped bushing keep their momenta.
                  Mechanism two{.bodies = {{.name = "a", .velocity = {0, 1, 0},
                                            .angular_velocity = {1, 0, 0}},
                                           {.name = "b", .position = {2, 0, 0},
                                            .angular_velocity = {0, 0, 2}}},
                                .gravity = {0, 0, 0}};
                  two.bushings = {{.a = 0, .b = 1, .point_a = {1, 0, 0}, .point_b = {-0.5, 0, 0},
                                   .stiffness = 3, .damping = 0.7, .torsional_stiffness = 1,
                                   .torsional_damping = 0.2}};
                  const auto s = run(t, two, 3, 4);
                  if (s.states.empty()) {
                      return;
                  }
                  const auto before = angular_momentum(two, s.states.front());
                  const auto after = angular_momentum(two, s.states.back());
                  t.expect(before && after, "momenta");
                  if (before && after) {
                      auto one = before->begin();
                      for (const double v : *after) {
                          t.expect(std::abs(v - *one++) < 1e-7, "angular momentum");
                      }
                  }
                  t.expect(spread(s.energy, s.work) < 1e-7, "energy with damping");
              })
        .test("coming to rest and resting",
              [](TestContext& t) {
                  // Dropped from 1 with e = 1/2, the bounces end in finite time and the ball lies.
                  Mechanism m{.bodies = {{.name = "ball", .position = {0, 0, 1}}}};
                  m.contacts = {{.body = 0, .restitution = 0.5}};
                  const auto r = run(t, m, 3, 4);
                  if (r.states.empty()) {
                      return;
                  }
                  const auto& end = r.states.back().front();
                  t.expect(std::abs(end.position[2]) < 1e-8 && std::abs(end.velocity[2]) < 1e-8,
                           std::format("lies {} {}", end.position[2], end.velocity[2]));
                  t.expect(spread(r.energy, r.work) < 1e-6, "energy");
                  // Lying from the start, lifted by 2 t from below a weight of 9.81: it leaves at
                  // T = 9.81 / 2 and is then at (t - T)^3 / 3.
                  Mechanism lifted{.bodies = {{.name = "b"}}};
                  lifted.contacts = {{.body = 0}};
                  lifted.loads = {{.body = 0, .wrench = [](double at, std::span<const BodyState>) {
                                       return Wrench{.force = {0, 0, 2 * at}};
                                   }}};
                  const auto up = run(t, lifted, 7, 2);
                  if (!up.states.empty()) {
                      const double after = 7 - 9.81 / 2;
                      t.expect(std::abs(up.states.back().front().position[2] -
                                        after * after * after / 3) < 1e-6,
                               std::format("lift off {}", up.states.back().front().position[2]));
                  }
                  // At the lower end of a slider under gravity it stays.
                  Mechanism slider{.bodies = {{.name = "b", .position = {0, 0, 1}}},
                                   .joints = {{.type = JointType::prismatic, .b = 0,
                                               .point_a = {0, 0, 1}}}};
                  slider.limits = {{.joint = 0, .lower = -0.5, .upper = 1, .restitution = 0.2}};
                  const auto s = run(t, slider, 3, 2);
                  if (!s.states.empty()) {
                      t.expect(std::abs(s.states.back().front().position[2] - 0.5) < 1e-8,
                               "at the end of its travel");
                  }
              })
        .test("sticking and sliding",
              [](TestContext& t) {
                  // A box on four corners with mu = 1/2 under gravity tilted by the angle a: it
                  // holds for tan a < 1/2, else it moves with g (sin a - cos a / 2).
                  const auto box = [](double angle, double speed) {
                      Mechanism m{.bodies = {{.name = "box",
                                              .inertia = diagonal(1, 1, 1),
                                              .position = {0, 0, 0.2},
                                              .velocity = {speed, 0, 0}}},
                                  .gravity = {9.81 * std::sin(angle), 0,
                                              -9.81 * std::cos(angle)}};
                      for (const double x : {-1.0, 1.0}) {
                          for (const double y : {-1.0, 1.0}) {
                              m.contacts.push_back(
                                  {.body = 0, .point = {x, y, -0.2}, .friction = 0.5});
                          }
                      }
                      return m;
                  };
                  const auto held = run(t, box(0.4, 0), 2, 2);
                  const auto down = run(t, box(0.6, 0), 2, 2);
                  // On level ground from speed 3: it stops at 3 / (g / 2), after 9 / g.
                  const auto stops = run(t, box(0, 3), 2, 2);
                  if (held.states.empty() || down.states.empty() || stops.states.empty()) {
                      return;
                  }
                  t.expect(std::abs(held.states.back().front().position[0]) < 1e-9, "holds");
                  const double a = 9.81 * (std::sin(0.6) - 0.5 * std::cos(0.6));
                  t.expect(std::abs(down.states.back().front().position[0] - 2 * a) < 1e-6,
                           std::format("slides {}", down.states.back().front().position[0]));
                  const auto& last = stops.states.back().front();
                  t.expect(std::abs(last.position[0] - 9 / 9.81) < 1e-6 &&
                               std::abs(last.velocity[0]) < 1e-9,
                           std::format("stops {} {}", last.position[0], last.velocity[0]));
                  t.expect(spread(stops.energy, stops.work) < 1e-6, "energy");
                  // Thrown up a slope that only just holds it: it stops and stays.
                  auto barely = box(0.5070309047132814, -1.6650626544814098);
                  for (auto& c : barely.contacts) {
                      c.friction = 0.5585612451191865;
                  }
                  const auto up = run(t, barely, 0.9, 2);
                  if (!up.states.empty()) {
                      t.expect(std::abs(up.states.back().front().velocity[0]) < 1e-8, "stays");
                  }
                  // Up a slope that does not hold it: it stops and comes back down.
                  auto back_down = box(0.1417896614676121, -1.2710095905843684);
                  for (auto& c : back_down.contacts) {
                      c.friction = 0.13486402688918397;
                  }
                  const auto turn = run(t, back_down, 1.5, 2);
                  if (!turn.states.empty()) {
                      const double g = 9.81 * std::sin(0.1417896614676121);
                      const double f = 0.13486402688918397 * 9.81 * std::cos(0.1417896614676121);
                      const double stop = 1.2710095905843684 / (g + f);
                      const double left = 1.5 - stop;
                      const double want = -0.5 * 1.2710095905843684 * stop +
                                          0.5 * (g - f) * left * left;
                      t.expect(std::abs(turn.states.back().front().position[0] - want) < 1e-6,
                               std::format("back {} {}", turn.states.back().front().position[0],
                                           want));
                  }
              })
        .test("a stop on a slope that all but holds",
              [](TestContext& t) {
                  // Boxes thrown up slopes whose friction all but holds them, or all but does
                  // not: {angle, mu, speed, mass, half width, height, end}. The point mass:
                  // up at g (sin + mu cos), then down at g (sin - mu cos) if that is positive.
                  const std::array<std::array<double, 7>, 4> cases{{
                      {0.16689533571265014, 0.4833382507558167, -1.0371437146439786,
                       2.440757165006442, 0.5823509525096116, 0.04002413249913578,
                       0.48558043880658647},
                      {0.09115655499899157, 0.09063554593322898, -0.2682484277734636,
                       1.8043532968239138, 1.2128497224922585, 0.025993080037833016,
                       0.8105205417643544},
                      {0.1417896614676121, 0.13486402688918397, -1.2710095905843684,
                       0.48410517291785743, 1.0501726246191105, 0.22903567252293622,
                       0.9},
                      // Down a slope that holds it: it stops and stays.
                      {0.4344977086134169, 0.8123859288449053, 1.5791175067150434,
                       2.1878100342981255, 1.1409513753033074, 0.08262956710991098,
                       0.6280296483047707},
                  }};
                  for (const auto& [angle, mu, speed, mass, wide, high, end] : cases) {
                      Mechanism m{.bodies = {{.name = "box", .mass = mass, .position = {0, 0, high},
                                              .velocity = {speed, 0, 0}}},
                                  .gravity = {9.81 * std::sin(angle), 0, -9.81 * std::cos(angle)}};
                      for (const double x : {-wide, wide}) {
                          for (const double y : {-wide, wide}) {
                              m.contacts.push_back(
                                  {.body = 0, .point = {x, y, -high}, .friction = mu});
                          }
                      }
                      const auto r = run(t, m, end, 2);
                      if (r.states.empty()) {
                          continue;
                      }
                      const double down = 9.81 * std::sin(angle);
                      const double drag = mu * 9.81 * std::cos(angle);
                      // Thrown down a slope that holds, friction alone brakes it.
                      const double brake = speed < 0.0 ? down + drag : down - drag;
                      const double stop = std::min(end, -speed / brake);
                      const double left = end - stop;
                      const double want = speed * stop + 0.5 * brake * stop * stop +
                                          0.5 * std::max(0.0, down - drag) * left * left;
                      const double got = r.states.back().front().position[0];
                      t.expect(std::abs(got - want) < 3e-5, std::format("{} {}", got, want));
                  }
              })
        .test("stiction",
              [](TestContext& t) {
                  // A slider with coulomb 1 pushed by t: it starts at t = 1 and is then at
                  // (t - 1)^3 / 6. One thrown at 2 stops after 2, at 2, and stays.
                  Mechanism m{.bodies = {{.name = "b"}},
                              .joints = {{.type = JointType::prismatic, .b = 0}},
                              .gravity = {0, 0, 0}};
                  m.frictions = {{.joint = 0, .coulomb = 1, .slip = 0}};
                  m.loads = {{.body = 0, .wrench = [](double at, std::span<const BodyState>) {
                                  return Wrench{.force = {0, 0, at}};
                              }}};
                  const auto pushed = run(t, m, 3, 2);
                  m.loads.clear();
                  m.bodies.front().velocity = {0, 0, 2};
                  const auto thrown = run(t, m, 5, 2);
                  if (pushed.states.empty() || thrown.states.empty()) {
                      return;
                  }
                  t.expect(std::abs(pushed.states.back().front().position[2] - 8.0 / 6) < 1e-6,
                           std::format("breaks away {}", pushed.states.back().front().position[2]));
                  t.expect(std::abs(thrown.states.back().front().position[2] - 2) < 1e-6 &&
                               std::abs(thrown.states.back().front().velocity[2]) < 1e-9,
                           std::format("sticks {}", thrown.states.back().front().position[2]));
                  t.expect(spread(thrown.energy, thrown.work) < 1e-6, "energy");
              })
        .test("what is not modelled is refused",
              [](TestContext& t) {
                  const auto code = [](const Mechanism& m, const MotionOptions& options = {}) {
                      const auto r = simulate_mechanism(m, 10, options);
                      return r ? std::optional<MathError>{} : std::optional{r.error().code};
                  };
                  Mechanism m{.bodies = {{.name = "ball", .position = {0, 0, 1}}}};
                  m.contacts = {{.body = 0, .restitution = 0.3}};
                  t.expect(code(m, {.max_impacts = 2}) == MathError::not_converged, "many");
                  Mechanism below = m;
                  below.contacts.front().offset = 2;
                  t.expect(code(below) == MathError::domain_error, "below the plane");
                  Mechanism dead = m;
                  dead.contacts.front().restitution = 0;
                  t.expect(code(dead) == MathError::domain_error, "no restitution");
                  // Kane's paradox: for some throws of a tilted rod with friction, Newton's
                  // restitution gives back more energy than there was. Those are refused, and no
                  // answer that is given has gained.
                  std::size_t refused = 0;
                  for (const double tilt : {0.2, 0.5, 0.8, 1.1, 1.4, 1.7, 2.0, 2.3, 2.6, 2.9}) {
                      for (const double along : {-6.0, -2.0, -0.5, 0.5, 2.0, 6.0}) {
                          Mechanism rod{.bodies = {{.name = "rod",
                                                    .inertia = diagonal(0.01, 0.05, 0.05),
                                                    .position = {0, 0, 2},
                                                    .velocity = {along, 0, -4},
                                                    .orientation = about_y(tilt),
                                                    .angular_velocity = {0, 3, 0}}},
                                        .gravity = {0, 0, 0}};
                          rod.contacts = {{.body = 0, .point = {1, 0, 0}, .friction = 1.0}};
                          const auto r = simulate_mechanism(rod, 0.6, {.samples = 2});
                          if (!r) {
                              refused += r.error().code == MathError::not_implemented ? 1U : 0U;
                          } else {
                              t.expect(r->energy.back() <= r->energy.front() * (1 + 1e-7),
                                       std::format("gained at {} {}", tilt, along));
                          }
                      }
                  }
                  t.expect(refused > 0, "the paradox");
                  Mechanism loose{.bodies = {{.name = "b"}}};
                  loose.limits = {{.joint = 0}};
                  t.expect(code(loose) == MathError::domain_error, "limit without a joint");
              })
        .run();
}
