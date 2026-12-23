// Tests for nimblecas.regularisation. Known answers: the universal-variable propagation of
// nimblecas.astrodynamics, the closed form of a radial fall, and the perturbed states from scipy
// 1.16 DOP853 (rtol 3e-14).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.astrodynamics;
import nimblecas.regularisation;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::astro;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto gap(const State& a, const State& b) -> double {
    return std::hypot(a.r[0] - b.r[0], a.r[1] - b.r[1], a.r[2] - b.r[2]) +
           std::hypot(a.v[0] - b.v[0], a.v[1] - b.v[1], a.v[2] - b.v[2]);
}
auto matches(const Result<RegularisedResult>& r, const State& expected, double tolerance) -> bool {
    return r && gap(r->state, expected) <= tolerance;
}

const State kStart{{1.0, 0.2, 0.1}, {-0.1, 1.1, 0.3}};

auto coordinates(TestContext& t) -> void {
    for (const double x : {0.7, -0.7}) {
        const State s{{x, -0.4, 0.3}, {0.2, 0.5, -0.6}};
        const auto back = ks_from_state(s).and_then(ks_to_state);
        t.expect(back && gap(*back, s) <= 1e-14, "KS round trip");
    }
    // x + i y = (u1 + i u2)^2.
    const auto lc = levi_civita_from_state({{0.0, 2.0, 0.0}, {1.0, 0.0, 0.0}});
    t.expect(lc && std::abs(lc->u[0] - 1.0) <= 1e-15 && std::abs(lc->u[1] - 1.0) <= 1e-15, "square root");
    const auto back = lc.and_then(levi_civita_to_state);
    t.expect(back && std::abs(back->r[1] - 2.0) <= 1e-15 && std::abs(back->v[0] - 1.0) <= 1e-15, "LC back");
    t.expect(!levi_civita_from_state(kStart) && !ks_from_state({}), "refused");
}

auto unperturbed(TestContext& t) -> void {
    for (const double time : {5.0, -3.0, 40.0}) {
        const auto exact = propagate(kStart, time, 1.0);
        t.expect(exact && matches(propagate_ks(kStart, time, 1.0), *exact, 1e-9), "KS");
        for (const double alpha : {0.0, 1.0, 1.5, 2.0}) {
            t.expect(exact && matches(propagate_sundman(kStart, time, 1.0, alpha), *exact, 1e-8), "Sundman");
        }
    }
    const State fast{{1.0, 0.0, 0.0}, {0.3, 2.0, 0.1}};
    const auto exact = propagate(fast, 4.0, 1.0);
    t.expect(exact && matches(propagate_ks(fast, 4.0, 1.0), *exact, 1e-9), "hyperbola");
}

auto collision(TestContext& t) -> void {
    // Released at rest at distance 2 about mu = 1: the fall takes pi/2 sqrt(2^3 / 2) = pi, and the
    // regularised body comes back the way it went.
    const State rest{{2.0, 0.0, 0.0}, {}};
    const auto twice = propagate_ks(rest, 2.0 * std::numbers::pi, 1.0);
    t.expect(matches(twice, rest, 1e-9), "through the centre and back");
    // Halfway down in eccentric angle: r = 1 at t = (pi/2 + 1), inward speed 1.
    const auto mid = propagate_ks(rest, 0.5 * std::numbers::pi + 1.0, 1.0);
    t.expect(matches(mid, {{1.0, 0.0, 0.0}, {-1.0, 0.0, 0.0}}, 1e-10), "radial fall");
}

auto close_passage(TestContext& t) -> void {
    // The clock resolves the shortest times.
    for (const double time : {1e-14, -1e-12, 1e-9}) {
        const auto one = propagate_ks(kStart, time, 1.0);
        const auto two = propagate_sundman(kStart, time, 1.0, 1.0);
        const auto exact = propagate(kStart, time, 1.0);
        t.expect(exact && matches(one, *exact, 1e-14) && matches(two, *exact, 1e-14), std::format("time {}", time));
    }
    // Released with hardly any angular momentum: the passage is too close for Cartesian variables.
    const State s{{-0.8737246295132144, -2.3764071303966796, 1.4637596757636755},
                  {4.921824787908294e-09, 1.0229094278785724e-08, 1.84105756120584e-09}};
    const State after{{-0.7426811134013241, -2.0199873357280156, 1.244221127309399}, {}};
    const auto ks = propagate_ks(s, 8.441365793958127, 1.0);
    t.expect(ks && std::hypot(ks->state.r[0] - after.r[0], ks->state.r[1] - after.r[1], ks->state.r[2] - after.r[2]) < 1e-7,
             "KS");
    for (const double alpha : {1.0, 1.5, 2.0}) {
        const auto r = propagate_sundman(s, 8.441365793958127, 1.0, alpha);
        t.expect(!r || std::hypot(r->state.r[0] - after.r[0], r->state.r[1] - after.r[1]) < 1e-5,
                 std::format("Sundman, alpha {}", alpha));
    }
}

// The same motion in units in which the distances are 2^-70 or 2^60 and the times 2^50 or 2^-40.
auto units(TestContext& t) -> void {
    const auto push = [](double, const State&) -> Result<Vec3> { return Vec3{0.01, -0.02, 0.015}; };
    const auto ks = propagate_ks(kStart, 5.0, 1.0, push);
    const auto sundman = propagate_sundman(kStart, 5.0, 1.0, 1.5, push);
    for (const auto& [length, time] : {std::pair{0x1p-70, 0x1p50}, std::pair{0x1p60, 0x1p-40}, std::pair{1.0, 0x1p-58}}) {
        const auto scale = [](const State& s, double a, double b) {
            return State{{s.r[0] * a, s.r[1] * a, s.r[2] * a}, {s.v[0] * b, s.v[1] * b, s.v[2] * b}};
        };
        const double unit = length / time / time;
        const auto force = [unit](double, const State&) -> Result<Vec3> {
            return Vec3{0.01 * unit, -0.02 * unit, 0.015 * unit};
        };
        const State start = scale(kStart, length, length / time);
        const double mu = length * unit * length;
        for (const auto& [here, there] : {std::pair{ks, propagate_ks(start, 5.0 * time, mu, force)},
                                          std::pair{sundman, propagate_sundman(start, 5.0 * time, mu, 1.5, force)}}) {
            t.expect(here && there && gap(scale(there->state, 1.0 / length, time / length), here->state) < 1e-10,
                     std::format("unit {}", length));
        }
    }
}

auto perturbed(TestContext& t) -> void {
    const Acceleration push = [](double, const State&) -> Result<Vec3> { return Vec3{0.01, -0.02, 0.015}; };
    const State after{{-1.6867257709947516, 0.5359530009792297, 0.22883619533141691},
                      {-0.13036085299252814, -0.616678474780946, -0.13538929659155927}};
    const State before{{-1.0639090461209302, -1.2708209380621893, -0.3377268006403208},
                       {0.7134242060057068, -0.18253418224398665, -0.05252410007523115}};
    t.expect(matches(propagate_ks(kStart, 5.0, 1.0, push), after, 1e-9), "KS forwards");
    t.expect(matches(propagate_ks(kStart, -3.0, 1.0, push), before, 1e-9), "KS backwards");
    t.expect(matches(propagate_sundman(kStart, 5.0, 1.0, 1.0, push), after, 1e-9), "Sundman forwards");
    const Acceleration broken = [](double, const State&) -> Result<Vec3> {
        return make_error<Vec3>(MathError::inexact);
    };
    t.expect(propagate_ks(kStart, 1.0, 1.0, broken).error_or(MathError::domain_error) == MathError::inexact,
             "the caller's error");
    t.expect(propagate_ks(kStart, 1e9, 1.0).error_or(MathError::domain_error) == MathError::not_converged,
             "out of steps");
    t.expect(!propagate_sundman(kStart, 1.0, 1.0, 3.0) && !propagate_ks(kStart, 1.0, -1.0), "bad input");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.regularisation")
        .test("coordinates", coordinates)
        .test("unperturbed", unperturbed)
        .test("collision", collision)
        .test("close passage", close_passage)
        .test("units", units)
        .test("perturbed", perturbed)
        .run();
}
