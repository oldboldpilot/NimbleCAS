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
        .test("perturbed", perturbed)
        .run();
}
