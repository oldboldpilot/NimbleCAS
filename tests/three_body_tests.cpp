// Tests for nimblecas.three_body. The libration points (brentq), the propagations and the closure
// of the periodic orbits were computed with scipy 1.16 DOP853 (rtol 3e-14) and agree with the
// values here; the figure-eight conditions come from shooting with the same integrator.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.three_body;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::astro;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kMu = 0.012150585;  // Earth and Moon
constexpr double kPi = std::numbers::pi;

auto gap(const State& a, const State& b) -> double {
    return std::hypot(a.r[0] - b.r[0], a.r[1] - b.r[1], a.r[2] - b.r[2]) +
           std::hypot(a.v[0] - b.v[0], a.v[1] - b.v[1], a.v[2] - b.v[2]);
}
auto close(double a, double b, double tolerance) -> bool { return std::abs(a - b) <= tolerance; }

auto points_and_integrals(TestContext& t) -> void {
    const auto p = libration_points(kMu);
    t.expect(p && close((*p)[0][0], 0.8369151287720266, 1e-15) && close((*p)[1][0], 1.1556821631002154, 1e-15) &&
                 close((*p)[2][0], -1.0050626455562828, 1e-15),
             "collinear points");
    t.expect(p && close(*jacobi_constant({(*p)[3], {}}, kMu), 3.0, 1e-14), "C at L4 is 3");
    t.expect(!libration_points(0.6) && !jacobi_constant({{-kMu, 0.0, 0.0}, {}}, kMu), "bad input");
    const State start{{0.5, 0.1, 0.05}, {0.2, 0.3, 0.1}};
    const auto later = cr3bp_propagate(start, 3.0, kMu);
    t.expect(later && gap(*later, {{-0.07646183055028444, 0.14344789058108892, -0.013171527082348032},
                                   {-2.8834100376934613, 0.5521286687685417, 0.1285527784414101}}) <= 1e-9,
             "against scipy");
    t.expect(!cr3bp_propagate(start, -1.7976931348623157e308, kMu) && !hill_propagate(start, 1e5), "too long");
    const auto curve = zero_velocity_curve(kMu, 3.18, 1.5, 300);
    t.expect(curve && !curve->empty(), "zero velocity curve");
    if (curve) {
        double worst = 0.0;
        for (const Segment& s : *curve) {
            const auto c = jacobi_constant({{s.from[0], s.from[1], 0.0}, {}}, kMu);
            worst = std::max(worst, c ? std::abs(*c - 3.18) : 1.0);
        }
        t.expect(worst < 2e-3, "on the curve");
    }
}

auto closes(const PeriodicOrbit& o) -> bool {
    const auto back = cr3bp_propagate(o.state, o.period, kMu);
    return back && gap(*back, o.state) <= 1e-8;
}

auto periodic_orbits(TestContext& t) -> void {
    const auto l1 = lyapunov_orbit(kMu, 1, 0.01);
    t.expect(l1 && close(l1->state.v[1], 0.090662697850942151, 1e-10) &&
                 close(l1->period, 2.7172095912249294, 1e-9) && closes(*l1),
             "Lyapunov L1");
    // Eigenvalues of the monodromy matrix from scipy.
    t.expect(l1 && close(l1->stability[0], 1255.888749, 1e-5) && close(l1->stability[1], 0.9922738911, 1e-8),
             "stability indices");
    for (int point : {2, 3}) {
        const auto o = lyapunov_orbit(kMu, point, 0.01);
        t.expect(o && closes(*o), "Lyapunov");
    }
    const auto north = halo_orbit(kMu, 1, 0.02);
    t.expect(north && close(north->state.r[0], 0.82338159743036354, 1e-9) &&
                 close(north->state.v[1], 0.13272118053587659, 1e-9) && north->state.r[2] == 0.02 &&
                 closes(*north),
             "halo L1");
    const auto south = halo_orbit(kMu, 1, -0.02);
    t.expect(south && north && close(south->period, north->period, 1e-9), "southern mirror");
    const auto l2 = halo_orbit(kMu, 2, 0.02);
    t.expect(l2 && close(l2->state.r[0], 1.1174580877890083, 1e-9) && closes(*l2), "halo L2");
    t.expect(!halo_orbit(kMu, 3, 0.02) && !lyapunov_orbit(kMu, 4, 0.01) && !lyapunov_orbit(kMu, 1, 0.5) && !lyapunov_orbit(1.29e-5, 1, 0.0141),
             "refused");
    if (l1) {
        const auto family = continue_family(*l1, kMu, Held::x, -0.002, 3);
        t.expect(family && family->size() == 3 && closes(family->back()), "continuation");
        const auto states = manifold_states(*l1, kMu, Manifold::unstable, 1e-6, 4);
        t.expect(states && states->size() == 4, "manifold");
        if (states) {
            // The displacement grows by the multiplier in one period.
            const auto one = cr3bp_propagate(states->front(), l1->period, kMu);
            const double nu = l1->stability[0];
            const double lambda = nu + std::sqrt(nu * nu - 1.0);
            const double grown = one ? std::hypot(one->r[0] - l1->state.r[0], one->r[1] - l1->state.r[1]) : 0.0;
            t.expect(close(grown / 1e-6, lambda, 0.05 * lambda), "grows by the multiplier");
        }
        t.expect(manifold_states(*l1, kMu, Manifold::unstable, std::numeric_limits<double>::max(), 1) ==
                     std::unexpected(MathError::overflow),
                 "an offset that leaves the range of a double");
        const auto stable = manifold_states(*l1, kMu, Manifold::stable, 1e-6, 1);
        t.expect(stable.has_value(), "stable manifold");
        if (stable) {
            const auto one = cr3bp_propagate(stable->front(), -l1->period, kMu);
            t.expect(one && std::hypot(one->r[0] - l1->state.r[0], one->r[1] - l1->state.r[1]) > 1e-4,
                     "leaves backwards");
        }
    }
}

auto many_bodies(TestContext& t) -> void {
    const Choreography eight = figure_eight();
    const auto after = nbody_integrate(eight.bodies, 1.0, eight.period, 4000);
    double worst = 1.0;
    if (after) {
        worst = 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
            worst = std::max(worst, gap(after->at(i).state, eight.bodies.at(i).state));
        }
    }
    t.expect(worst <= 1e-9, "the figure eight closes");
    // A third of a period permutes the bodies.
    const auto third = nbody_integrate(eight.bodies, 1.0, eight.period / 3.0, 2000);
    t.expect(third && std::ranges::any_of(eight.bodies, [&](const Body& b) {
                 return gap(third->front().state, b.state) <= 1e-9;
             }),
             "choreography");
    const auto before = nbody_invariants(eight.bodies, 1.0);
    t.expect_that(before, [&](const auto& got) { return after && close(nbody_invariants(*after, 1.0)->energy, got.energy, 1e-11); }, "energy");
    const std::array<Body, 2> pair{Body{1.0, {{1.0, 0.0, 0.0}, {}}}, Body{1.0, {{1.0, 0.0, 0.0}, {}}}};
    t.expect(!nbody_invariants(pair, 1.0) && !nbody_integrate(pair, 1.0, 1.0, 10), "coincident");
}

// Falls towards a primary with hardly any angular momentum in the inertial frame.
auto close_passages(TestContext& t) -> void {
    const State first{{-0.1672968710712276, 0.033442513044591095, -0.11001128871394736},
                      {0.03344251668004775, -0.13270313876881024, 9.480847772455918e-09}};
    const State second{{-0.40770038760326294, 0.1075716800892296, -0.02613748706282483},
                       {0.10765912966720098, -0.09233143284744037, -1.862312895152337e-05}};
    for (const auto& [s, time, mu] : {std::tuple{first, 0.2032079263810164, 0.3}, std::tuple{second, 0.5535407306994173, 0.5}}) {
        const auto before = jacobi_constant(s, mu);
        const auto end = cr3bp_propagate(s, time, mu);
        const auto after = end.and_then([mu](const State& x) { return jacobi_constant(x, mu); });
        t.expect(!end || std::abs(*after - *before) < 1e-6, "the Jacobi constant or a refusal");
        const auto both = cr3bp_transition(s, time, mu);
        const auto other = both.and_then([mu](const Propagation& x) { return jacobi_constant(x.state, mu); });
        t.expect(!both || std::abs(*other - *before) < 1e-6, "with the transition matrix");
    }
}

auto hill_and_low_thrust(TestContext& t) -> void {
    const State start{{0.4, 0.1, 0.05}, {0.1, 1.4, 0.1}};
    const auto later = hill_propagate(start, 3.0);
    t.expect(later && gap(*later, {{0.4103465589363237, -0.47387456500223707, -0.04536678129580499},
                                   {-0.1558523640954157, 0.582371005997618, 0.09458140371147328}}) <= 1e-9,
             "Hill against scipy");
    const double x = std::cbrt(1.0 / 3.0);
    const auto rest = hill_propagate({{x, 0.0, 0.0}, {}}, 1.0);
    t.expect(rest && close(rest->r[0], x, 1e-10), "Hill equilibrium");
    t.expect(close(*edelbaum_delta_v(7.7, 3.1, 0.0), 4.6, 1e-14), "coplanar");
    t.expect(close(*edelbaum_delta_v(5.0, 5.0, 0.5), 10.0 * std::sin(kPi * 0.5 / 4.0), 1e-14), "plane change");
    t.expect(!edelbaum_delta_v(7.0, 3.0, 3.0), "too large an angle");
}

}  // namespace

// The rate at a libration point vanishes; an orbit found by correction is accepted as periodic
// with the same indices, and a wrong period is not.
auto rates_and_periods(TestContext& t) -> void {
    const auto points = libration_points(kMu);
    t.expect(points.has_value(), "points");
    if (points) {
        const auto rate = cr3bp_rate({(*points)[3], {}}, kMu);
        t.expect(cr3bp_rate({(*points)[3], {0.0, std::numeric_limits<double>::max(), 0.0}}, kMu) ==
                     std::unexpected(MathError::overflow),
                 "an acceleration that is not finite");
        t.expect(rate && std::hypot((*rate)[3], (*rate)[4], (*rate)[5]) <= 1e-14, "at rest at L4");
    }
    const auto found = lyapunov_orbit(kMu, 1, 0.01);
    t.expect(found.has_value(), "orbit");
    if (found) {
        const auto same = periodic_orbit(found->state, found->period, kMu);
        t.expect(same && std::abs(same->stability[0] / found->stability[0] - 1.0) <= 1e-6, "indices");
        t.expect(!periodic_orbit(found->state, 0.9 * found->period, kMu), "not its period");
    }
}

auto orbits_and_constants(TestContext& t) -> void {
    // Halo orbits about L1 for mu = 0.04 from an independent program: scipy 1.18.1, DOP853 with a relative
    // tolerance of 1e-13, and fsolve for x0, the speed along y and half the period such that the orbit
    // crosses the x-z plane at right angles. The guesses here are 0.1% away.
    struct Row {
        double x, z, v, half;
    };
    for (const Row& row : {Row{0.72326839467987, 0.04, 0.19801933228878957, 1.3001771408559362}, Row{0.7281743906066745, 0.2, 0.3848730057316646, 1.3555899897236134}}) {
        t.expect_that(correct_periodic_orbit({{row.x * 1.001, 0.0, row.z}, {0.0, row.v * 0.999, 0.0}}, 0.04, Held::z),
                      [&](const PeriodicOrbit& o) {
                          return close(o.state.r[0], row.x, 1e-10) && o.state.r[2] == row.z && close(o.state.v[1], row.v, 1e-10) && close(o.period, 2.0 * row.half, 1e-10);
                      },
                      std::format("the halo orbit at z = {}", row.z));
    }
    // The equilibrium of Hill's problem has the constant 3^(4/3).
    t.expect_that(hill_jacobi_constant({{std::cbrt(1.0 / 3.0), 0.0, 0.0}, {}}), [](double c) { return close(c, 4.3267487109222251, 1e-15); }, "Hill's constant");
    t.expect_that(hill_jacobi_constant({{0.0, 1.0, 1.0}, {1.0, 2.0, 3.0}}), [](double c) { return close(c, -1.0 + std::sqrt(2.0) - 14.0, 1e-15); }, "Hill's constant of a motion");
    // Earth and Moon at L1, with mpmath at 25 digits: x = 0.83691512577 from the balance of the forces, the
    // frequencies 2.3343858851 and 2.2688310950 and the ratio of the axes 3.5864992679 from the linear
    // equations there.
    t.expect_that(linear_libration_state(0.012150585609624, 1, 0.01, 0.02, 0.0, std::numbers::pi / 2.0),
                  [](const State& s) {
                      return gap(s, {{0.8369151257723574 - 0.01, 0.0, 0.02}, {0.0, 0.01 * 2.3343858850863146 * 3.5864992678583741, 0.0}}) <= 1e-13;
                  },
                  "the linear motion at L1");
}

auto main() -> int {
    return TestSuite("nimblecas.three_body")
        .test("points and integrals", points_and_integrals)
        .test("periodic orbits", periodic_orbits)
        .test("rates and periods", rates_and_periods)
        .test("N bodies", many_bodies)
        .test("close passages", close_passages)
        .test("Hill and low thrust", hill_and_low_thrust)
        .test("orbits and constants", orbits_and_constants)
        .run();
}
