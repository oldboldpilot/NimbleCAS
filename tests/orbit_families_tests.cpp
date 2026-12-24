// Tests for nimblecas.orbit_families. The halo bifurcation of the L1 planar family (vertical index
// 1) was found with scipy 1.16 DOP853 and brentq on the variational equations; the other checks
// propagate the results with nimblecas.three_body at points the solvers did not use.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.orbit_families;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::astro;
using testing::TestContext;
using testing::TestSuite;

namespace {

constexpr double kMu = 0.012150585;  // Earth and Moon

auto gap(const State& a, const State& b) -> double {
    return std::hypot(a.r[0] - b.r[0], a.r[1] - b.r[1], a.r[2] - b.r[2]) +
           std::hypot(a.v[0] - b.v[0], a.v[1] - b.v[1], a.v[2] - b.v[2]);
}

auto shooting(TestContext& t) -> void {
    const auto halo = halo_orbit(kMu, 1, 0.02);
    t.expect(halo.has_value(), "halo");
    if (!halo) {
        return;
    }
    const auto again = correct_orbit(halo->state, 1.001 * halo->period, kMu, 4, halo->jacobi);
    t.expect(again && std::abs(again->period - halo->period) <= 1e-8 && gap(again->state, halo->state) <= 1e-8,
             "the halo orbit again");
    // An orbit about L4 has no symmetry about the x axis.
    const auto l4 = libration_points(kMu);
    t.expect(l4.has_value(), "points");
    if (!l4) {
        return;
    }
    const State near{{(*l4)[3][0] + 0.01, (*l4)[3][1], 0.0}, {0.0, 0.0, 0.0}};
    // The short period of the linear motion: the larger root of w^4 - w^2 + 27 mu (1 - mu) / 4.
    const double w = std::sqrt(0.5 * (1.0 + std::sqrt(1.0 - 27.0 * kMu * (1.0 - kMu))));
    const auto rate = cr3bp_rate(near, kMu);
    t.expect(rate.has_value(), "rate");
    const double speed = rate ? std::hypot((*rate)[3], (*rate)[4]) / w : 0.0;
    const State guess{near.r, {rate ? (*rate)[4] / w * 0.5 : speed, rate ? -(*rate)[3] / w * 0.5 : 0.0, 0.0}};
    const auto orbit = correct_orbit(guess, 2.0 * std::numbers::pi / w, kMu, 4);
    t.expect(orbit.has_value(), "about L4");
    if (orbit) {
        const auto back = cr3bp_propagate(orbit->state, orbit->period, kMu);
        t.expect(back && gap(*back, orbit->state) <= 1e-8, "closes");
    }
    t.expect(!correct_orbit({{(*l4)[0][0], 0.0, 0.0}, {}}, 2.0, kMu) && !correct_orbit(guess, 0.0, kMu),
             "an equilibrium is no orbit");
    // A guess that keeps passing close to the Moon is given up after a bounded amount of work. The
    // unit of time is what a long flight takes, so that the build does not matter.
    const auto seconds = [](const auto& run) {
        const auto begin = std::chrono::steady_clock::now();
        run();
        return std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
    };
    const double unit = seconds([&] {
        for (int i = 0; i < 200; ++i) {
            t.expect(cr3bp_propagate(halo->state, 5.0 * halo->period, kMu).has_value(), "flight");
        }
    });
    const double spent = seconds([&] {
        t.expect(correct_orbit({{1.0 - kMu + 0.1, 0.01, 0.02}, {0.0, 0.0, 0.1}}, 20.0, kMu, 4) ==
                     std::unexpected(MathError::not_converged),
                 "a hopeless guess");
    });
    t.expect(spent < 5.0 * unit, "in bounded time");
}

auto families(TestContext& t) -> void {
    const auto start = lyapunov_orbit(kMu, 1, 0.015);
    t.expect(start.has_value(), "start");
    if (!start) {
        return;
    }
    const auto family = continue_orbit_family(*start, kMu, {.step = 0.02, .max_step = 0.03, .members = 4,
                                                            .direction = 1});
    t.expect(family && family->members.size() == 5, "continued");
    if (!family) {
        return;
    }
    const auto found = std::ranges::find_if(family->events, [](const FamilyEvent& e) {
        return e.kind == FamilyBifurcation::branch;
    });
    t.expect(found != family->events.end() && std::abs(found->jacobi - 3.1863548971591) <= 1e-5 &&
                 std::abs(found->period - 2.7429940749) <= 1e-4,
             "where the halo family branches");
}

auto tori(TestContext& t) -> void {
    const auto planar = lyapunov_orbit(kMu, 1, 0.005);
    const auto halo = halo_orbit(kMu, 1, 0.02);
    t.expect(planar && halo, "orbits");
    if (!planar || !halo) {
        return;
    }
    for (const auto& [orbit, amplitude] : {std::pair{*planar, 0.002}, std::pair{*halo, 0.001}}) {
        const auto torus = quasi_periodic_orbit(orbit, kMu, amplitude, 11);
        t.expect(torus.has_value(), "torus");
        if (!torus) {
            continue;
        }
        double worst = 0.0;
        for (const double angle : {0.3, 2.0, 4.4}) {
            const auto from = torus_state(*torus, angle);
            const auto to = torus_state(*torus, angle + torus->rotation);
            const auto flown = from.and_then(
                [&](const State& s) { return cr3bp_propagate(s, torus->period, kMu); });
            worst = std::max(worst, flown && to ? gap(*flown, *to) : 1.0);
        }
        t.expect(worst <= 1e-7, "invariant between the nodes");
        t.expect(gap(torus->curve.front(), orbit.state) > 0.2 * amplitude, "not the orbit itself");
    }
}

auto connections(TestContext& t) -> void {
    const auto first = lyapunov_orbit(kMu, 1, 0.025);
    const auto seed = lyapunov_orbit(kMu, 2, 0.015);
    t.expect(first && seed, "orbits");
    if (!first || !seed) {
        return;
    }
    const auto second = correct_orbit(seed->state, seed->period, kMu, 4, first->jacobi);
    t.expect(second && std::abs(second->jacobi - first->jacobi) <= 1e-8, "same constant");
    if (!second) {
        return;
    }
    for (const double offset : {-13.0, 0.2, 0.0, std::numeric_limits<double>::quiet_NaN()}) {
        t.expect(manifold_connection(*first, *second, kMu, offset, SectionAxis::x, 1.0 - kMu, 1) ==
                     std::unexpected(MathError::domain_error),
                 "an offset without a linear approximation is refused");
    }
    const auto join = manifold_connection(*first, *second, kMu, 1e-4, SectionAxis::x, 1.0 - kMu, 20);
    t.expect(join && join->position_gap <= 1e-7 && join->delta_v < 0.05, "joined at the Moon");
    if (join) {
        const State& a = join->departure.state;
        const State& b = join->arrival.state;
        t.expect(std::abs(a.r[0] - (1.0 - kMu)) <= 1e-9 && join->departure.duration > 0.0 &&
                     join->arrival.duration < 0.0,
                 "on the section");
        t.expect(std::abs(std::hypot(a.v[0] - b.v[0], a.v[1] - b.v[1]) - join->delta_v) <= 1e-12, "impulse");
        const auto ca = jacobi_constant(a, kMu);
        t.expect(ca && std::abs(*ca - first->jacobi) <= 1e-5, "on the manifold's constant");
        // The phase it reports: from the orbit begun there, one of the two sides arrives at the same point.
        const auto there = cr3bp_transition(first->state, join->departure.phase, kMu);
        PeriodicOrbit moved = *first;
        moved.state = there->state;
        t.with(cr3bp_transition(moved.state, moved.period, kMu), "cr3bp_transition gives a value", [&](const auto& value) {
            moved.monodromy = value.transition;
        });
        double nearest = 1.0;
        for (const double offset : {-1e-4, 1e-4}) {
            const auto met = manifold_section(moved, kMu, Manifold::unstable, offset, 1, SectionAxis::x, 1.0 - kMu);
            for (const SectionPoint& p : met.value_or(std::vector<SectionPoint>{})) {
                nearest = std::min(nearest, std::hypot(p.state.r[1] - a.r[1], p.state.v[0] - a.v[0], p.state.v[1] - a.v[1]));
            }
        }
        t.expect(nearest < 1e-6, std::format("the phase of departure: {}", nearest));
    }
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.orbit_families")
        .test("multiple shooting", shooting)
        .test("family continuation", families)
        .test("invariant tori", tori)
        .test("manifold connections", connections)
        .run();
}
