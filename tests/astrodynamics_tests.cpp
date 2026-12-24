// Tests for nimblecas.astrodynamics. Reference values were computed with mpmath at 50 digits from
// the classical formulas (bisection on Kepler's equation, vis-viva, 1F2 for the Stumpff
// functions, quadrature for the overlap of two discs); propagation is also checked against
// numerical integration by nimblecas.odesolve.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.astrodynamics;
import nimblecas.odesolve;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::astro;
using testing::TestContext;
using testing::TestSuite;
using std::numbers::pi;

namespace {

constexpr double kMu = 398600.4418;
constexpr double kNan = std::numeric_limits<double>::quiet_NaN();

auto close(double a, double b, double relative) -> bool {
    return std::abs(a - b) <= relative * std::max(std::abs(a), std::abs(b));
}
auto near(const Vec3& a, const Vec3& b, double relative) -> bool {
    return std::hypot(a[0] - b[0], a[1] - b[1], a[2] - b[2]) <=
           relative * std::hypot(b[0], b[1], b[2]);
}

auto kepler_values(TestContext& t) -> void {
    struct Case {
        double mean;
        double e;
        double expected;
    };
    const double e30 = std::ldexp(1.0, -30);
    const double e40 = std::ldexp(1.0, -40);
    for (const Case& c : {Case{1.0, 0.5, 1.4987011335178483}, {0.001, 1.0 - e30, 0.18181219083786134},
                          {3.0, 0.99, 3.0704106691175017}, {1e-10, 1.0 - e40, 8.4343051865149284e-4},
                          {10.0, 0.3, 9.8706315463487441}, {1.0, 2.0, 0.81409679630213317},
                          {0.001, 1.0 + e30, 0.18161219025098848}, {1e6, 1.5, 14.103206733523902},
                          {1e-12, 1.0 + e40, 1.8170204889872935e-4}, {1.0, 1.0, 0.81773167388682351},
                          {100.0, 1.0, 6.544974689298382}}) {
        const auto x = eccentric_from_mean(c.mean, c.e);
        t.expect(x && close(*x, c.expected, 4e-16), std::format("kepler M={} e={}", c.mean, c.e));
        const auto minus = eccentric_from_mean(-c.mean, c.e);
        t.expect(x && minus && *minus == -*x, "kepler is odd");
    }
    t.expect(!eccentric_from_mean(1.0, -0.1) && !eccentric_from_mean(kNan, 0.5) &&
                 !eccentric_from_mean(1e16, 0.5),
             "bad Kepler input");
    t.expect(!eccentric_from_true(pi, 1.0) && !eccentric_from_true(2.5, 2.0), "beyond the asymptote");
    t.expect(eccentric_from_mean(0.0, 0.999).value_or(1.0) == 0.0, "periapsis");
}

auto stumpff_values(TestContext& t) -> void {
    struct Case {
        double z;
        std::array<double, 4> c;
    };
    for (const Case& k :
         {Case{0.5, {0.76024459707563015, 0.91872536986556844, 0.4795108058487397, 0.16254926026886312}},
          {30.0, {0.69241911159374784, -0.13172645569509123, 0.010252696280208405, 0.037724215189836374}},
          {-30.0, {119.59318692388276, 21.833865407214518, 3.9531062307960921, 0.69446218024048392}},
          {-3.5, {3.3238357147729312, 1.6943506011617449, 0.66395306136369462, 0.19838588604621283}},
          {4.5, {-0.52313389428885581, 0.40175474238953746, 0.33847419873085685, 0.13294339058010279}}}) {
        const auto s = stumpff(k.z);
        t.expect(s && close(s->c0, k.c[0], 2e-15) && close(s->c1, k.c[1], 2e-15) &&
                     close(s->c2, k.c[2], 2e-15) && close(s->c3, k.c[3], 2e-15),
                 std::format("stumpff {}", k.z));
    }
    t.expect(!stumpff(-1e7) && !stumpff(kNan), "stumpff out of range");
}

struct Orbit {
    std::string_view name;
    Vec3 r0, v0, r1, v1;
    double dt;
    double tolerance;
};

// p, e, i, raan, argp, nu of each are in the reference script; dt in seconds.
auto orbits() -> std::vector<Orbit> {
    return {
        {"elliptic", {-4754.5706031431281, -4360.0673755100147, 2847.4518257723564},
         {1.5217268474815378, -6.435168061192532, -5.3873546165001707},
         {6803.2459698547449, -3028.586165026825, -9371.6174927390086},
         {2.8166815070057214, 4.2186817815998908, -0.75189809497766739}, 3000.0, 1e-13},
        {"long", {-4754.5706031431281, -4360.0673755100147, 2847.4518257723564},
         {1.5217268474815378, -6.435168061192532, -5.3873546165001707},
         {3728.874324447042, -6330.2132672425318, -7806.1262280980951},
         {4.0835205523065403, 3.0523250462706122, -2.8413301083237297}, 100000.0, 1e-12},
        {"parabolic", {-19228.945177793075, -8675.1995845304418, -11400.147363698519},
         {5.2636179954829516, -1.034603708212508, 2.1142906358771084},
         {5287.344713026858, 19762.922766094222, 8263.9723416186271},
         {-1.7996221259233966, 5.6723143994810072, 0.84700636266237387}, 7000.0, 1e-13},
        {"near parabolic", {-19228.945164087463, -8675.1995783471118, -11400.147355572957},
         {5.2636179925705948, -1.0346037119564387, 2.1142906334332143},
         {5287.3447095873922, 19762.922755952371, 8263.9723370439578},
         {-1.7996221288787035, 5.6723143955765386, 0.84700636015134998}, 7000.0, 1e-13},
        {"hyperbolic", {-28798.175031573923, -32732.42655769215, 19690.494134995268},
         {3.1039806594811617, 6.0119022494196479, -3.9408404583270965},
         {111278.34162818877, 18362.366616363926, 3071.1968033740864},
         {7.1397955681107457, 0.53534720806724401, 0.66767545739973906}, 20000.0, 1e-13},
        {"eccentric, backwards", {-74106.26127873271, -21447.538048608454, -88801.913680774739},
         {-0.30013223029984796, -0.13728400417269943, -1.0564839499390681},
         {-37740.678618287978, -9264.7418740496177, -22310.540392406028},
         {-2.1831343241236244, -0.6349298348709226, -2.6588463540464764}, -40000.0, 1e-12},
    };
}

auto propagation_values(TestContext& t) -> void {
    // A state parabolic to rounding (alpha about -4e-15, mu = 1): a bound formed from e - 1 once
    // cut the root off. Reference: scipy DOP853 at rtol 3e-14.
    const State flung{{0.3317248179490578, -0.6532319340480769, 0.34100410551458527},
                      {-1.3098387325397736, -0.7479650379649594, -0.4469789887570337}};
    const auto later = propagate(flung, -1.0, 1.0);
    t.expect(later && near(later->r, {1.2360145, 0.36681258, 0.5134307}, 1e-7) &&
                 near(later->v, {-0.56322282, -1.06013665, 0.00745176}, 1e-7),
             "just off the parabola");
    const auto home = later ? propagate(*later, 1.0, 1.0) : later;
    t.expect(home && near(home->r, flung.r, 1e-12) && near(home->v, flung.v, 1e-12), "and back");

    for (const Orbit& o : orbits()) {
        const auto s = propagate({o.r0, o.v0}, o.dt, kMu);
        t.expect(s && near(s->r, o.r1, o.tolerance) && near(s->v, o.v1, o.tolerance),
                 std::format("propagate {}", o.name));
    }
    t.expect(!propagate({{7000.0, 0.0, 0.0}, {1.0, 0.0, 0.0}}, 1.0, kMu), "rectilinear");
    t.expect(!propagate({{0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}}, 1.0, kMu), "at the centre");
    t.expect(!propagate({{7000.0, 0.0, 0.0}, {0.0, 7.5, 0.0}}, 1e18, kMu), "too many periods");
    t.expect(!propagate({{7000.0, 0.0, 0.0}, {0.0, 7.5, 0.0}}, 1.0, -1.0), "negative mu");
}

auto two_body_rhs() -> OdeRhs {
    return [](double, std::span<const double> y, std::span<double> out) -> Result<void> {
        const double r = std::hypot(y[0], y[1], y[2]);
        const double k = -kMu / (r * r * r);
        out[0] = y[3];
        out[1] = y[4];
        out[2] = y[5];
        out[3] = k * y[0];
        out[4] = k * y[1];
        out[5] = k * y[2];
        return {};
    };
}

// The transition matrix against the variational equations integrated by odesolve.
auto transition_against_integration(TestContext& t) -> void {
    const ParametricRhs f = [](double, std::span<const double> y, std::span<const double>,
                               std::span<double> out) -> Result<void> {
        return two_body_rhs()(0.0, y, out);
    };
    for (const Orbit& o : orbits()) {
        const State s0{o.r0, o.v0};
        const auto whole = propagate_with_transition(s0, o.dt, kMu);
        if (!whole) {
            t.expect(false, std::format("transition {}", o.name));
            continue;
        }
        // Column j by integrating from states displaced along axis j.
        const double horizon = o.name == "long" ? 20000.0 : o.dt;
        const auto analytic = propagate_with_transition(s0, horizon, kMu);
        double worst = 0.0;
        for (std::size_t j = 0; j < 6; ++j) {
            std::array<double, 6> y{o.r0[0], o.r0[1], o.r0[2], o.v0[0], o.v0[1], o.v0[2]};
            const double step = j < 3 ? 1e-2 : 1e-5;
            std::array<std::vector<double>, 2> ends;
            for (std::size_t side = 0; side < 2; ++side) {
                auto moved = y;
                moved.at(j) += side == 0 ? step : -step;
                const auto run = solve_ivp(two_body_rhs(), 0.0, moved, horizon,
                                           {.method = OdeMethod::dop853, .relative = 1e-13,
                                            .absolute = 1e-13});
                ends.at(side) = run ? run->final_state() : std::vector<double>(6, kNan);
            }
            double size = 0.0;
            double miss = 0.0;
            for (std::size_t i = 0; i < 6; ++i) {
                const double numeric = (ends[0].at(i) - ends[1].at(i)) / (2.0 * step);
                const double got = analytic->transition.at(i).at(j);
                // Rows of position and of velocity have different units.
                size = std::max(size, std::abs(got) * (i < 3 ? 1.0 : 1000.0));
                miss = std::max(miss, std::abs(got - numeric) * (i < 3 ? 1.0 : 1000.0));
            }
            worst = std::max(worst, miss / size);
        }
        t.expect(worst < 2e-5, std::format("transition {}: {}", o.name, worst));
    }
    const auto still = propagate_with_transition({orbits()[0].r0, orbits()[0].v0}, 0.0, kMu);
    bool identity = still.has_value();
    for (std::size_t i = 0; identity && i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) {
            identity = identity && std::abs(still->transition.at(i).at(j) - (i == j ? 1.0 : 0.0)) < 1e-12;
        }
    }
    t.expect(identity, "the transition over no time is the identity");
}

auto element_sets(TestContext& t) -> void {
    const ClassicalElements el{9000.0, 0.3, 0.9, 1.1, 2.2, 0.4};
    const auto s = state_from_classical(el, kMu);
    t.expect(s && near(s->r, orbits()[0].r0, 1e-14) && near(s->v, orbits()[0].v0, 1e-14),
             "state from classical elements");
    const auto back = classical_from_state(*s, kMu);
    t.expect(back && close(back->p, el.p, 1e-14) && close(back->e, el.e, 1e-13) &&
                 close(back->i, el.i, 1e-14) && close(back->raan, el.raan, 1e-14) &&
                 close(back->argp, el.argp, 1e-13) && close(back->nu, el.nu, 1e-13),
             "classical round trip");

    // Singular orbits follow the stated conventions.
    const auto circle = classical_from_state({{0.0, 7000.0, 0.0}, {-std::sqrt(kMu / 7000.0), 0.0, 0.0}}, kMu);
    t.expect(circle && circle->i == 0.0 && circle->raan == 0.0 && circle->argp == 0.0 &&
                 close(circle->nu, pi / 2.0, 1e-15),
             "circular equatorial");
    const auto retro = classical_from_state({{0.0, 7000.0, 0.0}, {9.0, 0.0, 0.0}}, kMu);
    t.expect(retro && retro->i == pi && retro->raan == 0.0 && close(retro->argp, -pi / 2.0, 1e-14) &&
                 std::abs(retro->nu) < 1e-14,
             "equatorial retrograde");
    t.expect(retro && !equinoctial_from_state({{0.0, 7000.0, 0.0}, {9.0, 0.0, 0.0}}, kMu),
             "equinoctial elements are singular at i = pi");

    const auto eq = equinoctial_from_state(*s, kMu);
    t.expect(eq && close(eq->p, el.p, 1e-14) && close(eq->f, 0.3 * std::cos(3.3), 1e-13) &&
                 close(eq->g, 0.3 * std::sin(3.3), 1e-13) &&
                 close(eq->h, std::tan(0.45) * std::cos(1.1), 1e-13) &&
                 close(eq->k, std::tan(0.45) * std::sin(1.1), 1e-13) &&
                 close(eq->l, 3.7 - 2.0 * pi, 1e-13),
             "equinoctial elements from their definitions");
    const auto from_eq = state_from_equinoctial(*eq, kMu);
    t.expect(from_eq && near(from_eq->r, s->r, 1e-14) && near(from_eq->v, s->v, 1e-14),
             "equinoctial round trip");

    const auto de = delaunay_from_classical(el, kMu);
    const double a = 9000.0 / (1.0 - 0.09);
    t.expect(de && close(de->big_l, std::sqrt(kMu * a), 1e-15) &&
                 close(de->big_g, std::sqrt(kMu * 9000.0), 1e-15) &&
                 close(de->big_h, std::sqrt(kMu * 9000.0) * std::cos(0.9), 1e-15) && de->g == 2.2 &&
                 de->h == 1.1,
             "Delaunay actions");
    const auto from_de = classical_from_delaunay(*de, kMu);
    t.expect(from_de && close(from_de->e, el.e, 1e-13) && close(from_de->nu, el.nu, 1e-13) &&
                 close(from_de->i, el.i, 1e-13),
             "Delaunay round trip");
    t.expect(!delaunay_from_classical({9000.0, 1.5, 0.9, 1.1, 2.2, 0.4}, kMu), "open Delaunay");
    t.expect(!state_from_classical({9000.0, 1.5, 0.9, 1.1, 2.2, 2.9}, kMu), "nu beyond the asymptote");
    t.expect(!classical_from_state({{kNan, 0.0, 0.0}, {0.0, 1.0, 0.0}}, kMu), "NaN state");
}

auto lambert_values(TestContext& t) -> void {
    for (const Orbit& o : orbits()) {
        if (o.name == "long") {
            continue;
        }
        const double tof = std::abs(o.dt);
        const State from = o.dt > 0 ? State{o.r0, o.v0} : State{o.r1, o.v1};
        const State to = o.dt > 0 ? State{o.r1, o.v1} : State{o.r0, o.v0};
        const auto h_z = from.r[0] * from.v[1] - from.r[1] * from.v[0];
        const auto found = lambert(from.r, to.r, tof, kMu, 0, h_z < 0.0);
        t.expect(found && found->size() == 1 && near(found->front().v1, from.v, 1e-11) &&
                     near(found->front().v2, to.v, 1e-11),
                 std::format("lambert {}", o.name));
    }
    // 100000 s of the elliptic orbit are several turns: one solution of the list is that orbit.
    const Orbit o = orbits()[1];
    const auto h_z = o.r0[0] * o.v0[1] - o.r0[1] * o.v0[0];
    const auto many = lambert(o.r0, o.r1, o.dt, kMu, 50, h_z < 0.0);
    const double a = 9000.0 / 0.91;
    const int turns = static_cast<int>(o.dt / (2.0 * pi * std::sqrt(a * a * a / kMu)));
    int matches = 0;
    bool arrive = many.has_value();
    if (many) {
        for (const LambertSolution& s : *many) {
            matches += s.revolutions == turns && near(s.v1, o.v0, 1e-9) ? 1 : 0;
            const auto end = propagate({o.r0, s.v1}, o.dt, kMu);
            arrive = arrive && end && near(end->r, o.r1, 1e-8) && near(end->v, s.v2, 1e-8);
        }
    }
    t.expect(turns > 3 && matches == 1, "the multi-revolution solution is found once");
    t.expect(arrive && many && many->size() >= static_cast<std::size_t>(2 * turns + 1),
             "every multi-revolution solution arrives");

    // Very unequal radii: 1 - (r1 - r2) / c cancels. Without gravity to speak of, the path is a
    // straight line at the velocity (r2 - r1) / t.
    for (const double far : {4.3e8, 1.3e60}) {
        const Vec3 a{far, 0.97, -1.5};
        const Vec3 b{1.02, 1.77, -0.41};
        const auto out = lambert(a, b, 1.8, 1.0, 0, false);
        const auto in = lambert(b, a, 1.8, 1.0, 0, true);
        t.expect(out && std::abs(out->front().v1[0] - out->front().v2[0]) <= 1e-13 * far &&
                     std::abs(out->front().v1[1] - out->front().v2[1]) <= 1e-7 + 1e-15 * far &&
                     in && close(in->front().v1[0], far / 1.8, 1e-8),
                 std::format("radii in the ratio {}", far));
    }

    t.expect(!lambert({7000.0, 0.0, 0.0}, {-8000.0, 0.0, 0.0}, 3000.0, kMu, 0, false), "180 degrees");
    t.expect(!lambert({7000.0, 0.0, 0.0}, {8000.0, 0.0, 0.0}, 3000.0, kMu, 0, false), "0 degrees");
    t.expect(!lambert({7000.0, 0.0, 0.0}, {0.0, 8000.0, 0.0}, -1.0, kMu, 0, false), "negative time");
    const auto fast = lambert({7000.0, 0.0, 0.0}, {0.0, 8000.0, 0.0}, 1.0, kMu, 0, false);
    t.expect_that(fast, [&](const auto& got) { return propagate({{7000.0, 0.0, 0.0}, got.front().v1}, 1.0, kMu).transform([&](const auto& value) { return near(value.r,
                          {0.0, 8000.0, 0.0}, 1e-8); }).value_or(false); },
             "a very short time of flight");
}

auto transfers(TestContext& t) -> void {
    const auto h = hohmann(7000.0, 42164.0, kMu);
    t.expect(h && close(h->first, 2.3367957823862035, 1e-14) &&
                 close(h->second, 1.4339314509179267, 1e-14) &&
                 close(h->total, 3.7707272333041302, 1e-14) && close(h->time, 19178.154205709033, 1e-14),
             "Hohmann");
    const auto b = bielliptic(7000.0, 105000.0, 210000.0, kMu);
    t.expect(b && close(b->first, 2.9521419701980267, 1e-14) &&
                 close(b->second, 0.77495936589090804, 1e-13) &&
                 close(b->third, 0.30141583432350765, 1e-13) && close(b->time, 488868.09210367774, 1e-14),
             "bi-elliptic");
    t.expect(!bielliptic(7000.0, 105000.0, 100000.0, kMu), "rb below r2");
    t.expect(close(combined_maneuver(3.0, 4.0, pi / 2.0).value_or(0.0), 5.0, 1e-15), "combined");
    t.expect(close(plane_change(7.5, pi / 3.0).value_or(0.0), 7.5, 1e-15), "plane change");

    // Phasing: after `time` both are at the burn point.
    const double r = 42164.0;
    const auto p = phasing(r, 0.2, 3, kMu);
    const double n = std::sqrt(kMu / (r * r * r));
    t.expect(p && close(n * p->time + 0.2, 6.0 * pi, 1e-14), "the target arrives");
    if (p) {
        const double a = std::cbrt(kMu * std::pow(p->time / 3.0 / (2.0 * pi), 2));
        const double v = std::sqrt(kMu * (2.0 / r - 1.0 / a));
        t.expect(a < r && close(p->first, std::sqrt(kMu / r) - v, 1e-11), "a lower phasing orbit");
    }

    t.expect(close(hyperbolic_impulse(3.0, 6678.0, 0.0, kMu).value_or(0.0), 3.6045264158718067, 1e-14),
             "departure impulse");
    t.expect(close(turn_angle(5.0, 6678.0, kMu).value_or(0.0), 1.5642848054625622, 1e-14), "turn");
    const Vec3 v_in{5.0, 0.0, 0.0};
    const auto out = flyby(v_in, 6678.0, 0.0, {0.0, 0.0, 1.0}, kMu);
    t.expect(out && close(std::hypot((*out)[0], (*out)[1], (*out)[2]), 5.0, 1e-15) &&
                 close((*out)[0], 5.0 * std::cos(1.5642848054625622), 1e-12) && (*out)[1] > 4.9 &&
                 std::abs((*out)[2]) < 1e-12,
             "flyby in the plane");
    t.expect(!flyby({0.0, 0.0, 5.0}, 6678.0, 0.0, {0.0, 0.0, 1.0}, kMu), "along the pole");

    t.expect(close(synodic_period(7000.0, 42164.0, kMu).value_or(0.0), 6251.390645247127, 1e-14),
             "synodic period");
    t.expect(close(hohmann_phase_angle(7000.0, 42164.0).value_or(0.0), 1.7430909903677291, 1e-14),
             "phase angle");
    t.expect(close(sphere_of_influence(1.496e8, kMu, 1.32712440018e11).value_or(0.0),
                   924659.95605681393, 1e-14),
             "sphere of influence");
}

auto porkchop_grid(TestContext& t) -> void {
    const auto circular = [](double radius, double phase) {
        return [radius, phase](double time) -> Result<State> {
            return propagate({{radius * std::cos(phase), radius * std::sin(phase), 0.0},
                              {-std::sqrt(kMu / radius) * std::sin(phase),
                               std::sqrt(kMu / radius) * std::cos(phase), 0.0}},
                             time, kMu);
        };
    };
    const std::vector<double> departures{0.0, 500.0};
    const std::vector<double> arrivals{200.0, 20000.0};
    const auto grid = porkchop(circular(7000.0, 0.0), circular(42164.0, 1.7), departures, arrivals, kMu);
    t.expect(grid && grid->size() == 4, "grid size");
    if (grid && grid->size() == 4) {
        t.expect((*grid)[1].departure == 0.0 && (*grid)[1].arrival == 20000.0 && (*grid)[1].solved,
                 "order of the grid");
        t.expect(!(*grid)[2].solved, "arrival before departure");
        const auto from = circular(7000.0, 0.0)(0.0);
        const auto to = circular(42164.0, 1.7)(20000.0);
        const auto l = lambert(from->r, to->r, 20000.0, kMu, 0, false);
        const Vec3& v = l->front().v1;
        const double c3 = std::pow(v[0] - from->v[0], 2) + std::pow(v[1] - from->v[1], 2) +
                          std::pow(v[2] - from->v[2], 2);
        t.expect(close((*grid)[1].c3, c3, 1e-14), "C3 of a point");
    }
    const std::vector<double> big(1000, 0.0);
    t.expect(!porkchop(circular(7000.0, 0.0), circular(8000.0, 0.0), big, big, kMu), "too large");
}

auto relative_motion(TestContext& t) -> void {
    const double r = 7000.0;
    const double n = std::sqrt(kMu / (r * r * r));
    const State chief{{r, 0.0, 0.0}, {0.0, r * n * std::cos(0.7), r * n * std::sin(0.7)}};
    const auto cw = clohessy_wiltshire(n, 1234.0);
    const auto th = relative_transition(chief, 1234.0, kMu);
    bool same = cw && th;
    for (std::size_t i = 0; same && i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) {
            const double unit = (i < 3 ? 1.0 : 1.0 / n) * (j < 3 ? 1.0 : n);
            same = same && std::abs(cw->at(i).at(j) - th->at(i).at(j)) * unit < 1e-10;
        }
    }
    t.expect(same, "a circular chief gives Clohessy-Wiltshire");

    // An eccentric chief: a small displacement integrated as two orbits.
    const State eccentric{{7000.0, 0.0, 0.0}, {0.5, 8.8, 1.0}};
    const auto m = relative_transition(eccentric, 3000.0, kMu);
    const double speed = std::hypot(0.5, 8.8, 1.0);
    // A deputy that differs only along x of the chief frame at the start: radial.
    const auto deputy = propagate({{7000.001, 0.0, 0.0}, eccentric.v}, 3000.0, kMu);
    const auto leader = propagate(eccentric, 3000.0, kMu);
    t.expect(m && deputy && leader && speed > 0.0, "eccentric chief");
    if (m && deputy && leader) {
        const Vec3 d{deputy->r[0] - leader->r[0], deputy->r[1] - leader->r[1], deputy->r[2] - leader->r[2]};
        const double h = std::hypot(8.8, 1.0) * 7000.0;
        const double w0 = h / (7000.0 * 7000.0);
        // The same inertial velocity is, seen in the turning frame, a rate of -w x offset.
        const std::array<double, 6> x0{0.001, 0.0, 0.0, 0.0, -w0 * 0.001, 0.0};
        double predicted = 0.0;
        for (std::size_t i = 0; i < 3; ++i) {
            double row = 0.0;
            for (std::size_t j = 0; j < 6; ++j) {
                row += m->at(i).at(j) * x0.at(j);
            }
            predicted += row * row;
        }
        t.expect(close(std::sqrt(predicted), std::hypot(d[0], d[1], d[2]), 1e-5),
                 "the separation of two orbits");
    }
}

auto mission_geometry(TestContext& t) -> void {
    const auto p = sub_point({0.0, 7000.0, 7000.0}, 0.25);
    t.expect(p && close(p->latitude, pi / 4.0, 1e-15) && close(p->longitude, pi / 2.0 - 0.25, 1e-15) &&
                 close(p->radius, 7000.0 * std::numbers::sqrt2, 1e-15),
             "sub-satellite point");

    const Vec3 sun{1.496e8, 0.0, 0.0};
    t.expect(shadow_fraction({7000.0, 0.0, 0.0}, sun, 6378.137, 696000.0).value_or(-1.0) == 0.0, "day");
    t.expect(shadow_fraction({-7000.0, 0.0, 0.0}, sun, 6378.137, 696000.0).value_or(-1.0) == 1.0, "umbra");
    t.expect(close(shadow_fraction({-7000.0, 6390.0, 0.0}, sun, 6378.137, 696000.0).value_or(-1.0),
                   0.27840269373052252, 1e-10),
             "penumbra");
    const auto annular = shadow_fraction({-3e6, 0.0, 0.0}, sun, 6378.137, 696000.0);
    t.expect(annular && *annular > 0.0 && *annular < 1.0, "annular");
    t.expect(shadow_fraction({3e8, 0.0, 0.0}, sun, 6378.137, 696000.0).value_or(-1.0) == 0.0,
             "beyond the sun, facing away from the body");
    t.expect(!shadow_fraction({7000.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1.0, 1.0) &&
                 !shadow_fraction({0.0, 0.0, 1e103}, sun, 6378.137, 696000.0),
             "the sun at the body, or discs too small to resolve");
    t.expect(!shadow_fraction({100.0, 0.0, 0.0}, sun, 6378.137, 696000.0), "inside the body");

    t.expect(line_of_sight({7000.0, 0.0, 0.0}, {0.0, 7000.0, 0.0}, 6378.0).value_or(true) == false, "hidden");
    t.expect(line_of_sight({7000.0, 0.0, 0.0}, {7000.0, 7000.0, 0.0}, 6378.0).value_or(false), "visible");
    t.expect(line_of_sight({7000.0, 0.0, 0.0}, {8000.0, 0.0, 0.0}, 6378.0).value_or(false), "overhead");
    t.expect(close(coverage_angle(500.0, pi / 18.0, 6378.1363).value_or(0.0), 0.24515038174302588, 1e-14),
             "coverage");
}

auto orbit_design(TestContext& t) -> void {
    const double re = 6378.1363;
    const double j2 = 0.0010826269;
    const auto i = sun_synchronous_inclination(7178.0, 0.001, 1.9910638534437195e-7, kMu, j2, re);
    t.expect(i && close(*i, 1.7209385276219652, 1e-14), "sun-synchronous inclination");
    t.expect(!sun_synchronous_inclination(60000.0, 0.0, 1.99e-7, kMu, j2, re), "none so high");
    const auto rates = j2_secular_rates(7178.0, 0.001, 0.9, kMu, j2, re);
    t.expect(rates && close(rates->raan, -8.2743388526331308e-7, 1e-14) &&
                 close(rates->argp, 6.2029575407285386e-7, 1e-14) &&
                 close(rates->mean_anomaly, 1.0382645567138438e-3, 1e-14),
             "J2 rates");
    const auto a = repeat_ground_track(15, 1, 0.001, 0.9, 7.292115e-5, kMu, j2, re);
    t.expect(a && close(*a, 6875.5732412996898, 1e-13), "15 revolutions a day");

    const auto w = walker(24, 3, 1, false);
    t.expect(w && w->size() == 24 && (*w)[8].plane == 1 && (*w)[8].slot == 0 &&
                 close((*w)[8].raan, 2.0 * pi / 3.0, 1e-15) &&
                 close((*w)[8].argument_of_latitude, 2.0 * pi / 24.0, 1e-15) &&
                 close((*w)[9].argument_of_latitude, 2.0 * pi * 4.0 / 24.0, 1e-15),
             "Walker 24/3/1");
    t.expect(!walker(24, 5, 1, false) && !walker(24, 3, 3, false) && !walker(0, 1, 0, false), "bad pattern");
}

}  // namespace

// Patched conics: the radius of an equal-speed flyby gives the turn back through turn_angle, and a
// tour of three bodies agrees with its two Lambert legs taken one at a time.
auto tours(TestContext& t) -> void {
    const Vec3 in{3.0, 0.0, 0.0};
    const Vec3 out{3.0 * std::cos(0.8), 3.0 * std::sin(0.8), 0.0};
    const auto f = powered_flyby(in, out, 2.0);
    t.expect(f && std::abs(f->turn - 0.8) <= 1e-12 && f->delta_v <= 1e-12 &&
                 std::abs(*turn_angle(3.0, f->periapsis, 2.0) - 0.8) <= 1e-12,
             "gravity assist");
    // At periapsis rp the speeds are sqrt(v^2 + 2 mu / rp).
    const auto g = powered_flyby(in, {4.0 * std::cos(0.8), 4.0 * std::sin(0.8), 0.0}, 2.0);
    t.expect(g && std::abs(g->delta_v - (std::sqrt(16.0 + 4.0 / g->periapsis) -
                                         std::sqrt(9.0 + 4.0 / g->periapsis))) <= 1e-12,
             "powered");
    const auto huge = powered_flyby({2.9007018750307114e+209, -0.53, 0.15}, {-0.18, 0.40, -0.41}, 1.47);
    t.expect(!huge && huge.error_or(MathError::domain_error) == MathError::overflow,
             "a speed whose square does not fit");
    t.expect(!powered_flyby(in, in, 2.0) && !powered_flyby({}, out, 2.0), "no turn, no velocity");

    const auto circle = [](double radius, double phase) {
        return [radius, phase](double time) -> Result<State> {
            const double n = std::pow(radius, -1.5);
            const double a = phase + n * time;
            const double v = n * radius;
            return State{{radius * std::cos(a), radius * std::sin(a), 0.0}, {-v * std::sin(a), v * std::cos(a), 0.0}};
        };
    };
    const std::array<Encounter, 3> met{Encounter{circle(1.0, 0.0), 0.0, 0.0},
                                       Encounter{circle(1.5, 1.5), 3.0, 1e-3},
                                       Encounter{circle(2.5, 2.5), 10.0, 0.0}};
    const auto tour = gravity_assist_tour(met, 1.0);
    t.expect(tour && tour->flybys.size() == 1, "tour");
    const auto at = [&](std::size_t k) { return *met.at(k).ephemeris(met.at(k).time); };
    const auto first = lambert(at(0).r, at(1).r, 3.0, 1.0, 0, false);
    const auto second = lambert(at(1).r, at(2).r, 7.0, 1.0, 0, false);
    if (tour && first && second) {
        const Vec3 v0 = at(0).v;
        const Vec3 leave = first->front().v1;
        t.expect(std::abs(tour->departure_v_infinity -
                          std::hypot(leave[0] - v0[0], leave[1] - v0[1], leave[2] - v0[2])) <= 1e-12,
                 "departure");
        const Vec3 body = at(1).v;
        const Vec3 arrive = first->front().v2;
        const Vec3 go = second->front().v1;
        const auto flyby_at = powered_flyby({arrive[0] - body[0], arrive[1] - body[1], arrive[2] - body[2]},
                                            {go[0] - body[0], go[1] - body[1], go[2] - body[2]}, 1e-3);
        t.expect(flyby_at && std::abs(flyby_at->delta_v - tour->flybys.front().delta_v) <= 1e-12, "the flyby");
    }
    t.expect(!gravity_assist_tour(std::span{met}.first(1), 1.0), "one body is no tour");
}

// The other conversions of the anomalies: the closed formulas with mpmath at 30 digits.
auto anomalies(TestContext& t) -> void {
    const auto is = [&](const Result<double>& r, double want, std::string_view what) { t.expect_that(r, [&](double v) { return close(v, want, 4e-16); }, what); };
    is(mean_from_eccentric(1.0, 0.5), 0.57926450759605175, "M = E - e sin E");
    is(mean_from_eccentric(1.0, 2.0), 1.3504023872876029, "M = e sinh H - H");
    is(true_from_eccentric(1.0, 0.5), 1.5155481528799731, "true anomaly of an ellipse");
    is(true_from_eccentric(1.0, 2.0), 1.3499822664876797, "true anomaly of a hyperbola");
    is(mean_from_true(2.0, 0.3), 1.4065583832148689, "mean anomaly of an ellipse");
    is(mean_from_true(1.0, 1.5), 0.28075406541837053, "mean anomaly of a hyperbola");
}

auto main() -> int {
    return TestSuite("nimblecas.astrodynamics")
        .test("Kepler's equation", kepler_values)
        .test("Stumpff functions", stumpff_values)
        .test("propagation", propagation_values)
        .test("transition matrix", transition_against_integration)
        .test("element sets", element_sets)
        .test("Lambert", lambert_values)
        .test("transfers", transfers)
        .test("porkchop", porkchop_grid)
        .test("patched conics", tours)
        .test("relative motion", relative_motion)
        .test("ground track, shadow, visibility", mission_geometry)
        .test("orbit design", orbit_design)
        .test("anomalies", anomalies)
        .run();
}
