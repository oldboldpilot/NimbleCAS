// Fuzz tests for nimblecas.astrodynamics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.astrodynamics;

using namespace nimblecas;
using namespace nimblecas::astro;

// So that a failing case can be pasted into a test.
template <>
struct std::formatter<State> : std::formatter<std::string> {
    auto format(const State& s, auto& context) const {
        return std::formatter<std::string>::format(
            std::format("{{{{{}, {}, {}}}, {{{}, {}, {}}}}}", s.r[0], s.r[1], s.r[2], s.v[0], s.v[1], s.v[2]),
            context);
    }
};

namespace {

constexpr double kPi = std::numbers::pi;

auto uniform(fuzz::Source& s, double lo, double hi) -> double { return lo + (hi - lo) * s.unit(); }

auto direction(fuzz::Source& s) -> Vec3 {
    const double z = uniform(s, -1.0, 1.0);
    const double a = uniform(s, -kPi, kPi);
    const double r = std::sqrt((1.0 - z) * (1.0 + z));
    return {r * std::cos(a), r * std::sin(a), z};
}
auto times_of(double k, const Vec3& a) -> Vec3 { return {k * a[0], k * a[1], k * a[2]}; }
auto length(const Vec3& a) -> double { return std::hypot(a[0], a[1], a[2]); }
auto minus(const Vec3& a, const Vec3& b) -> Vec3 { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
auto crossed(const Vec3& a, const Vec3& b) -> Vec3 {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
auto dotted(const Vec3& a, const Vec3& b) -> double { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

// Orbits of a body with mu = 1: every conic, the parabola and its neighbourhood, the circle.
auto orbits() -> fuzz::Domain<State> {
    return {.draw = [](fuzz::Source& s) {
        const double r = std::pow(10.0, uniform(s, -0.3, 0.5));
        State out;
        out.r = times_of(r, direction(s));
        const double escape = std::sqrt(2.0 / r);
        const auto kind = s.below(8);
        if (kind <= 1) {  // circular, or nearly so
            const Vec3 n = crossed(out.r, direction(s));
            out.v = times_of(std::sqrt(1.0 / r) / length(n) * (kind == 0 ? 1.0 : 1.0 + 1e-9), n);
            return out;
        }
        if (kind == 2) {  // parabolic to rounding
            out.v = times_of(escape * (1.0 + uniform(s, -1e-12, 1e-12)), direction(s));
            return out;
        }
        out.v = times_of(escape * uniform(s, 0.05, 1.8), direction(s));
        return out;
    }};
}

// The same, and what a caller should not pass.
auto any_states() -> fuzz::Domain<State> {
    return {.draw = [](fuzz::Source& s) {
        State out = orbits().draw(s);
        switch (s.below(12)) {
            case 0: out.v = times_of(uniform(s, -2.0, 2.0), out.r); break;  // rectilinear
            case 1: out.r = {}; break;
            case 2: out.v = {}; break;
            case 3: out.r[s.below(3)] = fuzz::any_real().draw(s); break;
            case 4: out.v[s.below(3)] = fuzz::any_real().draw(s); break;
            case 5: out.r = times_of(1e250, out.r); break;
            default: break;
        }
        return out;
    }};
}

auto vectors() -> fuzz::Domain<Vec3> {
    return {.draw = [](fuzz::Source& s) {
        Vec3 out = times_of(std::pow(10.0, uniform(s, -0.3, 0.7)), direction(s));
        if (s.chance(0.1)) {
            out[s.below(3)] = fuzz::any_real().draw(s);
        }
        if (s.chance(0.03)) {
            out = {};
        }
        return out;
    }};
}

auto eccentricities() -> fuzz::Domain<double> {
    return {.draw = [](fuzz::Source& s) {
        switch (s.below(8)) {
            case 0: return 1.0;
            case 1: return 1.0 - std::ldexp(1.0, -static_cast<int>(1 + s.below(52)));
            case 2: return 1.0 + std::ldexp(1.0, -static_cast<int>(1 + s.below(52)));
            case 3: return 0.0;
            case 4: return std::pow(10.0, uniform(s, 0.0, 4.0));
            default: return uniform(s, 0.0, 2.0);
        }
    }};
}

auto anomalies() -> fuzz::Domain<double> {
    return fuzz::mixed(fuzz::magnitudes(-12.0, 0.7, true), fuzz::magnitudes(0.7, 6.0, true), 0.15);
}

auto positive() -> fuzz::Domain<double> {
    return fuzz::mixed(fuzz::magnitudes(-2.0, 2.0), fuzz::any_real(), 0.1);
}
auto spans() -> fuzz::Domain<double> {
    return fuzz::mixed(fuzz::magnitudes(-3.0, 1.3, true), fuzz::any_real(), 0.1);
}
auto gravities() -> fuzz::Domain<double> {
    return fuzz::mixed(fuzz::one_of(std::vector{1.0}), fuzz::any_real(), 0.05);
}
auto small_int(int lo, int hi) -> fuzz::Domain<int> {
    return fuzz::mapped(fuzz::integers(lo, hi), [](std::int64_t v) { return static_cast<int>(v); });
}

auto elements() -> fuzz::Domain<ClassicalElements> {
    return {.draw = [](fuzz::Source& s) {
        ClassicalElements el{std::pow(10.0, uniform(s, -0.5, 0.5)), eccentricities().draw(s),
                             uniform(s, 0.0, kPi), uniform(s, -kPi, kPi), uniform(s, -kPi, kPi),
                             uniform(s, -kPi, kPi)};
        if (s.chance(0.15)) {
            el.i = s.chance(0.5) ? 0.0 : kPi;
        }
        if (s.chance(0.1)) {
            const double bad = fuzz::any_real().draw(s);
            switch (s.below(6)) {
                case 0: el.p = bad; break;
                case 1: el.e = bad; break;
                case 2: el.i = bad; break;
                case 3: el.raan = bad; break;
                case 4: el.argp = bad; break;
                default: el.nu = bad; break;
            }
        }
        return el;
    }};
}

auto flat(const State& s) -> std::vector<double> {
    return {s.r[0], s.r[1], s.r[2], s.v[0], s.v[1], s.v[2]};
}
auto largest(const Matrix6& m) -> double {
    double out = 0.0;
    for (const auto& row : m) {
        for (const double v : row) {
            out = std::max(out, std::abs(v));
        }
    }
    return out;
}
auto size_of(const State& s) -> double { return std::max(length(s.r), length(s.v)); }
auto state_gap(const State& a, const State& b) -> double {
    return std::max(length(minus(a.r, b.r)), length(minus(a.v, b.v)));
}
auto momentum(const State& s) -> Vec3 { return crossed(s.r, s.v); }
auto periapsis(const State& s) -> double {
    const double h = length(momentum(s));
    const double energy = 0.5 * dotted(s.v, s.v) - 1.0 / length(s.r);
    const double e = std::sqrt(std::max(0.0, 1.0 + 2.0 * energy * h * h));
    return h * h / (1.0 + e);
}
auto rotated(const Vec3& a, double angle, const Vec3& axis) -> Vec3 {
    // Rodrigues.
    const Vec3 k = times_of(1.0 / length(axis), axis);
    const Vec3 c = crossed(k, a);
    const double along = dotted(k, a) * (1.0 - std::cos(angle));
    return {a[0] * std::cos(angle) + c[0] * std::sin(angle) + k[0] * along,
            a[1] * std::cos(angle) + c[1] * std::sin(angle) + k[1] * along,
            a[2] * std::cos(angle) + c[2] * std::sin(angle) + k[2] * along};
}

// --- Laws ----------------------------------------------------------------------------------------

auto kepler_inverts(double mean, double e) -> fuzz::Verdict {
    const auto x = eccentric_from_mean(mean, e);
    if (!x) {
        return "Kepler's equation was not solved: " + std::string{to_string_view(x.error())};
    }
    const auto back = mean_from_eccentric(*x, e);
    if (!back) {
        return "the solution has no mean anomaly";
    }
    // dM for a rounding of x, plus the rounding of M itself.
    double slope = 1.0;
    if (e < 1.0) {
        slope = std::abs(1.0 - e * std::cos(*x));
    } else if (e == 1.0) {
        slope = 1.0 + *x * *x;
    } else {
        slope = std::abs(e * std::cosh(*x) - 1.0);
    }
    const double allowed = 6e-16 * (std::abs(mean) + slope * std::abs(*x));
    return std::abs(*back - mean) <= allowed
               ? fuzz::pass()
               : fuzz::Verdict{std::format("M comes back as {} (allowed {})", *back, allowed)};
}

auto anomaly_round_trip(double nu, double e) -> fuzz::Verdict {
    const auto x = eccentric_from_true(nu, e);
    if (!x) {
        return fuzz::skip();
    }
    const auto back = true_from_eccentric(*x, e);
    if (!back) {
        return "the anomaly has no true anomaly";
    }
    return fuzz::agree(*back, nu, 1e-12, std::max(std::abs(nu), 1e-300));
}

auto stumpff_identities(double z) -> fuzz::Verdict {
    const auto c = stumpff(z);
    if (!c || std::abs(z) > 1e4) {
        return fuzz::skip();
    }
    if (auto v = fuzz::agree(c->c0 + z * c->c2, 1.0, 1e-13, 1.0 + std::abs(c->c0))) {
        return v;
    }
    return fuzz::agree(c->c1 + z * c->c3, 1.0, 1e-13, 1.0 + std::abs(c->c1));
}

auto conserves(const State& s, double dt) -> fuzz::Verdict {
    const auto end = propagate(s, dt, 1.0);
    if (!end) {
        return fuzz::skip();
    }
    const auto energy = [](const State& x) { return 0.5 * dotted(x.v, x.v) - 1.0 / length(x.r); };
    const auto scale = [](const State& x) { return 0.5 * dotted(x.v, x.v) + 1.0 / length(x.r); };
    if (std::abs(energy(*end) - energy(s)) > 1e-12 * std::max(scale(s), scale(*end))) {
        return std::format("energy {} became {}", energy(s), energy(*end));
    }
    const double size = length(s.r) * length(s.v) + length(end->r) * length(end->v);
    if (length(minus(momentum(*end), momentum(s))) > 1e-12 * size) {
        return "angular momentum changed";
    }
    return fuzz::pass();
}

// Out and back, and in two legs: the error allowed is what rounding of the states becomes.
auto there_and_back(const State& s, double dt) -> fuzz::Verdict {
    const auto out = propagate_with_transition(s, dt, 1.0);
    if (!out) {
        return fuzz::skip();
    }
    const auto back = propagate_with_transition(out->state, -dt, 1.0);
    if (!back) {
        return fuzz::skip();
    }
    const double allowed = 1e-13 * (1.0 + largest(back->transition)) *
                           (size_of(out->state) + size_of(s) * (1.0 + largest(out->transition)) * 0.01);
    return state_gap(back->state, s) <= allowed
               ? fuzz::pass()
               : fuzz::Verdict{std::format("missed the start by {} (allowed {})",
                                           state_gap(back->state, s), allowed)};
}

auto two_legs(const State& s, double a, double b) -> fuzz::Verdict {
    const auto first = propagate_with_transition(s, a, 1.0);
    const auto whole = propagate_with_transition(s, a + b, 1.0);
    if (!first || !whole) {
        return fuzz::skip();
    }
    const auto second = propagate_with_transition(first->state, b, 1.0);
    if (!second) {
        return fuzz::skip();
    }
    const double allowed = 1e-12 * (1.0 + largest(second->transition)) *
                           (size_of(first->state) + size_of(s) * (1.0 + largest(first->transition)) * 0.01 +
                            size_of(whole->state));
    return state_gap(second->state, whole->state) <= allowed
               ? fuzz::pass()
               : fuzz::Verdict{std::format("two legs differ by {} (allowed {})",
                                           state_gap(second->state, whole->state), allowed)};
}

// Time reversal, rotation and change of units.
auto symmetries(const State& s, double dt, const Vec3& axis, double angle, double unit) -> fuzz::Verdict {
    if (!(length(axis) > 0.0) || !std::isfinite(length(axis))) {
        return fuzz::skip();
    }
    const auto end = propagate_with_transition(s, dt, 1.0);
    if (!end) {
        return fuzz::skip();
    }
    const double allowed = 1e-12 * (1.0 + largest(end->transition)) * (size_of(s) + size_of(end->state));
    const auto reversed = propagate({s.r, times_of(-1.0, s.v)}, -dt, 1.0);
    if (!reversed || state_gap({reversed->r, times_of(-1.0, reversed->v)}, end->state) > allowed) {
        return "time reversal";
    }
    const auto turned = propagate({rotated(s.r, angle, axis), rotated(s.v, angle, axis)}, dt, 1.0);
    if (!turned || state_gap(*turned, {rotated(end->state.r, angle, axis),
                                       rotated(end->state.v, angle, axis)}) > allowed) {
        return "rotation";
    }
    // Lengths times `unit`, times unchanged: mu scales as unit^3.
    const auto grown = propagate({times_of(unit, s.r), times_of(unit, s.v)}, dt, unit * unit * unit);
    if (!grown || state_gap({times_of(1.0 / unit, grown->r), times_of(1.0 / unit, grown->v)},
                            end->state) > allowed) {
        return "scaling";
    }
    return fuzz::pass();
}

auto transition_matches_differences(const State& s, double dt) -> fuzz::Verdict {
    const auto analytic = propagate_with_transition(s, dt, 1.0);
    if (!analytic || periapsis(s) < 0.1 || std::abs(dt) > 10.0 || largest(analytic->transition) > 1e3) {
        return fuzz::skip();
    }
    const double step = 1e-6;
    for (std::size_t j = 0; j < 6; ++j) {
        State up = s;
        State down = s;
        (j < 3 ? up.r : up.v).at(j % 3) += step;
        (j < 3 ? down.r : down.v).at(j % 3) -= step;
        const auto a = propagate(up, dt, 1.0);
        const auto b = propagate(down, dt, 1.0);
        if (!a || !b) {
            return fuzz::skip();
        }
        const auto high = flat(*a);
        const auto low = flat(*b);
        for (std::size_t i = 0; i < 6; ++i) {
            const double numeric = (high.at(i) - low.at(i)) / (2.0 * step);
            const double got = analytic->transition.at(i).at(j);
            if (std::abs(got - numeric) > 2e-5 * (1.0 + largest(analytic->transition))) {
                return std::format("entry {} {}: {} against {}", i, j, got, numeric);
            }
        }
    }
    return fuzz::pass();
}

// Phi^T J Phi = J.
auto transition_is_symplectic(const State& s, double dt) -> fuzz::Verdict {
    const auto p = propagate_with_transition(s, dt, 1.0);
    if (!p) {
        return fuzz::skip();
    }
    const Matrix6& m = p->transition;
    const double size = largest(m);
    for (std::size_t a = 0; a < 6; ++a) {
        for (std::size_t b = 0; b < 6; ++b) {
            double sum = 0.0;
            for (std::size_t k = 0; k < 3; ++k) {
                sum += m.at(k).at(a) * m.at(3 + k).at(b) - m.at(3 + k).at(a) * m.at(k).at(b);
            }
            const double expected = a < 3 && b == a + 3 ? 1.0 : (a >= 3 && b + 3 == a ? -1.0 : 0.0);
            // Near periapsis the orbit itself magnifies rounding.
            if (std::abs(sum - expected) > 1e-12 * (1.0 + size * size) / std::min(1.0, periapsis(s))) {
                return std::format("J entry {} {} is {} (largest {})", a, b, sum, size);
            }
        }
    }
    return fuzz::pass();
}

auto classical_round_trip(const State& s) -> fuzz::Verdict {
    const auto el = classical_from_state(s, 1.0);
    if (!el) {
        return fuzz::skip();
    }
    const auto back = state_from_classical(*el, 1.0);
    if (!back) {
        return "the elements give no state: " + std::string{to_string_view(back.error())};
    }
    // r = p / (1 + e cos nu) loses digits as r / p grows.
    const double allowed = 2e-11 * (1.0 + length(s.r) / el->p);
    return length(minus(back->r, s.r)) <= allowed * length(s.r) &&
                   length(minus(back->v, s.v)) <= allowed * (length(s.v) + 1.0 / std::sqrt(el->p))
               ? fuzz::pass()
               : fuzz::Verdict{std::format("came back {} away", state_gap(*back, s))};
}

auto equinoctial_round_trip(const State& s) -> fuzz::Verdict {
    const auto el = equinoctial_from_state(s, 1.0);
    if (!el) {
        return fuzz::skip();
    }
    const auto back = state_from_equinoctial(*el, 1.0);
    if (!back) {
        return "the elements give no state";
    }
    const double allowed = 2e-11 * (1.0 + length(s.r) / el->p) * (1.0 + el->h * el->h + el->k * el->k);
    return length(minus(back->r, s.r)) <= allowed * length(s.r) &&
                   length(minus(back->v, s.v)) <= allowed * (length(s.v) + 1.0 / std::sqrt(el->p))
               ? fuzz::pass()
               : fuzz::Verdict{std::format("came back {} away", state_gap(*back, s))};
}

auto delaunay_round_trip(const State& s) -> fuzz::Verdict {
    const auto el = classical_from_state(s, 1.0);
    if (!el || !(el->e < 0.99) || el->e < 1e-3 || std::sin(el->i) < 1e-3) {
        return fuzz::skip();
    }
    const auto d = delaunay_from_classical(*el, 1.0);
    if (!d) {
        return "no Delaunay variables";
    }
    const auto back = classical_from_delaunay(*d, 1.0);
    if (!back) {
        return "the variables give no elements";
    }
    const auto a = state_from_classical(*back, 1.0);
    return a && state_gap(*a, s) <= 1e-7 * (size_of(s) + 1.0 / std::sqrt(el->p))
               ? fuzz::pass()
               : fuzz::Verdict{"came back elsewhere"};
}

auto lambert_arrives(const Vec3& r1, const Vec3& r2, double tof, bool retrograde) -> fuzz::Verdict {
    const auto found = lambert(r1, r2, tof, 1.0, 4, retrograde);
    if (!found) {
        return fuzz::skip();
    }
    if (found->size() % 2 != 1) {
        return "solutions with revolutions come in pairs";
    }
    for (const LambertSolution& s : *found) {
        const auto end = propagate_with_transition({r1, s.v1}, tof, 1.0);
        if (!end) {
            // A transfer of a very long time can be a nearly rectilinear orbit.
            continue;
        }
        const double allowed =
            1e-11 * (1.0 + largest(end->transition)) * (length(r1) + length(r2) + length(s.v1) + length(s.v2));
        if (length(minus(end->state.r, r2)) > allowed || length(minus(end->state.v, s.v2)) > allowed) {
            return std::format("{} revolutions, branch {}: misses by {}", s.revolutions, s.branch,
                               length(minus(end->state.r, r2)));
        }
        const double h_z = r1[0] * s.v1[1] - r1[1] * s.v1[0];
        const Vec3 n = crossed(r1, r2);
        if (std::abs(n[2]) > 1e-9 * length(n) && (h_z < 0.0) != retrograde) {
            return "goes the wrong way round";
        }
    }
    return fuzz::pass();
}

// A piece of an orbit is a solution of the problem of its ends.
auto lambert_finds_the_orbit(const State& s, double dt) -> fuzz::Verdict {
    const double tof = std::abs(dt);
    const auto end = propagate_with_transition(s, tof, 1.0);
    if (!end || !(tof > 1e-3)) {
        return fuzz::skip();
    }
    const Vec3 n = crossed(s.r, end->state.r);
    if (!(length(n) > 1e-3 * length(s.r) * length(end->state.r))) {
        return fuzz::skip();
    }
    const bool retrograde = momentum(s)[2] < 0.0;
    const auto found = lambert(s.r, end->state.r, tof, 1.0, 40, retrograde);
    if (!found) {
        return "refused: " + std::string{to_string_view(found.error())};
    }
    const double energy = 0.5 * dotted(s.v, s.v) - 1.0 / length(s.r);
    const double turns = energy < 0.0 ? tof * std::pow(-2.0 * energy, 1.5) / (2.0 * kPi) : 0.0;
    if (turns > 30.0) {
        return fuzz::skip();
    }
    // The sensitivity of the velocity to the end position.
    const double allowed = 1e-6 * (length(s.v) + 1.0);
    return std::ranges::any_of(*found, [&](const auto& k) { return length(minus(k.v1, s.v)) <= allowed; })
               ? fuzz::pass()
               : fuzz::Verdict{"the orbit is not among the solutions"};
}

auto lambert_reverses(const Vec3& r1, const Vec3& r2, double tof) -> fuzz::Verdict {
    const Vec3 n = crossed(r1, r2);
    if (!(std::abs(n[2]) > 1e-3 * length(r1) * length(r2))) {
        return fuzz::skip();
    }
    const auto there = lambert(r1, r2, tof, 1.0, 0, false);
    const auto back = lambert(r2, r1, tof, 1.0, 0, true);
    if (!there || !back) {
        return fuzz::skip();
    }
    const Vec3& a = there->front().v1;
    const Vec3& b = back->front().v2;
    return length({a[0] + b[0], a[1] + b[1], a[2] + b[2]}) <= 1e-9 * (length(a) + length(b) + 1.0)
               ? fuzz::pass()
               : fuzz::Verdict{"the way back is not the reverse"};
}

auto relative_motion_composes(const State& chief, double a, double b) -> fuzz::Verdict {
    const auto first = relative_transition(chief, a, 1.0);
    const auto middle = propagate(chief, a, 1.0);
    const auto whole = relative_transition(chief, a + b, 1.0);
    if (!first || !middle || !whole || periapsis(chief) < 0.1) {
        return fuzz::skip();
    }
    const auto second = relative_transition(*middle, b, 1.0);
    if (!second) {
        return fuzz::skip();
    }
    const double size = (1.0 + largest(*first)) * (1.0 + largest(*second));
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) {
            double sum = 0.0;
            for (std::size_t k = 0; k < 6; ++k) {
                sum += second->at(i).at(k) * first->at(k).at(j);
            }
            if (std::abs(sum - whole->at(i).at(j)) > 1e-9 * size) {
                return std::format("entry {} {}: {} against {}", i, j, sum, whole->at(i).at(j));
            }
        }
    }
    return fuzz::pass();
}

auto bielliptic_at_the_edge_is_hohmann(double r1, double r2) -> fuzz::Verdict {
    const auto h = hohmann(r1, r2, 1.0);
    const auto b = bielliptic(r1, r2, std::max(r1, r2), 1.0);
    if (!h || !b) {
        return fuzz::skip();
    }
    return fuzz::agree(h->total, b->total, 1e-9, h->total + 1e-6 / std::sqrt(std::min(r1, r2)));
}

auto flyby_turns(const Vec3& v, double rp, double angle) -> fuzz::Verdict {
    const auto out = flyby(v, rp, angle, {0.0, 0.0, 1.0}, 1.0);
    if (!out) {
        return fuzz::skip();
    }
    const double speed = length(v);
    const auto turn = turn_angle(speed, rp, 1.0);
    if (auto verdict = fuzz::agree(length(*out), speed, 1e-13)) {
        return verdict;
    }
    return fuzz::agree(dotted(times_of(1.0 / speed, *out), times_of(1.0 / speed, v)),
                       std::cos(turn.value_or(0.0)), 1e-12, 1.0);
}

auto shadow_is_a_fraction(const Vec3& satellite, const Vec3& sun, double body, double star) -> fuzz::Verdict {
    const Vec3 far = times_of(50.0, sun);
    const auto f = shadow_fraction(satellite, far, body, star);
    if (!f) {
        return fuzz::skip();
    }
    if (!(*f >= 0.0 && *f <= 1.0)) {
        return std::format("{}", *f);
    }
    const Vec3 axis{1.0, 2.0, 3.0};
    const auto g = shadow_fraction(rotated(satellite, 1.0, axis), rotated(far, 1.0, axis), body, star);
    // The fraction is steep in the angles at contact, as a square root.
    return g && std::abs(*g - *f) <= 1e-5 ? fuzz::pass() : fuzz::Verdict{"not invariant under rotation"};
}

auto walker_is_a_pattern(int per, int planes, int phase) -> fuzz::Verdict {
    const auto w = walker(per * planes, planes, phase, false);
    if (!w) {
        return fuzz::skip();
    }
    std::set<std::pair<int, long long>> places;
    for (const WalkerSlot& s : *w) {
        places.insert({s.plane, std::llround(s.argument_of_latitude * 1e9)});
    }
    return places.size() == static_cast<std::size_t>(per * planes) ? fuzz::pass()
                                                                    : fuzz::Verdict{"two satellites meet"};
}

auto repeat_closes(int revolutions, int days, double e, double i) -> fuzz::Verdict {
    const double rotation = 7.292115e-5;
    const double mu = 398600.4418;
    const auto a = repeat_ground_track(revolutions, days, e, i, rotation, mu, 0.0010826, 6378.0);
    if (!a) {
        return fuzz::skip();
    }
    const auto r = j2_secular_rates(*a, e, i, mu, 0.0010826, 6378.0);
    return r ? fuzz::agree(revolutions * (rotation - r->raan), days * (r->argp + r->mean_anomaly), 1e-12)
             : fuzz::Verdict{"no rates"};
}

auto synchronous_rate(double a, double e, double rate) -> fuzz::Verdict {
    const auto i = sun_synchronous_inclination(a, e, rate, 1.0, 0.001, 1.0);
    if (!i) {
        return fuzz::skip();
    }
    const auto r = j2_secular_rates(a, e, *i, 1.0, 0.001, 1.0);
    return r ? fuzz::agree(r->raan, rate, 1e-12, std::abs(rate) + 1e-12) : fuzz::Verdict{"no rates"};
}

auto phasing_meets(double lead, int turns) -> fuzz::Verdict {
    const auto p = phasing(1.0, lead, turns, 1.0);
    if (!p) {
        return fuzz::skip();
    }
    // The target, at angle lead + t, is at the burn point after the manoeuvre.
    return std::abs(std::remainder(lead + p->time, 2.0 * kPi)) <= 1e-9 * (1.0 + std::abs(lead) + p->time)
               ? fuzz::pass()
               : fuzz::Verdict{"they do not meet"};
}

}  // namespace

// Equal speeds need no impulse, and the radius found turns the velocity by the angle asked for;
// with unequal speeds the impulse is the difference of the periapsis speeds.
auto powered_turns(const Vec3& a, const Vec3& b, double mu) -> fuzz::Verdict {
    const double va = std::hypot(a[0], a[1], a[2]);
    const double vb = std::hypot(b[0], b[1], b[2]);
    if (!(va > 1e-2 && va < 1e2 && vb > 1e-2 && vb < 1e2 && mu > 1e-3 && mu < 1e3)) {
        return fuzz::skip();
    }
    const Vec3 same{b[0] * va / vb, b[1] * va / vb, b[2] * va / vb};
    const auto f = powered_flyby(a, same, mu);
    if (!f || !(f->turn > 1e-4 && f->turn < 3.0)) {
        return fuzz::skip();
    }
    const auto turn = turn_angle(va, f->periapsis, mu);
    if (!turn || std::abs(*turn - f->turn) > 1e-9) {
        return "the radius does not give the turn";
    }
    if (f->delta_v > 1e-9 * va) {
        return "impulse for equal speeds";
    }
    const auto unequal = powered_flyby(a, b, mu);
    if (!unequal) {
        return "lost";
    }
    const double escape = 2.0 * mu / unequal->periapsis;
    const double expected = std::abs(std::sqrt(vb * vb + escape) - std::sqrt(va * va + escape));
    return std::abs(unequal->delta_v - expected) <= 1e-8 * (1.0 + std::sqrt(escape) + va + vb)
               ? fuzz::pass()
               : fuzz::Verdict{"impulse"};
}

auto main() -> int {
    fuzz::Suite suite("nimblecas.astrodynamics", 600);
    const auto es = eccentricities();
    const auto real = anomalies();
    const auto pos = positive();
    const auto any = fuzz::any_real();
    const auto mu = gravities();

    suite.function("eccentric_from_mean", eccentric_from_mean, fuzz::mixed(real, any, 0.1), fuzz::mixed(es, any, 0.05))
        .function("mean_from_eccentric", mean_from_eccentric, fuzz::mixed(real, any, 0.1), fuzz::mixed(es, any, 0.05))
        .function("true_from_eccentric", true_from_eccentric, fuzz::mixed(real, any, 0.1), fuzz::mixed(es, any, 0.05))
        .function("eccentric_from_true", eccentric_from_true, fuzz::mixed(fuzz::reals(-3.2, 3.2), any, 0.1), es)
        .function("true_from_mean", true_from_mean, fuzz::mixed(real, any, 0.1), es)
        .function("mean_from_true", mean_from_true, fuzz::mixed(fuzz::reals(-3.2, 3.2), any, 0.1), es)
        .function("stumpff",
                  [](double z) -> Result<std::vector<double>> {
                      return stumpff(z).transform(
                          [](const Stumpff& c) { return std::vector{c.c0, c.c1, c.c2, c.c3}; });
                  },
                  fuzz::mixed(fuzz::magnitudes(-8.0, 6.0, true), any, 0.2))
        .function("state_from_classical", state_from_classical, elements(), mu)
        .function("classical_from_state",
                  [](const State& s, double m) -> Result<std::vector<double>> {
                      return classical_from_state(s, m).transform([](const ClassicalElements& e) {
                          return std::vector{e.p, e.e, e.i, e.raan, e.argp, e.nu};
                      });
                  },
                  any_states(), mu)
        .function("state_from_equinoctial",
                  [](const std::vector<double>& x, double m) {
                      return state_from_equinoctial({x.at(0), x.at(1), x.at(2), x.at(3), x.at(4), x.at(5)}, m);
                  },
                  fuzz::vectors_of(fuzz::mixed(fuzz::reals(-2.0, 2.0), any, 0.1), 6, 6), mu)
        .function("equinoctial_from_state",
                  [](const State& s, double m) -> Result<std::vector<double>> {
                      return equinoctial_from_state(s, m).transform([](const EquinoctialElements& e) {
                          return std::vector{e.p, e.f, e.g, e.h, e.k, e.l};
                      });
                  },
                  any_states(), mu)
        .function("delaunay_from_classical",
                  [](const ClassicalElements& el, double m) -> Result<std::vector<double>> {
                      return delaunay_from_classical(el, m).transform([](const DelaunayElements& d) {
                          return std::vector{d.l, d.g, d.h, d.big_l, d.big_g, d.big_h};
                      });
                  },
                  elements(), mu)
        .function("classical_from_delaunay",
                  [](const std::vector<double>& x, double m) -> Result<std::vector<double>> {
                      return classical_from_delaunay({x.at(0), x.at(1), x.at(2), x.at(3), x.at(4), x.at(5)}, m)
                          .transform([](const ClassicalElements& e) {
                              return std::vector{e.p, e.e, e.i, e.raan, e.argp, e.nu};
                          });
                  },
                  fuzz::vectors_of(fuzz::mixed(fuzz::reals(0.0, 3.0), any, 0.1), 6, 6), mu)
        .function("propagate",
                  [](const State& s, double dt, double m) { return propagate(s, dt, m).transform(flat); },
                  any_states(), spans(), mu)
        .function("propagate_with_transition",
                  [](const State& s, double dt, double m) -> Result<std::vector<double>> {
                      return propagate_with_transition(s, dt, m).transform([](const Propagation& p) {
                          auto out = flat(p.state);
                          for (const auto& row : p.transition) {
                              out.insert(out.end(), row.begin(), row.end());
                          }
                          return out;
                      });
                  },
                  any_states(), spans(), mu)
        .function("lambert",
                  [](const Vec3& a, const Vec3& b, double t, int revs, bool retro)
                      -> Result<std::vector<double>> {
                      return lambert(a, b, t, 1.0, revs, retro).transform([](const auto& found) {
                          std::vector<double> out;
                          for (const LambertSolution& s : found) {
                              out.insert(out.end(), s.v1.begin(), s.v1.end());
                              out.insert(out.end(), s.v2.begin(), s.v2.end());
                          }
                          return out;
                      });
                  },
                  vectors(), vectors(), fuzz::mixed(fuzz::magnitudes(-6.0, 4.0), any, 0.1), small_int(-1, 6),
                  fuzz::Arbitrary<bool>::make())
        .function("hohmann",
                  [](double a, double b, double m) {
                      return hohmann(a, b, m).transform([](const Transfer& t) {
                          return std::array{t.first, t.second, t.total, t.time};
                      });
                  },
                  pos, pos, pos)
        .function("bielliptic",
                  [](double a, double b, double c, double m) {
                      return bielliptic(a, b, c, m).transform([](const Transfer& t) {
                          return std::array{t.first, t.second, t.third, t.total, t.time};
                      });
                  },
                  pos, pos, fuzz::mixed(fuzz::magnitudes(1.0, 4.0), any, 0.2), pos)
        .function("combined_maneuver", combined_maneuver, pos, pos, any)
        .function("plane_change", plane_change, pos, any)
        .function("phasing",
                  [](double r, double lead, int turns, double m) {
                      return phasing(r, lead, turns, m).transform([](const Transfer& t) {
                          return std::array{t.first, t.second, t.total, t.time};
                      });
                  },
                  pos, fuzz::mixed(fuzz::reals(-4.0, 4.0), any, 0.1), small_int(-1, 30), pos)
        .function("sphere_of_influence", sphere_of_influence, pos, pos, pos)
        .function("hyperbolic_impulse", hyperbolic_impulse, pos, pos, fuzz::mixed(fuzz::reals(0.0, 1.0), any, 0.2), pos)
        .function("turn_angle", turn_angle, pos, pos, pos)
        .function("flyby", flyby, vectors(), pos, any, vectors(), pos)
        .function("synodic_period", synodic_period, pos, pos, pos)
        .function("hohmann_phase_angle", hohmann_phase_angle, fuzz::mixed(pos, any, 0.2), fuzz::mixed(pos, any, 0.2))
        .function("powered_flyby",
                  [](const Vec3& a, const Vec3& b, double mu) {
                      return powered_flyby(a, b, mu).transform(
                          [](const PoweredFlyby& f) { return std::array{f.periapsis, f.delta_v, f.turn}; });
                  },
                  vectors(), vectors(), pos)
        .function("gravity_assist_tour",
                  [](const State& a, const State& b, const State& c, double first, double second) {
                      const auto body = [](const State& s) {
                          return [&s](double t) { return propagate(s, t, 1.0); };
                      };
                      const std::array<Encounter, 3> met{Encounter{body(a), 0.0, 0.01},
                                                         Encounter{body(b), first, 0.01},
                                                         Encounter{body(c), first + second, 0.01}};
                      return gravity_assist_tour(met, 1.0).transform([](const Tour& t) {
                          return std::array{t.departure_v_infinity, t.arrival_v_infinity};
                      });
                  },
                  any_states(), any_states(), any_states(), fuzz::mixed(fuzz::reals(0.1, 10.0), any, 0.1),
                  fuzz::mixed(fuzz::reals(0.1, 10.0), any, 0.1))
        .law("a flyby turns by what its periapsis says", powered_turns, vectors(), vectors(), pos)
        .function("porkchop",
                  [](const State& a, const State& b, const std::vector<double>& out,
                     const std::vector<double>& in) -> Result<std::vector<double>> {
                      const auto from = [&a](double t) { return propagate(a, t, 1.0); };
                      const auto to = [&b](double t) { return propagate(b, t, 1.0); };
                      return porkchop(from, to, out, in, 1.0).transform([](const auto& grid) {
                          std::vector<double> values;
                          for (const PorkchopPoint& p : grid) {
                              values.push_back(p.c3);
                              values.push_back(p.v_infinity);
                          }
                          return values;
                      });
                  },
                  any_states(), any_states(), fuzz::vectors_of(spans(), 0, 3), fuzz::vectors_of(spans(), 0, 3))
        .function("clohessy_wiltshire", clohessy_wiltshire, pos, fuzz::mixed(spans(), any, 0.1))
        .function("relative_transition", relative_transition, any_states(), spans(), mu)
        .function("sub_point",
                  [](const Vec3& r, double a) {
                      return sub_point(r, a).transform(
                          [](const SubPoint& p) { return std::array{p.latitude, p.longitude, p.radius}; });
                  },
                  vectors(), any)
        .function("shadow_fraction", shadow_fraction, vectors(), vectors(), pos, pos)
        .function("line_of_sight", line_of_sight, vectors(), vectors(), fuzz::mixed(pos, any, 0.2))
        .function("coverage_angle", coverage_angle, pos, fuzz::mixed(fuzz::reals(0.0, 1.6), any, 0.2), pos)
        .function("j2_secular_rates",
                  [](double a, double e, double i, double m) {
                      return j2_secular_rates(a, e, i, m, 0.001, 1.0).transform([](const SecularRates& r) {
                          return std::array{r.raan, r.argp, r.mean_anomaly};
                      });
                  },
                  pos, fuzz::mixed(fuzz::reals(0.0, 1.0), any, 0.2), any, pos)
        .function("sun_synchronous_inclination", sun_synchronous_inclination, pos,
                  fuzz::mixed(fuzz::reals(0.0, 1.0), any, 0.2), fuzz::mixed(fuzz::magnitudes(-6.0, -2.0, true), any, 0.2),
                  pos, fuzz::mixed(fuzz::reals(-0.01, 0.01), any, 0.2), pos)
        .function("repeat_ground_track", repeat_ground_track, small_int(-1, 40), small_int(-1, 3),
                  fuzz::mixed(fuzz::reals(0.0, 1.0), any, 0.2), fuzz::mixed(fuzz::reals(0.0, 3.14), any, 0.2), pos,
                  fuzz::mixed(fuzz::magnitudes(4.0, 6.0), any, 0.2), fuzz::mixed(fuzz::reals(-0.01, 0.01), any, 0.2),
                  fuzz::mixed(fuzz::magnitudes(3.0, 4.0), any, 0.2))
        .function("walker",
                  [](int total, int planes, int phase, bool star) -> Result<std::vector<double>> {
                      return walker(total, planes, phase, star).transform([](const auto& w) {
                          std::vector<double> out;
                          for (const WalkerSlot& s : w) {
                              out.push_back(s.raan);
                              out.push_back(s.argument_of_latitude);
                          }
                          return out;
                      });
                  },
                  small_int(-2, 48), small_int(-2, 12), small_int(-2, 12), fuzz::Arbitrary<bool>::make());

    const auto orbit = orbits();
    const auto span = fuzz::magnitudes(-3.0, 1.3, true);
    suite.law("kepler_inverts", kepler_inverts, real, es)
        .law("anomaly_round_trip", anomaly_round_trip, fuzz::reals(-3.14, 3.14), es)
        .law("stumpff_identities", stumpff_identities, fuzz::magnitudes(-8.0, 3.0, true))
        .law("conserves", conserves, orbit, fuzz::magnitudes(-3.0, 3.0, true))
        .law("there_and_back", there_and_back, orbit, span)
        .law("two_legs", two_legs, orbit, span, span)
        .law("symmetries", symmetries, orbit, span, vectors(), fuzz::reals(-3.0, 3.0), fuzz::magnitudes(-3.0, 3.0))
        .law("transition_matches_differences", transition_matches_differences, orbit, span)
        .law("transition_is_symplectic", transition_is_symplectic, orbit, span)
        .law("classical_round_trip", classical_round_trip, orbit)
        .law("equinoctial_round_trip", equinoctial_round_trip, orbit)
        .law("delaunay_round_trip", delaunay_round_trip, orbit)
        .law("lambert_arrives", lambert_arrives, vectors(), vectors(), fuzz::magnitudes(-2.0, 2.5),
             fuzz::Arbitrary<bool>::make())
        .law("lambert_finds_the_orbit", lambert_finds_the_orbit, orbit, span)
        .law("lambert_reverses", lambert_reverses, vectors(), vectors(), fuzz::magnitudes(-2.0, 2.0))
        .law("relative_motion_composes", relative_motion_composes, orbit, span, span)
        .law("bielliptic_at_the_edge_is_hohmann", bielliptic_at_the_edge_is_hohmann, fuzz::magnitudes(-3.0, 3.0),
             fuzz::magnitudes(-3.0, 3.0))
        .law("flyby_turns", flyby_turns, vectors(), fuzz::magnitudes(-3.0, 3.0), fuzz::reals(-4.0, 4.0))
        .law("shadow_is_a_fraction", shadow_is_a_fraction, vectors(), vectors(), fuzz::magnitudes(-2.0, 0.0),
             fuzz::magnitudes(-2.0, 0.0))
        .law("walker_is_a_pattern", walker_is_a_pattern, small_int(1, 12), small_int(1, 12), small_int(0, 11))
        .law("repeat_closes", repeat_closes, small_int(1, 200), small_int(1, 14), fuzz::reals(0.0, 0.05),
             fuzz::reals(0.0, 3.14))
        .law("synchronous_rate", synchronous_rate, fuzz::reals(1.0, 3.0), fuzz::reals(0.0, 0.3),
             fuzz::magnitudes(-6.0, -3.0, true))
        .law("phasing_meets", phasing_meets, fuzz::reals(-8.0, 8.0), small_int(1, 40));
    return suite.run();
}
