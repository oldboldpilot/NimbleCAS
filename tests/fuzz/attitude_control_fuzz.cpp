// Fuzz tests for nimblecas.attitude_control (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A case is a seed.

import std;
import nimblecas.core;
import nimblecas.attitude_control;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::astro;
using fuzz::Verdict;

namespace {

struct Random {
    explicit Random(std::int64_t seed) : engine(static_cast<std::uint64_t>(seed) * 0x9e3779b97f4a7c15ULL + 7) {}
    auto below(std::uint64_t n) -> std::uint64_t { return engine() % n; }
    auto between(double lo, double hi) -> double { return lo + (hi - lo) * static_cast<double>(below(1000001)) / 1000000.0; }
    auto vector(double size) -> Vec3 {
        const double x = between(-size, size);
        const double y = between(-size, size);
        return {x, y, between(-size, size)};
    }
    auto attitude() -> Attitude {
        const Vec3 v = vector(1.0);
        return Attitude::about({v[0], v[1], v[2] + 2.0}, between(-3, 3)).value_or(Attitude{});
    }
    std::mt19937_64 engine;
};

auto length(const Vec3& v) -> double { return std::hypot(v[0], v[1], v[2]); }
auto dot(const Vec3& a, const Vec3& b) -> double { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
auto minus(const Vec3& a, const Vec3& b) -> Vec3 { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
auto times(const Matrix3& m, const Vec3& v) -> Vec3 { return {dot(m[0], v), dot(m[1], v), dot(m[2], v)}; }
auto cross(const Vec3& a, const Vec3& b) -> Vec3 { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
auto apart(const Attitude& a, const Attitude& b) -> double { return length(a.rotation_to(b)); }
auto holds(bool right, const std::string& what) -> Verdict { return right ? fuzz::pass() : Verdict{what}; }

// That of 4 random points of the mass 1/4 and a small ball.
auto inertia_of(Random& r) -> Matrix3 {
    Matrix3 out{{{0.1, 0, 0}, {0, 0.1, 0}, {0, 0, 0.1}}};
    for (int k = 0; k < 4; ++k) {
        const Vec3 p = r.vector(2.0);
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                out[i][j] += 0.25 * ((i == j ? dot(p, p) : 0.0) - p[i] * p[j]);
            }
        }
    }
    return out;
}
auto motion_of(Random& r, double rate) -> AttitudeMotion {
    const Attitude q = r.attitude();
    const Vec3 w = r.vector(rate);
    return {.attitude = q, .rate = w, .wheels = r.vector(1.0)};
}

// Whatever the wheels do, the total momentum stays; without them the energy does too. In two parts or in one the end is the same.
auto motion_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Matrix3 inertia = inertia_of(r);
    const AttitudeMotion start = motion_of(r, 1.0);
    const Vec3 push = r.vector(0.3);
    const double beat = r.between(0.1, 2);
    const bool driven = r.below(2) == 0;
    const double end = r.between(0.5, 10);
    TorqueLaws laws;
    if (driven) {
        laws.wheels = [&](double t, const AttitudeMotion&) { return Vec3{push[0] * std::sin(beat * t), push[1], push[2] * std::cos(beat * t)}; };
    }
    const auto whole = propagate_attitude(inertia, start, laws, std::vector{0.0, 0.4 * end, end}, 1e-11);
    if (!whole) {
        return "refused";
    }
    const auto rest = propagate_attitude(inertia, whole->at(1), laws, std::vector{0.4 * end, end}, 1e-11);
    if (!rest || !(apart(rest->back().attitude, whole->back().attitude) <= 1e-7)) {
        return "two parts differ from the whole";
    }
    const Vec3 none{};
    const Vec3 before = angular_momentum(inertia, start).value_or(none);
    const Vec3 after = angular_momentum(inertia, whole->back()).value_or(none);
    if (!(length(minus(before, after)) <= 1e-8 * (1.0 + length(before)))) {
        return std::format("the momentum changes by {}", length(minus(before, after)));
    }
    const auto energy = [&](const AttitudeMotion& m) { return 0.5 * dot(m.rate, times(inertia, m.rate)); };
    return holds(driven || std::abs(energy(start) - energy(whole->back())) <= 1e-8 * (1.0 + energy(start)), "the energy changes");
}

// The torque is the derivative of the potential -mu m / |r + p| of the body's points: of (3 mu / 2 r^3) u'Ju for a
// far centre, against differences for small turns.
auto gradient_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Matrix3 inertia = inertia_of(r);
    const Attitude q = r.attitude();
    Vec3 place = r.vector(5.0);
    place[0] += 10.0;
    const double mu = r.between(1, 100);
    const auto torque = gravity_gradient_torque(inertia, q, place, mu);
    const double distance = length(place);
    const Vec3 up{place[0] / distance, place[1] / distance, place[2] / distance};
    const auto potential = [&](const Vec3& phi) {
        const Vec3 u = q.turned(phi).to_body(up);
        return 1.5 * mu / (distance * distance * distance) * dot(u, times(inertia, u));
    };
    if (!torque) {
        return "refused";
    }
    for (std::size_t i = 0; i < 3; ++i) {
        Vec3 phi{};
        phi[i] = 1e-4;
        const double up_there = potential(phi);
        phi[i] = -1e-4;
        const double slope = (up_there - potential(phi)) / 2e-4;
        if (!(std::abs(torque->at(i) + slope) <= 1e-6 * mu / (distance * distance * distance) * 10.0)) {
            return std::format("{} instead of {}", torque->at(i), -slope);
        }
    }
    return fuzz::pass();
}

// The magnetic torque never adds to the momentum, and without a limit it takes away the part across the field.
auto dipole_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Vec3 momentum = r.vector(10.0);
    Vec3 field = r.vector(5e-5);
    field[2] += 6e-5;
    const double gain = std::pow(10.0, r.between(-5, 2));
    const double limit = r.below(2) == 0 ? 1e300 : r.between(0.1, 10);
    const auto dipole = damping_dipole(momentum, field, gain, limit);
    if (!dipole) {
        return "refused";
    }
    const Vec3 torque = magnetic_torque(*dipole, field);
    const double along = dot(momentum, field) / dot(field, field);
    const Vec3 across{momentum[0] - along * field[0], momentum[1] - along * field[1], momentum[2] - along * field[2]};
    if (limit > 1e200) {
        return holds(length({torque[0] + gain * across[0], torque[1] + gain * across[1], torque[2] + gain * across[2]}) <= 1e-13 * gain * length(momentum), "not the part across the field");
    }
    const bool within = std::ranges::all_of(*dipole, [&](double v) { return std::abs(v) <= limit * (1.0 + 1e-15); });
    return holds(within && dot(torque, momentum) <= 1e-13 * length(torque) * length(momentum), "a dipole beyond the limit or a torque that adds momentum");
}

// The shares add up, and no change that keeps the sum makes them shorter: they are combinations of the axes' rows.
auto wheel_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const std::size_t n = 3 + r.below(4);
    std::vector<Vec3> axes;
    for (std::size_t k = 0; k < n; ++k) {
        Vec3 a = r.vector(1.0);
        a.at(k % 3) += 1.5;
        axes.push_back(a);
    }
    const Vec3 torque = r.vector(3.0);
    const auto shares = wheel_torques(axes, torque);
    if (!shares || shares->size() != n) {
        return "refused";
    }
    Vec3 sum{};
    double size = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
        const double l = length(axes[k]);
        for (std::size_t i = 0; i < 3; ++i) {
            sum[i] += shares->at(k) * axes[k][i] / l;
        }
        size += shares->at(k) * shares->at(k);
    }
    if (!(length(minus(sum, torque)) <= 1e-9 * (1.0 + length(torque)))) {
        return "the shares do not add up";
    }
    if (n == 3) {
        return fuzz::pass();
    }
    // Another solution: that of three of the wheels, with the rest a little on.
    std::vector<Vec3> three(axes.begin(), std::next(axes.begin(), 3));
    const auto other = wheel_torques(three, torque);
    const double longer = other.transform([](const std::vector<double>& u) { return std::transform_reduce(u.begin(), u.end(), 0.0, std::plus{}, [](double v) { return v * v; }); }).value_or(1e300);
    return holds(size <= longer * (1.0 + 1e-9), std::format("three wheels do it with {}, all of them with {}", longer, size));
}

// From any attitude, a held target is reached, and the wheels hold what momentum there was.
auto pointing_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Matrix3 inertia = inertia_of(r);
    const double frequency = r.between(0.3, 2);
    const auto gains = pointing_gains(inertia, frequency, r.between(0.6, 1.5));
    const AttitudeMotion start = motion_of(r, 0.5);
    const Attitude to = r.attitude();
    if (!gains) {
        return "refused";
    }
    const TorqueLaws laws{.wheels = [&](double, const AttitudeMotion& m) { return pointing_torque(inertia, *gains, m, {.attitude = to}).value_or(Vec3{}); }};
    const auto run = propagate_attitude(inertia, start, laws, std::vector{0.0, 80.0 / frequency}, 1e-9);
    if (!run) {
        return "no motion";
    }
    const AttitudeMotion& end = run->back();
    return holds(apart(end.attitude, to) <= 1e-6 && length(end.rate) <= 1e-6 * frequency, std::format("still {} away with the rate {}", apart(end.attitude, to), length(end.rate)));
}

// A plan begins and ends right, keeps its limits, and its rate and acceleration are the derivatives of its angle.
auto slew_law(std::int64_t seed) -> Verdict {
    Random r(seed);
    const Attitude from = r.attitude();
    const Attitude to = r.attitude();
    const SlewLimits limits{.rate = std::pow(10.0, r.between(-3, 2)), .acceleration = std::pow(10.0, r.between(-3, 2))};
    const auto slew = AxisSlew::make(from, to, limits);
    if (!slew) {
        return "refused";
    }
    const double whole = slew->duration();
    const double t = whole * r.between(0.01, 0.99);
    const double h = 1e-5 * whole;
    const auto a = slew->at(t - h);
    const auto b = slew->at(t);
    const auto c = slew->at(t + h);
    const auto end = slew->at(whole);
    if (!a || !b || !c || !end || !(std::abs(slew->angle() - apart(from, to)) <= 1e-14) || !(apart(end->attitude, to) <= 1e-13)) {
        return "the end is not the one asked for";
    }
    const double slope = apart(a->attitude, c->attitude) / (2.0 * h);
    const double most = std::min(limits.rate, limits.acceleration * whole);
    if (!(length(b->rate) <= limits.rate * (1.0 + 1e-12) && length(b->acceleration) <= limits.acceleration * (1.0 + 1e-12)) || !(std::abs(slope - length(b->rate)) <= 1e-4 * most + 1e-14 / h)) {
        return std::format("the rate {} for {}", length(b->rate), slope);
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::integers(0, 1'000'000'000);
    return fuzz::Suite("nimblecas.attitude_control", 60)
        .function("propagate_attitude", motion_law, seed)
        .function("angular_momentum", motion_law, seed)
        .function("gravity_gradient_torque", gradient_law, seed)
        .function("damping_dipole", dipole_law, seed)
        .function("magnetic_torque", dipole_law, seed)
        .function("wheel_torques", wheel_law, seed)
        .function("pointing_gains", pointing_law, seed)
        .function("pointing_torque", pointing_law, seed)
        .function("AxisSlew::make", slew_law, seed)
        .function("AxisSlew::duration", slew_law, seed)
        .function("AxisSlew::angle", slew_law, seed)
        .function("AxisSlew::at", slew_law, seed)
        .run();
}
