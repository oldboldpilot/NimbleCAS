// Euler's equations with wheels, and the laws of control.
// @author Olumuyiwa Oluwasanmi

module nimblecas.attitude_control;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.odesolve;
import nimblecas.statbase;

namespace nimblecas::astro {
namespace {

[[nodiscard]] auto refused() -> std::unexpected<MathError> { return std::unexpected(MathError::domain_error); }
[[nodiscard]] auto finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}
[[nodiscard]] auto cross(const Vec3& a, const Vec3& b) -> Vec3 {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
// a + s b
[[nodiscard]] auto plus(const Vec3& a, double s, const Vec3& b) -> Vec3 { return {a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]}; }
[[nodiscard]] auto scaled(double s, const Vec3& a) -> Vec3 { return {s * a[0], s * a[1], s * a[2]}; }
[[nodiscard]] auto length(const Vec3& a) -> double { return std::hypot(a[0], a[1], a[2]); }
[[nodiscard]] auto times(const Matrix3& m, const Vec3& v) -> Vec3 {
    const auto row = [&](const Vec3& r) { return r[0] * v[0] + r[1] * v[1] + r[2] * v[2]; };
    return {row(m[0]), row(m[1]), row(m[2])};
}
[[nodiscard]] auto usable(const AttitudeMotion& m) -> bool { return finite(m.rate) && finite(m.wheels); }

[[nodiscard]] auto real_matrix(const Matrix3& m) -> RealMatrix {
    return RealMatrix(3, 3, {m[0][0], m[0][1], m[0][2], m[1][0], m[1][1], m[1][2], m[2][0], m[2][1], m[2][2]});
}
// The inverse of a symmetric positive definite matrix.
[[nodiscard]] auto inverse_of(const Matrix3& inertia) -> Result<Matrix3> {
    const bool symmetric = inertia[0][1] == inertia[1][0] && inertia[0][2] == inertia[2][0] && inertia[1][2] == inertia[2][1];
    if (!symmetric || !std::ranges::all_of(inertia, [](const Vec3& row) { return finite(row); })) {
        return refused();
    }
    return spd_inverse(real_matrix(inertia)).transform([](const RealMatrix& m) {
        Matrix3 out{};
        for (std::size_t i = 0; i < 3; ++i) {
            std::ranges::copy(m.row(i), out[i].begin());
        }
        return out;
    }).or_else([](MathError) -> Result<Matrix3> { return refused(); });
}
[[nodiscard]] auto checked(const Vec3& v) -> Result<Vec3> { return finite(v) ? Result<Vec3>{v} : std::unexpected(MathError::overflow); }

// What the total momentum J w + h does to the body: -w x (J w + h).
[[nodiscard]] auto gyroscopic(const Matrix3& inertia, const Vec3& rate, const Vec3& wheels) -> Vec3 {
    return cross(plus(wheels, 1.0, times(inertia, rate)), rate);
}

[[nodiscard]] auto motion_of(std::span<const double> y) -> Result<AttitudeMotion> {
    return Attitude::make(y[0], y[1], y[2], y[3]).transform([&](const Attitude& q) {
        return AttitudeMotion{.attitude = q, .rate = {y[4], y[5], y[6]}, .wheels = {y[7], y[8], y[9]}};
    });
}

}  // namespace

auto propagate_attitude(const Matrix3& inertia, const AttitudeMotion& start, const TorqueLaws& laws, std::span<const double> times_wanted,
                        double relative) -> Result<std::vector<AttitudeMotion>> {
    const bool ordered = std::ranges::adjacent_find(times_wanted, std::greater_equal{}) == times_wanted.end();
    if (times_wanted.empty() || !finite(times_wanted) || !ordered || !usable(start) || !(relative >= 1e-13 && relative <= 1e-2)) {
        return refused();
    }
    return inverse_of(inertia).and_then([&](const Matrix3& inverse) -> Result<std::vector<AttitudeMotion>> {
        const OdeRhs f = [&](double t, std::span<const double> y, std::span<double> d) -> Result<void> {
            return motion_of(y).and_then([&](const AttitudeMotion& now) -> Result<void> {
                const Vec3 none{};
                const Vec3 outside = laws.external ? laws.external(t, now) : none;
                const Vec3 wheels = laws.wheels ? laws.wheels(t, now) : none;
                const Vec3& w = now.rate;
                const Vec3 sum = plus(plus(outside, 1.0, wheels), 1.0, gyroscopic(inertia, w, now.wheels));
                // q' = q (0, w) / 2
                d[0] = -0.5 * (y[1] * w[0] + y[2] * w[1] + y[3] * w[2]);
                d[1] = 0.5 * (y[0] * w[0] + y[2] * w[2] - y[3] * w[1]);
                d[2] = 0.5 * (y[0] * w[1] + y[3] * w[0] - y[1] * w[2]);
                d[3] = 0.5 * (y[0] * w[2] + y[1] * w[1] - y[2] * w[0]);
                std::ranges::copy(times(inverse, sum), d.subspan(4).begin());
                std::ranges::copy(scaled(-1.0, wheels), d.subspan(7).begin());
                return finite(d) ? Result<void>{} : refused();
            });
        };
        std::vector<double> y(std::from_range, start.attitude.quaternion());
        y.append_range(start.rate);
        y.append_range(start.wheels);
        // What counts as small: a rate that turns the body by `relative` in the time asked for, and its momentum.
        const double whole = times_wanted.back() - times_wanted.front();
        const double slow = relative * std::max(length(start.rate), whole > 0.0 ? 1.0 / whole : 1.0);
        const double most = std::max({inertia[0][0], inertia[1][1], inertia[2][2]});
        OdeOptions options{.method = OdeMethod::dop853, .relative = relative};
        options.absolute_by_component = {relative, relative, relative, relative, slow, slow, slow, slow * most, slow * most, slow * most};
        options.max_steps = 1'000'000;
        if (times_wanted.size() == 1) {
            return std::vector{start};
        }
        return solve_ivp(f, times_wanted.front(), y, times_wanted.back(), options).and_then([&](const OdeSolution& s) {
            return try_transform(times_wanted, [&](double t) { return s.at(t).and_then([](const std::vector<double>& at) { return motion_of(at); }); });
        });
    });
}

auto angular_momentum(const Matrix3& inertia, const AttitudeMotion& motion) -> Result<Vec3> {
    if (!usable(motion)) {
        return refused();
    }
    return inverse_of(inertia).and_then([&](const Matrix3&) { return checked(motion.attitude.to_reference(plus(motion.wheels, 1.0, times(inertia, motion.rate)))); });
}

auto gravity_gradient_torque(const Matrix3& inertia, const Attitude& attitude, const Vec3& position, double mu) -> Result<Vec3> {
    const double r = length(position);
    if (!finite(position) || !(r > 0.0) || !(mu > 0.0) || !std::isfinite(mu)) {
        return refused();
    }
    return inverse_of(inertia).and_then([&](const Matrix3&) {
        const Vec3 up = attitude.to_body(scaled(1.0 / r, position));
        return checked(scaled(3.0 * mu / r / r / r, cross(up, times(inertia, up))));
    });
}

auto damping_dipole(const Vec3& momentum, const Vec3& field, double gain, double limit) -> Result<Vec3> {
    const double size = length(field);
    if (!finite(momentum) || !finite(field) || !(size > 0.0) || !(gain > 0.0) || !std::isfinite(gain) || !(limit > 0.0)) {
        return refused();
    }
    const Vec3 dipole = scaled(gain / size, cross(momentum, scaled(1.0 / size, field)));
    const double most = std::max({std::abs(dipole[0]), std::abs(dipole[1]), std::abs(dipole[2])});
    return checked(most > limit ? scaled(limit / most, dipole) : dipole);
}

auto magnetic_torque(const Vec3& dipole, const Vec3& field) -> Vec3 { return cross(dipole, field); }

auto wheel_torques(std::span<const Vec3> axes, const Vec3& torque) -> Result<std::vector<double>> {
    if (axes.size() < 3 || !finite(torque)) {
        return refused();
    }
    std::vector<Vec3> units;
    for (const Vec3& a : axes) {
        const double size = length(a);
        if (!finite(a) || !(size > 0.0) || !std::isfinite(size)) {
            return refused();
        }
        units.push_back(scaled(1.0 / size, a));
    }
    // a' (a a')^-1 torque
    Matrix3 sum{};
    for (const Vec3& a : units) {
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                sum[i][j] += a[i] * a[j];
            }
        }
    }
    return symmetric_eigen(real_matrix(sum)).and_then([&](const SymmetricEigen& e) -> Result<Matrix3> {
        return e.values.back() > 1e-12 * e.values.front() ? inverse_of(sum) : refused();
    }).transform([&](const Matrix3& inverse) {
        const Vec3 y = times(inverse, torque);
        std::vector<double> out;
        std::ranges::transform(units, std::back_inserter(out), [&](const Vec3& a) { return a[0] * y[0] + a[1] * y[1] + a[2] * y[2]; });
        return out;
    });
}

auto pointing_gains(const Matrix3& inertia, double frequency, double damping) -> Result<PointingGains> {
    if (!(frequency > 0.0) || !(damping > 0.0) || !std::isfinite(frequency) || !std::isfinite(damping)) {
        return refused();
    }
    return inverse_of(inertia).transform([&](const Matrix3&) {
        PointingGains out;
        for (std::size_t i = 0; i < 3; ++i) {
            out.attitude[i] = scaled(frequency * frequency, inertia[i]);
            out.rate[i] = scaled(2.0 * damping * frequency, inertia[i]);
        }
        return out;
    });
}

auto pointing_torque(const Matrix3& inertia, const PointingGains& gains, const AttitudeMotion& motion, const AttitudeTarget& target) -> Result<Vec3> {
    if (!usable(motion) || !finite(target.rate) || !finite(target.acceleration)) {
        return refused();
    }
    return inverse_of(inertia).and_then([&](const Matrix3&) {
        // Twice the vector part of the error quaternion: 2 sin(angle / 2) along the axis, the shorter way round.
        const Vec3 rotation = target.attitude.rotation_to(motion.attitude);
        const double angle = length(rotation);
        const Vec3 error = scaled(angle > 0.0 ? 2.0 * std::sin(0.5 * angle) / angle : 1.0, rotation);
        // The motion of the target in the axes of the body.
        const auto here = [&](const Vec3& v) { return motion.attitude.to_body(target.attitude.to_reference(v)); };
        const Vec3 rate = here(target.rate);
        const Vec3 fast = plus(motion.rate, -1.0, rate);
        // d/dt of the target's rate seen from the body, which turns by `fast` against it.
        const Vec3 follow = plus(here(target.acceleration), -1.0, cross(fast, rate));
        Vec3 torque = plus(times(inertia, follow), -1.0, gyroscopic(inertia, motion.rate, motion.wheels));
        torque = plus(torque, -1.0, times(gains.attitude, error));
        return checked(plus(torque, -1.0, times(gains.rate, fast)));
    });
}

auto AxisSlew::make(const Attitude& from, const Attitude& to, const SlewLimits& limits) -> Result<AxisSlew> {
    if (!(limits.rate > 0.0) || !(limits.acceleration > 0.0) || !std::isfinite(limits.acceleration)) {
        return refused();
    }
    const Vec3 phi = from.rotation_to(to);
    AxisSlew out;
    out.from_ = from;
    out.angle_ = length(phi);
    out.axis_ = out.angle_ > 0.0 ? scaled(1.0 / out.angle_, phi) : Vec3{1.0, 0.0, 0.0};
    out.acceleration_ = limits.acceleration;
    out.ramp_ = std::min(std::sqrt(out.angle_ / limits.acceleration), limits.rate / limits.acceleration);
    const double turned = limits.acceleration * out.ramp_ * out.ramp_;  // in both ramps
    out.coast_ = turned < out.angle_ * (1.0 - 1e-15) ? (out.angle_ - turned) / limits.rate : 0.0;
    return out;
}

auto AxisSlew::at(double time) const -> Result<AttitudeTarget> {
    if (std::isnan(time)) {
        return refused();
    }
    const double t = std::clamp(time, 0.0, duration());
    const double left = duration() - t;
    const bool moving = time >= 0.0 && time <= duration() && angle_ > 0.0;
    const bool rising = t < ramp_;
    const bool falling = left < ramp_;
    const double rate = acceleration_ * std::min({t, left, ramp_});
    const double angle = rising ? 0.5 * acceleration_ * t * t : falling ? angle_ - 0.5 * acceleration_ * left * left : 0.5 * acceleration_ * ramp_ * ramp_ + acceleration_ * ramp_ * (t - ramp_);
    const double change = !moving ? 0.0 : rising ? acceleration_ : falling ? -acceleration_ : 0.0;
    return AttitudeTarget{.attitude = from_.turned(scaled(angle, axis_)), .rate = scaled(moving ? rate : 0.0, axis_), .acceleration = scaled(change, axis_)};
}

}  // namespace nimblecas::astro
