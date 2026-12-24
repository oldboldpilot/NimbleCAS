// Davenport's matrix with Gauss-Newton steps after it, and the multiplicative filter.
// @author Olumuyiwa Oluwasanmi

module nimblecas.attitude;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.quaternion;
import nimblecas.statbase;

namespace nimblecas::astro {
namespace {

[[nodiscard]] auto refused() -> std::unexpected<MathError> { return std::unexpected(MathError::domain_error); }
[[nodiscard]] auto finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}
[[nodiscard]] auto dot(const Vec3& a, const Vec3& b) -> double { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
[[nodiscard]] auto cross(const Vec3& a, const Vec3& b) -> Vec3 {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
// a + s b
[[nodiscard]] auto plus(const Vec3& a, double s, const Vec3& b) -> Vec3 { return {a[0] + s * b[0], a[1] + s * b[1], a[2] + s * b[2]}; }
[[nodiscard]] auto length(const Vec3& a) -> double { return std::hypot(a[0], a[1], a[2]); }
[[nodiscard]] auto unit(const Vec3& a) -> Result<Vec3> {
    // Divided twice, so that neither the length nor its reciprocal leaves the range.
    const double size = std::max({std::abs(a[0]), std::abs(a[1]), std::abs(a[2])});
    if (!finite(a) || size == 0.0) {
        return refused();
    }
    const Vec3 near{a[0] / size, a[1] / size, a[2] / size};
    const double l = length(near);
    return Vec3{near[0] / l, near[1] / l, near[2] / l};
}
// The Hamilton product.
[[nodiscard]] auto product(const std::array<double, 4>& a, const std::array<double, 4>& b) -> std::array<double, 4> {
    return {a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
            a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1], a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]};
}

struct UnitPair {
    Vec3 body{};
    Vec3 reference{};
    double weight = 1.0;  // 1 / sigma^2, over that of the best direction
};
[[nodiscard]] auto unit_pair(const DirectionPair& d) -> Result<UnitPair> {
    if (!(d.sigma > 0.0) || !std::isfinite(d.sigma)) {
        return refused();
    }
    return zip_results(unit(d.body), unit(d.reference)).transform(unpacked([&](const Vec3& b, const Vec3& r) { return UnitPair{.body = b, .reference = r, .weight = d.sigma}; }));
}
[[nodiscard]] auto apart(const UnitPair& a, const UnitPair& b) -> bool {
    return length(cross(a.body, b.body)) > 1e-9 && length(cross(a.reference, b.reference)) > 1e-9;
}

}  // namespace

auto Attitude::make(double w, double x, double y, double z) -> Result<Attitude> {
    const std::array<double, 4> q{w, x, y, z};
    const double size = std::ranges::fold_left(q, 0.0, [](double m, double v) { return std::max(m, std::abs(v)); });
    if (!finite(q) || size == 0.0) {
        return refused();
    }
    Attitude out;
    std::ranges::transform(q, out.q_.begin(), [size](double v) { return v / size; });
    const double l = std::hypot(std::hypot(out.q_[0], out.q_[1]), std::hypot(out.q_[2], out.q_[3]));
    std::ranges::for_each(out.q_, [l](double& v) { v /= l; });
    return out;
}

auto Attitude::about(const Vec3& axis, double angle) -> Result<Attitude> {
    if (!std::isfinite(angle)) {
        return refused();
    }
    return unit(axis).transform([&](const Vec3& n) { return Attitude{}.turned(plus({}, angle, n)); });
}

auto Attitude::from_matrix(const Matrix3& m) -> Result<Attitude> {
    return Quaternion<double>::from_rotation_matrix(m).and_then([](const Quaternion<double>& q) { return make(q.w(), q.x(), q.y(), q.z()); });
}

auto Attitude::matrix() const -> Matrix3 {
    const Vec3 x = to_reference({1.0, 0.0, 0.0});
    const Vec3 y = to_reference({0.0, 1.0, 0.0});
    const Vec3 z = to_reference({0.0, 0.0, 1.0});
    return {{{x[0], y[0], z[0]}, {x[1], y[1], z[1]}, {x[2], y[2], z[2]}}};
}

auto Attitude::to_reference(const Vec3& body) const -> Vec3 {
    // v + 2 w (u x v) + 2 u x (u x v) with q = (w, u)
    const Vec3 u{q_[1], q_[2], q_[3]};
    const Vec3 once = cross(u, body);
    return plus(plus(body, 2.0 * q_[0], once), 2.0, cross(u, once));
}

auto Attitude::to_body(const Vec3& reference) const -> Vec3 {
    const Vec3 u{q_[1], q_[2], q_[3]};
    const Vec3 once = cross(u, reference);
    return plus(plus(reference, -2.0 * q_[0], once), 2.0, cross(u, once));
}

auto Attitude::turned(const Vec3& rotation) const -> Attitude {
    const double half = 0.5 * length(rotation);
    const double factor = half > 0.0 ? 0.5 * std::sin(half) / half : 0.5;
    const auto q = product(q_, {std::cos(half), factor * rotation[0], factor * rotation[1], factor * rotation[2]});
    // The length is 1 up to rounding, which would add up over many turns.
    return make(q[0], q[1], q[2], q[3]).value_or(*this);
}

auto Attitude::rotation_to(const Attitude& other) const -> Vec3 {
    const auto q = product({q_[0], -q_[1], -q_[2], -q_[3]}, other.q_);
    const Vec3 v{q[1], q[2], q[3]};
    const double size = length(v);
    // The shorter way: q and -q are one rotation.
    const double angle = 2.0 * std::atan2(size, std::abs(q[0]));
    return plus({}, size > 0.0 ? std::copysign(angle / size, q[0]) : 0.0, v);
}

auto triad(const DirectionPair& first, const DirectionPair& second) -> Result<Attitude> {
    return zip_results(unit_pair(first), unit_pair(second)).and_then(unpacked([](const UnitPair& a, const UnitPair& b) -> Result<Attitude> {
        if (!apart(a, b)) {
            return refused();
        }
        const auto frame = [](const Vec3& x, const Vec3& y) {
            return unit(cross(x, y)).transform([&](const Vec3& z) { return Matrix3{x, z, cross(x, z)}; });
        };
        return zip_results(frame(a.body, b.body), frame(a.reference, b.reference)).and_then(unpacked([](const Matrix3& body, const Matrix3& reference) {
            Matrix3 r{};
            for (std::size_t i = 0; i < 3; ++i) {
                for (std::size_t j = 0; j < 3; ++j) {
                    r[i][j] = reference[0][i] * body[0][j] + reference[1][i] * body[1][j] + reference[2][i] * body[2][j];
                }
            }
            return Attitude::from_matrix(r);
        }));
    }));
}

namespace {

// From the best attitude so far: the misfit, its gradient and the information, for a rotation in body axes.
struct Normal {
    RealMatrix information{3, 3};
    Vec3 gradient{};
    double misfit = 0.0;
};
[[nodiscard]] auto normal(const Attitude& q, std::span<const UnitPair> pairs) -> Normal {
    Normal n;
    for (const UnitPair& p : pairs) {
        const Vec3 predicted = q.to_body(p.reference);
        const Vec3 off = plus(p.body, -1.0, predicted);
        n.misfit += p.weight * dot(off, off);
        // body x predicted, from the difference: what it has along the direction would be noise, and other directions weigh little there.
        n.gradient = plus(n.gradient, p.weight, cross(off, predicted));
        for (std::size_t i = 0; i < 3; ++i) {
            for (std::size_t j = 0; j < 3; ++j) {
                n.information(i, j) += p.weight * ((i == j ? 1.0 : 0.0) - predicted[i] * predicted[j]);
            }
        }
    }
    return n;
}

// The eigenvector of Davenport's matrix for the largest eigenvalue.
[[nodiscard]] auto davenport(std::span<const UnitPair> pairs) -> Result<Attitude> {
    RealMatrix k(4, 4);  // w first
    double total = 0.0;
    for (const UnitPair& p : pairs) {
        const Vec3 z = cross(p.body, p.reference);
        const double along = dot(p.body, p.reference);
        total += p.weight;
        k(0, 0) += p.weight * along;
        for (std::size_t i = 0; i < 3; ++i) {
            const std::size_t row = i + 1;
            k(0, row) += p.weight * z[i];
            k(row, 0) += p.weight * z[i];
            for (std::size_t j = 0; j < 3; ++j) {
                const std::size_t column = j + 1;
                k(row, column) += p.weight * (p.body[i] * p.reference[j] + p.reference[i] * p.body[j] - (i == j ? along : 0.0));
            }
        }
    }
    return symmetric_eigen(k).and_then([total](const SymmetricEigen& e) -> Result<Attitude> {
        // Two attitudes that fit as well as each other.
        if (!(e.values[0] - e.values[1] > 1e-15 * total)) {
            return refused();
        }
        return Attitude::make(e.vectors.at(0, 0), e.vectors.at(1, 0), e.vectors.at(2, 0), e.vectors.at(3, 0));
    });
}

}  // namespace

auto attitude_from_directions(std::span<const DirectionPair> directions) -> Result<AttitudeFix> {
    return try_transform(directions, unit_pair).and_then([](std::vector<UnitPair> pairs) -> Result<AttitudeFix> {
        if (pairs.empty() || std::ranges::none_of(pairs, [&](const UnitPair& p) { return apart(pairs.front(), p); })) {
            return refused();
        }
        const double best = std::ranges::min(pairs, {}, &UnitPair::weight).weight;
        for (UnitPair& p : pairs) {
            p.weight = (best / p.weight) * (best / p.weight);
        }
        // Davenport's eigenvector loses digits when the sigmas are very different; three steps bring them back.
        const auto closer = [&](const Attitude& now, int) {
            const Normal n = normal(now, pairs);
            return spd_solve(n.information, n.gradient).transform([&](const std::vector<double>& phi) { return now.turned({phi[0], phi[1], phi[2]}); });
        };
        return davenport(pairs).and_then([&](const Attitude& q) { return try_fold(std::views::iota(0, 3), q, closer); }).and_then([&](const Attitude& q) {
            const Normal n = normal(q, pairs);
            return spd_inverse(n.information).transform([&](const RealMatrix& inverse) {
                AttitudeFix out{.attitude = q, .covariance = {}, .misfit = n.misfit / best / best};
                for (std::size_t i = 0; i < 3; ++i) {
                    for (std::size_t j = 0; j < 3; ++j) {
                        out.covariance[i][j] = best * best * inverse.at(i, j);
                    }
                }
                return out;
            });
        });
    });
}

// --- The filter ----------------------------------------------------------------------------------

namespace {

[[nodiscard]] auto product(const Covariance6& a, const Covariance6& b, bool transposed) -> Covariance6 {
    Covariance6 out{};
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < 6; ++j) {
            for (std::size_t k = 0; k < 6; ++k) {
                out[i][j] += a[i][k] * (transposed ? b[j][k] : b[k][j]);
            }
        }
    }
    return out;
}
// Rounding leaves the two halves different in the last digit.
[[nodiscard]] auto symmetric(Covariance6 p) -> Covariance6 {
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            p[i][j] = p[j][i] = std::midpoint(p[i][j], p[j][i]);
        }
    }
    return p;
}
[[nodiscard]] auto finite(const Covariance6& p) -> bool {
    return std::ranges::all_of(p, [](const auto& row) { return std::ranges::all_of(row, [](double v) { return std::isfinite(v); }); });
}

}  // namespace

auto AttitudeFilter::make(const Attitude& attitude, const Vec3& bias, const Covariance6& covariance, const GyroErrors& errors) -> Result<AttitudeFilter> {
    const auto noise = [](double v) { return v >= 0.0 && std::isfinite(v); };
    bool good = astro::finite(bias) && finite(covariance) && noise(errors.angle_walk) && noise(errors.bias_walk);
    for (std::size_t i = 0; i < 6; ++i) {
        good = good && covariance[i][i] >= 0.0;
        for (std::size_t j = 0; j < i; ++j) {
            good = good && covariance[i][j] == covariance[j][i];
        }
    }
    if (!good) {
        return refused();
    }
    AttitudeFilter out;
    out.attitude_ = attitude;
    out.bias_ = bias;
    out.covariance_ = covariance;
    out.errors_ = errors;
    return out;
}

auto AttitudeFilter::turn(const Vec3& measured_rate, double dt) -> Result<void> {
    if (!astro::finite(measured_rate) || !(dt > 0.0) || !std::isfinite(dt)) {
        return refused();
    }
    const Vec3 rate = plus(measured_rate, -1.0, bias_);
    const Vec3 phi{rate[0] * dt, rate[1] * dt, rate[2] * dt};
    // The error e = (rotation, bias) has e' = (-rate x e_1 - e_2, 0): over dt the first block is exp(-[phi x])
    // and the second minus its integral, by the formulas of Rodrigues.
    const double a = length(phi);
    const bool small = a < 1e-3;
    const double s = small ? 1.0 - a * a / 6.0 : std::sin(a) / a;
    const double c = small ? 0.5 - a * a / 24.0 : (1.0 - std::cos(a)) / (a * a);
    const double d = small ? 1.0 / 6.0 - a * a / 120.0 : (a - std::sin(a)) / (a * a * a);
    const Matrix3 x{{{0.0, -phi[2], phi[1]}, {phi[2], 0.0, -phi[0]}, {-phi[1], phi[0], 0.0}}};
    Covariance6 step{};
    for (std::size_t i = 0; i < 3; ++i) {
        const std::size_t low = i + 3;
        step[low][low] = 1.0;
        for (std::size_t j = 0; j < 3; ++j) {
            const double one = i == j ? 1.0 : 0.0;
            const double square = phi[i] * phi[j] - one * a * a;
            const std::size_t right = j + 3;
            step[i][j] = one - s * x[i][j] + c * square;
            step[i][right] = -dt * (one - c * x[i][j] + d * square);
        }
    }
    Covariance6 p = product(product(step, covariance_, false), step, true);
    const double angle = errors_.angle_walk * errors_.angle_walk * dt;
    const double bias = errors_.bias_walk * errors_.bias_walk * dt;
    for (std::size_t i = 0; i < 3; ++i) {
        const std::size_t low = i + 3;
        p[i][i] += angle + bias * dt * dt / 3.0;
        p[i][low] -= 0.5 * bias * dt;
        p[low][i] -= 0.5 * bias * dt;
        p[low][low] += bias;
    }
    if (!finite(p)) {
        return std::unexpected(MathError::overflow);
    }
    attitude_ = attitude_.turned(phi);
    covariance_ = symmetric(p);
    return {};
}

auto AttitudeFilter::observe(const DirectionPair& direction) -> Result<double> {
    return unit_pair(direction).and_then([&](const UnitPair& pair) {
        const Vec3 predicted = attitude_.to_body(pair.reference);
        // Two axes across the predicted direction: along it there is nothing to learn.
        const auto least = std::ranges::min_element(predicted, {}, [](double v) { return std::abs(v); });
        Vec3 aside{};
        aside[static_cast<std::size_t>(std::distance(predicted.begin(), least))] = 1.0;
        return unit(cross(predicted, aside)).and_then([&](const Vec3& first) -> Result<double> {
            Covariance6 p = covariance_;
            std::array<double, 6> error{};
            const Vec3 off = plus(pair.body, -1.0, predicted);
            double surprise = 0.0;
            for (const Vec3& axis : {first, cross(predicted, first)}) {
                // axis . (predicted x rotation) = (axis x predicted) . rotation, one number at a time.
                const Vec3 h = cross(axis, predicted);
                std::array<double, 6> ph{};
                double expected = 0.0;
                for (std::size_t i = 0; i < 6; ++i) {
                    ph[i] = p[i][0] * h[0] + p[i][1] * h[1] + p[i][2] * h[2];
                    expected += i < 3 ? h[i] * error[i] : 0.0;
                }
                const double variance = h[0] * ph[0] + h[1] * ph[1] + h[2] * ph[2] + direction.sigma * direction.sigma;
                const double miss = dot(axis, off) - expected;
                surprise += miss * miss / variance;
                // Joseph's form, which stays symmetric and positive.
                Covariance6 keep{};
                for (std::size_t i = 0; i < 6; ++i) {
                    const double gain = ph[i] / variance;
                    error[i] += gain * miss;
                    keep[i][i] = 1.0;
                    for (std::size_t j = 0; j < 3; ++j) {
                        keep[i][j] -= gain * h[j];
                    }
                }
                p = product(product(keep, p, false), keep, true);
                for (std::size_t i = 0; i < 6; ++i) {
                    for (std::size_t j = 0; j < 6; ++j) {
                        p[i][j] += ph[i] / variance * direction.sigma * direction.sigma * (ph[j] / variance);
                    }
                }
            }
            if (!finite(p) || !std::isfinite(surprise)) {
                return std::unexpected(MathError::overflow);
            }
            attitude_ = attitude_.turned({error[0], error[1], error[2]});
            bias_ = plus(bias_, 1.0, {error[3], error[4], error[5]});
            covariance_ = symmetric(p);
            return surprise;
        });
    });
}

}  // namespace nimblecas::astro
