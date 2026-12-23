// The disturbing accelerations.
// @author Olumuyiwa Oluwasanmi

module nimblecas.orbit_perturbations;

import std;
import nimblecas.core;
import nimblecas.astrodynamics;

namespace nimblecas::astro {
namespace {

auto finite(double v) -> bool { return std::isfinite(v); }
auto finite3(const Vec3& v) -> bool { return std::ranges::all_of(v, [](double x) { return std::isfinite(x); }); }
auto positive(double v) -> bool { return std::isfinite(v) && v > 0.0; }
auto dot(const Vec3& a, const Vec3& b) -> double { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
auto cross(const Vec3& a, const Vec3& b) -> Vec3 {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
auto length(const Vec3& a) -> double { return std::hypot(a[0], a[1], a[2]); }
auto checked(const Vec3& v) -> Result<Vec3> {
    if (!finite3(v)) {
        return make_error<Vec3>(MathError::overflow);
    }
    return v;
}

constexpr std::size_t kMaxDegree = 360;

auto valid_field(const GravityField& f) -> bool {
    if (!positive(f.mu) || !positive(f.radius) || f.c.size() != f.s.size() || f.c.size() > kMaxDegree + 1) {
        return false;
    }
    for (std::size_t n = 0; n < f.c.size(); ++n) {
        const auto all = [](const std::vector<double>& row) {
            return std::ranges::all_of(row, [](double x) { return std::isfinite(x); });
        };
        if (f.c[n].size() != n + 1 || f.s[n].size() != n + 1 || !all(f.c[n]) || !all(f.s[n])) {
            return false;
        }
    }
    return true;
}

// The normalized solid harmonics of Cunningham, V + iW, for degrees 0 to `top`.
struct Harmonics {
    std::vector<std::vector<std::complex<double>>> rows;

    [[nodiscard]] auto at(std::size_t n, std::size_t m) const -> std::complex<double> {
        return rows.at(n).at(m);
    }
};

auto harmonics(const Vec3& r, double radius, std::size_t top) -> Harmonics {
    const double distance = length(r);
    const double k = radius / distance / distance;
    const std::complex<double> equatorial{r[0] * k, r[1] * k};
    const double axial = r[2] * k;
    const double shrink = radius * k;  // (radius / distance)^2

    Harmonics h;
    h.rows.resize(top + 1);
    for (std::size_t n = 0; n <= top; ++n) {
        h.rows[n].resize(n + 1);
    }
    h.rows[0][0] = radius / distance;
    for (std::size_t m = 0; m <= top; ++m) {
        const auto md = static_cast<double>(m);
        if (m > 0) {
            const double factor = m == 1 ? std::sqrt(3.0) : std::sqrt((2.0 * md + 1.0) / (2.0 * md));
            const std::size_t lower = m - 1;
            h.rows[m][m] = factor * equatorial * h.at(lower, lower);
        }
        for (std::size_t n = m + 1; n <= top; ++n) {
            const auto nd = static_cast<double>(n);
            const double first = std::sqrt((2.0 * nd + 1.0) * (2.0 * nd - 1.0) / ((nd - md) * (nd + md)));
            const std::size_t one = n - 1;
            std::complex<double> value = first * axial * h.at(one, m);
            if (n >= m + 2) {
                const double second = std::sqrt((2.0 * nd + 1.0) * (nd + md - 1.0) * (nd - md - 1.0) /
                                                ((2.0 * nd - 3.0) * (nd + md) * (nd - md)));
                const std::size_t two = n - 2;
                value -= second * shrink * h.at(two, m);
            }
            h.rows[n][m] = value;
        }
    }
    return h;
}

auto outside(const GravityField& f, const Vec3& r) -> bool {
    return finite3(r) && length(r) >= 0.5 * f.radius && finite(length(r));
}

}  // namespace

auto zonal_field(double mu, double radius, std::span<const double> j) -> Result<GravityField> {
    if (!positive(mu) || !positive(radius) || j.size() > kMaxDegree - 1 ||
        !std::ranges::all_of(j, [](double x) { return std::isfinite(x); })) {
        return make_error<GravityField>(MathError::domain_error);
    }
    GravityField f{.mu = mu, .radius = radius};
    for (std::size_t n = 0; n < j.size() + 2; ++n) {
        f.c.emplace_back(n + 1, 0.0);
        f.s.emplace_back(n + 1, 0.0);
    }
    std::size_t n = 2;
    for (const double value : j) {
        f.c.at(n).front() = -value / std::sqrt(2.0 * static_cast<double>(n) + 1.0);
        ++n;
    }
    return f;
}

auto harmonic_potential(const GravityField& field, const Vec3& r) -> Result<double> {
    if (!valid_field(field) || !outside(field, r)) {
        return make_error<double>(MathError::domain_error);
    }
    if (field.c.size() < 2) {
        return 0.0;
    }
    const Harmonics h = harmonics(r, field.radius, field.c.size() - 1);
    double sum = 0.0;
    for (std::size_t n = field.c.size(); n-- > 1;) {
        for (std::size_t m = 0; m <= n; ++m) {
            const auto value = h.at(n, m);
            sum += field.c[n][m] * value.real() + field.s[n][m] * value.imag();
        }
    }
    const double out = field.mu / field.radius * sum;
    if (!finite(out)) {
        return make_error<double>(MathError::overflow);
    }
    return out;
}

// Montenbruck and Gill (3.33), with the ratios of the normalizations folded into the factors.
auto harmonic_acceleration(const GravityField& field, const Vec3& r) -> Result<Vec3> {
    if (!valid_field(field) || !outside(field, r)) {
        return make_error<Vec3>(MathError::domain_error);
    }
    if (field.c.size() < 2) {
        return Vec3{};
    }
    const Harmonics h = harmonics(r, field.radius, field.c.size());
    Vec3 sum{};
    for (std::size_t n = field.c.size(); n-- > 1;) {
        const auto nd = static_cast<double>(n);
        const double common = (2.0 * nd + 1.0) / (2.0 * nd + 3.0);
        for (std::size_t m = 0; m <= n; ++m) {
            const auto md = static_cast<double>(m);
            const double c = field.c[n][m];
            const double s = field.s[n][m];
            const auto same = h.at(n + 1, m);
            sum[2] += std::sqrt(common * (nd + md + 1.0) * (nd - md + 1.0)) *
                      (-c * same.real() - s * same.imag());
            if (m == 0) {
                const double up = std::sqrt(common * (nd + 2.0) * (nd + 1.0) / 2.0);
                const auto next = h.at(n + 1, 1);
                sum[0] += up * -c * next.real();
                sum[1] += up * -c * next.imag();
                continue;
            }
            // d_m = 2 for m > 0; d_(m-1) is 1 at m = 1.
            const double up = 0.5 * std::sqrt(common * (nd + md + 2.0) * (nd + md + 1.0));
            const double down = 0.5 * std::sqrt(common * (m == 1 ? 2.0 : 1.0) * (nd - md + 2.0) * (nd - md + 1.0));
            const auto higher = h.at(n + 1, m + 1);
            const auto lower = h.at(n + 1, m - 1);
            sum[0] += up * (-c * higher.real() - s * higher.imag()) +
                      down * (c * lower.real() + s * lower.imag());
            sum[1] += up * (-c * higher.imag() + s * higher.real()) +
                      down * (-c * lower.imag() + s * lower.real());
        }
    }
    const double scale = field.mu / field.radius / field.radius;
    return checked({scale * sum[0], scale * sum[1], scale * sum[2]});
}

auto third_body(const Vec3& r, const Vec3& body, double body_mu) -> Result<Vec3> {
    if (!finite3(r) || !finite3(body) || !finite(body_mu) || body_mu < 0.0) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const Vec3 d{body[0] - r[0], body[1] - r[1], body[2] - r[2]};
    const double distance = length(d);
    const double far = length(body);
    if (!(distance > 0.0) || !(far > 0.0)) {
        return make_error<Vec3>(MathError::domain_error);
    }
    // q = (|d|^2 - |s|^2) / |s|^2, and f = (1 + q)^(3/2) - 1 without cancellation.
    const Vec3 half{r[0] - 2.0 * body[0], r[1] - 2.0 * body[1], r[2] - 2.0 * body[2]};
    const double q = dot(r, half) / far / far;
    const double f = q * (3.0 + q * (3.0 + q)) / (1.0 + std::pow(1.0 + q, 1.5));
    const double k = -body_mu / distance / distance / distance;
    return checked({k * (r[0] + f * body[0]), k * (r[1] + f * body[1]), k * (r[2] + f * body[2])});
}

auto air_density(const Atmosphere& air, double altitude) -> Result<double> {
    if (!finite(air.reference_density) || air.reference_density < 0.0 || !finite(air.reference_altitude) ||
        !positive(air.scale_height) || !finite(altitude)) {
        return make_error<double>(MathError::domain_error);
    }
    const double out = air.reference_density *
                       std::exp(-(altitude - air.reference_altitude) / air.scale_height);
    if (!finite(out)) {
        return make_error<double>(MathError::overflow);
    }
    return out;
}

auto drag(const State& state, double ballistic, const Atmosphere& air) -> Result<Vec3> {
    if (!finite3(state.r) || !finite3(state.v) || !finite(ballistic) || ballistic < 0.0 ||
        !positive(air.body_radius) || !finite(air.rotation_rate)) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const auto density = air_density(air, length(state.r) - air.body_radius);
    if (!density) {
        return make_error<Vec3>(density.error());
    }
    const Vec3 wind = cross({0.0, 0.0, air.rotation_rate}, state.r);
    const Vec3 v{state.v[0] - wind[0], state.v[1] - wind[1], state.v[2] - wind[2]};
    const double k = -0.5 * ballistic * *density * length(v);
    return checked({k * v[0], k * v[1], k * v[2]});
}

auto solar_pressure(const Vec3& r, const Vec3& sun, double coefficient, const Radiation& radiation)
    -> Result<Vec3> {
    if (!finite(coefficient) || coefficient < 0.0 || !finite(radiation.pressure) ||
        radiation.pressure < 0.0 || !positive(radiation.unit_distance)) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const auto hidden = shadow_fraction(r, sun, radiation.body_radius, radiation.sun_radius);
    if (!hidden) {
        return make_error<Vec3>(hidden.error());
    }
    const Vec3 d{r[0] - sun[0], r[1] - sun[1], r[2] - sun[2]};
    const double distance = length(d);
    const double ratio = radiation.unit_distance / distance;
    const double k = radiation.pressure * coefficient * ratio * ratio * (1.0 - *hidden) / distance;
    return checked({k * d[0], k * d[1], k * d[2]});
}

auto relativity(const State& state, double mu, double light_speed) -> Result<Vec3> {
    const double r = length(state.r);
    if (!finite3(state.r) || !finite3(state.v) || !positive(mu) || !positive(light_speed) || !positive(r)) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const double k = mu / r / r / r / light_speed / light_speed;
    const double radial = 4.0 * mu / r - dot(state.v, state.v);
    const double along = 4.0 * dot(state.r, state.v);
    return checked({k * (radial * state.r[0] + along * state.v[0]),
                    k * (radial * state.r[1] + along * state.v[1]),
                    k * (radial * state.r[2] + along * state.v[2])});
}

auto local_components(const State& state, const Vec3& a) -> Result<Vec3> {
    const double r = length(state.r);
    const Vec3 momentum = cross(state.r, state.v);
    const double h = length(momentum);
    if (!finite3(a) || !positive(r) || !positive(h)) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const Vec3 x{state.r[0] / r, state.r[1] / r, state.r[2] / r};
    const Vec3 z{momentum[0] / h, momentum[1] / h, momentum[2] / h};
    return checked({dot(a, x), dot(a, cross(z, x)), dot(a, z)});
}

}  // namespace nimblecas::astro
