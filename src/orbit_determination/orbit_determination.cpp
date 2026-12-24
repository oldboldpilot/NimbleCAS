// Initial orbit determination, batch least squares and filtering.
// @author Olumuyiwa Oluwasanmi

module nimblecas.orbit_determination;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.astrodynamics;
import nimblecas.kalman;

namespace nimblecas::astro {
namespace {

constexpr double kPi = std::numbers::pi;
constexpr double kTwoPi = 2.0 * std::numbers::pi;

auto finite(double v) -> bool { return std::isfinite(v); }
auto finite3(const Vec3& v) -> bool { return std::ranges::all_of(v, [](double x) { return std::isfinite(x); }); }
auto positive(double v) -> bool { return std::isfinite(v) && v > 0.0; }
auto dot(const Vec3& a, const Vec3& b) -> double { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
auto cross(const Vec3& a, const Vec3& b) -> Vec3 {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
auto length(const Vec3& a) -> double { return std::hypot(a[0], a[1], a[2]); }
auto combine(double a, const Vec3& x, double b, const Vec3& y) -> Vec3 {
    return {a * x[0] + b * y[0], a * x[1] + b * y[1], a * x[2] + b * y[2]};
}
auto unit(const Vec3& a) -> std::optional<Vec3> {
    const double n = length(a);
    if (!finite3(a) || !positive(n)) {
        return std::nullopt;
    }
    return Vec3{a[0] / n, a[1] / n, a[2] / n};
}

using Vector6 = std::array<double, 6>;

// Solves a x = b for symmetric positive definite a after scaling by its diagonal; nullopt when a
// is not positive definite to working precision.
struct Factor {
    Matrix6 lower{};
    Vector6 scale{};

    [[nodiscard]] auto solve(const Vector6& b) const -> Vector6 {
        Vector6 x{};
        for (std::size_t i = 0; i < 6; ++i) {
            double s = b.at(i) * scale.at(i);
            for (std::size_t k = 0; k < i; ++k) {
                s -= lower.at(i).at(k) * x.at(k);
            }
            x.at(i) = s / lower.at(i).at(i);
        }
        for (std::size_t i = 6; i-- > 0;) {
            double s = x.at(i);
            for (std::size_t k = i + 1; k < 6; ++k) {
                s -= lower.at(k).at(i) * x.at(k);
            }
            x.at(i) = s / lower.at(i).at(i);
        }
        for (std::size_t i = 0; i < 6; ++i) {
            x.at(i) *= scale.at(i);
        }
        return x;
    }
};

auto factor(const Matrix6& a) -> std::optional<Factor> {
    Factor f;
    for (std::size_t i = 0; i < 6; ++i) {
        const double d = a.at(i).at(i);
        if (!positive(d)) {
            return std::nullopt;
        }
        f.scale.at(i) = 1.0 / std::sqrt(d);
    }
    for (std::size_t i = 0; i < 6; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            double s = a.at(i).at(j) * f.scale.at(i) * f.scale.at(j);
            for (std::size_t k = 0; k < j; ++k) {
                s -= f.lower.at(i).at(k) * f.lower.at(j).at(k);
            }
            if (i != j) {
                f.lower.at(i).at(j) = s / f.lower.at(j).at(j);
            } else if (s > 1e-13 && finite(s)) {
                f.lower.at(i).at(i) = std::sqrt(s);
            } else {
                return std::nullopt;
            }
        }
    }
    return f;
}

// --- Measurements --------------------------------------------------------------------------------

struct Model {
    std::size_t count = 1;
    std::array<double, 2> value{};
    std::array<Vector6, 2> partials{};  // by the state at the time of the observation
};

auto valid(const Observation& o) -> bool {
    return finite(o.time) && finite3(o.station) && finite3(o.station_velocity) && finite(o.value) &&
           finite(o.value2) && positive(o.sigma);
}

auto model(const State& s, const Observation& o) -> std::optional<Model> {
    const Vec3 d = combine(1.0, s.r, -1.0, o.station);
    const double range = length(d);
    if (!positive(range)) {
        return std::nullopt;
    }
    const Vec3 u{d[0] / range, d[1] / range, d[2] / range};
    Model m;
    if (o.kind == Measurement::range) {
        m.value[0] = range;
        m.partials[0] = {u[0], u[1], u[2], 0.0, 0.0, 0.0};
    } else if (o.kind == Measurement::range_rate) {
        const Vec3 w = combine(1.0, s.v, -1.0, o.station_velocity);
        const double rate = dot(u, w);
        const Vec3 across = combine(1.0 / range, w, -rate / range, u);
        m.value[0] = rate;
        m.partials[0] = {across[0], across[1], across[2], u[0], u[1], u[2]};
    } else {
        const double equatorial = std::hypot(u[0], u[1]);
        if (!(equatorial > 1e-12)) {
            return std::nullopt;
        }
        m.count = 2;
        m.value = {std::atan2(u[1], u[0]), std::atan2(u[2], equatorial)};
        const double ce = range * equatorial;
        m.partials[0] = {-u[1] / equatorial / ce, u[0] / equatorial / ce, 0.0, 0.0, 0.0, 0.0};
        m.partials[1] = {-u[0] * u[2] / ce, -u[1] * u[2] / ce, equatorial / range, 0.0, 0.0, 0.0};
    }
    return m;
}

// Residuals divided by sigma. For directions the right ascension is measured on the sky.
auto residuals(const Model& m, const Observation& o) -> std::array<double, 2> {
    if (o.kind != Measurement::direction) {
        return {(o.value - m.value[0]) / o.sigma, 0.0};
    }
    return {std::remainder(o.value - m.value[0], kTwoPi) * std::cos(m.value[1]) / o.sigma,
            (o.value2 - m.value[1]) / o.sigma};
}

// --- Angles only ---------------------------------------------------------------------------------

struct Arc {
    std::array<double, 3> t;
    std::array<Vec3, 3> station;
    std::array<Vec3, 3> u;
};

auto arc_of(const std::array<Sighting, 3>& s, double mu) -> std::optional<Arc> {
    Arc a{};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto u = unit(s.at(i).direction);
        if (!u || !finite3(s.at(i).station) || !finite(s.at(i).time)) {
            return std::nullopt;
        }
        a.t.at(i) = s.at(i).time;
        a.station.at(i) = s.at(i).station;
        a.u.at(i) = *u;
    }
    if (!(a.t[0] < a.t[1]) || !(a.t[1] < a.t[2]) || !positive(mu)) {
        return std::nullopt;
    }
    return a;
}

// Newton's method on the six components of the middle state until the three directions agree.
auto refine(const Arc& arc, State state, double mu) -> Result<State> {
    // Two tangent vectors at each observed direction.
    std::array<std::array<Vec3, 2>, 3> basis{};
    for (std::size_t i = 0; i < 3; ++i) {
        const Vec3& u = arc.u.at(i);
        const Vec3 axis = std::abs(u[2]) < 0.9 ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
        const auto e = unit(cross(axis, u));
        if (!e) {
            return make_error<State>(MathError::domain_error);
        }
        basis.at(i) = {*e, cross(u, *e)};
    }
    return try_find_first(std::views::iota(0, 60), [&](int iteration) -> Result<std::optional<State>> {
        Matrix6 jacobian{};
        Vector6 miss{};
        double worst = 0.0;
        return try_for_each(std::views::iota(0UZ, 3UZ), [&](std::size_t i) -> Result<void> {
            return propagate_with_transition(state, arc.t.at(i) - arc.t[1], mu).and_then([&](const auto& there) -> Result<void> {
                const Vec3 d = combine(1.0, there.state.r, -1.0, arc.station.at(i));
                const double range = length(d);
                if (!positive(range) || !(dot(d, arc.u.at(i)) > 0.0)) {
                    return make_error<void>(MathError::not_converged);
                }
                const Vec3 u{d[0] / range, d[1] / range, d[2] / range};
                for (std::size_t c = 0; c < 2; ++c) {
                    const Vec3& e = basis.at(i).at(c);
                    const std::size_t row = 2 * i + c;
                    miss.at(row) = dot(u, e);
                    worst = std::max(worst, std::abs(miss.at(row)));
                    const Vec3 g = combine(1.0 / range, e, -dot(u, e) / range, u);
                    for (std::size_t j = 0; j < 6; ++j) {
                        double sum = 0.0;
                        for (std::size_t k = 0; k < 3; ++k) {
                            sum += g.at(k) * there.transition.at(k).at(j);
                        }
                        jacobian.at(row).at(j) = sum;
                    }
                }
                return {};
            });
        }).and_then([&]() -> Result<std::optional<State>> {
            if (worst <= 1e-12) {
                return state;
            }
            // Columns scaled by the state, then Gaussian elimination with partial pivoting.
            const double r = length(state.r);
            const double v = std::sqrt(mu / r);
            const Vector6 scale{r, r, r, v, v, v};
            for (auto& row : jacobian) {
                for (std::size_t j = 0; j < 6; ++j) {
                    row.at(j) *= scale.at(j);
                }
            }
            for (std::size_t c = 0; c < 6; ++c) {
                std::size_t pivot = c;
                for (std::size_t i = c + 1; i < 6; ++i) {
                    if (std::abs(jacobian.at(i).at(c)) > std::abs(jacobian.at(pivot).at(c))) {
                        pivot = i;
                    }
                }
                std::swap(jacobian.at(c), jacobian.at(pivot));
                std::swap(miss.at(c), miss.at(pivot));
                if (!(std::abs(jacobian.at(c).at(c)) > 1e-14)) {
                    return make_error<std::optional<State>>(MathError::domain_error);
                }
                for (std::size_t i = c + 1; i < 6; ++i) {
                    const double f = jacobian.at(i).at(c) / jacobian.at(c).at(c);
                    for (std::size_t j = c; j < 6; ++j) {
                        jacobian.at(i).at(j) -= f * jacobian.at(c).at(j);
                    }
                    miss.at(i) -= f * miss.at(c);
                }
            }
            Vector6 step{};
            for (std::size_t i = 6; i-- > 0;) {
                double s = -miss.at(i);
                for (std::size_t j = i + 1; j < 6; ++j) {
                    s -= jacobian.at(i).at(j) * step.at(j);
                }
                step.at(i) = s / jacobian.at(i).at(i);
            }
            // Not more than a fifth of the state at a time.
            double largest = 0.0;
            for (const double s : step) {
                largest = std::max(largest, std::abs(s));
            }
            const double damping = largest > 0.2 ? 0.2 / largest : 1.0;
            for (std::size_t k = 0; k < 3; ++k) {
                state.r.at(k) += damping * step.at(k) * scale.at(k);
                state.v.at(k) += damping * step.at(3 + k) * scale.at(3 + k);
            }
            if (!finite3(state.r) || !finite3(state.v)) {
                return make_error<std::optional<State>>(MathError::not_converged);
            }
            return {};
        });
    }).and_then([&](auto settled) -> Result<State> {
        if (settled) {
            return *std::move(settled);
        }
        return make_error<State>(MathError::not_converged);
    });
}

// The real positive roots of x^8 + a x^6 + b x^3 + c, by sign changes on a logarithmic grid.
auto positive_roots(double a, double b, double c) -> std::vector<double> {
    const auto p = [&](double x) {
        const double x3 = x * x * x;
        return (x * x + a) * x3 * x3 + b * x3 + c;
    };
    const double bound = 2.0 * std::max({std::sqrt(std::abs(a)), std::pow(std::abs(b), 0.2),
                                         std::pow(std::abs(c), 0.125)});
    std::vector<double> roots;
    if (!positive(bound)) {
        return roots;
    }
    constexpr int kSteps = 4000;
    double low = bound * 1e-8;
    double at_low = p(low);
    for (int i = 1; i <= kSteps; ++i) {
        const double high = bound * std::pow(10.0, -8.0 * (1.0 - static_cast<double>(i) / kSteps));
        const double at_high = p(high);
        if (std::signbit(at_low) != std::signbit(at_high)) {
            double lo = low;
            double hi = high;
            for (int k = 0; k < 100; ++k) {
                const double mid = 0.5 * (lo + hi);
                (std::signbit(p(mid)) == std::signbit(at_low) ? lo : hi) = mid;
            }
            roots.push_back(0.5 * (lo + hi));
        }
        low = high;
        at_low = at_high;
    }
    return roots;
}

auto collect(std::vector<State>& found, const Result<State>& s) -> void {
    if (!s) {
        return;
    }
    const bool known = std::ranges::any_of(found, [&](const State& other) {
        return length(combine(1.0, other.r, -1.0, s->r)) <= 1e-6 * length(s->r);
    });
    if (!known) {
        found.push_back(*s);
    }
}

}  // namespace

auto gibbs(const Vec3& r1, const Vec3& r2, const Vec3& r3, double mu, double tolerance) -> Result<Vec3> {
    const auto u1 = unit(r1);
    const auto u2 = unit(r2);
    const auto u3 = unit(r3);
    if (!u1 || !u2 || !u3 || !positive(mu) || !(tolerance >= 0.0)) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const double degree = kPi / 180.0;
    const auto angle = [](const Vec3& a, const Vec3& b) { return std::atan2(length(cross(a, b)), dot(a, b)); };
    const auto normal = unit(cross(*u1, *u3));
    if (angle(*u1, *u2) < degree || angle(*u2, *u3) < degree) {
        return make_error<Vec3>(MathError::not_implemented);
    }
    // When the first and last are opposite, the plane comes from the first pair.
    const auto plane = normal && length(cross(*u1, *u3)) > 0.1 ? normal : unit(cross(*u1, *u2));
    if (!plane || std::abs(std::asin(std::clamp(std::abs(dot(*u2, *plane)) + std::abs(dot(*u3, *plane)), 0.0, 1.0))) >
                      tolerance) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const double a = length(r1);
    const double b = length(r2);
    const double c = length(r3);
    const Vec3 c23 = cross(r2, r3);
    const Vec3 c31 = cross(r3, r1);
    const Vec3 c12 = cross(r1, r2);
    Vec3 d{};
    Vec3 n{};
    Vec3 s{};
    for (std::size_t i = 0; i < 3; ++i) {
        d.at(i) = c23.at(i) + c31.at(i) + c12.at(i);
        n.at(i) = a * c23.at(i) + b * c31.at(i) + c * c12.at(i);
        s.at(i) = (b - c) * r1.at(i) + (c - a) * r2.at(i) + (a - b) * r3.at(i);
    }
    const double product = length(n) * length(d);
    if (!positive(product) || !(dot(n, d) > 0.0)) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const double k = std::sqrt(mu / product);
    const Vec3 out = combine(k / b, cross(d, r2), k, s);
    if (!finite3(out)) {
        return make_error<Vec3>(MathError::overflow);
    }
    return out;
}

auto herrick_gibbs(const Vec3& r1, const Vec3& r2, const Vec3& r3, double t1, double t2, double t3, double mu,
                   double tolerance) -> Result<Vec3> {
    const auto u1 = unit(r1);
    const auto u2 = unit(r2);
    const auto u3 = unit(r3);
    if (!u1 || !u2 || !u3 || !positive(mu) || !(tolerance >= 0.0) || !(t1 < t2) || !(t2 < t3) || !finite(t1) ||
        !finite(t3)) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const auto angle = [](const Vec3& a, const Vec3& b) { return std::atan2(length(cross(a, b)), dot(a, b)); };
    // Below a microradian the rounding of the positions swamps their differences.
    const double most = 5.0 * kPi / 180.0;
    if (angle(*u1, *u2) > most || angle(*u2, *u3) > most || angle(*u1, *u2) < 1e-6 || angle(*u2, *u3) < 1e-6) {
        return make_error<Vec3>(MathError::not_implemented);
    }
    const auto normal = unit(cross(*u1, *u3));
    if (!normal || std::asin(std::clamp(std::abs(dot(*u2, *normal)), 0.0, 1.0)) > tolerance) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const double a = t3 - t2;
    const double b = t3 - t1;
    const double c = t2 - t1;
    const auto term = [mu](const Vec3& r) {
        const double n = length(r);
        return mu / (12.0 * n * n * n);
    };
    const double k1 = -a * (1.0 / (c * b) + term(r1));
    const double k2 = (a - c) * (1.0 / (c * a) + term(r2));
    const double k3 = c * (1.0 / (a * b) + term(r3));
    const Vec3 out{k1 * r1[0] + k2 * r2[0] + k3 * r3[0], k1 * r1[1] + k2 * r2[1] + k3 * r3[1],
                   k1 * r1[2] + k2 * r2[2] + k3 * r3[2]};
    if (!finite3(out)) {
        return make_error<Vec3>(MathError::overflow);
    }
    return out;
}

auto line_of_sight_direction(double right_ascension, double declination) -> Result<Vec3> {
    if (!finite(right_ascension) || !(std::abs(declination) <= kPi / 2.0)) {
        return make_error<Vec3>(MathError::domain_error);
    }
    const double c = std::cos(declination);
    return Vec3{c * std::cos(right_ascension), c * std::sin(right_ascension), std::sin(declination)};
}

auto gauss_angles(const std::array<Sighting, 3>& sightings, double mu) -> Result<std::vector<State>> {
    using Out = std::vector<State>;
    const auto arc = arc_of(sightings, mu);
    if (!arc) {
        return make_error<Out>(MathError::domain_error);
    }
    const auto& u = arc->u;
    const std::array<Vec3, 3> p{cross(u[1], u[2]), cross(u[0], u[2]), cross(u[0], u[1])};
    const double d0 = dot(u[0], p[0]);
    if (!(std::abs(d0) > 1e-12)) {
        return make_error<Out>(MathError::domain_error);  // coplanar lines of sight
    }
    const double tau1 = arc->t[0] - arc->t[1];
    const double tau3 = arc->t[2] - arc->t[1];
    const double tau = tau3 - tau1;
    const auto d = [&](std::size_t i, std::size_t j) { return dot(arc->station.at(i), p.at(j)); };
    const double a = (-d(0, 1) * tau3 / tau + d(1, 1) + d(2, 1) * tau1 / tau) / d0;
    const double b = (d(0, 1) * (tau3 * tau3 - tau * tau) * tau3 / tau +
                      d(2, 1) * (tau * tau - tau1 * tau1) * tau1 / tau) /
                     (6.0 * d0);
    const double e = dot(arc->station[1], u[1]);
    const double s2 = dot(arc->station[1], arc->station[1]);
    const auto radii = positive_roots(-(a * a + 2.0 * a * e + s2), -2.0 * mu * b * (a + e), -mu * mu * b * b);

    Out found;
    for (const double r : radii) {
        const double k = mu / (r * r * r);
        const double rho2 = a + mu * b / (r * r * r);
        if (!(rho2 > 0.0)) {
            continue;
        }
        const double rho1 = ((6.0 * (d(2, 0) * tau1 / tau3 + d(1, 0) * tau / tau3) * r * r * r +
                              mu * d(2, 0) * (tau * tau - tau1 * tau1) * tau1 / tau3) /
                                 (6.0 * r * r * r + mu * (tau * tau - tau3 * tau3)) -
                             d(0, 0)) /
                            d0;
        const double rho3 = ((6.0 * (d(0, 2) * tau3 / tau1 - d(1, 2) * tau / tau1) * r * r * r +
                              mu * d(0, 2) * (tau * tau - tau3 * tau3) * tau3 / tau1) /
                                 (6.0 * r * r * r + mu * (tau * tau - tau1 * tau1)) -
                             d(2, 2)) /
                            d0;
        const Vec3 r1 = combine(1.0, arc->station[0], rho1, u[0]);
        const Vec3 r2 = combine(1.0, arc->station[1], rho2, u[1]);
        const Vec3 r3 = combine(1.0, arc->station[2], rho3, u[2]);
        const double f1 = 1.0 - 0.5 * k * tau1 * tau1;
        const double f3 = 1.0 - 0.5 * k * tau3 * tau3;
        const double g1 = tau1 - k * tau1 * tau1 * tau1 / 6.0;
        const double g3 = tau3 - k * tau3 * tau3 * tau3 / 6.0;
        const double det = f1 * g3 - f3 * g1;
        const Vec3 v2 = combine(-f3 / det, r1, f1 / det, r3);
        if (finite3(r2) && finite3(v2)) {
            collect(found, refine(*arc, {r2, v2}, mu));
        }
    }
    if (found.empty()) {
        return make_error<Out>(MathError::not_converged);
    }
    return found;
}

auto laplace_angles(const std::array<Sighting, 3>& sightings, double mu) -> Result<std::vector<State>> {
    using Out = std::vector<State>;
    const auto arc = arc_of(sightings, mu);
    if (!arc) {
        return make_error<Out>(MathError::domain_error);
    }
    // Derivatives at the middle time of the quadratics through the three observations.
    const double a = arc->t[0] - arc->t[1];
    const double c = arc->t[2] - arc->t[1];
    const std::array first{-c / (a * (a - c)), -(a + c) / (a * c), -a / (c * (c - a))};
    const std::array second{2.0 / (a * (a - c)), 2.0 / (a * c), 2.0 / (c * (c - a))};
    Vec3 du{};
    Vec3 ddu{};
    Vec3 ds{};
    Vec3 dds{};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t k = 0; k < 3; ++k) {
            du.at(k) += first.at(i) * arc->u.at(i).at(k);
            ddu.at(k) += second.at(i) * arc->u.at(i).at(k);
            ds.at(k) += first.at(i) * arc->station.at(i).at(k);
            dds.at(k) += second.at(i) * arc->station.at(i).at(k);
        }
    }
    // rho'' u + 2 rho' u' + rho (u'' + mu u / r^3) = -(S'' + mu S / r^3)
    const Vec3& u = arc->u[1];
    const Vec3& s = arc->station[1];
    const double det = dot(u, cross(du, ddu));
    if (!(std::abs(det) > 1e-18) || !finite(det)) {
        return make_error<Out>(MathError::domain_error);
    }
    const double d1 = dot(u, cross(du, dds));
    const double d2 = dot(u, cross(du, s));
    const double aa = -d1 / det;
    const double bb = -d2 / det;  // rho = aa + mu bb / r^3
    const double e = dot(s, u);
    const auto radii = positive_roots(-(aa * aa + 2.0 * aa * e + dot(s, s)), -2.0 * mu * bb * (aa + e),
                                      -mu * mu * bb * bb);
    Out found;
    for (const double r : radii) {
        const double k = mu / (r * r * r);
        const double rho = aa + bb * k;
        if (!(rho > 0.0)) {
            continue;
        }
        const double d3 = dot(u, cross(dds, ddu));
        const double d4 = dot(u, cross(s, ddu));
        const double rate = -(d3 + k * d4) / (2.0 * det);
        const Vec3 r2 = combine(1.0, s, rho, u);
        const Vec3 v2{ds[0] + rate * u[0] + rho * du[0], ds[1] + rate * u[1] + rho * du[1],
                      ds[2] + rate * u[2] + rho * du[2]};
        if (finite3(r2) && finite3(v2)) {
            collect(found, refine(*arc, {r2, v2}, mu));
        }
    }
    if (found.empty()) {
        return make_error<Out>(MathError::not_converged);
    }
    return found;
}

auto double_r(const std::array<Sighting, 3>& sightings, double range1, double range3, double mu, bool retrograde)
    -> Result<State> {
    const auto arc = arc_of(sightings, mu);
    if (!arc || !positive(range1) || !positive(range3)) {
        return make_error<State>(MathError::domain_error);
    }
    const auto middle = [&](double a, double b) -> Result<State> {
        const Vec3 r1 = combine(1.0, arc->station[0], a, arc->u[0]);
        const Vec3 r3 = combine(1.0, arc->station[2], b, arc->u[2]);
        return lambert(r1, r3, arc->t[2] - arc->t[0], mu, 0, retrograde).and_then([&](const auto& path) -> Result<State> {
            if (path.empty()) {
                return make_error<State>(MathError::not_converged);
            }
            return propagate({r1, path.front().v1}, arc->t[1] - arc->t[0], mu);
        });
    };
    // The middle direction: two tangential components of the computed one.
    const Vec3& u = arc->u[1];
    const Vec3 axis = std::abs(u[2]) < 0.9 ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
    const auto e = unit(cross(axis, u));
    if (!e) {
        return make_error<State>(MathError::domain_error);
    }
    const Vec3 n = cross(u, *e);
    const auto miss = [&](const State& s) -> std::array<double, 2> {
        const Vec3 d = combine(1.0, s.r, -1.0, arc->station[1]);
        const double size = length(d);
        return {dot(d, *e) / size, dot(d, n) / size};
    };
    double a = range1;
    double b = range3;
    // Two equations in two unknowns by differences, until close enough for the refinement.
    return try_find_first(std::views::iota(0, 40), [&](int iteration) -> Result<std::optional<State>> {
        return middle(a, b).and_then([&](const auto& here) -> Result<std::optional<State>> {
            const auto f = miss(here);
            if (std::hypot(f[0], f[1]) < 1e-7) {
                return refine(*arc, here, mu);
            }
            const double ha = 1e-6 * a;
            const double hb = 1e-6 * b;
            const auto pa = middle(a + ha, b);
            const auto pb = middle(a, b + hb);
            if (!pa || !pb) {
                return make_error<std::optional<State>>(MathError::not_converged);
            }
            const auto fa = miss(*pa);
            const auto fb = miss(*pb);
            const double j00 = (fa[0] - f[0]) / ha;
            const double j10 = (fa[1] - f[1]) / ha;
            const double j01 = (fb[0] - f[0]) / hb;
            const double j11 = (fb[1] - f[1]) / hb;
            const double det = j00 * j11 - j01 * j10;
            if (det == 0.0 || !finite(det)) {
                return make_error<std::optional<State>>(MathError::domain_error);
            }
            const double da = (-f[0] * j11 + f[1] * j01) / det;
            const double db = (-f[1] * j00 + f[0] * j10) / det;
            const double damping = std::min({1.0, 0.3 * a / std::max(std::abs(da), 1e-300),
                                             0.3 * b / std::max(std::abs(db), 1e-300)});
            a += damping * da;
            b += damping * db;
            return {};
        });
    }).and_then([&](auto decided) -> Result<State> {
        if (decided) {
            return *std::move(decided);
        }
        return make_error<State>(MathError::not_converged);
    });
}

auto predicted_observation(const State& state, const Observation& observation)
    -> Result<std::array<double, 2>> {
    if (!finite3(state.r) || !finite3(state.v) || !valid(observation)) {
        return make_error<std::array<double, 2>>(MathError::domain_error);
    }
    const auto m = model(state, observation);
    if (!m) {
        return make_error<std::array<double, 2>>(MathError::domain_error);
    }
    if (!finite(m->value[0]) || !finite(m->value[1])) {
        return make_error<std::array<double, 2>>(MathError::overflow);
    }
    return m->value;
}

auto batch_least_squares(std::span<const Observation> observations, const State& initial, double epoch,
                         double mu, int max_iterations) -> Result<Fit> {
    std::size_t components = 0;
    for (const Observation& o : observations) {
        if (!valid(o)) {
            return make_error<Fit>(MathError::domain_error);
        }
        components += o.kind == Measurement::direction ? 2 : 1;
    }
    if (components < 6 || !finite3(initial.r) || !finite3(initial.v) || !finite(epoch) || !positive(mu) ||
        max_iterations < 1 || max_iterations > 200) {
        return make_error<Fit>(MathError::domain_error);
    }

    struct Normal {
        Matrix6 a{};
        Vector6 b{};
        double sum = 0.0;  // of squared weighted residuals
    };
    const auto assemble = [&](const State& state) -> Result<Normal> {
        Normal n;
        return try_for_each(observations, [&](const Observation& o) -> Result<void> {
            return propagate_with_transition(state, o.time - epoch, mu).and_then([&](const auto& there) -> Result<void> {
                const auto m = model(there.state, o);
                if (!m) {
                    return make_error<void>(MathError::domain_error);
                }
                const auto res = residuals(*m, o);
                for (std::size_t c = 0; c < m->count; ++c) {
                    const double weight =
                        (o.kind == Measurement::direction && c == 0 ? std::cos(m->value[1]) : 1.0) / o.sigma;
                    Vector6 row{};
                    for (std::size_t j = 0; j < 6; ++j) {
                        double s = 0.0;
                        for (std::size_t k = 0; k < 6; ++k) {
                            s += m->partials.at(c).at(k) * there.transition.at(k).at(j);
                        }
                        row.at(j) = s * weight;
                    }
                    n.sum += res.at(c) * res.at(c);
                    for (std::size_t i = 0; i < 6; ++i) {
                        n.b.at(i) += row.at(i) * res.at(c);
                        for (std::size_t j = 0; j < 6; ++j) {
                            n.a.at(i).at(j) += row.at(i) * row.at(j);
                        }
                    }
                }
                return {};
            });
        }).and_then([&]() -> Result<Normal> {
            if (!finite(n.sum)) {
                return make_error<Normal>(MathError::overflow);
            }
            return std::move(n);
        });
    };

    State state = initial;
    auto current = assemble(state);
    if (!current) {
        return make_error<Fit>(current.error());
    }
    for (int iteration = 1; iteration <= max_iterations; ++iteration) {
        const auto f = factor(current->a);
        if (!f) {
            return make_error<Fit>(MathError::domain_error);
        }
        const Vector6 step = f->solve(current->b);
        // The expected reduction of the sum of squares: the step measured in its own uncertainty.
        double gain = 0.0;
        for (std::size_t i = 0; i < 6; ++i) {
            gain += step.at(i) * current->b.at(i);
        }
        if (gain <= 1e-10 * std::max(current->sum, 1.0)) {
            Fit fit{.state = state, .rms = std::sqrt(current->sum / static_cast<double>(components)),
                    .iterations = iteration};
            for (std::size_t j = 0; j < 6; ++j) {
                Vector6 e{};
                e.at(j) = 1.0;
                const Vector6 column = f->solve(e);
                for (std::size_t i = 0; i < 6; ++i) {
                    fit.covariance.at(i).at(j) = column.at(i);
                }
            }
            return fit;
        }
        bool better = false;
        double size = 1.0;
        for (int halving = 0; halving < 30 && !better; ++halving, size *= 0.5) {
            State trial = state;
            for (std::size_t k = 0; k < 3; ++k) {
                trial.r.at(k) += size * step.at(k);
                trial.v.at(k) += size * step.at(3 + k);
            }
            const auto next = assemble(trial);
            if (next && next->sum < current->sum) {
                state = trial;
                current = next;
                better = true;
            }
        }
        if (!better) {
            return make_error<Fit>(MathError::not_converged);
        }
    }
    return make_error<Fit>(MathError::not_converged);
}

auto orbit_estimate(const State& state, const Matrix6& covariance) -> Result<kalman::KalmanState> {
    kalman::KalmanState out;
    out.dim = 6;
    out.x = {state.r[0], state.r[1], state.r[2], state.v[0], state.v[1], state.v[2]};
    for (const auto& row : covariance) {
        out.P.insert(out.P.end(), row.begin(), row.end());
    }
    if (!factor(covariance) || !std::ranges::all_of(out.x, [](double v) { return std::isfinite(v); })) {
        return make_error<kalman::KalmanState>(MathError::domain_error);
    }
    return out;
}

namespace {

auto state_of(std::span<const double> x) -> State { return {{x[0], x[1], x[2]}, {x[3], x[4], x[5]}}; }

auto six(const kalman::KalmanState& s) -> bool { return s.dim == 6 && s.x.size() == 6 && s.P.size() == 36; }

}  // namespace

auto orbit_predict(const kalman::KalmanState& estimate, double dt, double mu, const Matrix6& q, Filter filter)
    -> Result<kalman::KalmanState> {
    using Out = kalman::KalmanState;
    if (!six(estimate) || !finite(dt) || !positive(mu)) {
        return make_error<Out>(MathError::domain_error);
    }
    std::vector<double> noise;
    for (const auto& row : q) {
        noise.insert(noise.end(), row.begin(), row.end());
    }
    // The filter's model cannot report a failure, so a failed propagation is remembered.
    std::optional<MathError> failed;
    const auto f = [&](std::span<const double> x) -> std::vector<double> {
        const auto there = propagate(state_of(x), dt, mu);
        if (!there) {
            failed = there.error();
            return std::vector<double>(x.begin(), x.end());
        }
        return {there->r[0], there->r[1], there->r[2], there->v[0], there->v[1], there->v[2]};
    };
    Result<Out> out = make_error<Out>(MathError::domain_error);
    if (filter == Filter::unscented) {
        out = kalman::ukf_predict(estimate, f, noise, {.alpha = 1.0, .beta = 2.0, .kappa = -3.0});
    } else {
        const auto jacobian = [&](std::span<const double> x) -> std::vector<double> {
            std::vector<double> m;
            const auto there = propagate_with_transition(state_of(x), dt, mu);
            if (!there) {
                failed = there.error();
                m.assign(36, 0.0);
                return m;
            }
            for (const auto& row : there->transition) {
                m.insert(m.end(), row.begin(), row.end());
            }
            return m;
        };
        out = kalman::ekf_predict(estimate, f, jacobian, noise);
    }
    if (failed) {
        return make_error<Out>(*failed);
    }
    return out;
}

auto orbit_update(const kalman::KalmanState& estimate, const Observation& observation, Filter filter)
    -> Result<kalman::KalmanUpdateResult> {
    using Out = kalman::KalmanUpdateResult;
    if (!six(estimate) || !valid(observation)) {
        return make_error<Out>(MathError::domain_error);
    }
    const auto at_mean = model(state_of(estimate.x), observation);
    if (!at_mean) {
        return make_error<Out>(MathError::domain_error);
    }
    const bool angles = observation.kind == Measurement::direction;
    const std::size_t count = at_mean->count;
    // Right ascension is unwrapped about its value at the mean, so that 0 and 2 pi are neighbours.
    const double centre = at_mean->value[0];
    std::vector<double> z{observation.value};
    std::vector<double> noise{observation.sigma * observation.sigma};
    if (angles) {
        const double c = std::cos(at_mean->value[1]);
        z = {centre + std::remainder(observation.value - centre, kTwoPi), observation.value2};
        noise = {noise[0] / (c * c), 0.0, 0.0, noise[0]};
    }
    bool failed = false;
    const auto h = [&](std::span<const double> x) -> std::vector<double> {
        const auto m = model(state_of(x), observation);
        if (!m) {
            failed = true;
            return std::vector<double>(count, 0.0);
        }
        if (angles) {
            return {centre + std::remainder(m->value[0] - centre, kTwoPi), m->value[1]};
        }
        return {m->value[0]};
    };
    Result<Out> out = make_error<Out>(MathError::domain_error);
    if (filter == Filter::unscented) {
        out = kalman::ukf_update(estimate, z, h, noise, {.alpha = 1.0, .beta = 2.0, .kappa = -3.0});
    } else {
        const auto jacobian = [&](std::span<const double>) -> std::vector<double> {
            std::vector<double> m;
            for (std::size_t c = 0; c < count; ++c) {
                m.insert(m.end(), at_mean->partials.at(c).begin(), at_mean->partials.at(c).end());
            }
            return m;
        };
        out = kalman::ekf_update(estimate, z, h, jacobian, noise);
    }
    if (failed) {
        return make_error<Out>(MathError::domain_error);
    }
    return out;
}

}  // namespace nimblecas::astro
