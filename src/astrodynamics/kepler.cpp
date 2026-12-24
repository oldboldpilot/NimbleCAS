// Kepler's equation, the Stumpff functions, element sets and two-body propagation.
// @author Olumuyiwa Oluwasanmi

module nimblecas.astrodynamics;

import std;
import nimblecas.core;

namespace nimblecas::astro {
namespace detail {

auto finite(double v) -> bool { return std::isfinite(v); }
auto finite(const Vec3& a) -> bool { return std::ranges::all_of(a, [](double v) { return std::isfinite(v); }); }

auto checked(double v) -> Result<double> {
    if (!finite(v)) {
        return make_error<double>(MathError::overflow);
    }
    return v;
}

auto dot(const Vec3& a, const Vec3& b) -> double { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
auto cross(const Vec3& a, const Vec3& b) -> Vec3 {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
auto norm(const Vec3& a) -> double { return std::hypot(a[0], a[1], a[2]); }
auto combine(double s, const Vec3& a, double t, const Vec3& b) -> Vec3 {
    return {s * a[0] + t * b[0], s * a[1] + t * b[1], s * a[2] + t * b[2]};
}
auto scaled(double s, const Vec3& a) -> Vec3 { return {s * a[0], s * a[1], s * a[2]}; }

// x - sin x and sinh x - x as x^3/6 (1 -+ x^2/20 (1 -+ x^2/42 ...)).
auto odd_excess(double x, double sign) -> double {
    double sum = 1.0;
    for (int n = 12; n >= 2; --n) {
        sum = 1.0 + sign * x * x * sum / (2.0 * n * (2.0 * n + 1.0));
    }
    return x * x * x / 6.0 * sum;
}
auto x_minus_sin(double x) -> double { return std::abs(x) < 1.0 ? odd_excess(x, -1.0) : x - std::sin(x); }

}  // namespace detail

namespace {

using detail::checked;
using detail::combine;
using detail::cross;
using detail::dot;
using detail::finite;
using detail::norm;
using detail::odd_excess;
using detail::scaled;
using detail::x_minus_sin;

constexpr double kPi = std::numbers::pi;
constexpr double kTwoPi = 2.0 * std::numbers::pi;
constexpr double kTwoPiLow = 2.4492935982947064e-16;  // 2 pi - kTwoPi
constexpr double kResolved = 1e15;

// x modulo 2 pi, in [-pi, pi] to rounding.
auto reduce_angle(double x) -> double {
    const double k = std::nearbyint(x / kTwoPi);
    return std::fma(-k, kTwoPiLow, std::fma(-k, kTwoPi, x));
}
auto wrap(double x) -> double {
    const double r = reduce_angle(x);
    return r <= -kPi ? r + kTwoPi : r;
}

auto sinh_minus_x(double x) -> double { return std::abs(x) < 1.0 ? odd_excess(x, 1.0) : std::sinh(x) - x; }

struct Slope {
    double value;
    double derivative;
};

// The root of an increasing function between lo and hi: Newton's method, bisection whenever it
// leaves the bracket. Ends at the resolution of double.
template <class F>
auto root_increasing(const F& f, double lo, double hi, double x) -> double {
    for (int i = 0; i < 2400; ++i) {
        const Slope s = f(x);
        if (s.value == 0.0) {
            return x;
        }
        if (s.value < 0.0) {
            lo = x;
        } else {
            hi = x;  // also when the value is not a number: the function overflows upwards
        }
        double next = x - s.value / s.derivative;
        if (next == x) {
            return x;
        }
        if (!(next > lo && next < hi)) {
            next = lo + 0.5 * (hi - lo);
            if (next == lo || next == hi) {
                return next;
            }
        }
        x = next;
    }
    return x;
}

// E - e sin E = m for 0 <= m, e < 1.
auto solve_elliptic(double m, double e) -> double {
    if (m == 0.0) {
        return 0.0;
    }
    const double hi = m + e;
    const double guess = std::min({hi, m / (1.0 - e), std::cbrt(6.0 * m)});
    return root_increasing(
        [&](double x) {
            const double half = std::sin(0.5 * x);
            return Slope{(1.0 - e) * x + e * x_minus_sin(x) - m, (1.0 - e) + 2.0 * e * half * half};
        },
        0.0, hi, guess);
}

// e sinh F - F = m for 0 <= m, e > 1.
auto solve_hyperbolic(double m, double e) -> double {
    if (m == 0.0) {
        return 0.0;
    }
    const double hi = std::min(std::asinh(m / (e - 1.0)), m / (e - 1.0));
    const double guess = std::min({hi, std::cbrt(6.0 * m / e)});
    return root_increasing(
        [&](double x) {
            const double half = std::sinh(0.5 * x);
            return Slope{(e - 1.0) * x + e * sinh_minus_x(x) - m, (e - 1.0) + 2.0 * e * half * half};
        },
        0.0, hi, guess);
}

auto valid_eccentricity(double e) -> bool { return finite(e) && e >= 0.0; }

// c0 to c5.
auto stumpff_all(double z) -> std::array<double, 6> {
    double c0{};
    double c1{};
    double c2{};
    double c3{};
    double c4{};
    double c5{};
    if (std::abs(z) < 4.0) {
        const auto series = [z](int k) {
            double sum = 1.0;
            for (int n = 14; n >= 1; --n) {
                sum = 1.0 - z * sum / ((2.0 * n + k - 1.0) * (2.0 * n + k));
            }
            double factorial = 1.0;
            for (int j = 2; j <= k; ++j) {
                factorial *= j;
            }
            return sum / factorial;
        };
        c4 = series(4);
        c5 = series(5);
        c2 = 0.5 - z * c4;
        c3 = 1.0 / 6.0 - z * c5;
        c0 = 1.0 - z * c2;
        c1 = 1.0 - z * c3;
    } else {
        const double s = std::sqrt(std::abs(z));
        const double half = z > 0.0 ? std::sin(0.5 * s) : std::sinh(0.5 * s);
        c0 = z > 0.0 ? std::cos(s) : std::cosh(s);
        c1 = (z > 0.0 ? std::sin(s) : std::sinh(s)) / s;
        c2 = 2.0 * half * half / std::abs(z);
        c3 = (1.0 - c1) / z;
        c4 = (0.5 - c2) / z;
        c5 = (1.0 / 6.0 - c3) / z;
    }
    return {c0, c1, c2, c3, c4, c5};
}

// --- Orientation ---------------------------------------------------------------------------------

struct Conic {
    Vec3 r_hat{};
    Vec3 h_hat{};
    double radius = 0.0;
    double speed = 0.0;
    double h = 0.0;
};

auto conic(const State& s, double mu) -> Result<Conic> {
    if (!finite(s.r) || !finite(s.v) || !finite(mu) || mu <= 0.0) {
        return make_error<Conic>(MathError::domain_error);
    }
    Conic c;
    c.radius = norm(s.r);
    c.speed = norm(s.v);
    const Vec3 momentum = cross(s.r, s.v);
    c.h = norm(momentum);
    if (!finite(c.radius) || !finite(c.speed) || !finite(c.h) || !finite(c.radius * c.speed)) {
        return make_error<Conic>(MathError::overflow);
    }
    if (!(c.h > 1e-12 * c.radius * c.speed) || !(c.h > 0.0)) {
        return make_error<Conic>(MathError::domain_error);
    }
    c.r_hat = scaled(1.0 / c.radius, s.r);
    c.h_hat = scaled(1.0 / c.h, momentum);
    return c;
}

auto eccentricity_vector(const State& s, const Conic& c, double mu) -> Vec3 {
    const Vec3 momentum = scaled(c.h, c.h_hat);
    return combine(1.0 / mu, cross(s.v, momentum), -1.0, c.r_hat);
}

// --- Propagation from periapsis ------------------------------------------------------------------

struct Arc {
    Conic c;
    double alpha = 0.0;  // 1 / a
    double p = 0.0;
    double e = 0.0;
    double q = 0.0;      // periapsis radius
    double chi0 = 0.0;   // universal anomaly of the initial state, from periapsis
    double sigma = 0.0;  // r . v / sqrt(mu)
    Vec3 to_periapsis{};
    Vec3 ahead{};
    double chi = 0.0;     // of the final state, whole periods removed
    double periods = 0.0;  // the periods removed
};

// sqrt(mu) times the time from periapsis, and its derivative, the radius.
auto from_periapsis(const Arc& a, double chi) -> Slope {
    const auto c = stumpff_all(a.alpha * chi * chi);
    const double u2 = chi * chi * c[2];
    return {a.q * chi + a.e * chi * chi * chi * c[3], a.q + a.e * u2};
}

auto arc_over(const State& s, double dt, double mu) -> Result<Arc> {
    if (!finite(dt)) {
        return make_error<Arc>(MathError::domain_error);
    }
    return conic(s, mu).and_then([&](const auto& shape) -> Result<Arc> {
        Arc a;
        a.c = shape;
        const double root_mu = std::sqrt(mu);
        a.alpha = 2.0 / a.c.radius - a.c.speed / mu * a.c.speed;
        a.p = a.c.h / mu * a.c.h;
        a.sigma = dot(s.r, s.v) / root_mu;
        if (a.alpha > 0.0) {
            const double root = std::sqrt(a.alpha);
            const double cosine = 1.0 - a.alpha * a.c.radius;
            const double sine = a.sigma * root;
            a.e = std::hypot(cosine, sine);
            a.chi0 = std::atan2(sine, cosine) / root;
        } else {
            a.e = std::sqrt(1.0 - a.alpha * a.p);
            const double root = std::sqrt(-a.alpha);
            a.chi0 = a.alpha < 0.0 ? std::asinh(a.sigma * root / a.e) / root : a.sigma / a.e;
        }
        a.q = a.p / (1.0 + a.e);
        if (!finite(a.alpha) || !finite(a.p) || !finite(a.e) || !finite(a.chi0) || !(a.q > 0.0)) {
            return make_error<Arc>(MathError::overflow);
        }

        // The perifocal axes follow from the initial radius and the anomaly there, so that they agree
        // with the anomaly even when a circular orbit leaves the periapsis to rounding.
        const auto start = stumpff_all(a.alpha * a.chi0 * a.chi0);
        const double x0 = a.q - a.chi0 * a.chi0 * start[2];
        const double y0 = std::sqrt(a.p) * a.chi0 * start[1];
        const double length = std::hypot(x0, y0);
        const double cosine = x0 / length;
        const double sine = y0 / length;
        const Vec3 across = cross(a.c.h_hat, a.c.r_hat);
        a.to_periapsis = combine(cosine, a.c.r_hat, -sine, across);
        a.ahead = combine(sine, a.c.r_hat, cosine, across);

        double tau = from_periapsis(a, a.chi0).value + root_mu * dt;
        if (!finite(tau)) {
            return make_error<Arc>(MathError::overflow);
        }
        const double rate = a.alpha > 0.0 ? a.alpha * std::sqrt(a.alpha) : 0.0;
        if (rate > 0.0 && std::abs(tau * rate) > kPi) {
            const double mean = tau * rate;
            if (!(std::abs(mean) < 1e12 * kTwoPi)) {
                return make_error<Arc>(MathError::domain_error);
            }
            const double reduced = reduce_angle(mean);
            a.periods = std::nearbyint((mean - reduced) / kTwoPi);
            tau = reduced / rate;
        }
        const double target = std::abs(tau);
        if (target > 0.0) {
            double hi = target / a.q;
            if (a.alpha > 0.0) {
                hi = std::min(hi, 1.01 * kPi / std::sqrt(a.alpha));
            } else if (a.e > 0.0) {
                // A tighter bound from the hyperbolic equation would need e - 1, which has no digits
                // near the parabola.
                hi = std::min(hi, std::cbrt(6.0 * target / a.e) * (1.0 + 1e-15));
            }
            if (!finite(hi)) {
                return make_error<Arc>(MathError::overflow);
            }
            a.chi = root_increasing(
                [&](double chi) {
                    const Slope s2 = from_periapsis(a, chi);
                    return Slope{s2.value - target, s2.derivative};
                },
                0.0, hi, hi);
            if (tau < 0.0) {
                a.chi = -a.chi;
            }
        }
        return std::move(a);
    });
}

auto state_on(const Arc& a, double mu) -> Result<State> {
    const auto c = stumpff_all(a.alpha * a.chi * a.chi);
    const double u1 = a.chi * c[1];
    const double u2 = a.chi * a.chi * c[2];
    const double radius = a.q + a.e * u2;
    const double speed = std::sqrt(mu) / radius;
    State out;
    out.r = combine(a.q - u2, a.to_periapsis, std::sqrt(a.p) * u1, a.ahead);
    out.v = combine(-speed * u1, a.to_periapsis, speed * std::sqrt(a.p) * c[0], a.ahead);
    if (!finite(out.r) || !finite(out.v)) {
        return make_error<State>(MathError::overflow);
    }
    return out;
}

// --- Derivatives with respect to the initial state -----------------------------------------------

struct Dual {
    double v = 0.0;
    std::array<double, 6> d{};
};

template <class F>
auto zip(const Dual& a, const Dual& b, double value, const F& f) -> Dual {
    Dual out{.v = value};
    std::ranges::transform(a.d, b.d, out.d.begin(), f);
    return out;
}
auto constant(double v) -> Dual { return {.v = v}; }
auto operator+(const Dual& a, const Dual& b) -> Dual {
    return zip(a, b, a.v + b.v, [](double x, double y) { return x + y; });
}
auto operator-(const Dual& a, const Dual& b) -> Dual {
    return zip(a, b, a.v - b.v, [](double x, double y) { return x - y; });
}
auto operator*(const Dual& a, const Dual& b) -> Dual {
    return zip(a, b, a.v * b.v, [&](double x, double y) { return x * b.v + a.v * y; });
}
auto operator/(const Dual& a, const Dual& b) -> Dual {
    const double q = a.v / b.v;
    return zip(a, b, q, [&](double x, double y) { return (x - q * y) / b.v; });
}

// U_n = chi^n c_n(alpha chi^2) for n = 0 to 3.
auto universal(const Dual& chi, const Dual& alpha) -> std::array<Dual, 4> {
    const double x = chi.v;
    const double z = alpha.v * x * x;
    const auto c = stumpff_all(z);
    const std::array<double, 6> power{1.0, x, x * x, x * x * x, x * x * x * x, x * x * x * x * x};
    // d c_n / dz = (n c_(n+2) - c_(n+1)) / 2
    const auto make = [&](std::size_t n, double value, double by_chi, double c_next, double c_after,
                          double order) {
        const double by_alpha = power.at(n) * x * x * 0.5 * (order * c_after - c_next);
        return zip(chi, alpha, value,
                   [&](double dx, double da) { return by_chi * dx + by_alpha * da; });
    };
    return {make(0, c[0], -alpha.v * x * c[1], c[1], c[2], 0.0),
            make(1, x * c[1], c[0], c[2], c[3], 1.0),
            make(2, x * x * c[2], x * c[1], c[3], c[4], 2.0),
            make(3, x * x * x * c[3], x * x * c[2], c[4], c[5], 3.0)};
}

auto elements_valid(double p, double e) -> bool { return finite(p) && p > 0.0 && valid_eccentricity(e); }

struct Basis {
    Vec3 first{};
    Vec3 second{};
};

// Position and velocity from a basis of the plane, the anomaly angle measured in it and the
// components of the eccentricity vector there.
auto state_in(const Basis& b, double p, double angle, double f, double g, double mu)
    -> Result<State> {
    const double cosine = std::cos(angle);
    const double sine = std::sin(angle);
    const double w = 1.0 + f * cosine + g * sine;
    if (!(w > 0.0)) {
        return make_error<State>(MathError::domain_error);
    }
    const double radius = p / w;
    const double speed = std::sqrt(mu / p);
    State out;
    out.r = combine(radius * cosine, b.first, radius * sine, b.second);
    out.v = combine(-speed * (sine + g), b.first, speed * (cosine + f), b.second);
    if (!finite(out.r) || !finite(out.v)) {
        return make_error<State>(MathError::overflow);
    }
    return out;
}

auto equinoctial_basis(double h, double k) -> Basis {
    const double s2 = 1.0 + h * h + k * k;
    const double a2 = h * h - k * k;
    return {.first = {(1.0 + a2) / s2, 2.0 * h * k / s2, -2.0 * k / s2},
            .second = {2.0 * h * k / s2, (1.0 - a2) / s2, 2.0 * h / s2}};
}

}  // namespace

auto eccentric_from_mean(double mean, double e) -> Result<double> {
    if (!finite(mean) || !valid_eccentricity(e)) {
        return make_error<double>(MathError::domain_error);
    }
    if (e < 1.0) {
        if (std::abs(mean) > kResolved) {
            return make_error<double>(MathError::domain_error);
        }
        const double r = std::abs(mean) <= kPi ? mean : reduce_angle(mean);
        const double solved = std::copysign(solve_elliptic(std::abs(r), e), r);
        return checked(r == mean ? solved : mean + (solved - r));
    }
    if (e == 1.0) {
        return checked(2.0 * std::sinh(std::asinh(1.5 * mean) / 3.0));
    }
    return checked(std::copysign(solve_hyperbolic(std::abs(mean), e), mean));
}

auto mean_from_eccentric(double eccentric, double e) -> Result<double> {
    if (!finite(eccentric) || !valid_eccentricity(e)) {
        return make_error<double>(MathError::domain_error);
    }
    const double x = eccentric;
    if (e < 1.0) {
        return checked(std::abs(x) < 1.0 ? (1.0 - e) * x + e * x_minus_sin(x) : x - e * std::sin(x));
    }
    if (e == 1.0) {
        return checked(x + x * x * x / 3.0);
    }
    return checked(std::abs(x) < 1.0 ? (e - 1.0) * x + e * sinh_minus_x(x) : e * std::sinh(x) - x);
}

auto true_from_eccentric(double eccentric, double e) -> Result<double> {
    if (!finite(eccentric) || !valid_eccentricity(e)) {
        return make_error<double>(MathError::domain_error);
    }
    if (e < 1.0) {
        if (std::abs(eccentric) > kResolved) {
            return make_error<double>(MathError::domain_error);
        }
        const double r = std::abs(eccentric) <= kPi ? eccentric : reduce_angle(eccentric);
        const double nu = 2.0 * std::atan2(std::sqrt(1.0 + e) * std::sin(0.5 * r),
                                           std::sqrt(1.0 - e) * std::cos(0.5 * r));
        return checked(r == eccentric ? nu : eccentric + (nu - r));
    }
    if (e == 1.0) {
        return checked(2.0 * std::atan(eccentric));
    }
    return checked(2.0 * std::atan(std::sqrt((e + 1.0) / (e - 1.0)) * std::tanh(0.5 * eccentric)));
}

auto eccentric_from_true(double nu, double e) -> Result<double> {
    if (!finite(nu) || !valid_eccentricity(e)) {
        return make_error<double>(MathError::domain_error);
    }
    if (e < 1.0) {
        if (std::abs(nu) > kResolved) {
            return make_error<double>(MathError::domain_error);
        }
        const double r = std::abs(nu) <= kPi ? nu : reduce_angle(nu);
        const double ecc = 2.0 * std::atan2(std::sqrt(1.0 - e) * std::sin(0.5 * r),
                                            std::sqrt(1.0 + e) * std::cos(0.5 * r));
        return checked(r == nu ? ecc : nu + (ecc - r));
    }
    if (!(std::abs(nu) < kPi) || !(1.0 + e * std::cos(nu) > 0.0)) {
        return make_error<double>(MathError::domain_error);
    }
    if (e == 1.0) {
        return checked(std::tan(0.5 * nu));
    }
    const double t = std::sqrt((e - 1.0) / (e + 1.0)) * std::tan(0.5 * nu);
    if (!(std::abs(t) < 1.0)) {
        return make_error<double>(MathError::domain_error);
    }
    return checked(2.0 * std::atanh(t));
}

auto true_from_mean(double mean, double e) -> Result<double> {
    return eccentric_from_mean(mean, e).and_then(
        [e](double x) { return true_from_eccentric(x, e); });
}

auto mean_from_true(double nu, double e) -> Result<double> {
    return eccentric_from_true(nu, e).and_then(
        [e](double x) { return mean_from_eccentric(x, e); });
}

auto stumpff(double z) -> Result<Stumpff> {
    if (!finite(z)) {
        return make_error<Stumpff>(MathError::domain_error);
    }
    const auto c = stumpff_all(z);
    if (!std::ranges::all_of(c | std::views::take(4), [](double v) { return std::isfinite(v); })) {
        return make_error<Stumpff>(MathError::overflow);
    }
    return Stumpff{c[0], c[1], c[2], c[3]};
}

auto state_from_classical(const ClassicalElements& el, double mu) -> Result<State> {
    if (!elements_valid(el.p, el.e) || !finite(el.i) || !finite(el.raan) || !finite(el.argp) ||
        !finite(el.nu) || !finite(mu) || mu <= 0.0 || el.i < 0.0 || el.i > kPi) {
        return make_error<State>(MathError::domain_error);
    }
    const double cn = std::cos(el.raan);
    const double sn = std::sin(el.raan);
    const double ci = std::cos(el.i);
    const double si = std::sin(el.i);
    const double cw = std::cos(el.argp);
    const double sw = std::sin(el.argp);
    const Vec3 node{cn, sn, 0.0};
    const Vec3 across{-sn * ci, cn * ci, si};
    const Basis perifocal{.first = combine(cw, node, sw, across),
                          .second = combine(-sw, node, cw, across)};
    return state_in(perifocal, el.p, el.nu, el.e, 0.0, mu);
}

auto classical_from_state(const State& state, double mu) -> Result<ClassicalElements> {
    return conic(state, mu).and_then([&](const auto& shape) -> Result<ClassicalElements> {
        const Conic& c = shape;
        const Vec3 ev = eccentricity_vector(state, c, mu);
        ClassicalElements el;
        el.p = c.h / mu * c.h;
        el.e = norm(ev);
        const double tilt = std::hypot(c.h_hat[0], c.h_hat[1]);
        const bool equatorial = tilt <= 1e-12;
        el.i = equatorial ? (c.h_hat[2] > 0.0 ? 0.0 : kPi) : std::atan2(tilt, c.h_hat[2]);
        el.raan = equatorial ? 0.0 : std::atan2(c.h_hat[0], -c.h_hat[1]);
        const Vec3 node{std::cos(el.raan), std::sin(el.raan), 0.0};
        const Vec3 across = cross(c.h_hat, node);
        const double latitude = std::atan2(dot(state.r, across), dot(state.r, node));
        el.argp = el.e <= 1e-12 ? 0.0 : std::atan2(dot(ev, across), dot(ev, node));
        el.nu = wrap(latitude - el.argp);
        if (!finite(el.p) || !finite(el.e) || !(el.p > 0.0)) {
            return make_error<ClassicalElements>(MathError::overflow);
        }
        return std::move(el);
    });
}

auto state_from_equinoctial(const EquinoctialElements& el, double mu) -> Result<State> {
    if (!finite(el.p) || !(el.p > 0.0) || !finite(el.f) || !finite(el.g) || !finite(el.h) ||
        !finite(el.k) || !finite(el.l) || !finite(mu) || mu <= 0.0) {
        return make_error<State>(MathError::domain_error);
    }
    return state_in(equinoctial_basis(el.h, el.k), el.p, el.l, el.f, el.g, mu);
}

auto equinoctial_from_state(const State& state, double mu) -> Result<EquinoctialElements> {
    return conic(state, mu).and_then([&](const auto& shape) -> Result<EquinoctialElements> {
        const Conic& c = shape;
        const double tilt = std::hypot(c.h_hat[0], c.h_hat[1]);
        if (std::atan2(tilt, c.h_hat[2]) > kPi - 1e-7) {
            return make_error<EquinoctialElements>(MathError::domain_error);
        }
        const double w = c.h_hat[2] < 0.0 ? tilt * tilt / (1.0 - c.h_hat[2]) : 1.0 + c.h_hat[2];
        EquinoctialElements el;
        el.p = c.h / mu * c.h;
        el.h = -c.h_hat[1] / w;
        el.k = c.h_hat[0] / w;
        const Basis b = equinoctial_basis(el.h, el.k);
        const Vec3 ev = eccentricity_vector(state, c, mu);
        el.f = dot(ev, b.first);
        el.g = dot(ev, b.second);
        el.l = std::atan2(dot(state.r, b.second), dot(state.r, b.first));
        if (!finite(el.p) || !finite(el.f) || !finite(el.g) || !(el.p > 0.0)) {
            return make_error<EquinoctialElements>(MathError::overflow);
        }
        return std::move(el);
    });
}

auto delaunay_from_classical(const ClassicalElements& el, double mu) -> Result<DelaunayElements> {
    if (!elements_valid(el.p, el.e) || !(el.e < 1.0) || !finite(el.i) || !finite(el.raan) ||
        !finite(el.argp) || !finite(mu) || mu <= 0.0) {
        return make_error<DelaunayElements>(MathError::domain_error);
    }
    return mean_from_true(el.nu, el.e).and_then([&](const auto& mean) -> Result<DelaunayElements> {
        const double root = std::sqrt((1.0 - el.e) * (1.0 + el.e));
        DelaunayElements out{.l = mean, .g = el.argp, .h = el.raan};
        out.big_g = std::sqrt(mu) * std::sqrt(el.p);
        out.big_l = out.big_g / root;
        out.big_h = out.big_g * std::cos(el.i);
        if (!finite(out.big_l) || !finite(out.big_g) || !finite(out.big_h)) {
            return make_error<DelaunayElements>(MathError::overflow);
        }
        return std::move(out);
    });
}

auto classical_from_delaunay(const DelaunayElements& el, double mu) -> Result<ClassicalElements> {
    if (!finite(el.l) || !finite(el.g) || !finite(el.h) || !finite(el.big_l) || !finite(el.big_g) ||
        !finite(el.big_h) || !finite(mu) || mu <= 0.0 || !(el.big_g > 0.0) ||
        !(el.big_g <= el.big_l) || std::abs(el.big_h) > el.big_g) {
        return make_error<ClassicalElements>(MathError::domain_error);
    }
    const double ratio = el.big_g / el.big_l;
    const double e = std::sqrt((1.0 - ratio) * (1.0 + ratio));
    if (!(e < 1.0)) {
        return make_error<ClassicalElements>(MathError::domain_error);
    }
    return true_from_mean(el.l, e).and_then([&](const auto& nu) -> Result<ClassicalElements> {
        const double cos_i = el.big_h / el.big_g;
        ClassicalElements out{.e = e,
                              .i = std::atan2(std::sqrt((1.0 - cos_i) * (1.0 + cos_i)), cos_i),
                              .raan = el.h,
                              .argp = el.g,
                              .nu = wrap(nu)};
        out.p = el.big_g / mu * el.big_g;
        if (!finite(out.p) || !(out.p > 0.0)) {
            return make_error<ClassicalElements>(MathError::overflow);
        }
        return std::move(out);
    });
}

auto propagate(const State& state, double dt, double mu) -> Result<State> {
    return arc_over(state, dt, mu).and_then([mu](const Arc& a) { return state_on(a, mu); });
}

auto propagate_with_transition(const State& state, double dt, double mu) -> Result<Propagation> {
    return arc_over(state, dt, mu).and_then([&](const auto& arc) -> Result<Propagation> {
        return state_on(arc, mu).and_then([&](const auto& end) -> Result<Propagation> {
            std::array<Dual, 3> r{};
            std::array<Dual, 3> v{};
            for (std::size_t i = 0; i < 3; ++i) {
                r.at(i) = constant(state.r.at(i));
                v.at(i) = constant(state.v.at(i));
                r.at(i).d.at(i) = 1.0;
                v.at(i).d.at(3 + i) = 1.0;
            }
            const auto product = [](const std::array<Dual, 3>& a, const std::array<Dual, 3>& b) {
                return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            };
            const Dual rr = product(r, r);
            const double radius = std::sqrt(rr.v);
            Dual r0{.v = radius};
            std::ranges::transform(rr.d, r0.d.begin(), [radius](double x) { return 0.5 * x / radius; });
            const double root_mu = std::sqrt(mu);
            const Dual sigma = product(r, v) / constant(root_mu);
            const Dual alpha = constant(2.0) / r0 - product(v, v) / constant(mu);

            double chi = arc.chi - arc.chi0;
            if (arc.alpha > 0.0) {
                chi += arc.periods * (kTwoPi / std::sqrt(arc.alpha));
            }
            // The anomaly solves r0 U1 + sigma U2 + U3 = sqrt(mu) dt; differentiate it implicitly.
            const auto at_fixed = universal(constant(chi), alpha);
            const Dual equation = r0 * at_fixed[1] + sigma * at_fixed[2] + at_fixed[3];
            const double slope = r0.v * at_fixed[0].v + sigma.v * at_fixed[1].v + at_fixed[2].v;
            Dual anomaly{.v = chi};
            std::ranges::transform(equation.d, anomaly.d.begin(), [slope](double x) { return -x / slope; });
            const auto u = universal(anomaly, alpha);

            const Dual f = constant(1.0) - u[2] / r0;
            const Dual g = (r0 * u[1] + sigma * u[2]) / constant(root_mu);
            const Dual r1 = r0 * u[0] + sigma * u[1] + u[2];
            const Dual f_dot = constant(-root_mu) * u[1] / (r1 * r0);
            const Dual g_dot = constant(1.0) - u[2] / r1;

            Propagation out{.state = end};
            for (std::size_t i = 0; i < 3; ++i) {
                const Dual position = f * r.at(i) + g * v.at(i);
                const Dual velocity = f_dot * r.at(i) + g_dot * v.at(i);
                out.transition.at(i) = position.d;
                out.transition.at(3 + i) = velocity.d;
            }
            if (!std::ranges::all_of(out.transition, [](const auto& row) {
                    return std::ranges::all_of(row, [](double x) { return std::isfinite(x); });
                })) {
                return make_error<Propagation>(MathError::overflow);
            }
            return std::move(out);
        });
    });
}

}  // namespace nimblecas::astro
