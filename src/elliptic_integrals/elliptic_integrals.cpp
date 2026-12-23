// Implementation of nimblecas.elliptic_integrals.
// @author Olumuyiwa Oluwasanmi
//
// Carlson, "Numerical computation of real or complex elliptic integrals", Numer. Algorithms 10
// (1995), 13-26, with the series DLMF 19.36.1 and 19.36.2 once the arguments agree to 2^-14.

module nimblecas.elliptic_integrals;

import std;
import nimblecas.core;
import nimblecas.widefloat;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;
constexpr std::int64_t kAgree = 14;
constexpr int kMaxSteps = 4000;

auto finite(Complex z) -> bool { return std::isfinite(z.real()) && std::isfinite(z.imag()); }
auto all_finite(std::initializer_list<Complex> zs) -> bool { return std::ranges::all_of(zs, finite); }
auto on_cut(Complex z) -> bool { return z.imag() == 0.0 && z.real() < 0.0; }
auto zeros(std::initializer_list<Complex> zs) -> std::ptrdiff_t { return std::ranges::count(zs, Complex{}); }
auto w(double v) -> WideComplex { return WideComplex{v}; }
auto frac(std::int64_t n, std::int64_t d) -> WideComplex { return WideComplex{WideReal::ratio(n, d)}; }
auto undefined() -> WideComplex { return WideComplex{WideReal{std::numeric_limits<double>::quiet_NaN()}}; }

// Whether every difference is below 2^-kAgree of the mean.
auto agree(std::initializer_list<WideComplex> differences, const WideComplex& mean) -> bool {
    return !mean.is_zero() && std::ranges::all_of(differences, [&](const WideComplex& d) { return d.is_zero() || d.exponent() < mean.exponent() - kAgree; });
}

// The next arguments (v + lambda) / 4.
struct Duplication {
    WideComplex sx, sy, sz, lambda;
    Duplication(const WideComplex& x, const WideComplex& y, const WideComplex& z)
        : sx(wide_sqrt(x)), sy(wide_sqrt(y)), sz(wide_sqrt(z)), lambda(sx * sy + sx * sz + sy * sz) {}
    auto step(WideComplex& v) const -> void { v = (v + lambda).scaled(-2); }
};

auto rf(WideComplex x, WideComplex y, WideComplex z) -> WideComplex {
    for (int i = 0; i < kMaxSteps; ++i) {
        const WideComplex mean = (x + y + z) * frac(1, 3);
        const WideComplex dx = mean - x;
        const WideComplex dy = mean - y;
        const WideComplex dz = mean - z;
        if (!mean.defined()) {
            break;
        }
        if (agree({dx, dy, dz}, mean)) {
            const WideComplex a = dx / mean;
            const WideComplex b = dy / mean;
            const WideComplex c = -(a + b);
            const WideComplex e2 = a * b - c * c;
            const WideComplex e3 = a * b * c;
            const WideComplex series = w(1.0) - e2 * frac(1, 10) + e3 * frac(1, 14) + e2 * e2 * frac(1, 24) - e2 * e3 * frac(3, 44) -
                                       e2 * e2 * e2 * frac(5, 208) + e3 * e3 * frac(3, 104) + e2 * e2 * e3 * frac(1, 16);
            return series / wide_sqrt(mean);
        }
        const Duplication d(x, y, z);
        d.step(x);
        d.step(y);
        d.step(z);
    }
    return undefined();
}

// The common series of R_J and R_D (19.36.2), in the elementary symmetric functions.
auto rj_series(const WideComplex& a, const WideComplex& b, const WideComplex& c, const WideComplex& p) -> WideComplex {
    const WideComplex p2 = p * p;
    const WideComplex abc = a * b * c;
    const WideComplex e2 = a * b + a * c + b * c - w(3.0) * p2;
    const WideComplex e3 = abc + w(2.0) * e2 * p + w(4.0) * p2 * p;
    const WideComplex e4 = (w(2.0) * abc + e2 * p + w(3.0) * p2 * p) * p;
    const WideComplex e5 = abc * p2;
    return w(1.0) - e2 * frac(3, 14) + e3 * frac(1, 6) + e2 * e2 * frac(9, 88) - e4 * frac(3, 22) - e2 * e3 * frac(9, 52) +
           e5 * frac(3, 26) - e2 * e2 * e2 * frac(1, 16) + e3 * e3 * frac(3, 40) + e2 * e4 * frac(3, 20) +
           e2 * e2 * e3 * frac(45, 272) - (e3 * e4 + e2 * e5) * frac(9, 68);
}

auto rd(WideComplex x, WideComplex y, WideComplex z) -> WideComplex {
    WideComplex sum;
    std::int64_t power = 0;  // of 1/4
    for (int i = 0; i < kMaxSteps; ++i) {
        const WideComplex mean = (x + y + w(3.0) * z) * frac(1, 5);
        if (!mean.defined()) {
            break;
        }
        if (agree({mean - x, mean - y, mean - z}, mean)) {
            const WideComplex a = (mean - x) / mean;
            const WideComplex b = (mean - y) / mean;
            const WideComplex c = -(a + b) * frac(1, 3);
            return w(3.0) * sum + (rj_series(a, b, c, c) / (mean * wide_sqrt(mean))).scaled(-2 * power);
        }
        const Duplication d(x, y, z);
        sum += (w(1.0) / (d.sz * (z + d.lambda))).scaled(-2 * power);
        d.step(x);
        d.step(y);
        d.step(z);
        ++power;
    }
    return undefined();
}

// R_C(1, 1 + e) = arctan(sqrt(e)) / sqrt(e).
auto rc_one(const WideComplex& e) -> WideComplex {
    if (e.is_zero()) {
        return w(1.0);
    }
    if (e.exponent() < -10) {
        WideComplex sum = w(1.0);
        WideComplex power = w(1.0);
        for (int k = 1; k < 60 && power.exponent() > -WideReal::kBits; ++k) {
            power *= -e;
            sum += power / w(2.0 * k + 1.0);
        }
        return sum;
    }
    const WideComplex root = wide_sqrt(e);
    const WideComplex i{WideReal{}, WideReal{1.0}};
    return (wide_log(w(1.0) + i * root) - wide_log(w(1.0) - i * root)) / (w(2.0) * i * root);
}

auto rc(const WideComplex& x, const WideComplex& y) -> WideComplex { return rf(x, y, y); }

auto rj(WideComplex x, WideComplex y, WideComplex z, WideComplex p) -> WideComplex {
    const WideComplex delta = (p - x) * (p - y) * (p - z);
    if (delta.is_zero()) {
        // p equals an argument.
        return (p - x).is_zero() ? rd(y, z, x) : (p - y).is_zero() ? rd(x, z, y) : rd(x, y, z);
    }
    WideComplex sum;
    std::int64_t power = 0;
    for (int i = 0; i < kMaxSteps; ++i) {
        const WideComplex mean = (x + y + z + p.scaled(1)) * frac(1, 5);
        if (!mean.defined()) {
            break;
        }
        if (agree({mean - x, mean - y, mean - z, mean - p}, mean)) {
            const WideComplex a = (mean - x) / mean;
            const WideComplex b = (mean - y) / mean;
            const WideComplex c = (mean - z) / mean;
            const WideComplex q = -(a + b + c).scaled(-1);
            return w(6.0) * sum + (rj_series(a, b, c, q) / (mean * wide_sqrt(mean))).scaled(-2 * power);
        }
        const Duplication d(x, y, z);
        const WideComplex root = wide_sqrt(p);
        const WideComplex dm = (root + d.sx) * (root + d.sy) * (root + d.sz);
        const WideComplex e = delta.scaled(-6 * power) / (dm * dm);
        sum += (rc_one(e) / dm).scaled(-2 * power);
        d.step(x);
        d.step(y);
        d.step(z);
        d.step(p);
        ++power;
    }
    return undefined();
}

// 19.20.14 with q = -p > 0 and z the largest.
auto rj_principal(WideReal x, WideReal y, WideReal z, const WideReal& q) -> WideComplex {
    if (x > z) {
        std::swap(x, z);
    }
    if (y > z) {
        std::swap(y, z);
    }
    const WideReal p = (z * (x + y + q) - x * y) / (z + q);
    const WideReal pq = p * q;
    const WideReal s = x * y + pq;
    const WideComplex last = w(3.0) * WideComplex{wide_sqrt(x * y * z / s)} * rc(s, pq);
    return (WideComplex{p - z} * rj(x, y, z, p) - w(3.0) * rf(x, y, z) + last) / WideComplex{z + q};
}

auto rg(WideComplex x, WideComplex y, WideComplex z) -> WideComplex {
    // z is an argument of the largest size.
    if (x.exponent() > z.exponent()) {
        std::swap(x, z);
    }
    if (y.exponent() > z.exponent()) {
        std::swap(y, z);
    }
    if (z.is_zero()) {
        return {};
    }
    if (x.is_zero() && y.is_zero()) {
        return wide_sqrt(z).scaled(-1);
    }
    const WideComplex last = wide_sqrt(x) * wide_sqrt(y) / wide_sqrt(z);
    return (z * rf(x, y, z) - (x - z) * (y - z) * rd(x, y, z) * frac(1, 3) + last).scaled(-1);
}

// A real result of a computation with real arguments.
auto real_part(const WideComplex& v) -> Result<double> { return v.re.rounded(); }

auto domain() -> std::unexpected<MathError> { return std::unexpected(MathError::domain_error); }
auto unproved() -> std::unexpected<MathError> { return std::unexpected(MathError::not_implemented); }

// The period and the rest of phi = k pi + rest with |Re rest| <= pi / 2.
struct Reduced {
    WideReal k;
    WideComplex sine;
    WideComplex cosine;
};
auto reduced(const WideComplex& phi) -> Reduced {
    const WideReal k = (phi.re / wide_pi()).nearest_integer();
    const WideComplex rest{phi.re - k * wide_pi(), phi.im};
    return {k, wide_sin(rest), wide_cos(rest)};
}

// f(c^2, 1 - m s^2, 1, s) of phi, plus 2 k times the complete integral.
template <class Incomplete, class Complete>
auto incomplete(Complex phi, Complex m, Incomplete f, Complete whole) -> Result<Complex> {
    if (!all_finite({phi, m})) {
        return domain();
    }
    if (std::abs(phi) > 1e6 || std::abs(phi.imag()) > 300.0) {
        return unproved();
    }
    const Reduced r = reduced(phi);
    const WideComplex delta = w(1.0) - WideComplex{m} * r.sine * r.sine;
    const WideComplex square = r.cosine * r.cosine;
    if (delta.is_zero() || (delta.im.is_zero() && delta.re.negative()) || (square.im.is_zero() && square.re.negative())) {
        return unproved();
    }
    WideComplex value = f(square, delta, r.sine);
    if (!r.k.is_zero()) {
        if (m.imag() == 0.0 && m.real() >= 1.0) {
            return unproved();
        }
        value += WideComplex{r.k.scaled(1)} * whole(WideComplex{m});
    }
    return value.rounded();
}

auto k_wide(const WideComplex& m) -> WideComplex { return rf(w(0.0), w(1.0) - m, w(1.0)); }
auto e_wide(const WideComplex& m) -> WideComplex { return rg(w(0.0), w(1.0) - m, w(1.0)).scaled(1); }

}  // namespace

// --- Symmetric integrals -------------------------------------------------------

auto complex_carlson_rf(Complex x, Complex y, Complex z) -> Result<Complex> {
    if (!all_finite({x, y, z}) || on_cut(x) || on_cut(y) || on_cut(z) || zeros({x, y, z}) > 1) {
        return domain();
    }
    return rf(x, y, z).rounded();
}

auto complex_carlson_rc(Complex x, Complex y) -> Result<Complex> {
    if (!all_finite({x, y}) || on_cut(x) || y == Complex{}) {
        return domain();
    }
    if (on_cut(y)) {
        if (x.imag() != 0.0) {
            return domain();
        }
        const WideComplex d = WideComplex{x} - WideComplex{y};
        return (wide_sqrt(WideComplex{x} / d) * rc(d, -WideComplex{y})).rounded();
    }
    return rc(x, y).rounded();
}

auto complex_carlson_rd(Complex x, Complex y, Complex z) -> Result<Complex> {
    if (!all_finite({x, y, z}) || on_cut(x) || on_cut(y) || on_cut(z) || z == Complex{} || zeros({x, y}) > 1) {
        return domain();
    }
    return rd(x, y, z).rounded();
}

auto complex_carlson_rj(Complex x, Complex y, Complex z, Complex p) -> Result<Complex> {
    if (!all_finite({x, y, z, p}) || on_cut(x) || on_cut(y) || on_cut(z) || p == Complex{} || zeros({x, y, z}) > 1) {
        return domain();
    }
    if (on_cut(p) && x.imag() == 0.0 && y.imag() == 0.0 && z.imag() == 0.0) {
        return rj_principal(x.real(), y.real(), z.real(), -p.real()).rounded();
    }
    if (std::min({x.real(), y.real(), z.real()}) < 0.0 || p.real() <= 0.0) {
        return unproved();
    }
    return rj(x, y, z, p).rounded();
}

auto complex_carlson_rg(Complex x, Complex y, Complex z) -> Result<Complex> {
    if (!all_finite({x, y, z}) || on_cut(x) || on_cut(y) || on_cut(z)) {
        return domain();
    }
    return rg(x, y, z).rounded();
}

auto carlson_rg(double x, double y, double z) -> Result<double> {
    return complex_carlson_rg(x, y, z).transform([](Complex v) { return v.real(); });
}

auto carlson_r(double a, std::span<const double> b, std::span<const double> z) -> Result<double> {
    const auto finite_real = [](double v) { return std::isfinite(v); };
    if (!std::isfinite(a) || b.empty() || b.size() != z.size() || !std::ranges::all_of(b, finite_real) ||
        !std::ranges::all_of(z, [](double v) { return std::isfinite(v) && v > 0.0; })) {
        return domain();
    }
    const double rest = std::ranges::fold_left(b, -a, std::plus{});
    if (!(a > 0.0) || !(rest > 0.0)) {
        return domain();
    }
    if (a < 0.01 || rest < 0.01 || std::ranges::fold_left(b, 0.0, [](double s, double v) { return s + std::abs(v); }) > 200.0 ||
        std::ranges::any_of(z, [](double v) { return v < 1e-100 || v > 1e100; })) {
        return unproved();
    }
    // 19.16.9 with t = exp(u): the trapezoidal rule for exp(rest u) prod (exp(u) + z_j)^-b_j over the
    // line converges geometrically, the poles being at distance pi from it.
    const auto [low, high] = std::ranges::minmax(z);
    const auto logarithm = [&](double u) {
        const double t = std::exp(u);
        double sum = rest * u;
        for (const auto [bj, zj] : std::views::zip(b, z)) {
            sum -= bj * (u > 0.0 ? u + std::log1p(zj / t) : std::log(t + zj));
        }
        return sum;
    };
    const double start = std::log(low);
    const double end = std::log(high);
    double peak = -std::numeric_limits<double>::infinity();
    constexpr double kStep = 0.03125;
    for (double u = start - 40.0; u <= end + 40.0; u += kStep) {
        peak = std::max(peak, logarithm(u));
    }
    const double below = start - 45.0 / rest;
    const double above = end + 45.0 / a;
    const auto steps = static_cast<std::int64_t>((above - below) / kStep) + 1;
    double sum = 0.0;
    double carry = 0.0;
    for (std::int64_t i = 0; i <= steps; ++i) {
        const double term = std::exp(logarithm(below + static_cast<double>(i) * kStep) - peak) - carry;
        const double next = sum + term;
        carry = (next - sum) - term;
        sum = next;
    }
    const WideReal scale = wide_exp(WideReal{peak}) * WideReal{sum * kStep};
    const WideReal over_beta = (wide_reciprocal_gamma(a) * wide_reciprocal_gamma(rest) * wide_gamma(WideReal{a} + WideReal{rest})).re;
    return (scale * over_beta).rounded();
}

// --- Legendre's integrals --------------------------------------------------------

auto elliptic_d(double m) -> Result<double> {
    if (!std::isfinite(m) || m >= 1.0) {
        return domain();
    }
    return real_part(rd(w(0.0), w(1.0) - w(m), w(1.0)) * frac(1, 3));
}

auto elliptic_d_inc(double phi, double m) -> Result<double> {
    if (!std::isfinite(phi) || !std::isfinite(m)) {
        return domain();
    }
    if (std::abs(phi) > 1e15) {
        return unproved();
    }
    const Reduced r = reduced(w(phi));
    const WideComplex delta = w(1.0) - w(m) * r.sine * r.sine;
    if (m >= 1.0 && (!r.k.is_zero() || delta.is_zero() || delta.re.negative())) {
        return domain();
    }
    const WideComplex part = r.sine * r.sine * r.sine * rd(r.cosine * r.cosine, delta, w(1.0));
    const WideComplex whole = r.k.is_zero() ? WideComplex{} : WideComplex{r.k.scaled(1)} * rd(w(0.0), w(1.0) - w(m), w(1.0));
    return real_part((part + whole) * frac(1, 3));
}

auto complex_elliptic_k(Complex m) -> Result<Complex> {
    if (!finite(m) || m == Complex{1.0}) {
        return domain();
    }
    return k_wide(m).rounded();
}

auto complex_elliptic_e(Complex m) -> Result<Complex> {
    if (!finite(m)) {
        return domain();
    }
    return e_wide(m).rounded();
}

auto complex_elliptic_pi(Complex n, Complex m) -> Result<Complex> {
    if (!all_finite({n, m}) || m == Complex{1.0} || n == Complex{1.0}) {
        return domain();
    }
    const WideComplex y = w(1.0) - WideComplex{m};
    const WideComplex p = w(1.0) - WideComplex{n};
    if (p.im.is_zero() && p.re.negative() && y.im.is_zero() && !y.re.negative()) {
        return (k_wide(m) + WideComplex{n} * rj_principal(0.0, y.re, 1.0, -p.re) * frac(1, 3)).rounded();
    }
    if (y.re.negative() || p.re.negative() || p.re.is_zero()) {
        return unproved();
    }
    return (k_wide(m) + WideComplex{n} * rj(w(0.0), y, w(1.0), p) * frac(1, 3)).rounded();
}

auto complex_elliptic_f(Complex phi, Complex m) -> Result<Complex> {
    return incomplete(phi, m, [](const WideComplex& c, const WideComplex& d, const WideComplex& s) { return s * rf(c, d, w(1.0)); },
                      k_wide);
}

auto complex_elliptic_e_inc(Complex phi, Complex m) -> Result<Complex> {
    const WideComplex mw{m};
    return incomplete(
        phi, m,
        [&](const WideComplex& c, const WideComplex& d, const WideComplex& s) {
            return s * rf(c, d, w(1.0)) - mw * s * s * s * rd(c, d, w(1.0)) * frac(1, 3);
        },
        e_wide);
}

// --- Bulirsch's integrals ----------------------------------------------------------

namespace {

auto valid(std::initializer_list<double> values, double kc) -> bool {
    return kc != 0.0 && std::ranges::all_of(values, [](double v) { return std::isfinite(v); }) && std::isfinite(kc);
}
// R_J of real arguments, the principal value for p < 0.
auto rj_real(const WideReal& x, const WideReal& y, const WideReal& z, const WideReal& p) -> WideComplex {
    return p.negative() ? rj_principal(x, y, z, -p) : rj(x, y, z, p);
}
// r = 1 / x^2, r + kc^2, r + 1: with them el1 = sign(x) R_F.
struct Arguments {
    WideReal r, y, z;
    Arguments(double x, double kc)
        : r(WideReal{1.0} / (WideReal{x} * WideReal{x})), y(r + WideReal{kc} * WideReal{kc}), z(r + WideReal{1.0}) {}
};
auto signed_by(double x, const WideComplex& v) -> Result<double> { return real_part(x < 0.0 ? -v : v); }

}  // namespace

auto bulirsch_cel(double kc, double p, double a, double b) -> Result<double> {
    if (!valid({p, a, b}, kc) || p == 0.0) {
        return domain();
    }
    const WideReal y = WideReal{kc} * WideReal{kc};
    const WideComplex weight{WideReal{b} - WideReal{p} * WideReal{a}};
    return real_part(w(a) * rf(w(0.0), y, w(1.0)) + weight * rj_real(0.0, y, 1.0, p) * frac(1, 3));
}

auto bulirsch_el1(double x, double kc) -> Result<double> {
    if (!valid({x}, kc)) {
        return domain();
    }
    if (x == 0.0) {
        return 0.0;
    }
    const Arguments g(x, kc);
    return signed_by(x, rf(g.r, g.y, g.z));
}

auto bulirsch_el2(double x, double kc, double a, double b) -> Result<double> {
    if (!valid({x, a, b}, kc)) {
        return domain();
    }
    if (x == 0.0) {
        return 0.0;
    }
    const Arguments g(x, kc);
    const WideComplex weight{WideReal{b} - WideReal{a}};
    return signed_by(x, w(a) * rf(g.r, g.y, g.z) + weight * rd(g.r, g.y, g.z) * frac(1, 3));
}

auto bulirsch_el3(double x, double kc, double p) -> Result<double> {
    if (!valid({x, p}, kc)) {
        return domain();
    }
    if (x == 0.0) {
        return 0.0;
    }
    const Arguments g(x, kc);
    const WideReal q = g.r + WideReal{p};
    // q = 0 is the pole at the end of the interval. In exact arithmetic it is p x^2 = -1.
    if ((WideReal{1.0} + WideReal{p} * WideReal{x} * WideReal{x}).is_zero()) {
        return domain();
    }
    const WideComplex weight{WideReal{1.0} - WideReal{p}};
    return signed_by(x, rf(g.r, g.y, g.z) + weight * rj_real(g.r, g.y, g.z, q) * frac(1, 3));
}

}  // namespace nimblecas
