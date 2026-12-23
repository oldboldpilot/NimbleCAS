// NimbleCAS special functions -- implementation unit for the classical real functions whose
// first implementations returned inaccurate values as successes (backlog BL-007).
// @author Olumuyiwa Oluwasanmi
//
// Lambert W, Jacobi theta, Kelvin, Struve, incomplete elliptic, Riemann and Hurwitz zeta, polygamma,
// Dirichlet eta and beta, polylogarithm, Debye. A result that cannot be
// certified is MathError::not_implemented, never an approximation dressed up as a value.

module nimblecas.special;

import std;
import nimblecas.core;
import :dd;

namespace nimblecas {
namespace {

using dd::Dd;

constexpr double kPiR = std::numbers::pi;
constexpr double kPiTail = 1.2246467991473532e-16;  // pi - kPiR

[[nodiscard]] auto fail(MathError e) -> Result<double> { return make_error<double>(e); }

[[nodiscard]] auto finish(double v) -> Result<double> {
    return std::isfinite(v) ? Result<double>{v} : fail(MathError::overflow);
}

// 16-point Gauss-Legendre rule on `panels` equal parts of [0, upper].
template <class F>
[[nodiscard]] auto integrate(double upper, int panels, F f) -> double {
    struct Node {
        double x;
        double w;
    };
    static constexpr std::array<Node, 8> kRule{{
        {0.09501250983763744019, 0.18945061045506849629},
        {0.28160355077925891323, 0.18260341504492358887},
        {0.45801677765722738634, 0.16915651939500253819},
        {0.61787624440264374845, 0.14959598881657673208},
        {0.75540440835500303390, 0.12462897125553387205},
        {0.86563120238783174388, 0.09515851168249278481},
        {0.94457502307323257608, 0.06225352393864789286},
        {0.98940093499164993260, 0.02715245941175409485},
    }};
    const double half = 0.5 * upper / static_cast<double>(panels);
    double total = 0.0;
    for (int p = 0; p < panels; ++p) {
        const double mid = half * static_cast<double>(2 * p + 1);
        for (const auto& [x, w] : kRule) {
            total += w * (f(mid - half * x) + f(mid + half * x));
        }
    }
    return total * half;
}

// ---------------------------------------------------------------------------
// Struve functions (DLMF 11)
// ---------------------------------------------------------------------------

// (x/2)^{nu+1} / (Gamma(3/2) Gamma(nu+3/2)), the leading coefficient of DLMF 11.2.1.
[[nodiscard]] auto struve_prefactor(double nu, double x) -> double {
    const double g = nu + 1.5;
    if (std::abs(nu) <= 40.0) {
        const double v = std::pow(0.5 * x, nu + 1.0) / (std::tgamma(1.5) * std::tgamma(g));
        if (std::isnormal(v)) {
            return v;
        }
    }
    const double sign = (g < 0.0 && std::fmod(std::floor(g), 2.0) != 0.0) ? -1.0 : 1.0;
    return sign *
           std::exp((nu + 1.0) * std::log(0.5 * x) - std::lgamma(1.5) - std::lgamma(g));
}

// The series of H_nu (sign = -1) or L_nu (sign = +1), DLMF 11.2.1-11.2.2, summed in
// double-double. No value when the terms cancel too far to certify.
[[nodiscard]] auto struve_series(double nu, double x, double sign) -> std::optional<double> {
    const Dd half{0.5 * x};
    const Dd z = half * half * Dd{sign};
    Dd term{1.0};
    Dd sum = term;
    double peak = 1.0;
    for (int k = 1; k < 3000; ++k) {
        const double kd = static_cast<double>(k);
        term = term * z / (Dd{kd + 0.5} * dd::two_sum(nu, kd + 0.5));
        sum = sum + term;
        peak = std::max({peak, std::abs(term.hi), std::abs(sum.hi)});
        if (!std::isfinite(peak)) {
            return std::nullopt;
        }
        if (kd > -nu && std::abs(term.hi) <= 1e-34 * peak) {
            if (peak * dd::kDdUnit > 1e-14 * std::abs(sum.hi)) {
                return std::nullopt;
            }
            return struve_prefactor(nu, x) * sum.hi;
        }
    }
    return std::nullopt;
}

// K_nu(x) = H_nu(x) - Y_nu(x) by DLMF 11.5.2; the integrand is positive. Needs |nu| <= x/2,
// which keeps it below e^{-u/2}, and a large x, which keeps its singularities at +-ix away.
[[nodiscard]] auto struve_k_integral(double nu, double x) -> double {
    const double integral = integrate(120.0, 30, [&](double u) -> double {
        const double r = u / x;
        return std::exp((nu - 0.5) * std::log1p(r * r) - u);
    });
    // 2 (x/2)^nu / (sqrt(pi) Gamma(nu+1/2) x), rewritten through the series prefactor.
    return struve_prefactor(nu - 1.0, x) * integral / x;
}

// Arguments and special orders common to H_nu and L_nu. `at_half` evaluates the function at
// the orders -(n + 1/2), n >= 1, where Gamma(nu + 3/2) has a pole and the series starts late.
template <class AtHalf, class General>
[[nodiscard]] auto struve_dispatch(double nu, double x, AtHalf at_half, General general)
    -> Result<double> {
    if (!std::isfinite(nu) || !std::isfinite(x) || (x < 0.0 && nu != std::floor(nu))) {
        return fail(MathError::domain_error);
    }
    if (x == 0.0) {
        if (nu == -1.0) {
            return 2.0 / kPiR;
        }
        return nu > -1.0 ? Result<double>{0.0} : fail(MathError::domain_error);
    }
    const double ax = std::abs(x);
    const double n = -nu - 0.5;
    const auto r = (n >= 1.0 && n == std::floor(n)) ? at_half(n, ax) : general(ax);
    if (!r) {
        return r;
    }
    // H_nu(-x) = (-1)^{nu+1} H_nu(x) for integer nu, and the same for L_nu.
    return finish((x < 0.0 && std::fmod(nu, 2.0) == 0.0) ? -*r : *r);
}

// ---------------------------------------------------------------------------
// Incomplete elliptic integrals (DLMF 19.2(ii), 19.2.10)
// ---------------------------------------------------------------------------

// phi = periods * pi + rest with |rest| <= pi/2.
struct Amplitude {
    double periods;
    double rest;
};

[[nodiscard]] auto reduce_amplitude(double phi) -> Amplitude {
    if (std::abs(phi) <= 0.5 * kPiR) {
        return {0.0, phi};
    }
    const double n = std::nearbyint(phi / kPiR);
    return {n, std::fma(-n, kPiR, phi) - n * kPiTail};
}

// Value at phi from the value at the reduced amplitude and the complete integral.
template <class Reduced, class Complete>
[[nodiscard]] auto quasi_periodic(double phi, Reduced reduced, Complete complete)
    -> Result<double> {
    if (std::abs(phi) > 1e15) {
        return fail(MathError::not_implemented);
    }
    const auto [periods, rest] = reduce_amplitude(phi);
    const auto part = reduced(rest);
    if (!part || periods == 0.0) {
        return part;
    }
    const auto whole = complete();
    if (!whole) {
        return whole;
    }
    return finish(2.0 * periods * *whole + *part);
}

}  // namespace

// ---------------------------------------------------------------------------
// Lambert W (DLMF 4.13)
// ---------------------------------------------------------------------------
namespace {

using Cw = std::complex<double>;

// Halley's iteration on w e^w = z. No value when it breaks down or does not settle.
[[nodiscard]] auto halley_lambert_w(Cw z, Cw w) -> std::optional<Cw> {
    for (int iter = 0; iter < 64; ++iter) {
        const Cw ew = std::exp(w);
        const Cw f = w * ew - z;
        const Cw wp1 = w + 1.0;
        const Cw dw = f / (ew * wp1 - ((w + 2.0) * f) / (2.0 * wp1));
        w -= dw;
        if (!std::isfinite(w.real()) || !std::isfinite(w.imag())) {
            return std::nullopt;
        }
        if (std::abs(dw) <= 1e-15 * std::max(1.0, std::abs(w))) {
            return w;
        }
    }
    return std::nullopt;
}

// Whether w lies on branch k: W_k(z) + ln W_k(z) = ln z + 2 pi i k. The two sides differ by a
// multiple of 2 pi i on any other branch. The one exception, real W_{-1} on [-1/e, 0), is
// handled by the caller.
[[nodiscard]] auto on_branch(double k, Cw z, Cw w) -> bool {
    return std::abs(w + std::log(w) - std::log(z) - Cw{0.0, 2.0 * kPiR * k}) < 1.0;
}

}  // namespace

auto lambert_w(std::int64_t k, std::complex<double> z) -> Result<std::complex<double>> {
    constexpr double kBranchPoint = -1.0 / std::numbers::e;
    const auto failure = [](MathError e) { return make_error<Cw>(e); };
    if (!std::isfinite(z.real()) || !std::isfinite(z.imag()) || (z == Cw{} && k != 0)) {
        return failure(MathError::domain_error);
    }
    if (z == Cw{}) {
        return Cw{};
    }
    // The real branches: W_0 on [-1/e, inf) and W_{-1} on [-1/e, 0).
    const double x = z.real();
    if (z.imag() == 0.0 && x >= kBranchPoint && (k == 0 || (k == -1 && x < 0.0))) {
        const auto w = k == 0 ? lambert_w0(x) : lambert_wm1(x);
        return w ? Result<Cw>{Cw{*w, 0.0}} : failure(w.error());
    }
    const double branch = static_cast<double>(k);
    const Cw p = std::sqrt(2.0 * (std::numbers::e * z + 1.0));
    const auto near_branch_point = [](Cw q) {
        return -1.0 + q - q * q / 3.0 + (11.0 / 72.0) * q * q * q;
    };
    const Cw l1 = std::log(z) + Cw{0.0, 2.0 * kPiR * branch};
    const Cw l2 = std::log(l1);
    const Cw log1p = std::log(1.0 + z);
    // Starting points, best first for small |z| on the principal branch; a start that leads to
    // another branch is rejected by on_branch.
    const std::array<Cw, 5> starts{
        std::abs(z) < 0.25 && k == 0 ? z * (1.0 - z + 1.5 * z * z)
                                     : near_branch_point(k == 0 ? p : -p),
        l1 - l2 + l2 / l1,
        log1p * (1.0 - std::log(1.0 + log1p) / (2.0 + log1p)),
        near_branch_point(k == 0 ? p : -p),
        l1 - l2,
    };
    const auto attempt = [&](Cw start) -> std::optional<Cw> {
        const auto w = halley_lambert_w(z, start);
        return w && on_branch(branch, z, *w) ? w : std::nullopt;
    };
    for (const Cw& start : starts) {
        if (const auto w = attempt(start)) {
            return *w;
        }
    }
    return failure(MathError::not_implemented);
}

// ---------------------------------------------------------------------------
// Kelvin functions (DLMF 10.61): ber x + i bei x = J_0(x e^{3 pi i/4}),
// ker x + i kei x = K_0(x e^{pi i/4}).
// ---------------------------------------------------------------------------
namespace {

[[nodiscard]] auto kelvin_first(double x) -> Result<std::complex<double>> {
    // Even in x. At 0 the Bessel function is exactly 1.
    const double c = std::abs(x) / std::numbers::sqrt2;
    return complex_bessel_j(0.0, {-c, c});
}

[[nodiscard]] auto kelvin_second(double x) -> Result<std::complex<double>> {
    if (!(x > 0.0)) {
        return make_error<std::complex<double>>(MathError::domain_error);
    }
    const double c = x / std::numbers::sqrt2;
    return complex_bessel_k(0.0, {c, c});
}

[[nodiscard]] auto real_part(const Result<std::complex<double>>& z) -> Result<double> {
    return z ? finish(z->real()) : fail(z.error());
}
[[nodiscard]] auto imag_part(const Result<std::complex<double>>& z) -> Result<double> {
    return z ? finish(z->imag()) : fail(z.error());
}

}  // namespace

auto kelvin_ber(double x) -> Result<double> { return real_part(kelvin_first(x)); }
auto kelvin_bei(double x) -> Result<double> { return imag_part(kelvin_first(x)); }
auto kelvin_ker(double x) -> Result<double> { return real_part(kelvin_second(x)); }
auto kelvin_kei(double x) -> Result<double> { return imag_part(kelvin_second(x)); }

auto struve_h(double nu, double x) -> Result<double> {
    return struve_dispatch(
        nu, x,
        // DLMF 11.4.3: H_{-(n+1/2)} = (-1)^n J_{n+1/2}.
        [](double n, double ax) -> Result<double> {
            const auto j = bessel_j(n + 0.5, ax);
            if (!j) {
                return j;
            }
            return std::fmod(n, 2.0) == 0.0 ? *j : -*j;
        },
        [nu](double ax) -> Result<double> {
            if (ax <= 60.0) {
                if (const auto s = struve_series(nu, ax, -1.0)) {
                    return *s;
                }
            }
            if (ax < 30.0 || std::abs(nu) > 0.5 * ax) {
                return fail(MathError::not_implemented);
            }
            const auto y = bessel_y(nu, ax);
            if (!y) {
                return y;
            }
            const double k = struve_k_integral(nu, ax);
            const double h = *y + k;
            if (std::abs(h) < 1e-3 * (std::abs(*y) + std::abs(k))) {
                return fail(MathError::not_implemented);
            }
            return h;
        });
}

auto struve_l(double nu, double x) -> Result<double> {
    return struve_dispatch(
        nu, x,
        // DLMF 11.4.4: L_{-(n+1/2)} = I_{n+1/2}.
        [](double n, double ax) -> Result<double> { return bessel_i(n + 0.5, ax); },
        [nu](double ax) -> Result<double> {
            if (ax > 800.0 && std::abs(nu) <= 50.0) {
                return fail(MathError::overflow);
            }
            const auto s = struve_series(nu, ax, 1.0);
            return s ? Result<double>{*s} : fail(MathError::not_implemented);
        });
}

auto elliptic_f(double phi, double m) -> Result<double> {
    if (!std::isfinite(phi) || !std::isfinite(m) || m > 1.0) {
        return fail(MathError::domain_error);
    }
    return quasi_periodic(
        phi,
        [m](double r) -> Result<double> {
            const double s = std::sin(r);
            const double c = std::cos(r);
            const double y = 1.0 - m * s * s;
            if (y <= 0.0) {
                return fail(MathError::domain_error);
            }
            const auto rf = carlson_rf(c * c, y, 1.0);
            return rf ? finish(s * *rf) : rf;
        },
        [m] { return elliptic_k(m); });
}

auto elliptic_e_inc(double phi, double m) -> Result<double> {
    if (!std::isfinite(phi) || !std::isfinite(m) || m > 1.0) {
        return fail(MathError::domain_error);
    }
    return quasi_periodic(
        phi,
        [m](double r) -> Result<double> {
            const double s = std::sin(r);
            if (m == 1.0) {
                return s;
            }
            const double c = std::cos(r);
            const double y = 1.0 - m * s * s;
            const auto rf = carlson_rf(c * c, y, 1.0);
            if (!rf) {
                return rf;
            }
            const auto rd = carlson_rd(c * c, y, 1.0);
            return rd ? finish(s * (*rf - (m / 3.0) * s * s * *rd)) : rd;
        },
        [m] { return elliptic_e(m); });
}

auto elliptic_pi_inc(double n, double phi, double m) -> Result<double> {
    if (!std::isfinite(n) || !std::isfinite(phi) || !std::isfinite(m) || m > 1.0) {
        return fail(MathError::domain_error);
    }
    return quasi_periodic(
        phi,
        [n, m](double r) -> Result<double> {
            const double s = std::sin(r);
            const double c = std::cos(r);
            const double y = 1.0 - m * s * s;
            const double p = 1.0 - n * s * s;
            if (y <= 0.0 || p <= 0.0) {
                return fail(MathError::domain_error);
            }
            const auto rf = carlson_rf(c * c, y, 1.0);
            if (!rf) {
                return rf;
            }
            const auto rj = carlson_rj(c * c, y, 1.0, p);
            return rj ? finish(s * (*rf + (n / 3.0) * s * s * *rj)) : rj;
        },
        [n, m]() -> Result<double> {
            // The integrand has a pole inside a full period when n >= 1.
            return n < 1.0 ? elliptic_pi(n, m) : fail(MathError::domain_error);
        });
}

namespace {

// Borwein's alternating-series weights applied to sum_{k>=0} (-1)^k base(k)^{-s}, s >= -1.
template <class Base>
[[nodiscard]] auto alternating_dirichlet(double s, Base base) -> double {
    constexpr int kN = 24;
    // d_k = sum_{i<=k} N (N+i-1)! 4^i / ((N-i)! (2i)!)
    std::array<double, kN> d{};
    double term = 1.0;
    double total = 1.0;
    for (int i = 1; double& entry : d) {
        entry = total;
        const double id = static_cast<double>(i);
        term *= (kN + id - 1.0) * (kN - id + 1.0) * 4.0 / ((2.0 * id - 1.0) * (2.0 * id));
        total += term;
        ++i;
    }
    double sum = 0.0;
    double sign = 1.0;
    for (int k = 0; const double entry : d) {
        sum += sign * (total - entry) * std::pow(base(static_cast<double>(k)), -s);
        sign = -sign;
        ++k;
    }
    return sum / total;
}

// Gamma(t) base^t for t >= 1 and base < 1, finite whenever the product is.
[[nodiscard]] auto gamma_power(double t, double base) -> double {
    double g = t;
    double scale = std::pow(base, t);
    for (; g > 150.0; g -= 1.0) {
        scale *= g - 1.0;
    }
    return std::tgamma(g) * scale;
}

// The alternating series is accurate from here up. Going below 0 with it keeps the functional
// equations away from s = 0, where 1 - s would round next to the pole of zeta.
constexpr double kSeriesFrom = -1.0;

// Beyond this order the functional equations below overflow away from their exact zeros.
constexpr double kReflectionLimit = 400.0;

}  // namespace

auto riemann_zeta(double s) -> Result<double> {
    if (!std::isfinite(s) || s == 1.0) {
        return fail(MathError::domain_error);
    }
    if (s >= kSeriesFrom) {
        // DLMF 25.2.3; expm1 keeps the pole at s = 1 accurate.
        const auto eta = dirichlet_eta(s);
        return eta ? finish(*eta / -std::expm1((1.0 - s) * std::numbers::ln2)) : eta;
    }
    // DLMF 25.4.2 with t = 1 - s: zeta(s) = 2 (2 pi)^{-t} sin(pi s/2) Gamma(t) zeta(t). The
    // sine is taken from the distance to the nearest trivial zero.
    const double even = 2.0 * std::nearbyint(0.5 * s);
    const double delta = s - even;
    if (delta == 0.0) {
        return 0.0;
    }
    const double t = 1.0 - s;
    if (t > kReflectionLimit) {
        return fail(MathError::overflow);
    }
    const auto right = riemann_zeta(t);
    if (!right) {
        return right;
    }
    const double sine =
        (std::fmod(even, 4.0) == 0.0 ? 1.0 : -1.0) * std::sin(0.5 * kPiR * delta);
    return finish(2.0 * sine * gamma_power(t, 0.5 / kPiR) * *right);
}

auto dirichlet_eta(double s) -> Result<double> {
    if (!std::isfinite(s)) {
        return fail(MathError::domain_error);
    }
    if (s >= kSeriesFrom) {
        return finish(alternating_dirichlet(s, [](double k) { return k + 1.0; }));
    }
    // DLMF 25.2.3: eta(s) = (1 - 2^{1-s}) zeta(s). The factor has no zero for s < 0.
    const auto z = riemann_zeta(s);
    if (!z) {
        return z;
    }
    return finish(*z == 0.0 ? 0.0 : -std::expm1((1.0 - s) * std::numbers::ln2) * *z);
}

auto dirichlet_beta(double s) -> Result<double> {
    if (!std::isfinite(s)) {
        return fail(MathError::domain_error);
    }
    const auto series = [](double t) {
        return alternating_dirichlet(t, [](double k) { return 2.0 * k + 1.0; });
    };
    if (s >= 0.0) {
        return finish(series(s));
    }
    // beta(1-t) = (2/pi)^t sin(pi t/2) Gamma(t) beta(t) with t = 1 - s. The sine is taken
    // from the distance to the nearest zero, the negative odd integers.
    const double odd = 2.0 * std::nearbyint((s - 1.0) / 2.0) + 1.0;
    const double delta = s - odd;
    if (delta == 0.0) {
        return 0.0;
    }
    const double t = 1.0 - s;
    if (t > kReflectionLimit) {
        return fail(MathError::overflow);
    }
    // cos(pi s/2) = -sin(pi odd/2) sin(pi delta/2)
    const double sine = (std::fmod(odd - 1.0, 4.0) == 0.0 ? -1.0 : 1.0) *
                        std::sin(0.5 * kPiR * delta);
    return finish(sine * gamma_power(t, 2.0 / kPiR) * series(t));
}

auto hurwitz_zeta(double s, double a) -> Result<double> {
    if (!std::isfinite(s) || !std::isfinite(a) || s == 1.0 || a <= 0.0) {
        return fail(MathError::domain_error);
    }
    if (s < 1.0) {
        return a == 1.0 ? riemann_zeta(s) : fail(MathError::not_implemented);
    }
    // Euler-Maclaurin (DLMF 25.11.5) from u = a + N. Its terms fall like (s / (2 pi u))^{2j}, so
    // u >= s makes ten of them enough; the direct sum may stop sooner once it has converged.
    double u = a;
    double sum = 0.0;
    double power = std::pow(u, -s);
    while (u < std::max(12.0, s) && power > 1e-19 * sum) {
        sum += power;
        u += 1.0;
        power = std::pow(u, -s);
    }
    sum += u * power / (s - 1.0) + 0.5 * power;
    if (u >= std::max(12.0, s)) {
        // B_{2j} / (2j)!
        constexpr std::array<double, 10> kBernoulli{
            1.0 / 12.0,
            -1.0 / 720.0,
            1.0 / 30240.0,
            -1.0 / 1209600.0,
            1.0 / 47900160.0,
            -691.0 / 1307674368000.0,
            1.0 / 74724249600.0,
            -3617.0 / 10670622842880000.0,
            43867.0 / 5109094217170944000.0,
            -174611.0 / 802857662698291200000.0,
        };
        double factor = s * power / u;
        double m = 1.0;
        for (const double b : kBernoulli) {
            sum += b * factor;
            factor *= ((s + m) / u) * ((s + m + 1.0) / u);
            m += 2.0;
        }
    }
    if (std::isinf(sum)) {
        return fail(MathError::overflow);
    }
    return std::isnormal(sum) ? Result<double>{sum} : fail(MathError::not_implemented);
}

auto polygamma(int n, double x) -> Result<double> {
    if (n == 0) {
        return digamma(x);
    }
    if (n < 0 || !std::isfinite(x) || x <= 0.0) {
        return fail(MathError::domain_error);
    }
    // DLMF 25.11.12: psi^(n)(x) = (-1)^{n+1} n! zeta(n + 1, x).
    const double order = static_cast<double>(n) + 1.0;
    const auto z = hurwitz_zeta(order, x);
    if (!z) {
        return z;
    }
    const double magnitude = n <= 170 ? std::tgamma(order) * *z
                                      : std::exp(std::lgamma(order) + std::log(*z));
    return finish(n % 2 == 0 ? -magnitude : magnitude);
}

auto polylog(int s, double x) -> Result<double> {
    // Li_s has a pole at 1 for s <= 1 and is complex on the cut x > 1 for s >= 1.
    if (!std::isfinite(x) || (x == 1.0 && s <= 1) || (x > 1.0 && s >= 1)) {
        return fail(MathError::domain_error);
    }
    const double order = static_cast<double>(s);
    if (x == 1.0) {
        return riemann_zeta(order);
    }
    if (x == -1.0) {
        // Li_s(-1) = -eta(s), which is exactly 0 for even s < 0.
        const auto eta = dirichlet_eta(order);
        return eta ? Result<double>{0.0 - *eta} : eta;
    }
    if (s > 20 && std::abs(x) <= 1.0) {
        double sum = x;
        double power = x;
        for (double k = 2.0; k < 12.0; k += 1.0) {
            power *= x;
            sum += power * std::pow(k, -order);
        }
        return sum;
    }
    const auto z = complex_polylog(s, {x, 0.0});
    return z ? finish(z->real()) : fail(z.error());
}

auto debye(int n, double x) -> Result<double> {
    if (n < 1 || !std::isfinite(x) || x < 0.0) {
        return fail(MathError::domain_error);
    }
    if (x == 0.0) {
        return 1.0;
    }
    if (n > 10000) {
        return fail(MathError::not_implemented);
    }
    // n int_0^x (t/x)^n / (e^t - 1) dt. Panels of width 4 keep the poles at +-2 pi i away;
    // n/8 panels resolve the power. Beyond 60 + 3n the integrand is negligible.
    const double upper = std::min(x, 60.0 + 3.0 * static_cast<double>(n));
    const int panels = 1 + std::max(static_cast<int>(upper / 4.0), n / 8);
    const double integral = integrate(
        upper, panels, [&](double t) { return std::pow(t / x, n) / std::expm1(t); });
    const double v = static_cast<double>(n) * integral;
    return std::isnormal(v) ? Result<double>{v} : fail(MathError::not_implemented);
}

// ---------------------------------------------------------------------------
// Jacobi theta functions (DLMF 20)
// ---------------------------------------------------------------------------
namespace {

// The Fourier series DLMF 20.2.1-20.2.4; used for a small nome, where it does not cancel.
[[nodiscard]] auto theta_fourier(int index, double z, double q) -> double {
    const bool odd = index <= 2;
    const bool alternating = index == 1 || index == 4;
    double sum = odd ? 0.0 : 1.0;
    for (int n = odd ? 0 : 1; n < 40; ++n) {
        const double k = odd ? 2.0 * n + 1.0 : 2.0 * n;
        const double power = std::pow(q, 0.25 * k * k);
        const double wave = index == 1 ? std::sin(k * z) : std::cos(k * z);
        sum += (alternating && n % 2 != 0 ? -2.0 : 2.0) * power * wave;
        if (power <= 1e-17 * std::pow(q, odd ? 0.25 : 0.0)) {
            break;
        }
    }
    return sum;
}

// Jacobi's imaginary transformation (DLMF 20.7(viii)): with q = e^{-pi t},
//   theta_3(z) = t^{-1/2} sum_n e^{-(z - n pi)^2/(pi t)},
// and the same sum over half-integers for theta_4; signs (-1)^n give theta_2 and theta_1.
// The nearest Gaussian dominates, so nothing cancels except at the zeros of theta_1 and
// theta_2, where the two nearest are combined through expm1.
[[nodiscard]] auto theta_gaussian(int index, double z, double q) -> double {
    const double width = -std::log(q);  // pi t
    const double scale = std::sqrt(kPiR / width);
    // Distance d from z to the nearest multiple k of pi (theta_1, theta_3) or odd multiple of
    // pi/2 (theta_2, theta_4).
    const bool shifted = index == 2 || index == 4;
    const double k = shifted ? std::nearbyint(z / kPiR - 0.5) + 0.5 : std::nearbyint(z / kPiR);
    const double d = std::fma(-k, kPiR, z) - k * kPiTail;
    double sum = 0.0;
    if (index >= 3) {
        // theta_4(z) = theta_3(z + pi/2)
        for (double n = -12.0; n <= 12.0; n += 1.0) {
            const double g = d - n * kPiR;
            sum += std::exp(-g * g / width);
        }
        return scale * sum;
    }
    // theta_2(z) = theta_1(z + pi/2), and theta_1(z + pi) = -theta_1(z).
    const double turns = shifted ? k + 0.5 : k;
    double sign = std::fmod(turns, 2.0) == 0.0 ? 1.0 : -1.0;
    for (double a = 0.5 * kPiR; a < 12.0 * kPiR; a += kPiR) {
        const double g = std::abs(d) - a;
        sum += sign * std::exp(-g * g / width) * -std::expm1(-4.0 * std::abs(d) * a / width);
        sign = -sign;
    }
    return scale * std::copysign(1.0, d) * sum;
}

}  // namespace

auto jacobi_theta(int index, double z, double q) -> Result<double> {
    if (index < 1 || index > 4 || !std::isfinite(z) || !(q >= 0.0 && q < 1.0)) {
        return fail(MathError::domain_error);
    }
    if (std::abs(z) > 1e15) {
        return fail(MathError::not_implemented);
    }
    if (q == 0.0) {
        return index <= 2 ? 0.0 : 1.0;
    }
    // e^{-pi} is the fixed point of the transformation.
    return finish(q < 0.0432 ? theta_fourier(index, z, q) : theta_gaussian(index, z, q));
}

// ---------------------------------------------------------------------------
// Faddeeva function (DLMF 7.2.3)
// ---------------------------------------------------------------------------

auto faddeeva_w(std::complex<double> z) -> Result<std::complex<double>> {
    using Complex = std::complex<double>;
    constexpr double kInvRootPi = std::numbers::inv_sqrtpi;
    if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (z.imag() < 0.0) {
        const auto reflected = faddeeva_w(-z);
        if (!reflected) return reflected;
        const Complex w = 2.0 * std::exp(-z * z) - *reflected;
        if (!std::isfinite(w.real()) || !std::isfinite(w.imag())) {
            return make_error<Complex>(MathError::overflow);
        }
        return w;
    }
    if (z.imag() == 0.0) {
        const auto d = dawson(z.real());
        if (!d) return make_error<Complex>(d.error());
        return Complex{std::exp(-z.real() * z.real()), 2.0 * kInvRootPi * *d};
    }
    if (std::abs(z) >= 7.0 || z.imag() >= 2.0) {
        // Lentz's method for (i / sqrt(pi)) / (z - (1/2)/(z - 1/(z - (3/2)/(z - ...)))).
        Complex previous{1e300, 0.0};
        Complex d = 1.0 / z;
        Complex h = d;
        for (int n = 1; n <= 100; ++n) {
            const double a = -0.5 * static_cast<double>(n);
            d = 1.0 / (a * d + z);
            previous = z + a / previous;
            const Complex step = previous * d;
            h *= step;
            if (std::abs(step - 1.0) <= 1e-15) {
                return Complex{0.0, kInvRootPi} * h;
            }
        }
        return make_error<Complex>(MathError::not_implemented);
    }
    // The trapezoidal rule with the residue of its pole added back (Matta and Reichel). Close to
    // a node the sum and the residue are both huge and cancel, so of the grids with nodes k h and
    // (k + 1/2) h the one whose nodes are farther from z is used.
    constexpr double kStep = 0.45;
    const double cell = z.real() / kStep;
    const bool shifted = std::abs(cell - std::nearbyint(cell)) < 0.25;
    const Complex z2 = z * z;
    Complex sum{0.0, 0.0};
    for (int k = -20; k <= 20; ++k) {
        const double t = (static_cast<double>(k) + (shifted ? 0.5 : 0.0)) * kStep;
        sum += std::exp(-t * t) / (z2 - t * t);
    }
    const Complex turn = std::exp(Complex{0.0, -2.0 * kPiR / kStep} * z);
    const Complex residue = 2.0 * std::exp(-z2) / (shifted ? 1.0 + turn : 1.0 - turn);
    return Complex{0.0, kStep / kPiR} * z * sum + residue;
}

// ---------------------------------------------------------------------------
// Associated Legendre functions and spherical harmonics (DLMF 14.7, 14.30)
// ---------------------------------------------------------------------------

namespace {

constexpr int kMaxDegree = 10'000'000;  // a larger degree would take seconds: not_implemented

// value * 2^exponent: the start of the recurrence in the degree underflows, or overflows, long
// before its end does.
struct Scaled {
    double value;
    long long exponent;

    auto normalize() -> void {
        if (value != 0.0 && (std::abs(value) < 0x1p-300 || std::abs(value) > 0x1p300)) {
            int shift = 0;
            value = std::frexp(value, &shift);
            exponent += shift;
        }
    }
    [[nodiscard]] auto unscaled() const -> double {
        return std::ldexp(value, static_cast<int>(std::clamp(exponent, -5000LL, 5000LL)));
    }
};

// P_l^m without the Condon-Shortley phase at x = cos(theta), s = |sin(theta)|, 0 <= m <= l.
[[nodiscard]] auto scaled_legendre(int l, int m, double x, double s) -> Scaled {
    Scaled start{1.0, 0};
    for (int i = 1; i <= m; ++i) {
        start.value *= static_cast<double>(2 * i - 1) * s;
        start.normalize();
    }
    double below = 0.0;
    Scaled current = start;
    for (int k = m + 1; k <= l; ++k) {
        const double next = (x * static_cast<double>(2 * k - 1) * current.value -
                             static_cast<double>(k + m - 1) * below) /
                            static_cast<double>(k - m);
        below = current.value;
        current.value = next;
        if (const double size = std::max(std::abs(next), std::abs(below));
            size > 0x1p300 || (size < 0x1p-300 && size > 0.0)) {
            const int shift = std::ilogb(size);
            below = std::ldexp(below, -shift);
            current.value = std::ldexp(current.value, -shift);
            current.exponent += shift;
        }
    }
    return current;
}

}  // namespace

auto assoc_legendre_p(int l, int m, double x) -> Result<double> {
    if (l < 0 || m < 0 || m > l || !std::isfinite(x) || std::abs(x) > 1.0) {
        return fail(MathError::domain_error);
    }
    if (l > kMaxDegree) {
        return fail(MathError::not_implemented);
    }
    return finish(scaled_legendre(l, m, x, std::sqrt((1.0 - x) * (1.0 + x))).unscaled());
}

auto spherical_harmonic(int l, int m, double theta, double phi)
    -> Result<std::complex<double>> {
    using Complex = std::complex<double>;
    // m > l and m < -l, written so that no value of m overflows.
    if (l < 0 || m > l || m < -l || !std::isfinite(theta) || !std::isfinite(phi)) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (l > kMaxDegree) {
        return make_error<Complex>(MathError::not_implemented);
    }
    const int order = std::abs(m);
    Scaled p = scaled_legendre(l, order, std::cos(theta), std::abs(std::sin(theta)));
    // sqrt((l - m)! / (l + m)!), one factor at a time.
    for (int i = l - order + 1; i <= l + order; ++i) {
        p.value /= std::sqrt(static_cast<double>(i));
        p.normalize();
    }
    p.value *= std::sqrt(static_cast<double>(2 * l + 1) / (4.0 * kPiR));
    // The phase (-1)^m for m >= 0; Y_{l,-m} = (-1)^m conj(Y_{l,m}).
    const double size = (m >= 0 && order % 2 == 1) ? -p.unscaled() : p.unscaled();
    // m phi without rounding, as a sum of two doubles.
    const double turn = static_cast<double>(m) * phi;
    const double rest = std::fma(static_cast<double>(m), phi, -turn);
    if (!std::isfinite(turn)) {
        return make_error<Complex>(MathError::overflow);
    }
    return size * std::polar(1.0, turn) * std::polar(1.0, rest);
}

// ---------------------------------------------------------------------------
// Jacobi polynomials (DLMF 18.5.8, 18.9.2)
// ---------------------------------------------------------------------------

namespace {

// binomial(a, k) y^k for k = 0..n.
[[nodiscard]] auto binomial_terms(Dd a, Dd y, int n) -> std::vector<Dd> {
    std::vector<Dd> terms{Dd{1.0, 0.0}};
    terms.reserve(static_cast<std::size_t>(n) + 1);
    for (int k = 0; k < n; ++k) {
        terms.push_back(terms.back() * (a - Dd{static_cast<double>(k), 0.0}) * y /
                        Dd{static_cast<double>(k) + 1.0, 0.0});
    }
    return terms;
}

// The explicit sum, which has no division that a parameter can make zero.
[[nodiscard]] auto jacobi_sum(int n, double alpha, double beta_p, double x) -> Result<double> {
    const Dd half{0.5, 0.0};
    const auto degree = static_cast<double>(n);
    const auto up = binomial_terms(dd::two_sum(degree, alpha), dd::two_sum(x, 1.0) * half, n);
    const auto down = binomial_terms(dd::two_sum(degree, beta_p), dd::two_sum(x, -1.0) * half, n);
    Dd sum{0.0, 0.0};
    double largest = 0.0;
    for (const auto& [u, d] : std::views::zip(up | std::views::reverse, down)) {
        const Dd term = u * d;
        sum = sum + term;
        largest = std::max(largest, std::abs(term.hi));
    }
    if (!std::isfinite(sum.hi) || !std::isfinite(largest)) {
        return fail(MathError::overflow);
    }
    if (sum.hi != 0.0 && largest * (degree + 1.0) * dd::kDdUnit > 1e-13 * std::abs(sum.hi)) {
        return fail(MathError::not_implemented);
    }
    return sum.hi;
}

[[nodiscard]] auto leading(double v) -> double { return v; }
[[nodiscard]] auto leading(Dd v) -> double { return v.hi; }

// The recurrence in the degree, for n >= 1.
template <typename T>
[[nodiscard]] auto jacobi_recurrence(int n, T alpha, T beta_p, T x) -> T {
    const auto number = [](double v) {
        if constexpr (std::is_same_v<T, double>) {
            return v;
        } else {
            return Dd{v, 0.0};
        }
    };
    const T ab = alpha + beta_p;
    const T one = number(1.0);
    const T two = number(2.0);
    T p0 = one;
    T p1 = number(0.5) * (alpha - beta_p + (ab + two) * x);
    for (int k = 1; k < n && std::isfinite(leading(p1)); ++k) {
        const T kd = number(static_cast<double>(k));
        const T twice = two * kd + ab;
        const T c1 = two * (kd + one) * (kd + ab + one) * twice;
        const T c2 = (twice + one) * (alpha - beta_p) * ab;
        const T c3 = twice * (twice + one) * (twice + two);
        const T c4 = two * (kd + alpha) * (kd + beta_p) * (twice + two);
        const T p2 = ((c2 + c3 * x) * p1 - c4 * p0) / c1;
        p0 = p1;
        p1 = p2;
    }
    return p1;
}

}  // namespace

auto jacobi_poly(int n, double alpha, double beta_p, double x) -> Result<double> {
    if (n < 0 || !std::isfinite(alpha) || !std::isfinite(beta_p) || !std::isfinite(x)) {
        return fail(MathError::domain_error);
    }
    if (n == 0) return 1.0;
    const double ab = alpha + beta_p;
    if (n == 1) {
        // (alpha + 1) + (alpha + beta + 2)(x - 1)/2 = ((alpha - beta) + (alpha + beta + 2) x)/2.
        return finish(0.5 * std::fma(ab + 2.0, x, alpha - beta_p));
    }
    if (x == 0.0 && alpha == beta_p && n % 2 != 0) {
        return 0.0;  // odd in x (DLMF 18.6.1); no sum shows a digit of an exact zero
    }
    // With a parameter below -1, or both close to it, the recurrence divides by numbers close to 0 and
    // its terms cancel. In double-double it is still good to 13 digits, unless it differs from the one
    // in double by more than the value itself: that has lost 16 digits. Then the explicit sum is left.
    if (ab < -1.0 || std::min(alpha, beta_p) < -1.0) {
        if (n > kMaxDegree) {
            return fail(MathError::not_implemented);
        }
        const auto rough = jacobi_recurrence(n, alpha, beta_p, x);
        const Dd fine = jacobi_recurrence(n, Dd{alpha, 0.0}, Dd{beta_p, 0.0}, Dd{x, 0.0});
        if (std::isfinite(rough) && std::isfinite(fine.hi) && std::abs(rough - fine.hi) < std::abs(fine.hi)) {
            return finish(fine.hi);
        }
        return n <= 2000 ? jacobi_sum(n, alpha, beta_p, x) : fail(MathError::not_implemented);
    }
    if (n > kMaxDegree) {
        return fail(MathError::not_implemented);
    }
    return finish(jacobi_recurrence(n, alpha, beta_p, x));
}

}  // namespace nimblecas
