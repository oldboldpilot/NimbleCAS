// NimbleCAS special functions -- implementation unit for backlog BL-002a.
// @author Olumuyiwa Oluwasanmi
//
// Bodies of functions declared in special.cppm (the primary interface). Kept out of the
// interface so a change here recompiles one object (Code Policy Rule 72).
//
// Accuracy policy: a value is returned only where the algorithm is expected to deliver a
// relative error of about 1e-12; elsewhere the function returns not_implemented. Functions that
// oscillate lose *relative* accuracy next to their zeros in any double-precision evaluation;
// there the error is small compared with the local amplitude.
//
// These routines deliberately do not build on the interface unit's double-precision series
// (1F1, U, U(a,x), Y_nu, K_nu): their error behaviour does not meet the bound above.

module nimblecas.special;

import std;
import nimblecas.core;
import :dd;

namespace nimblecas {
namespace {

using namespace dd;

constexpr double kPiR = std::numbers::pi;
constexpr double kEulerR = std::numbers::egamma;
constexpr double kEpsR = std::numeric_limits<double>::epsilon();
constexpr double kMinNormal = std::numeric_limits<double>::min();
constexpr double kMaxLog = 709.0;

[[nodiscard]] auto fail(MathError e) -> Result<double> { return make_error<double>(e); }
[[nodiscard]] auto refuse() -> Result<double> { return fail(MathError::not_implemented); }

// A computed value whose true counterpart is finite. NaN means the evaluation broke down.
[[nodiscard]] auto finish(double v) -> Result<double> {
    if (std::isnan(v)) {
        return fail(MathError::not_converged);
    }
    if (std::isinf(v)) {
        return fail(MathError::overflow);
    }
    if (v != 0.0 && std::abs(v) < kMinNormal) {
        return refuse();  // subnormal: relative accuracy is gone
    }
    return v;
}

// As finish(), for a quantity known to be non-zero: a zero here is an underflow.
[[nodiscard]] auto finish_nonzero(double v) -> Result<double> {
    if (v == 0.0) {
        return refuse();
    }
    return finish(v);
}

[[nodiscard]] auto is_nonpos_int(double v) -> bool { return v <= 0.0 && v == std::floor(v); }

[[nodiscard]] auto sinpi_r(double x) -> double {
    double r = std::fmod(x, 2.0);
    if (r > 1.0) {
        r -= 2.0;
    } else if (r < -1.0) {
        r += 2.0;
    }
    if (r > 0.5) {
        r = 1.0 - r;
    } else if (r < -0.5) {
        r = -1.0 - r;
    }
    return std::sin(kPiR * r);
}

[[nodiscard]] auto cospi_r(double x) -> double {
    return sinpi_r(0.5 - std::fmod(std::abs(x), 2.0));
}

// 1/Gamma(x), zero at the poles.
[[nodiscard]] auto rgamma_r(double x) -> double {
    return is_nonpos_int(x) ? 0.0 : 1.0 / std::tgamma(x);
}

[[nodiscard]] auto scale2(Dd a, int e) -> Dd { return {std::ldexp(a.hi, e), std::ldexp(a.lo, e)}; }

// ---------------------------------------------------------------------------
// Generalized hypergeometric series in double-double with a-posteriori error control.
// ---------------------------------------------------------------------------

// value = sum * 2^exponent; peak is the largest term magnitude on the same scale.
struct Scaled {
    Dd sum{1.0};
    int exponent = 0;
    double peak = 1.0;

    // Relative error attributable to cancellation.
    [[nodiscard]] auto cancellation() const -> double {
        return sum.hi == 0.0 ? std::numeric_limits<double>::infinity()
                             : peak * 1e-30 / std::abs(sum.hi);
    }
};

[[nodiscard]] auto pfq_series(std::span<const Dd> a, std::span<const Dd> b, Dd x, long budget)
    -> Result<Scaled> {
    Scaled s;
    Dd term{1.0};
    double guard = 2.0;
    for (const Dd& p : a) {
        guard = std::max(guard, std::abs(p.hi) + 2.0);
    }
    for (const Dd& p : b) {
        guard = std::max(guard, std::abs(p.hi) + 2.0);
    }
    const bool boundary = a.size() == b.size() + 1;
    const double ax = std::abs(x.hi);
    for (long k = 0; k < budget; ++k) {
        const Dd kd{static_cast<double>(k)};
        Dd num = x;
        for (const Dd& p : a) {
            num = num * (p + kd);
        }
        Dd den = kd + Dd{1.0};
        for (const Dd& p : b) {
            den = den * (p + kd);
        }
        if (num.hi == 0.0) {
            return s;  // terminated
        }
        const Dd ratio = num / den;
        term = term * ratio;
        s.sum = s.sum + term;
        const double mag = std::abs(term.hi);
        if (!std::isfinite(mag) || !std::isfinite(s.sum.hi)) {
            return make_error<Scaled>(MathError::overflow);
        }
        s.peak = std::max(s.peak, mag);
        if (mag > 0x1p500 || std::abs(s.sum.hi) > 0x1p500) {
            term = scale2(term, -500);
            s.sum = scale2(s.sum, -500);
            s.peak = std::ldexp(s.peak, -500);
            s.exponent += 500;
        }
        if (static_cast<double>(k) > guard) {
            // Geometric bound on the neglected tail.
            const double rho = boundary ? std::max(ax, std::abs(ratio.hi)) : std::abs(ratio.hi);
            if (rho < 1.0 && std::abs(term.hi) / (1.0 - rho) <= 1e-19 * std::abs(s.sum.hi)) {
                return s;
            }
            if (term.hi == 0.0) {
                return s;
            }
        }
    }
    return make_error<Scaled>(MathError::not_converged);
}

[[nodiscard]] auto hyp1f1_series(Dd a, Dd b, Dd x) -> Result<Scaled> {
    const std::array<Dd, 1> num{a};
    const std::array<Dd, 1> den{b};
    return pfq_series(num, den, x, 200000);
}

// mantissa * 2^exponent * exp(log_factor), avoiding intermediate overflow.
[[nodiscard]] auto assemble(double mantissa, int exponent, double log_factor) -> Result<double> {
    if (mantissa == 0.0) {
        return refuse();
    }
    if (exponent == 0 && std::abs(log_factor) < 700.0) {
        return finish_nonzero(mantissa * std::exp(log_factor));
    }
    const double total = log_factor + static_cast<double>(exponent) * std::numbers::ln2 +
                         std::log(std::abs(mantissa));
    if (total > kMaxLog) {
        return fail(MathError::overflow);
    }
    if (std::abs(total) > 2000.0) {
        return refuse();
    }
    return finish_nonzero(std::copysign(std::exp(total), mantissa));
}

// ---------------------------------------------------------------------------
// Quadrature and series acceleration
// ---------------------------------------------------------------------------

struct Node {
    double x;
    double w;
};

// 32-point Gauss-Legendre nodes on [-1, 1], computed once by Newton iteration.
[[nodiscard]] auto gauss_nodes() -> const std::vector<Node>& {
    static const std::vector<Node> nodes = [] {
        constexpr int kN = 32;
        std::vector<Node> out;
        for (int i = 1; i <= kN; ++i) {
            double x = std::cos(kPiR * (i - 0.25) / (kN + 0.5));
            double dp = 0.0;
            for (int it = 0; it < 100; ++it) {
                double p0 = 1.0;
                double p1 = x;
                for (int k = 2; k <= kN; ++k) {
                    const double p2 = ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k;
                    p0 = p1;
                    p1 = p2;
                }
                dp = kN * (x * p1 - p0) / (x * x - 1.0);
                const double dx = p1 / dp;
                x -= dx;
                if (std::abs(dx) < 1e-16) {
                    break;
                }
            }
            out.push_back({x, 2.0 / ((1.0 - x * x) * dp * dp)});
        }
        return out;
    }();
    return nodes;
}

template <typename F>
[[nodiscard]] auto gauss_panels(const F& f, double lo, double hi, int panels) -> double {
    const double width = (hi - lo) / panels;
    double total = 0.0;
    for (int p = 0; p < panels; ++p) {
        const double mid = lo + (p + 0.5) * width;
        double part = 0.0;
        for (const Node& n : gauss_nodes()) {
            part += n.w * f(mid + 0.5 * width * n.x);
        }
        total += part * 0.5 * width;
    }
    return total;
}

// integral over the real line of exp(g(u)) du = exp(log_scale) * sum.
struct LogIntegral {
    double log_scale;
    double sum;
};

// Trapezoidal rule for a positive integrand analytic in a strip and decaying at both ends.
// The support is located by scanning [scan_lo, scan_hi]; the step is halved to convergence.
template <typename G>
[[nodiscard]] auto log_trapezoid(const G& g, double scan_lo, double scan_hi)
    -> Result<LogIntegral> {
    constexpr double kScan = 0.25;
    constexpr double kDrop = 46.0;
    double peak = -std::numeric_limits<double>::infinity();
    const long steps = static_cast<long>((scan_hi - scan_lo) / kScan) + 1;
    for (long i = 0; i <= steps; ++i) {
        const double v = g(scan_lo + static_cast<double>(i) * kScan);
        if (v > peak) {
            peak = v;
        }
    }
    if (!std::isfinite(peak)) {
        return make_error<LogIntegral>(MathError::not_implemented);
    }
    double lo = scan_hi;
    double hi = scan_lo;
    for (long i = 0; i <= steps; ++i) {
        const double u = scan_lo + static_cast<double>(i) * kScan;
        if (g(u) > peak - kDrop) {
            lo = std::min(lo, u);
            hi = std::max(hi, u);
        }
    }
    lo -= 2.0 * kScan;
    hi += 2.0 * kScan;

    const auto sample = [&](double u) -> double {
        const double v = std::exp(g(u) - peak);
        return std::isnan(v) ? 0.0 : v;
    };
    double h = kScan;
    long n = static_cast<long>(std::ceil((hi - lo) / h));
    double acc = 0.0;
    for (long i = 0; i <= n; ++i) {
        acc += sample(lo + static_cast<double>(i) * h);
    }
    double previous = acc * h;
    for (int level = 0; level < 12 && n < 4'000'000; ++level) {
        for (long i = 0; i < n; ++i) {
            acc += sample(lo + (static_cast<double>(i) + 0.5) * h);
        }
        h *= 0.5;
        n *= 2;
        const double current = acc * h;
        if (level >= 1 && std::abs(current - previous) <= 2e-14 * current) {
            return LogIntegral{peak, current};
        }
        previous = current;
    }
    return make_error<LogIntegral>(MathError::not_converged);
}

// sum_{k>=0} (-1)^k term(k), Cohen-Rodriguez Villegas-Zagier; term is called in order.
template <typename F>
[[nodiscard]] auto alternating_sum(const F& term, int n) -> double {
    double d = std::pow(3.0 + std::sqrt(8.0), n);
    d = 0.5 * (d + 1.0 / d);
    double b = -1.0;
    double c = -d;
    double s = 0.0;
    for (int k = 0; k < n; ++k) {
        c = b - c;
        s += c * term(k);
        b = (static_cast<double>(k) + n) * (static_cast<double>(k) - n) * b /
            ((k + 0.5) * (k + 1.0));
    }
    return s / d;
}

// ---------------------------------------------------------------------------
// Legendre Q
// ---------------------------------------------------------------------------

// (Q_{l-1}, Q_l), l >= 1, by upward recurrence from Q_0 (stable on the cut).
struct QPair {
    double prev;
    double cur;
};

[[nodiscard]] auto legendre_q_upward(int l, double x, double q0) -> QPair {
    double prev = q0;
    double cur = x * q0 - 1.0;
    for (int n = 1; n < l; ++n) {
        const double next = ((2.0 * n + 1.0) * x * cur - n * prev) / (n + 1.0);
        prev = cur;
        cur = next;
    }
    return {prev, cur};
}

// ---------------------------------------------------------------------------
// Spherical Bessel j, y
// ---------------------------------------------------------------------------

[[nodiscard]] auto sph_y_value(int n, double x) -> double {
    const double s = std::sin(x);
    const double c = std::cos(x);
    double prev = -c / x;
    if (n == 0) {
        return prev;
    }
    double cur = -c / x / x - s / x;
    for (int k = 1; k < n && std::isfinite(cur); ++k) {
        const double next = (2.0 * k + 1.0) / x * cur - prev;
        prev = cur;
        cur = next;
    }
    return cur;
}

// Upward recurrence while oscillatory (n < x), otherwise Miller's downward recurrence.
[[nodiscard]] auto sph_j_value(int n, double x) -> Result<double> {
    const double s = std::sin(x);
    const double c = std::cos(x);
    const double j0 = s / x;
    const double j1 = s / x / x - c / x;
    if (n == 0) {
        return finish(j0);
    }
    if (static_cast<double>(n) < x) {
        double prev = j0;
        double cur = j1;
        for (int k = 1; k < n; ++k) {
            const double next = (2.0 * k + 1.0) / x * cur - prev;
            prev = cur;
            cur = next;
        }
        return finish(cur);
    }
    const int top = n + 30 + static_cast<int>(20.0 * std::cbrt(x + 1.0));
    double above = 0.0;
    double here = 1.0;
    double wanted = 0.0;
    int wanted_exp = 0;
    int exponent = 0;
    for (int k = top; k >= 1; --k) {
        const double below = (2.0 * k + 1.0) / x * here - above;
        above = here;
        here = below;
        while (std::abs(here) > 0x1p400) {
            here = std::ldexp(here, -400);
            above = std::ldexp(above, -400);
            exponent += 400;
        }
        if (k - 1 == n) {
            wanted = here;
            wanted_exp = exponent;
        }
    }
    // here ~ j_0, above ~ j_1: normalize with whichever is larger. For x < 1 the closed form of
    // j_1 itself cancels, so j_0 is used there.
    const bool use_j0 = x < 1.0 || std::abs(j0) >= std::abs(j1);
    const double norm = use_j0 ? j0 / here : j1 / above;
    return finish_nonzero(std::ldexp(wanted * norm, wanted_exp - exponent));
}

[[nodiscard]] auto sph_hankel(int n, double x, double sign) -> Result<std::complex<double>> {
    if (n < 0 || !std::isfinite(x) || x <= 0.0) {
        return make_error<std::complex<double>>(MathError::domain_error);
    }
    if (n > 100000 || x > 1e15 || x < 1e-100) {
        return make_error<std::complex<double>>(MathError::not_implemented);
    }
    const auto j = sph_j_value(n, x);
    if (!j) {
        return make_error<std::complex<double>>(j.error());
    }
    const double y = sph_y_value(n, x);
    if (!std::isfinite(y)) {
        return make_error<std::complex<double>>(MathError::overflow);
    }
    return std::complex<double>{*j, sign * y};
}

// ---------------------------------------------------------------------------
// Integrals of Bessel functions
// ---------------------------------------------------------------------------

constexpr double kBesselSwitch = 35.0;

// DLMF 10.17 Hankel asymptotics of J_nu, Y_nu for nu in {0, 1} and x > 35.
struct JyAsym {
    double j;
    double y;
};

[[nodiscard]] auto hankel_asym(int nu, double x) -> JyAsym {
    const double mu = 4.0 * nu * nu;
    double p = 1.0;
    double q = 0.0;
    double term = 1.0;
    for (int k = 1; k <= 60; ++k) {
        const double odd = 2.0 * k - 1.0;
        const double next = term * (mu - odd * odd) / (8.0 * k * x);
        if (std::abs(next) > std::abs(term)) {
            break;
        }
        term = next;
        const int phase = k % 4;
        if (phase == 1) {
            q += term;
        } else if (phase == 2) {
            p -= term;
        } else if (phase == 3) {
            q -= term;
        } else {
            p += term;
        }
        if (std::abs(term) < 1e-18) {
            break;
        }
    }
    const double s = std::sin(x);
    const double c = std::cos(x);
    // cos/sin of x - nu*pi/2 - pi/4 without rounding the shifted argument.
    const double r = std::numbers::sqrt2 / 2.0;
    const double cw = nu == 0 ? r * (c + s) : r * (s - c);
    const double sw = nu == 0 ? r * (s - c) : -r * (s + c);
    const double amp = std::sqrt(2.0 / (kPiR * x));
    return {amp * (p * cw - q * sw), amp * (p * sw + q * cw)};
}

// Struve K_nu = H_nu - Y_nu asymptotics (DLMF 11.6.1) as pi*K_0/2 and pi*K_1/2 - 1.
struct StruveTail {
    double k0;
    double s1;
};

[[nodiscard]] auto struve_tail(double x) -> StruveTail {
    const double w = 1.0 / (x * x);
    double t0 = 1.0 / x;
    double k0 = t0;
    double t1 = 1.0;
    double s1 = 0.0;
    for (int k = 0; k < 40; ++k) {
        const double n0 = -t0 * (2.0 * k + 1.0) * (2.0 * k + 1.0) * w;
        const double n1 = -t1 * (2.0 * k + 1.0) * (2.0 * k - 1.0) * w;
        if (std::abs(n0) > std::abs(t0)) {
            break;
        }
        t0 = n0;
        t1 = n1;
        k0 += t0;
        s1 += t1;
        if (std::abs(t1) < 1e-19 * std::abs(s1)) {
            break;
        }
    }
    return {k0, s1};
}

// With c_k = (+-1)^k (x/2)^{2k}/k!^2: the sums of c_k/(2k+1) and of
// c_k/(2k+1) * (1/(2k+1) + H_k), in double-double.
struct MomentSums {
    Dd plain;
    Dd weighted;
};

[[nodiscard]] auto moment_series(double x, bool alternate) -> MomentSums {
    const Dd half{0.5 * x};
    const Dd q = half * half;
    Dd c{1.0};
    Dd harmonic{0.0};
    MomentSums out{Dd{1.0}, Dd{1.0}};
    for (int k = 1; k < 400; ++k) {
        const Dd kd{static_cast<double>(k)};
        c = c * q / (kd * kd);
        if (alternate) {
            c = -c;
        }
        harmonic = harmonic + Dd{1.0} / kd;
        const Dd odd{2.0 * k + 1.0};
        const Dd base = c / odd;
        out.plain = out.plain + base;
        out.weighted = out.weighted + base * (Dd{1.0} / odd + harmonic);
        if (static_cast<double>(k) > x && std::abs(c.hi) < 1e-34) {
            break;
        }
    }
    return out;
}

// Power series of int_0^x J_nu (x <= 20).
[[nodiscard]] auto j_integral_series(double nu, double x) -> Result<double> {
    const Dd half{0.5 * x};
    const Dd q = half * half;
    const Dd nud{nu};
    Dd c{1.0};
    Dd sum = Dd{1.0} / (nud + Dd{1.0});
    for (int k = 1; k < 400; ++k) {
        const Dd kd{static_cast<double>(k)};
        c = -(c * q / (kd * (nud + kd)));
        sum = sum + c / (nud + Dd{2.0 * k + 1.0});
        if (static_cast<double>(k) > x && std::abs(c.hi) < 1e-34) {
            break;
        }
    }
    // x (x/2)^nu / Gamma(nu+1)
    if (nu < 100.0) {
        return finish_nonzero(x * std::pow(0.5 * x, nu) / std::tgamma(nu + 1.0) * sum.hi);
    }
    return assemble(x * sum.hi, 0, nu * std::log(0.5 * x) - std::lgamma(nu + 1.0));
}

// 2 sum_k J_{nu+2k+1}(x) with the J's from Miller's downward recurrence, normalized by
// Neumann's expansion (x/2)^mu = sum_k (mu+2k) Gamma(mu+k)/k! J_{mu+2k}(x).
[[nodiscard]] auto j_integral_miller(double nu, double x) -> Result<double> {
    const double base = std::floor(nu);  // -1, 0, 1, ...
    const double mu = nu - base;         // in [0, 1)
    const int shift = static_cast<int>(base);
    const double top_order = std::max(x, nu + 1.0);
    int top = static_cast<int>(top_order + 40.0 + 25.0 * std::cbrt(top_order));
    if ((top % 2) != 0) {
        ++top;
    }
    // Coefficients of the normalization, c_0 = Gamma(mu+1).
    std::vector<double> coeff;
    coeff.reserve(static_cast<std::size_t>(top / 2 + 1));
    double c = std::tgamma(mu + 1.0);
    coeff.push_back(c);
    c *= mu + 2.0;
    for (int k = 1; k <= top / 2; ++k) {
        coeff.push_back(c);
        c *= (mu + 2.0 * k + 2.0) * (mu + k) / ((mu + 2.0 * k) * (k + 1.0));
    }
    auto coeff_it = coeff.crbegin();
    double above = 0.0;
    double here = 1e-30;
    double norm = 0.0;
    double sum = 0.0;
    for (int m = top; m >= 0; --m) {
        // here approximates J_{mu+m}
        if ((m % 2) == 0 && coeff_it != coeff.crend()) {
            norm += *coeff_it * here;
            ++coeff_it;
        }
        const int offset = m - shift - 1;  // order mu+m = nu + 1 + offset
        if (offset >= 0 && (offset % 2) == 0) {
            sum += here;
        }
        if (m == 0) {
            break;
        }
        const double below = 2.0 * (mu + m) / x * here - above;
        above = here;
        here = below;
        while (std::abs(here) > 0x1p400) {
            here = std::ldexp(here, -400);
            above = std::ldexp(above, -400);
            norm = std::ldexp(norm, -400);
            sum = std::ldexp(sum, -400);
        }
    }
    return finish_nonzero(2.0 * sum / norm * std::pow(0.5 * x, mu));
}

// ---------------------------------------------------------------------------
// Kummer U
// ---------------------------------------------------------------------------

// U = mantissa * exp(log_factor), with an absolute error bound on the mantissa.
struct UValue {
    double mantissa;
    double log_factor;
    double error;
};

// DLMF 13.4.4 for a > 0: positive integrand, t = e^u.
[[nodiscard]] auto u_integral(double a, double b, double z) -> Result<UValue> {
    const auto g = [=](double u) -> double {
        const double t = std::exp(u);
        return a * u - z * t + (b - a - 1.0) * std::log1p(t);
    };
    const double scan_lo = -(60.0 / std::min(a, 1.0)) - std::max(0.0, std::log(z)) - 10.0;
    const double scan_hi = std::max(10.0, std::log(1.0 / z) + 12.0);
    const auto r = log_trapezoid(g, scan_lo, std::min(scan_hi, 700.0));
    if (!r) {
        return make_error<UValue>(r.error());
    }
    const double lg = std::lgamma(a);
    const double log_factor = r->log_scale - lg;
    const double err = 2e-16 * (4.0 + std::abs(log_factor) + std::abs(lg)) * r->sum;
    return UValue{r->sum, log_factor, err};
}

// Terminating polynomials, the integral for a >= 1, and recurrence in a below that.
[[nodiscard]] auto u_by_integral(double a, double b, double z) -> Result<UValue> {
    // Terminating cases: U(-n, b, z) = (-1)^n (b)_n M(-n, b, z), and Kummer's transformation.
    const double a2 = a - b + 1.0;
    if (is_nonpos_int(a) || is_nonpos_int(a2)) {
        const bool direct = is_nonpos_int(a);
        const double an = direct ? a : a2;
        const double bn = direct ? b : 2.0 - b;
        const double pref = direct ? 0.0 : (1.0 - b) * std::log(z);
        if (is_nonpos_int(bn)) {
            return make_error<UValue>(MathError::not_implemented);
        }
        const auto m = hyp1f1_series(Dd{an}, Dd{bn}, Dd{z});
        if (!m) {
            return make_error<UValue>(m.error());
        }
        const int n = static_cast<int>(-an);
        double poch = 1.0;
        int exponent = m->exponent;
        for (int k = 0; k < n; ++k) {
            int e = 0;
            poch = std::frexp(poch * -(bn + k), &e);
            exponent += e;
        }
        const double mantissa = poch * m->sum.hi;
        const double log_factor = pref + exponent * std::numbers::ln2;
        const double err = std::abs(mantissa) * (m->cancellation() + 4e-16 * (2.0 + n / 8.0));
        return UValue{mantissa, log_factor, err};
    }
    if (a >= 1.0) {
        return u_integral(a, b, z);
    }
    // Downward recurrence in a (DLMF 13.3.7), stable because U is minimal as a grows.
    const int n = static_cast<int>(std::ceil(1.0 - a));
    const double top = a + n;
    const auto first = u_integral(top, b, z);
    const auto second = u_integral(top + 1.0, b, z);
    if (!first) {
        return first;
    }
    if (!second) {
        return second;
    }
    const double log_factor = first->log_factor;
    const double rel = std::exp(second->log_factor - log_factor);
    double cur = first->mantissa;
    double cur_err = first->error;
    double up = second->mantissa * rel;
    double up_err = second->error * rel;
    for (int k = 0; k < n; ++k) {
        const double ak = a + (n - k);
        const double c1 = 2.0 * ak + z - b;
        const double c2 = ak * (ak - b + 1.0);
        const double down = c1 * cur - c2 * up;
        const double err = std::abs(c1) * cur_err + std::abs(c2) * up_err +
                           kEpsR * (std::abs(c1 * cur) + std::abs(c2 * up));
        up = cur;
        up_err = cur_err;
        cur = down;
        cur_err = err;
    }
    if (!std::isfinite(cur)) {
        return make_error<UValue>(MathError::overflow);
    }
    return UValue{cur, log_factor, cur_err};
}

[[nodiscard]] auto u_accurate(const UValue& u) -> bool {
    return u.mantissa != 0.0 && u.error <= 1e-12 * std::abs(u.mantissa);
}

// DLMF 13.7.3: x^{-a} sum (a)_k (a-b+1)_k / (k! (-x)^k), accepted only when its terms reach
// round-off before they start to grow.
[[nodiscard]] auto u_asymptotic(double a, double b, double x) -> std::optional<UValue> {
    double term = 1.0;
    double sum = 1.0;
    double peak = 1.0;
    for (int k = 0; k < 200; ++k) {
        const double next = -term * (a + k) * (a - b + 1.0 + k) / ((k + 1.0) * x);
        // Past the parameters the terms shrink until k is of order x.
        if (std::abs(next) > std::abs(term) && k > std::abs(a) + std::abs(b)) {
            return std::nullopt;
        }
        term = next;
        sum += term;
        peak = std::max(peak, std::abs(term));
        if (std::abs(term) <= 1e-17 * std::abs(sum)) {
            const double log_factor = -a * std::log(x);
            const double error = 2.0 * kEpsR * (peak * (2.0 + k / 4.0) +
                                                std::abs(sum) * (2.0 + std::abs(log_factor)));
            return UValue{sum, log_factor, error};
        }
    }
    return std::nullopt;
}

// Relative uncertainty of Gamma at an argument carrying one rounding error.
[[nodiscard]] auto gamma_uncertainty(double arg) -> double {
    const double near = std::abs(arg - std::nearbyint(arg));
    const double slope = arg < 0.5 && near > 0.0 ? 1.0 / near : 1.0;
    return kEpsR * (4.0 + std::abs(arg) * slope);
}

// DLMF 13.2.42 for non-integer b: Gamma(1-b)/Gamma(a-b+1) M(a,b,x)
//                               + Gamma(b-1)/Gamma(a) x^{1-b} M(a-b+1,2-b,x).
[[nodiscard]] auto u_connection(double a, double b, double x) -> std::optional<UValue> {
    if (b == std::floor(b)) {
        return std::nullopt;
    }
    const auto m1 = hyp1f1_series(Dd{a}, Dd{b}, Dd{x});
    const auto m2 = hyp1f1_series(two_sum(a, -b) + Dd{1.0}, two_sum(2.0, -b), Dd{x});
    if (!m1 || !m2) {
        return std::nullopt;
    }
    const double g1 = std::tgamma(1.0 - b) * rgamma_r(a - b + 1.0);
    const double g2 = std::tgamma(b - 1.0) * rgamma_r(a) * std::pow(x, 1.0 - b);
    const int exponent = std::max(m1->exponent, m2->exponent);
    const double t1 = g1 * std::ldexp(m1->sum.hi, m1->exponent - exponent);
    const double t2 = g2 * std::ldexp(m2->sum.hi, m2->exponent - exponent);
    const double r1 = gamma_uncertainty(1.0 - b) + gamma_uncertainty(a - b + 1.0) +
                      m1->cancellation();
    const double r2 = gamma_uncertainty(b - 1.0) + gamma_uncertainty(a) + 2.0 * kEpsR +
                      m2->cancellation();
    const UValue out{t1 + t2, exponent * std::numbers::ln2,
                     std::abs(t1) * r1 + std::abs(t2) * r2};
    if (!std::isfinite(out.mantissa) || !std::isfinite(out.error)) {
        return std::nullopt;
    }
    return out;
}

// U(a, b, z) by the first method whose error bound is acceptable.
// U(-n, b, z), a polynomial of degree n (DLMF 13.2.7), summed from its leading term z^n.
[[nodiscard]] auto u_polynomial(double n, double b, double z) -> std::optional<UValue> {
    Dd term{1.0};
    Dd sum{1.0};
    double peak = 1.0;
    for (double s = n; s >= 1.0; s -= 1.0) {
        term = -(term * Dd{s} * two_sum(b, s - 1.0)) / (Dd{n - s + 1.0} * Dd{z});
        sum = sum + term;
        peak = std::max(peak, std::abs(term.hi));
    }
    if (!std::isfinite(peak) || peak * kDdUnit > 1e-14 * std::abs(sum.hi)) {
        return std::nullopt;
    }
    const double power = n * std::log(z);
    return UValue{.mantissa = sum.hi,
                  .log_factor = power,
                  .error = 2.0 * kEpsR * (1.0 + std::abs(power)) * std::abs(sum.hi)};
}

[[nodiscard]] auto u_value(double a, double b, double z) -> Result<UValue> {
    if (!(std::abs(a) <= 100.0 && std::abs(b) <= 100.0 && z >= 1e-8 && z <= 1e8)) {
        return make_error<UValue>(MathError::not_implemented);
    }
    if (is_nonpos_int(a)) {
        if (const auto u = u_polynomial(-a, b, z); u && u_accurate(*u)) {
            return *u;
        }
    } else if (is_nonpos_int(a - b + 1.0)) {
        if (auto u = u_polynomial(b - a - 1.0, 2.0 - b, z); u && u_accurate(*u)) {
            u->log_factor += (1.0 - b) * std::log(z);
            return *u;
        }
    }
    // Kummer: U(a,b,z) = z^{1-b} U(a-b+1, 2-b, z); use the side with the larger first parameter
    // (a terminating side is kept as it is).
    double shift = 0.0;
    if (b < 1.0 && !is_nonpos_int(a)) {
        shift = (1.0 - b) * std::log(z);
        a = a - b + 1.0;
        b = 2.0 - b;
    }
    const auto shifted = [shift](UValue u) {
        u.log_factor += shift;
        u.error += 2.0 * kEpsR * std::abs(shift) * std::abs(u.mantissa);
        return u;
    };
    if (!is_nonpos_int(a) && !is_nonpos_int(a - b + 1.0)) {
        if (const auto u = u_asymptotic(a, b, z); u && u_accurate(*u)) {
            return shifted(*u);
        }
        if (z <= 40.0 && a < 1.0) {
            if (const auto u = u_connection(a, b, z); u && u_accurate(*u)) {
                return shifted(*u);
            }
        }
    }
    const auto u = u_by_integral(a, b, z);
    if (!u) {
        return u;
    }
    if (!u_accurate(*u)) {
        return make_error<UValue>(MathError::not_implemented);
    }
    return shifted(*u);
}

// Tricomi's U(a, b, x) for x > 0, |a|, |b| <= 100, 1e-8 <= x <= 1e8; not_implemented when no
// method reaches a relative error near 1e-12 (typically next to a zero in x for a < 0).
[[nodiscard]] auto kummer_u(double a, double b, double x) -> Result<double> {
    if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(x) || x <= 0.0) {
        return fail(MathError::domain_error);
    }
    const auto u = u_value(a, b, x);
    if (!u) {
        return fail(u.error());
    }
    return assemble(u->mantissa, 0, u->log_factor);
}

// e^{-x^2/4} [c1 M(a/2+1/4, 1/2, x^2/2) + c2 x M(a/2+3/4, 3/2, x^2/2)], refused when the two
// parts cancel too far.
[[nodiscard]] auto even_odd(double a, double x, double c1, double c2) -> Result<double> {
    const double half_sq = 0.5 * x * x;
    const Dd z = two_sum(half_sq, std::fma(0.5 * x, x, -half_sq));
    const auto m1 = hyp1f1_series(two_sum(0.5 * a, 0.25), Dd{0.5}, z);
    const auto m2 = hyp1f1_series(two_sum(0.5 * a, 0.75), Dd{1.5}, z);
    if (!m1) {
        return fail(m1.error());
    }
    if (!m2) {
        return fail(m2.error());
    }
    const int exponent = std::max(m1->exponent, m2->exponent);
    const double t1 = c1 * std::ldexp(m1->sum.hi, m1->exponent - exponent);
    const double t2 = c2 * x * std::ldexp(m2->sum.hi, m2->exponent - exponent);
    const double total = t1 + t2;
    // Each part carries the double-precision gamma factors plus its series cancellation.
    const double error = std::abs(t1) * (4e-16 + m1->cancellation()) +
                         std::abs(t2) * (4e-16 + m2->cancellation());
    if (!(error <= 1e-12 * std::abs(total))) {
        return refuse();
    }
    return assemble(total, exponent, -0.5 * half_sq);
}

// ---------------------------------------------------------------------------
// Lerch and polylogarithm-type sums
// ---------------------------------------------------------------------------

// Direct sum of z^n (n+a)^{-s} (z = 1 only for large s), refusing cancelling cases.
[[nodiscard]] auto lerch_direct(double z, double s, double a) -> Result<double> {
    double sum = 0.0;
    double comp = 0.0;
    double peak = 0.0;
    const double az = std::abs(z);
    for (long n = 0; n < 5'000'000; ++n) {
        const double nd = static_cast<double>(n);
        const double term = std::pow(z, nd) * std::pow(nd + a, -s);
        if (!std::isfinite(term)) {
            return fail(MathError::overflow);
        }
        const double y = term - comp;
        const double t = sum + y;
        comp = (t - sum) - y;
        sum = t;
        peak = std::max(peak, std::abs(term));
        double tail = std::numeric_limits<double>::infinity();
        const double rho = s >= 0.0 ? az : az * std::pow((nd + 1.0 + a) / (nd + a), -s);
        if (rho < 1.0) {
            tail = std::abs(term) * rho / (1.0 - rho);
        } else if (az == 1.0 && s > 1.0) {
            tail = std::abs(term) * (nd + a) / (s - 1.0);
        }
        if (tail <= 1e-17 * std::abs(sum)) {
            if (z < 0.0 && peak * 8.0 * kEpsR > 1e-12 * std::abs(sum)) {
                return refuse();
            }
            return finish_nonzero(sum);
        }
    }
    return fail(MathError::not_converged);
}

// (1/Gamma(s)) int_0^inf t^{s-1} e^{-a t} / (1 - e^{x - t}) dt, x = ln z < 0, s > 0.
[[nodiscard]] auto lerch_integral(double x, double s, double a) -> Result<double> {
    const auto g = [=](double u) -> double {
        const double t = std::exp(u);
        return s * u - a * t - std::log(-std::expm1(x - t));
    };
    const double scan_lo = -(60.0 / std::min(s, 1.0)) + std::min(0.0, std::log(-x));
    const double scan_hi = std::min(700.0, std::max(10.0, std::log((s + 1.0) / a) + 12.0));
    const auto r = log_trapezoid(g, scan_lo, scan_hi);
    if (!r) {
        return fail(r.error());
    }
    return assemble(r->sum, 0, r->log_scale - std::lgamma(s));
}

// Dirichlet eta at s > 0.
[[nodiscard]] auto eta_value(double s) -> double {
    return alternating_sum([s](int k) { return std::pow(k + 1.0, -s); }, 30);
}

// ---------------------------------------------------------------------------
// Jacobi elliptic functions by descending Landen (every step is a sum of positive terms).
// ---------------------------------------------------------------------------

struct Jacobi {
    double sn;
    double cn;
    double dn;
    double v;  // the reduced circular argument
};

[[nodiscard]] auto jacobi_landen(double u, double m) -> Jacobi {
    struct Level {
        double k;
        double complement;  // 1 - k
    };
    std::vector<Level> levels;
    double mc = 1.0 - m;
    double msq = m;
    double v = u;
    for (int i = 0; i < 40 && msq > 1e-9; ++i) {
        const double kc = std::sqrt(mc);
        const double k = (1.0 - mc) > 0.5 ? (1.0 - kc) / (1.0 + kc)
                                          : msq / ((1.0 + kc) * (1.0 + kc));
        const double complement = 2.0 * kc / (1.0 + kc);
        levels.push_back({k, complement});
        v /= 1.0 + k;
        msq = k * k;
        mc = complement * (1.0 + k);
    }
    // Base step with the first-order correction in the residual parameter (A&S 16.13).
    const double s0 = std::sin(v);
    const double c0 = std::cos(v);
    const double corr = 0.25 * msq * (v - s0 * c0);
    double sn = s0 - corr * c0;
    double cn = c0 + corr * s0;
    double dn = 1.0 - 0.5 * msq * s0 * s0;
    for (const Level& level : std::views::reverse(levels)) {
        const double den = 1.0 + level.k * sn * sn;
        const double next_sn = (1.0 + level.k) * sn / den;
        const double next_cn = cn * dn / den;
        const double next_dn = (level.complement + level.k * cn * cn) / den;
        sn = next_sn;
        cn = next_cn;
        dn = next_dn;
    }
    return {sn, cn, dn, v};
}

// ---------------------------------------------------------------------------
// Incomplete gamma / beta and their inverses
// ---------------------------------------------------------------------------

// Stirling error ln Gamma(a) - [(a - 1/2) ln a - a + ln sqrt(2 pi)], a >= 10.
[[nodiscard]] auto stirling_error(double a) -> double {
    const double w = 1.0 / (a * a);
    return (1.0 / 12.0 -
            w * (1.0 / 360.0 -
                 w * (1.0 / 1260.0 -
                      w * (1.0 / 1680.0 -
                           w * (1.0 / 1188.0 - w * (691.0 / 360360.0 - w / 156.0)))))) /
           a;
}

}  // namespace

auto log_gamma_correction(double a) -> double {
    if (!(a > 0.0)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (a < 15.0) {
        return std::lgamma(a) - (a - 0.5) * std::log(a) + a - 0.5 * std::log(2.0 * std::numbers::pi);
    }
    return stirling_error(a);
}

auto deviance_term(double y, double mu, double d) -> double {
    if (y == 0.0) {
        return mu;
    }
    if (std::abs(d) >= 0.1 * (y + mu)) {
        return y * (std::log(y) - std::log(mu)) - d;
    }
    // With v = d / (y + mu), log(y / mu) = 2 (v + v^3 / 3 + v^5 / 5 + ...).
    const double v = d / (y + mu);
    double sum = d * v;
    double power = 2.0 * y * v;
    for (int j = 3; j < 40; j += 2) {
        power *= v * v;
        sum += power / j;
    }
    return sum;
}

namespace {

// log1p(d) - d
[[nodiscard]] auto log1pmx(double d) -> double {
    if (std::abs(d) > 0.4) {
        return std::log1p(d) - d;
    }
    const double r = d / (d + 2.0);
    const double r2 = r * r;
    double term = r * r2;
    double sum = 0.0;
    for (int k = 3; k < 60; k += 2) {
        sum += term / k;
        term *= r2;
    }
    return 2.0 * sum - r * d;
}

// x^a e^{-x} / Gamma(a+1)
[[nodiscard]] auto gamma_prefactor(double a, double x) -> double {
    if (a < 10.0) {
        if (x < 600.0) {
            return std::pow(x, a) * std::exp(-x) / std::tgamma(a + 1.0);
        }
        return std::exp(a * std::log(x) - x - std::lgamma(a + 1.0));
    }
    const double d = (x - a) / a;
    const double expo = d > -0.5 ? a * log1pmx(d) : a * std::log(x / a) - (x - a);
    return std::exp(expo - stirling_error(a)) / std::sqrt(2.0 * kPiR * a);
}

using Tails = TailPair;

// ln Gamma(1 + a) relative to a, where 1 + a has lost digits of a.
[[nodiscard]] auto lgamma_one_plus(double a) -> double {
    if (a > 0.03) {
        return std::lgamma(1.0 + a);
    }
    // -gamma a + sum zeta(k) (-a)^k / k
    constexpr std::array<double, 10> zeta{1.6449340668482264365, 1.2020569031595942854,
                                          1.0823232337111381915, 1.0369277551433699263,
                                          1.0173430619844491397, 1.0083492773819228268,
                                          1.0040773561979443394, 1.0020083928260822144,
                                          1.0009945751278180853, 1.0004941886041194646};
    double sum = -std::numbers::egamma * a;
    double power = -a;
    double k = 1.0;
    for (const double z : zeta) {
        k += 1.0;
        power *= -a;
        sum += z * power / k;
    }
    return sum;
}

// N. M. Temme's uniform expansion, DLMF 8.12.3 and 8.12.4, for a large a and x within a few
// percent of it, where the series and the fraction need sqrt(a) terms.
[[nodiscard]] auto gamma_tails_near_mean(double a, double x) -> Tails {
    constexpr std::array<double, 9> c0{
        -0.33333333333333333333, 0.083333333333333333333, -0.014814814814814814815,
        0.0011574074074074074074, 0.00035273368606701940035, -0.0001787551440329218107,
        0.000039192631785224377817, -2.1854485106799921615e-6, -1.8540622107151599607e-6};
    constexpr std::array<double, 5> c1{-0.0018518518518518518519, -0.0034722222222222222222,
                                       0.0026455026455026455026, -0.00099022633744855967078,
                                       0.00020576131687242798354};
    constexpr double c2 = 0.0041335978835978835979;
    const double mu = (x - a) / a;
    const double half_square = -log1pmx(mu);  // eta^2 / 2
    const double eta = std::copysign(std::sqrt(2.0 * half_square), mu);
    const auto polynomial = [eta](std::span<const double> c) {
        double sum = 0.0;
        for (const double v : std::views::reverse(c)) {
            sum = sum * eta + v;
        }
        return sum;
    };
    const double rest = std::exp(-a * half_square) / std::sqrt(2.0 * kPiR * a) *
                        (polynomial(c0) + (polynomial(c1) + c2 / a) / a);
    const double z = std::copysign(std::sqrt(a * half_square), mu);
    return {0.5 * std::erfc(-z) - rest, 0.5 * std::erfc(z) + rest};
}

[[nodiscard]] auto gamma_tails(double a, double x) -> Result<Tails> {
    constexpr int kBudget = 2'000'000;
    if (x == 0.0) {
        return Tails{0.0, 1.0};
    }
    if (a > 1e5 && std::abs(x - a) < 0.02 * a) {
        return gamma_tails_near_mean(a, x);
    }
    const double pref = gamma_prefactor(a, x);
    if (x < a + 1.0) {
        double ap = a;
        double del = 1.0;
        double sum = 1.0;
        for (int k = 0; k < kBudget; ++k) {
            ap += 1.0;
            del *= x / ap;
            sum += del;
            if (del <= 1e-17 * sum) {
                const double p = pref * sum;
                double q = 1.0 - p;
                if (a < 1.0 && x < 2.0) {
                    // Q = 1 - x^a/Gamma(a+1) - x^a/Gamma(a) sum (-x)^k/((a+k) k!)
                    double fact = 1.0;
                    double alt = 0.0;
                    for (int n = 1; n < 60; ++n) {
                        fact *= -x / n;
                        alt += fact / (a + n);
                    }
                    const double lead = a * std::log(x) - lgamma_one_plus(a);
                    q = -std::expm1(lead) - std::pow(x, a) / std::tgamma(a) * alt;
                }
                return Tails{p, q};
            }
        }
        return make_error<Tails>(MathError::not_converged);
    }
    constexpr double kTiny = 1e-300;
    double b = x + 1.0 - a;
    double c = 1.0 / kTiny;
    double d = 1.0 / b;
    double h = d;
    for (int i = 1; i < kBudget; ++i) {
        const double an = -static_cast<double>(i) * (static_cast<double>(i) - a);
        b += 2.0;
        d = an * d + b;
        if (std::abs(d) < kTiny) {
            d = kTiny;
        }
        c = b + an / c;
        if (std::abs(c) < kTiny) {
            c = kTiny;
        }
        d = 1.0 / d;
        const double del = d * c;
        h *= del;
        if (std::abs(del - 1.0) <= 4e-16) {
            const double q = pref * a * h;
            return Tails{1.0 - q, q};
        }
    }
    return make_error<Tails>(MathError::not_converged);
}

// x^a y^b / B(a, b) with y = 1 - x supplied by the caller.
[[nodiscard]] auto beta_prefactor(double a, double b, double x, double y) -> double {
    const double s = a + b;
    if (a >= 10.0 && b >= 10.0) {
        const double d = (x * b - y * a) / a;
        const double e = (y * a - x * b) / b;
        const double first = d > -0.5 ? a * log1pmx(d) : a * (std::log(x * s / a) - d);
        const double second = e > -0.5 ? b * log1pmx(e) : b * (std::log(y * s / b) - e);
        const double corr = stirling_error(s) - stirling_error(a) - stirling_error(b);
        return std::exp(first + second + corr) * std::sqrt(a / s * b / (2.0 * kPiR));
    }
    const double small = std::min(a, b);
    const double large = std::max(a, b);
    if (large < 10.0) {
        // gamma(v) = gamma(v + 1) / v, which is finite for the smallest v.
        return std::pow(x, a) * std::pow(y, b) * (a / s) * b * std::tgamma(s + 1.0) /
               (std::tgamma(a + 1.0) * std::tgamma(b + 1.0));
    }
    // ln Gamma(large + small) - ln Gamma(large) without cancellation.
    const double ratio = small * std::log(s) + (large - 0.5) * std::log1p(small / large) - small +
                         stirling_error(s) - stirling_error(large);
    const double log_x = x < 0.5 ? std::log(x) : std::log1p(-y);
    const double log_y = y < 0.5 ? std::log(y) : std::log1p(-x);
    return std::exp(a * log_x + b * log_y + ratio - std::lgamma(small));
}

// Continued fraction of DLMF 8.17.22 (modified Lentz).
[[nodiscard]] auto beta_fraction(double a, double b, double x) -> Result<double> {
    constexpr double kTiny = 1e-300;
    const auto guard = [](double v) { return std::abs(v) < kTiny ? kTiny : v; };
    const double s = a + b;
    double c = 1.0;
    double d = 1.0 / guard(1.0 - s * x / (a + 1.0));
    double h = d;
    for (int m = 1; m < 10'000'000; ++m) {
        const double m2 = 2.0 * m;
        double num = m * (b - m) * x / ((a - 1.0 + m2) * (a + m2));
        d = 1.0 / guard(1.0 + num * d);
        c = guard(1.0 + num / c);
        h *= d * c;
        num = -(a + m) * (s + m) * x / ((a + m2) * (a + 1.0 + m2));
        d = 1.0 / guard(1.0 + num * d);
        c = guard(1.0 + num / c);
        const double del = d * c;
        h *= del;
        if (!std::isfinite(h)) {
            break;  // products of parameters above 1e100
        }
        if (std::abs(del - 1.0) <= 4e-16) {
            return h;
        }
    }
    return fail(MathError::not_converged);
}

// I_x(a, b) for an a far above b, away from x = 1: there the fraction is lost in 1 - x. With
// x = e^-xi, and T = a + (b - 1) / 2,
//     B(a, b) I_x(a, b) = int_xi^inf e^(-T t) t^(b-1) (sinh(t/2) / (t/2))^(b-1) dt,
// and the power series of the last factor gives incomplete gamma functions. Empty when the terms
// do not fall fast enough.
[[nodiscard]] auto beta_lower_large_a(double a, double b, double x, double y)
    -> std::optional<double> {
    constexpr std::size_t kTerms = 80;
    const double xi = y < 0.5 ? -std::log1p(-y) : -std::log(x);
    const double centre = a + 0.5 * (b - 1.0);
    const double u = centre * xi;
    const auto base = gamma_tails(b, u);
    if (!base) {
        return std::nullopt;
    }
    // Gamma(a + b) / (Gamma(a) T^b)
    const double shift = 0.5 * (b + 1.0);  // a + b - T
    const double front = std::exp(a * log1pmx(b / a) - 0.5 * std::log1p(b / a) +
                                  b * std::log1p(shift / centre) + stirling_error(a + b) -
                                  stirling_error(a));
    // The coefficients of (sinh(t/2) / (t/2))^(b-1) in t^2, by Miller's recurrence.
    std::array<double, kTerms> g{1.0};
    std::array<double, kTerms> h{1.0};
    double tail = base->upper;                // Gamma(b + 2n, u) / (Gamma(b) T^2n)
    double edge = gamma_prefactor(b, u) * b;  // u^(b+2n) e^-u / (Gamma(b) T^2n)
    double sum = tail;
    bool settled = false;
    double coefficient = 1.0;
    for (std::size_t n = 1; n < kTerms; ++n) {
        const double dn = static_cast<double>(n);
        coefficient /= 8.0 * dn * (2.0 * dn + 1.0);
        g[n] = coefficient;
        double c = 0.0;
        for (std::size_t k = 1; k <= n; ++k) {
            const double dk = static_cast<double>(k);
            const std::size_t left = n - k;
            c += ((b - 1.0) * dk - static_cast<double>(left)) * g[k] * h[left];
        }
        h[n] = c / dn;
        const double order = b + 2.0 * dn - 2.0;
        tail = ((order + 1.0) * (order * tail + edge) + edge * u) / (centre * centre);
        edge *= u / centre * (u / centre);
        const double term = h[n] * tail;
        sum += term;
        // One coefficient can be 0, as the second is for b = 1.4.
        const bool negligible = std::abs(term) <= 1e-17 * sum;
        const bool done = negligible && settled;
        settled = negligible;
        if (done) {
            const double value = front * sum;
            return std::isfinite(value) ? std::optional{value} : std::nullopt;
        }
    }
    return std::nullopt;
}

// (I_x(a,b), 1 - I_x(a,b)) with y = 1 - x.
[[nodiscard]] auto beta_tails(double a, double b, double x, double y) -> Result<Tails> {
    if (x == 0.0 || y == 0.0) {
        return x == 0.0 ? Tails{0.0, 1.0} : Tails{1.0, 0.0};
    }
    // Down to one deviation below the mean, so that the tail computed directly is not the large one.
    const auto far_enough = [s = a + b](double v, double mean) {
        return v * s >= std::max(mean - std::sqrt(mean), 2.0);
    };
    if (a > 20.0 * std::max(b, 1.0) && far_enough(y, b)) {
        if (const auto lower = beta_lower_large_a(a, b, x, y); lower) {
            return Tails{*lower, 1.0 - *lower};
        }
    }
    if (b > 20.0 * std::max(a, 1.0) && far_enough(x, a)) {
        if (const auto upper = beta_lower_large_a(b, a, y, x); upper) {
            return Tails{1.0 - *upper, *upper};
        }
    }
    const double pref = beta_prefactor(a, b, x, y);
    if (!std::isfinite(pref)) {
        return make_error<Tails>(MathError::not_converged);
    }
    // With one parameter much larger than the other, keep the fraction on the side of the tiny
    // argument a little past the usual switch: forming 1 - x there would cost b * eps.
    bool direct = x <= (a + 1.0) / (a + b + 2.0);
    if (b > 100.0 && a < 10.0 && x * b < 6.0) {
        direct = true;
    } else if (a > 100.0 && b < 10.0 && y * a < 6.0) {
        direct = false;
    }
    if (direct) {
        const auto h = beta_fraction(a, b, x);
        if (!h) {
            return make_error<Tails>(h.error());
        }
        const double lower = pref * *h / a;
        return Tails{lower, 1.0 - lower};
    }
    const auto h = beta_fraction(b, a, y);
    if (!h) {
        return make_error<Tails>(h.error());
    }
    const double upper = pref * *h / b;
    return Tails{1.0 - upper, upper};
}

struct LogSlope {
    double log_f;
    double slope;
};

// Solve ln F(e^t) = log_target by Newton's method inside a bisection bracket. eval(t) returns
// (ln F, d ln F / dt); sign is +1 when F increases with t.
template <typename F>
[[nodiscard]] auto solve_log(const F& eval, double log_target, double sign, double t, double lo,
                             double hi) -> Result<double> {
    for (int it = 0; it < 300; ++it) {
        const Result<LogSlope> value = eval(t);
        if (!value) {
            return fail(value.error());
        }
        const double residual = sign * (value->log_f - log_target);
        if (residual > 0.0) {
            hi = std::min(hi, t);
        } else if (residual < 0.0) {
            lo = std::max(lo, t);
        } else {
            return t;
        }
        double next = t - (value->log_f - log_target) / value->slope;
        const double tol = 2.0 * kEpsR * std::max(1.0, std::abs(t));
        if (std::abs(next - t) <= tol) {
            return next;
        }
        if (!(next > lo && next < hi)) {
            next = 0.5 * (lo + hi);
        }
        if (hi - lo <= tol) {
            return next;
        }
        t = next;
    }
    return fail(MathError::not_converged);
}

constexpr double kLogTiny = -708.0;

// Root x of P(a, x) = p, given p and q = 1 - p.
[[nodiscard]] auto gamma_quantile(double a, double p, double q) -> Result<double> {
    if (!(a >= 1e-3 && a <= 1e7)) {
        return refuse();
    }
    const bool use_lower = p <= q;
    const double target = use_lower ? p : q;
    const auto eval = [=](double t) -> Result<LogSlope> {
        const double x = std::exp(t);
        const auto tails = gamma_tails(a, x);
        if (!tails) {
            return make_error<LogSlope>(tails.error());
        }
        const double f = use_lower ? tails->lower : tails->upper;
        if (!(f > 0.0)) {
            // Underflow: push the iterate back towards the bulk through the bracket.
            return LogSlope{-1e300, use_lower ? 1.0 : -1.0};
        }
        const double density = gamma_prefactor(a, x) * a;  // x * pdf
        return LogSlope{std::log(f), (use_lower ? density : -density) / f};
    };
    // Initial estimate: Wilson-Hilferty, or the leading small-x term.
    const double z = std::sqrt(-2.0 * std::log(target));
    const double zz = z - (2.515517 + 0.802853 * z) / (1.0 + 1.432788 * z);
    const double dev = use_lower ? -zz : zz;
    const double cube = 1.0 - 1.0 / (9.0 * a) + dev / (3.0 * std::sqrt(a));
    const double hi = std::log(4.0 * a + 4000.0);
    double t = cube > 0.1 ? std::log(a * cube * cube * cube)
                          : (std::log(p) + std::lgamma(a + 1.0)) / a;
    t = std::clamp(t, kLogTiny, hi - 1.0);
    const auto root = solve_log(eval, std::log(target), use_lower ? 1.0 : -1.0, t, kLogTiny, hi);
    if (!root) {
        return root;
    }
    if (*root <= kLogTiny + 1.0) {
        return refuse();  // the quantile underflows
    }
    return finish_nonzero(std::exp(*root));
}

struct BetaRoot {
    double x;
    double y;  // 1 - x
};

// Root x of I_x(a, b) = p, given p and q = 1 - p; both x and 1 - x to full relative accuracy.
[[nodiscard]] auto beta_quantile(double a, double b, double p, double q) -> Result<BetaRoot> {
    if (!(a >= 1e-3 && b >= 1e-3 && a <= 1e6 && b <= 1e6)) {
        return make_error<BetaRoot>(MathError::not_implemented);
    }
    const auto half = beta_tails(a, b, 0.5, 0.5);
    if (!half) {
        return make_error<BetaRoot>(half.error());
    }
    // Solve for whichever of x, 1 - x is at most one half.
    const bool mirrored = p > half->lower;
    const double al = mirrored ? b : a;
    const double be = mirrored ? a : b;
    const double lower = mirrored ? q : p;
    const double upper = mirrored ? p : q;
    const bool use_lower = lower <= upper;
    const double target = use_lower ? lower : upper;
    const auto eval = [=](double t) -> Result<LogSlope> {
        const double x = std::exp(t);
        const auto tails = beta_tails(al, be, x, 1.0 - x);
        if (!tails) {
            return make_error<LogSlope>(tails.error());
        }
        const double f = use_lower ? tails->lower : tails->upper;
        if (!(f > 0.0)) {
            return LogSlope{-1e300, use_lower ? 1.0 : -1.0};
        }
        const double density = beta_prefactor(al, be, x, 1.0 - x) / (1.0 - x);  // x * pdf
        return LogSlope{std::log(f), (use_lower ? density : -density) / f};
    };
    const double hi = -std::numbers::ln2 + 1e-12;
    const double lead = (std::log(lower) + std::log(al) + std::lgamma(al) + std::lgamma(be) -
                         std::lgamma(al + be)) /
                        al;
    const double guess = std::min(lead, std::log(al / (al + be)));
    const double t = std::clamp(guess, kLogTiny, -0.7);
    const auto root = solve_log(eval, std::log(target), use_lower ? 1.0 : -1.0, t, kLogTiny, hi);
    if (!root) {
        return make_error<BetaRoot>(root.error());
    }
    if (*root <= kLogTiny + 1.0) {
        return make_error<BetaRoot>(MathError::not_implemented);
    }
    const double w = std::exp(*root);
    return mirrored ? BetaRoot{1.0 - w, w} : BetaRoot{w, 1.0 - w};
}

[[nodiscard]] auto bad_probability(double p) -> bool {
    return !std::isfinite(p) || p < 0.0 || p > 1.0;
}

// ---------------------------------------------------------------------------
// Anger and Weber
// ---------------------------------------------------------------------------

// DLMF 11.10.8: S1 = sum (-1)^k (x/2)^{2k} / (Gamma(k+1+nu/2) Gamma(k+1-nu/2)), and S2 with
// odd powers and 3/2 in place of 1. half_shift is 1 or 3/2; lead multiplies the whole series.
struct AngerSeries {
    double value;
    double error;
};

[[nodiscard]] auto anger_series(double nu, double x, double half_shift, double lead)
    -> AngerSeries {
    const double h = 0.5 * nu;
    // Skip leading terms that vanish at a reciprocal-gamma pole.
    int first = 0;
    while (is_nonpos_int(first + half_shift - h) || is_nonpos_int(first + half_shift + h)) {
        ++first;
    }
    const Dd half{0.5 * x};
    const Dd q = half * half;
    double pref = lead * rgamma_r(first + half_shift + h) * rgamma_r(first + half_shift - h);
    for (int k = 0; k < first; ++k) {
        pref *= -(0.25 * x * x);
    }
    Dd term{1.0};
    Dd sum{1.0};
    double peak = 1.0;
    for (int k = first; k < first + 400; ++k) {
        const Dd d1 = two_sum(k + half_shift, h);
        const Dd d2 = two_sum(k + half_shift, -h);
        term = -(term * q / (d1 * d2));
        sum = sum + term;
        peak = std::max(peak, std::abs(term.hi));
        if (static_cast<double>(k) > std::abs(x) + std::abs(h) && std::abs(term.hi) < 1e-34) {
            break;
        }
    }
    const double value = pref * sum.hi;
    return {value, std::abs(value) * 1.5e-15 + std::abs(pref) * peak * 1e-30};
}

[[nodiscard]] auto anger_weber(double nu, double x, bool weber) -> Result<double> {
    if (!std::isfinite(nu) || !std::isfinite(x)) {
        return fail(MathError::domain_error);
    }
    if (std::abs(x) <= kBesselSwitch && std::abs(nu) <= 60.0) {
        const AngerSeries s1 = anger_series(nu, x, 1.0, 1.0);
        const AngerSeries s2 = anger_series(nu, x, 1.5, 0.5 * x);
        const double c = cospi_r(0.5 * nu);
        const double s = sinpi_r(0.5 * nu);
        const double f1 = weber ? s : c;
        const double f2 = weber ? -c : s;
        const double value = f1 * s1.value + f2 * s2.value;
        const double error = std::abs(f1) * s1.error + std::abs(f2) * s2.error;
        if (value == 0.0 && error == 0.0) {
            return 0.0;  // exact zero, e.g. E_0(0)
        }
        if (error <= 3e-12 * std::abs(value)) {
            return finish(value);
        }
        return refuse();
    }
    const double scale = std::abs(nu) + std::abs(x);
    if (scale > 2000.0) {
        return refuse();
    }
    const auto f = [=](double t) {
        const double phase = nu * t - x * std::sin(t);
        return weber ? std::sin(phase) : std::cos(phase);
    };
    const int panels = static_cast<int>(scale / 6.0) + 4;
    const double value = gauss_panels(f, 0.0, kPiR, panels) / kPiR;
    // The quadrature error is absolute; refuse values too small to be relatively accurate.
    if (std::abs(value) < 1e-3 * std::max(1.0, scale / 100.0)) {
        return refuse();
    }
    return finish(value);
}

// ---------------------------------------------------------------------------
// pFq on the unit circle of convergence (p = q + 1, x = +-1)
// ---------------------------------------------------------------------------

[[nodiscard]] auto pfq_boundary(std::span<const Dd> num, std::span<const Dd> den, double x,
                                double excess) -> Result<double> {
    double largest = 2.0;
    for (const Dd& v : num) {
        largest = std::max(largest, std::abs(v.hi));
    }
    for (const Dd& v : den) {
        largest = std::max(largest, std::abs(v.hi));
    }
    if (largest > 30.0) {
        return refuse();
    }
    const auto advance = [&](Dd term, long k) {
        const Dd kd{static_cast<double>(k)};
        Dd top{x};
        for (const Dd& v : num) {
            top = top * (v + kd);
        }
        Dd bottom = kd + Dd{1.0};
        for (const Dd& v : den) {
            bottom = bottom * (v + kd);
        }
        return term * (top / bottom);
    };
    if (x < 0.0) {
        // Direct head, then accelerate the alternating tail; two settings must agree.
        const auto run = [&](long head, int order) {
            Dd term{1.0};
            Dd sum{0.0};
            for (long k = 0; k < head; ++k) {
                sum = sum + term;
                term = advance(term, k);
            }
            long k = head;
            const double rest = alternating_sum(
                [&](int i) {
                    const double value = (i % 2) == 0 ? term.hi : -term.hi;
                    term = advance(term, k++);
                    return value;
                },
                order);
            return sum.hi + rest;
        };
        const long head = 2 * static_cast<long>(largest) + 20;
        const double first = run(head, 30);
        const double second = run(head + 12, 36);
        if (!(std::abs(first - second) <= 1e-13 * std::abs(second))) {
            return refuse();
        }
        return finish(second);
    }
    // x == 1: partial sums S(N) = S - sum_j c_j N^{-excess-j}; Richardson extrapolation.
    if (excess < 0.05) {
        return refuse();
    }
    constexpr int kLevels = 12;
    const long start = 4 * static_cast<long>(largest) + 16;
    Dd term{1.0};
    Dd sum{0.0};
    long k = 0;
    std::vector<Dd> row;
    double estimate = 0.0;
    for (int level = 0; level < kLevels; ++level) {
        const long stop = start << level;
        for (; k < stop; ++k) {
            sum = sum + term;
            term = advance(term, k);
        }
        Dd current = sum;
        double order = excess;
        for (Dd& entry : row) {
            const Dd factor{std::pow(2.0, order)};
            const Dd next = (factor * current - entry) / (factor - Dd{1.0});
            entry = current;
            current = next;
            order += 1.0;
        }
        row.push_back(current);
        const double previous = estimate;
        estimate = current.hi;
        if (level >= 4 && std::abs(estimate - previous) <= 2e-14 * std::abs(estimate)) {
            return finish(estimate);
        }
    }
    return fail(MathError::not_converged);
}

}  // namespace

// ===========================================================================
// Legendre Q
// ===========================================================================

auto legendre_q(int l, double x) -> Result<double> {
    if (l < 0 || !std::isfinite(x) || x <= -1.0 || std::abs(x) == 1.0) {
        return fail(MathError::domain_error);
    }
    if (l > 100000) {
        return refuse();
    }
    if (x < 1.0) {
        const double q0 = std::atanh(x);
        return l == 0 ? finish(q0) : finish(legendre_q_upward(l, x, q0).cur);
    }
    const double q0 = 0.5 * std::log1p(2.0 / (x - 1.0));
    if (l == 0) {
        return finish_nonzero(q0);
    }
    if (x > 1e150) {
        return refuse();
    }
    // Q_l is the recessive solution for x > 1. Upward recurrence only while the dominant
    // solution has grown by less than e^2 relative to it; otherwise Miller.
    const double growth = std::log(x + std::sqrt((x - 1.0) * (x + 1.0)));
    if (2.0 * l * growth < 2.0 && x < 1.5) {
        return finish_nonzero(legendre_q_upward(l, x, q0).cur);
    }
    const int top = l + static_cast<int>(std::ceil(22.0 / growth)) + 5;
    // ratio = Q_n / Q_{n-1}
    double ratio = 0.0;
    double mantissa = 1.0;
    int exponent = 0;
    for (int n = top; n >= 1; --n) {
        ratio = n / ((2.0 * n + 1.0) * x - (n + 1.0) * ratio);
        if (n <= l) {
            int e = 0;
            mantissa = std::frexp(mantissa * ratio, &e);
            exponent += e;
        }
    }
    return finish_nonzero(std::ldexp(mantissa * q0, exponent));
}

auto assoc_legendre_q(int l, int m, double x) -> Result<double> {
    if (l < 0 || m < 0 || !std::isfinite(x) || std::abs(x) >= 1.0) {
        return fail(MathError::domain_error);
    }
    if (l > 100000 || m > 1000) {
        return refuse();
    }
    // Upward recurrence in m is stable for x >= 0; reflect with parity (-1)^{l+m+1}.
    const double ax = std::abs(x);
    const double parity = (x < 0.0 && ((l + m) % 2) == 0) ? -1.0 : 1.0;
    const double q0 = std::atanh(ax);
    const QPair q = l == 0 ? QPair{0.0, q0} : legendre_q_upward(l, ax, q0);
    if (m == 0) {
        return finish(parity * q.cur);
    }
    const double s = std::sqrt((1.0 - ax) * (1.0 + ax));
    double prev = q.cur;
    double cur = l == 0 ? -1.0 / s : -l * (q.prev - ax * q.cur) / s;
    for (int mu = 0; mu + 2 <= m; ++mu) {
        const double next = -2.0 * (mu + 1.0) * ax / s * cur -
                            static_cast<double>(l - mu) * static_cast<double>(l + mu + 1) * prev;
        prev = cur;
        cur = next;
        if (!std::isfinite(cur)) {
            return fail(MathError::overflow);
        }
    }
    return finish(parity * cur);
}

// ===========================================================================
// Modified spherical Bessel, spherical Hankel
// ===========================================================================

auto sph_bessel_i(int n, double x) -> Result<double> {
    if (n < 0 || !std::isfinite(x)) {
        return fail(MathError::domain_error);
    }
    if (x == 0.0) {
        return n == 0 ? 1.0 : 0.0;
    }
    const double ax = std::abs(x);
    if (ax > 1500.0 && n <= 100) {
        return fail(MathError::overflow);
    }
    if (ax > 1500.0 || n > 100000) {
        return refuse();
    }
    // i_n(x) = x^n/(2n+1)!! * sum_k (x^2/2)^k / (k! (2n+3)...(2n+2k+1)): all terms positive.
    double pref = 1.0;
    int exponent = 0;
    for (int k = 1; k <= n; ++k) {
        int e = 0;
        pref = std::frexp(pref * (ax / (2.0 * k + 1.0)), &e);
        exponent += e;
    }
    const double q = 0.5 * ax * ax;
    double term = 1.0;
    double sum = 1.0;
    double comp = 0.0;
    for (int k = 1; k < 100000; ++k) {
        term *= q / (k * (2.0 * n + 2.0 * k + 1.0));
        const double y = term - comp;
        const double t = sum + y;
        comp = (t - sum) - y;
        sum = t;
        if (sum > 0x1p500) {
            sum = std::ldexp(sum, -500);
            comp = std::ldexp(comp, -500);
            term = std::ldexp(term, -500);
            exponent += 500;
        }
        if (term <= 1e-18 * sum && q < 0.5 * (k + 1.0) * (2.0 * n + 2.0 * k + 3.0)) {
            const double sign = (x < 0.0 && (n % 2) != 0) ? -1.0 : 1.0;
            return finish_nonzero(sign * std::ldexp(pref * sum, exponent));
        }
    }
    return fail(MathError::not_converged);
}

auto sph_bessel_k(int n, double x) -> Result<double> {
    if (n < 0 || !std::isfinite(x) || x <= 0.0) {
        return fail(MathError::domain_error);
    }
    if (n > 100000 || x > 2800.0) {
        return refuse();
    }
    // k_0 = pi e^{-x}/(2x), k_1 = k_0 (1 + 1/x); upward recurrence is stable.
    double prev = 1.0;
    double cur = 1.0 + 1.0 / x;
    int exponent = 0;
    for (int k = 1; k < n; ++k) {
        const double next = prev + (2.0 * k + 1.0) / x * cur;
        prev = cur;
        cur = next;
        if (!std::isfinite(cur)) {
            return fail(MathError::overflow);
        }
        if (cur > 0x1p500) {
            cur = std::ldexp(cur, -500);
            prev = std::ldexp(prev, -500);
            exponent += 500;
        }
    }
    int e = 0;
    double mantissa = std::frexp((n == 0 ? prev : cur) * (kPiR / 2.0) / x, &e);
    exponent += e;
    // e^{-x} in four equal factors so that none of them underflows.
    const double quarter = std::exp(-0.25 * x);
    for (int i = 0; i < 4; ++i) {
        mantissa = std::frexp(mantissa * quarter, &e);
        exponent += e;
    }
    return finish_nonzero(std::ldexp(mantissa, exponent));
}

auto sph_hankel_1(int n, double x) -> Result<std::complex<double>> { return sph_hankel(n, x, 1.0); }

auto sph_hankel_2(int n, double x) -> Result<std::complex<double>> {
    return sph_hankel(n, x, -1.0);
}

// ===========================================================================
// Integrals of Bessel functions
// ===========================================================================

auto bessel_j_integral(double nu, double x) -> Result<double> {
    if (!std::isfinite(nu) || !std::isfinite(x) || nu <= -1.0 || x < 0.0) {
        return fail(MathError::domain_error);
    }
    if (x == 0.0) {
        return 0.0;
    }
    if (x > 1e5 || nu > 1e4) {
        return refuse();
    }
    if (x <= 20.0) {
        return j_integral_series(nu, x);
    }
    return j_integral_miller(nu, x);
}

auto bessel_y0_integral(double x) -> Result<double> {
    if (!std::isfinite(x) || x < 0.0) {
        return fail(MathError::domain_error);
    }
    if (x == 0.0) {
        return 0.0;
    }
    if (x > 1e15 || x < 1e-300) {
        return refuse();
    }
    if (x <= kBesselSwitch) {
        const MomentSums m = moment_series(x, true);
        const double l = std::log(0.5 * x) + kEulerR;
        const Dd total = Dd{l} * m.plain - m.weighted;
        return finish(2.0 / kPiR * x * total.hi);
    }
    // x Y_0 + (pi x/2)(K_0 Y_1 - K_1 Y_0), K = H - Y (Struve).
    const StruveTail k = struve_tail(x);
    const JyAsym b0 = hankel_asym(0, x);
    const JyAsym b1 = hankel_asym(1, x);
    return finish(x * (k.k0 * b1.y - k.s1 * b0.y));
}

auto bessel_i0_integral(double x) -> Result<double> {
    if (!std::isfinite(x) || x < 0.0) {
        return fail(MathError::domain_error);
    }
    if (x == 0.0) {
        return 0.0;
    }
    if (x > 720.0) {
        return fail(MathError::overflow);
    }
    const double q = 0.25 * x * x;
    double c = 1.0;
    double sum = 1.0;
    double comp = 0.0;
    for (int k = 1; k < 2000; ++k) {
        c *= q / (static_cast<double>(k) * k);
        const double term = c / (2.0 * k + 1.0);
        const double y = term - comp;
        const double t = sum + y;
        comp = (t - sum) - y;
        sum = t;
        if (!std::isfinite(sum)) {
            return fail(MathError::overflow);
        }
        if (term <= 1e-18 * sum && 2.0 * k > x) {
            return finish_nonzero(x * sum);
        }
    }
    return fail(MathError::not_converged);
}

auto bessel_k0_integral(double x) -> Result<double> {
    if (!std::isfinite(x) || x < 0.0) {
        return fail(MathError::domain_error);
    }
    if (x == 0.0) {
        return 0.0;
    }
    if (x <= 2.0) {
        if (x < 1e-300) {
            return refuse();
        }
        const MomentSums m = moment_series(x, false);
        const double l = std::log(0.5 * x) + kEulerR;
        return finish_nonzero(x * (m.weighted - Dd{l} * m.plain).hi);
    }
    if (x > 50.0) {
        return kPiR / 2.0;  // the tail is below 1e-22
    }
    // pi/2 - int_0^inf e^{-x cosh u} / cosh u du
    const double h = std::min(0.12, 0.6 / std::sqrt(x));
    double sum = 0.5 * std::exp(-x);
    for (int i = 1; i < 2000; ++i) {
        const double c = std::cosh(i * h);
        const double term = std::exp(-x * c) / c;
        sum += term;
        if (term <= 1e-18 * sum) {
            break;
        }
    }
    return finish_nonzero(kPiR / 2.0 - h * sum);
}

auto bessel_j0_complement_integral(double x) -> Result<double> {
    if (!std::isfinite(x) || x < 0.0) {
        return fail(MathError::domain_error);
    }
    if (x == 0.0) {
        return 0.0;
    }
    if (x > 1e15) {
        return refuse();
    }
    if (x <= kBesselSwitch) {
        const Dd half{0.5 * x};
        const Dd q = half * half;
        Dd c{1.0};
        Dd sum{0.0};
        for (int k = 1; k < 400; ++k) {
            const Dd kd{static_cast<double>(k)};
            c = -(c * q / (kd * kd));
            sum = sum - c / Dd{2.0 * k};
            if (static_cast<double>(k) > x && std::abs(c.hi) < 1e-34 * std::abs(sum.hi)) {
                break;
            }
        }
        return finish_nonzero(sum.hi);
    }
    // ln(x/2) + gamma + int_x^inf J_0/t; the tail from I(m) = -J_1/x^m + (m+1) J_0/x^{m+1}
    // - (m+1)^2 I(m+2), starting at m = 1.
    const double w = 1.0 / (x * x);
    double t1 = 1.0 / x;
    double t0 = 2.0 * w;
    double s1 = t1;
    double s0 = t0;
    for (int k = 1; k < 40; ++k) {
        const double n1 = -t1 * 4.0 * k * k * w;
        const double n0 = -t0 * 4.0 * k * (k + 1.0) * w;
        if (std::abs(n1) > std::abs(t1)) {
            break;
        }
        t1 = n1;
        t0 = n0;
        s1 += t1;
        s0 += t0;
        if (std::abs(t1) < 1e-19) {
            break;
        }
    }
    const double tail = s0 * hankel_asym(0, x).j - s1 * hankel_asym(1, x).j;
    return finish(std::log(0.5 * x) + kEulerR + tail);
}

// ===========================================================================
// Anger and Weber
// ===========================================================================

auto anger_j(double nu, double x) -> Result<double> { return anger_weber(nu, x, false); }

auto weber_e(double nu, double x) -> Result<double> { return anger_weber(nu, x, true); }

// ===========================================================================
// Whittaker, parabolic cylinder
// ===========================================================================

auto whittaker_m(double kappa, double mu, double z) -> Result<double> {
    if (!std::isfinite(kappa) || !std::isfinite(mu) || !std::isfinite(z) || z <= 0.0 ||
        is_nonpos_int(1.0 + 2.0 * mu)) {
        return fail(MathError::domain_error);
    }
    if (std::abs(kappa) > 1000.0 || std::abs(mu) > 1000.0 || z > 1400.0) {
        return refuse();
    }
    const Dd a = two_sum(mu, -kappa) + Dd{0.5};
    const Dd b = two_sum(1.0, 2.0 * mu);
    const auto m = hyp1f1_series(a, b, Dd{z});
    if (!m) {
        return fail(m.error());
    }
    if (m->cancellation() > 1e-13) {
        return refuse();
    }
    return assemble(m->sum.hi, m->exponent, (mu + 0.5) * std::log(z) - 0.5 * z);
}

auto whittaker_w(double kappa, double mu, double z) -> Result<double> {
    if (!std::isfinite(kappa) || !std::isfinite(mu) || !std::isfinite(z) || z <= 0.0) {
        return fail(MathError::domain_error);
    }
    const double am = std::abs(mu);  // W is even in mu
    const double a = am - kappa + 0.5;
    const double b = 1.0 + 2.0 * am;
    const auto u = u_value(a, b, z);
    if (!u) {
        return fail(u.error());
    }
    return assemble(u->mantissa, 0, u->log_factor + (am + 0.5) * std::log(z) - 0.5 * z);
}

auto hypergeom_u(double a, double b, double x) -> Result<double> { return kummer_u(a, b, x); }

// DLMF 12.1: U(a, x) = D_{-a-1/2}(x).
auto parabolic_cylinder_u(double a, double x) -> Result<double> {
    return parabolic_cylinder_d(-a - 0.5, x);
}

auto parabolic_cylinder_d(double nu, double x) -> Result<double> {
    if (!std::isfinite(nu) || !std::isfinite(x)) {
        return fail(MathError::domain_error);
    }
    if (std::abs(nu) > 150.0 || std::abs(x) > 50.0) {
        return refuse();
    }
    // D_nu(0) = 2^{nu/2} sqrt(pi)/Gamma((1-nu)/2), D_nu'(0) = -2^{(nu+1)/2} sqrt(pi)/Gamma(-nu/2)
    const double a = -nu - 0.5;
    const double c1 = std::sqrt(kPiR) * std::pow(2.0, 0.5 * nu) * rgamma_r(0.5 - 0.5 * nu);
    const double c2 = -std::sqrt(kPiR) * std::pow(2.0, 0.5 * nu + 0.5) * rgamma_r(-0.5 * nu);
    if (x == 0.0) {
        return c1 == 0.0 ? Result<double>{0.0} : finish_nonzero(c1);
    }
    // Integer order: D_n(-x) = (-1)^n D_n(x).
    const bool integer_order = nu >= 0.0 && nu == std::floor(nu);
    const double sign = (integer_order && x < 0.0 && std::fmod(nu, 2.0) != 0.0) ? -1.0 : 1.0;
    const double arg = integer_order ? std::abs(x) : x;
    if (arg < 4.0) {
        const auto series = even_odd(a, arg, c1, c2);
        if (series) {
            return sign * *series;
        }
        if (arg < 0.0 || series.error() != MathError::not_implemented) {
            return series;
        }
    }
    // D_nu(x) = 2^{nu/2} e^{-x^2/4} U(-nu/2, 1/2, x^2/2)
    const auto u = u_value(-0.5 * nu, 0.5, 0.5 * arg * arg);
    if (!u) {
        return fail(u.error());
    }
    return assemble(sign * u->mantissa, 0,
                    u->log_factor + 0.5 * nu * std::numbers::ln2 - 0.25 * arg * arg);
}

auto parabolic_cylinder_v(double a, double x) -> Result<double> {
    if (!std::isfinite(a) || !std::isfinite(x)) {
        return fail(MathError::domain_error);
    }
    if (std::abs(a) > 100.0 || std::abs(x) > 50.0) {
        return refuse();
    }
    // V(a, 0) = 2^{a/2+1/4} sin(pi z)/Gamma(1-z),  z = a/2 + 1/4
    // V'(a, 0) = 2^{a/2+3/4} sin(pi w)/Gamma(1-w), w = a/2 + 3/4
    const double z = 0.5 * a + 0.25;
    const double w = 0.5 * a + 0.75;
    const double c1 = std::pow(2.0, 0.5 * a + 0.25) * sinpi_r(z) * rgamma_r(1.0 - z);
    const double c2 = std::pow(2.0, 0.5 * a + 0.75) * sinpi_r(w) * rgamma_r(1.0 - w);
    if (x == 0.0) {
        return c1 == 0.0 ? Result<double>{0.0} : finish_nonzero(c1);
    }
    return even_odd(a, x, c1, c2);
}

// ===========================================================================
// Lerch transcendent
// ===========================================================================

auto lerch_phi(double z, double s, double a) -> Result<double> {
    if (!std::isfinite(z) || !std::isfinite(s) || !std::isfinite(a) || a <= 0.0 ||
        std::abs(z) > 1.0 || (z == 1.0 && !(s > 1.0)) || (z == -1.0 && !(s > 0.0))) {
        return fail(MathError::domain_error);
    }
    if (std::abs(s) > 100.0 || a > 1e6) {
        return refuse();
    }
    if (z == 1.0) {
        // The Euler-Maclaurin tail of hurwitz_zeta is accurate only for moderate s.
        if (s > 20.0) {
            return lerch_direct(1.0, s, a);
        }
        if (s - 1.0 < 1e-3) {
            return refuse();
        }
        return hurwitz_zeta(s, a);
    }
    if (z == 0.0) {
        return finish_nonzero(std::pow(a, -s));
    }
    if (s == 0.0) {
        return 1.0 / (1.0 - z);
    }
    if (z <= -0.5 && s > 0.0) {
        const double az = -z;
        const auto term = [=](int k) { return std::pow(az, k) * std::pow(k + a, -s); };
        return finish_nonzero(alternating_sum(term, 40));
    }
    if (z > 0.9 && s > 0.0) {
        return lerch_integral(std::log(z), s, a);
    }
    return lerch_direct(z, s, a);
}

// ===========================================================================
// Generalized hypergeometric pFq
// ===========================================================================

auto hypergeom_pfq(std::span<const double> a, std::span<const double> b, double x)
    -> Result<double> {
    const auto finite = [](double v) { return std::isfinite(v); };
    if (!finite(x) || !std::ranges::all_of(a, finite) || !std::ranges::all_of(b, finite)) {
        return fail(MathError::domain_error);
    }
    // Degree of the terminating polynomial, if any.
    double degree = std::numeric_limits<double>::infinity();
    for (double ai : a) {
        if (is_nonpos_int(ai)) {
            degree = std::min(degree, -ai);
        }
    }
    const bool polynomial = std::isfinite(degree);
    for (double bj : b) {
        if (is_nonpos_int(bj) && !(polynomial && degree <= -bj)) {
            return fail(MathError::domain_error);
        }
    }
    const std::size_t p = a.size();
    const std::size_t q = b.size();
    double excess = 0.0;
    for (double v : b) {
        excess += v;
    }
    for (double v : a) {
        excess -= v;
    }
    if (!polynomial && x != 0.0) {
        if (p > q + 1) {
            return fail(MathError::domain_error);
        }
        if (p == q + 1) {
            const double ax = std::abs(x);
            if (ax > 1.0 || (x == 1.0 && !(excess > 0.0)) || (x == -1.0 && !(excess > -1.0))) {
                return fail(MathError::domain_error);
            }
        }
    }
    if (x == 0.0) {
        return 1.0;
    }
    if (p > 16 || q > 16 || (polynomial && degree > 10000.0) || std::abs(x) > 1e4) {
        return refuse();
    }
    std::vector<Dd> num(p);
    std::vector<Dd> den(q);
    std::ranges::transform(a, num.begin(), [](double v) { return Dd{v}; });
    std::ranges::transform(b, den.begin(), [](double v) { return Dd{v}; });

    if (!polynomial && p == q + 1 && std::abs(x) == 1.0) {
        return pfq_boundary(num, den, x, excess);
    }
    // Terminating (the zero factor ends the loop) or convergent direct summation.
    const long budget = polynomial ? static_cast<long>(degree) + 2 : 200000;
    const auto s = pfq_series(num, den, Dd{x}, budget);
    if (!s) {
        return fail(s.error());
    }
    if (s->cancellation() > 1e-13) {
        return refuse();
    }
    return assemble(s->sum.hi, s->exponent, 0.0);
}

// ===========================================================================
// Fermi-Dirac and Bose-Einstein
// ===========================================================================

auto fermi_dirac(double j, double x) -> Result<double> {
    if (!std::isfinite(j) || !std::isfinite(x) || j <= -1.0) {
        return fail(MathError::domain_error);
    }
    if (j > 100.0 || j + 1.0 < 0.01) {
        return refuse();
    }
    const double s = j + 1.0;
    if (x <= 0.0) {
        // -Li_s(-e^x): the terms e^{kx} k^{-s} are totally monotone.
        const auto term = [=](int k) { return std::exp((k + 1.0) * x) * std::pow(k + 1.0, -s); };
        return finish_nonzero(alternating_sum(term, 30));
    }
    if (x >= 40.0 && j <= 30.0) {
        // Sommerfeld expansion plus cos(pi j) F_j(-x) (DLMF 25.12.16 continuation).
        double sum = 0.0;
        double previous = std::numeric_limits<double>::infinity();
        bool converged = false;
        const double power = std::pow(x, s) * rgamma_r(s + 1.0);  // x^{j+1}/Gamma(j+2)
        double falling = 1.0;
        for (int k = 0; k < 40; ++k) {
            const double coeff = k == 0 ? 1.0 : 2.0 * eta_value(2.0 * k);
            const double term = coeff * power * falling;
            sum += term;
            if (std::abs(term) <= 1e-17 * std::abs(sum)) {
                converged = true;
                break;
            }
            if (std::abs(term) > previous && 2.0 * k > j + 2.0) {
                break;
            }
            previous = std::abs(term);
            falling *= (s - 2.0 * k) * (s - 2.0 * k - 1.0) / (x * x);
        }
        if (converged) {
            const auto mirrored = [=](int k) {
                return std::exp(-(k + 1.0) * x) * std::pow(k + 1.0, -s);
            };
            return finish_nonzero(sum + cospi_r(j) * alternating_sum(mirrored, 30));
        }
    }
    if (x > 500.0) {
        return refuse();
    }
    const auto g = [=](double u) -> double {
        const double d = std::exp(u) - x;
        const double soft = d > 0.0 ? d + std::log1p(std::exp(-d)) : std::log1p(std::exp(d));
        return s * u - soft;
    };
    const auto r = log_trapezoid(g, -60.0 / std::min(s, 1.0), std::log(x + 800.0));
    if (!r) {
        return fail(r.error());
    }
    return assemble(r->sum, 0, r->log_scale - std::lgamma(s));
}

auto bose_einstein(double j, double x) -> Result<double> {
    if (!std::isfinite(j) || !std::isfinite(x) || j <= -1.0 || x > 0.0 ||
        (x == 0.0 && !(j > 0.0))) {
        return fail(MathError::domain_error);
    }
    if (j > 99.0 || j + 1.0 < 0.01) {
        return refuse();
    }
    const double s = j + 1.0;
    if (x == 0.0) {
        return lerch_phi(1.0, s, 1.0);  // zeta(j + 1)
    }
    const double z = std::exp(x);
    if (x <= -0.1) {
        // z * Phi(z, s, 1)
        const auto phi = lerch_direct(z, s, 1.0);
        if (!phi) {
            return phi;
        }
        return finish_nonzero(z * *phi);
    }
    const auto g = [=](double u) -> double {
        const double d = std::exp(u) - x;
        // ln(e^d - 1) without overflow
        const double denom = d > 30.0 ? d + std::log1p(-std::exp(-d)) : std::log(std::expm1(d));
        return s * u - denom;
    };
    const double scan_lo = -60.0 / std::min(s, 1.0) + std::min(0.0, std::log(-x));
    const auto r = log_trapezoid(g, scan_lo, 8.0);
    if (!r) {
        return fail(r.error());
    }
    return assemble(r->sum, 0, r->log_scale - std::lgamma(s));
}

// ===========================================================================
// Einstein, Sievert, Abramowitz
// ===========================================================================

auto einstein(int index, double x) -> Result<double> {
    if (index < 1 || index > 4 || !std::isfinite(x) || x <= 0.0) {
        return fail(MathError::domain_error);
    }
    const auto log_term = [x] {
        return x < std::numbers::ln2 ? std::log(-std::expm1(-x)) : std::log1p(-std::exp(-x));
    };
    // x / (e^x - 1), written to stay finite for large x.
    const auto ratio = [x] {
        return x < 1.0 ? x / std::expm1(x) : x * std::exp(-x) / (-std::expm1(-x));
    };
    switch (index) {
        case 1: {
            const double r = x < 1.0 ? x / (2.0 * std::sinh(0.5 * x))
                                     : x * std::exp(-0.5 * x) / (-std::expm1(-x));
            return finish_nonzero(r * r);
        }
        case 2:
            return finish_nonzero(ratio());
        case 3:
            return finish_nonzero(log_term());
        default:
            return finish_nonzero(ratio() - log_term());
    }
}

auto sievert(double theta, double x) -> Result<double> {
    if (!std::isfinite(theta) || !std::isfinite(x) || theta < 0.0 || theta > kPiR / 2.0 ||
        x < 0.0) {
        return fail(MathError::domain_error);
    }
    if (theta == 0.0) {
        return 0.0;
    }
    if (x == 0.0) {
        return theta;
    }
    if (x > 1e4) {
        return refuse();  // e^{-x} underflows
    }
    // sec t = cosh v turns the integral into int_0^V e^{-x cosh v} / cosh v dv.
    double upper = std::asinh(std::tan(theta));
    upper = std::min(upper, std::min(45.0, std::acosh(1.0 + 46.0 / x)));
    const auto f = [x](double v) {
        const double sh = std::sinh(0.5 * v);
        return std::exp(-2.0 * x * sh * sh) / std::cosh(v);
    };
    const int panels = static_cast<int>(upper * std::max(1.0, std::sqrt(x) / 3.0)) + 2;
    const double integral = gauss_panels(f, 0.0, upper, panels);
    return finish_nonzero(std::exp(-x) * integral);
}

auto abramowitz_f(int m, double x) -> Result<double> {
    if (m < 0 || !std::isfinite(x) || x < 0.0) {
        return fail(MathError::domain_error);
    }
    if (m > 400 || x > 1e6) {
        return refuse();
    }
    if (x == 0.0) {
        const double half = 0.5 * (m + 1.0);
        if (half < 170.0) {
            return finish_nonzero(0.5 * std::tgamma(half));
        }
        return assemble(0.5, 0, std::lgamma(half));
    }
    const double power = m + 1.0;
    const auto g = [=](double u) -> double {
        const double t = std::exp(u);
        return power * u - t * t - x / t;
    };
    const double scan_lo = std::min(std::max(-60.0, std::log(x) - 12.0), -5.0);
    const double scan_hi = std::max(12.0, std::log(x) / 3.0 + 4.0);
    const auto r = log_trapezoid(g, scan_lo, scan_hi);
    if (!r) {
        return fail(r.error());
    }
    return assemble(r->sum, 0, r->log_scale);
}

// ===========================================================================
// Jacobi elliptic ratios
// ===========================================================================

auto jacobi_elliptic_ratio(JacobiRatio which, double u, double m) -> Result<double> {
    if (!std::isfinite(u) || !std::isfinite(m) || m < 0.0 || m > 1.0) {
        return fail(MathError::domain_error);
    }
    double sn = 0.0;
    double cn = 1.0;
    double dn = 1.0;
    bool sn_reliable = true;
    bool cn_reliable = true;
    if (m == 1.0) {
        if (std::abs(u) > 700.0) {
            return refuse();
        }
        sn = std::tanh(u);
        cn = 1.0 / std::cosh(u);
        dn = cn;
    } else if (m == 0.0) {
        sn = std::sin(u);
        cn = std::cos(u);
    } else {
        if (std::abs(u) > 1e6) {
            return refuse();
        }
        const Jacobi j = jacobi_landen(u, m);
        sn = j.sn;
        cn = j.cn;
        dn = j.dn;
        // Next to a zero reached away from the origin, rounding of the reduced argument
        // dominates the relative error.
        const double v = std::abs(j.v);
        if (v > 1.5) {
            sn_reliable = std::abs(std::sin(j.v)) >= 1e-3 * v;
            cn_reliable = std::abs(std::cos(j.v)) >= 1e-3 * v;
        }
    }
    const auto ratio = [](double num, bool num_ok, double den, bool den_ok) -> Result<double> {
        if (den == 0.0) {
            return fail(MathError::domain_error);
        }
        if (!num_ok || !den_ok) {
            return refuse();
        }
        return finish(num / den);
    };
    switch (which) {
        case JacobiRatio::ns:
            return ratio(1.0, true, sn, sn_reliable);
        case JacobiRatio::nc:
            return ratio(1.0, true, cn, cn_reliable);
        case JacobiRatio::nd:
            return ratio(1.0, true, dn, true);
        case JacobiRatio::sc:
            return ratio(sn, sn_reliable, cn, cn_reliable);
        case JacobiRatio::sd:
            return ratio(sn, sn_reliable, dn, true);
        case JacobiRatio::cd:
            return ratio(cn, cn_reliable, dn, true);
        case JacobiRatio::cs:
            return ratio(cn, cn_reliable, sn, sn_reliable);
        case JacobiRatio::ds:
            return ratio(dn, true, sn, sn_reliable);
        case JacobiRatio::dc:
            return ratio(dn, true, cn, cn_reliable);
    }
    return fail(MathError::domain_error);
}

// ===========================================================================
// Incomplete gamma and beta functions, and the quantile functions
// ===========================================================================

auto log_beta_function(double a, double b) -> Result<double> {
    if (!std::isfinite(a) || !std::isfinite(b) || a <= 0.0 || b <= 0.0) {
        return fail(MathError::domain_error);
    }
    const double small = std::min(a, b);
    const double large = std::max(a, b);
    const double s = a + b;
    if (large < 10.0) {
        return finish(std::lgamma(small) + std::lgamma(large) - std::lgamma(s));
    }
    // ln Gamma(s) - ln Gamma(large), by Stirling's series.
    const double part = (large - 0.5) * std::log1p(small / large);
    const double error = stirling_error(large) - stirling_error(s);
    if (small < 10.0) {
        return finish(std::lgamma(small) - (small * std::log(s) - small + part) + error);
    }
    // small ln(s / small) as one logarithm: the two parts are far larger than their difference.
    return finish(0.5 * std::log(2.0 * kPiR / small) - small * std::log1p(large / small) - part +
                  error + stirling_error(small));
}

auto gammainc_tails(double a, double x) -> Result<TailPair> {
    if (!std::isfinite(a) || !std::isfinite(x) || a <= 0.0 || x < 0.0) {
        return make_error<TailPair>(MathError::domain_error);
    }
    return gamma_tails(a, x);
}

auto gammainc_p(double a, double x) -> Result<double> {
    return gammainc_tails(a, x).transform([](const TailPair& t) { return t.lower; });
}

auto gammainc_q(double a, double x) -> Result<double> {
    return gammainc_tails(a, x).transform([](const TailPair& t) { return t.upper; });
}

auto betainc_tails(double a, double b, double x, double y) -> Result<TailPair> {
    if (!std::isfinite(a) || !std::isfinite(b) || a <= 0.0 || b <= 0.0 ||
        !(x >= 0.0 && y >= 0.0) || !(std::abs(x + y - 1.0) <= 1e-15)) {
        return make_error<TailPair>(MathError::domain_error);
    }
    return beta_tails(a, b, x, y);
}

auto betainc_ratio_tails(double a, double b, double r, double log_r) -> Result<TailPair> {
    constexpr double far = 1e290;
    if (!(r >= 0.0) || std::isnan(log_r)) {
        return make_error<TailPair>(MathError::domain_error);
    }
    if (r <= far) {
        return betainc_tails(a, b, 1.0 / (1.0 + r), r / (1.0 + r));
    }
    // For such an r the function is a multiple of r^-a.
    return betainc_tails(a, b, 1.0 / far, 1.0).transform([=](const TailPair& t) {
        const double lower = t.lower * std::exp(-a * (log_r - std::log(far)));
        return TailPair{lower, 1.0 - lower};
    });
}

auto betainc(double a, double b, double x) -> Result<double> {
    return betainc_tails(a, b, x, 1.0 - x).transform([](const TailPair& t) { return t.lower; });
}

auto gammainc_p_inverse(double a, double p) -> Result<double> {
    if (!std::isfinite(a) || a <= 0.0 || bad_probability(p) || p == 1.0) {
        return fail(MathError::domain_error);
    }
    if (p == 0.0) {
        return 0.0;
    }
    return gamma_quantile(a, p, 1.0 - p);
}

auto betainc_inverse(double a, double b, double p) -> Result<double> {
    if (!std::isfinite(a) || !std::isfinite(b) || a <= 0.0 || b <= 0.0 || bad_probability(p)) {
        return fail(MathError::domain_error);
    }
    if (p == 0.0) {
        return 0.0;
    }
    if (p == 1.0) {
        return 1.0;
    }
    const auto root = beta_quantile(a, b, p, 1.0 - p);
    if (!root) {
        return fail(root.error());
    }
    return finish_nonzero(root->x);
}

auto chi2_quantile(double k, double p) -> Result<double> {
    const auto x = gammainc_p_inverse(0.5 * k, p);
    if (!x) {
        return x;
    }
    return finish(2.0 * *x);
}

auto student_t_quantile(double nu, double p) -> Result<double> {
    if (!std::isfinite(nu) || nu <= 0.0 || bad_probability(p) || p == 0.0 || p == 1.0) {
        return fail(MathError::domain_error);
    }
    if (p == 0.5) {
        return 0.0;
    }
    // I_w(1/2, nu/2) = |2p - 1| with w = t^2/(nu + t^2).
    const double tail = std::min(p, 1.0 - p);
    const double central = p < 0.5 ? 1.0 - 2.0 * p : 2.0 * p - 1.0;
    const auto root = beta_quantile(0.5, 0.5 * nu, central, 2.0 * tail);
    if (!root) {
        return fail(root.error());
    }
    const double t = std::sqrt(nu * (root->x / root->y));
    return finish_nonzero(p < 0.5 ? -t : t);
}

auto f_dist_quantile(double d1, double d2, double p) -> Result<double> {
    if (!std::isfinite(d1) || !std::isfinite(d2) || d1 <= 0.0 || d2 <= 0.0 || bad_probability(p) ||
        p == 1.0) {
        return fail(MathError::domain_error);
    }
    if (p == 0.0) {
        return 0.0;
    }
    const auto root = beta_quantile(0.5 * d1, 0.5 * d2, p, 1.0 - p);
    if (!root) {
        return fail(root.error());
    }
    return finish_nonzero(d2 / d1 * (root->x / root->y));
}

}  // namespace nimblecas
