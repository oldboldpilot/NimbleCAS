// NimbleCAS special functions -- implementation unit for backlog BL-002c.
// @author Olumuyiwa Oluwasanmi
//
// Bodies of functions declared in special.cppm (the primary interface). Kept out of the
// interface so a change here recompiles one object (Code Policy Rule 72).
//
// Accuracy strategy. Power series that cancel are summed in double-double arithmetic and
// certified: the largest term times the double-double rounding unit must stay far below the
// result. Sums of two double-precision quantities are refused when they cancel by more than
// kCancel (this happens only next to a zero of the function). Anything that cannot be
// certified returns MathError::not_implemented.

module nimblecas.special;

import std;
import nimblecas.core;

namespace nimblecas {
namespace {

using Cx = std::complex<double>;

constexpr double kPiC = std::numbers::pi;
constexpr double kLnPi = 1.1447298858494001741;
constexpr double kHalfLnTwoPi = 0.91893853320467274178;
constexpr double kEulerC = 0.57721566490153286061;
constexpr double kCancel = 1e-3;
constexpr double kTiny = std::numeric_limits<double>::min();
constexpr double kDdUnit = 1e-30;

// B_2, B_4, ... B_30.
constexpr std::array<double, 15> kBernoulliEven{
    1.0 / 6.0,         -1.0 / 30.0,           1.0 / 42.0,
    -1.0 / 30.0,       5.0 / 66.0,            -691.0 / 2730.0,
    7.0 / 6.0,         -3617.0 / 510.0,       43867.0 / 798.0,
    -174611.0 / 330.0, 854513.0 / 138.0,      -236364091.0 / 2730.0,
    8553103.0 / 6.0,   -23749461029.0 / 870.0, 8615841276005.0 / 14322.0};

[[nodiscard]] auto finite(Cx z) noexcept -> bool {
    return std::isfinite(z.real()) && std::isfinite(z.imag());
}

[[nodiscard]] auto fail(MathError e) -> Result<Cx> { return make_error<Cx>(e); }
[[nodiscard]] auto refuse() -> Result<Cx> { return fail(MathError::not_implemented); }

// Final gate: non-finite is overflow; a subnormal magnitude has lost accuracy.
[[nodiscard]] auto finish(Cx v) -> Result<Cx> {
    if (!finite(v)) {
        return fail(MathError::overflow);
    }
    if (v != Cx{} && std::abs(v) < kTiny) {
        return refuse();
    }
    return v;
}

// finish() for a quantity that is never exactly zero here: a zero means it underflowed.
[[nodiscard]] auto finish_nonzero(Cx v) -> Result<Cx> {
    return v == Cx{} ? refuse() : finish(v);
}

// a + b, refused when the two cancel so far that the double rounding error shows.
[[nodiscard]] auto guarded_sum(Cx a, Cx b) -> Result<Cx> {
    const Cx r = a + b;
    if (!finite(r)) {
        return fail(MathError::overflow);
    }
    if (std::abs(r) < kCancel * (std::abs(a) + std::abs(b))) {
        return refuse();
    }
    return finish(r);
}

// e^x * factor with the exponent kept apart from the factor's logarithm (adding the two
// would round a large argument) and split so that the exponential alone cannot overflow.
[[nodiscard]] auto exp_times(Cx x, Cx factor) noexcept -> Cx {
    const Cx half = std::exp(0.5 * x);
    return (half * factor) * half;
}

[[nodiscard]] auto times_i(Cx z) noexcept -> Cx { return {-z.imag(), z.real()}; }
[[nodiscard]] auto times_minus_i(Cx z) noexcept -> Cx { return {z.imag(), -z.real()}; }

[[nodiscard]] auto sin_pi(double x) noexcept -> double {
    const double n = std::nearbyint(x);
    const double s = std::sin(kPiC * (x - n));
    return std::fmod(n, 2.0) == 0.0 ? s : -s;
}

[[nodiscard]] auto cos_pi(double x) noexcept -> double {
    const double n = std::nearbyint(x);
    const double r = x - n;
    // sin of the complement is exact at, and accurate next to, the half-integers.
    const double c = std::sin(kPiC * (0.5 - std::abs(r)));
    return std::fmod(n, 2.0) == 0.0 ? c : -c;
}

// e^{i pi t}
[[nodiscard]] auto unit_pi(double t) noexcept -> Cx { return {cos_pi(t), sin_pi(t)}; }

[[nodiscard]] auto is_nonpositive_integer(double x) noexcept -> bool {
    return x <= 0.0 && x == std::floor(x);
}

// log(1 + x) with full relative accuracy for small x.
[[nodiscard]] auto log_one_plus(Cx x) noexcept -> Cx {
    if (std::abs(x) > 0.5) {
        return std::log(1.0 + x);
    }
    return {0.5 * std::log1p(2.0 * x.real() + std::norm(x)),
            std::atan2(x.imag(), 1.0 + x.real())};
}

// ---------------------------------------------------------------------------
// Double-double arithmetic (error-free transformations on std::fma).
// ---------------------------------------------------------------------------
struct Dd {
    double hi{0.0};
    double lo{0.0};
};

[[nodiscard]] auto quick_sum(double a, double b) noexcept -> Dd {
    const double s = a + b;
    return {s, b - (s - a)};
}

[[nodiscard]] auto two_sum(double a, double b) noexcept -> Dd {
    const double s = a + b;
    const double v = s - a;
    return {s, (a - (s - v)) + (b - v)};
}

[[nodiscard]] auto two_prod(double a, double b) noexcept -> Dd {
    const double p = a * b;
    return {p, std::fma(a, b, -p)};
}

[[nodiscard]] auto operator-(Dd a) noexcept -> Dd { return {-a.hi, -a.lo}; }

[[nodiscard]] auto operator+(Dd a, Dd b) noexcept -> Dd {
    const Dd s = two_sum(a.hi, b.hi);
    const Dd t = two_sum(a.lo, b.lo);
    const Dd u = quick_sum(s.hi, s.lo + t.hi);
    return quick_sum(u.hi, u.lo + t.lo);
}

[[nodiscard]] auto operator-(Dd a, Dd b) noexcept -> Dd { return a + (-b); }

[[nodiscard]] auto operator*(Dd a, Dd b) noexcept -> Dd {
    const Dd p = two_prod(a.hi, b.hi);
    return quick_sum(p.hi, p.lo + a.hi * b.lo + a.lo * b.hi);
}

[[nodiscard]] auto operator/(Dd a, Dd b) noexcept -> Dd {
    const double q1 = a.hi / b.hi;
    const Dd r1 = a - b * Dd{q1};
    const double q2 = r1.hi / b.hi;
    const Dd r2 = r1 - b * Dd{q2};
    const double q3 = r2.hi / b.hi;
    return quick_sum(q1, q2) + Dd{q3};
}

struct Cdd {
    Dd re{};
    Dd im{};
};

[[nodiscard]] auto cdd(Cx z) noexcept -> Cdd { return {{z.real()}, {z.imag()}}; }
[[nodiscard]] auto to_cx(const Cdd& z) noexcept -> Cx {
    return {z.re.hi + z.re.lo, z.im.hi + z.im.lo};
}
[[nodiscard]] auto operator+(const Cdd& a, const Cdd& b) noexcept -> Cdd {
    return {a.re + b.re, a.im + b.im};
}
[[nodiscard]] auto operator-(const Cdd& a, const Cdd& b) noexcept -> Cdd {
    return {a.re - b.re, a.im - b.im};
}
[[nodiscard]] auto operator*(const Cdd& a, const Cdd& b) noexcept -> Cdd {
    return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}
[[nodiscard]] auto operator*(const Cdd& a, Dd b) noexcept -> Cdd { return {a.re * b, a.im * b}; }
[[nodiscard]] auto operator/(const Cdd& a, Dd b) noexcept -> Cdd { return {a.re / b, a.im / b}; }
[[nodiscard]] auto inverse(const Cdd& z) noexcept -> Cdd {
    const Dd n = z.re * z.re + z.im * z.im;
    return {z.re / n, -z.im / n};
}
[[nodiscard]] auto magnitude(const Cdd& z) noexcept -> double {
    return std::abs(Cx{z.re.hi, z.im.hi});
}

// A series value in double-double with the largest partial magnitude met.
struct Series {
    Cdd sum{};
    double peak{0.0};

    auto add(const Cdd& term) noexcept -> void {
        sum = sum + term;
        peak = std::max({peak, magnitude(term), magnitude(sum)});
    }
    [[nodiscard]] auto certified(const Cdd& value, double scale = 1.0) const noexcept -> bool {
        return std::isfinite(peak) && peak * scale * kDdUnit <= 1e-14 * magnitude(value);
    }
};

// Sum_{k>=0} t_k, t_0 = 1, t_{k+1} = t_k * z * num(k) / den(k). `settle` is the index after
// which the terms can only decrease.
template <class Num, class Den>
[[nodiscard]] auto ratio_series(const Cdd& z, Num num, Den den, double settle)
    -> std::optional<Series> {
    Series s;
    Cdd term = cdd(1.0);
    s.add(term);
    for (int k = 0; k < 4000; ++k) {
        const double kd = static_cast<double>(k);
        term = (term * z) * num(kd) / den(kd);
        s.add(term);
        if (!std::isfinite(s.peak)) {
            return std::nullopt;
        }
        const double mag = magnitude(term);
        if (mag == 0.0 || (kd > settle && mag <= 1e-34 * s.peak)) {
            return s;
        }
    }
    return std::nullopt;
}

// ---------------------------------------------------------------------------
// Gamma family
// ---------------------------------------------------------------------------
[[nodiscard]] auto zeta_right(Cx s, Cx s_minus_1) -> Cx;

// log Gamma(1 + e), |e| <= 0.4, by its Taylor series (keeps relative accuracy at the zeros).
[[nodiscard]] auto log_gamma_near_one(Cx e) -> Cx {
    Cx sum = -kEulerC * e;
    Cx power = e;
    for (int k = 2; k < 80; ++k) {
        power *= -e;
        const Cx s{static_cast<double>(k), 0.0};
        const Cx term = -zeta_right(s, s - 1.0) * power / static_cast<double>(k);
        sum += term;
        if (std::abs(term) <= 1e-18 * std::abs(sum)) {
            break;
        }
    }
    return sum;
}

// Principal log Gamma with a magnitude of the intermediate quantities (error scale).
struct LogGamma {
    Cx value{};
    double scale{0.0};
};

[[nodiscard]] auto log_gamma_core(Cx z) -> std::optional<LogGamma> {
    if (std::abs(z - 1.0) <= 0.4) {
        const Cx v = log_gamma_near_one(z - 1.0);
        return LogGamma{v, std::abs(v)};
    }
    if (std::abs(z - 2.0) <= 0.4) {
        const Cx e = z - 2.0;
        const Cx v = log_gamma_near_one(e) + log_one_plus(e);
        return LogGamma{v, std::abs(v)};
    }
    int shift = 0;
    if (std::abs(z.imag()) < 16.0 && z.real() < 10.0) {
        const double need = std::ceil(10.0 - z.real());
        if (need > 20000.0) {
            return std::nullopt;
        }
        shift = static_cast<int>(need);
    }
    Cx logs{};
    double logs_scale = 0.0;
    for (int k = 0; k < shift; ++k) {
        const Cx l = std::log(z + static_cast<double>(k));
        logs += l;
        logs_scale += std::abs(l);
    }
    const Cx w = z + static_cast<double>(shift);
    const Cx inv = 1.0 / w;
    const Cx inv2 = inv * inv;
    Cx series{};
    Cx power = inv;
    double n = 2.0;
    for (const double b : kBernoulliEven | std::views::take(8)) {
        series += b / (n * (n - 1.0)) * power;
        power *= inv2;
        n += 2.0;
    }
    const Cx stirling = (w - 0.5) * std::log(w) - w + kHalfLnTwoPi + series;
    // The shift terms add with random rounding, hence the root of their count.
    const double scale =
        std::abs(stirling) + logs_scale / std::sqrt(static_cast<double>(std::max(shift, 1)));
    return LogGamma{stirling - logs, scale};
}

// log(sin(pi z)), some branch, without overflow for large |Im z|.
[[nodiscard]] auto log_sin_pi(Cx z) -> Cx {
    const double y = z.imag();
    const double n = std::nearbyint(z.real());
    const double r = z.real() - n;
    const Cx sign = std::fmod(n, 2.0) == 0.0 ? Cx{1.0} : Cx{-1.0};
    if (std::abs(y) <= 20.0) {
        const Cx s{std::sin(kPiC * r) * std::cosh(kPiC * y),
                   std::cos(kPiC * r) * std::sinh(kPiC * y)};
        return std::log(sign * s);
    }
    const double sy = y > 0.0 ? 1.0 : -1.0;
    // sin(pi z) ~ (sy i / 2) e^{-sy i pi z}
    const Cx half{0.0, 0.5 * sy};
    return Cx{kPiC * std::abs(y), -sy * kPiC * r} + std::log(sign * half);
}

[[nodiscard]] auto cot_pi(Cx z) -> Cx {
    const double y = z.imag();
    if (std::abs(y) > 20.0) {
        return {0.0, y > 0.0 ? -1.0 : 1.0};
    }
    const double r = z.real() - std::nearbyint(z.real());
    const double sr = std::sin(kPiC * r);
    const double cr = cos_pi(r);
    const double ch = std::cosh(kPiC * y);
    const double sh = std::sinh(kPiC * y);
    return Cx{cr * ch, -sr * sh} / Cx{sr * ch, cr * sh};
}

[[nodiscard]] auto exp_checked(Cx lg) -> Result<Cx> {
    if (lg.real() > 709.78) {
        return fail(MathError::overflow);
    }
    // Relative error of exp(lg) is eps * |lg|; refuse underflow and lost phase.
    if (lg.real() < -708.0 || std::abs(lg) > 3000.0) {
        return refuse();
    }
    return finish(std::exp(lg));
}

// ---------------------------------------------------------------------------
// Zeta
// ---------------------------------------------------------------------------

// Euler-Maclaurin, Re s >= 1/2, s != 1. s - 1 is passed separately so that it keeps full
// relative accuracy next to the pole.
auto zeta_right(Cx s, Cx s_minus_1) -> Cx {
    if (s.real() > 100.0) {
        return 1.0 + std::exp(-s * std::numbers::ln2) + std::exp(-s * std::log(3.0));
    }
    const int big_n = 12 + static_cast<int>(std::abs(s));
    const double nd = static_cast<double>(big_n);
    Cx sum{};
    for (int n = big_n - 1; n >= 1; --n) {
        sum += std::exp(-s * std::log(static_cast<double>(n)));
    }
    const double ln_n = std::log(nd);
    const Cx tail = std::exp(-s * ln_n);
    sum += std::exp(-s_minus_1 * ln_n) / s_minus_1 + 0.5 * tail;
    Cx poch = s * tail / (2.0 * nd);  // (s)_{2k-1} N^{-s-2k+1} / (2k)!
    double k2 = 2.0;
    for (const double b : kBernoulliEven) {
        const Cx term = b * poch;
        sum += term;
        if (std::abs(term) <= 1e-18 * std::abs(sum)) {
            break;
        }
        poch *= (s + (k2 - 1.0)) * (s + k2) / ((k2 + 1.0) * (k2 + 2.0) * nd * nd);
        k2 += 2.0;
    }
    return sum;
}

// Sum of |n^-s| used by zeta_right: the scale of its rounding error.
[[nodiscard]] auto zeta_scale(Cx s) -> double {
    const int big_n = 12 + static_cast<int>(std::abs(s));
    double sum = 0.0;
    for (int n = 1; n < big_n; ++n) {
        sum += std::pow(static_cast<double>(n), -std::min(s.real(), 100.0));
    }
    return sum;
}

[[nodiscard]] auto zeta_impl(Cx s) -> Result<Cx> {
    if (s == Cx{1.0, 0.0}) {
        return fail(MathError::domain_error);
    }
    // Beyond these the phase of n^-s loses more than the contract allows.
    if (std::abs(s.imag()) > 200.0 || s.real() < -200.0) {
        return refuse();
    }
    if (s.real() >= 0.5) {
        const Cx v = zeta_right(s, s - 1.0);
        // Next to a zero the sum cancels.
        if (s.real() < 30.0 && std::abs(v) < 2e-3 * zeta_scale(s)) {
            return refuse();
        }
        return finish(v);
    }
    if (s == Cx{}) {
        return Cx{-0.5, 0.0};
    }
    if (s.imag() == 0.0 && s.real() < 0.0 && std::fmod(s.real(), 2.0) == 0.0) {
        return Cx{};
    }
    // Functional equation DLMF 25.4.2.
    const Cx u = 1.0 - s;
    const auto lg = log_gamma_core(u);
    if (!lg) {
        return refuse();
    }
    const Cx right = zeta_right(u, -s);
    if (u.real() < 30.0 && std::abs(right) < 2e-3 * zeta_scale(u)) {
        return refuse();
    }
    const Cx exponent = s * std::numbers::ln2 + (s - 1.0) * kLnPi + lg->value +
                        log_sin_pi(0.5 * s) + std::log(right);
    if (exponent.real() > 709.78) {
        return fail(MathError::overflow);
    }
    if (exponent.real() < -708.0) {
        return refuse();
    }
    Cx v = std::exp(exponent);
    if (s.imag() == 0.0) {
        v = Cx{v.real(), 0.0};
    }
    return finish(v);
}

// ---------------------------------------------------------------------------
// Polylogarithm
// ---------------------------------------------------------------------------

// Li_{-m}(z) = sum_k A(m, k) z^{k+1} / (1 - z)^{m+1} (Eulerian numbers), 1 <= m <= 20.
[[nodiscard]] auto polylog_negative(int m, Cx z) -> Result<Cx> {
    // Far out only: forming 1/z near z = 1 would lose the distance to the pole.
    if (std::abs(z) > 2.0) {
        auto inner = polylog_negative(m, 1.0 / z);
        if (!inner) {
            return inner;
        }
        return finish(m % 2 == 0 ? -*inner : *inner);
    }
    std::vector<double> row{1.0};
    for (int n = 2; n <= m; ++n) {
        std::vector<double> next(row.size() + 1, 0.0);
        double k = 0.0;
        for (auto [dst, src] : std::views::zip(next, row)) {
            dst += (k + 1.0) * src;
            k += 1.0;
        }
        k = 0.0;
        for (auto [dst, src] : std::views::zip(next | std::views::drop(1), row)) {
            dst += (static_cast<double>(n) - k - 1.0) * src;
            k += 1.0;
        }
        row = std::move(next);
    }
    Cx poly{};
    double scale = 0.0;
    for (const double a : row | std::views::reverse) {
        poly = poly * z + a;
        scale = scale * std::abs(z) + a;
    }
    // The Eulerian polynomial has real zeros; refuse where Horner cancels.
    if (std::abs(poly) < kCancel * scale) {
        return refuse();
    }
    Cx den{1.0, 0.0};
    for (int k = 0; k <= m; ++k) {
        den *= 1.0 - z;
    }
    return finish(z * poly / den);
}

[[nodiscard]] auto polylog_power_series(int s, Cx z) -> Cx {
    Cx sum{};
    Cx power{1.0, 0.0};
    for (int k = 1; k <= 200; ++k) {
        power *= z;
        const Cx term = power * std::pow(static_cast<double>(k), -static_cast<double>(s));
        sum += term;
        if (std::abs(term) <= 1e-18 * std::abs(sum)) {
            break;
        }
    }
    return sum;
}

// DLMF 25.12.12: expansion in mu = log z, |mu| < 2 pi. s >= 2.
[[nodiscard]] auto polylog_log_series(int s, Cx mu, Cx log_minus_mu) -> Result<Cx> {
    Cx sum{};
    Cx power{1.0, 0.0};  // mu^k / k!
    int small = 0;
    for (int k = 0; k < 120; ++k) {
        Cx term{};
        if (k == s - 1) {
            double harmonic = 0.0;
            for (int j = 1; j < s; ++j) {
                harmonic += 1.0 / static_cast<double>(j);
            }
            term = power * (harmonic - log_minus_mu);
        } else {
            auto z = zeta_impl(Cx{static_cast<double>(s - k), 0.0});
            if (!z) {
                return z;
            }
            term = *z * power;
        }
        sum += term;
        power *= mu / static_cast<double>(k + 1);
        small = std::abs(term) <= 1e-18 * std::abs(sum) ? small + 1 : 0;
        if (k > s && small >= 3) {
            return finish(sum);
        }
    }
    return fail(MathError::not_converged);
}

// Dirichlet eta at an even non-negative integer.
[[nodiscard]] auto eta_even(int k) -> double {
    if (k == 0) {
        return 0.5;
    }
    const Cx s{static_cast<double>(k), 0.0};
    return (1.0 - std::pow(2.0, 1 - k)) * zeta_right(s, s - 1.0).real();
}

// Li_s for s >= 2, z not 0 or 1.
[[nodiscard]] auto polylog_positive(int s, Cx z) -> Result<Cx> {
    const bool on_cut = z.imag() == 0.0 && z.real() > 1.0;
    const double r = std::abs(z);
    if (r <= 0.5) {
        return finish(polylog_power_series(s, z));
    }
    if (s > 20) {
        return refuse();
    }
    if (r < 2.0) {
        const Cx mu = std::log(z);
        // On the cut the value is the limit from below.
        const Cx log_minus_mu = on_cut ? Cx{std::log(mu.real()), kPiC} : std::log(-mu);
        return polylog_log_series(s, mu, log_minus_mu);
    }
    // Inversion (DLMF 25.12.4 generalised to integer order).
    const Cx l = on_cut ? Cx{std::log(z.real()), kPiC} : std::log(-z);
    const Cx inner = polylog_power_series(s, 1.0 / z);
    Cx total = s % 2 == 0 ? -inner : inner;
    double scale = std::abs(inner);
    for (int k = 0; k <= s; k += 2) {
        Cx term{2.0 * eta_even(k), 0.0};
        for (int j = 1; j <= s - k; ++j) {
            term *= l / static_cast<double>(j);
        }
        total -= term;
        scale += std::abs(term);
    }
    if (std::abs(total) < kCancel * scale) {
        return refuse();
    }
    return finish(total);
}

// ---------------------------------------------------------------------------
// Error function
// ---------------------------------------------------------------------------

// e^{-z^2} with the rounding error of z^2 removed.
[[nodiscard]] auto exp_minus_square(Cx z) -> Cx {
    const Dd x{z.real()};
    const Dd y{z.imag()};
    const Dd re = x * x - y * y;
    const Dd im = (x * y) * Dd{2.0};
    return std::exp(Cx{-re.hi, -im.hi}) * (1.0 - Cx{re.lo, im.lo});
}

// erf (complement = false) or erfc (complement = true) by the Maclaurin series.
[[nodiscard]] auto erf_series(Cx z, bool complement) -> std::optional<Cx> {
    const Cdd zz = cdd(z) * cdd(z);
    const Cdd minus = cdd(0.0) - zz;
    Series s;
    Cdd power = cdd(z);  // (-1)^n z^{2n+1} / n!
    s.add(power);
    bool done = false;
    for (int n = 1; n < 600 && !done; ++n) {
        const double nd = static_cast<double>(n);
        power = (power * minus) / Dd{nd};
        const Cdd term = power / Dd{2.0 * nd + 1.0};
        s.add(term);
        done = magnitude(term) == 0.0 ||
               (nd > std::norm(z) && magnitude(term) <= 1e-34 * s.peak);
    }
    if (!done) {
        return std::nullopt;
    }
    constexpr Dd kTwoOverSqrtPi{1.1283791670955126, 1.533545961316588e-17};
    Cdd value = s.sum * kTwoOverSqrtPi;
    if (complement) {
        value = cdd(1.0) - value;
    }
    if (!s.certified(value, kTwoOverSqrtPi.hi)) {
        return std::nullopt;
    }
    return to_cx(value);
}

// erfc for Re z >= 0 away from the series region.
[[nodiscard]] auto erfc_far(Cx z) -> Result<Cx> {
    if (std::abs(z) > 1e8) {
        return refuse();
    }
    const Cx front = exp_minus_square(z) * std::numbers::inv_sqrtpi;
    if (!finite(front)) {
        return fail(MathError::overflow);
    }
    if (std::abs(z) > 6.0) {
        // DLMF 7.12.1
        const Cx q = -0.5 / (z * z);
        Cx term{1.0, 0.0};
        Cx sum = term;
        for (int m = 1; m < 60; ++m) {
            const Cx next = term * q * static_cast<double>(2 * m - 1);
            if (std::abs(next) >= std::abs(term)) {
                break;
            }
            term = next;
            sum += term;
            if (std::abs(term) <= 1e-18) {
                break;
            }
        }
        if (std::abs(term) > 1e-14) {
            return refuse();
        }
        return finish(front * sum / z);
    }
    // Laplace continued fraction (DLMF 7.9.3), modified Lentz.
    Cx f = z;
    Cx c = z;
    Cx d{};
    for (int n = 1; n <= 2000; ++n) {
        const double a = 0.5 * static_cast<double>(n);
        d = 1.0 / (z + a * d);
        c = z + a / c;
        const Cx delta = c * d;
        f *= delta;
        if (std::abs(delta - 1.0) <= 3e-16) {
            return finish(front / f);
        }
    }
    return fail(MathError::not_converged);
}

[[nodiscard]] auto erfc_right(Cx z) -> Result<Cx> {
    if (std::abs(z) <= 6.0) {
        if (auto v = erf_series(z, true)) {
            return finish(*v);
        }
    }
    auto far = erfc_far(z);
    if (far && *far == Cx{}) {
        return refuse();  // underflow
    }
    return far;
}

// ---------------------------------------------------------------------------
// Bessel functions
// ---------------------------------------------------------------------------
constexpr double kMaxOrder = 50.0;
constexpr double kMaxModulus = 1e8;
constexpr double kSeriesRadius = 35.0;
constexpr double kSeriesLimit = 60.0;

[[nodiscard]] auto bessel_args_error(double nu, Cx z) -> std::optional<MathError> {
    if (!std::isfinite(nu) || !finite(z)) {
        return MathError::domain_error;
    }
    if (std::abs(nu) > kMaxOrder || std::abs(z) > kMaxModulus) {
        return MathError::not_implemented;
    }
    return std::nullopt;
}

// Hankel asymptotic expansion (DLMF 10.17.5-6), Re w >= 0, kind = +1 (H1) or -1 (H2).
[[nodiscard]] auto hankel_asymptotic(double nu, Cx w, double kind) -> Result<Cx> {
    const double mu = 4.0 * nu * nu;
    const Cx q = Cx{0.0, kind} / w;
    Cx term{1.0, 0.0};
    Cx sum = term;
    bool converged = false;
    for (int k = 1; k < 200; ++k) {
        const double odd = static_cast<double>(2 * k - 1);
        const Cx next = term * q * ((mu - odd * odd) / (8.0 * static_cast<double>(k)));
        const double mag = std::abs(next);
        // Large intermediate terms would cancel; growth past the start means divergence.
        if (mag > 8.0 || (mag >= std::abs(term) && mag > 1e-17 && odd * odd > mu)) {
            break;
        }
        term = next;
        sum += term;
        if (mag <= 1e-17) {
            converged = true;
            break;
        }
    }
    if (!converged) {
        return refuse();
    }
    const Cx factor = std::sqrt(2.0 / (kPiC * w)) * unit_pi(-kind * (0.5 * nu + 0.25)) * sum;
    const Cx value = exp_times(Cx{-kind * w.imag(), kind * w.real()}, factor);
    return finish_nonzero(value);
}

// Ascending series for J (sign = -1) or I (sign = +1), Re w >= 0, w != 0.
[[nodiscard]] auto bessel_series(double nu, Cx w, double sign) -> Result<Cx> {
    const Cdd half = cdd(0.5 * w);
    const Cdd q = (half * half) * Dd{sign};
    const auto s = ratio_series(
        q, [](double) -> Dd { return {1.0}; },
        [nu](double k) -> Dd { return two_sum(nu, k + 1.0) * Dd{k + 1.0}; }, std::abs(nu) + 2.0);
    if (!s || !s->certified(s->sum)) {
        return refuse();
    }
    const Cx front = std::exp(nu * std::log(0.5 * w)) / std::tgamma(nu + 1.0);
    if (front == Cx{}) {
        return refuse();
    }
    return finish(front * to_cx(s->sum));
}

// J_nu(w) for Re w >= 0, w != 0, nu not a negative integer.
[[nodiscard]] auto j_right(double nu, Cx w) -> Result<Cx> {
    if (std::abs(w) <= kSeriesRadius) {
        return bessel_series(nu, w, -1.0);
    }
    auto h1 = hankel_asymptotic(nu, w, 1.0);
    auto h2 = hankel_asymptotic(nu, w, -1.0);
    if (h1 && h2) {
        return guarded_sum(0.5 * *h1, 0.5 * *h2);
    }
    // Large order: the certified series may still resolve a moderate argument.
    if (std::abs(w) <= kSeriesLimit) {
        return bessel_series(nu, w, -1.0);
    }
    return !h1 ? h1 : h2;
}

// I_nu(w) for Re w >= 0, w != 0, nu not a negative integer.
[[nodiscard]] auto i_right(double nu, Cx w) -> Result<Cx> {
    if (std::abs(w) <= kSeriesRadius) {
        return bessel_series(nu, w, 1.0);
    }
    const bool lower = std::signbit(w.imag());
    auto j = j_right(nu, lower ? times_i(w) : times_minus_i(w));
    if (!j) {
        if (std::abs(w) <= kSeriesLimit) {
            return bessel_series(nu, w, 1.0);
        }
        return j;
    }
    return finish(unit_pi(lower ? -0.5 * nu : 0.5 * nu) * *j);
}

// K_nu(u), 0 <= nu < 2, Re u >= 0: the Laplace integral (DLMF 10.32.8)
// sqrt(pi/(2u)) e^{-u} / Gamma(nu + 1/2) int e^{-t} t^{nu-1/2} (1 + t/(2u))^{nu-1/2} dt,
// t = e^s, trapezoidal rule (integrand analytic in the strip |Im s| < pi/2).
[[nodiscard]] auto k_integral(double nu, Cx u) -> Cx {
    constexpr double h = 0.125;
    const double lo = std::min(0.0, std::log(2.0 * std::abs(u))) - 42.0 / (nu + 0.5);
    const int first = static_cast<int>(std::floor(lo / h));
    constexpr int last = 36;  // s = 4.5
    const Cx inv = 0.5 / u;
    Cx sum{};
    for (int i = first; i <= last; ++i) {
        const double s = h * static_cast<double>(i);
        const double t = std::exp(s);
        const Cx x = t * inv;
        const Cx l = std::abs(x) > 1e100 ? std::log(x) : log_one_plus(x);
        sum += std::exp((nu + 0.5) * s - t + (nu - 0.5) * l);
    }
    return h * sum * std::sqrt(kPiC / (2.0 * u)) * std::exp(-u) / std::tgamma(nu + 0.5);
}

// K_nu(u), nu >= 0, Re u >= 0, u != 0, by stable forward recurrence in the order.
[[nodiscard]] auto k_right(double nu, Cx u) -> Result<Cx> {
    if (std::abs(u) < 1e-280) {
        return refuse();
    }
    const double frac = nu - std::floor(nu);
    const int steps = static_cast<int>(std::floor(nu));
    Cx current = k_integral(frac, u);
    if (steps > 0) {
        Cx previous = current;
        current = k_integral(frac + 1.0, u);
        for (int n = 1; n < steps; ++n) {
            const Cx next = previous + (2.0 * (frac + static_cast<double>(n)) / u) * current;
            previous = current;
            current = next;
        }
    }
    return finish_nonzero(current);
}

// The Hankel function that is recessive in the half plane of z (H1 above, H2 below),
// computed directly. nu >= 0, z != 0.
[[nodiscard]] auto hankel_recessive(double nu, Cx z) -> Result<Cx> {
    const bool upper = !std::signbit(z.imag());
    const bool right = z.real() >= 0.0;
    const Cx w = right ? z : -z;
    // In the right half plane the kind follows z; reflected, w lies in the opposite half
    // and DLMF 10.11.5 swaps the kind.
    const bool w_first = right == upper;
    auto k = k_right(nu, w_first ? times_minus_i(w) : times_i(w));
    if (!k) {
        return k;
    }
    const Cx two_over_pi_i{0.0, -2.0 / kPiC};
    const Cx h = w_first ? two_over_pi_i * unit_pi(-0.5 * nu) * *k
                         : -two_over_pi_i * unit_pi(0.5 * nu) * *k;
    if (right) {
        return finish(h);
    }
    return finish(-unit_pi(upper ? -nu : nu) * h);
}

[[nodiscard]] auto bessel_j_any(double nu, Cx z) -> Result<Cx> {
    if (nu < 0.0 && nu == std::floor(nu)) {
        auto v = bessel_j_any(-nu, z);
        if (v && std::fmod(nu, 2.0) != 0.0) {
            return -*v;
        }
        return v;
    }
    if (z == Cx{}) {
        if (nu == 0.0) {
            return Cx{1.0, 0.0};
        }
        if (nu > 0.0) {
            return Cx{};
        }
        return fail(MathError::domain_error);
    }
    if (z.real() >= 0.0) {
        return j_right(nu, z);
    }
    auto v = j_right(nu, -z);
    if (!v) {
        return v;
    }
    return finish(unit_pi(std::signbit(z.imag()) ? -nu : nu) * *v);
}

[[nodiscard]] auto bessel_i_any(double nu, Cx z) -> Result<Cx> {
    if (nu < 0.0 && nu == std::floor(nu)) {
        return bessel_i_any(-nu, z);
    }
    if (z == Cx{}) {
        if (nu == 0.0) {
            return Cx{1.0, 0.0};
        }
        if (nu > 0.0) {
            return Cx{};
        }
        return fail(MathError::domain_error);
    }
    if (z.real() >= 0.0) {
        return i_right(nu, z);
    }
    auto v = i_right(nu, -z);
    if (!v) {
        return v;
    }
    return finish(unit_pi(std::signbit(z.imag()) ? -nu : nu) * *v);
}

// H1 (kind = +1) or H2 (kind = -1), nu >= 0, z != 0.
[[nodiscard]] auto hankel_nonneg(double nu, Cx z, double kind) -> Result<Cx> {
    const bool upper = !std::signbit(z.imag());
    auto direct = hankel_recessive(nu, z);
    if (!direct || upper == (kind > 0.0)) {
        return direct;
    }
    auto j = bessel_j_any(nu, z);
    if (!j) {
        return j;
    }
    return guarded_sum(2.0 * *j, -*direct);
}

[[nodiscard]] auto hankel_any(double nu, Cx z, double kind) -> Result<Cx> {
    if (const auto e = bessel_args_error(nu, z)) {
        return fail(*e);
    }
    if (z == Cx{}) {
        return fail(MathError::domain_error);
    }
    auto v = hankel_nonneg(std::abs(nu), z, kind);
    if (!v || nu >= 0.0) {
        return v;
    }
    // DLMF 10.4.6
    return finish(unit_pi(-kind * nu) * *v);
}

// Y_nu, nu >= 0: Y = -i (H1 - J) above the real axis, i (H2 - J) below.
[[nodiscard]] auto y_nonneg(double nu, Cx z) -> Result<Cx> {
    auto h = hankel_recessive(nu, z);
    if (!h) {
        return h;
    }
    auto j = bessel_j_any(nu, z);
    if (!j) {
        return j;
    }
    auto difference = guarded_sum(*h, -*j);
    if (!difference) {
        return difference;
    }
    return finish(std::signbit(z.imag()) ? times_i(*difference) : times_minus_i(*difference));
}

// ---------------------------------------------------------------------------
// Airy functions
// ---------------------------------------------------------------------------
constexpr double kAirySeriesRadius = 9.0;
constexpr double kAiryMaxRadius = 100.0;

[[nodiscard]] auto airy_series(Cx z, bool bi) -> Result<Cx> {
    const Cdd zd = cdd(z);
    const Cdd cube = zd * zd * zd;
    const auto f = ratio_series(
        cube, [](double) -> Dd { return {1.0}; },
        [](double k) -> Dd { return {(3.0 * k + 3.0) * (3.0 * k + 2.0)}; }, 2.0);
    const auto g = ratio_series(
        cube, [](double) -> Dd { return {1.0}; },
        [](double k) -> Dd { return {(3.0 * k + 4.0) * (3.0 * k + 3.0)}; }, 2.0);
    if (!f || !g) {
        return refuse();
    }
    constexpr Dd c1{0.3550280538878172, 2.05233632436212e-17};    // Ai(0)
    constexpr Dd c2{0.2588194037928068, -2.522243111610832e-17};  // -Ai'(0)
    const Cdd first = f->sum * c1;
    const Cdd second = (g->sum * zd) * c2;
    const Cdd value = bi ? first + second : first - second;
    const double peak = std::max(f->peak * c1.hi, g->peak * std::abs(z) * c2.hi);
    if (!(peak * kDdUnit <= 1e-14 * magnitude(value))) {
        return refuse();
    }
    const Cx v = to_cx(value);
    return finish(bi ? std::numbers::sqrt3 * v : v);
}

// The argument of the large-|z| forms is carried in double-double: a rounded rotation or a
// rounded zeta = 2/3 z^{3/2} would cost |z|^{3/2} units in the last place of the phase.
constexpr Dd kHalfSqrt3{0.8660254037844386, 5.0175421109034514e-17};

// z e^{+-2 pi i / 3} (sense = +1 or -1).
[[nodiscard]] auto rotate_third(const Cdd& z, double sense) noexcept -> Cdd {
    const Cdd omega{{-0.5}, sense > 0.0 ? kHalfSqrt3 : -kHalfSqrt3};
    return z * omega;
}

// DLMF 9.7.5, |ph z| <= 2 pi / 3, |z| > kAirySeriesRadius.
[[nodiscard]] auto airy_ai_asymptotic(const Cdd& z) -> Result<Cx> {
    // Principal square root: the double value plus one Newton correction.
    const Cx root = std::sqrt(to_cx(z));
    const Cdd defect = z - cdd(root) * cdd(root);
    const Cdd root_dd = cdd(root) + cdd(to_cx(defect) / (2.0 * root));
    constexpr Dd kTwoThirds{0.6666666666666666, 3.700743415417188e-17};
    const Cdd zeta_dd = (z * root_dd) * kTwoThirds;
    const Cx zeta = to_cx(zeta_dd);
    const Cx zeta_low{zeta_dd.re.lo, zeta_dd.im.lo};
    Cx term{1.0, 0.0};
    Cx sum = term;
    for (int k = 1; k < 60; ++k) {
        const double kd = static_cast<double>(k);
        const double ratio = (6.0 * kd - 5.0) * (6.0 * kd - 3.0) * (6.0 * kd - 1.0) /
                             ((2.0 * kd - 1.0) * 216.0 * kd);
        const Cx next = -term * ratio / zeta;
        if (std::abs(next) >= std::abs(term)) {
            break;
        }
        term = next;
        sum += term;
        if (std::abs(term) <= 1e-18) {
            break;
        }
    }
    if (std::abs(term) > 1e-14) {
        return refuse();
    }
    if (-zeta.real() > 709.0) {
        return fail(MathError::overflow);
    }
    const Cx decay = std::exp(-Cx{zeta_dd.re.hi, zeta_dd.im.hi}) * (1.0 - zeta_low);
    return finish(decay * sum * (0.5 * std::numbers::inv_sqrtpi) / std::sqrt(root));
}

[[nodiscard]] auto airy_ai_far(const Cdd& z) -> Result<Cx> {
    if (std::abs(std::arg(to_cx(z))) <= 2.0 * kPiC / 3.0) {
        return airy_ai_asymptotic(z);
    }
    // DLMF 9.2.12
    const Cx omega = unit_pi(2.0 / 3.0);
    const Cx omega_bar = std::conj(omega);
    auto a = airy_ai_asymptotic(rotate_third(z, 1.0));
    auto b = airy_ai_asymptotic(rotate_third(z, -1.0));
    if (!a || !b) {
        return !a ? a : b;
    }
    return guarded_sum(-omega * *a, -omega_bar * *b);
}

[[nodiscard]] auto airy(Cx z, bool bi) -> Result<Cx> {
    if (!finite(z)) {
        return fail(MathError::domain_error);
    }
    if (std::abs(z) <= kAirySeriesRadius) {
        return airy_series(z, bi);
    }
    if (std::abs(z) > kAiryMaxRadius) {
        return refuse();
    }
    if (!bi) {
        return airy_ai_far(cdd(z));
    }
    // DLMF 9.2.10
    auto a = airy_ai_far(rotate_third(cdd(z), -1.0));
    auto b = airy_ai_far(rotate_third(cdd(z), 1.0));
    if (!a || !b) {
        return !a ? a : b;
    }
    return guarded_sum(unit_pi(-1.0 / 6.0) * *a, unit_pi(1.0 / 6.0) * *b);
}

// ---------------------------------------------------------------------------
// Confluent hypergeometric 1F1
// ---------------------------------------------------------------------------
[[nodiscard]] auto kummer_series(Dd a, double b, Cx z) -> std::optional<Cx> {
    const auto s = ratio_series(
        cdd(z), [a](double k) -> Dd { return a + Dd{k}; },
        [b](double k) -> Dd { return two_sum(b, k) * Dd{k + 1.0}; },
        std::abs(z) + std::abs(a.hi) + std::abs(b) + 2.0);
    if (!s || !s->certified(s->sum)) {
        return std::nullopt;
    }
    return to_cx(s->sum);
}

// One of the two divergent sums of DLMF 13.7.2: sum (p)_s (q)_s / (s! x^s).
[[nodiscard]] auto kummer_tail(double p, double q, Cx x) -> std::optional<Cx> {
    Cx term{1.0, 0.0};
    Cx sum = term;
    for (int s = 0; s < 200; ++s) {
        const double sd = static_cast<double>(s);
        const Cx next = term * ((p + sd) * (q + sd) / (sd + 1.0)) / x;
        const double mag = std::abs(next);
        if (mag > 8.0 ||
            (mag >= std::abs(term) && mag > 1e-17 && sd > std::abs(p) + std::abs(q))) {
            return std::nullopt;
        }
        term = next;
        sum += term;
        if (mag <= 1e-17) {
            return sum;
        }
    }
    return std::nullopt;
}

// DLMF 13.7.2, large |z|.
[[nodiscard]] auto kummer_asymptotic(double a, double b, Cx z) -> Result<Cx> {
    const double gamma_b = std::tgamma(b);
    const bool upper = !std::signbit(z.imag());
    Cx growing{};
    Cx algebraic{};
    if (!is_nonpositive_integer(a)) {
        const auto s = kummer_tail(1.0 - a, b - a, z);
        if (!s) {
            return refuse();
        }
        growing = exp_times(z, std::exp((a - b) * std::log(z)) * (gamma_b / std::tgamma(a)) * *s);
        if (!finite(growing)) {
            return fail(MathError::overflow);
        }
    }
    if (!is_nonpositive_integer(b - a)) {
        const auto s = kummer_tail(a, a - b + 1.0, -z);
        if (!s) {
            return refuse();
        }
        algebraic = unit_pi(upper ? a : -a) * std::exp(-a * std::log(z)) *
                    (gamma_b / std::tgamma(b - a)) * *s;
    }
    if (z.imag() == 0.0) {
        // Real argument: the value is real and the recessive part only contributes noise.
        const Cx g{growing.real(), 0.0};
        const Cx h{algebraic.real(), 0.0};
        return z.real() > 0.0 ? finish_nonzero(g) : guarded_sum(g, h);
    }
    auto total = guarded_sum(growing, algebraic);
    return total ? finish_nonzero(*total) : total;
}

// ---------------------------------------------------------------------------
// Gauss hypergeometric 2F1: series at 0, then Taylor continuation of the ODE.
// ---------------------------------------------------------------------------
struct Jet {
    Cdd value{};
    Cdd slope{};
};

[[nodiscard]] auto gauss_at_start(double a, double b, double c, Cx z) -> std::optional<Jet> {
    Series value;
    Series slope;  // sum k t_k
    Cdd term = cdd(1.0);
    const Cdd zd = cdd(z);
    value.add(term);
    const double settle = std::abs(a) + std::abs(b) + std::abs(c) + 4.0;
    for (int k = 0; k < 3000; ++k) {
        const double kd = static_cast<double>(k);
        term = (term * zd) * (two_sum(a, kd) * two_sum(b, kd)) / (two_sum(c, kd) * Dd{kd + 1.0});
        value.add(term);
        const Cdd weighted = term * Dd{kd + 1.0};
        slope.add(weighted);
        if (!std::isfinite(slope.peak)) {
            return std::nullopt;
        }
        if (magnitude(weighted) == 0.0 ||
            (kd > settle && magnitude(weighted) <= 1e-34 * slope.peak)) {
            if (!value.certified(value.sum)) {
                return std::nullopt;
            }
            return Jet{value.sum, slope.sum * inverse(zd)};
        }
    }
    return std::nullopt;
}

// One Taylor step of z(1-z) y'' + (c - (a+b+1) z) y' - a b y = 0 from z0 to z1.
[[nodiscard]] auto gauss_step(double a, double b, double c, Cx z0, Cx z1, const Jet& jet)
    -> std::optional<Jet> {
    const Cdd at = cdd(z0);
    const Cdd h{two_sum(z1.real(), -z0.real()), two_sum(z1.imag(), -z0.imag())};
    const Cdd inv_p0 = inverse(at * (cdd(1.0) - at));
    const Cdd p1 = cdd(1.0) - at * Dd{2.0};
    const Cdd q0 = cdd(c) - at * (two_sum(a, b) + Dd{1.0});
    const Cdd h_over = h * inv_p0;
    const Cdd hh_over = h * h_over;
    Cdd d0 = jet.value;
    Cdd d1 = jet.slope * h;
    Series value;
    Series slope;  // sum n d_n
    value.add(d0);
    value.add(d1);
    slope.add(d1);
    int small = 0;
    for (int n = 0; n < 600; ++n) {
        const double nd = static_cast<double>(n);
        const Cdd from_d0 = (d0 * hh_over) * (two_sum(a, nd) * two_sum(b, nd));
        const Cdd from_d1 = (d1 * h_over) * (p1 * Dd{nd} + q0) * Dd{nd + 1.0};
        const Cdd d2 = (from_d0 - from_d1) / Dd{(nd + 1.0) * (nd + 2.0)};
        value.add(d2);
        const Cdd weighted = d2 * Dd{nd + 2.0};
        slope.add(weighted);
        if (!std::isfinite(slope.peak)) {
            return std::nullopt;
        }
        small = magnitude(weighted) <= 1e-33 * slope.peak ? small + 1 : 0;
        if (small >= 4) {
            if (!value.certified(value.sum)) {
                return std::nullopt;
            }
            return Jet{value.sum, slope.sum * inverse(h)};
        }
        d0 = d1;
        d1 = d2;
    }
    return std::nullopt;
}

// `reach` is the step length as a fraction of the distance to the nearest singularity.
[[nodiscard]] auto gauss_continue(double a, double b, double c, Cx z, double reach)
    -> Result<Cx> {
    // Route around the branch point for targets beside the cut. A real target beyond 1 is
    // taken from below (the value mpmath gives there).
    std::vector<Cx> route;
    if (z.real() >= 1.0 && std::abs(z.imag()) < 0.75) {
        const double side = z.imag() > 0.0 ? 1.0 : -1.0;
        route.emplace_back(0.5, 0.75 * side);
        route.emplace_back(1.25, 0.75 * side);
    }
    route.push_back(z);
    const Cx first = route.front();
    Cx position = reach * first / std::abs(first);
    auto jet = gauss_at_start(a, b, c, position);
    if (!jet) {
        return refuse();
    }
    int budget = 400;
    for (const Cx target : route) {
        while (position != target) {
            if (--budget < 0) {
                return fail(MathError::not_converged);
            }
            const double radius = std::min(std::abs(position), std::abs(1.0 - position));
            const Cx gap = target - position;
            const Cx next = std::abs(gap) <= reach * radius
                                ? target
                                : position + gap * (reach * radius / std::abs(gap));
            jet = gauss_step(a, b, c, position, next, *jet);
            if (!jet) {
                return refuse();
            }
            position = next;
        }
    }
    return finish(to_cx(jet->value));
}

// Continuation can amplify rounding error when the wanted solution is recessive. Two
// integrations with different steps expose that: they must agree.
[[nodiscard]] auto gauss_verified(double a, double b, double c, Cx z) -> Result<Cx> {
    auto coarse = gauss_continue(a, b, c, z, 0.5);
    if (!coarse) {
        return coarse;
    }
    const auto fine = gauss_continue(a, b, c, z, 0.37);
    if (!fine) {
        return fine;
    }
    if (!(std::abs(*coarse - *fine) <= 2e-14 * std::abs(*fine))) {
        return refuse();
    }
    return fine;
}

// ---------------------------------------------------------------------------
// Inverse trigonometric / hyperbolic helpers (Kahan's formulations)
// ---------------------------------------------------------------------------

// acoth(z) = atanh(1/z), evaluated directly in z.
[[nodiscard]] auto acoth_general(Cx z) -> Cx {
    if (std::abs(z) > 1e150) {
        return 1.0 / z;
    }
    const double x = std::abs(z.real());
    const double y = z.imag();
    const double re = 0.25 * std::log1p(4.0 * x / ((x - 1.0) * (x - 1.0) + y * y));
    const double im = 0.5 * std::atan2(-2.0 * y, (z.real() - 1.0) * (z.real() + 1.0) + y * y);
    return {std::copysign(re, z.real()), im};
}

// sqrt(1 - 1/z) and sqrt(1 + 1/z) as (z -+ 1)/z, without cancellation near z = +-1.
struct Halves {
    Cx minus{};
    Cx plus{};
};

[[nodiscard]] auto reciprocal_halves(Cx z) -> Halves {
    const double r = std::abs(z);
    const double x = z.real() / r;
    const double y = z.imag() / r;
    const double imag = y / r;
    const Cx minus{x * ((z.real() - 1.0) / r) + y * y, imag};
    const Cx plus{x * ((z.real() + 1.0) / r) + y * y, -imag};
    return {std::sqrt(minus), std::sqrt(plus)};
}

[[nodiscard]] auto acsc_general(Cx z) -> Cx {
    const auto [a, b] = reciprocal_halves(z);
    const double r = std::abs(z);
    const double x = z.real() / r / r;  // Re(1/z)
    return {std::atan2(x, (a * b).real()), std::asinh((std::conj(a) * b).imag())};
}

[[nodiscard]] auto asec_general(Cx z) -> Cx {
    const auto [a, b] = reciprocal_halves(z);
    return {2.0 * std::atan2(a.real(), b.real()), std::asinh((std::conj(b) * a).imag())};
}

// Real-axis helpers that never round 1/x next to the branch points.
// asin(1/x), |x| >= 1.
[[nodiscard]] auto asin_reciprocal(double x) -> double {
    const double m = std::abs(x);
    return std::copysign(std::atan2(1.0, std::sqrt((m - 1.0) * (m + 1.0))), x);
}
// acosh(1/m), 0 < m <= 1.
[[nodiscard]] auto acosh_reciprocal(double m) -> double {
    return std::log1p((1.0 - m + std::sqrt((1.0 - m) * (1.0 + m))) / m);
}
// atanh(1/x), |x| > 1.
[[nodiscard]] auto atanh_reciprocal(double x) -> double {
    return std::copysign(0.5 * std::log1p(2.0 / (std::abs(x) - 1.0)), x);
}

[[nodiscard]] auto reciprocal_error(Cx z) -> std::optional<MathError> {
    if (!finite(z) || z == Cx{}) {
        return MathError::domain_error;
    }
    if (std::abs(z) < 1e-150 || std::abs(z) > 1e150) {
        return MathError::not_implemented;
    }
    return std::nullopt;
}

}  // namespace

// ---------------------------------------------------------------------------
// Gamma family
// ---------------------------------------------------------------------------

auto complex_log_gamma(std::complex<double> z) -> Result<std::complex<double>> {
    if (!finite(z) || (z.imag() == 0.0 && is_nonpositive_integer(z.real()))) {
        return fail(MathError::domain_error);
    }
    const auto lg = log_gamma_core(z);
    if (!lg) {
        return refuse();
    }
    // Only complex zeros in the left half plane can cancel this far (1 and 2 use Taylor).
    if (std::abs(lg->value) < 2e-3 * lg->scale) {
        return refuse();
    }
    return finish(lg->value);
}

auto complex_gamma(std::complex<double> z) -> Result<std::complex<double>> {
    if (!finite(z) || (z.imag() == 0.0 && is_nonpositive_integer(z.real()))) {
        return fail(MathError::domain_error);
    }
    if (z.imag() == 0.0) {
        const double g = std::tgamma(z.real());
        if (std::isinf(g)) {
            return fail(MathError::overflow);
        }
        if (std::abs(g) < kTiny) {
            return refuse();
        }
        return Cx{g, 0.0};
    }
    if (z.real() >= 0.5) {
        const auto lg = log_gamma_core(z);
        if (!lg) {
            return refuse();
        }
        return exp_checked(lg->value);
    }
    // Reflection DLMF 5.5.3.
    const auto lg = log_gamma_core(1.0 - z);
    if (!lg) {
        return refuse();
    }
    return exp_checked(kLnPi - log_sin_pi(z) - lg->value);
}

auto complex_digamma(std::complex<double> z) -> Result<std::complex<double>> {
    if (!finite(z) || (z.imag() == 0.0 && is_nonpositive_integer(z.real()))) {
        return fail(MathError::domain_error);
    }
    const bool reflect = z.real() < 0.5;
    Cx w = reflect ? 1.0 - z : z;
    Cx sum{};
    double scale = 0.0;
    while (w.real() < 10.0 && std::abs(w.imag()) < 16.0) {
        const Cx t = 1.0 / w;
        sum -= t;
        scale += std::abs(t);
        w += 1.0;
    }
    const Cx inv = 1.0 / w;
    const Cx inv2 = inv * inv;
    const Cx lead = std::log(w);
    Cx value = lead - 0.5 * inv;
    Cx power = inv2;
    double n = 2.0;
    for (const double b : kBernoulliEven | std::views::take(8)) {
        value -= b / n * power;
        power *= inv2;
        n += 2.0;
    }
    value += sum;
    scale += std::abs(lead);
    if (reflect) {
        const Cx c = kPiC * cot_pi(z);
        value -= c;
        scale += std::abs(c);
    }
    // Next to the zeros of digamma the terms cancel.
    if (std::abs(value) < 2e-3 * scale) {
        return refuse();
    }
    return finish(value);
}

// ---------------------------------------------------------------------------
// Zeta and polylogarithm
// ---------------------------------------------------------------------------

auto complex_zeta(std::complex<double> s) -> Result<std::complex<double>> {
    if (!finite(s)) {
        return fail(MathError::domain_error);
    }
    return zeta_impl(s);
}

auto complex_polylog(int s, std::complex<double> z) -> Result<std::complex<double>> {
    if (!finite(z)) {
        return fail(MathError::domain_error);
    }
    if (z == Cx{}) {
        return Cx{};
    }
    if (z == Cx{1.0, 0.0}) {
        if (s <= 1) {
            return fail(MathError::domain_error);
        }
        return zeta_impl(Cx{static_cast<double>(s), 0.0});
    }
    if (std::abs(z) > 1e150) {
        return refuse();
    }
    if (s == 1) {
        // -log(1 - z); on the cut the limit from below.
        const Cx l = log_one_plus(-z);
        const bool on_cut = z.imag() == 0.0 && z.real() > 1.0;
        return finish(Cx{-l.real(), on_cut ? -kPiC : -l.imag()});
    }
    if (s == 0) {
        return finish(z / (1.0 - z));
    }
    if (s < 0) {
        if (s < -20) {
            return refuse();
        }
        return polylog_negative(-s, z);
    }
    return polylog_positive(s, z);
}

// ---------------------------------------------------------------------------
// Error functions
// ---------------------------------------------------------------------------

auto complex_erf(std::complex<double> z) -> Result<std::complex<double>> {
    if (!finite(z)) {
        return fail(MathError::domain_error);
    }
    if (z == Cx{}) {
        return z;
    }
    if (std::abs(z) < 1e-150) {
        return finish(2.0 * std::numbers::inv_sqrtpi * z);
    }
    if (std::abs(z) <= 6.0) {
        if (auto v = erf_series(z, false)) {
            return finish(*v);
        }
    }
    const bool left = z.real() < 0.0;
    auto tail = erfc_far(left ? -z : z);
    if (!tail) {
        return tail;
    }
    auto v = guarded_sum(Cx{1.0, 0.0}, -*tail);
    if (v && left) {
        return -*v;
    }
    return v;
}

auto complex_erfc(std::complex<double> z) -> Result<std::complex<double>> {
    if (!finite(z)) {
        return fail(MathError::domain_error);
    }
    if (z.real() >= 0.0) {
        return erfc_right(z);
    }
    if (std::abs(z) <= 6.0) {
        if (auto v = erf_series(z, true)) {
            return finish(*v);
        }
    }
    auto mirrored = erfc_right(-z);
    if (!mirrored) {
        return mirrored;
    }
    return guarded_sum(Cx{2.0, 0.0}, -*mirrored);
}

// ---------------------------------------------------------------------------
// Bessel and Hankel
// ---------------------------------------------------------------------------

auto complex_bessel_j(double nu, std::complex<double> z) -> Result<std::complex<double>> {
    if (const auto e = bessel_args_error(nu, z)) {
        return fail(*e);
    }
    return bessel_j_any(nu, z);
}

auto complex_bessel_i(double nu, std::complex<double> z) -> Result<std::complex<double>> {
    if (const auto e = bessel_args_error(nu, z)) {
        return fail(*e);
    }
    return bessel_i_any(nu, z);
}

auto complex_bessel_y(double nu, std::complex<double> z) -> Result<std::complex<double>> {
    if (const auto e = bessel_args_error(nu, z)) {
        return fail(*e);
    }
    if (z == Cx{}) {
        return fail(MathError::domain_error);
    }
    if (nu >= 0.0) {
        return y_nonneg(nu, z);
    }
    // DLMF 10.4.7 rearranged: Y_{-m} = cos(m pi) Y_m + sin(m pi) J_m.
    const double m = -nu;
    const double c = cos_pi(m);
    const double s = sin_pi(m);
    Cx from_y{};
    Cx from_j{};
    if (c != 0.0) {
        auto y = y_nonneg(m, z);
        if (!y) {
            return y;
        }
        from_y = c * *y;
    }
    if (s != 0.0) {
        auto j = bessel_j_any(m, z);
        if (!j) {
            return j;
        }
        from_j = s * *j;
    }
    return guarded_sum(from_y, from_j);
}

auto complex_bessel_k(double nu, std::complex<double> z) -> Result<std::complex<double>> {
    if (const auto e = bessel_args_error(nu, z)) {
        return fail(*e);
    }
    if (z == Cx{}) {
        return fail(MathError::domain_error);
    }
    const double order = std::abs(nu);
    if (z.real() >= 0.0) {
        return k_right(order, z);
    }
    // DLMF 10.34.2 with m = +-1.
    const double m = std::signbit(z.imag()) ? -1.0 : 1.0;
    auto k = k_right(order, -z);
    if (!k) {
        return k;
    }
    auto i = i_right(order, -z);
    if (!i) {
        return i;
    }
    return guarded_sum(unit_pi(-m * order) * *k, Cx{0.0, -m * kPiC} * *i);
}

auto complex_hankel_1(double nu, std::complex<double> z) -> Result<std::complex<double>> {
    return hankel_any(nu, z, 1.0);
}

auto complex_hankel_2(double nu, std::complex<double> z) -> Result<std::complex<double>> {
    return hankel_any(nu, z, -1.0);
}

auto complex_airy_ai(std::complex<double> z) -> Result<std::complex<double>> {
    return airy(z, false);
}

auto complex_airy_bi(std::complex<double> z) -> Result<std::complex<double>> {
    return airy(z, true);
}

// ---------------------------------------------------------------------------
// Hypergeometric
// ---------------------------------------------------------------------------

auto complex_hypergeom_1f1(double a, double b, std::complex<double> z)
    -> Result<std::complex<double>> {
    if (!std::isfinite(a) || !std::isfinite(b) || !finite(z) || is_nonpositive_integer(b)) {
        return fail(MathError::domain_error);
    }
    if (std::abs(a) > 50.0 || std::abs(b) > 50.0 || std::abs(z) > kMaxModulus) {
        return refuse();
    }
    if (z == Cx{} || a == 0.0) {
        return Cx{1.0, 0.0};
    }
    if (std::abs(z) <= 60.0 || is_nonpositive_integer(a)) {
        // Kummer's transformation (DLMF 13.2.39) removes the cancellation for Re z < 0.
        if (z.real() < 0.0 && !is_nonpositive_integer(a)) {
            if (const auto s = kummer_series(two_sum(b, -a), b, -z)) {
                return finish(std::exp(z) * *s);
            }
        } else if (const auto s = kummer_series(Dd{a}, b, z)) {
            return finish(*s);
        }
    }
    if (std::abs(z) <= kSeriesRadius) {
        return refuse();
    }
    return kummer_asymptotic(a, b, z);
}

auto complex_hypergeom_2f1(double a, double b, double c, std::complex<double> z)
    -> Result<std::complex<double>> {
    if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c) || !finite(z) ||
        is_nonpositive_integer(c)) {
        return fail(MathError::domain_error);
    }
    if (std::abs(a) > 50.0 || std::abs(b) > 50.0 || std::abs(c) > 50.0) {
        return refuse();
    }
    if (z == Cx{} || a == 0.0 || b == 0.0) {
        return Cx{1.0, 0.0};
    }
    const bool polynomial = is_nonpositive_integer(a) || is_nonpositive_integer(b);
    if (z == Cx{1.0, 0.0} && !polynomial) {
        // Gauss's sum (DLMF 15.4.20).
        const double s = c - a - b;
        if (s <= 0.0) {
            return fail(MathError::domain_error);
        }
        if (is_nonpositive_integer(c - a) || is_nonpositive_integer(c - b)) {
            return Cx{};
        }
        return finish(Cx{
            std::tgamma(c) * std::tgamma(s) / (std::tgamma(c - a) * std::tgamma(c - b)), 0.0});
    }
    if (polynomial || std::abs(z) <= 0.5) {
        const auto s = ratio_series(
            cdd(z), [a, b](double k) -> Dd { return two_sum(a, k) * two_sum(b, k); },
            [c](double k) -> Dd { return two_sum(c, k) * Dd{k + 1.0}; },
            std::abs(a) + std::abs(b) + std::abs(c) + 4.0);
        if (!s || !s->certified(s->sum)) {
            return refuse();
        }
        return finish(to_cx(s->sum));
    }
    if (std::abs(z) > 1e6) {
        return refuse();
    }
    return gauss_verified(a, b, c, z);
}

// ---------------------------------------------------------------------------
// Reciprocal inverse functions. Points on a branch cut (exactly real or exactly imaginary
// arguments) take the values mpmath gives there.
// ---------------------------------------------------------------------------

auto complex_acoth(std::complex<double> z) -> Result<std::complex<double>> {
    if (const auto e = reciprocal_error(z)) {
        return fail(*e);
    }
    const double x = z.real();
    if (z.imag() == 0.0) {
        if (std::abs(x) == 1.0) {
            return fail(MathError::domain_error);
        }
        if (std::abs(x) > 1.0) {
            return finish(Cx{atanh_reciprocal(x), 0.0});
        }
        return finish(Cx{std::atanh(x), x > 0.0 ? -0.5 * kPiC : 0.5 * kPiC});
    }
    return finish(acoth_general(z));
}

auto complex_acot(std::complex<double> z) -> Result<std::complex<double>> {
    if (!finite(z)) {
        return fail(MathError::domain_error);
    }
    if (z == Cx{}) {
        return Cx{0.5 * kPiC, 0.0};
    }
    if (const auto e = reciprocal_error(z)) {
        return fail(*e);
    }
    const double x = z.real();
    const double y = z.imag();
    if (y == 0.0) {
        return finish(Cx{std::atan(1.0 / x), 0.0});
    }
    if (x == 0.0) {
        if (std::abs(y) == 1.0) {
            return fail(MathError::domain_error);
        }
        if (std::abs(y) > 1.0) {
            return finish(Cx{0.0, -atanh_reciprocal(y)});
        }
        return finish(Cx{y > 0.0 ? -0.5 * kPiC : 0.5 * kPiC, -std::atanh(y)});
    }
    // acot z = i acoth(i z)
    return finish(times_i(acoth_general(times_i(z))));
}

auto complex_acsc(std::complex<double> z) -> Result<std::complex<double>> {
    if (const auto e = reciprocal_error(z)) {
        return fail(*e);
    }
    const double x = z.real();
    if (z.imag() == 0.0) {
        if (std::abs(x) >= 1.0) {
            return finish(Cx{asin_reciprocal(x), 0.0});
        }
        const double a = acosh_reciprocal(std::abs(x));
        return finish(x > 0.0 ? Cx{0.5 * kPiC, -a} : Cx{-0.5 * kPiC, a});
    }
    return finish(acsc_general(z));
}

auto complex_asec(std::complex<double> z) -> Result<std::complex<double>> {
    if (const auto e = reciprocal_error(z)) {
        return fail(*e);
    }
    const double x = z.real();
    if (z.imag() == 0.0) {
        if (std::abs(x) >= 1.0) {
            // 2 atan(sqrt((x-1)/x) / sqrt((x+1)/x)) stays accurate next to x = +-1.
            return finish(
                Cx{2.0 * std::atan2(std::sqrt((x - 1.0) / x), std::sqrt((x + 1.0) / x)), 0.0});
        }
        const double a = acosh_reciprocal(std::abs(x));
        return finish(x > 0.0 ? Cx{0.0, a} : Cx{kPiC, -a});
    }
    return finish(asec_general(z));
}

auto complex_asech(std::complex<double> z) -> Result<std::complex<double>> {
    if (const auto e = reciprocal_error(z)) {
        return fail(*e);
    }
    const double x = z.real();
    if (z.imag() == 0.0) {
        if (x > -1.0 && x <= 1.0) {
            const double a = acosh_reciprocal(std::abs(x));
            return finish(Cx{a, x > 0.0 ? 0.0 : kPiC});
        }
        return finish(
            Cx{0.0, 2.0 * std::atan2(std::sqrt((x - 1.0) / x), std::sqrt((x + 1.0) / x))});
    }
    // acosh(1/z) = +-i acos(1/z), the sign making the real part non-negative.
    const Cx a = asec_general(z);
    return finish(z.imag() < 0.0 ? times_i(a) : times_minus_i(a));
}

auto complex_acsch(std::complex<double> z) -> Result<std::complex<double>> {
    if (const auto e = reciprocal_error(z)) {
        return fail(*e);
    }
    const double y = z.imag();
    if (y == 0.0) {
        return finish(Cx{std::asinh(1.0 / z.real()), 0.0});
    }
    if (z.real() == 0.0) {
        if (std::abs(y) >= 1.0) {
            return finish(Cx{0.0, -asin_reciprocal(y)});
        }
        const double a = acosh_reciprocal(std::abs(y));
        return finish(y > 0.0 ? Cx{-a, -0.5 * kPiC} : Cx{a, 0.5 * kPiC});
    }
    // acsch z = i acsc(i z)
    return finish(times_i(acsc_general(times_i(z))));
}

}  // namespace nimblecas
