// Implementation of nimblecas.diffraction_integrals.
// @author Olumuyiwa Oluwasanmi

module nimblecas.diffraction_integrals;

import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;

namespace nimblecas {
namespace {

using Complex = std::complex<double>;

constexpr std::int64_t kNothing = -(std::int64_t{1} << 60);
constexpr std::int64_t kKept = 470;  // bits of the largest term that a sum keeps
constexpr std::size_t kMostTerms = 20'000;

auto wide(double v) -> WideReal { return WideReal{v}; }
auto gamma_of(const WideReal& s) -> WideReal { return wide_gamma(WideComplex{s}).re; }

auto finished(const WideComplex& sum, std::int64_t largest) -> WideBall {
    return largest > 10'000'000 ? WideBall{MathError::not_implemented} : WideBall{sum, largest - kKept};
}

// With exp(i (x_1 t + .. + x_K t^K)) = sum c_n t^n the integral is sum c_n M_n, M_n = int t^n exp(i t^(K+2)) dt.
auto cuspoid(const std::vector<WideReal>& x) -> WideBall {
    const std::size_t degree = x.size() + 2;
    const WideReal over = WideReal::ratio(1, static_cast<std::int64_t>(degree));
    // int_0^inf t^n exp(i t^degree) dt for the last `degree` values of n, the oldest first.
    std::deque<WideComplex> half;
    for (const std::size_t n : std::views::iota(1uz, degree + 1)) {
        const WideReal s = over * wide(static_cast<double>(n));
        const auto [sine, cosine] = wide_sincos_pi(s.scaled(-1));
        const WideReal size = gamma_of(s) * over;
        half.push_back({size * cosine, size * sine});
    }
    // The last K coefficients c, the newest first, and a bound for their size.
    std::deque<WideComplex> c(x.size());
    std::deque<WideReal> bound(x.size());
    WideComplex sum;
    std::int64_t largest = kNothing;
    std::size_t small = 0;
    for (std::size_t n = 0; n < kMostTerms && small < 2 * degree; ++n) {
        WideComplex next{1.0};
        WideReal next_bound{1.0};
        if (n > 0) {
            WideComplex total;
            WideReal total_bound;
            for (const auto& [m, v] : std::views::zip(x, c) | std::views::enumerate) {
                const auto& [coefficient, before] = v;
                const WideReal factor = coefficient * wide(m + 1.0);
                total += WideComplex{factor} * before;
                total_bound += factor.abs() * *std::ranges::next(bound.begin(), m);
            }
            const WideReal inverse = wide(1.0) / wide(static_cast<double>(n));
            next = WideComplex{-total.im * inverse, total.re * inverse};
            next_bound = total_bound * inverse;
        }
        const WideComplex part = half.front();
        const bool odd = n % 2 != 0;
        const WideComplex moment = degree % 2 == 0 ? (odd ? WideComplex{} : part.scaled(1)) : (odd ? part - part.conj() : part + part.conj());
        sum += next * moment;
        const std::int64_t size = next_bound.is_zero() ? kNothing : next_bound.exponent() + part.exponent() + 1;
        largest = std::max(largest, size);
        small = size < largest - kKept - 20 ? small + 1 : 0;
        // Gamma(s + 1) = s Gamma(s), and the angle of the direction grows by a quarter turn.
        const WideReal s = over * wide(static_cast<double>(n) + 1.0);
        half.push_back({-part.im * s, part.re * s});
        half.pop_front();
        if (!x.empty()) {
            c.push_front(next);
            c.pop_back();
            bound.push_front(next_bound);
            bound.pop_back();
        }
        if (largest > 4 * kKept) {
            return WideBall{MathError::not_implemented};
        }
    }
    return small < 2 * degree ? WideBall{MathError::not_implemented} : finished(sum, largest);
}

// With zeta = s + i t and w = x + i y the phase is Re zeta^3 + z |zeta|^2 + Re(conj(w) zeta), and
// int int zeta^a conj(zeta)^b exp(i Re zeta^3) ds dt is 0 unless a - b = 3 k, and for that
// (2 pi / 3) i^|k| 2^(s-1) Gamma((|k| + s) / 2) / Gamma(1 + (|k| - s) / 2), s = (a + b + 2) / 3.
auto elliptic(const WideReal& x, const WideReal& y, const WideReal& z) -> WideBall {
    constexpr std::size_t kRows = 2200;
    constexpr std::size_t kColumns = 400;
    // The recurrence for the inner sums loses some bits more than a sum.
    constexpr std::int64_t kEllipticKept = kKept - 30;
    // Gamma(t), Gamma(t) sin(pi t) / pi and 2^(2 N / 3) for t = (N + 1) / 3.
    std::vector<WideReal> gammas;
    std::vector<WideReal> reflected;
    std::vector<WideReal> powers{wide(1.0)};
    const WideReal third = WideReal::ratio(1, 3);
    const WideReal step = wide_exp(wide_ln2() * third);
    std::array<WideReal, 3> gamma{gamma_of(third), gamma_of(third.scaled(1)), wide(1.0)};
    const WideReal sine = wide_sqrt(wide(3.0)).scaled(-1) / wide_pi();
    for (std::size_t n = 0; n < kRows + 3 * kColumns; ++n) {
        WideReal& g = gamma.at(n % 3);
        const std::size_t turns = n / 3;
        const WideReal sign = n % 3 == 2 ? WideReal{} : turns % 2 == 0 ? sine : -sine;
        reflected.push_back(g * sign);
        gammas.push_back(g);
        g *= third * wide(static_cast<double>(n) + 1.0);
        powers.push_back(powers.back() * step * step);
    }
    const WideReal quarter = (x * x + y * y).scaled(-2);
    const WideComplex w{x, y};
    const WideComplex cube = w * w * w;
    WideComplex turned{1.0};
    // 1 / (3 k)!, and 2^k from 2^(s - 1) = 2^((2 N - 1) / 3) 2^k, with the 2^(-3 k) of the powers of w / 2.
    WideReal over{1.0};
    WideComplex sum;
    std::int64_t largest = kNothing;
    int small = 0;
    for (int k = 0; k < static_cast<int>(kColumns) && small < 2; ++k) {
        const WideReal real_part = k == 0 ? wide(1.0) : turned.re.scaled(1);
        const std::int64_t factor_size = turned.exponent() + 1 - 2 * k;
        // c_N = sum over q of i^q a_q z^(N - q) / (N - q)! with a_q = over (quarter)^q / (q! (3 k + 1)_q): the
        // coefficients of exp(z t) times a solution of t B'' + (3 k + 1) B' = i quarter B. `bound_now` is the same
        // sum of the absolute values.
        const double first = 3.0 * k + 1.0;
        WideComplex before;
        WideComplex now{over};
        WideReal bound_before;
        WideReal bound_now = over;
        WideComplex inner;
        std::int64_t inner_size = kNothing;
        int quiet = 0;
        for (const auto& [n, high, g, power, sign] : std::views::zip(std::views::iota(0uz, kRows), gammas | std::views::drop(3 * k), gammas, powers, reflected)) {
            const auto nn = static_cast<double>(n);
            // Gamma(t + k) / Gamma(1 - t)
            const WideReal common = high * power;
            WideComplex part = now * WideComplex{common * sign};
            std::ranges::for_each(std::views::iota(0uz, n % 4), [&](std::size_t) { part = WideComplex{-part.im, part.re}; });
            inner += part;
            const std::int64_t here = bound_now.is_zero() ? kNothing : bound_now.exponent() + (common * g).exponent();
            inner_size = std::max(inner_size, here);
            // The bounds grow to one maximum and fall from there, so that a small one ends the sum only behind it.
            quiet = here < inner_size && here < std::max(inner_size, largest - factor_size) - kEllipticKept - 20 ? quiet + 1 : 0;
            if (quiet == 6) {
                break;
            }
            const WideReal divisor = wide(nn + 1.0) * wide(nn + first);
            const WideReal along = z * wide(2.0 * nn + first);
            const WideComplex next = (WideComplex{along, quarter} * now - WideComplex{z * z} * before) * WideComplex{wide(1.0) / divisor};
            before = std::exchange(now, next);
            const WideReal bound_next = ((along.abs() + quarter) * bound_now - z * z * bound_before) / divisor;
            bound_before = std::exchange(bound_now, bound_next);
        }
        if (quiet < 6) {
            return WideBall{MathError::not_implemented};
        }
        sum += WideComplex{real_part.scaled(-2 * k)} * inner;
        const std::int64_t here = turned.is_zero() ? kNothing : inner_size + factor_size;
        largest = std::max(largest, here);
        small = here < largest - kEllipticKept - 20 ? small + 1 : 0;
        turned *= cube;
        over /= wide(3.0 * k + 1.0) * wide(3.0 * k + 2.0) * wide(3.0 * k + 3.0);
        if (largest > 4 * kKept) {
            return WideBall{MathError::not_implemented};
        }
    }
    const WideReal factor = wide_pi().scaled(1) * third / step;
    return small < 2 ? WideBall{MathError::not_implemented} : WideBall{sum, largest - kEllipticKept} * WideBall{WideComplex{factor}, -500};
}

// The derivatives V_0 and V_1 of Psi_1 at x with bounds for the sizes of their terms: the derivative of order p at 0
// is (2/3) Gamma((p + 1) / 3) cos((pi / 2) ((p + 1) / 3 + p)).
struct Derivatives {
    WideReal value;
    WideReal bound;
};
auto fold(const WideReal& x) -> std::pair<Derivatives, Derivatives> {
    const WideReal third = WideReal::ratio(1, 3);
    const auto at_zero = [&](int p) {
        return p % 3 == 2 ? WideReal{} : (gamma_of(third * wide(p + 1.0)) * third).scaled(1) * wide_sincos_pi((third * wide(p + 1.0) + wide(p)).scaled(-1)).cos;
    };
    // V'' = (x / 3) V: the coefficients of V in powers of x satisfy c_(n+3) = c_n / (3 (n + 3) (n + 2)).
    std::array<WideReal, 3> c{at_zero(0), at_zero(1), WideReal{}};
    Derivatives value;
    Derivatives slope;
    WideReal power{1.0};
    WideReal before;
    int small = 0;
    for (std::size_t n = 0; n < kMostTerms && small < 6; ++n) {
        WideReal& here = c.at(n % 3);
        const auto m = static_cast<double>(n);
        const WideReal term = here * power;
        const WideReal derivative = here * before * wide(m);
        value.value += term;
        value.bound += term.abs();
        slope.value += derivative;
        slope.bound += derivative.abs();
        small = term.exponent() < value.bound.exponent() - 520 && derivative.exponent() < slope.bound.exponent() - 520 ? small + 1 : 0;
        here = here / (wide(3.0) * wide(m + 3.0) * wide(m + 2.0));
        before = std::exchange(power, power * x);
    }
    return {value, slope};
}

// sum over c of (-i z)^c / c! V_c(x) V_c(y), where V_c is the derivative of order c of Psi_1, which has
// 3 V_(c+2) = x V_c + c V_(c-1).
auto hyperbolic(const WideReal& x, const WideReal& y, const WideReal& z) -> WideBall {
    const WideReal third = WideReal::ratio(1, 3);
    struct Row {
        WideReal x;
        std::array<Derivatives, 3> last;  // of the orders c - 1, c, c + 1
    };
    const auto start = [&](const WideReal& at) {
        const auto [value, slope] = fold(at);
        return Row{at, {Derivatives{}, value, slope}};
    };
    std::array rows{start(x), start(y)};
    WideComplex power{1.0};
    WideComplex sum;
    std::int64_t largest = kNothing;
    int small = 0;
    for (std::size_t c = 0; c < kMostTerms && small < 6; ++c) {
        const auto& [first, second] = rows;
        sum += power * WideComplex{first.last.at(1).value * second.last.at(1).value};
        const std::int64_t size = power.is_zero() ? kNothing : power.exponent() + first.last.at(1).bound.exponent() + second.last.at(1).bound.exponent();
        largest = std::max(largest, size);
        small = size < largest - kKept - 20 ? small + 1 : 0;
        const auto order = static_cast<double>(c);
        for (Row& r : rows) {
            auto& [before, now, next] = r.last;
            const Derivatives after{(r.x * now.value + wide(order) * before.value) * third, (r.x.abs() * now.bound + wide(order) * before.bound) * third};
            before = std::exchange(now, std::exchange(next, after));
        }
        power *= WideComplex{WideReal{}, -z / wide(order + 1.0)};
        if (largest > 4 * kKept) {
            return WideBall{MathError::not_implemented};
        }
    }
    return small < 6 ? WideBall{MathError::not_implemented} : finished(sum, largest);
}

auto umbilic(Umbilic kind, const WideReal& x, const WideReal& y, const WideReal& z) -> WideBall {
    return kind == Umbilic::elliptic ? elliptic(x, y, z) : hyperbolic(x, y, z);
}
auto finite(std::span<const double> x) -> bool {
    return std::ranges::all_of(x, [](double v) { return std::isfinite(v); });
}
constexpr std::size_t kMostVariables = 16;

}  // namespace

auto cuspoid_integral(std::span<const double> x, double k) -> Result<Complex> {
    if (!finite(x) || !std::isfinite(k) || k <= 0.0) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (x.size() > kMostVariables) {
        return make_error<Complex>(MathError::not_implemented);
    }
    // 36.2.12: t = k^(-1/(K+2)) u.
    const WideReal over = WideReal::ratio(1, static_cast<std::int64_t>(x.size()) + 2);
    const auto power = [&](const WideReal& e) { return k == 1.0 ? wide(1.0) : wide_pow(wide(k), e); };
    std::vector<WideReal> scaled;
    for (const auto& [m, v] : x | std::views::enumerate) {
        scaled.push_back(wide(v) * power(wide(1.0) - over * wide(m + 1.0)));
    }
    return (cuspoid(scaled) * WideBall{WideComplex{power(wide(0.5) - over)}, power(wide(0.5) - over).exponent() - 480}).rounded();
}
auto cuspoid_integral(std::span<const double> x) -> Result<Complex> { return cuspoid_integral(x, 1.0); }
auto pearcey_integral(double x, double y) -> Result<Complex> { return cuspoid_integral(std::array{y, x}, 1.0); }

auto umbilic_integral(Umbilic kind, double x, double y, double z, double k) -> Result<Complex> {
    if (!finite(std::array{x, y, z}) || !std::isfinite(k) || k <= 0.0 || (kind != Umbilic::elliptic && kind != Umbilic::hyperbolic)) {
        return make_error<Complex>(MathError::domain_error);
    }
    if (std::max({std::abs(x), std::abs(y), std::abs(z)}) > 1e6 || k > 1e6) {
        return make_error<Complex>(MathError::not_implemented);
    }
    // 36.2.13: s = k^(-1/3) u.
    const WideReal root = k == 1.0 ? wide(1.0) : wide_pow(wide(k), WideReal::ratio(1, 3));
    return (umbilic(kind, wide(x) * root * root, wide(y) * root * root, wide(z) * root) * WideBall{WideComplex{root}, root.exponent() - 480}).rounded();
}
auto umbilic_integral(Umbilic kind, double x, double y, double z) -> Result<Complex> { return umbilic_integral(kind, x, y, z, 1.0); }

}  // namespace nimblecas
