// Windows and IIR design of nimblecas.filters.
// @author Olumuyiwa Oluwasanmi

module nimblecas.filters;

import std;
import nimblecas.core;
import nimblecas.transforms;

namespace nimblecas::filters {
namespace {

using Complex = std::complex<double>;
using CVector = std::vector<Complex>;
using RVector = std::vector<double>;

constexpr double kPi = std::numbers::pi;
constexpr double kEps = std::numeric_limits<double>::epsilon();
constexpr std::size_t kMaxWindow = std::size_t{1} << 20U;
constexpr std::size_t kMaxOrder = 64;
constexpr std::size_t kMaxBessel = 40;
const Complex kI{0.0, 1.0};

[[nodiscard]] auto finite(double v) -> bool { return std::isfinite(v); }
[[nodiscard]] auto finite(Complex v) -> bool {
    return std::isfinite(v.real()) && std::isfinite(v.imag());
}
template <class Range>
[[nodiscard]] auto all_finite(const Range& values) -> bool {
    return std::ranges::all_of(values, [](const auto& v) { return finite(v); });
}
[[nodiscard]] auto finite_zpk(const Zpk& f) -> bool {
    return all_finite(f.zeros) && all_finite(f.poles) && finite(f.gain);
}

// --- Windows -------------------------------------------------------------------

// n points of shape(position), position running over [-1, 1].
template <class Shape>
[[nodiscard]] auto sampled(std::size_t n, Shape shape) -> Result<RVector> {
    if (n == 0) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (n > kMaxWindow) {
        return make_error<RVector>(MathError::not_implemented);
    }
    RVector w(n, 1.0);
    if (n == 1) {
        return w;
    }
    const auto last = static_cast<double>(n - 1);
    for (std::size_t i = 0; i < n; ++i) {
        w[i] = shape((2.0 * static_cast<double>(i) - last) / last);
    }
    return w;
}

// sum_k a_k cos(k pi u), the symmetric form of sum_k (-1)^k a_k cos(2 pi k i / (n-1)).
[[nodiscard]] auto cosine_sum(std::size_t n, std::span<const double> a) -> Result<RVector> {
    return sampled(n, [a](double u) {
        double sum = 0.0;
        for (std::size_t k = 0; k < a.size(); ++k) {
            sum += a[k] * std::cos(static_cast<double>(k) * kPi * u);
        }
        return sum;
    });
}

// The modified Bessel function I0 by its series, whose terms are all positive.
[[nodiscard]] auto bessel_i0(double x) -> double {
    const double q = 0.25 * x * x;
    double term = 1.0;
    double sum = 1.0;
    for (int k = 1; k < 2000 && term > 0.25 * kEps * sum; ++k) {
        term *= q / (static_cast<double>(k) * static_cast<double>(k));
        sum += term;
    }
    return sum;
}

// --- Prolate sequences -----------------------------------------------------------

struct Tridiagonal {
    RVector diagonal;
    RVector off;  // off[i] couples i and i+1
};

// The number of eigenvalues below x, from the signs of the Sturm sequence.
[[nodiscard]] auto count_below(const Tridiagonal& t, double x) -> std::size_t {
    std::size_t count = 0;
    double q = 1.0;
    double coupling = 0.0;
    for (std::size_t i = 0; i < t.diagonal.size(); ++i) {
        q = t.diagonal[i] - x - coupling / q;
        if (q == 0.0) {
            q = -1e-300;
        }
        count += q < 0.0 ? 1U : 0U;
        coupling = i < t.off.size() ? t.off[i] * t.off[i] : 0.0;
    }
    return count;
}

// Solves (T - shift) x = rhs by elimination with partial pivoting.
[[nodiscard]] auto solve_shifted(const Tridiagonal& t, double shift, RVector rhs) -> RVector {
    const std::size_t n = t.diagonal.size();
    RVector diag(n);
    RVector up(t.off);
    RVector up2(n, 0.0);
    up.resize(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        diag[i] = t.diagonal[i] - shift;
    }
    for (std::size_t i = 0; i + 1 < n; ++i) {
        const std::size_t next = i + 1;
        double below = t.off[i];
        if (std::abs(below) > std::abs(diag[i])) {
            std::swap(diag[i], below);
            std::swap(up[i], diag[next]);
            std::swap(up2[i], up[next]);
            std::swap(rhs[i], rhs[next]);
        }
        if (diag[i] == 0.0) {
            diag[i] = 1e-300;
        }
        const double m = below / diag[i];
        diag[next] -= m * up[i];
        up[next] -= m * up2[i];
        rhs[next] -= m * rhs[i];
    }
    for (std::size_t i = n; i-- > 0;) {
        double v = rhs[i];
        if (i + 1 < n) {
            v -= up[i] * rhs.at(i + 1);
        }
        if (i + 2 < n) {
            v -= up2[i] * rhs.at(i + 2);
        }
        rhs[i] = v / (diag[i] == 0.0 ? 1e-300 : diag[i]);
    }
    return rhs;
}

auto normalise(RVector& v) -> void {
    double largest = 0.0;
    for (double e : v) {
        largest = std::max(largest, std::abs(e));
    }
    double sum = 0.0;
    for (double& e : v) {
        e /= largest;
        sum += e * e;
    }
    std::ranges::for_each(v, [root = std::sqrt(sum)](double& e) { e /= root; });
}

// --- Polynomial helpers ----------------------------------------------------------

[[nodiscard]] auto product_of_differences(Complex s, std::span<const Complex> roots) -> Complex {
    Complex p{1.0, 0.0};
    for (const Complex& r : roots) {
        p *= s - r;
    }
    return p;
}

// --- Elliptic functions of Orfanidis, by the descending Landen sequence -----------

struct Modulus {
    double k;
    double complement;
};

[[nodiscard]] auto landen(Modulus m) -> RVector {
    RVector v;
    for (int i = 0; i < 40 && m.k > 1e-16; ++i) {
        const double s = m.k / (1.0 + m.complement);
        m = {s * s, 2.0 * std::sqrt(m.complement) / (1.0 + m.complement)};
        v.push_back(m.k);
    }
    return v;
}

// cd(u K, k) from cos(u pi / 2), or sn from the sine.
[[nodiscard]] auto ascend(Complex w, const RVector& v) -> Complex {
    for (double k : v | std::views::reverse) {
        w = (1.0 + k) * w / (1.0 + k * w * w);
    }
    return w;
}
[[nodiscard]] auto cde(Complex u, const RVector& v) -> Complex {
    return ascend(std::cos(u * (0.5 * kPi)), v);
}
[[nodiscard]] auto sne(Complex u, const RVector& v) -> Complex {
    return ascend(std::sin(u * (0.5 * kPi)), v);
}
// The u with sn(u K, k) = w.
[[nodiscard]] auto asne(Complex w, Modulus m) -> Complex {
    double previous = m.k;
    for (double k : landen(m)) {
        w = 2.0 * w / ((1.0 + k) * (1.0 + std::sqrt(1.0 - w * w * previous * previous)));
        previous = k;
    }
    return 1.0 - std::acos(w) * (2.0 / kPi);
}

// --- Prototypes ------------------------------------------------------------------

[[nodiscard]] auto butterworth_prototype(std::size_t n) -> Zpk {
    Zpk f;
    for (std::size_t i = 0; i < n; ++i) {
        const double theta = kPi * (static_cast<double>(2 * i + 1) / static_cast<double>(2 * n));
        f.poles.emplace_back(2 * i + 1 == n ? Complex{-1.0, 0.0}
                                            : Complex{-std::sin(theta), std::cos(theta)});
    }
    return f;
}

// Poles on an ellipse, shared by both Chebyshev types.
[[nodiscard]] auto chebyshev_poles(std::size_t n, double eps) -> CVector {
    const double mu = std::asinh(1.0 / eps) / static_cast<double>(n);
    CVector poles;
    for (std::size_t i = 0; i < n; ++i) {
        const double theta = kPi * (static_cast<double>(2 * i + 1) / static_cast<double>(2 * n));
        const double im = 2 * i + 1 == n ? 0.0 : std::cosh(mu) * std::cos(theta);
        poles.emplace_back(-std::sinh(mu) * std::sin(theta), im);
    }
    return poles;
}

[[nodiscard]] auto set_dc_gain(Zpk f, double dc) -> Zpk {
    const Complex ratio = product_of_differences(Complex{}, f.poles) /
                          product_of_differences(Complex{}, f.zeros);
    f.gain = dc * ratio.real();
    return f;
}

[[nodiscard]] auto ripple_epsilon(double db) -> double {
    return std::sqrt(std::expm1(db * std::numbers::ln10 / 10.0));
}

[[nodiscard]] auto chebyshev1_prototype(std::size_t n, double rp) -> Zpk {
    Zpk f{.zeros = {}, .poles = chebyshev_poles(n, ripple_epsilon(rp)), .gain = 1.0};
    return set_dc_gain(std::move(f), n % 2 == 0 ? std::pow(10.0, -rp / 20.0) : 1.0);
}

[[nodiscard]] auto chebyshev2_prototype(std::size_t n, double rs) -> Zpk {
    Zpk f;
    for (const Complex& p : chebyshev_poles(n, 1.0 / ripple_epsilon(rs))) {
        f.poles.push_back(1.0 / p);
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (2 * i + 1 != n) {
            const double theta = kPi * (static_cast<double>(2 * i + 1) / static_cast<double>(2 * n));
            f.zeros.emplace_back(0.0, 1.0 / std::cos(theta));
        }
    }
    return set_dc_gain(std::move(f), 1.0);
}

[[nodiscard]] auto agm(double a, double b) -> double {
    for (int i = 0; i < 60 && std::abs(a - b) > 2.0 * kEps * a; ++i) {
        const double mean = 0.5 * (a + b);
        b = std::sqrt(a * b);
        a = mean;
    }
    return a;
}
// K(k') / K(k) for the modulus k, from K(k) = pi / (2 agm(1, k')).
[[nodiscard]] auto period_ratio(double k) -> double {
    return agm(1.0, std::sqrt((1.0 - k) * (1.0 + k))) / agm(1.0, k);
}

// The modulus k from q = exp(-pi K'/K), for small k, where the root of 1 - k'^2 would lose its digits: 4 sqrt(q) prod ((1 +
// q^(2j)) / (1 + q^(2j-1)))^4 (DLMF 20.9.1, 20.5).
[[nodiscard]] auto modulus_of_nome(double q) -> double {
    double product = 1.0;
    double odd = q;
    while (odd > 1e-18) {
        const double even = odd * q;
        product *= (1.0 + even) / (1.0 + odd);
        odd = even * q;
    }
    const double square = product * product;
    return 4.0 * std::sqrt(q) * square * square;
}

[[nodiscard]] auto elliptic_prototype(std::size_t n, double rp, double rs) -> Result<Zpk> {
    const double ep = ripple_epsilon(rp);
    const double es = ripple_epsilon(rs);
    const double k1 = ep / es;
    if (!(k1 < 1.0) || !(k1 > 1e-150)) {
        return make_error<Zpk>(MathError::domain_error);
    }
    const Modulus m1{k1, std::sqrt((1.0 - k1) * (1.0 + k1))};
    const std::size_t pairs = n / 2;
    const auto order = static_cast<double>(n);
    // The degree equation, solved for the complementary modulus.
    const Modulus dual{m1.complement, m1.k};
    const RVector vd = landen(dual);
    double kp = std::pow(dual.k, order);
    for (std::size_t i = 0; i < pairs; ++i) {
        const double s = sne(static_cast<double>(2 * i + 1) / order, vd).real();
        kp *= s * s * s * s;
    }
    const Modulus m{kp > 0.5 ? modulus_of_nome(std::exp(-kPi * period_ratio(k1) / order)) : std::sqrt((1.0 - kp) * (1.0 + kp)), kp};
    const RVector v = landen(m);
    // The poles are i cd(u - i v, k) with sn(i n v K1, k1) = i / ep. For a small ripple this lies near a pole of cd. Then the
    // argument is counted from there: cd(z + i K', k) = 1 / (k cd(z, k)), and i n v becomes the place where sn is i es.
    const bool shifted = 1.0 / ep > es;
    const double v0 = (-kI * asne(kI * (shifted ? es : 1.0 / ep), m1) / order).real();
    Zpk f;
    for (std::size_t i = 0; i < pairs; ++i) {
        const double u = static_cast<double>(2 * i + 1) / order;
        const double zeta = cde(u, v).real();
        const Complex zero = kI / (m.k * zeta);
        const Complex pole = shifted ? kI / (m.k * cde(u + kI * v0, v)) : kI * cde(u - kI * v0, v);
        f.zeros.insert(f.zeros.end(), {zero, std::conj(zero)});
        f.poles.insert(f.poles.end(), {pole, std::conj(pole)});
    }
    if (n % 2 == 1) {
        f.poles.emplace_back((shifted ? -kI / (m.k * sne(kI * v0, v)) : kI * sne(kI * v0, v)).real(), 0.0);
    }
    f = set_dc_gain(std::move(f), n % 2 == 0 ? std::pow(10.0, -rp / 20.0) : 1.0);
    return f;
}

// theta_n(x), the reverse Bessel polynomial, and its derivative theta_n - x theta_{n-1}, by
// theta_n = (2n-1) theta_{n-1} + x^2 theta_{n-2}. Returns theta_n / theta_n'.
[[nodiscard]] auto bessel_step(std::size_t n, Complex x) -> Complex {
    Complex before{1.0, 0.0};
    Complex current = x + 1.0;
    for (std::size_t k = 2; k <= n; ++k) {
        const Complex next = static_cast<double>(2 * k - 1) * current + x * x * before;
        before = current;
        current = next;
    }
    return current / (current - x * before);
}

// The roots of theta_n by the Aberth iteration.
[[nodiscard]] auto bessel_roots(std::size_t n) -> Result<CVector> {
    CVector z(n);
    const auto order = static_cast<double>(n);
    for (std::size_t i = 0; i < n; ++i) {
        const double a = kPi * (0.5 + (static_cast<double>(i) + 0.5) / order);
        z[i] = std::polar(0.7 * order, a);
    }
    for (int iteration = 0; iteration < 500; ++iteration) {
        double change = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            const Complex newton = bessel_step(n, z[i]);
            Complex others{};
            for (std::size_t j = 0; j < n; ++j) {
                if (j != i) {
                    others += 1.0 / (z[i] - z[j]);
                }
            }
            const Complex step = newton / (1.0 - newton * others);
            z[i] -= step;
            change = std::max(change, std::abs(step) / std::abs(z[i]));
        }
        if (change < 1e-13) {
            return z;
        }
    }
    return make_error<CVector>(MathError::not_converged);
}

// Butterworth-like normalization: |H(i)| = 1 / sqrt(2).
[[nodiscard]] auto bessel_prototype(std::size_t n) -> Result<Zpk> {
    if (n > kMaxBessel) {
        return make_error<Zpk>(MathError::not_implemented);
    }
    return bessel_roots(n).and_then([&](auto roots) -> Result<Zpk> {
        Zpk f = set_dc_gain({.zeros = {}, .poles = std::move(roots), .gain = 1.0}, 1.0);
        const auto magnitude = [&f](double w) {
            double m = f.gain;
            for (const Complex& p : f.poles) {
                m /= std::abs(Complex{0.0, w} - p);
            }
            return std::abs(m);
        };
        double low = 0.0;
        double high = 1.0;
        while (magnitude(high) > std::numbers::sqrt2 / 2.0 && high < 1e6) {
            high *= 2.0;
        }
        for (int i = 0; i < 100; ++i) {
            const double mid = 0.5 * (low + high);
            (magnitude(mid) > std::numbers::sqrt2 / 2.0 ? low : high) = mid;
        }
        // Keep conjugates exact, then move the half-power point to 1.
        std::ranges::for_each(f.poles, [high](Complex& p) {
            p /= high;
            if (std::abs(p.imag()) < 1e-10) {
                p = {p.real(), 0.0};
            }
        });
        return set_dc_gain(std::move(f), 1.0);
    });
}

// Frequency transformations: the excess of poles over zeros is where zeros at infinity go.
[[nodiscard]] auto excess(const Zpk& f) -> std::optional<std::size_t> {
    if (f.zeros.size() > f.poles.size() || f.poles.size() > 4 * kMaxOrder) {
        return std::nullopt;
    }
    return f.poles.size() - f.zeros.size();
}

[[nodiscard]] auto checked(Zpk f) -> Result<Zpk> {
    if (!finite_zpk(f)) {
        return make_error<Zpk>(MathError::overflow);
    }
    return f;
}

[[nodiscard]] auto transformable(const Zpk& f, double frequency) -> bool {
    return finite_zpk(f) && excess(f) && finite(frequency) && frequency > 0.0;
}

// s -> (s^2 + centre^2) / (bandwidth s), or its reciprocal: each root r splits into two.
[[nodiscard]] auto split(std::span<const Complex> roots, double centre, double bandwidth,
                         bool invert) -> CVector {
    CVector out;
    for (const Complex& r : roots) {
        const Complex half = invert ? 0.5 * bandwidth / r : 0.5 * bandwidth * r;
        const Complex root = std::sqrt(half * half - centre * centre);
        // The larger root directly, the other from their product, to avoid cancellation.
        const Complex big = std::real(half * std::conj(root)) >= 0.0 ? half + root : half - root;
        out.push_back(big);
        out.push_back(big == Complex{} ? Complex{} : centre * centre / big);
    }
    return out;
}

[[nodiscard]] auto prewarp(double frequency) -> double {
    return 4.0 * std::tan(0.5 * kPi * frequency);
}
[[nodiscard]] auto in_band(double w) -> bool { return finite(w) && w > 0.0 && w < 1.0; }

// --- Order estimation --------------------------------------------------------------

}  // namespace

auto hann_window(std::size_t n) -> Result<RVector> {
    constexpr std::array a{0.5, 0.5};
    return cosine_sum(n, a);
}
auto hamming_window(std::size_t n) -> Result<RVector> {
    constexpr std::array a{0.54, 0.46};
    return cosine_sum(n, a);
}
auto blackman_window(std::size_t n) -> Result<RVector> {
    constexpr std::array a{0.42, 0.5, 0.08};
    return cosine_sum(n, a);
}
auto blackman_harris_window(std::size_t n) -> Result<RVector> {
    constexpr std::array a{0.35875, 0.48829, 0.14128, 0.01168};
    return cosine_sum(n, a);
}
auto nuttall_window(std::size_t n) -> Result<RVector> {
    constexpr std::array a{0.3635819, 0.4891775, 0.1365995, 0.0106411};
    return cosine_sum(n, a);
}
auto flat_top_window(std::size_t n) -> Result<RVector> {
    constexpr std::array a{0.21557895, 0.41663158, 0.277263158, 0.083578947, 0.006947368};
    return cosine_sum(n, a);
}

auto kaiser_window(std::size_t n, double beta) -> Result<RVector> {
    if (!(beta >= 0.0 && beta <= 700.0)) {
        return make_error<RVector>(MathError::domain_error);
    }
    const double scale = bessel_i0(beta);
    return sampled(n, [beta, scale](double u) {
        return bessel_i0(beta * std::sqrt(std::max(0.0, (1.0 - u) * (1.0 + u)))) / scale;
    });
}

auto tukey_window(std::size_t n, double alpha) -> Result<RVector> {
    if (!(alpha >= 0.0 && alpha <= 1.0)) {
        return make_error<RVector>(MathError::domain_error);
    }
    return sampled(n, [alpha](double u) {
        const double edge = 1.0 - std::abs(u);  // 0 at the ends, 1 in the middle
        return edge >= alpha || alpha == 0.0 ? 1.0 : 0.5 * (1.0 - std::cos(kPi * edge / alpha));
    });
}

auto gaussian_window(std::size_t n, double deviation) -> Result<RVector> {
    if (!(deviation > 0.0) || !finite(deviation)) {
        return make_error<RVector>(MathError::domain_error);
    }
    const double half = n == 0 ? 0.0 : 0.5 * static_cast<double>(n - 1);
    return sampled(n, [half, deviation](double u) {
        const double z = u * half / deviation;
        return std::exp(-0.5 * z * z);
    });
}

auto chebyshev_window(std::size_t n, double attenuation_db) -> Result<RVector> {
    if (n == 0 || !(attenuation_db >= 0.0 && attenuation_db <= 300.0)) {
        return make_error<RVector>(MathError::domain_error);
    }
    if (n > (std::size_t{1} << 16U)) {
        return make_error<RVector>(MathError::not_implemented);
    }
    if (n == 1) {
        return RVector{1.0};
    }
    const auto order = static_cast<double>(n - 1);
    const double beta = std::cosh(std::acosh(std::pow(10.0, attenuation_db / 20.0)) / order);
    // Samples of the Chebyshev polynomial on the unit circle are the window's spectrum.
    CVector p(n);
    for (std::size_t k = 0; k < n; ++k) {
        const double angle = kPi * static_cast<double>(k) / static_cast<double>(n);
        const double x = beta * std::cos(angle);
        double value = 0.0;
        if (std::abs(x) <= 1.0) {
            value = std::cos(order * std::acos(x));
        } else {
            value = std::cosh(order * std::acosh(std::abs(x)));
            if (x < 0.0 && (n - 1) % 2 == 1) {
                value = -value;
            }
        }
        p[k] = n % 2 == 1 ? Complex{value, 0.0} : value * std::polar(1.0, angle);
    }
    return transforms::dft(p).and_then([&](const auto& spectrum) -> Result<RVector> {
        const std::size_t half = n % 2 == 1 ? (n + 1) / 2 : n / 2 + 1;
        RVector w;
        for (std::size_t i = half - 1; i >= 1; --i) {
            w.push_back(spectrum[i].real());
        }
        for (std::size_t i = n % 2 == 1 ? 0 : 1; i < half; ++i) {
            w.push_back(spectrum[i].real());
        }
        const double peak = std::ranges::max(w);
        std::ranges::for_each(w, [peak](double& v) { v /= peak; });
        return std::move(w);
    });
}

auto dpss_windows(std::size_t n, double half_bandwidth, std::size_t count) -> Result<Tapers> {
    const auto size = static_cast<double>(n);
    if (n < 2 || count == 0 || count > n || !(half_bandwidth > 0.0 && half_bandwidth < 0.5 * size)) {
        return make_error<Tapers>(MathError::domain_error);
    }
    if (n > 4096) {
        return make_error<Tapers>(MathError::not_implemented);
    }
    const double w = half_bandwidth / size;
    Tridiagonal t;
    for (std::size_t i = 0; i < n; ++i) {
        const double c = 0.5 * (size - 1.0 - 2.0 * static_cast<double>(i));
        t.diagonal.push_back(c * c * std::cos(2.0 * kPi * w));
        if (i + 1 < n) {
            t.off.push_back(0.5 * static_cast<double>(i + 1) * static_cast<double>(n - i - 1));
        }
    }
    const double radius = size * size;
    Tapers out;
    for (std::size_t order = 0; order < count; ++order) {
        // The order'th largest eigenvalue has n - order - 1 eigenvalues below it.
        double low = -radius;
        double high = radius;
        for (int i = 0; i < 200 && high - low > 2.0 * kEps * radius; ++i) {
            const double mid = 0.5 * (low + high);
            (count_below(t, mid) >= n - order ? high : low) = mid;
        }
        RVector v(n);
        for (std::size_t i = 0; i < n; ++i) {
            v[i] = 1.0 + std::sin(static_cast<double>(i + 1) * static_cast<double>(order + 1));
        }
        for (int pass = 0; pass < 4; ++pass) {
            v = solve_shifted(t, 0.5 * (low + high), std::move(v));
            for (const RVector& other : out.tapers) {
                const double dot = std::inner_product(v.begin(), v.end(), other.begin(), 0.0);
                for (std::size_t i = 0; i < n; ++i) {
                    v[i] -= dot * other[i];
                }
            }
            normalise(v);
        }
        double weight = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            weight += order % 2 == 0 ? v[i] : v[i] * (size - 1.0 - 2.0 * static_cast<double>(i));
        }
        if (weight < 0.0) {
            std::ranges::for_each(v, [](double& e) { e = -e; });
        }
        // The concentration is the quadratic form of the sinc kernel.
        double energy = 0.0;
        for (std::size_t lag = 0; lag < n; ++lag) {
            double correlation = 0.0;
            for (std::size_t i = 0; i + lag < n; ++i) {
                correlation += v[i] * v.at(i + lag);
            }
            const auto d = static_cast<double>(lag);
            energy += correlation * (lag == 0 ? 2.0 * w : 2.0 * std::sin(2.0 * kPi * w * d) / (kPi * d));
        }
        if (!all_finite(v) || !finite(energy)) {
            return make_error<Tapers>(MathError::not_converged);
        }
        out.tapers.push_back(std::move(v));
        out.concentrations.push_back(energy);
    }
    return out;
}

auto analog_prototype(Family family, std::size_t order, double passband_ripple_db,
                      double stopband_db) -> Result<Zpk> {
    if (order == 0) {
        return make_error<Zpk>(MathError::domain_error);
    }
    if (order > kMaxOrder) {
        return make_error<Zpk>(MathError::not_implemented);
    }
    const auto usable = [](double db) { return db > 0.0 && db <= 300.0; };
    switch (family) {
        case Family::butterworth: return butterworth_prototype(order);
        case Family::chebyshev1:
            if (!usable(passband_ripple_db)) {
                break;
            }
            return checked(chebyshev1_prototype(order, passband_ripple_db));
        case Family::chebyshev2:
            if (!usable(stopband_db)) {
                break;
            }
            return checked(chebyshev2_prototype(order, stopband_db));
        case Family::elliptic: {
            if (!usable(passband_ripple_db) || !usable(stopband_db) ||
                !(passband_ripple_db < stopband_db)) {
                break;
            }
            auto f = elliptic_prototype(order, passband_ripple_db, stopband_db);
            return f ? checked(std::move(*f)) : f;
        }
        case Family::bessel: return bessel_prototype(order);
    }
    return make_error<Zpk>(MathError::domain_error);
}

auto to_lowpass(const Zpk& prototype, double frequency) -> Result<Zpk> {
    if (!transformable(prototype, frequency)) {
        return make_error<Zpk>(MathError::domain_error);
    }
    Zpk f = prototype;
    const auto scale = [frequency](Complex& r) { r *= frequency; };
    std::ranges::for_each(f.zeros, scale);
    std::ranges::for_each(f.poles, scale);
    f.gain *= std::pow(frequency, static_cast<double>(*excess(prototype)));
    return checked(std::move(f));
}

auto to_highpass(const Zpk& prototype, double frequency) -> Result<Zpk> {
    const auto at_zero = [](Complex r) { return r == Complex{}; };
    if (!transformable(prototype, frequency) || std::ranges::any_of(prototype.zeros, at_zero) ||
        std::ranges::any_of(prototype.poles, at_zero)) {
        return make_error<Zpk>(MathError::domain_error);
    }
    Zpk f = prototype;
    const Complex ratio = product_of_differences(Complex{}, prototype.zeros) /
                          product_of_differences(Complex{}, prototype.poles);
    f.gain *= ratio.real();
    const auto invert = [frequency](Complex& r) { r = frequency / r; };
    std::ranges::for_each(f.zeros, invert);
    std::ranges::for_each(f.poles, invert);
    f.zeros.resize(f.poles.size(), Complex{});
    return checked(std::move(f));
}

auto to_bandpass(const Zpk& prototype, double centre, double bandwidth) -> Result<Zpk> {
    if (!transformable(prototype, centre) || !transformable(prototype, bandwidth)) {
        return make_error<Zpk>(MathError::domain_error);
    }
    const std::size_t degree = *excess(prototype);
    Zpk f{.zeros = split(prototype.zeros, centre, bandwidth, false),
          .poles = split(prototype.poles, centre, bandwidth, false),
          .gain = prototype.gain * std::pow(bandwidth, static_cast<double>(degree))};
    f.zeros.resize(f.zeros.size() + degree, Complex{});
    return checked(std::move(f));
}

auto to_bandstop(const Zpk& prototype, double centre, double bandwidth) -> Result<Zpk> {
    const auto at_zero = [](Complex r) { return r == Complex{}; };
    if (!transformable(prototype, centre) || !transformable(prototype, bandwidth) ||
        std::ranges::any_of(prototype.zeros, at_zero) ||
        std::ranges::any_of(prototype.poles, at_zero)) {
        return make_error<Zpk>(MathError::domain_error);
    }
    const Complex ratio = product_of_differences(Complex{}, prototype.zeros) /
                          product_of_differences(Complex{}, prototype.poles);
    Zpk f{.zeros = split(prototype.zeros, centre, bandwidth, true),
          .poles = split(prototype.poles, centre, bandwidth, true),
          .gain = prototype.gain * ratio.real()};
    for (std::size_t i = 0; i < *excess(prototype); ++i) {
        f.zeros.insert(f.zeros.end(), {Complex{0.0, centre}, Complex{0.0, -centre}});
    }
    return checked(std::move(f));
}

auto bilinear_transform(const Zpk& analog, double rate) -> Result<Zpk> {
    if (!transformable(analog, rate)) {
        return make_error<Zpk>(MathError::domain_error);
    }
    const double twice = 2.0 * rate;
    Zpk f;
    // Factor by factor, so that the gain does not overflow on the way.
    f.gain = analog.gain;
    Complex gain{analog.gain, 0.0};
    for (std::size_t i = 0; i < analog.poles.size(); ++i) {
        const Complex p = analog.poles[i];
        if (p == Complex{twice, 0.0}) {
            return make_error<Zpk>(MathError::undefined_value);
        }
        f.poles.push_back((twice + p) / (twice - p));
        if (i < analog.zeros.size()) {
            const Complex z = analog.zeros[i];
            if (z == Complex{twice, 0.0}) {
                return make_error<Zpk>(MathError::undefined_value);
            }
            f.zeros.push_back((twice + z) / (twice - z));
            gain *= (twice - z) / (twice - p);
        } else {
            f.zeros.emplace_back(-1.0, 0.0);
            gain /= twice - p;
        }
    }
    f.gain = gain.real();
    return checked(std::move(f));
}

auto design_iir(const IirSpec& spec) -> Result<Zpk> {
    const bool pair = spec.band == Band::bandpass || spec.band == Band::bandstop;
    if (!in_band(spec.low) || (pair && (!in_band(spec.high) || !(spec.low < spec.high)))) {
        return make_error<Zpk>(MathError::domain_error);
    }
    return analog_prototype(spec.family, spec.order, spec.passband_ripple_db,
                                      spec.stopband_db).and_then([&](const auto& prototype) -> Result<Zpk> {
        const double low = prewarp(spec.low);
        const double high = pair ? prewarp(spec.high) : 0.0;
        Result<Zpk> analog = make_error<Zpk>(MathError::domain_error);
        switch (spec.band) {
            case Band::lowpass: analog = to_lowpass(prototype, low); break;
            case Band::highpass: analog = to_highpass(prototype, low); break;
            case Band::bandpass:
                analog = to_bandpass(prototype, std::sqrt(low * high), high - low);
                break;
            case Band::bandstop:
                analog = to_bandstop(prototype, std::sqrt(low * high), high - low);
                break;
        }
        if (!analog) {
            return std::move(analog);
        }
        return bilinear_transform(*analog, 2.0).and_then([&](auto digital) -> Result<Zpk> {
            // Closer to the circle than this, rounding decides whether the filter is stable.
            if (std::ranges::any_of(digital.poles,
                                    [](Complex p) { return !(std::abs(p) < 1.0 - 1e-12); })) {
                return make_error<Zpk>(MathError::inexact);
            }
            if (digital.gain == 0.0) {
                return make_error<Zpk>(MathError::inexact);
            }
            return digital;
        });
    });
}

auto iir_order(Family family, Band band, double pass_low, double pass_high, double stop_low,
               double stop_high, double passband_db, double stopband_db) -> Result<OrderEstimate> {
    const bool pair = band == Band::bandpass || band == Band::bandstop;
    if (family == Family::bessel) {
        return make_error<OrderEstimate>(MathError::not_implemented);
    }
    bool ordered = in_band(pass_low) && in_band(stop_low) && passband_db > 0.0 &&
                   passband_db < stopband_db && stopband_db <= 300.0;
    if (ordered) {
        switch (band) {
            case Band::lowpass: ordered = pass_low < stop_low; break;
            case Band::highpass: ordered = stop_low < pass_low; break;
            case Band::bandpass:
                ordered = in_band(pass_high) && in_band(stop_high) && stop_low < pass_low &&
                          pass_low < pass_high && pass_high < stop_high;
                break;
            case Band::bandstop:
                ordered = in_band(pass_high) && in_band(stop_high) && pass_low < stop_low &&
                          stop_low < stop_high && stop_high < pass_high;
                break;
        }
    }
    if (!ordered) {
        return make_error<OrderEstimate>(MathError::domain_error);
    }
    const auto warp = [](double f) { return std::tan(0.5 * kPi * f); };
    const double p0 = warp(pass_low);
    const double s0 = warp(stop_low);
    const double p1 = pair ? warp(pass_high) : 0.0;
    const double s1 = pair ? warp(stop_high) : 0.0;
    // The stopband edge of the equivalent lowpass with passband edge 1.
    const auto through = [&](double s) {
        return std::abs(band == Band::bandpass ? (s * s - p0 * p1) / (s * (p1 - p0))
                                               : s * (p1 - p0) / (s * s - p0 * p1));
    };
    double edge = 0.0;
    switch (band) {
        case Band::lowpass: edge = s0 / p0; break;
        case Band::highpass: edge = p0 / s0; break;
        case Band::bandpass:
        case Band::bandstop: edge = std::min(through(s0), through(s1)); break;
    }
    const double ep = ripple_epsilon(passband_db);
    const double es = ripple_epsilon(stopband_db);
    double needed = 0.0;
    switch (family) {
        case Family::butterworth: needed = std::log(es / ep) / std::log(edge); break;
        case Family::chebyshev1:
        case Family::chebyshev2: needed = std::acosh(es / ep) / std::acosh(edge); break;
        default: needed = period_ratio(ep / es) / period_ratio(1.0 / edge); break;
    }
    if (!(needed <= static_cast<double>(kMaxOrder))) {
        return make_error<OrderEstimate>(MathError::not_implemented);
    }
    const auto order = static_cast<std::size_t>(std::max(1.0, std::ceil(needed)));
    const auto n = static_cast<double>(order);
    // The factor by which the prototype's natural frequency differs from its passband edge.
    double natural = 1.0;
    if (family == Family::butterworth) {
        natural = std::pow(ep, -1.0 / n);
    } else if (family == Family::chebyshev2) {
        natural = std::cosh(std::acosh(es / ep) / n);
    }
    const auto unwarp = [](double w) { return 2.0 / kPi * std::atan(w); };
    OrderEstimate out{.order = order, .low = 0.0, .high = 0.0};
    switch (band) {
        case Band::lowpass: out.low = unwarp(p0 * natural); break;
        case Band::highpass: out.low = unwarp(p0 / natural); break;
        case Band::bandpass:
        case Band::bandstop: {
            // Edges whose product is p0 p1 and whose difference is the scaled width.
            const double width = band == Band::bandpass ? (p1 - p0) * natural : (p1 - p0) / natural;
            const double top = 0.5 * width + std::sqrt(0.25 * width * width + p0 * p1);
            out.low = unwarp(p0 * p1 / top);
            out.high = unwarp(top);
            break;
        }
    }
    return out;
}

auto notch_filter(double frequency, double quality) -> Result<Section> {
    if (!in_band(frequency) || !finite(quality) || !(quality > 0.0)) {
        return make_error<Section>(MathError::domain_error);
    }
    const double w = kPi * frequency;
    const double g = 1.0 / (1.0 + std::tan(0.5 * w / quality));
    if (!(w / quality < kPi) || !(g > 0.0 && g < 1.0)) {
        return make_error<Section>(MathError::domain_error);
    }
    const double c = -2.0 * std::cos(w);
    return Section{g, g * c, g, g * c, 2.0 * g - 1.0};
}

auto peak_filter(double frequency, double quality) -> Result<Section> {
    return notch_filter(frequency, quality).and_then([&](const auto& notch) -> Result<Section> {
        const double g = notch.b0;
        return Section{1.0 - g, 0.0, g - 1.0, notch.a1, notch.a2};
    });
}

}  // namespace nimblecas::filters
