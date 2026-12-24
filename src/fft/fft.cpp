// Implementation of nimblecas.fft.
// @author Olumuyiwa Oluwasanmi

module nimblecas.fft;

import std;
import nimblecas.core;
import nimblecas.railway;

namespace nimblecas {
namespace {

// A length is a power of two iff exactly one bit is set (0 is treated as not-a-power).
[[nodiscard]] auto is_power_of_two(std::size_t n) -> bool {
    return n != 0 && (n & (n - 1)) == 0;
}

constexpr std::size_t kDirectConvolution = 32;
constexpr std::size_t kMaxRadix = 31;

using Complex = std::complex<double>;
using CVector = std::vector<Complex>;

// Smallest power of two >= n (at least 1). Returns MathError::overflow if no power of two
// representable in std::size_t is large enough (the shift would wrap past the top bit).
[[nodiscard]] auto next_power_of_two(std::size_t n) -> Result<std::size_t> {
    std::size_t p = 1;
    while (p < n) {
        if (p > (std::numeric_limits<std::size_t>::max() >> 1U)) {
            return make_error<std::size_t>(MathError::overflow);
        }
        p <<= 1U;
    }
    return p;
}

// The product of two finite numbers, without the search for infinities that operator* makes.
[[nodiscard]] auto times(Complex a, Complex b) -> Complex {
    return {a.real() * b.real() - a.imag() * b.imag(), a.real() * b.imag() + a.imag() * b.real()};
}

// exp(-2 pi i k / n) for k below `count`. Each is the product of a coarse and a fine root, so its error is a
// few units in the last place. In a chain of products with exp(-2 pi i / n) the error grows with k.
[[nodiscard]] auto roots_of_unity(std::size_t n, std::size_t count) -> CVector {
    const std::size_t width = std::size_t{1} << (static_cast<std::size_t>(std::bit_width(count)) / 2U);
    const auto root = [n](std::size_t k) {
        return std::polar(1.0, -2.0 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(n));
    };
    CVector fine(width);
    std::ranges::transform(std::views::iota(std::size_t{0}, width), fine.begin(), root);
    CVector out;
    out.reserve(count + width);
    for (std::size_t start = 0; start < count; start += width) {
        const Complex coarse = root(start);
        std::ranges::transform(fine, std::back_inserter(out), [coarse](Complex z) { return times(coarse, z); });
    }
    out.resize(count);
    return out;
}

// In place, for a length that is a power of two: the entries in bit-reversed order, then log2(n) stages of
// butterflies. `roots` holds exp(-2 pi i k / (stride n)) for all k below stride n / 2 at least.
auto fft_radix2_inplace(std::span<Complex> a, std::span<const Complex> roots, std::size_t stride) -> void {
    const std::size_t n = a.size();
    if (n <= 1) {
        return;
    }
    for (std::size_t i = 1, j = 0; i < n; ++i) {
        std::size_t bit = n >> 1U;
        for (; (j & bit) != 0; bit >>= 1U) {
            j ^= bit;
        }
        j ^= bit;
        if (i < j) {
            std::swap(a[i], a[j]);
        }
    }
    CVector turns;  // the roots of one stage side by side
    turns.reserve(n / 2);
    for (std::size_t half = 1; half < n; half *= 2) {
        const std::size_t step = stride * (n / (2 * half));
        turns.clear();
        for (std::size_t k = 0; k < half; ++k) {
            turns.push_back(roots[k * step]);
        }
        for (std::size_t start = 0; start < n; start += 2 * half) {
            for (auto&& [u, v, w] : std::views::zip(a.subspan(start, half), a.subspan(start + half, half), turns)) {
                const Complex turned = times(v, w);
                v = u - turned;
                u += turned;
            }
        }
    }
}

// The cyclic convolution of two buffers whose common length is a power of two: the inverse transform of the
// product of the transforms. The inverse is the forward transform between two conjugations.
[[nodiscard]] auto cyclic_convolve_pow2(CVector u, CVector v) -> CVector {
    const CVector roots = roots_of_unity(u.size(), std::max<std::size_t>(u.size() / 2, 1));
    fft_radix2_inplace(u, roots, 1);
    fft_radix2_inplace(v, roots, 1);
    std::ranges::transform(u, v, u.begin(), [](Complex a, Complex b) { return std::conj(times(a, b)); });
    fft_radix2_inplace(u, roots, 1);
    const double scale = 1.0 / static_cast<double>(u.size());
    std::ranges::for_each(u, [scale](Complex& z) { z = std::conj(z) * scale; });
    return u;
}

// The transform of a length with a large prime factor, by Bluestein's chirp-z algorithm: with
// k j = (k^2 + j^2 - (k-j)^2)/2 it is a convolution with the chirp exp(pi i j^2/n), done with padding to a
// power of two.
[[nodiscard]] auto dft_bluestein(std::span<const Complex> x) -> Result<CVector> {
    const std::size_t n = x.size();
    return next_power_of_two(2 * n - 1).transform([&](std::size_t m) {
        CVector chirp;  // exp(-pi i j^2/n), with j^2 modulo 2n from (j+1)^2 = j^2 + 2j + 1
        chirp.reserve(n);
        for (std::size_t j = 0, square = 0; j < n; ++j) {
            chirp.push_back(std::polar(1.0, -std::numbers::pi * static_cast<double>(square) / static_cast<double>(n)));
            square = (square + 2 * j + 1) % (2 * n);
        }
        CVector a(m);
        std::ranges::transform(x, chirp, a.begin(), times);
        CVector b(m);  // the conjugate chirp for the indices -(n-1) to n-1, modulo m
        std::ranges::transform(chirp, b.begin(), [](Complex z) { return std::conj(z); });
        std::ranges::transform(chirp | std::views::drop(1), b.rbegin(), [](Complex z) { return std::conj(z); });
        CVector out = cyclic_convolve_pow2(std::move(a), std::move(b));
        out.resize(n);
        std::ranges::transform(out, chirp, out.begin(), times);
        return out;
    });
}

[[nodiscard]] auto smallest_odd_factor(std::size_t n) -> std::size_t {
    for (std::size_t p = 3; p <= kMaxRadix; p += 2) {
        if (n % p == 0) {
            return p;
        }
    }
    return 1;
}

// The transform of any length: decimation in time over the odd prime factors up to 31, then radix 2 for a
// power of two and Bluestein for the rest. `roots` holds the roots of unity of the outermost length.
[[nodiscard]] auto mixed_radix(CVector x, std::span<const Complex> roots) -> Result<CVector> {
    const std::size_t n = x.size();
    if (is_power_of_two(n)) {
        fft_radix2_inplace(x, roots, roots.size() / n);
        return x;
    }
    const std::size_t p = smallest_odd_factor(n);
    if (p == 1) {
        return dft_bluestein(x);
    }
    const std::size_t m = n / p;
    const std::size_t step = roots.size() / n;
    return try_transform(std::views::iota(std::size_t{0}, p),
                         [&](std::size_t start) {
                             CVector part;
                             part.reserve(m);
                             for (std::size_t j = start; j < n; j += p) {
                                 part.push_back(x[j]);
                             }
                             return mixed_radix(std::move(part), roots);
                         })
        .transform([&](const std::vector<CVector>& parts) {
            CVector out(n);
            for (std::size_t k = 0; k < n; ++k) {
                const std::size_t low = k % m;
                Complex sum{};
                std::size_t turn = 0;
                for (const CVector& part : parts) {
                    sum += times(part[low], roots[turn * step]);
                    turn += k;
                    turn -= turn >= n ? n : 0;
                }
                out[k] = sum;
            }
            return out;
        });
}

[[nodiscard]] auto finite(double v) -> bool { return std::isfinite(v); }
[[nodiscard]] auto finite_value(const std::complex<double>& z) -> bool {
    return std::isfinite(z.real()) && std::isfinite(z.imag());
}

[[nodiscard]] auto checked(std::vector<std::complex<double>> v)
    -> Result<std::vector<std::complex<double>>> {
    if (!std::ranges::all_of(v, finite_value)) {
        return make_error<std::vector<std::complex<double>>>(MathError::overflow);
    }
    return v;
}

}  // namespace

auto fft(std::span<const std::complex<double>> x)
    -> Result<std::vector<std::complex<double>>> {
    if (x.empty()) {
        return CVector{};
    }
    if (!std::ranges::all_of(x, finite_value)) {
        return make_error<CVector>(MathError::domain_error);
    }
    const std::size_t n = x.size();
    const bool splits = is_power_of_two(n) || smallest_odd_factor(n) != 1;
    return (splits ? mixed_radix(CVector(x.begin(), x.end()), roots_of_unity(n, n)) : dft_bluestein(x)).and_then(checked);
}

auto ifft(std::span<const std::complex<double>> spectrum)
    -> Result<std::vector<std::complex<double>>> {
    const std::size_t n = spectrum.size();
    if (n == 0) {
        return std::vector<std::complex<double>>{};
    }
    // conj . fft . conj / n — correct for any length, reusing whichever forward path fft picks.
    std::vector<std::complex<double>> conj_in(n);
    for (std::size_t i = 0; i < n; ++i) {
        conj_in[i] = std::conj(spectrum[i]);
    }
    auto forward = fft(conj_in);
    if (!forward) {
        return make_error<std::vector<std::complex<double>>>(forward.error());
    }
    const double inv = 1.0 / static_cast<double>(n);
    std::vector<std::complex<double>> out(n);
    for (std::size_t i = 0; i < n; ++i) {
        out[i] = std::conj((*forward)[i]) * inv;
    }
    return out;
}

auto fft_real(std::span<const double> x)
    -> Result<std::vector<std::complex<double>>> {
    if (x.empty()) {
        return std::vector<std::complex<double>>{};
    }
    std::vector<std::complex<double>> cx(x.size());
    for (std::size_t i = 0; i < x.size(); ++i) {
        cx[i] = std::complex<double>{x[i], 0.0};
    }
    return fft(cx);
}

auto convolve(std::span<const double> a, std::span<const double> b)
    -> Result<std::vector<double>> {
    const std::size_t la = a.size();
    const std::size_t lb = b.size();
    if (la == 0 || lb == 0) {
        return std::vector<double>{};  // convolution with an empty sequence is empty
    }
    const std::size_t out_len = la + lb - 1;
    if (std::min(la, lb) <= kDirectConvolution) {
        // Fewer operations than the transforms, and no rounding for integers.
        if (!std::ranges::all_of(a, finite) || !std::ranges::all_of(b, finite)) {
            return make_error<std::vector<double>>(MathError::domain_error);
        }
        std::vector<double> sums(out_len);
        const auto [longer, shorter] = la < lb ? std::pair{b, a} : std::pair{a, b};
        for (std::size_t i = 0; i < shorter.size(); ++i) {
            const auto part = std::span{sums}.subspan(i, longer.size());
            std::ranges::transform(part, longer, part.begin(), [x = shorter[i]](double sum, double y) { return sum + x * y; });
        }
        return std::ranges::all_of(sums, finite) ? Result<std::vector<double>>{std::move(sums)}
                                                 : make_error<std::vector<double>>(MathError::overflow);
    }
    auto m_res = next_power_of_two(out_len);
    if (!m_res) {
        return make_error<std::vector<double>>(m_res.error());
    }
    const std::size_t m = *m_res;
    // Zero-pad both real inputs into complex buffers of the common power-of-two length m;
    // padding to >= la + lb - 1 makes the cyclic FFT convolution equal the LINEAR one.
    std::vector<std::complex<double>> fa(m, std::complex<double>{0.0, 0.0});
    std::vector<std::complex<double>> fb(m, std::complex<double>{0.0, 0.0});
    if (!std::ranges::all_of(a, finite) || !std::ranges::all_of(b, finite)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    for (std::size_t i = 0; i < la; ++i) {
        fa[i] = std::complex<double>{a[i], 0.0};
    }
    for (std::size_t i = 0; i < lb; ++i) {
        fb[i] = std::complex<double>{b[i], 0.0};
    }
    const auto conv = cyclic_convolve_pow2(std::move(fa), std::move(fb));
    std::vector<double> out(out_len);
    for (std::size_t i = 0; i < out_len; ++i) {
        out[i] = conv[i].real();  // inputs are real, so the result is real up to rounding
    }
    if (!std::ranges::all_of(out, finite)) {
        return make_error<std::vector<double>>(MathError::overflow);
    }
    return out;
}

}  // namespace nimblecas
