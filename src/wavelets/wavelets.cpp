// Implementation of nimblecas.wavelets.
// @author Olumuyiwa Oluwasanmi

module nimblecas.wavelets;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.parallel;

namespace nimblecas::wavelets::detail {

inline constexpr double pi_v = std::numbers::pi;

// Non-negative periodic index: ((a mod n) + n) mod n, returned as an index.
[[nodiscard]] auto pmod(std::int64_t a, std::int64_t n) -> std::size_t {
    const std::int64_t r = ((a % n) + n) % n;
    return static_cast<std::size_t>(r);
}

[[nodiscard]] auto is_power_of_two(std::size_t n) -> bool {
    return n != 0 && (n & (n - 1)) == 0;
}

[[nodiscard]] auto all_finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}
[[nodiscard]] auto usable(std::span<const double> lo, std::span<const double> hi) -> bool {
    return !lo.empty() && lo.size() == hi.size() && all_finite(lo) && all_finite(hi);
}
// The value, or overflow when one of the bands holds no finite number.
template <class T>
[[nodiscard]] auto finite_or_overflow(T value, std::initializer_list<std::span<const double>> bands) -> Result<T> {
    return std::ranges::all_of(bands, all_finite) ? Result<T>{std::move(value)} : make_error<T>(MathError::overflow);
}
// size = rows * cols, without the product, which may not fit.
[[nodiscard]] auto fills(std::size_t size, std::size_t rows, std::size_t cols) -> bool {
    return rows != 0 && cols != 0 && size % cols == 0 && size / cols == rows;
}
// The product of the sides when all are even and positive and it is `size`.
[[nodiscard]] auto even_tensor(std::size_t size, std::span<const std::size_t> shape) -> bool {
    std::size_t rest = size;
    for (const std::size_t side : shape) {
        if (side == 0 || side % 2 != 0 || rest % side != 0) {
            return false;
        }
        rest /= side;
    }
    return size != 0 && !shape.empty() && rest == 1;
}

// One periodic analysis step (convolve + decimate by 2). Requires n even.
// a[i] = sum_k lo[k] x[(2i+k) mod n];  d[i] = sum_k hi[k] x[(2i+k) mod n].
[[nodiscard]] auto analysis_step(std::span<const double> x, std::span<const double> lo,
                                 std::span<const double> hi)
    -> std::pair<std::vector<double>, std::vector<double>> {
    const std::size_t n = x.size();
    const std::size_t L = lo.size();
    const std::size_t m = n / 2;
    std::vector<double> a(m, 0.0);
    std::vector<double> d(m, 0.0);
    for (std::size_t i = 0; i < m; ++i) {
        double sa = 0.0;
        double sd = 0.0;
        for (std::size_t k = 0; k < L; ++k) {
            const std::size_t idx = pmod(static_cast<std::int64_t>(2 * i + k),
                                         static_cast<std::int64_t>(n));
            sa = std::fma(lo[k], x[idx], sa);
            sd = std::fma(hi[k], x[idx], sd);
        }
        a[i] = sa;
        d[i] = sd;
    }
    return {std::move(a), std::move(d)};
}

// The transpose (adjoint / scatter) of analysis_step. For an ORTHONORMAL filter
// bank the analysis operator W is orthogonal (W^T W = I on the DFT grid for even n),
// so this transpose is exactly the inverse — perfect reconstruction to round-off.
[[nodiscard]] auto synthesis_step(std::span<const double> a, std::span<const double> d,
                                  std::span<const double> lo, std::span<const double> hi)
    -> std::vector<double> {
    const std::size_t m = a.size();
    const std::size_t n = 2 * m;
    const std::size_t L = lo.size();
    std::vector<double> x(n, 0.0);
    for (std::size_t i = 0; i < m; ++i) {
        for (std::size_t k = 0; k < L; ++k) {
            const std::size_t idx = pmod(static_cast<std::int64_t>(2 * i + k),
                                         static_cast<std::int64_t>(n));
            x[idx] += lo[k] * a[i] + hi[k] * d[i];
        }
    }
    return x;
}

// Meyer frequency window nu-smoothed magnitude |hat_psi(w)| (phase e^{iw/2} dropped).
[[nodiscard]] auto meyer_window(double w) -> double {
    const double a = std::abs(w);
    const double lo = 2.0 * pi_v / 3.0;
    const double mid = 4.0 * pi_v / 3.0;
    const double hi = 8.0 * pi_v / 3.0;
    if (a < lo || a > hi) {
        return 0.0;
    }
    const auto nu = [](double x) {
        return x * x * x * x * (35.0 - 84.0 * x + 70.0 * x * x - 20.0 * x * x * x);
    };
    if (a <= mid) {
        return std::sin(pi_v / 2.0 * nu(3.0 * a / (2.0 * pi_v) - 1.0));
    }
    return std::cos(pi_v / 2.0 * nu(3.0 * a / (4.0 * pi_v) - 1.0));
}

// The transform at one scale. undefined_value when psi gives something that is no finite number.
[[nodiscard]] auto cwt_row(std::span<const double> signal, double a, const std::function<std::complex<double>(double)>& psi)
    -> Result<std::vector<std::complex<double>>> {
    if (!(a > 0.0) || !std::isfinite(a)) {
        return make_error<std::vector<std::complex<double>>>(MathError::domain_error);
    }
    const double factor = 1.0 / std::sqrt(a);
    std::vector<std::complex<double>> row(signal.size());
    for (std::size_t b = 0; b < row.size(); ++b) {
        std::complex<double> sum;
        for (std::size_t t = 0; const double x : signal) {
            sum += x * std::conj(psi((static_cast<double>(t++) - static_cast<double>(b)) / a));
        }
        row[b] = factor * sum;
        if (!std::isfinite(row[b].real()) || !std::isfinite(row[b].imag())) {
            return make_error<std::vector<std::complex<double>>>(MathError::undefined_value);
        }
    }
    return row;
}

}  // namespace nimblecas::wavelets::detail

namespace nimblecas::wavelets {

auto haar_dwt(std::span<const Rational> signal) -> Result<HaarLevel> {
    const std::size_t n = signal.size();
    if (n == 0 || (n % 2) != 0) {
        return make_error<HaarLevel>(MathError::domain_error);  // need a non-empty even length
    }
    HaarLevel out;
    out.approx.reserve(n / 2);
    out.detail.reserve(n / 2);
    return try_for_each(std::views::iota(0UZ, n / 2), [&](std::size_t i) -> Result<void> {
        return signal[2 * i].add(signal[2 * i + 1]).and_then([&](const auto& s) -> Result<void> {
            return signal[2 * i].subtract(signal[2 * i + 1]).transform([&](const auto& d) {
                out.approx.push_back(s);
                out.detail.push_back(d);
            });
        });
    }).and_then([&]() -> Result<HaarLevel> { return std::move(out); });
}

auto haar_idwt(std::span<const Rational> approx, std::span<const Rational> detail)
    -> Result<std::vector<Rational>> {
    if (approx.size() != detail.size()) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    const Rational two = Rational::from_int(2);
    const std::size_t m = approx.size();
    std::vector<Rational> x(2 * m);
    return try_for_each(std::views::iota(0UZ, m), [&](std::size_t i) -> Result<void> {
        // = 2 x[2i]
        return approx[i].add(detail[i]).and_then([&](const auto& sum) -> Result<void> {
            // = 2 x[2i+1]
            return approx[i].subtract(detail[i]).and_then([&](const auto& diff) -> Result<void> {
                return sum.divide(two).and_then([&](const auto& lo) -> Result<void> {
                    return diff.divide(two).transform([&](const auto& hi) {
                        x[2 * i] = lo;
                        x[2 * i + 1] = hi;
                    });
                });
            });
        });
    }).and_then([&]() -> Result<std::vector<Rational>> { return std::move(x); });
}

auto haar_dwt_multi(std::span<const Rational> signal, std::size_t levels)
    -> Result<HaarDecomposition> {
    if (levels == 0 || signal.empty()) {
        return make_error<HaarDecomposition>(MathError::domain_error);
    }
    // The signal length must be divisible by 2^levels (each level halves it).
    if (levels >= 63 || (signal.size() % (std::size_t{1} << levels)) != 0) {
        return make_error<HaarDecomposition>(MathError::domain_error);
    }
    HaarDecomposition out;
    std::vector<Rational> current(signal.begin(), signal.end());
    return try_for_each(std::views::iota(0UZ, levels), [&](std::size_t l) -> Result<void> {
        return haar_dwt(current).transform([&](auto lvl) {
            out.details.push_back(std::move(lvl.detail));
            current = std::move(lvl.approx);
        });
    }).and_then([&]() -> Result<HaarDecomposition> {
        out.approx = std::move(current);
        return std::move(out);
    });
}

auto haar_idwt_multi(const HaarDecomposition& decomp)
    -> Result<std::vector<Rational>> {
    std::vector<Rational> current = decomp.approx;
    for (std::size_t l = decomp.details.size(); l-- > 0;) {
        auto rec = haar_idwt(current, decomp.details[l]);
        if (!rec) {
            return rec;
        }
        current = std::move(*rec);
    }
    return current;
}

auto haar_lifting_forward(std::span<const Rational> signal) -> Result<HaarLevel> {
    const std::size_t n = signal.size();
    if (n == 0 || (n % 2) != 0) {
        return make_error<HaarLevel>(MathError::domain_error);
    }
    const Rational two = Rational::from_int(2);
    HaarLevel out;
    out.approx.reserve(n / 2);
    out.detail.reserve(n / 2);
    return try_for_each(std::views::iota(0UZ, n / 2), [&](std::size_t i) -> Result<void> {
        const Rational a = signal[2 * i];
        const Rational b = signal[2 * i + 1];
        // predict: o = b - a
        return b.subtract(a).and_then([&](const Rational& o) {
            // o/2
            return o.divide(two).and_then([&](const auto& half) {
                // update: e = (a + b)/2
                return a.add(half);
            }).and_then([&](const auto& e) {
                // rescale: 2e = a + b
                return e.multiply(two);
            }).and_then([&](const auto& approx) -> Result<void> {
                // rescale: -o = a - b
                return o.negate().transform([&](const auto& detail) {
                    out.approx.push_back(approx);
                    out.detail.push_back(detail);
                });
            });
        });
    }).and_then([&]() -> Result<HaarLevel> { return std::move(out); });
}

auto haar_lifting_inverse(std::span<const Rational> approx,
                                        std::span<const Rational> detail)
    -> Result<std::vector<Rational>> {
    if (approx.size() != detail.size()) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    const Rational two = Rational::from_int(2);
    const std::size_t m = approx.size();
    std::vector<Rational> x(2 * m);
    return try_for_each(std::views::iota(0UZ, m), [&](std::size_t i) -> Result<void> {
        // undo rescale: e = approx/2 = (a+b)/2
        return approx[i].divide(two).and_then([&](const auto& e) -> Result<void> {
            // undo rescale: o = -detail = b - a
            return detail[i].negate().and_then([&](const auto& o) -> Result<void> {
                // o/2
                return o.divide(two).and_then([&](const auto& half) {
                    // undo update: a = e - o/2
                    return e.subtract(half);
                }).and_then([&](const auto& a) -> Result<void> {
                    // undo predict: b = o + a
                    return o.add(a).transform([&](const auto& b) {
                        x[2 * i] = a;
                        x[2 * i + 1] = b;
                    });
                });
            });
        });
    }).and_then([&]() -> Result<std::vector<Rational>> { return std::move(x); });
}

auto dwt(std::span<const double> signal, const FilterBank& fb) -> Result<DwtLevel> {
    const std::size_t n = signal.size();
    if (n == 0 || (n % 2) != 0 || !detail::usable(fb.analysis_lo, fb.analysis_hi) || !detail::all_finite(signal)) {
        return make_error<DwtLevel>(MathError::domain_error);
    }
    auto [a, d] = detail::analysis_step(signal, fb.analysis_lo, fb.analysis_hi);
    DwtLevel out{.approx = std::move(a), .detail = std::move(d)};
    return detail::finite_or_overflow(out, {out.approx, out.detail});
}

auto idwt(std::span<const double> approx, std::span<const double> detail_band,
                        const FilterBank& fb) -> Result<std::vector<double>> {
    if (approx.size() != detail_band.size() || !detail::usable(fb.synthesis_lo, fb.synthesis_hi) || !detail::all_finite(approx) || !detail::all_finite(detail_band)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const std::vector<double> x = detail::synthesis_step(approx, detail_band, fb.synthesis_lo, fb.synthesis_hi);
    return detail::finite_or_overflow(x, {x});
}

auto dwt_multi(std::span<const double> signal, const FilterBank& fb,
                             std::size_t levels) -> Result<Decomposition> {
    if (levels == 0 || signal.empty()) {
        return make_error<Decomposition>(MathError::domain_error);
    }
    if (levels >= 63 || (signal.size() % (std::size_t{1} << levels)) != 0) {
        return make_error<Decomposition>(MathError::domain_error);
    }
    Decomposition out;
    std::vector<double> current(signal.begin(), signal.end());
    return try_for_each(std::views::iota(0UZ, levels), [&](std::size_t l) -> Result<void> {
        return dwt(current, fb).transform([&](auto lvl) {
            out.details.push_back(std::move(lvl.detail));
            current = std::move(lvl.approx);
        });
    }).and_then([&]() -> Result<Decomposition> {
        out.approx = std::move(current);
        return std::move(out);
    });
}

auto idwt_multi(const Decomposition& decomp, const FilterBank& fb)
    -> Result<std::vector<double>> {
    if (!detail::all_finite(decomp.approx)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> current = decomp.approx;
    for (std::size_t l = decomp.details.size(); l-- > 0;) {
        auto rec = idwt(current, decomp.details[l], fb);
        if (!rec) {
            return rec;
        }
        current = std::move(*rec);
    }
    return current;
}

auto swt(std::span<const double> signal, const FilterBank& fb,
                       std::size_t level) -> Result<SwtLevel> {
    const std::size_t n = signal.size();
    if (n == 0 || level == 0 || level >= 31 || !detail::usable(fb.analysis_lo, fb.analysis_hi) || !detail::all_finite(signal)) {
        return make_error<SwtLevel>(MathError::domain_error);
    }
    const auto dilation = static_cast<std::int64_t>(std::uint64_t{1} << (level - 1));
    const std::size_t L = fb.analysis_lo.size();
    SwtLevel out;
    out.approx.assign(n, 0.0);
    out.detail.assign(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        double sa = 0.0;
        double sd = 0.0;
        for (std::size_t k = 0; k < L; ++k) {
            const std::size_t idx = detail::pmod(
                static_cast<std::int64_t>(i) + static_cast<std::int64_t>(k) * dilation,
                static_cast<std::int64_t>(n));
            sa = std::fma(fb.analysis_lo[k], signal[idx], sa);
            sd = std::fma(fb.analysis_hi[k], signal[idx], sd);
        }
        out.approx[i] = sa;
        out.detail[i] = sd;
    }
    return detail::finite_or_overflow(out, {out.approx, out.detail});
}

auto wavelet_packet(std::span<const double> signal, const FilterBank& fb,
                                  std::size_t level) -> Result<std::vector<std::vector<double>>> {
    if (level == 0 || signal.empty() || level >= 63 || (signal.size() % (std::size_t{1} << level)) != 0) {
        return make_error<std::vector<std::vector<double>>>(MathError::domain_error);
    }
    std::vector<std::vector<double>> bands;
    bands.emplace_back(signal.begin(), signal.end());
    return try_fold(std::views::iota(std::size_t{0}, level), std::move(bands), [&fb](std::vector<std::vector<double>> coarse, std::size_t) {
        std::vector<std::vector<double>> next;
        next.reserve(coarse.size() * 2);
        return try_for_each(coarse, [&](const std::vector<double>& band) {
                   return dwt(band, fb).transform([&next](DwtLevel split) {
                       next.push_back(std::move(split.approx));
                       next.push_back(std::move(split.detail));
                   });
               })
            .transform([&next] { return std::move(next); });
    });
}

auto cdf53_forward(std::span<const double> signal) -> Result<DwtLevel> {
    const std::size_t n = signal.size();
    if (n == 0 || (n % 2) != 0 || !detail::all_finite(signal)) {
        return make_error<DwtLevel>(MathError::domain_error);
    }
    const std::size_t m = n / 2;
    std::vector<double> e(m);
    std::vector<double> o(m);
    for (std::size_t i = 0; i < m; ++i) {
        e[i] = signal[2 * i];
        o[i] = signal[2 * i + 1];
    }
    std::vector<double> d(m);
    for (std::size_t i = 0; i < m; ++i) {
        d[i] = o[i] - 0.5 * (e[i] + e[(i + 1) % m]);  // predict
    }
    std::vector<double> s(m);
    for (std::size_t i = 0; i < m; ++i) {
        s[i] = e[i] + 0.25 * (d[(i + m - 1) % m] + d[i]);  // update
    }
    DwtLevel out{.approx = std::move(s), .detail = std::move(d)};
    return detail::finite_or_overflow(out, {out.approx, out.detail});
}

auto cdf53_inverse(std::span<const double> approx, std::span<const double> detail_band)
    -> Result<std::vector<double>> {
    if (approx.size() != detail_band.size() || !detail::all_finite(approx) || !detail::all_finite(detail_band)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const std::size_t m = approx.size();
    std::vector<double> e(m);
    std::vector<double> o(m);
    for (std::size_t i = 0; i < m; ++i) {
        e[i] = approx[i] - 0.25 * (detail_band[(i + m - 1) % m] + detail_band[i]);  // undo update
    }
    for (std::size_t i = 0; i < m; ++i) {
        o[i] = detail_band[i] + 0.5 * (e[i] + e[(i + 1) % m]);  // undo predict
    }
    std::vector<double> x(2 * m);
    for (std::size_t i = 0; i < m; ++i) {
        x[2 * i] = e[i];
        x[2 * i + 1] = o[i];
    }
    return detail::finite_or_overflow(x, {x});
}

auto biorthogonal_filters(int recon_order, int decon_order) -> Result<FilterBank> {
    if (recon_order == 2 && decon_order == 2) {  // bior2.2 == CDF 5/3
        constexpr double h = 0.35355339059327373;  // 1/(2 sqrt(2))
        constexpr double q = 0.17677669529663687;  // 1/(4 sqrt(2))
        constexpr double t = 1.0606601717798212;   // 3/(2 sqrt(2))
        FilterBank fb;
        fb.analysis_lo = {0.0, -q, h, t, h, -q};
        fb.analysis_hi = {0.0, h, -2.0 * h, h, 0.0, 0.0};
        fb.synthesis_lo = {0.0, h, 2.0 * h, h, 0.0, 0.0};
        fb.synthesis_hi = {0.0, -q, -h, t, -h, -q};
        return fb;
    }
    return make_error<FilterBank>(MathError::not_implemented);
}

auto morlet(double t, double omega0) -> std::complex<double> {
    if (std::abs(t) > 40.0) {
        return {};  // below the least double, where omega0 * t may overflow
    }
    const double c = std::pow(detail::pi_v, -0.25);
    const double gauss = std::exp(-0.5 * t * t);
    const double correction = std::exp(-0.5 * omega0 * omega0);
    const std::complex<double> osc{std::cos(omega0 * t), std::sin(omega0 * t)};
    return c * (osc - correction) * gauss;
}

auto morlet_real(double t, double omega0) -> double {
    return morlet(t, omega0).real();
}

auto ricker(double t, double sigma) -> double {
    const double norm = 2.0 / (std::sqrt(3.0 * sigma) * std::pow(detail::pi_v, 0.25));
    const double x = t / sigma;
    if (std::abs(x) > 40.0) {
        return 0.0;  // below the least double, where x * x may overflow
    }
    return norm * (1.0 - x * x) * std::exp(-0.5 * x * x);
}

auto shannon(double t) -> double {
    if (std::abs(t) < 1e-12) {
        return 1.0;
    }
    if (std::abs(t) >= 0x1p53) {
        return 0.0;  // t is an integer
    }
    return (std::sin(2.0 * detail::pi_v * t) - std::sin(detail::pi_v * t)) / (detail::pi_v * t);
}

auto meyer_hat(double omega) -> double {
    return detail::meyer_window(omega);
}

auto meyer(double t) -> double {
    // The window has three continuous derivatives, so |psi| falls like |t|^-5.
    if (!(std::abs(t) < 1e4)) {
        return std::isnan(t) ? t : 0.0;
    }
    // The sum has the period 0.75 steps in t. The next copy of psi stays more than 3000 away.
    const int steps = 4000 + (3 * static_cast<int>(std::abs(t)));
    const double upper = 8.0 * detail::pi_v / 3.0;
    const double dw = upper / static_cast<double>(steps);
    double acc = 0.0;
    for (int i = 0; i <= steps; ++i) {
        const double w = static_cast<double>(i) * dw;
        const double weight = (i == 0 || i == steps) ? 0.5 : 1.0;  // trapezoidal
        acc += weight * detail::meyer_window(w) * std::cos(w * (t + 0.5));
    }
    return acc * dw / detail::pi_v;
}

auto complex_gaussian(double t) -> std::complex<double> {
    if (std::abs(t) > 40.0) {
        return {};  // below the least double
    }
    const double c = std::sqrt(2.0) * std::pow(detail::pi_v, -0.25);
    const std::complex<double> phase{std::cos(t), -std::sin(t)};  // e^{-i t}
    const std::complex<double> factor{-2.0 * t, -1.0};            // (-i - 2t)
    return c * factor * std::exp(-t * t) * phase;
}

auto cwt(std::span<const double> signal, std::span<const double> scales,
                       const std::function<std::complex<double>(double)>& psi)
    -> Result<std::vector<std::vector<std::complex<double>>>> {
    const std::size_t n = signal.size();
    if (n == 0 || scales.empty() || !psi || !detail::all_finite(signal)) {
        return make_error<std::vector<std::vector<std::complex<double>>>>(MathError::domain_error);
    }
    return try_transform(scales, [&](double a) { return detail::cwt_row(signal, a, psi); });
}

// ---------------------------------------------------------------------------
// DIRECTIONAL bands of an image.
// ---------------------------------------------------------------------------
// A discrete Fourier transform, a partition of the frequency plane into low frequencies and
// four directions, and the inverse of each part.
namespace detail {

[[nodiscard]] auto dft_2d(std::span<const std::complex<double>> in,
                          std::size_t rows, std::size_t cols, bool inverse)
    -> std::vector<std::complex<double>> {
    const double sign = inverse ? 1.0 : -1.0;
    const double two_pi = 2.0 * std::numbers::pi;
    std::vector<std::complex<double>> tmp(rows * cols, {0.0, 0.0});
    std::vector<std::complex<double>> out(rows * cols, {0.0, 0.0});

    // 1D DFT along columns (each row)
    for (std::size_t r = 0; r < rows; ++r) {
        for (std::size_t k = 0; k < cols; ++k) {
            std::complex<double> acc{0.0, 0.0};
            for (std::size_t c = 0; c < cols; ++c) {
                const double angle = sign * two_pi * static_cast<double>(k * c) /
                                     static_cast<double>(cols);
                acc += in[r * cols + c] * std::polar(1.0, angle);
            }
            tmp[r * cols + k] = acc;
        }
    }
    // 1D DFT along rows (each column)
    const double norm = inverse ? (1.0 / static_cast<double>(rows * cols)) : 1.0;
    for (std::size_t k = 0; k < cols; ++k) {
        for (std::size_t r = 0; r < rows; ++r) {
            std::complex<double> acc{0.0, 0.0};
            for (std::size_t m = 0; m < rows; ++m) {
                const double angle = sign * two_pi * static_cast<double>(r * m) /
                                     static_cast<double>(rows);
                acc += tmp[m * cols + k] * std::polar(1.0, angle);
            }
            out[r * cols + k] = acc * norm;
        }
    }
    return out;
}

[[nodiscard]] auto validate_2d_image(std::span<const double> data,
                                     std::size_t rows, std::size_t cols) -> bool {
    return fills(data.size(), rows, cols) && all_finite(data);
}

}  // namespace detail

auto curvelet_transform_2d(std::span<const double> data,
                                         std::size_t rows,
                                         std::size_t cols)
    -> Result<std::vector<std::vector<double>>> {
    if (!detail::validate_2d_image(data, rows, cols)) {
        return make_error<std::vector<std::vector<double>>>(MathError::domain_error);
    }

    std::vector<std::complex<double>> spatial(data.size());
    for (std::size_t i = 0; i < data.size(); ++i) spatial[i] = {data[i], 0.0};
    auto freq = detail::dft_2d(spatial, rows, cols, /*inverse=*/false);

    // Subbands: [0] coarse lowpass, [1..4] 4 angular wedges in the outer annulus
    // (partitioning the 2D frequency plane cleanly so subbands sum back to `data`).
    constexpr std::size_t kWedges = 4;
    std::vector<std::vector<std::complex<double>>> masked(
        1 + kWedges, std::vector<std::complex<double>>(rows * cols, {0.0, 0.0}));

    for (std::size_t r = 0; r < rows; ++r) {
        const double fy = (r <= rows / 2)
                              ? static_cast<double>(r) / static_cast<double>(rows)
                              : (static_cast<double>(r) - static_cast<double>(rows)) /
                                    static_cast<double>(rows);
        for (std::size_t c = 0; c < cols; ++c) {
            const double fx = (c <= cols / 2)
                                  ? static_cast<double>(c) / static_cast<double>(cols)
                                  : (static_cast<double>(c) - static_cast<double>(cols)) /
                                        static_cast<double>(cols);
            const std::size_t idx = r * cols + c;
            const double rad = std::hypot(fx, fy);
            if (rad <= 0.25) {
                masked[0][idx] = freq[idx];
            } else {
                double ang = std::atan2(fy, fx);
                if (ang < 0.0) ang += 2.0 * std::numbers::pi;
                const auto wedge = static_cast<std::size_t>(
                                       std::floor(ang / (2.0 * std::numbers::pi) * kWedges)) %
                                   kWedges;
                masked[1 + wedge][idx] = freq[idx];
            }
        }
    }

    std::vector<std::vector<double>> subbands;
    subbands.reserve(masked.size());
    for (const auto& m : masked) {
        auto inv = detail::dft_2d(m, rows, cols, /*inverse=*/true);
        std::vector<double> real_band(inv.size());
        for (std::size_t i = 0; i < inv.size(); ++i) real_band[i] = inv[i].real();
        if (!detail::all_finite(real_band)) {
            return make_error<std::vector<std::vector<double>>>(MathError::overflow);
        }
        subbands.push_back(std::move(real_band));
    }
    return subbands;
}

auto shearlet_transform_2d(std::span<const double> data,
                                         std::size_t rows,
                                         std::size_t cols)
    -> Result<std::vector<std::vector<double>>> {
    if (!detail::validate_2d_image(data, rows, cols)) {
        return make_error<std::vector<std::vector<double>>>(MathError::domain_error);
    }

    std::vector<std::complex<double>> spatial(data.size());
    for (std::size_t i = 0; i < data.size(); ++i) spatial[i] = {data[i], 0.0};
    auto freq = detail::dft_2d(spatial, rows, cols, /*inverse=*/false);

    // Cone-adapted shearlet tiling:
    // [0] coarse lowpass, [1..2] horizontal-cone shear bands (|fy| <= |fx|),
    // [3..4] vertical-cone shear bands (|fy| > |fx|).
    std::vector<std::vector<std::complex<double>>> masked(
        5, std::vector<std::complex<double>>(rows * cols, {0.0, 0.0}));

    for (std::size_t r = 0; r < rows; ++r) {
        const double fy = (r <= rows / 2)
                              ? static_cast<double>(r) / static_cast<double>(rows)
                              : (static_cast<double>(r) - static_cast<double>(rows)) /
                                    static_cast<double>(rows);
        for (std::size_t c = 0; c < cols; ++c) {
            const double fx = (c <= cols / 2)
                                  ? static_cast<double>(c) / static_cast<double>(cols)
                                  : (static_cast<double>(c) - static_cast<double>(cols)) /
                                        static_cast<double>(cols);
            const std::size_t idx = r * cols + c;
            if (std::max(std::abs(fx), std::abs(fy)) <= 0.25) {
                masked[0][idx] = freq[idx];
            } else if (std::abs(fy) <= std::abs(fx)) {
                const double shear = (fx != 0.0) ? (fy / fx) : 0.0;
                masked[(shear >= 0.0) ? 1 : 2][idx] = freq[idx];
            } else {
                const double shear = (fy != 0.0) ? (fx / fy) : 0.0;
                masked[(shear >= 0.0) ? 3 : 4][idx] = freq[idx];
            }
        }
    }

    std::vector<std::vector<double>> subbands;
    subbands.reserve(masked.size());
    for (const auto& m : masked) {
        auto inv = detail::dft_2d(m, rows, cols, /*inverse=*/true);
        std::vector<double> real_band(inv.size());
        for (std::size_t i = 0; i < inv.size(); ++i) real_band[i] = inv[i].real();
        if (!detail::all_finite(real_band)) {
            return make_error<std::vector<std::vector<double>>>(MathError::overflow);
        }
        subbands.push_back(std::move(real_band));
    }
    return subbands;
}

auto parallel_dwt_batch(std::span<const std::vector<Rational>> signals,
                                      std::size_t grain)
    -> std::vector<Result<HaarLevel>> {
    return parallel::transform_index(
        signals.size(),
        [&](std::size_t i) -> Result<HaarLevel> { return haar_dwt(signals[i]); }, grain);
}

auto parallel_dwt_multi_batch(std::span<const std::vector<Rational>> signals,
                                            std::size_t levels,
                                            std::size_t grain)
    -> std::vector<Result<HaarDecomposition>> {
    return parallel::transform_index(
        signals.size(),
        [&](std::size_t i) -> Result<HaarDecomposition> {
            return haar_dwt_multi(signals[i], levels);
        },
        grain);
}

auto parallel_dwt_batch(std::span<const std::vector<double>> signals,
                                      const FilterBank& fb,
                                      std::size_t grain)
    -> std::vector<Result<DwtLevel>> {
    return parallel::transform_index(
        signals.size(),
        [&](std::size_t i) -> Result<DwtLevel> { return dwt(signals[i], fb); }, grain);
}

auto parallel_dwt_multi_batch(std::span<const std::vector<double>> signals,
                                            const FilterBank& fb, std::size_t levels,
                                            std::size_t grain)
    -> std::vector<Result<Decomposition>> {
    return parallel::transform_index(
        signals.size(),
        [&](std::size_t i) -> Result<Decomposition> {
            return dwt_multi(signals[i], fb, levels);
        },
        grain);
}

auto parallel_cwt(std::span<const double> signal, std::span<const double> scales,
                                const std::function<std::complex<double>(double)>& psi,
                                std::size_t grain)
    -> Result<std::vector<std::vector<std::complex<double>>>> {
    using Matrix = std::vector<std::vector<std::complex<double>>>;
    const std::size_t n = signal.size();
    if (n == 0 || scales.empty() || !psi || !detail::all_finite(signal)) {
        return make_error<Matrix>(MathError::domain_error);
    }
    std::vector<Result<std::vector<std::complex<double>>>> rows = parallel::transform_index(
        scales.size(), [&](std::size_t i) { return detail::cwt_row(signal, scales[i], psi); }, grain);
    // Gather in scale order; the first failing scale (if any) becomes the overall error,
    // exactly as serial cwt would have returned on encountering it.
    Matrix out;
    out.reserve(rows.size());
    return try_for_each(rows, [&](auto& r) -> Result<void> {
        return std::move(r).transform([&](auto r) { out.push_back(std::move(r)); });
    }).and_then([&]() -> Result<Matrix> { return std::move(out); });
}

auto haar_dwt_2d(std::span<const Rational> data,
                               std::size_t rows,
                               std::size_t cols) -> Result<HaarLevel2D> {
    if (!detail::fills(data.size(), rows, cols) || (rows % 2) != 0 || (cols % 2) != 0) {
        return make_error<HaarLevel2D>(MathError::domain_error);
    }
    const std::size_t hr = rows / 2;
    const std::size_t hc = cols / 2;

    // Step 1: 1D Haar along each row -> intermediate L (rows x hc) and H (rows x hc)
    std::vector<Rational> row_l(rows * hc);
    std::vector<Rational> row_h(rows * hc);
    return try_for_each(std::views::iota(0UZ, rows), [&](std::size_t r) -> Result<void> {
        return haar_dwt(data.subspan(r * cols, cols)).transform([&](auto lv) {
            for (std::size_t c = 0; c < hc; ++c) {
                row_l[r * hc + c] = std::move(lv.approx[c]);
                row_h[r * hc + c] = std::move(lv.detail[c]);
            }
        });
    }).and_then([&]() -> Result<HaarLevel2D> {

        // Step 2: 1D Haar along each column of L and H -> LL, LH, HL, HH (each hr x hc)
        HaarLevel2D out;
        out.rows = hr;
        out.cols = hc;
        out.ll.resize(hr * hc);
        out.lh.resize(hr * hc);
        out.hl.resize(hr * hc);
        out.hh.resize(hr * hc);

        std::vector<Rational> col_buf(rows);
        return try_for_each(std::views::iota(0UZ, hc), [&](std::size_t c) -> Result<void> {
            for (std::size_t r = 0; r < rows; ++r) col_buf[r] = row_l[r * hc + c];
            return haar_dwt(col_buf).and_then([&](auto lv_l) -> Result<void> {

                for (std::size_t r = 0; r < rows; ++r) col_buf[r] = row_h[r * hc + c];
                return haar_dwt(col_buf).transform([&](auto lv_h) {
                    for (std::size_t r = 0; r < hr; ++r) {
                        out.ll[r * hc + c] = std::move(lv_l.approx[r]);
                        out.lh[r * hc + c] = std::move(lv_l.detail[r]);
                        out.hl[r * hc + c] = std::move(lv_h.approx[r]);
                        out.hh[r * hc + c] = std::move(lv_h.detail[r]);
                    }
                });
            });
        }).and_then([&]() -> Result<HaarLevel2D> { return std::move(out); });
    });
}

auto haar_idwt_2d(const HaarLevel2D& level) -> Result<std::vector<Rational>> {
    const std::size_t hr = level.rows;
    const std::size_t hc = level.cols;
    const std::size_t n_sub = level.ll.size();
    if (!detail::fills(n_sub, hr, hc) || level.lh.size() != n_sub ||
        level.hl.size() != n_sub || level.hh.size() != n_sub) {
        return make_error<std::vector<Rational>>(MathError::domain_error);
    }
    const std::size_t rows = hr * 2;
    const std::size_t cols = hc * 2;

    std::vector<Rational> row_l(rows * hc);
    std::vector<Rational> row_h(rows * hc);
    std::vector<Rational> a_col(hr), d_col(hr);
    return try_for_each(std::views::iota(0UZ, hc), [&](std::size_t c) -> Result<void> {
        for (std::size_t r = 0; r < hr; ++r) {
            a_col[r] = level.ll[r * hc + c];
            d_col[r] = level.lh[r * hc + c];
        }
        return haar_idwt(a_col, d_col).and_then([&](auto rec_l) -> Result<void> {

            for (std::size_t r = 0; r < hr; ++r) {
                a_col[r] = level.hl[r * hc + c];
                d_col[r] = level.hh[r * hc + c];
            }
            return haar_idwt(a_col, d_col).transform([&](auto rec_h) {
                for (std::size_t r = 0; r < rows; ++r) {
                    row_l[r * hc + c] = std::move(rec_l[r]);
                    row_h[r * hc + c] = std::move(rec_h[r]);
                }
            });
        });
    }).and_then([&]() -> Result<std::vector<Rational>> {

        std::vector<Rational> img(rows * cols);
        return try_for_each(std::views::iota(0UZ, rows), [&](std::size_t r) -> Result<void> {
            return haar_idwt(
                std::span<const Rational>(row_l).subspan(r * hc, hc),
                std::span<const Rational>(row_h).subspan(r * hc, hc)).transform([&](auto rec_row) {
                for (std::size_t c = 0; c < cols; ++c) {
                    img[r * cols + c] = std::move(rec_row[c]);
                }
            });
        }).and_then([&]() -> Result<std::vector<Rational>> { return std::move(img); });
    });
}

auto dwt_2d(std::span<const double> data,
                          std::size_t rows,
                          std::size_t cols,
                          const FilterBank& fb) -> Result<WaveletLevel2D> {
    if (!detail::fills(data.size(), rows, cols) || (rows % 2) != 0 || (cols % 2) != 0 ||
        !detail::usable(fb.analysis_lo, fb.analysis_hi) || !detail::all_finite(data)) {
        return make_error<WaveletLevel2D>(MathError::domain_error);
    }
    const std::size_t hr = rows / 2;
    const std::size_t hc = cols / 2;
    std::vector<double> row_l(rows * hc);
    std::vector<double> row_h(rows * hc);

    for (std::size_t r = 0; r < rows; ++r) {
        auto [a, d] = detail::analysis_step(data.subspan(r * cols, cols), fb.analysis_lo, fb.analysis_hi);
        for (std::size_t c = 0; c < hc; ++c) {
            row_l[r * hc + c] = a[c];
            row_h[r * hc + c] = d[c];
        }
    }

    WaveletLevel2D out;
    out.rows = hr;
    out.cols = hc;
    out.ll.resize(hr * hc);
    out.lh.resize(hr * hc);
    out.hl.resize(hr * hc);
    out.hh.resize(hr * hc);

    std::vector<double> col_buf(rows);
    for (std::size_t c = 0; c < hc; ++c) {
        for (std::size_t r = 0; r < rows; ++r) col_buf[r] = row_l[r * hc + c];
        auto [ll, lh] = detail::analysis_step(col_buf, fb.analysis_lo, fb.analysis_hi);

        for (std::size_t r = 0; r < rows; ++r) col_buf[r] = row_h[r * hc + c];
        auto [hl, hh] = detail::analysis_step(col_buf, fb.analysis_lo, fb.analysis_hi);

        for (std::size_t r = 0; r < hr; ++r) {
            out.ll[r * hc + c] = ll[r];
            out.lh[r * hc + c] = lh[r];
            out.hl[r * hc + c] = hl[r];
            out.hh[r * hc + c] = hh[r];
        }
    }
    return detail::finite_or_overflow(out, {out.ll, out.lh, out.hl, out.hh});
}

auto idwt_2d(const WaveletLevel2D& level, const FilterBank& fb)
    -> Result<std::vector<double>> {
    const std::size_t hr = level.rows;
    const std::size_t hc = level.cols;
    const std::size_t n_sub = level.ll.size();
    if (!detail::fills(n_sub, hr, hc) || level.lh.size() != n_sub ||
        level.hl.size() != n_sub || level.hh.size() != n_sub ||
        !detail::usable(fb.synthesis_lo, fb.synthesis_hi) || !detail::all_finite(level.ll) || !detail::all_finite(level.lh) ||
        !detail::all_finite(level.hl) || !detail::all_finite(level.hh)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const std::size_t rows = hr * 2;
    const std::size_t cols = hc * 2;
    std::vector<double> row_l(rows * hc);
    std::vector<double> row_h(rows * hc);
    std::vector<double> a_col(hr), d_col(hr);

    for (std::size_t c = 0; c < hc; ++c) {
        for (std::size_t r = 0; r < hr; ++r) {
            a_col[r] = level.ll[r * hc + c];
            d_col[r] = level.lh[r * hc + c];
        }
        auto rec_l = detail::synthesis_step(a_col, d_col, fb.synthesis_lo, fb.synthesis_hi);

        for (std::size_t r = 0; r < hr; ++r) {
            a_col[r] = level.hl[r * hc + c];
            d_col[r] = level.hh[r * hc + c];
        }
        auto rec_h = detail::synthesis_step(a_col, d_col, fb.synthesis_lo, fb.synthesis_hi);

        for (std::size_t r = 0; r < rows; ++r) {
            row_l[r * hc + c] = rec_l[r];
            row_h[r * hc + c] = rec_h[r];
        }
    }

    std::vector<double> img(rows * cols);
    for (std::size_t r = 0; r < rows; ++r) {
        auto rec_row = detail::synthesis_step(
            std::span<const double>(row_l).subspan(r * hc, hc),
            std::span<const double>(row_h).subspan(r * hc, hc),
            fb.synthesis_lo, fb.synthesis_hi);
        for (std::size_t c = 0; c < cols; ++c) {
            img[r * cols + c] = rec_row[c];
        }
    }
    return detail::finite_or_overflow(img, {img});
}

auto dwt_nd(std::span<const double> data,
                          std::span<const std::size_t> shape,
                          const FilterBank& fb) -> Result<NdWaveletTensor> {
    if (!detail::even_tensor(data.size(), shape) || !detail::usable(fb.analysis_lo, fb.analysis_hi) || !detail::all_finite(data)) {
        return make_error<NdWaveletTensor>(MathError::domain_error);
    }
    const std::size_t total = data.size();

    std::vector<double> cur(data.begin(), data.end());
    std::vector<double> next(total, 0.0);

    std::size_t stride = total;
    for (std::size_t axis = 0; axis < shape.size(); ++axis) {
        const std::size_t dim = shape[axis];
        stride /= dim;
        const std::size_t outer_count = total / (dim * stride);
        const std::size_t half = dim / 2;

        std::vector<double> line(dim);
        for (std::size_t outer = 0; outer < outer_count; ++outer) {
            const std::size_t base_outer = outer * dim * stride;
            for (std::size_t inner = 0; inner < stride; ++inner) {
                for (std::size_t k = 0; k < dim; ++k) {
                    line[k] = cur[base_outer + k * stride + inner];
                }
                auto [a, d] = detail::analysis_step(line, fb.analysis_lo, fb.analysis_hi);
                for (std::size_t k = 0; k < half; ++k) {
                    next[base_outer + k * stride + inner] = a[k];
                    next[base_outer + (half + k) * stride + inner] = d[k];
                }
            }
        }
        cur.swap(next);
    }

    NdWaveletTensor out{.data = std::move(cur), .shape = std::vector<std::size_t>(shape.begin(), shape.end())};
    return detail::finite_or_overflow(out, {out.data});
}

auto idwt_nd(const NdWaveletTensor& tensor, const FilterBank& fb)
    -> Result<std::vector<double>> {
    if (!detail::even_tensor(tensor.data.size(), tensor.shape) || !detail::usable(fb.synthesis_lo, fb.synthesis_hi) || !detail::all_finite(tensor.data)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const std::size_t total = tensor.data.size();

    std::vector<double> cur = tensor.data;
    std::vector<double> next(total, 0.0);

    std::size_t stride = 1;
    for (std::size_t axis = tensor.shape.size(); axis-- > 0;) {
        const std::size_t dim = tensor.shape[axis];
        const std::size_t outer_count = total / (dim * stride);
        const std::size_t half = dim / 2;

        std::vector<double> a_buf(half), d_buf(half);
        for (std::size_t outer = 0; outer < outer_count; ++outer) {
            const std::size_t base_outer = outer * dim * stride;
            for (std::size_t inner = 0; inner < stride; ++inner) {
                for (std::size_t k = 0; k < half; ++k) {
                    a_buf[k] = cur[base_outer + k * stride + inner];
                    d_buf[k] = cur[base_outer + (half + k) * stride + inner];
                }
                auto rec = detail::synthesis_step(a_buf, d_buf, fb.synthesis_lo, fb.synthesis_hi);
                for (std::size_t k = 0; k < dim; ++k) {
                    next[base_outer + k * stride + inner] = rec[k];
                }
            }
        }
        cur.swap(next);
        stride *= dim;
    }

    return detail::finite_or_overflow(cur, {cur});
}

}  // namespace nimblecas::wavelets
