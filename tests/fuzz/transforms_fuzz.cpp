// Fuzz tests for nimblecas.transforms (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.fft;
import nimblecas.fuzz;
import nimblecas.transforms;

using namespace nimblecas;
using namespace nimblecas::transforms;

namespace {

using cd = std::complex<double>;
using CV = std::vector<cd>;
using RV = std::vector<double>;
using IV = std::vector<std::int64_t>;
using UV = std::vector<std::uint64_t>;
using fuzz::Verdict;

constexpr double kTau = 2.0 * std::numbers::pi;

auto value() -> fuzz::Domain<double> { return fuzz::reals(-8.0, 8.0); }
auto complex_value() -> fuzz::Domain<cd> { return fuzz::complex_of(value(), value()); }
auto reals(std::size_t lo = 1, std::size_t hi = 48) -> fuzz::Domain<RV> {
    return fuzz::vectors_of(value(), lo, hi);
}
auto complexes(std::size_t lo = 1, std::size_t hi = 120) -> fuzz::Domain<CV> {
    return fuzz::vectors_of(complex_value(), lo, hi);
}
// Anything, for the contract: empty, NaN, huge values.
auto hostile() -> fuzz::Domain<RV> {
    return fuzz::mixed(reals(), fuzz::vectors_of(fuzz::any_real(), 0, 9), 0.4);
}
auto hostile_complex() -> fuzz::Domain<CV> {
    return fuzz::mixed(complexes(1, 24),
                       fuzz::vectors_of(fuzz::complex_of(fuzz::any_real(), fuzz::any_real()), 0, 9),
                       0.4);
}
auto count(std::int64_t lo, std::int64_t hi) -> fuzz::Domain<std::size_t> {
    return fuzz::mapped(fuzz::integers(lo, hi),
                        [](std::int64_t v) { return static_cast<std::size_t>(v); });
}
auto types() -> fuzz::Domain<TrigType> {
    using enum TrigType;
    return fuzz::one_of(std::vector{one, two, three, four});
}

template <class V>
auto magnitude(const V& v) -> double {
    double total = 0.0;
    for (const auto& e : v) {
        total += std::abs(e);
    }
    return total;
}

template <class V>
auto near(const V& got, const V& want, double tolerance) -> Verdict {
    if (got.size() != want.size()) {
        return std::format("sizes {} and {}", got.size(), want.size());
    }
    for (std::size_t i = 0; i < got.size(); ++i) {
        if (!(std::abs(got[i] - want[i]) <= tolerance)) {
            return std::format("index {}: {} and {} differ by more than {}", i, fuzz::show(got[i]),
                               fuzz::show(want[i]), tolerance);
        }
    }
    return fuzz::pass();
}
template <class V>
auto near(const Result<V>& got, const V& want, double tolerance) -> Verdict {
    if (!got) {
        return std::format("refused: {}", to_string_view(got.error()));
    }
    return near(*got, want, tolerance);
}

auto unit(double num, double den) -> cd { return std::polar(1.0, -kTau * std::fmod(num, den) / den); }

auto direct(const CV& x) -> CV {
    CV out(x.size());
    for (std::size_t k = 0; k < x.size(); ++k) {
        for (std::size_t j = 0; j < x.size(); ++j) {
            out[k] += x[j] * unit(static_cast<double>(j * k), static_cast<double>(x.size()));
        }
    }
    return out;
}

auto dft_is_the_sum(const CV& x) -> Verdict {
    return near(dft(x), direct(x), 1e-12 * (magnitude(x) + 1.0));
}
auto dft_inverts(const CV& x) -> Verdict {
    const auto y = dft(x);
    return y ? near(inverse_dft(*y), x, 1e-12 * (magnitude(x) + 1.0)) : "refused";
}
auto parseval(const CV& x) -> Verdict {
    const auto y = dft(x);
    if (!y) {
        return "refused";
    }
    double time = 0.0;
    double frequency = 0.0;
    for (const cd& v : x) {
        time += std::norm(v);
    }
    for (const cd& v : *y) {
        frequency += std::norm(v);
    }
    return fuzz::agree(frequency / static_cast<double>(x.size()), time, 1e-12, time + 1.0);
}
auto shift_is_modulation(const CV& x, std::size_t s) -> Verdict {
    const std::size_t n = x.size();
    CV moved(n);
    for (std::size_t j = 0; j < n; ++j) {
        moved[j] = x.at((j + s) % n);
    }
    const auto y = dft(x);
    if (!y) {
        return "refused";
    }
    CV want = *y;
    for (std::size_t k = 0; k < n; ++k) {
        want[k] *= std::conj(unit(static_cast<double>(k * (s % n)), static_cast<double>(n)));
    }
    return near(dft(moved), want, 1e-12 * (magnitude(x) + 1.0));
}
// Against the transform of the rows followed by that of the columns, both as direct sums.
auto nd_is_separable(const CV& values, std::size_t rows, std::size_t cols) -> Verdict {
    CV grid(rows * cols);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        grid[i] = values.at(i % values.size());
    }
    CV want(grid.size());
    for (std::size_t r = 0; r < rows; ++r) {
        for (std::size_t c = 0; c < cols; ++c) {
            cd sum{};
            for (std::size_t i = 0; i < grid.size(); ++i) {
                sum += grid[i] * unit(static_cast<double>(r * (i / cols)), static_cast<double>(rows)) *
                       unit(static_cast<double>(c * (i % cols)), static_cast<double>(cols));
            }
            want.at(r * cols + c) = sum;
        }
    }
    const std::vector<std::size_t> shape{rows, cols};
    const double tolerance = 1e-12 * (magnitude(grid) + 1.0);
    const auto got = dft_nd(grid, shape);
    if (auto v = near(got, want, tolerance)) {
        return v;
    }
    return near(inverse_dft_nd(*got, shape), grid, tolerance);
}
auto real_dft_is_half_the_dft(const RV& x) -> Verdict {
    const CV full(x.begin(), x.end());
    CV want = direct(full);
    want.resize(x.size() / 2 + 1);
    const double tolerance = 1e-12 * (magnitude(x) + 1.0);
    const auto half = real_dft(x);
    if (auto v = near(half, want, tolerance)) {
        return v;
    }
    return near(inverse_real_dft(*half, x.size()), x, tolerance);
}

// The defining sums of the eight cosine and sine transforms.
auto trig_sum(const RV& x, TrigType type, bool sine) -> RV {
    const std::size_t n = x.size();
    const auto dn = static_cast<double>(n);
    const auto wave = [sine](double a) { return sine ? std::sin(a) : std::cos(a); };
    const double pi = std::numbers::pi;
    RV y(n);
    for (std::size_t k = 0; k < n; ++k) {
        const auto dk = static_cast<double>(k);
        for (std::size_t j = 0; j < n; ++j) {
            const auto dj = static_cast<double>(j);
            double term = 0.0;
            switch (type) {
                case TrigType::one:
                    term = sine ? 2.0 * wave(pi * (dj + 1) * (dk + 1) / (dn + 1))
                                : (j == 0 || j == n - 1 ? 1.0 : 2.0) * wave(pi * dj * dk / (dn - 1));
                    break;
                case TrigType::two:
                    term = 2.0 * wave(pi * (dk + (sine ? 1 : 0)) * (2 * dj + 1) / (2 * dn));
                    break;
                case TrigType::three:
                    term = (j == (sine ? n - 1 : 0) ? 1.0 : 2.0) *
                           wave(pi * (2 * dk + 1) * (dj + (sine ? 1 : 0)) / (2 * dn));
                    break;
                case TrigType::four:
                    term = 2.0 * wave(pi * (2 * dk + 1) * (2 * dj + 1) / (4 * dn));
                    break;
            }
            y[k] += term * x[j];
        }
    }
    return y;
}
auto dct_is_the_sum(const RV& x, TrigType type) -> Verdict {
    if (x.size() < 2) {
        return fuzz::skip();
    }
    const double tolerance = 1e-12 * (magnitude(x) + 1.0);
    const auto y = dct(x, type);
    if (auto v = near(y, trig_sum(x, type, false), tolerance)) {
        return v;
    }
    return near(inverse_dct(*y, type), x, tolerance);
}
auto dst_is_the_sum(const RV& x, TrigType type) -> Verdict {
    const double tolerance = 1e-12 * (magnitude(x) + 1.0);
    const auto y = dst(x, type);
    if (auto v = near(y, trig_sum(x, type, true), tolerance)) {
        return v;
    }
    return near(inverse_dst(*y, type), x, tolerance);
}
auto hartley_inverts(const RV& x) -> Verdict {
    const auto h = hartley(x);
    if (!h) {
        return "refused";
    }
    auto back = hartley(*h);
    if (!back) {
        return "refused";
    }
    for (double& v : *back) {
        v /= static_cast<double>(x.size());
    }
    return near(*back, x, 1e-12 * (magnitude(x) + 1.0));
}
auto chirp_z_is_the_sum(const CV& x, std::size_t m, double step, double start, double radius)
    -> Verdict {
    const cd w = std::polar(radius, step);
    const cd a = std::polar(1.0 / radius, start);
    CV want(m);
    double size = 1.0;
    for (std::size_t k = 0; k < m; ++k) {
        for (std::size_t j = 0; j < x.size(); ++j) {
            const auto dj = static_cast<double>(j);
            const cd term = x[j] * std::pow(a, -dj) * std::pow(w, dj * static_cast<double>(k));
            want[k] += term;
            size = std::max(size, std::abs(term) * static_cast<double>(x.size()));
        }
    }
    return near(chirp_z(x, m, w, a), want, 1e-10 * size);
}
auto goertzel_is_the_sum(const RV& x, double f) -> Verdict {
    cd want{};
    for (std::size_t j = 0; j < x.size(); ++j) {
        want += x[j] * std::polar(1.0, -kTau * std::fmod(f * static_cast<double>(j), 1.0));
    }
    const auto got = goertzel(x, f);
    if (!got) {
        return "refused";
    }
    return fuzz::agree_complex(*got, want, 1e-11, magnitude(x) + 1.0);
}
auto sliding_is_the_dft_of_each_window(const RV& x, std::size_t window) -> Verdict {
    if (window > x.size()) {
        return fuzz::skip();
    }
    const auto frames = sliding_dft(x, window);
    if (!frames) {
        return "refused";
    }
    for (std::size_t t = 0; t < frames->size(); ++t) {
        CV part(window);
        for (std::size_t j = 0; j < window; ++j) {
            part[j] = x.at(t + j);
        }
        if (auto v = near((*frames)[t], direct(part), 1e-11 * (magnitude(x) + 1.0))) {
            return v;
        }
    }
    return fuzz::pass();
}
auto analytic_has_no_negative_frequencies(const RV& x) -> Verdict {
    const auto z = analytic_signal(x);
    const auto h = hilbert_transform(x);
    if (!z || !h) {
        return "refused";
    }
    const double tolerance = 1e-12 * (magnitude(x) + 1.0);
    for (std::size_t j = 0; j < x.size(); ++j) {
        if (std::abs((*z)[j] - cd{x[j], (*h)[j]}) > tolerance) {
            return "the real part is not x, or the imaginary part not its Hilbert transform";
        }
    }
    const CV spectrum = direct(*z);
    for (std::size_t k = x.size() / 2 + 1; k < x.size(); ++k) {
        if (std::abs(spectrum[k]) > 10.0 * tolerance) {
            return std::format("negative frequency {} survives", k);
        }
    }
    return fuzz::pass();
}

constexpr std::array<std::uint64_t, 4> kModuli{17, 257, 12289, 998244353};

auto ntt_is_the_sum(std::size_t log_n, std::uint64_t seed, std::uint64_t p) -> Verdict {
    const std::size_t n = std::size_t{1} << log_n;
    if ((p - 1) % n != 0) {
        return fuzz::skip();
    }
    UV x(n);
    for (std::size_t j = 0; j < n; ++j) {
        x[j] = (seed * (j + 1) + j * j) % p;
    }
    const auto y = ntt(x, p);
    // The transform of a unit impulse at 1 gives the powers of the root.
    UV impulse(n, 0);
    impulse.at(n > 1 ? 1 : 0) = 1;
    const auto powers = ntt(impulse, p);
    if (!y || !powers) {
        return "refused";
    }
    for (std::size_t k = 0; k < n; ++k) {
        std::uint64_t sum = 0;
        for (std::size_t j = 0; j < n; ++j) {
            sum = (sum + x[j] * powers->at((j * k) % n)) % p;
        }
        if (sum != (*y)[k]) {
            return "differs from the sum over the powers of the root";
        }
        if (n > 1 && k > 0 && powers->at(k) == 1) {
            return "the root does not have order n";
        }
    }
    const auto back = inverse_ntt(*y, p);
    return back && *back == x ? fuzz::pass() : Verdict{"the round trip failed"};
}

auto integers_of_any_size() -> fuzz::Domain<std::int64_t> {
    return fuzz::mixed(fuzz::integers(-1000, 1000),
                       fuzz::mixed(fuzz::integers(-4'000'000'000, 4'000'000'000),
                                   fuzz::Arbitrary<std::int64_t>::make(), 0.3),
                       0.3);
}
auto exact_convolution_is_exact(const IV& a, const IV& b) -> Verdict {
    std::vector<BigInt> want(a.size() + b.size() - 1, BigInt{});
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < b.size(); ++j) {
            want.at(i + j) = want.at(i + j).add(BigInt::from_i64(a[i]).multiply(BigInt::from_i64(b[j])));
        }
    }
    const auto got = exact_convolution(a, b);
    bool fits = true;
    double bound = 0.0;
    for (std::int64_t u : a) {
        for (std::int64_t v : b) {
            bound = std::max(bound, std::abs(static_cast<double>(u) * static_cast<double>(v)));
        }
    }
    bound *= static_cast<double>(std::min(a.size(), b.size()));
    for (const BigInt& w : want) {
        fits = fits && w >= BigInt::from_i64(std::numeric_limits<std::int64_t>::min()) &&
               w <= BigInt::from_i64(std::numeric_limits<std::int64_t>::max());
    }
    if (!got) {
        return !fits || bound >= 0x1p84 ? fuzz::pass() : Verdict{"refused a result that fits"};
    }
    if (!fits) {
        return "returned a result that does not fit int64";
    }
    for (std::size_t i = 0; i < want.size(); ++i) {
        if (want[i] != BigInt::from_i64((*got)[i])) {
            return std::format("term {} is wrong", i);
        }
    }
    return fuzz::pass();
}

auto walsh_is_the_parity_sum(const RV& values, std::size_t log_n) -> Verdict {
    const std::size_t n = std::size_t{1} << log_n;
    RV x(n);
    for (std::size_t j = 0; j < n; ++j) {
        x[j] = values.at(j % values.size());
    }
    RV want(n);
    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t j = 0; j < n; ++j) {
            want[k] += std::popcount(j & k) % 2 == 0 ? x[j] : -x[j];
        }
    }
    const double tolerance = 1e-12 * (magnitude(x) + 1.0);
    const auto y = walsh_hadamard(x);
    if (auto v = near(y, want, tolerance)) {
        return v;
    }
    return near(inverse_walsh_hadamard(*y), x, tolerance);
}

auto fractional_orders_add(const CV& x, double a, double b) -> Verdict {
    const auto first = fractional_fourier(x, a);
    if (!first) {
        return "refused";
    }
    const auto both = fractional_fourier(*first, b);
    const auto sum = fractional_fourier(x, a + b);
    if (!both || !sum) {
        return "refused";
    }
    const double tolerance = 1e-9 * (magnitude(x) + 1.0);
    if (auto v = near(*both, *sum, tolerance)) {
        return v;
    }
    double before = 0.0;
    double after = 0.0;
    for (std::size_t j = 0; j < x.size(); ++j) {
        before += std::norm(x[j]);
        after += std::norm((*first)[j]);
    }
    if (auto v = fuzz::agree(after, before, 1e-9, before + 1.0)) {
        return v;
    }
    const auto one = fractional_fourier(x, 1.0);
    CV want = direct(x);
    for (cd& v : want) {
        v /= std::sqrt(static_cast<double>(x.size()));
    }
    return near(one, want, tolerance);
}

auto point_values() -> fuzz::Domain<RV> { return fuzz::vectors_of(fuzz::reals(-12.5, 12.5), 1, 24); }

auto nufft_stays_within_its_bound(const RV& points, const CV& values, std::size_t modes) -> Verdict {
    CV strengths(points.size());
    for (std::size_t j = 0; j < points.size(); ++j) {
        strengths[j] = values.at(j % values.size());
    }
    CV coefficients(modes);
    for (std::size_t i = 0; i < modes; ++i) {
        coefficients[i] = values.at(i % values.size());
    }
    const auto first = nufft_type1(points, strengths, modes);
    const auto second = nufft_type2(coefficients, points);
    if (!first || !second) {
        return "refused";
    }
    if (first->error_bound > 1e-9 * (magnitude(strengths) + 1.0) ||
        second->error_bound > 1e-9 * (magnitude(coefficients) + 1.0)) {
        return "the bound is useless";
    }
    const auto mode = [modes](std::size_t i) {
        return static_cast<double>(i) - static_cast<double>(modes / 2);
    };
    // The reference sum has rounding of its own.
    const double slack = 1e-14 * static_cast<double>(modes);
    for (std::size_t i = 0; i < modes; ++i) {
        cd sum{};
        for (std::size_t j = 0; j < points.size(); ++j) {
            sum += strengths[j] * std::polar(1.0, -mode(i) * points[j]);
        }
        if (std::abs(sum - first->values[i]) > first->error_bound + slack * magnitude(strengths)) {
            return std::format("type 1 mode {} misses its bound", i);
        }
    }
    for (std::size_t j = 0; j < points.size(); ++j) {
        cd sum{};
        for (std::size_t i = 0; i < modes; ++i) {
            sum += coefficients[i] * std::polar(1.0, mode(i) * points[j]);
        }
        if (std::abs(sum - second->values[j]) >
            second->error_bound + slack * magnitude(coefficients)) {
            return std::format("type 2 point {} misses its bound", j);
        }
    }
    return fuzz::pass();
}

// The convolution theorem, and the direct sums.
auto circular_products(const RV& a, const RV& other) -> Verdict {
    const std::size_t n = a.size();
    RV b(n);
    for (std::size_t j = 0; j < n; ++j) {
        b[j] = other.at(j % other.size());
    }
    RV convolved(n);
    RV correlated(n);
    for (std::size_t k = 0; k < n; ++k) {
        for (std::size_t j = 0; j < n; ++j) {
            convolved[k] += a[j] * b.at((k + n - j) % n);
            correlated[k] += a.at((j + k) % n) * b[j];
        }
    }
    const double tolerance = 1e-12 * (magnitude(a) * magnitude(b) + 1.0);
    if (auto v = near(circular_convolution(a, b), convolved, tolerance)) {
        return v;
    }
    return near(circular_correlation(a, b), correlated, tolerance);
}
auto linear_products(const RV& x, const RV& h, std::size_t block) -> Verdict {
    RV convolved(x.size() + h.size() - 1);
    RV correlated(x.size() + h.size() - 1);
    for (std::size_t i = 0; i < x.size(); ++i) {
        for (std::size_t j = 0; j < h.size(); ++j) {
            convolved.at(i + j) += x[i] * h[j];
            correlated.at(i + h.size() - 1 - j) += x[i] * h[j];
        }
    }
    const double tolerance = 1e-11 * (magnitude(x) * magnitude(h) + 1.0);
    if (auto v = near(overlap_add(x, h, block), convolved, tolerance)) {
        return v;
    }
    return near(correlation(x, h), correlated, tolerance);
}

}  // namespace

auto main() -> int {
    const auto shapes = fuzz::vectors_of(count(0, 4), 0, 3);
    const auto residues = fuzz::vectors_of(count(0, 20), 0, 8);
    const auto words = fuzz::mapped(residues, [](const std::vector<std::size_t>& v) {
        return UV(v.begin(), v.end());
    });
    const auto moduli = fuzz::one_of(std::vector<std::uint64_t>{0, 1, 2, 15, 17, 97, 998244353,
                                                                 std::uint64_t{1} << 40U});
    const auto integers = fuzz::vectors_of(integers_of_any_size(), 1, 8);
    const auto sizes = fuzz::mixed(count(0, 9), fuzz::Arbitrary<std::size_t>::make(), 0.2);
    const auto any_complex = fuzz::complex_of(fuzz::any_real(), fuzz::any_real());
    const auto orders = fuzz::mixed(fuzz::reals(-6.0, 6.0), fuzz::any_real(), 0.2);

    return fuzz::Suite("fuzz: nimblecas.transforms", 300)
        .function("dft", dft, hostile_complex())
        .function("inverse_dft", inverse_dft, hostile_complex())
        .function("dft_nd", dft_nd, hostile_complex(), shapes)
        .function("inverse_dft_nd", inverse_dft_nd, hostile_complex(), shapes)
        .function("real_dft", real_dft, hostile())
        .function("inverse_real_dft", inverse_real_dft, hostile_complex(), sizes)
        .function("dct", dct, hostile(), types())
        .function("inverse_dct", inverse_dct, hostile(), types())
        .function("dst", dst, hostile(), types())
        .function("inverse_dst", inverse_dst, hostile(), types())
        .function("hartley", hartley, hostile())
        .function("chirp_z", chirp_z, hostile_complex(), sizes, any_complex, any_complex)
        .function("goertzel", goertzel, hostile(), fuzz::any_real())
        .function("sliding_dft", sliding_dft, hostile(), sizes)
        .function("analytic_signal", analytic_signal, hostile())
        .function("hilbert_transform", hilbert_transform, hostile())
        .function("ntt", ntt, words, moduli)
        .function("inverse_ntt", inverse_ntt, words, moduli)
        .function("exact_convolution", exact_convolution, integers, integers)
        .function("walsh_hadamard", walsh_hadamard, hostile())
        .function("inverse_walsh_hadamard", inverse_walsh_hadamard, hostile())
        .function("fractional_fourier", fractional_fourier, hostile_complex(), orders)
        .function("nufft_type1", nufft_type1, point_values(), complexes(1, 24), sizes)
        .function("nufft_type2", nufft_type2, hostile_complex(), hostile())
        .function("circular_convolution", circular_convolution, hostile(), hostile())
        .function("circular_correlation", circular_correlation, hostile(), hostile())
        .function("correlation", correlation, hostile(), hostile())
        .function("overlap_add", overlap_add, hostile(), hostile(), sizes)
        .law("dft_is_the_sum", dft_is_the_sum, complexes(1, 200))
        .law("dft_inverts", dft_inverts, complexes(1, 600))
        .law("parseval", parseval, complexes(1, 600))
        .law("shift_is_modulation", shift_is_modulation, complexes(), count(0, 200))
        .law("nd_is_separable", nd_is_separable, complexes(1, 30), count(1, 7), count(1, 7))
        .law("real_dft_is_half_the_dft", real_dft_is_half_the_dft, reals(1, 90))
        .law("dct_is_the_sum", dct_is_the_sum, reals(), types())
        .law("dst_is_the_sum", dst_is_the_sum, reals(), types())
        .law("hartley_inverts", hartley_inverts, reals(1, 90))
        .law("chirp_z_is_the_sum", chirp_z_is_the_sum, complexes(1, 30), count(1, 30),
             fuzz::reals(-3.2, 3.2), fuzz::reals(-3.2, 3.2),
             fuzz::mixed(fuzz::one_of(std::vector{1.0}), fuzz::reals(0.95, 1.05), 0.4))
        .law("goertzel_is_the_sum", goertzel_is_the_sum, reals(1, 300),
             fuzz::mixed(fuzz::reals(-1.5, 1.5), fuzz::magnitudes(-12.0, -1.0, true), 0.3))
        .law("sliding_is_the_dft_of_each_window", sliding_is_the_dft_of_each_window, reals(1, 40),
             count(1, 12))
        .law("analytic_has_no_negative_frequencies", analytic_has_no_negative_frequencies, reals())
        .law("ntt_is_the_sum", ntt_is_the_sum, count(0, 7),
             fuzz::mapped(fuzz::integers(0, 1'000'000),
                          [](std::int64_t v) { return static_cast<std::uint64_t>(v); }),
             fuzz::one_of(std::vector<std::uint64_t>(kModuli.begin(), kModuli.end())))
        .law("exact_convolution_is_exact", exact_convolution_is_exact, integers, integers)
        .law("walsh_is_the_parity_sum", walsh_is_the_parity_sum, reals(1, 20), count(0, 7))
        .law("fractional_orders_add", fractional_orders_add, complexes(1, 64),
             fuzz::reals(-4.0, 4.0), fuzz::reals(-4.0, 4.0))
        .law("nufft_stays_within_its_bound", nufft_stays_within_its_bound, point_values(),
             complexes(1, 12), count(1, 40))
        .law("circular_products", circular_products, reals(), reals())
        .law("linear_products", linear_products, reals(), reals(1, 12), count(1, 20))
        .run();
}
