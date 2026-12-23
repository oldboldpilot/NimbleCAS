// Tests for nimblecas.transforms. Reference values: scipy 1.16.3 (scipy.fft.fft, dct, dst,
// scipy.signal.hilbert, czt, correlate) on x = {1, -2, 3.5, 0.25, 4, -1.5, 2}; the rest are
// direct sums and hand derivations.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.testing;
import nimblecas.transforms;

using namespace nimblecas::transforms;
using nimblecas::MathError;
using nimblecas::Result;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using cd = std::complex<double>;
using CV = std::vector<cd>;
using RV = std::vector<double>;

const RV kX{1.0, -2.0, 3.5, 0.25, 4.0, -1.5, 2.0};

template <class T>
[[nodiscard]] auto close(const Result<std::vector<T>>& got, const std::vector<T>& want,
                         double tolerance = 1e-12) -> bool {
    return got && got->size() == want.size() &&
           std::ranges::equal(*got, want, [tolerance](const T& a, const T& b) {
               return std::abs(a - b) <= tolerance;
           });
}

template <class T>
[[nodiscard]] auto fails(const Result<T>& r, MathError e) -> bool {
    return !r && r.error() == e;
}

[[nodiscard]] auto direct(std::span<const cd> x) -> CV {
    CV out(x.size());
    for (std::size_t k = 0; k < x.size(); ++k) {
        for (std::size_t j = 0; j < x.size(); ++j) {
            const auto turns = static_cast<double>((j * k) % x.size()) / static_cast<double>(x.size());
            out[k] += x[j] * std::polar(1.0, -2.0 * std::numbers::pi * turns);
        }
    }
    return out;
}

[[nodiscard]] auto ramp(std::size_t n) -> CV {
    CV x(n);
    for (std::size_t j = 0; j < n; ++j) {
        const auto d = static_cast<double>(j);
        x[j] = {std::sin(0.7 * d) + 0.1, std::cos(1.3 * d)};
    }
    return x;
}

auto fourier(TestContext& t) -> void {
    const CV x(kX.begin(), kX.end());
    const CV want{{7.25, 0.0},
                  {-3.2741595564979096, -0.12024960934615647},
                  {1.8478939220947792, 3.1372622850599727},
                  {1.3012656344031306, 9.30067203949222},
                  {1.3012656344031306, -9.30067203949222},
                  {1.8478939220947792, -3.1372622850599727},
                  {-3.2741595564979096, 0.12024960934615647}};
    t.expect(close(dft(x), want), "dft of 7");
    t.expect(close(inverse_dft(want), x), "inverse dft of 7");
    t.expect(close(real_dft(kX), CV(want.begin(), want.begin() + 4)), "real dft");
    t.expect(close(inverse_real_dft(CV(want.begin(), want.begin() + 4), 7), kX), "inverse real dft");
    // Radices 4, 2, 3, 5, 37 (beyond the radix limit) and a large prime.
    for (std::size_t n : {1U, 2U, 8U, 12U, 45U, 74U, 97U, 360U}) {
        const CV in = ramp(n);
        t.expect(close(dft(in), direct(in), 1e-10), std::format("dft agrees with the sum, n={}", n));
    }
    t.expect(fails(dft(CV{}), MathError::domain_error), "empty");
    t.expect(fails(dft(CV{{std::nan(""), 0.0}}), MathError::domain_error), "NaN");
    t.expect(fails(dft(CV(3, cd{1.5e308, 0.0})), MathError::overflow), "overflow");
    t.expect(close(inverse_dft(CV(3, cd{1.5e308, 0.0})), CV{{1.5e308, 0}, {0, 0}, {0, 0}}, 1e294),
             "a large spectrum with a representable inverse");
    t.expect(fails(inverse_real_dft(CV{{1.0, 1.0}, {0.0, 0.0}}, 2), MathError::domain_error),
             "not Hermitian");
    t.expect(fails(inverse_real_dft(CV{{1.0, 0.0}}, 2), MathError::domain_error), "bin count");

    // 2 x 3: separable product of the two transforms.
    const CV grid{1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
    const std::vector<std::size_t> shape{2, 3};
    const double r = 0.5 * std::sqrt(3.0);
    const CV want2{21.0, {-3.0, 2.0 * r}, {-3.0, -2.0 * r}, -9.0, 0.0, 0.0};
    t.expect(close(dft_nd(grid, shape), want2), "2 x 3 dft");
    t.expect(close(inverse_dft_nd(want2, shape), grid), "2 x 3 inverse");
    const std::vector<std::size_t> wrong{4, 2};
    t.expect(fails(dft_nd(grid, wrong), MathError::domain_error), "shape mismatch");
}

auto cosines(TestContext& t) -> void {
    using enum TrigType;
    const std::array<std::pair<TrigType, RV>, 4> dcts{{
        {one, {11.5, -2.3660254037844384, -8.5, 0.0, -0.5, -0.6339745962155614, 24.5}},
        {two, {14.5, -3.1655710459492354, -6.0041803581606885, -0.1548513136366778,
               7.209906877124618, -0.6746710485213221, 18.71408723528531}},
        {three, {8.374337101166105, -7.563547675845512, -6.109213973017208, -1.9999999999999991,
                 3.02777274691326, -6.724579550074658, 17.995231350858013}},
        {four, {8.205791214414702, -8.108307698042797, -3.030206227859091, 4.59619407771256,
                3.2043565430193603, 6.1739732575298785, 18.496008769365712}},
    }};
    const std::array<std::pair<TrigType, RV>, 4> dsts{{
        {one, {11.704546113554008, -3.121320343559643, -5.646721758714459, -1.0, 5.252773177897205,
               -1.1213203435596428, 20.60404105016567}},
        {two, {10.98523000926304, -2.624526872884969, -6.403657273509247, -1.0226187918717935,
               -1.8888872827722878, -1.601908081013173, 27.5}},
        {three, {9.747818472361429, 2.4363188756194583, -7.660068320074936, 1.0, 2.172813886556474,
                 5.11086953914831, 18.286624375924802}},
        {four, {10.897583073060717, 3.299478903982171, -4.780661060693281, -6.0104076400856545,
                2.7434580038604492, -8.22528950010326, 17.031425447426095}},
    }};
    for (const auto& [type, want] : dcts) {
        const int name = static_cast<int>(type) + 1;
        t.expect(close(dct(kX, type), want), std::format("dct {}", name));
        t.expect(close(inverse_dct(want, type), kX), std::format("inverse dct {}", name));
    }
    for (const auto& [type, want] : dsts) {
        const int name = static_cast<int>(type) + 1;
        t.expect(close(dst(kX, type), want), std::format("dst {}", name));
        t.expect(close(inverse_dst(want, type), kX), std::format("inverse dst {}", name));
    }
    t.expect(fails(dct(RV{1.0}, one), MathError::domain_error), "DCT-I of one point");
    t.expect(close(dst(RV{3.0}, one), RV{6.0}), "DST-I of one point");
    t.expect(close(dct(RV{3.0}, two), RV{6.0}), "DCT-II of one point");
    t.expect(close(hartley(RV{1.0, 2.0, 3.0, 4.0}), RV{10.0, -4.0, -2.0, 0.0}), "Hartley");
}

auto arcs(TestContext& t) -> void {
    const CV x(kX.begin(), kX.end());
    const CV circle{{-1.2892796688943897, -5.257392623536769},
                    {-3.517675880638854, -1.1420391755639043},
                    {-2.6056870531555916, 1.1171288104658352},
                    {-1.827444859183288, 2.8176835109255576},
                    {0.9204662616133157, 3.7302037881486645}};
    t.expect(close(chirp_z(x, 5, std::polar(1.0, -0.3), std::polar(1.0, 0.5)), circle), "czt");
    const CV off{{3.846603904371839, -3.0996038547411757},
                 {-1.7840128419380126, -0.3391740316680606},
                 {0.05849356374208146, 1.9221312111849327},
                 {0.9812484726751034, 1.9740611591972708}};
    t.expect(close(chirp_z(x, 4, std::polar(0.9, -0.7), std::polar(1.1, 0.2)), off), "czt off circle");
    t.expect(fails(chirp_z(x, 3, cd{}, cd{1.0, 0.0}), MathError::domain_error), "w = 0");
    t.expect(fails(chirp_z(x, 400, cd{4.0, 0.0}, cd{1.0, 0.0}), MathError::overflow), "czt overflow");

    const auto g = goertzel(kX, 2.0 / 7.0);
    t.expect(g && std::abs(*g - cd{1.8478939220947792, 3.1372622850599727}) < 1e-12, "Goertzel bin 2");
    // At f = 0 the sum is exact, where the plain recurrence loses n^2 eps.
    const RV ones(100000, 0.1);
    const auto dc = goertzel(ones, 0.0);
    t.expect(dc && std::abs(*dc - cd{10000.0, 0.0}) < 1e-8, "Goertzel at zero");

    const auto frames = sliding_dft(kX, 3);
    t.expect(frames && frames->size() == 5, "five frames");
    if (frames) {
        for (std::size_t i = 0; i < frames->size(); ++i) {
            const CV part(kX.begin() + static_cast<std::ptrdiff_t>(i),
                          kX.begin() + static_cast<std::ptrdiff_t>(i) + 3);
            t.expect(close(Result<CV>{(*frames)[i]}, direct(part)), "sliding frame");
        }
    }
    t.expect(fails(sliding_dft(kX, 8), MathError::domain_error), "window too long");

    const CV hil{{1.0, 3.5193384900588676},
                 {-2.0, -2.670393301270729},
                 {3.5, -0.5749012948159004},
                 {0.25, -0.45768802314662127},
                 {4.0, 0.454715432426648},
                 {-1.5, 2.288647908045737},
                 {2.0, -2.5597192112980025}};
    t.expect(close(analytic_signal(kX), hil), "analytic signal");
    t.expect(close(hilbert_transform(RV{1.0, 0.0, -1.0, 0.0}), RV{0.0, 1.0, 0.0, -1.0}),
             "Hilbert of a cosine is a sine");
}

auto exact(TestContext& t) -> void {
    constexpr std::uint64_t p = 998244353;
    const std::vector<std::uint64_t> in{1, 2, 3, 4};
    const auto spectrum = ntt(in, p);
    t.expect(spectrum && spectrum->front() == 10, "ntt of 4");
    if (spectrum) {
        const auto back = inverse_ntt(*spectrum, p);
        t.expect(back && *back == in, "ntt round trip");
    }
    // p = 17, n = 4: h = 2 gives 2^4 = 16 of order 2, h = 3 gives 3^4 = 13 of order 4.
    const std::vector<std::uint64_t> small{0, 1, 0, 0};
    const auto s = ntt(small, 17);
    t.expect(s && *s == std::vector<std::uint64_t>{1, 13, 16, 4}, "ntt mod 17");
    t.expect(fails(ntt(in, 15), MathError::domain_error), "composite modulus");
    t.expect(fails(ntt(std::vector<std::uint64_t>{1, 2, 3}, p), MathError::domain_error), "length 3");

    using I = std::vector<std::int64_t>;
    const auto c = exact_convolution(I{1, -2, 3}, I{4, 5});
    t.expect(c && *c == I{4, -3, 2, 15}, "exact convolution");
    constexpr std::int64_t big = 3037000499;  // floor(sqrt(2^63))
    const auto b = exact_convolution(I{big}, I{-big});
    t.expect(b && *b == I{-9223372030926249001}, "near the int64 limit");
    constexpr auto low = std::numeric_limits<std::int64_t>::min();
    constexpr auto high = std::numeric_limits<std::int64_t>::max();
    const auto edge = exact_convolution(I{low, high}, I{1});
    t.expect(edge && *edge == I{low, high}, "both ends of int64");
    t.expect(fails(exact_convolution(I{low}, I{-1}), MathError::overflow), "2^63 does not fit");
    // The terms are large but cancel.
    const auto cancel = exact_convolution(I{big * 100, -big * 100}, I{1000000, 1000000});
    t.expect(cancel && (*cancel)[1] == 0, "cancelling terms");
    t.expect(fails(exact_convolution(I{big, big}, I{big, big}), MathError::overflow), "too large");

    t.expect(close(walsh_hadamard(RV{1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0}),
                   RV{4.0, 2.0, 0.0, -2.0, 0.0, 2.0, 0.0, 2.0}),
             "Walsh-Hadamard");
    t.expect(fails(walsh_hadamard(RV{1.0, 2.0, 3.0}), MathError::domain_error), "not a power of two");
}

auto fractional(TestContext& t) -> void {
    for (std::size_t n : {1U, 2U, 7U, 16U, 64U, 101U}) {
        const CV x = ramp(n);
        CV unitary = direct(x);
        for (cd& v : unitary) {
            v /= std::sqrt(static_cast<double>(n));
        }
        CV reversed(n);
        for (std::size_t j = 0; j < n; ++j) {
            reversed[j] = x.at((n - j) % n);
        }
        t.expect(close(fractional_fourier(x, 1.0), unitary, 1e-9), std::format("order 1, n={}", n));
        t.expect(close(fractional_fourier(x, 2.0), reversed, 1e-9), std::format("order 2, n={}", n));
        t.expect(close(fractional_fourier(x, 0.0), x, 1e-9), std::format("order 0, n={}", n));
    }
    // The trace is the sum of the eigenvalues exp(-i pi k a / 2) over the Hermite orders k,
    // which are 0 .. n-1 for odd n and 0 .. n-2 and n for even n.
    for (const auto& [n, orders] : {std::pair{std::size_t{5}, std::vector<int>{0, 1, 2, 3, 4}},
                                    std::pair{std::size_t{8}, std::vector<int>{0, 1, 2, 3, 4, 5, 6, 8}}}) {
        cd trace{};
        for (std::size_t j = 0; j < n; ++j) {
            CV impulse(n);
            impulse[j] = 1.0;
            const auto column = fractional_fourier(impulse, 0.5);
            trace += column ? (*column)[j] : cd{std::nan(""), 0.0};
        }
        cd want{};
        for (int k : orders) {
            want += std::polar(1.0, -0.25 * std::numbers::pi * k);
        }
        t.expect(std::abs(trace - want) < 1e-10, std::format("trace of the half order, n={}", n));
    }
    t.expect(fails(fractional_fourier(CV(300), 0.5), MathError::not_implemented), "too long");
}

auto non_uniform(TestContext& t) -> void {
    const RV points{-3.1, -1.0, 0.0, 0.4, 2.9, 7.5};
    const CV strengths{{1.0, 0.0}, {0.0, 2.0}, {-1.0, 0.5}, {3.0, 0.0}, {0.5, -0.5}, {1.0, 1.0}};
    constexpr std::size_t modes = 11;
    const auto first = nufft_type1(points, strengths, modes);
    t.expect(first && first->error_bound < 1e-11, "type 1 bound is small");
    if (first) {
        for (std::size_t i = 0; i < modes; ++i) {
            const double m = static_cast<double>(i) - 5.0;
            cd sum{};
            for (std::size_t j = 0; j < points.size(); ++j) {
                sum += strengths[j] * std::polar(1.0, -m * points[j]);
            }
            t.expect(std::abs(sum - first->values[i]) <= first->error_bound, "type 1 within its bound");
        }
    }
    const auto second = nufft_type2(strengths, points);
    t.expect(second.has_value(), "type 2");
    if (second) {
        for (std::size_t j = 0; j < points.size(); ++j) {
            cd sum{};
            for (std::size_t i = 0; i < strengths.size(); ++i) {
                const double m = static_cast<double>(i) - 3.0;
                sum += strengths[i] * std::polar(1.0, m * points[j]);
            }
            t.expect(std::abs(sum - second->values[j]) <= second->error_bound, "type 2 within its bound");
        }
    }
    t.expect(fails(nufft_type1(RV{100.0}, CV{1.0}, 4), MathError::domain_error), "point too far");
}

auto convolutions(TestContext& t) -> void {
    t.expect(close(correlation(kX, RV{2.0, -1.0, 0.5}),
                   RV{0.5, -2.0, 5.75, -7.375, 8.75, -4.25, 10.5, -5.0, 4.0}),
             "correlation");
    t.expect(close(circular_convolution(RV{1.0, 2.0, 3.0}, RV{4.0, 5.0, 6.0}), RV{31.0, 31.0, 28.0}),
             "circular convolution");
    t.expect(close(circular_correlation(RV{1.0, 2.0, 3.0}, RV{4.0, 5.0, 6.0}), RV{32.0, 29.0, 29.0}),
             "circular correlation");
    const RV want{1.0, -1.0, 1.5, 3.75, 4.25, 2.5, 0.5, 2.0};
    for (std::size_t block : {1U, 2U, 3U, 7U, 100U}) {
        t.expect(close(overlap_add(kX, RV{1.0, 1.0}, block), want), std::format("overlap-add {}", block));
    }
    t.expect(fails(circular_convolution(RV{1.0}, RV{1.0, 2.0}), MathError::domain_error), "lengths");
    t.expect(fails(overlap_add(kX, RV{1.0}, 0), MathError::domain_error), "block 0");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.transforms")
        .test("fourier", fourier)
        .test("cosine_and_sine", cosines)
        .test("arcs_and_analytic", arcs)
        .test("exact", exact)
        .test("fractional", fractional)
        .test("non_uniform", non_uniform)
        .test("convolution", convolutions)
        .run();
}
