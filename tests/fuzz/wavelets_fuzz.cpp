// Fuzz tests for nimblecas.wavelets and nimblecas.wavelets.filters.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.rational;
import nimblecas.ratpoly.rational;
import nimblecas.wavelets;

using namespace nimblecas;
using namespace nimblecas::wavelets;

namespace {

using RV = std::vector<double>;
using QV = std::vector<Rational>;
using fuzz::Verdict;

auto holds(bool condition, std::string_view what) -> Verdict { return condition ? fuzz::pass() : Verdict{std::string{what}}; }
auto near(const RV& a, const RV& b, double tolerance) -> bool {
    return std::ranges::equal(a, b, [tolerance](double x, double y) { return std::abs(x - y) <= tolerance; });
}
auto norm(const RV& v) -> double { return std::sqrt(std::transform_reduce(v.begin(), v.end(), v.begin(), 0.0)); }
auto numbers(std::uint64_t seed, std::size_t n) -> RV {
    fuzz::Source source(seed);
    RV x(n);
    std::ranges::generate(x, [&source] { return static_cast<double>(source.below(129)) - 64.0; });
    return x;
}
// daubechies 1 .. 10, symlet 2 .. 8, coiflet 1 .. 3.
auto bank_of(std::int64_t k) -> Result<FilterBank> {
    const int n = static_cast<int>(k);
    return n < 10 ? orthogonal_filters(Family::daubechies, n + 1) : n < 17 ? orthogonal_filters(Family::symlet, n - 8) : orthogonal_filters(Family::coiflet, n - 16);
}

// --- Exact ---------------------------------------------------------------------------------------

auto haar(const QV& drawn, std::size_t levels, std::size_t rows) -> Verdict {
    const std::size_t block = std::size_t{1} << levels;
    QV x = drawn;
    x.resize((drawn.size() / block + 1) * block);
    const auto level = haar_dwt(x);
    if (!level) {
        return fuzz::skip();  // overflow
    }
    if (haar_lifting_forward(x).transform([&](const HaarLevel& l) { return l.approx == level->approx && l.detail == level->detail; }) == false) {
        return "lifting differs from the filters";
    }
    const auto same = [&x](const QV& back) { return back == x; };
    if (haar_idwt(level->approx, level->detail).transform(same) == false || haar_lifting_inverse(level->approx, level->detail).transform(same) == false ||
        haar_dwt_multi(x, levels).and_then(haar_idwt_multi).transform(same) == false) {
        return "the inverse is another signal";
    }
    // Small rationals do not overflow on one level; a matrix of two or more even rows.
    QV square;
    for (std::size_t i = 0; i < 2 * rows; ++i) {
        square.append_range(x);
    }
    const auto plane = haar_dwt_2d(square, 2 * rows, x.size()).and_then(haar_idwt_2d);
    if (plane.transform([&square](const QV& back) { return back == square; }) == false) {
        return "the inverse is another matrix";
    }
    const std::vector<QV> batch{x, square, QV(3)};
    const auto one = parallel_dwt_batch(batch);
    const auto more = parallel_dwt_multi_batch(batch, levels, rows);
    return holds(one.size() == 3 && more.size() == 3 && !one.back() && one.front().transform([&](const HaarLevel& l) { return l.approx == level->approx; }) == true, "a batch");
}

// --- Filters -------------------------------------------------------------------------------------

auto filters(int order, int moment) -> Verdict {
    const std::array known{std::pair{daubechies(order), order >= 1 && order <= 10}, std::pair{symlet(order), order >= 2 && order <= 8}, std::pair{coiflet(order), order >= 1 && order <= 3}};
    for (std::size_t family = 0; family < known.size(); ++family) {
        const auto& [bank, exists] = known.at(family);
        if (bank.has_value() != exists) {
            return "an order that does not exist, or none";
        }
        // A coiflet has 2 `order` moments.
        const int moments = family == 2 ? 2 * order : order;
        const bool good = bank.transform([&](const FilterBank& f) {
                                  const auto taps = static_cast<double>(f.analysis_lo.size());
                                  const double size = 1e-9 * std::pow(taps, std::max(moment, 0));
                                  const bool vanishes = moment < 0 || moment >= moments ||
                                                        (std::abs(lowpass_alternating_moment(f.analysis_lo, moment)) < size && std::abs(highpass_moment(f.analysis_hi, moment)) < size);
                                  return vanishes && std::abs(lowpass_sum(f.analysis_lo) - std::numbers::sqrt2) < 1e-9 && std::abs(orthogonality_defect(f.analysis_lo, moment)) < 1e-9 &&
                                         make_orthogonal(f.analysis_lo).synthesis_hi == f.analysis_hi;
                              }).value_or(true);
        if (!good) {
            return "a filter breaks its equations";
        }
    }
    return holds(biorthogonal_filters(order, moment).has_value() == (order == 2 && moment == 2), "a biorthogonal pair");
}

// --- Transforms ----------------------------------------------------------------------------------

auto transforms(std::int64_t filter, std::int64_t length, std::size_t levels, std::uint64_t seed) -> Verdict {
    const std::size_t n = static_cast<std::size_t>(length) << levels;
    const RV x = numbers(seed, n);
    const double size = 1e-8 * (1.0 + norm(x));
    return bank_of(filter)
        .transform([&](const FilterBank& bank) -> Verdict {
            const auto one = dwt(x, bank).value_or(DwtLevel{});
            if (one.approx.size() != n / 2 || std::abs(std::hypot(norm(one.approx), norm(one.detail)) - norm(x)) > size) {
                return "the energy of a level";
            }
            if (!near(idwt(one.approx, one.detail, bank).value_or(RV{}), x, size)) {
                return "the inverse of a level";
            }
            const auto all = dwt_multi(x, bank, levels);
            if (!near(all.and_then([&](const Decomposition& d) { return idwt_multi(d, bank); }).value_or(RV{}), x, size)) {
                return "the inverse of all levels";
            }
            const auto packet = wavelet_packet(x, bank, levels).value_or(std::vector<RV>{});
            if (packet.size() != std::size_t{1} << levels || all.transform([&](const Decomposition& d) { return d.approx == packet.front(); }) == false) {
                return "the first packet is not the approximation";
            }
            // The stationary transform keeps the even places that the other drops.
            const auto still = swt(x, bank).value_or(SwtLevel{});
            RV even;
            for (std::size_t i = 0; i < still.approx.size(); i += 2) {
                even.push_back(still.approx[i]);
            }
            if (still.detail.size() != n || !near(even, one.approx, size)) {
                return "the stationary transform";
            }
            const std::vector<RV> batch{x, RV(3, 1.0)};
            const auto serial = parallel_dwt_batch(batch, bank);
            const auto deep = parallel_dwt_multi_batch(batch, bank, levels, 2);
            return holds(serial.size() == 2 && !serial.back() && serial.front().transform([&](const DwtLevel& l) { return l.approx == one.approx; }) == true && deep.size() == 2 &&
                             deep.front().has_value() && !deep.back(),
                         "a batch");
        })
        .value_or("no filter");
}
auto lifting(std::int64_t length, std::uint64_t seed) -> Verdict {
    // Whole numbers and dyadic weights: exact.
    const RV x = numbers(seed, 2 * static_cast<std::size_t>(length));
    const auto back = cdf53_forward(x).and_then([](const DwtLevel& l) { return cdf53_inverse(l.approx, l.detail); });
    return holds(back == Result<RV>{x}, "the inverse is another signal");
}
auto matrices(std::int64_t filter, std::int64_t height, std::int64_t width, std::uint64_t seed) -> Verdict {
    const std::size_t rows = 2 * static_cast<std::size_t>(height);
    const std::size_t cols = 2 * static_cast<std::size_t>(width);
    const RV x = numbers(seed, rows * cols);
    const double size = 1e-8 * (1.0 + norm(x));
    const std::vector<std::size_t> shape{rows, cols};
    const auto verdict = bank_of(filter).and_then([&](const FilterBank& bank) {
        return dwt_2d(x, rows, cols, bank).and_then([&](const WaveletLevel2D& plane) {
            return dwt_nd(x, shape, bank).and_then([&](const NdWaveletTensor& tensor) {
                return idwt_2d(plane, bank).and_then([&](const RV& back) {
                    return idwt_nd(tensor, bank).transform([&](const RV& same) -> Verdict {
                        if (!near(back, x, size) || !near(same, x, size)) {
                            return "the inverse is another matrix";
                        }
                        // The tensor has the bands side by side: ll and hl above, lh and hh below.
                        RV joined;
                        for (const auto& [left, right] : {std::pair{&plane.ll, &plane.hl}, std::pair{&plane.lh, &plane.hh}}) {
                            for (std::size_t i = 0; i < plane.rows; ++i) {
                                joined.append_range(*left | std::views::drop(i * plane.cols) | std::views::take(plane.cols));
                                joined.append_range(*right | std::views::drop(i * plane.cols) | std::views::take(plane.cols));
                            }
                        }
                        return holds(near(joined, tensor.data, size), "two dimensions differ from the tensor");
                    });
                });
            });
        });
    });
    if (!verdict || *verdict) {
        return verdict.value_or("refused");
    }
    // The directional bands add up to the image.
    for (const auto& bands : {curvelet_transform_2d(x, rows, cols), shearlet_transform_2d(x, rows, cols)}) {
        RV sum(x.size());
        std::ranges::for_each(bands.value_or(std::vector<RV>{}), [&sum](const RV& band) { std::ranges::transform(sum, band, sum.begin(), std::plus{}); });
        if (!near(sum, x, size)) {
            return "the directional bands do not add up";
        }
    }
    return fuzz::pass();
}

// --- Continuous wavelets -------------------------------------------------------------------------

auto continuous(double t, double parameter) -> Verdict {
    const std::array values{morlet(t, parameter).real(), morlet(t, parameter).imag(), morlet_real(t), ricker(t, 1.0 + std::abs(parameter)), shannon(t), meyer_hat(t), complex_gaussian(t).real(), complex_gaussian(t).imag()};
    if (!std::ranges::all_of(values, [](double v) { return std::isfinite(v); })) {
        return "no finite number";
    }
    return holds(ricker(t) == ricker(-t) && shannon(t) == shannon(-t) && meyer_hat(t) == meyer_hat(-t) && morlet_real(t, parameter) == morlet(t, parameter).real(), "a symmetry");
}
// psi(-1 - t) = psi(t), and |psi| falls like |t|^-5.
auto meyer_far(double t) -> Verdict {
    const double value = meyer(t);
    const double bound = std::abs(t) < 2.0 ? 2.0 : 1e4 * std::pow(std::abs(t) - 1.0, -5.0);
    return holds(std::abs(meyer(-1.0 - t) - value) < 1e-13 && std::abs(value) < std::max(bound, 1e-14), std::format("psi({}) = {}", t, value));
}
// The transform of one impulse is the wavelet, turned round.
auto impulse(std::size_t n, std::size_t place, double scale) -> Verdict {
    RV x(n + 1);
    const std::size_t at = place % x.size();
    x[at] = 1.0;
    const auto psi = [](double t) { return morlet(t); };
    const RV scales{scale, 2.0 * scale};
    const auto w = cwt(x, scales, psi);
    if (w != parallel_cwt(x, scales, psi) || !w) {
        return "in parallel something else";
    }
    for (std::size_t b = 0; b < x.size(); ++b) {
        const std::complex<double> want = std::conj(psi((static_cast<double>(at) - static_cast<double>(b)) / scale)) / std::sqrt(scale);
        if (std::abs(w->front().at(b) - want) > 1e-14 * (1.0 + std::abs(want))) {
            return "not the wavelet";
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto count = [](std::int64_t lo, std::int64_t hi) { return fuzz::mapped(fuzz::integers(lo, hi), [](std::int64_t v) { return static_cast<std::size_t>(v); }); };
    const auto small = [](std::int64_t lo, std::int64_t hi) { return fuzz::mapped(fuzz::integers(lo, hi), [](std::int64_t v) { return static_cast<int>(v); }); };
    const auto seed = fuzz::Arbitrary<std::uint64_t>::make();
    const auto filter = fuzz::integers(0, 19);
    const auto wild = fuzz::vectors_of(fuzz::mixed(fuzz::reals(-3.0, 3.0), fuzz::any_real(), 0.05), 0, 16);
    const auto taps = fuzz::vectors_of(fuzz::mixed(fuzz::reals(-1.0, 1.0), fuzz::any_real(), 0.02), 0, 6);
    const auto even = fuzz::mapped(fuzz::vectors_of(fuzz::integers(-9, 9), 4, 4), [](const std::vector<std::int64_t>& v) { return RV(v.begin(), v.end()); });
    const auto bands = fuzz::mixed(wild, even, 0.6);
    const auto two = fuzz::mixed(count(2, 2), count(0, 4), 0.3);
    const auto pair = fuzz::mixed(fuzz::vectors_of(fuzz::reals(-1.0, 1.0), 2, 2), taps, 0.3);
    const auto shape = fuzz::mixed(fuzz::vectors_of(two, 2, 2), fuzz::vectors_of(count(0, 8), 0, 3), 0.5);
    const auto positive = fuzz::magnitudes(-3.0, 3.0);
    const auto any = fuzz::mixed(fuzz::reals(-50.0, 50.0), fuzz::mapped(fuzz::any_real(), [](double x) { return std::isfinite(x) ? x : 0.0; }), 0.5);
    const auto psi = [](double t) { return morlet(t); };
    const auto bank = [](const RV& lo, const RV& hi) { return FilterBank{.analysis_lo = lo, .analysis_hi = hi, .synthesis_lo = hi, .synthesis_hi = lo}; };
    const auto flat = [](const auto& level) { return std::vector{level.approx, level.detail}; };
    const auto four = [](const auto& level) { return std::vector{level.ll, level.lh, level.hl, level.hh}; };
    return fuzz::Suite("fuzz: nimblecas.wavelets", 200)
        .law("haar_dwt", haar, fuzz::vectors_of(fuzz::small_rationals(), 0, 12), count(1, 3), count(1, 3))
        .law("daubechies", filters, small(-2, 12), small(-2, 21))
        .law("dwt", transforms, filter, fuzz::integers(1, 6), count(1, 4), seed)
        .law("cdf53_forward", lifting, fuzz::integers(1, 20), seed)
        .law("dwt_2d", matrices, filter, fuzz::integers(1, 5), fuzz::integers(1, 5), seed)
        .law("morlet", continuous, any, fuzz::reals(-1e6, 1e6))
        .law("meyer", meyer_far, fuzz::mixed(fuzz::reals(-20.0, 20.0), fuzz::magnitudes(0.0, 3.95, true), 0.2))
        .law("cwt", impulse, count(0, 30), count(0, 30), positive)
        // Any arguments.
        .function("dwt", [=](const RV& x, const RV& lo, const RV& hi) { return dwt(x, bank(lo, hi)).transform(flat); }, bands, taps, taps)
        .function("idwt", [=](const RV& a, const RV& d, const RV& lo, const RV& hi) { return idwt(a, d, bank(lo, hi)); }, bands, bands, taps, taps)
        .function("dwt_multi", [=](const RV& x, const RV& lo, std::size_t levels) { return dwt_multi(x, make_orthogonal(lo), levels).transform([](const Decomposition& d) { return d.approx; }); }, bands, taps, count(0, 4))
        .function("idwt_multi", [=](const RV& a, const std::vector<RV>& d, const RV& lo) { return idwt_multi({.details = d, .approx = a}, make_orthogonal(lo)); }, bands, fuzz::vectors_of(bands, 0, 2), taps)
        .function("swt", [=](const RV& x, const RV& lo, const RV& hi, std::size_t level) { return swt(x, bank(lo, hi), level).transform(flat); }, bands, taps, taps, count(0, 40))
        .function("wavelet_packet", [=](const RV& x, const RV& lo, std::size_t level) { return wavelet_packet(x, make_orthogonal(lo), level); }, bands, taps, count(0, 5))
        .function("cdf53_forward", [=](const RV& x) { return cdf53_forward(x).transform(flat); }, bands)
        .function("cdf53_inverse", cdf53_inverse, bands, bands)
        .function("cwt", [=](const RV& x, const RV& scales) { return cwt(x, scales, psi); }, bands, bands)
        .function("parallel_cwt", [=](const RV& x, const RV& scales) { return parallel_cwt(x, scales, psi, 3); }, bands, bands)
        .function("dwt_2d", [=](const RV& x, std::size_t rows, std::size_t cols, const RV& lo, const RV& hi) { return dwt_2d(x, rows, cols, bank(lo, hi)).transform(four); }, even, two, two, pair, pair)
        .function("idwt_2d", [=](const RV& a, const RV& b, std::size_t rows, std::size_t cols, const RV& lo) { return idwt_2d({.ll = a, .lh = b, .hl = b, .hh = a, .rows = rows, .cols = cols}, make_orthogonal(lo)); }, bands, bands, count(0, 4), count(0, 4), taps)
        .function("dwt_nd", [=](const RV& x, const std::vector<std::size_t>& sides, const RV& lo, const RV& hi) { return dwt_nd(x, sides, bank(lo, hi)).transform([](const NdWaveletTensor& t) { return t.data; }); }, even, shape, pair, pair)
        .function("idwt_nd", [=](const RV& x, const std::vector<std::size_t>& sides, const RV& lo) { return idwt_nd({.data = x, .shape = sides}, make_orthogonal(lo)); }, bands, shape, taps)
        .function("curvelet_transform_2d", curvelet_transform_2d, bands, count(0, 4), count(0, 4))
        .function("shearlet_transform_2d", shearlet_transform_2d, bands, count(0, 4), count(0, 4))
        .excluded("haar_idwt", "in the law of haar_dwt")
        .excluded("haar_dwt_multi", "in the law of haar_dwt")
        .excluded("haar_idwt_multi", "in the law of haar_dwt")
        .excluded("haar_lifting_forward", "in the law of haar_dwt")
        .excluded("haar_lifting_inverse", "in the law of haar_dwt")
        .excluded("haar_dwt_2d", "in the law of haar_dwt")
        .excluded("haar_idwt_2d", "in the law of haar_dwt")
        .excluded("parallel_dwt_batch", "in the laws of haar_dwt and dwt")
        .excluded("parallel_dwt_multi_batch", "in the laws of haar_dwt and dwt")
        .excluded("symlet", "in the law of daubechies")
        .excluded("coiflet", "in the law of daubechies")
        .excluded("orthogonal_filters", "in the law of dwt")
        .excluded("make_orthogonal", "in the law of daubechies")
        .excluded("lowpass_sum", "in the law of daubechies")
        .excluded("lowpass_alternating_moment", "in the law of daubechies")
        .excluded("highpass_moment", "in the law of daubechies")
        .excluded("orthogonality_defect", "in the law of daubechies")
        .excluded("biorthogonal_filters", "in the law of daubechies")
        .excluded("morlet_real", "in the law of morlet")
        .excluded("ricker", "in the law of morlet")
        .excluded("shannon", "in the law of morlet")
        .excluded("meyer_hat", "in the law of morlet")
        .excluded("complex_gaussian", "in the law of morlet")
        .run();
}
