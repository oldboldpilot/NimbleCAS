// The design of the filter pairs, and the transforms.
// @author Olumuyiwa Oluwasanmi

module nimblecas.dual_tree;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.railway;
import nimblecas.wavelets.filters;
import nimblecas.wide_dense;
import nimblecas.widefloat;

namespace nimblecas::dual_tree {
namespace {

// --- The filter pair ------------------------------------------------------------------------

auto convolved(const WideRow& a, const WideRow& b) -> WideRow {
    WideRow out(a.size() + b.size() - 1);
    for (std::size_t i = 0; i < a.size(); ++i) {
        wide_accumulate(std::span{out}.subspan(i, b.size()), a[i], b);
    }
    return out;
}
auto reversed(const WideRow& a) -> WideRow { return WideRow(a.rbegin(), a.rend()); }
// The coefficients of (1 + z)^n.
auto binomials(std::size_t n) -> WideRow {
    WideRow out{1.0};
    while (out.size() <= n) {
        out = convolved(out, {1.0, 1.0});
    }
    return out;
}
// The denominator of the allpass filter of Thiran with the delay 1/2, maximally flat at the frequency 0:
// d(n+1) / d(n) = (L - n)(L - n - 1/2) / ((n + 1)(n + 3/2)).
auto half_delay(std::int64_t flatness) -> WideRow {
    WideRow d{1.0};
    for (std::int64_t n = 0; n < flatness; ++n) {
        d.push_back(d.back() * WideReal::ratio((flatness - n) * (2 * (flatness - n) - 1), (n + 1) * (2 * n + 3)));
    }
    return d;
}
// r with r(-j) = r(j), j < size, for which r * s is 1 at 0 and 0 at the other even places; s is symmetric with 2 size + 1
// coefficients.
auto half_band_partner(const WideRow& s, std::size_t size) -> Result<WideRow> {
    const WideRow half(s.rbegin() + static_cast<std::ptrdiff_t>(size), s.rend());
    const auto from_centre = [&half](std::size_t k) { return k < half.size() ? half[k] : WideReal{}; };
    WideRows equations = wide_zeros(size, size);
    WideRows right = wide_zeros(size, 1);
    right[0][0] = 1.0;
    for (std::size_t m = 0; m < size; ++m) {
        for (std::size_t j = 0; j < size; ++j) {
            const std::size_t even = 2 * m;
            equations[m][j] = from_centre(even > j ? even - j : j - even) + (j > 0 ? from_centre(even + j) : WideReal{});
        }
    }
    return wide_solve(std::move(equations), std::move(right)).transform([](const WideRows& x) { return wide_transpose(x).front(); });
}
// q with sum q_i q_(i+m) = r_m and all zeros within the unit circle, by the iteration of Wilson: Newton steps from a
// constant, which stay such filters and converge for every r with a positive spectrum.
struct Factor {
    WideRow q;
    int steps{};
    bool settled{};
};
auto spectral_factor(const WideRow& r) -> Result<WideRow> {
    WideRow start(r.size());
    start.front() = wide_sqrt(std::ranges::fold_left(r, WideReal{}, [](const WideReal& sum, const WideReal& x) { return sum + x.abs().scaled(1); }));
    return try_while(Factor{.q = std::move(start)}, [](const Factor& f) { return !f.settled && f.steps < 200; },
                     [&r](Factor f) {
                         const std::size_t n = r.size();
                         WideRows jacobian;
                         WideRows right;
                         for (std::size_t m = 0; m < n; ++m) {
                             // q_(i+m) and q_(i-m), 0 outside.
                             WideRow later(f.q.begin() + static_cast<std::ptrdiff_t>(m), f.q.end());
                             later.resize(n);
                             WideRow both(m);
                             both.append_range(f.q | std::views::take(n - m));
                             wide_accumulate(both, 1.0, later);
                             jacobian.push_back(std::move(both));
                             right.push_back({r[m] + wide_dot(f.q, later)});
                         }
                         return wide_solve(std::move(jacobian), std::move(right)).transform([&f](const WideRows& x) {
                             WideRow next = wide_transpose(x).front();
                             wide_accumulate(f.q, -1.0, next);
                             f.settled = std::ranges::all_of(f.q, [&next](const WideReal& change) { return change.exponent() < next.front().exponent() - 440; });
                             f.q = std::move(next);
                             ++f.steps;
                             return std::move(f);
                         });
                     })
        .and_then([](Factor f) { return f.settled ? Result<WideRow>{std::move(f.q)} : make_error<WideRow>(MathError::not_converged); });
}

// --- The filters of a level -----------------------------------------------------------------

constexpr std::size_t kMostTaps = 128;
constexpr std::size_t kMostLevels = 32;

auto all_finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}
auto orthonormal(std::span<const double> h) -> bool {
    if (h.empty() || h.size() % 2 != 0 || h.size() > kMostTaps || !std::ranges::all_of(h, [](double x) { return std::abs(x) <= 1.1; })) {
        return false;
    }
    for (std::size_t shift = 0; shift < h.size(); shift += 2) {
        const auto later = h.subspan(shift);
        const double product = std::transform_reduce(later.begin(), later.end(), h.begin(), 0.0);
        if (std::abs(product - (shift == 0 ? 1.0 : 0.0)) > 1e-9) {
            return false;
        }
    }
    return true;
}
auto valid(const DualTreeBank& bank) -> bool { return orthonormal(bank.first) && orthonormal(bank.pair.low_a) && orthonormal(bank.pair.low_b); }

struct Stage {
    std::vector<double> low;
    std::vector<double> high;
    std::size_t shift{};
};
auto stage(const std::vector<double>& low, std::size_t shift) -> Stage {
    return {.low = low, .high = wavelets::make_orthogonal(low).analysis_hi, .shift = shift};
}
// The filters of the trees a and b on a level.
auto stages(const DualTreeBank& bank, std::size_t level) -> std::array<Stage, 2> {
    return level == 0 ? std::array<Stage, 2>{stage(bank.first, 0), stage(bank.first, 1)} : std::array<Stage, 2>{stage(bank.pair.low_a, 0), stage(bank.pair.low_b, 0)};
}

// out[k] = sum of f[i] x[2k + shift + i], x periodic.
auto filtered(std::span<const double> x, std::span<const double> f, std::size_t shift) -> std::vector<double> {
    std::vector<double> periodic(x.size() + shift + f.size());
    for (std::size_t i = 0; double& y : periodic) {
        y = x[i];
        i = i + 1 < x.size() ? i + 1 : 0;
    }
    std::vector<double> out(x.size() / 2);
    for (std::size_t k = 0; k < out.size(); ++k) {
        const auto part = std::span<const double>{periodic}.subspan(2 * k + shift, f.size());
        out[k] = std::transform_reduce(f.begin(), f.end(), part.begin(), 0.0);
    }
    return out;
}
// Adds the transpose of filtered to x.
auto spread(std::span<const double> c, std::span<const double> f, std::size_t shift, std::span<double> x) -> void {
    std::vector<double> line(x.size() + shift + f.size());
    for (std::size_t k = 0; k < c.size(); ++k) {
        const auto part = std::span{line}.subspan(2 * k + shift, f.size());
        std::ranges::transform(part, f, part.begin(), [factor = c[k]](double sum, double tap) { return sum + factor * tap; });
    }
    for (std::size_t i = 0; const double y : line) {
        x[i] += y;
        i = i + 1 < x.size() ? i + 1 : 0;
    }
}

auto good_levels(std::size_t n, std::size_t levels) -> bool {
    return levels >= 1 && levels <= kMostLevels && n > 0 && n % (std::size_t{1} << levels) == 0;
}

// --- Matrices ---------------------------------------------------------------------------------

using FourTrees = std::array<RealMatrix, 4>;  // aa, ab, ba, bb: along the columns, along the rows
constexpr double kPart = std::numbers::sqrt2 / 4.0;  // 1 / sqrt(8)

// The filters along the columns and along the rows for each of them.
auto stages_2d(const DualTreeBank& bank, std::size_t level) -> std::array<std::pair<Stage, Stage>, 4> {
    const auto [a, b] = stages(bank, level);
    return {std::pair{a, a}, std::pair{a, b}, std::pair{b, a}, std::pair{b, b}};
}
auto rows_filtered(const RealMatrix& x, std::span<const double> f, std::size_t shift) -> RealMatrix {
    RealMatrix out(x.rows(), x.cols() / 2);
    for (std::size_t i = 0; i < x.rows(); ++i) {
        std::ranges::copy(filtered(x.row(i), f, shift), out.row(i).begin());
    }
    return out;
}
auto rows_spread(const RealMatrix& low, const RealMatrix& high, const Stage& s) -> RealMatrix {
    RealMatrix out(low.rows(), 2 * low.cols());
    for (std::size_t i = 0; i < low.rows(); ++i) {
        spread(low.row(i), s.low, s.shift, out.row(i));
        spread(high.row(i), s.high, s.shift, out.row(i));
    }
    return out;
}
// (psi_a + i psi_b) of the columns times (psi_a + i psi_b) of the rows, or times its conjugate.
auto combined(const FourTrees& t) -> std::vector<DenseMatrix> {
    const auto& [aa, ab, ba, bb] = t;
    std::vector<DenseMatrix> out(2, DenseMatrix(aa.rows(), aa.cols()));
    for (std::size_t i = 0; i < aa.rows(); ++i) {
        for (std::size_t j = 0; j < aa.cols(); ++j) {
            out[0](i, j) = ComplexDouble{kPart * (aa(i, j) - bb(i, j)), kPart * (ab(i, j) + ba(i, j))};
            out[1](i, j) = ComplexDouble{kPart * (aa(i, j) + bb(i, j)), kPart * (ba(i, j) - ab(i, j))};
        }
    }
    return out;
}
// The transpose of combined.
auto separated(const DenseMatrix& same, const DenseMatrix& opposite) -> FourTrees {
    const RealMatrix zero(same.rows(), same.cols());
    FourTrees out{zero, zero, zero, zero};
    auto& [aa, ab, ba, bb] = out;
    for (std::size_t i = 0; i < same.rows(); ++i) {
        for (std::size_t j = 0; j < same.cols(); ++j) {
            const ComplexDouble s = same(i, j);
            const ComplexDouble o = opposite(i, j);
            aa(i, j) = kPart * (s.real() + o.real());
            bb(i, j) = kPart * (o.real() - s.real());
            ab(i, j) = kPart * (s.imag() - o.imag());
            ba(i, j) = kPart * (s.imag() + o.imag());
        }
    }
    return out;
}
auto well_formed(const OrientedPyramid& p) -> bool {
    if (p.details.empty() || p.details.size() > kMostLevels || p.approx.size() != 2 || p.approx.front().rows() == 0 || p.approx.front().cols() == 0) {
        return false;
    }
    std::size_t rows = p.approx.front().rows();
    std::size_t cols = p.approx.front().cols();
    const auto fits = [&](const DenseMatrix& m) { return m.rows() == rows && m.cols() == cols && m.finite(); };
    bool good = std::ranges::all_of(p.approx, fits);
    for (const std::vector<DenseMatrix>& level : p.details | std::views::reverse) {
        good = good && level.size() == 6 && std::ranges::all_of(level, fits);
        rows *= 2;
        cols *= 2;
    }
    return good;
}

}  // namespace

auto hilbert_pair(std::size_t moments, std::size_t flatness) -> Result<HilbertPair> {
    if (moments < 1 || moments > 12 || flatness < 1 || flatness > 12) {
        return make_error<HilbertPair>(MathError::domain_error);
    }
    // Both filters are q (1 + z)^K times d or its reverse, so the product with the reverse is r (1 + z)^2K d d_reversed.
    const WideRow d = half_delay(static_cast<std::int64_t>(flatness));
    return half_band_partner(convolved(convolved(d, reversed(d)), binomials(2 * moments)), moments + flatness).and_then(spectral_factor).and_then([&](const WideRow& q) {
        const WideRow common = convolved(q, binomials(moments));
        return zip_results(wide_rounded(convolved(common, d)), wide_rounded(convolved(common, reversed(d)))).transform(unpacked([](std::vector<double> a, std::vector<double> b) {
            return HilbertPair{.low_a = std::move(a), .low_b = std::move(b)};
        }));
    });
}

auto dual_tree_bank(std::span<const double> first, std::size_t moments, std::size_t flatness) -> Result<DualTreeBank> {
    if (!orthonormal(first)) {
        return make_error<DualTreeBank>(MathError::domain_error);
    }
    return hilbert_pair(moments, flatness).transform([first](HilbertPair pair) {
        return DualTreeBank{.first = std::vector<double>(first.begin(), first.end()), .pair = std::move(pair)};
    });
}

auto dual_tree_decompose(std::span<const double> x, const DualTreeBank& bank, std::size_t levels) -> Result<ComplexPyramid> {
    if (!valid(bank) || !good_levels(x.size(), levels) || !all_finite(x)) {
        return make_error<ComplexPyramid>(MathError::domain_error);
    }
    const auto together = [](const std::vector<double>& a, const std::vector<double>& b) {
        ComplexVector out(a.size());
        std::ranges::transform(a, b, out.begin(), [](double re, double im) { return ComplexDouble{re / std::numbers::sqrt2, im / std::numbers::sqrt2}; });
        return out;
    };
    std::array<std::vector<double>, 2> state;
    state.fill(std::vector<double>(x.begin(), x.end()));
    ComplexPyramid out;
    bool finite = true;
    for (std::size_t level = 0; level < levels; ++level) {
        const auto [a, b] = stages(bank, level);
        out.details.push_back(together(filtered(state[0], a.high, a.shift), filtered(state[1], b.high, b.shift)));
        state = {filtered(state[0], a.low, a.shift), filtered(state[1], b.low, b.shift)};
        finite = finite && std::ranges::all_of(out.details.back(), [](ComplexDouble z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); });
    }
    out.approx = together(state[0], state[1]);
    return finite && all_finite(state[0]) && all_finite(state[1]) ? Result<ComplexPyramid>{std::move(out)} : make_error<ComplexPyramid>(MathError::overflow);
}

auto dual_tree_reconstruct(const ComplexPyramid& pyramid, const DualTreeBank& bank) -> Result<std::vector<double>> {
    std::size_t length = pyramid.approx.size();
    const auto finite = [](const ComplexVector& v) { return std::ranges::all_of(v, [](ComplexDouble z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }); };
    bool good = valid(bank) && length > 0 && !pyramid.details.empty() && pyramid.details.size() <= kMostLevels && finite(pyramid.approx);
    for (const ComplexVector& detail : pyramid.details | std::views::reverse) {
        good = good && detail.size() == length && finite(detail);
        length *= 2;
    }
    if (!good) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const auto real = [](const ComplexVector& v) { return std::ranges::to<std::vector<double>>(v | std::views::transform([](ComplexDouble z) { return z.real() / std::numbers::sqrt2; })); };
    const auto imaginary = [](const ComplexVector& v) { return std::ranges::to<std::vector<double>>(v | std::views::transform([](ComplexDouble z) { return z.imag() / std::numbers::sqrt2; })); };
    const auto finer = [](std::span<const double> low, std::span<const double> high, const Stage& s) {
        std::vector<double> out(2 * low.size());
        spread(low, s.low, s.shift, out);
        spread(high, s.high, s.shift, out);
        return out;
    };
    std::vector<double> a = real(pyramid.approx);
    std::vector<double> b = imaginary(pyramid.approx);
    for (std::size_t level = pyramid.details.size(); level-- > 0;) {
        const auto [stage_a, stage_b] = stages(bank, level);
        a = finer(a, real(pyramid.details[level]), stage_a);
        b = finer(b, imaginary(pyramid.details[level]), stage_b);
    }
    std::ranges::transform(a, b, a.begin(), std::plus{});
    return all_finite(a) ? Result<std::vector<double>>{std::move(a)} : make_error<std::vector<double>>(MathError::overflow);
}

auto dual_tree_decompose_2d(const RealMatrix& x, const DualTreeBank& bank, std::size_t levels) -> Result<OrientedPyramid> {
    if (!valid(bank) || !good_levels(x.rows(), levels) || !good_levels(x.cols(), levels) || !x.finite()) {
        return make_error<OrientedPyramid>(MathError::domain_error);
    }
    FourTrees state{x, x, x, x};
    OrientedPyramid out;
    bool finite = true;
    for (std::size_t level = 0; level < levels; ++level) {
        const std::array<std::pair<Stage, Stage>, 4> both = stages_2d(bank, level);
        std::array<FourTrees, 3> bands;  // the order of OrientedPyramid::details
        for (std::size_t tree = 0; tree < state.size(); ++tree) {
            const auto& [down, along] = both[tree];
            // Transposed, so that the columns are rows.
            const RealMatrix low = rows_filtered(state[tree], along.low, along.shift).transposed();
            const RealMatrix high = rows_filtered(state[tree], along.high, along.shift).transposed();
            bands[0][tree] = rows_filtered(high, down.low, down.shift).transposed();
            bands[1][tree] = rows_filtered(low, down.high, down.shift).transposed();
            bands[2][tree] = rows_filtered(high, down.high, down.shift).transposed();
            state[tree] = rows_filtered(low, down.low, down.shift).transposed();
        }
        out.details.push_back(std::ranges::to<std::vector>(bands | std::views::transform(combined) | std::views::join));
        finite = finite && std::ranges::all_of(out.details.back(), &DenseMatrix::finite);
    }
    out.approx = combined(state);
    return finite && std::ranges::all_of(out.approx, &DenseMatrix::finite) ? Result<OrientedPyramid>{std::move(out)} : make_error<OrientedPyramid>(MathError::overflow);
}

auto dual_tree_reconstruct_2d(const OrientedPyramid& pyramid, const DualTreeBank& bank) -> Result<RealMatrix> {
    if (!valid(bank) || !well_formed(pyramid)) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    FourTrees state = separated(pyramid.approx.front(), pyramid.approx.back());
    for (std::size_t level = pyramid.details.size(); level-- > 0;) {
        const std::array<std::pair<Stage, Stage>, 4> both = stages_2d(bank, level);
        const std::vector<DenseMatrix>& bands = pyramid.details[level];
        const FourTrees low_high = separated(bands[0], bands[1]);
        const FourTrees high_low = separated(bands[2], bands[3]);
        const FourTrees high_high = separated(bands[4], bands[5]);
        for (std::size_t tree = 0; tree < state.size(); ++tree) {
            const auto& [down, along] = both[tree];
            const RealMatrix low = rows_spread(state[tree].transposed(), high_low[tree].transposed(), down).transposed();
            const RealMatrix high = rows_spread(low_high[tree].transposed(), high_high[tree].transposed(), down).transposed();
            state[tree] = rows_spread(low, high, along);
        }
    }
    const RealMatrix sum = state[0].plus(state[1]).plus(state[2]).plus(state[3]);
    return sum.finite() ? Result<RealMatrix>{sum} : make_error<RealMatrix>(MathError::overflow);
}

}  // namespace nimblecas::dual_tree
