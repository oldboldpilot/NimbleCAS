// The edge filters from the refinement of cut polynomials, and the transform.
// @author Olumuyiwa Oluwasanmi

module nimblecas.interval_wavelets;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.railway;
import nimblecas.wavelet_design;
import nimblecas.wavelets.filters;
import nimblecas.wide_dense;
import nimblecas.widefloat;

namespace nimblecas::interval_wavelets {
namespace {

// --- The interior filter --------------------------------------------------------------------

// One Newton step for the 2N taps from sum h_i h_(i+2s) = [s = 0] and sum (-1)^i i^m h_i = 0, s, m < N.
auto correction(const WideRow& h) -> Result<WideRow> {
    const std::size_t taps = h.size();
    const std::size_t moments = taps / 2;
    WideRows jacobian;
    WideRows residual;
    for (std::size_t s = 0; s < moments; ++s) {
        // h_(i+2s) and h_(i-2s), 0 outside.
        WideRow later(h.begin() + static_cast<std::ptrdiff_t>(2 * s), h.end());
        later.resize(taps);
        WideRow both(2 * s);
        both.append_range(h | std::views::take(taps - 2 * s));
        wide_accumulate(both, 1.0, later);
        jacobian.push_back(std::move(both));
        residual.push_back({WideReal{s == 0 ? 1.0 : 0.0} - wide_dot(h, later)});
    }
    WideRow weights(taps, WideReal{1.0});
    for (std::size_t i = 1; i < taps; i += 2) {
        weights[i] = -1.0;
    }
    for (std::size_t m = 0; m < moments; ++m) {
        jacobian.push_back(weights);
        residual.push_back({-wide_dot(weights, h)});
        for (std::size_t i = 0; i < taps; ++i) {
            weights[i] *= WideReal{static_cast<double>(i)};
        }
    }
    return wide_solve(std::move(jacobian), std::move(residual)).transform([](const WideRows& x) { return wide_transpose(x).front(); });
}
constexpr std::int64_t kFilterBits = 440;
constexpr double kLargestChange = 1e-8;  // of a tap: rounded taps, not another filter
auto largest(const WideRow& v) -> WideReal {
    return std::ranges::fold_left(v, WideReal{}, [](const WideReal& most, const WideReal& x) { return x.abs() <= most ? most : x.abs(); });
}
struct Polished {
    WideRow h;
    WideRow moved;  // from the taps that were given
    int steps{};
    bool settled{};
};
auto exact_filter(std::span<const double> low_pass) -> Result<WideRow> {
    return try_while(Polished{.h = WideRow(low_pass.begin(), low_pass.end()), .moved = WideRow(low_pass.size())},
                     [](const Polished& p) { return !p.settled && p.steps < 10; },
                     [](Polished p) {
                         return correction(p.h).transform([&p](const WideRow& by) {
                             wide_accumulate(p.h, 1.0, by);
                             wide_accumulate(p.moved, 1.0, by);
                             p.settled = largest(by).exponent() < -kFilterBits;
                             ++p.steps;
                             return std::move(p);
                         });
                     })
        .and_then([](Polished p) {
            // The equations hold for -h too.
            const bool same = p.settled && largest(p.moved) <= WideReal{kLargestChange} && std::reduce(p.h.begin(), p.h.end(), WideReal{}) > WideReal{};
            return same ? Result<WideRow>{std::move(p.h)} : make_error<WideRow>(MathError::domain_error);
        });
}

// --- The edge filters -----------------------------------------------------------------------

// n (n-1) ... (n-r+1) / r!, 0 for r > n.
auto choose(std::int64_t n, std::int64_t r) -> WideReal {
    std::int64_t out = r <= n ? 1 : 0;
    for (std::int64_t i = 1; i <= r && out != 0; ++i) {
        out = out * (n - r + i) / i;
    }
    return static_cast<double>(out);
}

struct WideEdge {
    WideRows low;
    WideRows from_samples;
    WideRows to_samples;
};
// The solution of G = Q G Q^T + A A^T, for a Q with the spectral radius 2^(-1/2): 2^11 terms of the sum of
// Q^i A A^T Q^Ti leave out less than 2^-512.
auto gram_matrix(const WideRows& q, const WideRows& a) -> WideRows {
    WideRows gram = wide_product(a, wide_transpose(a));
    WideRows power = q;
    for (int doubling = 0; doubling < 11; ++doubling) {
        const WideRows more = wide_product(wide_product(power, gram), wide_transpose(power));
        for (std::size_t i = 0; i < gram.size(); ++i) {
            wide_accumulate(gram[i], 1.0, more[i]);
        }
        power = wide_product(power, power);
    }
    return gram;
}
// Let phi_m(x) = phi(x - m) with support [m - N + 1, m + N]. The functions e_k = sum over m <= k of C(N-1-m, N-1-k) phi_m,
// cut at 0, span the polynomials of degree < N at the edge, and e_k ends at N + k. At half the scale they are
// e_k = sum q_kj phi_j over j, with q_kj = sum C(N-1-m, N-1-k) h_(j-2m). For j < N that is a combination of the e_i
// again, so e = Q e(2x) + A phi(2x) with N x N and N x (2N-1) matrices, and the Gram matrix is G = Q G Q^T + A A^T.
auto edge_filters(const WideRow& h) -> Result<WideEdge> {
    const auto n = static_cast<std::int64_t>(h.size() / 2);
    const auto size = static_cast<std::size_t>(n);
    const auto weight = [n](std::int64_t m, std::int64_t k) { return m <= k ? choose(n - 1 - m, n - 1 - k) : WideReal{}; };
    WideRows values = wide_zeros(size, size);  // weight(j, i) for j, i < N
    WideRows near = wide_zeros(size, size);
    WideRows far = wide_zeros(size, 2 * size - 1);
    for (std::size_t k = 0; k < size; ++k) {
        const auto refined = [&, k = static_cast<std::int64_t>(k)](std::size_t j) {
            WideReal sum;
            // h_l is the tap l + N - 1, l = -N+1 .. N, and 2m = j - l.
            for (std::int64_t twice = static_cast<std::int64_t>(j) + n - 1; const WideReal& x : h) {
                if (twice % 2 == 0) {
                    sum += weight(twice / 2, k) * x;
                }
                --twice;
            }
            return sum;
        };
        for (std::size_t j = 0; j < size; ++j) {
            near[k][j] = refined(j);
            values[j][k] = weight(static_cast<std::int64_t>(j), static_cast<std::int64_t>(k));
        }
        for (std::size_t j = 0; j < far[k].size(); ++j) {
            far[k][j] = refined(size + j);
        }
    }
    return zip_results(wide_solve(values, wide_transpose(near)), wide_solve(values, wide_identity(size)))
        .and_then(unpacked([&](const WideRows& q_transposed, const WideRows& to_powers) {
            const WideRows q = wide_transpose(q_transposed);
            return wide_cholesky(gram_matrix(q, far)).and_then([&](const WideRows& lower) {
                // e = L o with orthonormal o; o_k ends where e_k does. Samples p(j) = sum of a_i weight(j, i) belong to
                // the function sum of a_i e_i.
                const WideRows from_samples = wide_product(wide_transpose(lower), to_powers);
                return zip_results(wide_solve(lower, wide_product(q, lower)), wide_solve(lower, far), wide_solve(from_samples, wide_identity(size)))
                    .transform(unpacked([&](WideRows low, const WideRows& outer, WideRows to_samples) {
                        for (std::size_t k = 0; k < size; ++k) {
                            low[k].append_range(outer[k]);
                        }
                        return WideEdge{.low = std::move(low), .from_samples = from_samples, .to_samples = std::move(to_samples)};
                    }));
            });
        }));
}
// Row k of a table of edge filters ends at N + 2k, by the supports; what stands behind is rounding.
auto cut_rows(WideRows& rows) -> void {
    for (std::size_t end = rows.size() + 1; WideRow& row : rows) {
        std::ranges::fill(row | std::views::drop(end), WideReal{});
        end += 2;
    }
}
// The edge wavelets: the coefficients 0 .. N belong to no interior function, so their parts orthogonal to the edge
// scaling functions span the edge wavelets. Elimination from the far end leaves row k the entries 0 .. N + 2k; its last
// entry has the sign of `outermost`.
auto edge_wavelets(const WideRows& low, const WideReal& outermost) -> WideRows {
    const std::size_t n = low.size();
    WideRows rest = wide_zeros(n + 1, 3 * n - 1);
    for (std::size_t j = 0; j <= n; ++j) {
        rest[j][j] = 1.0;
        std::ranges::for_each(low, [&](const WideRow& row) { wide_accumulate(rest[j], -row[j], row); });
    }
    WideRows out;
    for (std::size_t k = n; k-- > 0;) {
        const std::size_t last = n + 2 * k;
        const auto best = std::ranges::max_element(rest, {}, [last](const WideRow& row) { return row[last].abs(); });
        const WideRow chosen = std::move(*best);
        rest.erase(best);
        for (WideRow& row : rest) {
            wide_accumulate(row, -(row[last] / chosen[last]), chosen);
        }
        out.push_back(chosen);
    }
    std::ranges::reverse(out);
    for (std::size_t k = 0, last = n; k < n; ++k, last += 2) {
        for (std::size_t i = 0; i < k; ++i) {
            wide_accumulate(out[k], -wide_dot(out[k], out[i]), out[i]);
        }
        const WideReal length = wide_sqrt(wide_dot(out[k], out[k]));
        const bool flip = out[k][last].negative() != outermost.negative();
        std::ranges::for_each(out[k], [divisor = flip ? -length : length](WideReal& x) { x /= divisor; });
    }
    cut_rows(out);
    return out;
}
auto edge(const WideRow& h, const WideReal& outermost) -> Result<EdgeFilters> {
    return edge_filters(h).and_then([&outermost](WideEdge wide) {
        cut_rows(wide.low);
        return zip_results(wide_rounded(wide.low), wide_rounded(edge_wavelets(wide.low, outermost)), wide_rounded(wide.from_samples), wide_rounded(wide.to_samples))
            .transform(unpacked([](RealMatrix low, RealMatrix high, RealMatrix from, RealMatrix to) {
                return EdgeFilters{.low = std::move(low), .high = std::move(high), .from_samples = std::move(from), .to_samples = std::move(to)};
            }));
    });
}

// --- The transform ----------------------------------------------------------------------------

auto all_finite(std::span<const double> v) -> bool {
    return std::ranges::all_of(v, [](double x) { return std::isfinite(x); });
}
auto finite_or_overflow(std::vector<double> v) -> Result<std::vector<double>> {
    return all_finite(v) ? Result<std::vector<double>>{std::move(v)} : make_error<std::vector<double>>(MathError::overflow);
}
auto valid(const IntervalBank& bank) -> bool {
    const std::size_t n = bank.moments;
    const auto fits = [n](const RealMatrix& a, std::size_t cols) { return a.rows() == n && a.cols() == cols && a.finite(); };
    const auto good = [&](const EdgeFilters& e) {
        return fits(e.low, 3 * n - 1) && fits(e.high, 3 * n - 1) && fits(e.from_samples, n) && fits(e.to_samples, n);
    };
    return n >= 1 && n <= kMaxMoments && bank.low.size() == 2 * n && bank.high.size() == 2 * n && all_finite(bank.low) && all_finite(bank.high) &&
           good(bank.left) && good(bank.right);
}

struct Band {
    std::span<const double> taps;
    const RealMatrix& left;
    const RealMatrix& right;
};
auto low_band(const IntervalBank& bank) -> Band { return {.taps = bank.low, .left = bank.left.low, .right = bank.right.low}; }
auto high_band(const IntervalBank& bank) -> Band { return {.taps = bank.high, .left = bank.left.high, .right = bank.right.high}; }

auto analysed(std::span<const double> x, const Band& band) -> std::vector<double> {
    const std::size_t n = band.left.rows();
    const std::size_t half = x.size() / 2;
    std::vector<double> out(half);
    const auto from_the_end = out | std::views::reverse;
    for (std::size_t k = 0; k < n; ++k) {
        const auto left = band.left.row(k);
        const auto right = band.right.row(k);
        out[k] = std::transform_reduce(left.begin(), left.end(), x.begin(), 0.0);
        from_the_end[k] = std::transform_reduce(right.begin(), right.end(), x.rbegin(), 0.0);
    }
    for (std::size_t k = n; k + n < half; ++k) {
        const auto part = x.subspan(2 * k + 1 - n, 2 * n);
        out[k] = std::transform_reduce(band.taps.begin(), band.taps.end(), part.begin(), 0.0);
    }
    return out;
}
// The transpose of analysed: adds what the coefficients of one band give.
auto synthesise(std::span<const double> coefficients, const Band& band, std::span<double> x) -> void {
    const std::size_t n = band.left.rows();
    const std::size_t half = coefficients.size();
    const auto from_the_end = coefficients | std::views::reverse;
    const auto add = [](auto target, std::span<const double> row, double factor) {
        std::ranges::transform(target, row, target.begin(), [factor](double sum, double tap) { return sum + factor * tap; });
    };
    for (std::size_t k = 0; k < n; ++k) {
        add(x.first(3 * n - 1), band.left.row(k), coefficients[k]);
        add(x.last(3 * n - 1) | std::views::reverse, band.right.row(k), from_the_end[k]);
    }
    for (std::size_t k = n; k + n < half; ++k) {
        add(x.subspan(2 * k + 1 - n, 2 * n), band.taps, coefficients[k]);
    }
}

// Replaces the first and the last N numbers, each counted from its end, by their products with the two matrices.
auto change_ends(std::vector<double> x, const RealMatrix& left, const RealMatrix& right) -> std::vector<double> {
    const std::size_t n = left.rows();
    const auto replace = [n](const RealMatrix& by, auto end) {
        const RealMatrix changed = by.times(RealMatrix(n, 1, std::ranges::to<std::vector<double>>(end)));
        std::ranges::copy(changed.entries(), end.begin());
    };
    replace(left, std::span{x}.first(n));
    replace(right, std::span{x}.last(n) | std::views::reverse);
    return x;
}
auto well_formed(const wavelet_design::Pyramid& p, std::size_t moments) -> bool {
    if (p.details.empty() || p.details.size() != p.lengths.size() || p.approx.size() < 2 * moments || !all_finite(p.approx)) {
        return false;
    }
    std::size_t length = p.approx.size();
    for (std::size_t level = p.details.size(); level-- > 0;) {
        if (p.details[level].size() != length || p.lengths[level] != 2 * length || !all_finite(p.details[level])) {
            return false;
        }
        length *= 2;
    }
    return true;
}

}  // namespace

auto interval_bank(std::span<const double> low_pass) -> Result<IntervalBank> {
    if (low_pass.size() % 2 != 0 || low_pass.empty() || !std::ranges::all_of(low_pass, [](double x) { return std::abs(x) <= 1.0; })) {
        return make_error<IntervalBank>(MathError::domain_error);
    }
    if (low_pass.size() > 2 * kMaxMoments) {
        return make_error<IntervalBank>(MathError::not_implemented);
    }
    return exact_filter(low_pass).and_then([](const WideRow& h) {
        const WideRow mirrored(h.rbegin(), h.rend());
        // The high-pass filter begins with the last tap of h and ends with minus the first one.
        return zip_results(wide_rounded(h), edge(h, -h.front()), edge(mirrored, h.back()))
            .transform(unpacked([](std::vector<double> low, EdgeFilters left, EdgeFilters right) {
                std::vector<double> high = wavelets::make_orthogonal(low).analysis_hi;
                return IntervalBank{.moments = high.size() / 2, .low = std::move(low), .high = std::move(high), .left = std::move(left), .right = std::move(right)};
            }));
    });
}

auto interval_levels(std::size_t n, std::size_t moments) -> std::size_t {
    std::size_t levels = 0;
    for (; moments >= 1 && moments <= kMaxMoments && n % 2 == 0 && n >= 4 * moments; n /= 2) {
        ++levels;
    }
    return levels;
}

auto interval_decompose(std::span<const double> x, const IntervalBank& bank, std::size_t levels, EndValues ends) -> Result<wavelet_design::Pyramid> {
    if (!valid(bank) || levels == 0 || levels > interval_levels(x.size(), bank.moments) || !all_finite(x)) {
        return make_error<wavelet_design::Pyramid>(MathError::domain_error);
    }
    std::vector<double> start(x.begin(), x.end());
    if (ends == EndValues::samples) {
        start = change_ends(std::move(start), bank.left.from_samples, bank.right.from_samples);
    }
    return try_fold(std::views::iota(std::size_t{0}, levels), wavelet_design::Pyramid{.details = {}, .approx = std::move(start), .lengths = {}},
                    [&bank](wavelet_design::Pyramid p, std::size_t) {
                        return zip_results(finite_or_overflow(analysed(p.approx, high_band(bank))), finite_or_overflow(analysed(p.approx, low_band(bank))))
                            .transform(unpacked([&p](std::vector<double> detail, std::vector<double> approx) {
                                p.lengths.push_back(p.approx.size());
                                p.details.push_back(std::move(detail));
                                p.approx = std::move(approx);
                                return std::move(p);
                            }));
                    });
}

auto interval_reconstruct(const wavelet_design::Pyramid& pyramid, const IntervalBank& bank, EndValues ends) -> Result<std::vector<double>> {
    if (!valid(bank) || !well_formed(pyramid, bank.moments)) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    std::vector<double> x = pyramid.approx;
    for (const std::vector<double>& detail : pyramid.details | std::views::reverse) {
        std::vector<double> finer(2 * x.size());
        synthesise(x, low_band(bank), finer);
        synthesise(detail, high_band(bank), finer);
        x = std::move(finer);
    }
    return finite_or_overflow(ends == EndValues::samples ? change_ends(std::move(x), bank.left.to_samples, bank.right.to_samples) : std::move(x));
}

}  // namespace nimblecas::interval_wavelets
