// The banks, the change between samples and coefficients, and the transform.
// @author Olumuyiwa Oluwasanmi

module nimblecas.multiwavelets;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.railway;
import nimblecas.wide_dense;
import nimblecas.widefloat;

namespace nimblecas::multiwavelets {
namespace {

constexpr std::size_t kMostSize = 32;
constexpr std::size_t kMostTaps = 64;
constexpr std::size_t kMostLevels = 32;
constexpr std::size_t kMostMoments = 64;
constexpr double kTolerance = 1e-9;   // of given filters, which are rounded
constexpr double kExact = 0x1p-400;  // of filters computed here

using Filter = std::vector<RealMatrix>;
using WideFilter = std::vector<WideRows>;

// --- Moments --------------------------------------------------------------------------------

auto times_vector(const WideRows& a, const WideRow& x) -> WideRow {
    return std::ranges::to<WideRow>(a | std::views::transform([&x](const WideRow& row) { return wide_dot(row, x); }));
}
auto add_rows(WideRows& target, const WideReal& factor, const WideRows& source) -> void {
    for (std::size_t i = 0; i < target.size(); ++i) {
        wide_accumulate(target[i], factor, source[i]);
    }
}
auto length_of(const WideRow& v) -> WideReal { return wide_sqrt(wide_dot(v, v)); }
// sum_k k^s f_k / sqrt(2), and the same sum of the norms of the matrices, against which a result counts as 0.
struct PowerSum {
    WideRows matrix;
    WideReal size;
};
auto power_sum(const WideFilter& f, std::int64_t s) -> PowerSum {
    const std::size_t r = f.front().size();
    PowerSum out{.matrix = wide_zeros(r, r), .size = {}};
    for (std::int64_t k = 0; const WideRows& matrix : f) {
        WideReal power = WideReal{1.0} / wide_sqrt(WideReal{2.0});
        for (std::int64_t i = 0; i < s; ++i) {
            power *= WideReal{static_cast<double>(k)};
        }
        add_rows(out.matrix, power, matrix);
        WideRow entries;
        std::ranges::for_each(matrix, [&entries](const WideRow& row) { entries.append_range(row); });
        out.size += power * length_of(entries);
        ++k;
    }
    return out;
}
// The vector v of length 1 with S v = v, its largest entry positive: the integrals of the scaling functions.
auto fixed_vector(const WideRows& s, const WideReal& tolerance) -> Result<WideRow> {
    WideRows shifted = s;
    add_rows(shifted, -(WideReal{1.0} + WideReal{1.0}.scaled(-200)), wide_identity(s.size()));
    WideRow start(s.size());
    std::ranges::generate(start, [i = 0] mutable { return WideReal::ratio(1, ++i); });
    return try_fold(std::views::iota(0, 3), std::move(start), [&shifted](const WideRow& v, int) {
               return wide_solve(shifted, wide_transpose({v})).transform([](const WideRows& x) {
                   WideRow next = wide_transpose(x).front();
                   const WideReal most = *std::ranges::max_element(next, {}, [](const WideReal& y) { return y.abs(); });
                   std::ranges::for_each(next, [&most](WideReal& y) { y /= most; });
                   const WideReal length = length_of(next);
                   std::ranges::for_each(next, [&length](WideReal& y) { y /= length; });
                   return next;
               });
           })
        .and_then([&s, &tolerance](const WideRow& v) {
            WideRow rest = times_vector(s, v);
            wide_accumulate(rest, -1.0, v);
            const bool fixed = std::ranges::all_of(rest, [&tolerance](const WideReal& x) { return x.abs() < tolerance; });
            return fixed ? Result<WideRow>{v} : make_error<WideRow>(MathError::domain_error);
        });
}

// The coefficients of x^j on the translate n are sum_i C(j, i) n^(j-i) m_i, with m_i the integral of x^i phi(x). With
// the sums S_s = sum_k k^s low_k / sqrt(2) the scaling equation gives 2^j m_j = sum_i C(j, i) S_(j-i) m_i.
struct Moments {
    WideRows vectors;  // m_0, m_1, ...
    std::size_t vanishing{};
    std::vector<PowerSum> low;  // the sums S_s
    std::vector<PowerSum> high;
    bool open{true};  // all details of lower powers were 0
};
// sum_(i < count) C(j, i) S_(j-i) m_i, and a bound of its terms.
auto combined(const std::vector<PowerSum>& sums, const WideRows& vectors, std::size_t j, std::size_t count) -> std::pair<WideRow, WideReal> {
    WideRow total(vectors.front().size());
    WideReal size;
    WideReal binomial = 1.0;
    for (std::size_t i = 0; i < count; ++i) {
        const std::size_t rest = j - i;
        wide_accumulate(total, binomial, times_vector(sums[rest].matrix, vectors[i]));
        size += binomial * sums[rest].size * length_of(vectors[i]);
        binomial = binomial * WideReal{static_cast<double>(rest)} / WideReal{static_cast<double>(i + 1)};
    }
    return {std::move(total), size};
}
// The moments of the powers below r, and further ones as long as the details of the powers are 0.
auto moments_of(const WideFilter& low, const WideFilter& high, const WideReal& tolerance) -> Result<Moments> {
    const std::size_t r = low.front().size();
    return try_while(Moments{}, [r](const Moments& m) { return m.vectors.size() < r || (m.open && m.vectors.size() < kMostMoments); },
                     [&](Moments m) {
                         const std::size_t j = m.vectors.size();
                         m.low.push_back(power_sum(low, static_cast<std::int64_t>(j)));
                         m.high.push_back(power_sum(high, static_cast<std::int64_t>(j)));
                         const auto next = [&]() -> Result<WideRow> {
                             if (j == 0) {
                                 return fixed_vector(m.low.front().matrix, tolerance);
                             }
                             WideRows left = m.low.front().matrix;
                             add_rows(left, -WideReal{1.0}.scaled(static_cast<std::int64_t>(j)), wide_identity(r));
                             return wide_solve(std::move(left), wide_transpose({combined(m.low, m.vectors, j, j).first})).transform([](const WideRows& x) {
                                 WideRow out = wide_transpose(x).front();
                                 std::ranges::for_each(out, [](WideReal& y) { y = -y; });
                                 return out;
                             });
                         };
                         return next().transform([&](WideRow vector) {
                             m.vectors.push_back(std::move(vector));
                             const auto [detail, size] = combined(m.high, m.vectors, j, j + 1);
                             m.open = m.open && length_of(detail) <= size * tolerance;
                             m.vanishing += m.open ? 1 : 0;
                             return std::move(m);
                         });
                     })
        .and_then([](Moments m) { return m.vanishing > 0 ? Result<Moments>{std::move(m)} : make_error<Moments>(MathError::domain_error); });
}

// --- The banks -------------------------------------------------------------------------------

auto rounded_filter(const WideFilter& f) -> Result<Filter> {
    return try_transform(f, [](const WideRows& m) { return wide_rounded(m); });
}
auto completed(const WideFilter& low, const WideFilter& high, double tolerance) -> Result<MultiwaveletBank> {
    const std::size_t r = low.front().size();
    return moments_of(low, high, tolerance).and_then([&](Moments m) {
        const std::size_t vanishing = m.vanishing;
        m.vectors.resize(r);
        // from_samples takes the samples ((i + 1/2) / r)^j to m_j, for all j < r.
        WideRows powers;
        for (std::size_t j = 0; j < r; ++j) {
            WideRow row(r);
            for (std::size_t i = 0; WideReal& x : row) {
                const WideReal place = WideReal::ratio(static_cast<std::int64_t>(2 * i + 1), static_cast<std::int64_t>(2 * r));
                x = j == 0 ? WideReal{1.0} : powers.back()[i] * place;
                ++i;
            }
            powers.push_back(std::move(row));
        }
        return wide_solve(std::move(powers), std::move(m.vectors)).transform(wide_transpose).and_then([&](const WideRows& from) {
            return zip_results(rounded_filter(low), rounded_filter(high), wide_rounded(from), wide_solve(from, wide_identity(r)).and_then([](const WideRows& to) { return wide_rounded(to); }))
                .transform(unpacked([&](Filter l, Filter h, RealMatrix from_samples, RealMatrix to_samples) {
                    return MultiwaveletBank{.multiplicity = r, .moments = vanishing, .low = std::move(l), .high = std::move(h), .from_samples = std::move(from_samples), .to_samples = std::move(to_samples)};
                }));
        });
    });
}

auto well_shaped(const Filter& f, std::size_t taps, std::size_t r) -> bool {
    return f.size() == taps && std::ranges::all_of(f, [r](const RealMatrix& m) { return m.rows() == r && m.cols() == r && m.finite(); });
}
// sum_k a_k b_(k+2m)^T = [m = 0] unit, for all m.
auto orthonormal(const Filter& a, const Filter& b, double unit) -> bool {
    const std::size_t r = a.front().rows();
    for (std::size_t shift = 0; shift < a.size(); shift += 2) {
        RealMatrix sum = RealMatrix::identity(r).scaled(shift == 0 ? -unit : 0.0);
        for (std::size_t k = 0; const RealMatrix& later : b | std::views::drop(shift)) {
            sum = sum.plus(a[k++].times(later.transposed()));
        }
        if (!(sum.frobenius() <= kTolerance)) {
            return false;
        }
    }
    return true;
}

// p + q sqrt(2), with fractions of the denominator 20.
struct Surd {
    std::int64_t plain{};
    std::int64_t root{};
};
auto surd_filter(const std::vector<std::array<Surd, 4>>& matrices) -> WideFilter {
    const WideReal root = wide_sqrt(WideReal{2.0});
    const auto number = [&root](const Surd& s) { return WideReal::ratio(s.plain, 20) + WideReal::ratio(s.root, 20) * root; };
    return std::ranges::to<WideFilter>(matrices | std::views::transform([&number](const std::array<Surd, 4>& m) {
                                           const auto& [a, b, c, d] = m;
                                           return WideRows{{number(a), number(b)}, {number(c), number(d)}};
                                       }));
}

auto valid(const MultiwaveletBank& bank) -> bool {
    const std::size_t r = bank.multiplicity;
    const std::size_t taps = bank.low.size();
    return r >= 1 && r <= kMostSize && taps >= 1 && taps <= kMostTaps && well_shaped(bank.low, taps, r) && well_shaped(bank.high, taps, r) &&
           well_shaped({bank.from_samples, bank.to_samples}, 2, r);
}
auto finite_or_overflow(RealMatrix m) -> Result<RealMatrix> { return m.finite() ? Result<RealMatrix>{std::move(m)} : make_error<RealMatrix>(MathError::overflow); }

// Row n of the result is the sum of f[k] x[2n + k], with the rows of x periodic.
auto analysed(const RealMatrix& x, const Filter& f) -> RealMatrix {
    RealMatrix out(x.rows() / 2, x.cols());
    for (std::size_t n = 0; n < out.rows(); ++n) {
        const auto target = out.row(n);
        for (std::size_t place = 2 * n; const RealMatrix& matrix : f) {
            const auto source = x.row(place);
            for (std::size_t a = 0; double& sum : target) {
                const auto row = matrix.row(a++);
                sum += std::transform_reduce(row.begin(), row.end(), source.begin(), 0.0);
            }
            place = place + 1 < x.rows() ? place + 1 : 0;
        }
    }
    return out;
}
// Adds the transpose of analysed.
auto synthesise(const RealMatrix& c, const Filter& f, RealMatrix& x) -> void {
    for (std::size_t n = 0; n < c.rows(); ++n) {
        for (std::size_t place = 2 * n; const RealMatrix& matrix : f) {
            const auto target = x.row(place);
            for (std::size_t a = 0; const double factor : c.row(n)) {
                std::ranges::transform(target, matrix.row(a++), target.begin(), [factor](double sum, double tap) { return sum + factor * tap; });
            }
            place = place + 1 < x.rows() ? place + 1 : 0;
        }
    }
}

}  // namespace

auto multiwavelet_bank(const std::vector<RealMatrix>& low, const std::vector<RealMatrix>& high) -> Result<MultiwaveletBank> {
    const std::size_t r = low.empty() ? 0 : low.front().rows();
    const bool shaped = r >= 1 && r <= kMostSize && low.size() <= kMostTaps && well_shaped(low, low.size(), r) && well_shaped(high, low.size(), r);
    if (!shaped || !orthonormal(low, low, 1.0) || !orthonormal(high, high, 1.0) || !orthonormal(low, high, 0.0) || !orthonormal(high, low, 0.0)) {
        return make_error<MultiwaveletBank>(MathError::domain_error);
    }
    const auto wide = [r](const Filter& f) {
        return std::ranges::to<WideFilter>(f | std::views::transform([r](const RealMatrix& m) {
                                               WideRows rows;
                                               for (std::size_t i = 0; i < r; ++i) {
                                                   rows.emplace_back(m.row(i).begin(), m.row(i).end());
                                               }
                                               return rows;
                                           }));
    };
    return completed(wide(low), wide(high), kTolerance);
}

auto geronimo_hardin_massopust() -> Result<MultiwaveletBank> {
    const WideFilter low = surd_filter({{{{0, 6}, {16, 0}, {-1, 0}, {0, -3}}}, {{{0, 6}, {}, {9, 0}, {0, 10}}}, {{{}, {}, {9, 0}, {0, -3}}}, {{{}, {}, {-1, 0}, {}}}});
    const WideFilter high = surd_filter({{{{-1, 0}, {0, -3}, {0, 1}, {6, 0}}}, {{{9, 0}, {0, -10}, {0, -9}, {}}}, {{{9, 0}, {0, -3}, {0, 9}, {-6, 0}}}, {{{-1, 0}, {}, {0, -1}, {}}}});
    return completed(low, high, kExact);
}

auto chui_lian() -> Result<MultiwaveletBank> {
    const WideReal c = wide_sqrt(WideReal{2.0}).scaled(-2);  // 1 / (2 sqrt 2)
    const WideReal h = c.scaled(-1);
    const WideReal q = wide_sqrt(WideReal{7.0}) * h;
    const WideReal zero;
    return completed({{{c, -c}, {q, -q}}, {{c.scaled(1), zero}, {zero, c}}, {{c, c}, {-q, -q}}}, {{{-c, c}, {-h, h}}, {{c.scaled(1), zero}, {zero, q.scaled(1)}}, {{-c, -c}, {h, h}}}, kExact);
}

auto legendre_multiwavelets(std::size_t order) -> Result<MultiwaveletBank> {
    if (order < 1 || order > 20) {
        return make_error<MultiwaveletBank>(MathError::domain_error);
    }
    // The coefficients of (2x - 1)^i, i < 2r, for the 2r Legendre functions on the two halves of [0, 1]. Orthonormalized
    // in this order the first r are the scaling functions, the others the wavelets.
    const auto rule = wide_gauss_legendre(2 * order);
    WideRows rows = wide_zeros(2 * order, 2 * order);
    for (std::size_t node = 0; const WideReal& u : rule->nodes) {
        // sqrt(2j + 1) P_j(u), and the point in [-1, 1] on the left and on the right half.
        WideRow legendre{1.0, u};
        for (std::int64_t j = 1; std::cmp_less(legendre.size(), order); ++j) {
            const WideReal before = *std::next(legendre.rbegin());
            legendre.push_back((WideReal{static_cast<double>(2 * j + 1)} * u * legendre.back() - WideReal{static_cast<double>(j)} * before) / WideReal{static_cast<double>(j + 1)});
        }
        legendre.resize(order);
        const WideReal weight = rule->weights[node++].scaled(-1) / wide_sqrt(WideReal{2.0});
        for (std::size_t j = 0; WideReal& x : legendre) {
            x *= weight * wide_sqrt(WideReal{static_cast<double>(2 * j++ + 1)});
        }
        const WideReal right = (u + WideReal{1.0}).scaled(-1);
        const WideReal left = right - WideReal{1.0};
        WideReal power_left = 1.0;
        WideReal power_right = 1.0;
        for (WideRow& row : rows) {
            wide_accumulate(std::span{row}.first(order), power_left, legendre);
            wide_accumulate(std::span{row}.last(order), power_right, legendre);
            power_left *= left;
            power_right *= right;
        }
    }
    for (std::size_t i = 0; i < rows.size(); ++i) {
        for (int pass = 0; pass < 2; ++pass) {
            std::ranges::for_each(rows | std::views::take(i), [&target = rows[i]](const WideRow& before) { wide_accumulate(target, -wide_dot(target, before), before); });
        }
        const WideReal length = length_of(rows[i]);
        std::ranges::for_each(rows[i], [&length](WideReal& x) { x /= length; });
    }
    const auto part = [&](std::size_t first_row, std::size_t first_col) {
        return std::ranges::to<WideRows>(rows | std::views::drop(first_row) | std::views::take(order) | std::views::transform([&](const WideRow& row) { return std::ranges::to<WideRow>(row | std::views::drop(first_col) | std::views::take(order)); }));
    };
    return completed({part(0, 0), part(0, order)}, {part(order, 0), part(order, order)}, kExact);
}

auto multiwavelet_coefficients(std::span<const double> samples, const MultiwaveletBank& bank) -> Result<RealMatrix> {
    if (!valid(bank) || samples.empty() || samples.size() % bank.multiplicity != 0) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    return RealMatrix::from_entries(samples.size() / bank.multiplicity, bank.multiplicity, std::vector<double>(samples.begin(), samples.end())).and_then([&bank](const RealMatrix& m) {
        return finite_or_overflow(m.times(bank.from_samples.transposed()));
    });
}
auto multiwavelet_samples(const RealMatrix& coefficients, const MultiwaveletBank& bank) -> Result<std::vector<double>> {
    if (!valid(bank) || coefficients.rows() == 0 || coefficients.cols() != bank.multiplicity || !coefficients.finite()) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    return finite_or_overflow(coefficients.times(bank.to_samples.transposed())).transform([](const RealMatrix& m) { return std::vector<double>(m.entries().begin(), m.entries().end()); });
}

auto multiwavelet_decompose(const RealMatrix& coefficients, const MultiwaveletBank& bank, std::size_t levels) -> Result<MultiPyramid> {
    const std::size_t n = coefficients.rows();
    if (!valid(bank) || levels < 1 || levels > kMostLevels || n == 0 || n % (std::size_t{1} << levels) != 0 || coefficients.cols() != bank.multiplicity || !coefficients.finite()) {
        return make_error<MultiPyramid>(MathError::domain_error);
    }
    return try_fold(std::views::iota(std::size_t{0}, levels), MultiPyramid{.details = {}, .approx = coefficients}, [&bank](MultiPyramid p, std::size_t) {
        return zip_results(finite_or_overflow(analysed(p.approx, bank.high)), finite_or_overflow(analysed(p.approx, bank.low))).transform(unpacked([&p](RealMatrix detail, RealMatrix approx) {
            p.details.push_back(std::move(detail));
            p.approx = std::move(approx);
            return std::move(p);
        }));
    });
}

auto multiwavelet_reconstruct(const MultiPyramid& pyramid, const MultiwaveletBank& bank) -> Result<RealMatrix> {
    std::size_t rows = pyramid.approx.rows();
    const auto fits = [&](const RealMatrix& m) { return m.rows() == rows && m.cols() == bank.multiplicity && m.finite(); };
    bool good = valid(bank) && rows > 0 && !pyramid.details.empty() && pyramid.details.size() <= kMostLevels && fits(pyramid.approx);
    for (const RealMatrix& detail : pyramid.details | std::views::reverse) {
        good = good && fits(detail);
        rows *= 2;
    }
    if (!good) {
        return make_error<RealMatrix>(MathError::domain_error);
    }
    RealMatrix x = pyramid.approx;
    for (const RealMatrix& detail : pyramid.details | std::views::reverse) {
        RealMatrix finer(2 * x.rows(), x.cols());
        synthesise(x, bank.low, finer);
        synthesise(detail, bank.high, finer);
        x = std::move(finer);
    }
    return finite_or_overflow(std::move(x));
}

}  // namespace nimblecas::multiwavelets
