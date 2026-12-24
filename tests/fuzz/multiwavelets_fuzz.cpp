// Fuzz tests for nimblecas.multiwavelets.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.fuzz;
import nimblecas.multiwavelets;
import nimblecas.wavelets.filters;

using namespace nimblecas;
using namespace nimblecas::multiwavelets;

namespace {

using RV = std::vector<double>;
using fuzz::Verdict;

auto bank_of(std::int64_t choice) -> Result<MultiwaveletBank> {
    return choice == 0 ? geronimo_hardin_massopust() : choice == 1 ? chui_lian() : legendre_multiwavelets(static_cast<std::size_t>(choice) - 1);
}
auto drawn(fuzz::Source& source, std::size_t rows, std::size_t cols) -> RealMatrix {
    RealMatrix out(rows, cols);
    std::ranges::generate(out.entries(), [&source] { return 8.0 * source.unit() - 4.0; });
    return out;
}
auto near(const RealMatrix& a, const RealMatrix& b, double tolerance) -> bool { return a.rows() == b.rows() && a.cols() == b.cols() && a.minus(b).frobenius() <= tolerance; }
auto energy(const MultiPyramid& p) -> double {
    return std::ranges::fold_left(p.details, std::pow(p.approx.frobenius(), 2), [](double sum, const RealMatrix& d) { return sum + std::pow(d.frobenius(), 2); });
}

// The energy is kept, the inverse gives the coefficients back, and samples survive the way through all of them.
auto inverse(std::int64_t choice, std::int64_t cells, std::size_t levels, std::uint64_t seed) -> Verdict {
    fuzz::Source source(seed);
    return bank_of(choice)
        .and_then([&](const MultiwaveletBank& bank) {
            const RealMatrix x = drawn(source, static_cast<std::size_t>(cells) << levels, bank.multiplicity);
            const RV samples(x.entries().begin(), x.entries().end());
            const double condition = bank.from_samples.frobenius() * bank.to_samples.frobenius();
            return multiwavelet_decompose(x, bank, levels).and_then([&, levels](const MultiPyramid& p) {
                return multiwavelet_reconstruct(p, bank).and_then([&](const RealMatrix& back) {
                    return multiwavelet_coefficients(samples, bank).and_then([&](const RealMatrix& c) { return multiwavelet_samples(c, bank); }).transform([&](const RV& same) -> Verdict {
                        const double size = 1e-13 * x.frobenius();
                        if (std::abs(energy(p) - std::pow(x.frobenius(), 2)) > size * x.frobenius() || !near(back, x, size) || p.details.size() != levels) {
                            return "the energy or the coefficients are lost";
                        }
                        return near(RealMatrix(x.rows(), x.cols(), same), x, size * condition) ? fuzz::pass() : Verdict{"the samples are lost"};
                    });
                });
            });
        })
        .value_or("refused");
}

// Other orthonormal bases of the same spaces: low -> U low U^T, high -> V high U^T with rotations U and V of two of the
// functions. The approximation turns with U, the details with V, and the number of moments stays.
auto turned(std::int64_t choice, double angle, double other, std::uint64_t seed) -> Verdict {
    fuzz::Source source(seed);
    return bank_of(choice)
        .and_then([&](const MultiwaveletBank& bank) {
            const std::size_t r = bank.multiplicity;
            const auto rotation = [r](double by) {
                RealMatrix out = RealMatrix::identity(r);
                if (r > 1) {
                    out(0, 0) = out(r - 1, r - 1) = std::cos(by);
                    out(0, r - 1) = std::sin(by);
                    out(r - 1, 0) = -std::sin(by);
                }
                return out;
            };
            const RealMatrix u = rotation(angle);
            const RealMatrix v = rotation(other);
            const auto change = [&u](const std::vector<RealMatrix>& f, const RealMatrix& by) {
                return std::ranges::to<std::vector>(f | std::views::transform([&](const RealMatrix& m) { return by.times(m).times(u.transposed()); }));
            };
            const RealMatrix x = drawn(source, 8, r);
            return multiwavelet_bank(change(bank.low, u), change(bank.high, v)).and_then([&](const MultiwaveletBank& b) {
                return multiwavelet_decompose(x.times(u.transposed()), b, 1).and_then([&](const MultiPyramid& q) {
                    return multiwavelet_decompose(x, bank, 1).transform([&](const MultiPyramid& p) -> Verdict {
                        const double size = 1e-13 * x.frobenius();
                        const bool same = near(q.approx, p.approx.times(u.transposed()), size) && near(q.details.front(), p.details.front().times(v.transposed()), size);
                        return same && b.moments == bank.moments ? fuzz::pass() : Verdict{std::format("another transform, {} moments", b.moments)};
                    });
                });
            });
        })
        .value_or("refused");
}

// One scaling function: an ordinary wavelet, whose high-pass filter is that of the low-pass filter with signs.
auto single(std::int64_t order, std::uint64_t seed) -> Verdict {
    fuzz::Source source(seed);
    const auto matrices = [](const RV& taps) { return std::ranges::to<std::vector>(taps | std::views::transform([](double x) { return RealMatrix(1, 1, {x}); })); };
    return wavelets::daubechies(static_cast<int>(order))
        .and_then([&](const wavelets::FilterBank& f) {
            return multiwavelet_bank(matrices(f.analysis_lo), matrices(f.analysis_hi)).transform([&](const MultiwaveletBank& b) -> Verdict {
                const bool good = b.moments == static_cast<std::size_t>(order) && b.multiplicity == 1 && std::abs(b.from_samples(0, 0) - 1.0) < 1e-9;
                return good ? fuzz::pass() : Verdict{std::format("{} moments", b.moments)};
            });
        })
        .value_or("refused");
}

auto any_arguments(std::uint64_t seed, std::size_t rows, std::size_t cols, std::size_t taps, std::size_t levels, const RV& samples) -> Verdict {
    fuzz::Source source(seed);
    std::vector<RealMatrix> low;
    std::vector<RealMatrix> high;
    for (std::size_t k = 0; k < taps; ++k) {
        low.push_back(drawn(source, rows, cols));
        high.push_back(drawn(source, cols, rows));
    }
    if (multiwavelet_bank(low, high)) {
        return "a bank of any numbers";
    }
    MultiwaveletBank bank{.multiplicity = rows, .moments = 1, .low = low, .high = high, .from_samples = drawn(source, rows, rows), .to_samples = drawn(source, rows, cols)};
    const RealMatrix x = drawn(source, 2 * taps, cols);
    const auto p = multiwavelet_decompose(x, bank, levels);
    const auto c = multiwavelet_coefficients(samples, bank);
    std::ignore = multiwavelet_samples(x, bank);
    std::ignore = multiwavelet_reconstruct({.details = std::vector<RealMatrix>(levels, x), .approx = x}, bank);
    if ((p && (rows != cols || p->details.size() != levels)) || (c && c->rows() * rows != samples.size())) {
        return "a transform that does not exist";
    }
    return legendre_multiwavelets(rows * 7).has_value() == (rows >= 1 && rows <= 2) ? fuzz::pass() : Verdict{"an order that does not exist, or none"};
}

}  // namespace

auto main() -> int {
    const auto count = [](std::int64_t lo, std::int64_t hi) { return fuzz::mapped(fuzz::integers(lo, hi), [](std::int64_t v) { return static_cast<std::size_t>(v); }); };
    const auto seed = fuzz::Arbitrary<std::uint64_t>::make();
    const auto wild = fuzz::vectors_of(fuzz::mixed(fuzz::reals(-3.0, 3.0), fuzz::any_real(), 0.02), 0, 12);
    return fuzz::Suite("fuzz: nimblecas.multiwavelets", 100)
        .law("multiwavelet_reconstruct", inverse, fuzz::integers(0, 9), fuzz::integers(1, 6), count(1, 4), seed)
        .law("multiwavelet_decompose", turned, fuzz::integers(0, 7), fuzz::reals(-3.0, 3.0), fuzz::reals(-3.0, 3.0), seed)
        .law("multiwavelet_bank", single, fuzz::integers(1, 10), seed)
        .law("legendre_multiwavelets", any_arguments, seed, count(0, 3), count(0, 3), count(0, 4), count(0, 3), wild)
        .excluded("geronimo_hardin_massopust", "in the laws of multiwavelet_reconstruct and multiwavelet_decompose")
        .excluded("chui_lian", "in the laws of multiwavelet_reconstruct and multiwavelet_decompose")
        .excluded("multiwavelet_coefficients", "in the law of multiwavelet_reconstruct")
        .excluded("multiwavelet_samples", "in the law of multiwavelet_reconstruct")
        .run();
}
