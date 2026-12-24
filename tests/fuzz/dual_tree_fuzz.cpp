// Fuzz tests for nimblecas.dual_tree.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.dual_tree;
import nimblecas.fuzz;
import nimblecas.wavelets.filters;

using namespace nimblecas;
using namespace nimblecas::dual_tree;

namespace {

using RV = std::vector<double>;
using fuzz::Verdict;

// number = first filter 1 .. 10, moments 1 .. 12, flatness 1 .. 12 as the digits of a mixed radix.
auto bank_of(std::int64_t number) -> Result<DualTreeBank> {
    const auto moments = 1 + static_cast<std::size_t>(number / 10 % 12);
    const auto flatness = 1 + static_cast<std::size_t>(number / 120 % 12);
    return wavelets::daubechies(1 + static_cast<int>(number % 10)).and_then([&](const wavelets::FilterBank& f) { return dual_tree_bank(f.analysis_lo, moments, flatness); });
}
auto norm(const RV& v) -> double { return std::sqrt(std::transform_reduce(v.begin(), v.end(), v.begin(), 0.0)); }
auto energy(const ComplexVector& v) -> double {
    return std::ranges::fold_left(v, 0.0, [](double sum, ComplexDouble z) { return sum + std::norm(z); });
}
auto numbers(std::uint64_t seed, std::size_t n) -> RV {
    fuzz::Source source(seed);
    RV x(n);
    std::ranges::generate(x, [&source] { return 8.0 * source.unit() - 4.0; });
    return x;
}
auto near(std::span<const double> got, std::span<const double> want, double tolerance) -> bool {
    return std::ranges::equal(got, want, [tolerance](double x, double y) { return std::abs(x - y) <= tolerance; });
}

// The energy is kept, the inverse gives the signal, and a shift by 2^levels moves the coefficients. The taps of
// wavelets::daubechies are orthonormal to about ten digits only.
auto one_dimension(std::int64_t number, std::int64_t steps, std::size_t levels, std::uint64_t seed) -> Verdict {
    const std::size_t step = std::size_t{1} << levels;
    const RV x = numbers(seed, static_cast<std::size_t>(steps) * step);
    RV moved = x;
    std::ranges::rotate(moved, moved.begin() + static_cast<std::ptrdiff_t>(step));
    const auto judge = [&](const ComplexPyramid& p, const RV& back, const ComplexPyramid& q) -> Verdict {
        const double sum = std::ranges::fold_left(p.details, energy(p.approx), [](double s, const ComplexVector& d) { return s + energy(d); });
        if (std::abs(sum - norm(x) * norm(x)) > 1e-8 * norm(x) * norm(x) || !near(back, x, 1e-8 * norm(x))) {
            return "the energy or the signal is lost";
        }
        ComplexVector later = p.approx;
        std::ranges::rotate(later, later.begin() + 1);
        const bool same = std::ranges::equal(later, q.approx, [&](ComplexDouble a, ComplexDouble b) { return std::abs(a - b) <= 1e-13 * norm(x); });
        return same ? fuzz::pass() : Verdict{"a shift does not move the coefficients"};
    };
    return bank_of(number)
        .and_then([&](const DualTreeBank& bank) {
            return dual_tree_decompose(x, bank, levels).and_then([&](const ComplexPyramid& p) {
                return dual_tree_reconstruct(p, bank).and_then([&](const RV& back) {
                    return dual_tree_decompose(moved, bank, levels).transform([&](const ComplexPyramid& q) { return judge(p, back, q); });
                });
            });
        })
        .value_or("refused");
}

// The coefficients of a matrix u v^T are products of those of u and v, or of u and the conjugates of v.
auto two_dimensions(std::int64_t number, std::int64_t height, std::int64_t width, std::size_t levels, std::uint64_t seed) -> Verdict {
    const std::size_t step = std::size_t{1} << levels;
    const RV u = numbers(seed, static_cast<std::size_t>(height) * step);
    const RV v = numbers(seed + 1, static_cast<std::size_t>(width) * step);
    const RealMatrix x = RealMatrix(u.size(), 1, u).times(RealMatrix(1, v.size(), v));
    const double size = norm(u) * norm(v);
    const auto judge = [&](const OrientedPyramid& p, const RealMatrix& back, const ComplexVector& a, const ComplexVector& b) -> Verdict {
        if (!near(back.entries(), x.entries(), 1e-8 * size)) {
            return "the matrix is lost";
        }
        // The factors have 1/sqrt(2) twice, the matrix has 1/sqrt(8).
        for (std::size_t i = 0; i < a.size(); ++i) {
            for (std::size_t j = 0; j < b.size(); ++j) {
                const ComplexDouble same = a[i] * b[j] / std::numbers::sqrt2;
                const ComplexDouble opposite = a[i] * std::conj(b[j]) / std::numbers::sqrt2;
                if (std::abs(p.details.back().at(4)(i, j) - same) > 1e-12 * size || std::abs(p.details.back().at(5)(i, j) - opposite) > 1e-12 * size) {
                    return "a coefficient is not a product";
                }
            }
        }
        return fuzz::pass();
    };
    return bank_of(number)
        .and_then([&](const DualTreeBank& bank) {
            return dual_tree_decompose_2d(x, bank, levels).and_then([&](const OrientedPyramid& p) {
                return dual_tree_reconstruct_2d(p, bank).and_then([&](const RealMatrix& back) {
                    return dual_tree_decompose(u, bank, levels).and_then([&](const ComplexPyramid& pu) {
                        return dual_tree_decompose(v, bank, levels).transform([&](const ComplexPyramid& pv) { return judge(p, back, pu.details.back(), pv.details.back()); });
                    });
                });
            });
        })
        .value_or("refused");
}

auto any_arguments(const RV& first, std::size_t moments, std::size_t flatness, std::int64_t number, const RV& x, std::size_t levels, const std::vector<RV>& bands, std::size_t rows) -> Verdict {
    const bool exists = moments >= 1 && moments <= 12 && flatness >= 1 && flatness <= 12;
    if (hilbert_pair(moments, flatness).has_value() != exists) {
        return "a pair that does not exist, or none";
    }
    std::ignore = dual_tree_bank(first, moments, flatness);
    const std::size_t cols = rows == 0 ? 0 : x.size() / rows;
    ComplexPyramid p{.details = {}, .approx = ComplexVector(x.begin(), x.end())};
    OrientedPyramid q{.details = {}, .approx = std::vector<DenseMatrix>(2, DenseMatrix(rows, cols))};
    for (const RV& band : bands) {
        p.details.emplace_back(band.begin(), band.end());
        q.details.emplace_back(levels == 5 ? 5 : 6, DenseMatrix(rows, band.size() % 5));
    }
    const DualTreeBank bank = bank_of(number).value_or(DualTreeBank{.first = first, .pair = {}});
    const auto back = dual_tree_reconstruct(p, bank);
    const auto matrix = dual_tree_reconstruct_2d(q, bank);
    if ((back && back->size() != x.size() << bands.size()) || (matrix && matrix->rows() != rows << bands.size())) {
        return "a signal of another length";
    }
    const auto image = dual_tree_decompose_2d(RealMatrix(rows, cols), bank, levels);
    const auto signal = dual_tree_decompose(x, bank, levels);
    return (image && image->details.size() != levels) || (signal && signal->details.size() != levels) ? Verdict{"levels"} : fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto seed = fuzz::Arbitrary<std::uint64_t>::make();
    const auto wild = fuzz::vectors_of(fuzz::mixed(fuzz::reals(-1.0, 1.0), fuzz::any_real(), 0.02), 0, 24);
    const auto number = fuzz::integers(0, 1439);
    const auto count = [](std::int64_t lo, std::int64_t hi) { return fuzz::mapped(fuzz::integers(lo, hi), [](std::int64_t v) { return static_cast<std::size_t>(v); }); };
    return fuzz::Suite("fuzz: nimblecas.dual_tree", 150)
        .law("dual_tree_decompose", one_dimension, number, fuzz::integers(1, 9), count(1, 5), seed)
        .law("dual_tree_reconstruct_2d", two_dimensions, number, fuzz::integers(1, 4), fuzz::integers(1, 4), count(1, 3), seed)
        .law("dual_tree_reconstruct", any_arguments, wild, count(0, 14), count(0, 14), number, wild, count(0, 5), fuzz::vectors_of(wild, 0, 3), count(0, 5))
        .excluded("hilbert_pair", "in every law")
        .excluded("dual_tree_bank", "in every law")
        .excluded("dual_tree_decompose_2d", "in the law of dual_tree_reconstruct_2d")
        .run();
}
