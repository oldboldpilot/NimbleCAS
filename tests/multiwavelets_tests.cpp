// Tests for nimblecas.multiwavelets: the defining properties of the bases, Haar and the case r = 2 by hand, refusals.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.multiwavelets;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::multiwavelets;
using testing::TestContext;
using testing::TestSuite;

namespace {

using RV = std::vector<double>;

auto near(const RealMatrix& a, const RealMatrix& b, double tolerance) -> bool { return a.rows() == b.rows() && a.cols() == b.cols() && a.minus(b).frobenius() <= tolerance; }

// The transform of the unit vectors: n cells of r coefficients, one level.
auto transform_matrix(const MultiwaveletBank& bank, std::size_t cells) -> RealMatrix {
    const std::size_t n = cells * bank.multiplicity;
    RealMatrix out(n, n);
    for (std::size_t j = 0; j < n; ++j) {
        RV unit(n);
        unit[j] = 1.0;
        std::ignore = multiwavelet_decompose(RealMatrix(cells, bank.multiplicity, unit), bank, 1).transform([&](const MultiPyramid& p) {
            std::ranges::copy(p.approx.entries(), out.row(j).begin());
            std::ranges::copy(p.details.front().entries(), out.row(j).last(n / 2).begin());
        });
    }
    return out;
}
auto largest_detail(const MultiPyramid& p) -> double {
    return std::ranges::max(p.details | std::views::transform([](const RealMatrix& m) { return std::ranges::max(m.entries() | std::views::transform([](double x) { return std::abs(x); })); }));
}
// Orthogonal, and samples of x^d have no details for d < moments but some for d = moments; without the last cells,
// where the periodic continuation jumps.
auto check(TestContext& t, const Result<MultiwaveletBank>& made, std::size_t multiplicity, std::size_t moments, std::string_view name) -> void {
    t.with(made, name, [&](const MultiwaveletBank& bank) {
        t.expect(bank.multiplicity == multiplicity && bank.moments == moments, std::format("{}: {} functions, {} moments", name, bank.multiplicity, bank.moments));
        const RealMatrix w = transform_matrix(bank, 8);
        t.expect(near(w.times(w.transposed()), RealMatrix::identity(8 * multiplicity), 1e-13), std::format("{}: orthogonal", name));
        for (std::size_t degree = 0; degree <= std::min(moments, multiplicity); ++degree) {
            RV x(32 * multiplicity);
            std::ranges::generate(x, [&, i = 0.0] mutable { return std::pow((i++ + 0.5) / static_cast<double>(x.size()) - 0.3, static_cast<double>(degree)); });
            const auto most = multiwavelet_coefficients(x, bank).and_then([&](const RealMatrix& c) { return multiwavelet_decompose(c, bank, 1); }).transform([&](MultiPyramid p) {
                for (std::size_t row = p.details.front().rows() - bank.low.size() / 2; row < p.details.front().rows(); ++row) {
                    std::ranges::fill(p.details.front().row(row), 0.0);
                }
                return largest_detail(p);
            });
            t.expect_that(most, [&](double d) { return degree < moments ? d < 1e-12 : degree == multiplicity || d > 1e-6; }, std::format("{}: degree {}", name, degree));
        }
    });
}
auto banks(TestContext& t) -> void {
    check(t, geronimo_hardin_massopust(), 2, 2, "GHM");
    check(t, chui_lian(), 2, 2, "Chui-Lian");
    for (std::size_t order = 1; order <= 12; ++order) {
        check(t, legendre_multiwavelets(order), order, order, std::format("Legendre {}", order));
    }
    t.with(legendre_multiwavelets(20), "Legendre 20", [&](const MultiwaveletBank& bank) { t.expect(bank.moments == 20, "20 moments"); });
}

// phi_1 of GHM is symmetric about 1/2 and phi_2 about 1, and those of Chui and Lian about 1, the second one odd: the
// integrals m_1 = c m_0 with the centre c, or m_0 = 0. The columns of from_samples give back both integrals.
auto symmetries(TestContext& t) -> void {
    const auto integrals = [](const MultiwaveletBank& bank) {
        // The samples of 1 are 1, 1; those of x are 1/4, 3/4.
        return bank.from_samples.times(RealMatrix(2, 2, {1, 0.25, 1, 0.75}));
    };
    t.with(geronimo_hardin_massopust(), "GHM", [&](const MultiwaveletBank& bank) {
        const RealMatrix m = integrals(bank);
        t.expect(near(m, RealMatrix(2, 2, {std::sqrt(2.0 / 3.0), std::sqrt(2.0 / 3.0) / 2, std::sqrt(1.0 / 3.0), std::sqrt(1.0 / 3.0)}), 1e-14), "the centres 1/2 and 1");
    });
    t.with(chui_lian(), "Chui-Lian", [&](const MultiwaveletBank& bank) {
        const RealMatrix m = integrals(bank);
        t.expect(std::abs(m(0, 0) - 1) < 1e-14 && std::abs(m(0, 1) - 1) < 1e-14 && std::abs(m(1, 0)) < 1e-14 && std::abs(m(1, 1)) > 0.1, "the centre 1, and an odd function");
    });
}

// The properties of Alpert's functions f_1 .. f_n on [-1, 1] (Geronimo, Van Assche: arXiv 1603.01986, section 2):
// polynomials on (0, 1), f_k(-t) = (-1)^(k+n-1) f_k(t), orthonormal, and no moments up to k + n - 2.
auto alpert(TestContext& t) -> void {
    for (std::size_t n = 1; n <= 6; ++n) {
        t.with(legendre_multiwavelets(n), std::format("n = {}", n), [&](const MultiwaveletBank& bank) {
            // The integral over [0, 1] of y^i times sqrt(2j + 1) P_j(2y - 1), from P_j(2y - 1) = sum (-1)^(j+s) C(j, s) C(j+s, s) y^s.
            const auto product = [](std::size_t i, std::size_t j) {
                double sum = 0.0;
                double term = j % 2 == 0 ? 1.0 : -1.0;
                for (std::size_t s = 0; s <= j; ++s) {
                    sum += term / static_cast<double>(i + s + 1);
                    term *= -static_cast<double>((j - s) * (j + s + 1)) / static_cast<double>((s + 1) * (s + 1));
                }
                return sum * std::sqrt(static_cast<double>(2 * j + 1));
            };
            for (std::size_t k = 1; k <= n; ++k) {
                const auto left = bank.high.at(0).row(k - 1);
                const auto right = bank.high.at(1).row(k - 1);
                const double sign = (k + n - 1) % 2 == 0 ? 1.0 : -1.0;
                bool mirrored = true;
                for (std::size_t j = 0; j < n; ++j) {
                    // P_j(-u) = (-1)^j P_j(u).
                    mirrored = mirrored && std::abs(left[j] - sign * (j % 2 == 0 ? 1.0 : -1.0) * right[j]) < 1e-14;
                }
                t.expect(mirrored, std::format("n = {}: the symmetry of f_{}", n, k));
                // t = y on the right half; the left half gives the same or the opposite.
                for (std::size_t i = 0; i < k + n; ++i) {
                    double moment = 0.0;
                    for (std::size_t j = 0; j < n; ++j) {
                        moment += right[j] * product(i, j);
                    }
                    const double whole = moment * (1.0 + sign * (i % 2 == 0 ? 1.0 : -1.0));
                    t.expect(i + 1 < k + n ? std::abs(whole) < 1e-13 : whole > 1e-6, std::format("n = {}: the moment {} of f_{}", n, i, k));
                }
            }
        });
    }
}

auto by_hand(TestContext& t) -> void {
    const double r = std::numbers::sqrt2 / 2;
    t.with(legendre_multiwavelets(1), "Haar", [&](const MultiwaveletBank& bank) {
        t.expect(near(bank.low.at(0), RealMatrix(1, 1, {r}), 1e-15) && near(bank.high.at(0), RealMatrix(1, 1, {-r}), 1e-15) && near(bank.high.at(1), RealMatrix(1, 1, {r}), 1e-15), "the filters");
        t.expect(near(bank.from_samples, RealMatrix(1, 1, {1}), 1e-15), "a sample is its coefficient");
    });
    t.with(legendre_multiwavelets(2), "r = 2", [&](const MultiwaveletBank& bank) {
        // sqrt(3)(2x - 1) on the left half is -sqrt(3)/2 plus half of the same function there.
        const double h = std::sqrt(3.0) / 2;
        t.expect(near(bank.low.at(0), RealMatrix(2, 2, {r, 0, -h * r, r / 2}), 1e-15) && near(bank.low.at(1), RealMatrix(2, 2, {r, 0, h * r, r / 2}), 1e-15), "the scaling functions");
        // The samples 0 and 1 at 1/4 and 3/4 are those of 2x - 1/2, with the mean 1/2 and the slope 2.
        t.expect(near(multiwavelet_coefficients(RV{0, 1}, bank).value_or(RealMatrix{}), RealMatrix(1, 2, {0.5, 1 / std::sqrt(3.0)}), 1e-15), "a line");
    });
}

auto refusals(TestContext& t) -> void {
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const RealMatrix one(1, 1, {std::numbers::sqrt2 / 2});
    t.expect_error(legendre_multiwavelets(0), MathError::domain_error, "no function");
    t.expect_error(legendre_multiwavelets(21), MathError::domain_error, "21 functions");
    t.expect_error(multiwavelet_bank({}, {}), MathError::domain_error, "no filter");
    t.expect_error(multiwavelet_bank({one, one}, {one, one}), MathError::domain_error, "high is not orthogonal to low");
    t.expect_error(multiwavelet_bank({one, one}, {one}), MathError::domain_error, "different lengths");
    t.expect_error(multiwavelet_bank({one, one.scaled(-1)}, {one, one}), MathError::domain_error, "no constants");
    t.with(multiwavelet_bank({one, one}, {one.scaled(-1), one}), "Haar", [&](MultiwaveletBank bank) {
        t.expect(legendre_multiwavelets(1).transform([&](const MultiwaveletBank& b) { return near(b.low.at(0), bank.low.at(0), 1e-15) && b.moments == bank.moments; }) == true, "the same as Legendre");
        t.expect_error(multiwavelet_coefficients(RV{}, bank), MathError::domain_error, "no samples");
        t.expect_error(multiwavelet_coefficients(RV{nan}, bank), MathError::domain_error, "no number");
        t.expect_error(multiwavelet_decompose(RealMatrix(6, 1), bank, 2), MathError::domain_error, "6 is no multiple of 4");
        t.expect_error(multiwavelet_decompose(RealMatrix(4, 2), bank, 1), MathError::domain_error, "two functions");
        t.expect_error(multiwavelet_decompose(RealMatrix(2, 1, {1.7e308, 1.7e308}), bank, 1), MathError::overflow, "large");
        t.expect_error(multiwavelet_reconstruct({}, bank), MathError::domain_error, "an empty pyramid");
        t.expect_error(multiwavelet_reconstruct({.details = {RealMatrix(2, 1)}, .approx = RealMatrix(1, 1)}, bank), MathError::domain_error, "different sizes");
        bank.low.pop_back();
        t.expect_error(multiwavelet_decompose(RealMatrix(4, 1), bank, 1), MathError::domain_error, "a damaged bank");
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.multiwavelets")
        .test("banks", banks)
        .test("symmetries", symmetries)
        .test("Alpert", alpert)
        .test("by hand", by_hand)
        .test("refusals", refusals)
        .run();
}
