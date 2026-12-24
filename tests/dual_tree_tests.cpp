// Tests for nimblecas.dual_tree: published filter pairs, one-sided spectra, small sensitivity to shifts, orientation.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.dual_tree;
import nimblecas.testing;
import nimblecas.wavelets.filters;

using namespace nimblecas;
using namespace nimblecas::dual_tree;
using testing::TestContext;
using testing::TestSuite;

namespace {

using RV = std::vector<double>;

// sum of a_i b_(i+k), k = -(n-1) .. n-1: all of them for a pair fix the products of the two frequency responses, whatever
// zeros a design chooses.
auto correlation(const RV& a, const RV& b) -> RV {
    RV out;
    const auto n = static_cast<std::ptrdiff_t>(a.size());
    for (std::ptrdiff_t k = 1 - n; k < n; ++k) {
        double sum = 0.0;
        for (std::ptrdiff_t i = std::max<std::ptrdiff_t>(0, -k); i < n && i + k < n; ++i) {
            const auto later = static_cast<std::size_t>(i + k);
            sum += a.at(static_cast<std::size_t>(i)) * b.at(later);
        }
        out.push_back(sum);
    }
    return out;
}
auto largest_difference(const RV& a, const RV& b) -> double {
    return a.size() == b.size() ? std::transform_reduce(a.begin(), a.end(), b.begin(), 0.0, [](double x, double y) { return std::max(x, y); }, [](double x, double y) { return std::abs(x - y); })
                                : std::numeric_limits<double>::infinity();
}
// The filters k3l3 (eight digits) and k4l4 of hilbert.filter in the R package waveslim by B. Whitcher, which come from the
// programs of Selesnick. They have other zeros of the common factor, and the other direction of time.
auto published_pairs(TestContext& t) -> void {
    const std::vector<std::tuple<std::size_t, std::size_t, double, HilbertPair>> tables{
        {3, 3, 1e-7,
         {.low_a = {1.1594353e-04, -2.2229002e-03, -2.2046914e-03, 4.3427642e-02, -3.3189896e-02, -1.5642755e-01, 2.8678636e-01, 7.9972652e-01, 4.9827824e-01, 2.4829160e-02, -4.2679177e-02, -2.2260892e-03},
          .low_b = {1.6563361e-05, -5.2543406e-05, -6.1909121e-03, 1.9701141e-02, 3.2369691e-02, -1.2705043e-01, -1.5506397e-02, 6.1333712e-01, 7.4585008e-01, 2.1675412e-01, -4.9432248e-02, -1.5582624e-02}}},
        {4, 4, 1e-11,
         {.low_a = {2.5734665593981519e-05, -6.6909066441298817e-04, -5.5482443985275260e-03, 1.3203474646343588e-02, 3.8605327384848696e-02, -5.0687259299773510e-02, 8.1364447220208733e-03, 5.3021727476690994e-01, 7.8330912249663232e-01, 2.7909546754271131e-01, -1.3372674246928601e-01, -6.9759509629953295e-02, 1.6979390952358446e-02, 5.7323570134311854e-03, -6.7425216644469892e-04, -2.5933188060087743e-05},
          .low_b = {2.8594072882201687e-06, 1.9074538622058143e-06, -2.9903835439216066e-03, -1.9808995184875909e-03, 3.3554663884350758e-02, 7.7023844121478988e-03, -7.7084571412435535e-02, 2.3298110528093252e-01, 7.5749376288995063e-01, 5.8834703992067783e-01, 5.1708789323078770e-03, -1.3520099946241465e-01, -9.1961246067629732e-03, 1.5489641793018745e-02, 1.5569563641876791e-04, -2.3339869254078969e-04}}},
    };
    for (const auto& [moments, flatness, digits, table] : tables) {
        t.with(hilbert_pair(moments, flatness), std::format("K = {}, L = {}", moments, flatness), [&](const HilbertPair& pair) {
            t.expect(pair.low_a.size() == 2 * (moments + flatness), "the length");
            t.expect(largest_difference(correlation(pair.low_a, pair.low_a), correlation(table.low_a, table.low_a)) < digits, "the first filter");
            t.expect(largest_difference(correlation(pair.low_b, pair.low_b), correlation(table.low_b, table.low_b)) < digits, "the second filter");
            const RV cross = correlation(pair.low_a, pair.low_b);
            t.expect(std::min(largest_difference(cross, correlation(table.low_a, table.low_b)), largest_difference(cross, correlation(table.low_b, table.low_a))) < digits, "both");
        });
    }
}

// Orthonormal, with a zero at -1, for every order.
auto designs(TestContext& t) -> void {
    for (std::size_t moments = 1; moments <= 12; ++moments) {
        for (std::size_t flatness = 1; flatness <= 12; ++flatness) {
            t.with(hilbert_pair(moments, flatness), std::format("K = {}, L = {}", moments, flatness), [&](const HilbertPair& pair) {
                for (const RV& h : {pair.low_a, pair.low_b}) {
                    double worst = std::abs(std::reduce(h.begin(), h.end()) - std::numbers::sqrt2);
                    const RV products = correlation(h, h);
                    // The even shifts stand at the places n - 1, n + 1, ...
                    for (std::size_t k = h.size() - 1; k < products.size(); k += 2) {
                        worst = std::max(worst, std::abs(products[k] - (k == h.size() - 1 ? 1.0 : 0.0)));
                    }
                    double sign = 1.0;
                    const double alternating = std::ranges::fold_left(h, 0.0, [&sign](double sum, double x) { return sum + std::exchange(sign, -sign) * x; });
                    t.expect(std::max(worst, std::abs(alternating)) < 1e-14, "orthonormal with a zero at -1");
                }
            });
        }
    }
    t.expect_error(hilbert_pair(0, 3), MathError::domain_error, "no moment");
    t.expect_error(hilbert_pair(3, 13), MathError::domain_error, "too flat");
}

auto db(int order) -> Result<RV> {
    return wavelets::daubechies(order).transform([](const wavelets::FilterBank& f) { return f.analysis_lo; });
}
auto bank_of(int first, std::size_t moments, std::size_t flatness) -> Result<DualTreeBank> {
    return db(first).and_then([&](const RV& h) { return dual_tree_bank(h, moments, flatness); });
}
auto near(const ComplexVector& a, const ComplexVector& b, double tolerance) -> bool {
    return std::ranges::equal(a, b, [tolerance](ComplexDouble x, ComplexDouble y) { return std::abs(x - y) <= tolerance; });
}

// i^2 mod 7 for i < 16, against a program in Python that has the pair from the same equations with 60 digits.
auto values(TestContext& t) -> void {
    const RV x{0, 1, 4, 2, 2, 4, 1, 0, 1, 4, 2, 2, 4, 1, 0, 1};
    t.with(bank_of(2, 3, 3).and_then([&x](const DualTreeBank& b) { return dual_tree_decompose(x, b, 2); }), "two levels", [&](const ComplexPyramid& p) {
        t.expect(near(p.details.at(0), {{0.225480947161671, -1.52451905283833}, {0.866025403784438, 0.225480947161671}, {-1.52451905283833, 0.866025403784438}, {0.866025403784438, 0.225480947161671}, {-1.52451905283833, 0.866025403784438}, {0.225480947161671, -1.52451905283833}, {0.866025403784438, 0.5}, {-0.5, 0.866025403784438}}, 1e-13), "the first level");
        t.expect(near(p.details.at(1), {{-0.490956640378817, -0.268388868806625}, {-0.0697527678232183, -2.16419175443581}, {-1.17762929469032, 1.0616854501539}, {1.09129109013605, -1.04391939263413}}, 1e-13), "the second level");
        t.expect(near(p.approx, {{1.99409417896572, 2.7744113301463}, {3.97095583389049, 2.79372288249618}, {0.823392757011328, 1.39355193338675}, {3.4646055573374, 3.29136218117571}}, 1e-13), "the approximation");
    });
}

// The part of the energy of psi_a + i psi_b at negative frequencies, for the wavelets of a level on 256 points.
auto negative_part(const DualTreeBank& bank, std::size_t level) -> Result<double> {
    constexpr std::size_t n = 256;
    const auto real_wavelet = [&](ComplexDouble coefficient) {
        ComplexPyramid p;
        for (std::size_t l = 1; l <= level; ++l) {
            p.details.emplace_back(n >> l);
        }
        p.approx.resize(n >> level);
        p.details.back().at(3) = coefficient;
        return dual_tree_reconstruct(p, bank);
    };
    return real_wavelet({1, 0}).and_then([&](const RV& a) {
        return real_wavelet({0, 1}).transform([&](const RV& b) {
            double negative = 0.0;
            double all = 0.0;
            for (std::size_t f = 0; f < n; ++f) {
                ComplexDouble sum;
                for (std::size_t i = 0; i < n; ++i) {
                    sum += ComplexDouble{a[i], b[i]} * std::polar(1.0, -2.0 * std::numbers::pi * static_cast<double>(f * i % n) / n);
                }
                all += std::norm(sum);
                negative += f > n / 2 ? std::norm(sum) : 0.0;
            }
            return negative / all;
        });
    });
}
auto one_sided(TestContext& t) -> void {
    t.with(bank_of(3, 4, 4), "K = L = 4", [&](const DualTreeBank& bank) {
        t.expect_that(negative_part(bank, 1), [](double part) { return part > 0.1 && part < 0.2; }, "level 1");
        for (const std::size_t level : {2, 3, 4, 5}) {
            t.expect_that(negative_part(bank, level), [](double part) { return part < 1e-5; }, std::format("level {}", level));
        }
    });
    t.expect_that(bank_of(3, 6, 6).and_then([](const DualTreeBank& b) { return negative_part(b, 3); }), [](double part) { return part < 1e-7; }, "K = L = 6");
}

// The energy of a step on level 3 hardly depends on its place; that of one tree does.
auto shifts(TestContext& t) -> void {
    t.with(bank_of(3, 6, 6), "K = L = 6", [&](const DualTreeBank& bank) {
        RV both;
        RV one;
        for (std::size_t place = 40; place < 48; ++place) {
            RV x(128);
            std::ranges::fill(x | std::views::drop(place) | std::views::take(64), 1.0);
            std::ignore = dual_tree_decompose(x, bank, 3).transform([&](const ComplexPyramid& p) {
                both.push_back(std::ranges::fold_left(p.details.back(), 0.0, [](double sum, ComplexDouble z) { return sum + std::norm(z); }));
                one.push_back(std::ranges::fold_left(p.details.back(), 0.0, [](double sum, ComplexDouble z) { return sum + 2 * z.real() * z.real(); }));
            });
        }
        t.expect(both.size() == 8 && std::ranges::max(both) < 1.1 * std::ranges::min(both), "both trees");
        t.expect(one.size() == 8 && std::ranges::max(one) > 2 * std::ranges::min(one), "one tree");
    });
}

// cos w(i + j) and cos w(i - j) with w in the band of level 2 differ by the sign of one frequency.
auto orientation(TestContext& t) -> void {
    const auto energies = [](double sign) {
        RealMatrix x(32, 32);
        for (std::size_t i = 0; i < 32; ++i) {
            for (std::size_t j = 0; j < 32; ++j) {
                x(i, j) = std::cos(2 * std::numbers::pi * 6 / 32 * (static_cast<double>(i) + sign * static_cast<double>(j)));
            }
        }
        return bank_of(3, 6, 6).and_then([&x](const DualTreeBank& b) { return dual_tree_decompose_2d(x, b, 2); }).transform([](const OrientedPyramid& p) {
            return std::pair{p.details.at(1).at(4).frobenius(), p.details.at(1).at(5).frobenius()};
        });
    };
    t.expect_that(energies(1.0), [](const auto& e) { return e.first > 5.0 && e.second < 1e-2 * e.first; }, "the same sign");
    t.expect_that(energies(-1.0), [](const auto& e) { return e.second > 5.0 && e.first < 1e-2 * e.second; }, "opposite signs");
}

auto refusals(TestContext& t) -> void {
    t.expect_error(dual_tree_bank(RV{0.5, 0.5}, 3, 3), MathError::domain_error, "a filter that is not orthonormal");
    t.expect_error(dual_tree_bank(RV{}, 3, 3), MathError::domain_error, "no filter");
    t.with(bank_of(1, 2, 2), "a bank", [&](DualTreeBank bank) {
        t.expect_error(dual_tree_decompose(RV(12, 1.0), bank, 3), MathError::domain_error, "12 is no multiple of 8");
        t.expect_error(dual_tree_decompose(RV{}, bank, 1), MathError::domain_error, "no signal");
        t.expect_error(dual_tree_decompose(RV(8, 1.0), bank, 0), MathError::domain_error, "no level");
        t.expect_error(dual_tree_decompose(RV(8, 1.79e308), bank, 1), MathError::overflow, "a large signal");
        t.expect_error(dual_tree_reconstruct({}, bank), MathError::domain_error, "an empty pyramid");
        t.expect_error(dual_tree_reconstruct({.details = {ComplexVector(3)}, .approx = ComplexVector(2)}, bank), MathError::domain_error, "bands of different lengths");
        t.expect_error(dual_tree_decompose_2d(RealMatrix(4, 6), bank, 2), MathError::domain_error, "6 columns");
        t.expect_error(dual_tree_reconstruct_2d({.details = {std::vector<DenseMatrix>(5, DenseMatrix(2, 2))}, .approx = std::vector<DenseMatrix>(2, DenseMatrix(2, 2))}, bank), MathError::domain_error, "five bands");
        bank.pair.low_b.pop_back();
        t.expect_error(dual_tree_decompose(RV(8, 1.0), bank, 1), MathError::domain_error, "a damaged bank");
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.dual_tree")
        .test("published pairs", published_pairs)
        .test("designs", designs)
        .test("values", values)
        .test("one-sided spectra", one_sided)
        .test("shifts", shifts)
        .test("orientation", orientation)
        .test("refusals", refusals)
        .run();
}
