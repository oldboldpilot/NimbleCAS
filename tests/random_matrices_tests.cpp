// Known-answer tests for nimblecas.random_matrices.
// @author Olumuyiwa Oluwasanmi
//
// References: the determinants by mpmath with 80 to 130 digits (Gauss rules with more nodes, and difference quotients for the
// bulk), moments of the Tracy-Widom laws and mean ratios from Bornemann (2010) and Atas and others (2013), and the formulas of
// Wigner for beta = 1, 2 and 4.

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.random_matrices;
import nimblecas.rng;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Values = std::vector<double>;
constexpr double kPi = std::numbers::pi;

auto near(double got, double want, double relative) -> bool { return std::abs(got - want) <= relative * std::abs(want); }

struct Edge {
    int beta;
    double u;  // s, times sqrt(2) for beta = 4
    double cdf;
    double survival;
    double density;
};
auto largest(TestContext& t) -> void {
    const std::vector<Edge> table{
        {1, -16.0, 1.4084401377451444e-81, 1.0, 4.7067361932717615e-80},
        {2, -16.0, 3.5563807346307371e-149, 1.0, 2.2763615889172272e-147},
        {4, -16.0, 1.2625246325074763e-68, 1.0, 5.4617346989194687e-67},
        {1, -20.0, 7.8176844933299764e-155, 1.0, 4.0326930963572559e-153},
        {2, -20.0, 1.7718241683475653e-290, 1.0, 1.7719349229512732e-288},
        {4, -20.0, 1.1332154488066639e-136, 1.0, 7.7601534535772308e-135},
        {1, -15.0, 6.3370415254899631e-68, 1.0, 1.8693273573132559e-66},
        {2, -15.0, 4.4501333524434911e-123, 1.0, 2.5035709791982161e-121},
        {4, -15.0, 3.5112073469515686e-56, 1.0, 1.3287894233038399e-54},
        {1, -10.0, 3.1590379031995637e-22, 1.0, 4.3039208435080166e-21},
        {2, -10.0, 4.2122590096599025e-37, 1.0, 1.053591883548987e-35},
        {4, -10.0, 6.6669982075011712e-16, 0.99999999999999933, 1.0737586563038454e-14},
        {1, -6.0, 2.7073193253047731e-6, 0.9999972926806747, 1.4554512265200474e-5},
        {2, -6.0, 1.0622546741244511e-8, 0.99999998937745326, 9.5825443168525289e-8},
        {4, -6.0, 0.0019631737231397767, 0.99803682627686022, 0.010122991627931657},
        {1, -2.0, 0.27432019790921786, 0.72567980209078214, 0.28138843090267283},
        {2, -2.0, 0.41322414250512255, 0.58677585749487745, 0.4413818018617784},
        {4, -2.0, 0.89033858463409373, 0.10966141536590627, 0.24410763149650949},
        {1, 0.0, 0.83190806620295193, 0.16809193379704807, 0.18141957122133474},
        {2, 0.0, 0.96937282835526267, 0.030627171644737332, 0.066975307132779312},
        {4, 0.0, 0.99857419735816854, 0.0014258026418314598, 0.0055268465466529407},
        {1, 3.0, 0.9982934803498806, 0.0017065196501194048, 0.0032957406892151132},
        {2, 3.0, 0.99999700595660765, 2.9940433923516922e-6, 1.1589659893546149e-5},
        {4, 3.0, 0.99999995901301685, 4.0986983146156194e-8, 2.4184553015364797e-7},
        {1, 20.0, 1.0, 1.8759060994770326e-28, 8.4583643433527016e-28},
        {2, 20.0, 1.0, 3.5284197403087461e-56, 3.1819600730446553e-55},
        {4, 20.0, 1.0, 4.6980231268058077e-59, 6.0391305903248596e-58}};
    for (const Edge& e : table) {
        const auto law = tracy_widom_law(e.beta, e.beta == 4 ? e.u / std::numbers::sqrt2 : e.u);
        t.expect_that(law, [&](const EdgeLaw& l) { return near(l.cdf, e.cdf, 1e-11) && near(l.survival, e.survival, 1e-11) && near(l.density, e.density, 1e-11); },
                      std::format("beta {} at {}: {}", e.beta, e.u, law.transform([](const EdgeLaw& l) { return std::format("{} {} {}", l.cdf, l.survival, l.density); }).value_or("an error")));
    }
    // Below u = -15 a series takes over from the determinants: both sides of the seam agree up to the slope.
    for (const int beta : {1, 2, 4}) {
        const double scale = beta == 4 ? std::numbers::sqrt2 : 1.0;
        constexpr double kStep = 1e-7;
        const double above = tracy_widom_law(beta, -15.0 / scale).transform([&](const EdgeLaw& l) { return l.cdf * std::exp(-kStep * l.density / l.cdf); }).value_or(9.0);
        t.expect_that(tracy_widom_law(beta, -15.0 / scale - kStep), [&](const EdgeLaw& l) { return near(l.cdf, above, 2e-11); }, std::format("the seam for beta {}: {}", beta, above));
    }
    // Mean and variance by the trapezoidal rule, which is exact here beyond all digits of the table.
    const auto moments = [&](int beta, double mean, double variance) {
        double first = 0.0;
        double second = 0.0;
        for (int k = 0; k <= 80; ++k) {
            const double s = -9.0 + 0.25 * k;
            const double f = tracy_widom_law(beta, s).transform([](const EdgeLaw& l) { return l.density; }).value_or(9.0) * 0.25;
            first += s * f;
            second += s * s * f;
        }
        t.expect(near(first, mean, 1e-8) && near(second - first * first, variance, 1e-7), std::format("moments for beta {}: {} {}", beta, first, second - first * first));
    };
    moments(1, -1.2065335745820, 1.607781034581);
    moments(2, -1.771086807411, 0.8131947928329);
    moments(4, -2.306884893241, 0.5177237207726);
    t.expect_that(tracy_widom_quantile(2, 0.41322414250512255), [](double s) { return near(s, -2.0, 1e-13); }, "a quantile");
    t.expect_that(tracy_widom_quantile(1, 3.1590379031995637e-22), [](double s) { return near(s, -10.0, 1e-13); }, "a quantile far below");
}

struct Bulk {
    int beta;
    double s;
    double gap;
    double cdf;
    double density;
};
auto spacings(TestContext& t) -> void {
    const std::vector<Bulk> table{{1, 0.01, 0.99000027414757255, 8.2242651940857071e-5, 0.016447720848396848},
                                  {2, 0.01, 0.99000000274141247, 1.09653612973038e-6, 0.00032894352348981856},
                                  {4, 0.005, 0.99500000000000601, 7.2151975616696361e-12, 7.2150812989910812e-9},
                                  {1, 0.5, 0.53201068462825333, 0.18372878884394579, 0.65618412654279884},
                                  {2, 0.5, 0.51507339507285188, 0.11305538694104327, 0.59323015852076829},
                                  {4, 0.25, 0.75008715679193502, 0.0020397403962494909, 0.039166282741645297},
                                  {1, 1.0, 0.21416678762663637, 0.5481733944884401, 0.70182264761956723},
                                  {2, 1.0, 0.17021742137918523, 0.53389856666765012, 0.90290378958147141},
                                  {4, 1.0, 0.12926177242094686, 0.5234188106810507, 1.2075667234451869},
                                  {1, 6.0, 1.4610669070624701e-12, 0.99999999998800847, 9.6621089342469642e-11},
                                  {2, 6.0, 1.8955373914408391e-20, 1.0, 4.1313064048690358e-18},
                                  {4, 3.0, 6.4875566407256758e-9, 0.9999999138583346, 1.1118805835170941e-6},
                                  {1, 10.0, 4.2502353059620629e-31, 1.0, 7.2799312357463505e-29},
                                  {2, 10.0, 8.5438291912224432e-55, 1.0, 5.1910385123925528e-52},
                                  {4, 5.0, 1.0051009394335778e-24, 1.0, 5.3272661333574454e-22}};
    for (const Bulk& b : table) {
        t.expect_that(level_spacing_law(b.beta, b.s),
                      [&](const SpacingLaw& l) { return near(l.gap, b.gap, 1e-13) && near(l.cdf, b.cdf, 1e-13) && near(l.density, b.density, 1e-12); },
                      std::format("beta {} at {}: {}", b.beta, b.s, level_spacing_law(b.beta, b.s).transform([](const SpacingLaw& l) { return std::format("{} {} {}", l.gap, l.cdf, l.density); }).value_or("an error")));
    }
    for (const double s : {0.1, 1.0, 3.0}) {
        const auto surmise = [&](double beta, double want) { t.expect_that(wigner_surmise(beta, s), [&](double v) { return near(v, want, 1e-13); }, std::format("surmise for {} at {}", beta, s)); };
        surmise(1.0, kPi / 2.0 * s * std::exp(-kPi * s * s / 4.0));
        surmise(2.0, 32.0 / kPi / kPi * s * s * std::exp(-4.0 * s * s / kPi));
        surmise(4.0, 262144.0 / (729.0 * kPi * kPi * kPi) * std::pow(s, 4) * std::exp(-64.0 * s * s / (9.0 * kPi)));
    }
    t.expect_that(mean_spacing_ratio(Values{4.0, 1.0, 2.0, 8.0}), [](double r) { return near(r, 0.5, 1e-15); }, "ratios 1/2 and 1/2");
}

auto densities(TestContext& t) -> void {
    t.expect_that(semicircle_law(0.0), [](const SpectralLaw& l) { return near(l.density, 1.0 / kPi, 1e-15) && near(l.cdf, 0.5, 1e-15); }, "the top of the semicircle");
    // 1/2 + x sqrt(4 - x^2) / (4 pi) + arcsin(x / 2) / pi at 1.
    t.expect_that(semicircle_law(1.0), [](const SpectralLaw& l) { return near(l.cdf, 0.5 + std::sqrt(3.0) / (4.0 * kPi) + 1.0 / 6.0, 1e-15); }, "the semicircle at 1");
    t.expect_that(semicircle_law(6.0, 4.0), [](const SpectralLaw& l) { return l.density == 0.0 && l.cdf == 1.0; }, "outside");
    // For the ratio 1 the law is that of the square of a semicircle variate.
    for (const double x : {0.01, 1.0, 3.9}) {
        const double want = semicircle_law(std::sqrt(x)).transform([](const SpectralLaw& l) { return 2.0 * l.cdf - 1.0; }).value_or(9.0);
        t.expect_that(marchenko_pastur_law(x, 1.0), [&](const SpectralLaw& l) { return near(l.cdf, want, 1e-13); }, std::format("ratio 1 at {}", x));
    }
    t.expect_that(marchenko_pastur_law(0.0, 4.0), [](const SpectralLaw& l) { return near(l.cdf, 0.75, 1e-15) && l.density == 0.0; }, "the mass at 0");
    t.expect_that(marchenko_pastur_law(1.0, 0.25), [](const SpectralLaw& l) { return near(l.density, std::sqrt((2.25 - 1.0) * (1.0 - 0.25)) / (0.5 * kPi), 1e-15); }, "a density");
    // n = 1: the normal density; n = 2: (1 + x^2) times it.
    t.expect_that(gaussian_unitary_density(1, 0.7), [](double v) { return near(v, std::exp(-0.245) / std::sqrt(2.0 * kPi), 1e-14); }, "size 1");
    t.expect_that(gaussian_unitary_density(2, 0.7), [](double v) { return near(v, 1.49 * std::exp(-0.245) / std::sqrt(2.0 * kPi), 1e-14); }, "size 2");
}

// Means of random matrices, with room for five standard errors.
auto samples(TestContext& t) -> void {
    Rng rng = Rng::seeded(2024);
    const auto ratio_of = [&](auto levels, double want, std::string_view what) {
        double sum = 0.0;
        for (int k = 0; k < 40; ++k) {
            sum += levels().and_then([](const Values& v) { return mean_spacing_ratio(v); }).value_or(9.0) / 40.0;
        }
        t.expect(std::abs(sum - want) < 0.02, std::format("{}: {}", what, sum));
    };
    ratio_of([&] { return beta_hermite_eigenvalues(100, 1.0, rng); }, 0.5307, "beta 1");
    ratio_of([&] { return beta_hermite_eigenvalues(100, 2.0, rng); }, 0.5996, "beta 2");
    ratio_of([&] { return beta_hermite_eigenvalues(100, 4.0, rng); }, 0.6744, "beta 4");
    ratio_of([&] { return beta_laguerre_eigenvalues(100, 150.0, 2.0, rng); }, 0.5996, "Wishart, beta 2");
    // The p-values of the test for noise of the size 10 by 10: 4000 of them, with a standard error of 0.0035 and 0.008.
    int small = 0;
    int half = 0;
    for (int k = 0; k < 4000; ++k) {
        const double p = beta_laguerre_eigenvalues(10, 10.0, 1.0, rng).and_then([](const Values& v) { return largest_eigenvalue_test(v.back(), 10, 10); }).transform([](const LargestEigenvalueTest& l) { return l.p_value; }).value_or(0.0);
        small += p < 0.05 ? 1 : 0;
        half += p < 0.5 ? 1 : 0;
    }
    t.expect(std::abs(small / 4000.0 - 0.05) < 0.02 && std::abs(half / 4000.0 - 0.5) < 0.04, std::format("p-values below 0.05 and 0.5: {} and {}", small / 4000.0, half / 4000.0));
    // The mean of s at a finite size n differs from the limit by a term of the order n^(-1/3) or smaller.
    const auto edge = [&](int beta, double want) {
        double sum = 0.0;
        for (int k = 0; k < 400; ++k) {
            sum += beta_hermite_eigenvalues(60, beta, rng).and_then([&](const Values& v) { return edge_variable(beta, 60, v.back()); }).value_or(99.0) / 400.0;
        }
        t.expect(std::abs(sum - want) < 0.33, std::format("the edge for beta {}: {}", beta, sum));
    };
    edge(1, -1.2065);
    edge(2, -1.7711);
    edge(4, -2.3069);
}

auto refusals(TestContext& t) -> void {
    Rng rng = Rng::seeded(1);
    t.expect_error(gaussian_orthogonal_matrix(0, rng), MathError::domain_error, "no rows");
    t.expect_error(random_unitary_matrix(2001, rng), MathError::not_implemented, "too many rows");
    t.expect_error(wishart_matrix(1.0, RealMatrix::identity(2), rng), MathError::domain_error, "too few degrees");
    t.expect_error(beta_hermite_eigenvalues(3, 0.0, rng), MathError::domain_error, "beta 0");
    t.expect_error(tracy_widom_law(3, 0.0), MathError::domain_error, "beta 3");
    t.expect_error(tracy_widom_quantile(1, 1.0), MathError::domain_error, "the quantile of 1");
    t.expect_error(level_spacing_law(4, 5.5), MathError::not_implemented, "a large distance");
    t.expect_error(marchenko_pastur_law(1.0, 0.0), MathError::domain_error, "a ratio of 0");
    t.expect_error(mean_spacing_ratio(Values{1.0, 1.0, 1.0, 2.0}), MathError::undefined_value, "three equal levels");
    t.expect_error(largest_eigenvalue_test(3.0, 1, 4), MathError::domain_error, "one row");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.random_matrices")
        .test("the largest eigenvalue", largest)
        .test("spacings", spacings)
        .test("densities", densities)
        .test("samples", samples)
        .test("refusals", refusals)
        .run();
}
