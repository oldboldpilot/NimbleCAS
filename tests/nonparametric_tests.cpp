// Known-answer tests for nimblecas.nonparametric.
// @author Olumuyiwa Oluwasanmi
//
// References: SciPy 1.16 (mannwhitneyu, wilcoxon, binomtest, kruskal, friedmanchisquare, kstest,
// kstwo, ks_2samp, shapiro, spearmanr, kendalltau, fisher_exact); exact permutation values by
// brute-force enumeration in Python; Anderson-Darling p-values against a Monte Carlo simulation
// of 2e6 samples (4e5 for the normality case).

import std;
import nimblecas.core;
import nimblecas.nonparametric;
import nimblecas.statbase;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Values = std::vector<double>;

auto close(const Result<double>& a, double b, double tolerance = 1e-9) -> bool {
    return a.transform([&](double value) { return std::abs(value - b) <= tolerance * std::abs(b); }).value_or(false);
}

auto is(TestContext& t, const Result<RankTest>& r, double statistic, double p,
        std::string_view name, double tolerance = 1e-9) -> void {
    t.expect(r && close(r->statistic, statistic, tolerance) && close(r->p_value, p, tolerance),
             r ? std::format("{}: {} {}", name, r->statistic, r->p_value)
               : std::format("{}: {}", name, to_string_view(r.error())));
}

auto normal(double v) -> double { return 0.5 * std::erfc(-v / std::numbers::sqrt2); }

const Values kX{1.83, 0.50, 1.62, 2.48, 1.68, 1.88, 1.55, 3.06, 1.30};
const Values kY{0.878, 0.647, 0.598, 2.05, 1.06, 1.29, 1.06, 3.14, 1.29};
const Values kZ{-1.21, 0.28,  1.08,  -2.35, 0.43,  0.51,  -0.57, -0.55, -0.56, -0.89,
                -0.48, -1.00, -0.78, 0.06,  0.96,  -0.11, -0.51, -0.91, -0.84, 2.42};

auto differences() -> Values {
    Values d;
    for (std::size_t i = 0; i < kX.size(); ++i) {
        d.push_back(kX[i] - kY[i]);
    }
    return d;
}

auto head(const Values& v, std::size_t n) -> std::span<const double> {
    return std::span{v}.first(n);
}

}  // namespace

auto main() -> int {
    using enum Alternative;
    using enum PValueMethod;
    return TestSuite("nimblecas.nonparametric")
        .test("mann_whitney",
              [](TestContext& t) {
                  is(t, mann_whitney(kX, kY, two_sided, asymptotic), 58, 0.13291945818531892,
                     "two sided");
                  is(t, mann_whitney(kX, kY, less, asymptotic), 58, 0.9442044002897128, "less");
                  is(t, mann_whitney(kX, kY, greater, asymptotic), 58, 0.06645972909265946,
                     "greater");
                  is(t, mann_whitney(head(kX, 7), head(kY, 3)), 18, 0.11666666666666667, "exact");
                  is(t, mann_whitney(Values{1, 2, 2, 3, 5, 7}, Values{2, 4, 4, 6, 8, 9, 10}), 9,
                     0.09090909090909091, "exact with ties");
                  t.expect(!mann_whitney(Values{}, kY), "empty");
                  t.expect(!mann_whitney(Values{1, 1}, Values{1, 1}, two_sided, asymptotic),
                           "all tied");
              })
        .test("signed_rank_and_sign",
              [](TestContext& t) {
                  const Values d = differences();
                  is(t, wilcoxon_signed_rank(d), 40, 0.0390625, "exact");
                  is(t, wilcoxon_signed_rank(d, two_sided, asymptotic), 40, 0.038151710173415135,
                     "asymptotic");
                  is(t, wilcoxon_signed_rank(d, greater), 40, 0.01953125, "greater");
                  is(t, sign_test(d), 7, 0.1796875, "sign");
                  t.expect(!wilcoxon_signed_rank(Values{0, 0}), "all zero");
              })
        .test("kruskal_and_friedman",
              [](TestContext& t) {
                  const std::vector<Values> g{{2.9, 3.0, 2.5, 2.6, 3.2},
                                              {3.8, 2.7, 4.0, 2.4},
                                              {2.8, 3.4, 3.7, 2.2, 2.0}};
                  is(t, kruskal_wallis(g, asymptotic), 0.7714285714285722, 0.6799647735788936,
                     "kruskal");
                  is(t, kruskal_wallis({{1, 2, 3}, {4, 5}, {6, 7}}), 5.357142857142854,
                     0.02857142857142857, "kruskal exact");
                  t.with(RealMatrix::from_rows({{31, 27, 24},
                                                        {31, 28, 18},
                                                        {45, 29, 46},
                                                        {21, 18, 48},
                                                        {42, 36, 24},
                                                        {32, 17, 40}}), "from_rows gives a value", [&](const auto& b) {
                      is(t, friedman(b, asymptotic), 3.0, 0.22313016014842982, "friedman");
                      is(t, friedman(b), 3.0, 0.25218621399176955, "friedman exact");
                  });
              })
        .test("runs",
              [](TestContext& t) {
                  const Values s{1, 1, 0, 0, 0, 1, 0, 1, 1, 1, 1, 0, 0, 1, 0, 0, 0, 0, 1, 1};
                  is(t, runs_test(s, 0.5), 9, 0.48442269804498905, "two sided");
                  is(t, runs_test(s, 0.5, less), 9, 0.24221134902249453, "less");
                  is(t, runs_test(s, 0.5, greater), 9, 0.8723613847452857, "greater");
                  t.expect(!runs_test(Values{1, 2, 3}, 0.0), "one side only");
              })
        .test("kolmogorov_smirnov",
              [](TestContext& t) {
                  is(t, ks_one_sample(kZ, normal), 0.2843863034837774, 0.06339257356307604, "one");
                  is(t, ks_one_sample(kZ, normal, asymptotic), 0.2843863034837774,
                     0.07871381654312914, "one asymptotic");
                  // The exact distribution itself: a uniform sample placed to give D = d, with
                  // every point at (i + 1)/n - d, or 0 where that is negative.
                  struct Case {
                      std::size_t n;
                      double d, p, tolerance;
                  };
                  for (const auto& c : {Case{10, 0.3, 0.27053557479999946, 1e-10},
                                        Case{100, 0.05, 0.9532159710635725, 1e-10},
                                        Case{100, 0.2, 0.0005551927327988775, 1e-9},
                                        // SciPy approximates here; value by a Poisson process recursion in NumPy.
                                        Case{1000, 0.03, 0.3226902464125887, 1e-9},
                                        Case{20, 0.6, 2.0483011649719853e-07, 1e-9},
                                        Case{5, 0.9, 1.9999999999999978e-05, 1e-12},
                                        Case{2000, 0.01, 0.9871373661366796, 1e-9},
                                        Case{100, 0.45, 5.324995419657099e-19, 1e-9}}) {
                      Values u;
                      for (std::size_t i = 0; i < c.n; ++i) {
                          u.push_back(std::max(
                              static_cast<double>(i + 1) / static_cast<double>(c.n) - c.d, 0.0));
                      }
                      const auto r = ks_one_sample(u, [](double v) { return v; });
                      is(t, r, c.d, c.p, std::format("kstwo {} {}", c.n, c.d), c.tolerance);
                  }
                  const Values b{-0.37, 0.89, 2.24, 0.635, 0.035, -0.565, -0.46, 4.43};
                  is(t, ks_two_sample(head(kZ, 12), b), 0.5416666666666666, 0.09067238231324919,
                     "two sample");
                  Values p;
                  Values q;
                  for (int i = 0; i < 30; ++i) {
                      p.push_back(i + 0.1);
                  }
                  for (int i = 0; i < 40; ++i) {
                      q.push_back(i + 25.0);
                  }
                  is(t, ks_two_sample(p, q), 0.875, 3.8957760474679895e-14, "two sample tail");
                  t.expect(!ks_one_sample(kZ, [](double v) { return v; }), "not a cdf");
              })
        .test("normality",
              [](TestContext& t) {
                  is(t, shapiro_wilk(kZ), 0.938326224836753, 0.2228931185465277, "n 20", 1e-6);
                  is(t, shapiro_wilk(head(kZ, 3)), 0.970626341896794, 0.6710500619062987, "n 3",
                     1e-7);
                  is(t, shapiro_wilk(head(kZ, 7)), 0.9195987675399243, 0.46628144852970393, "n 7",
                     1e-6);
                  is(t, shapiro_wilk(head(kZ, 11)), 0.9504452719774337, 0.649648602277738, "n 11",
                     1e-6);
                  is(t, shapiro_wilk(head(kZ, 12)), 0.9556369790760351, 0.7202139501495646,
                     "n 12", 1e-6);
                  Values e;
                  for (const double v : kZ) {
                      e.push_back(std::exp(v));
                  }
                  is(t, shapiro_wilk(e), 0.4826101108973744, 2.2214367527980322e-07, "skewed",
                     1e-5);
                  is(t, shapiro_wilk(Values{1, 2, 4, 8, 16, 32, 64}), 0.7931897014985756,
                     0.03505476674002426, "powers", 1e-6);
                  const auto a = anderson_darling_normal(kZ);
                  t.expect(a && close(a->statistic, 0.5982030697841236), "A^2 normal");
                  const auto b = anderson_darling(kZ, normal);
                  t.expect(b && close(b->statistic, 1.449056089351707), "A^2");
                  t.expect(!shapiro_wilk(Values{1, 1, 1}), "constant");
              })
        .test("anderson_darling_p_values",
              [](TestContext& t) {
                  // Simulated P(A^2 > q); the standard error of each is below 5e-4.
                  struct Case {
                      std::size_t n;
                      double q, p;
                  };
                  for (const auto& c :
                       {Case{8, 0.5, 0.741761}, Case{8, 1.0, 0.354481}, Case{8, 2.492, 0.051388},
                        Case{8, 3.857, 0.0108155}, Case{20, 0.5, 0.744578},
                        Case{20, 2.492, 0.050714}, Case{20, 3.857, 0.0104855}}) {
                      // Find uniform points with A^2 = q by pushing a regular grid to one side.
                      double lo = 0.0;
                      double hi = 40.0;
                      Result<RankTest> r = make_error<RankTest>(MathError::domain_error);
                      for (int step = 0; step < 100; ++step) {
                          const double power = 1.0 + 0.5 * (lo + hi);
                          Values u;
                          for (std::size_t i = 0; i < c.n; ++i) {
                              u.push_back(std::pow((static_cast<double>(i) + 0.5) /
                                                       static_cast<double>(c.n),
                                                   power));
                          }
                          r = anderson_darling(u, [](double v) { return v; });
                          if (!r) {
                              break;
                          }
                          (r->statistic < c.q ? lo : hi) = 0.5 * (lo + hi);
                      }
                      t.expect(r && std::abs(r->statistic - c.q) < 1e-6 &&
                                   std::abs(r->p_value - c.p) < 0.0015,
                               std::format("n {} A^2 {}: {}", c.n, c.q,
                                           r ? r->p_value : -1.0));
                  }
              })
        .test("rank_correlation",
              [](TestContext& t) {
                  const Values a{86, 97, 99, 100, 101, 103, 106, 110, 112, 113};
                  const Values b{0, 20, 28, 27, 50, 29, 7, 17, 6, 12};
                  is(t, spearman(a, b, two_sided, asymptotic), -0.17575757575757575,
                     0.6271883447764844, "spearman");
                  is(t, kendall(a, b), -0.1111111111111111, 0.7274895282186948, "kendall exact");
                  is(t, kendall(a, b, two_sided, asymptotic), -0.1111111111111111,
                     0.6547208460185769, "kendall asymptotic");
                  const Values c{12, 2, 1, 12, 2, 9, 3};
                  const Values d{1, 4, 7, 1, 0, 3, 2};
                  is(t, kendall(c, d, two_sided, asymptotic), -0.46169025843831923,
                     0.16203056252208325, "tau-b asymptotic");
                  is(t, kendall(c, d), -0.46169025843831923, 0.173015873015873, "tau-b exact");
                  is(t, spearman(c, d), -0.5137830903923016, 0.2396825396825397, "spearman exact");
                  t.expect(!spearman(Values{1, 1, 1}, d), "lengths");
                  // SciPy: the t distribution with 28 degrees of freedom.
                  Values up;
                  Values down;
                  for (int i = 0; i < 30; ++i) {
                      up.push_back(i);
                      down.push_back(i % 2 == 0 ? -i : -i - 2);
                  }
                  const auto tail = spearman(up, down, Alternative::less, asymptotic);
                  t.expect(tail && std::abs(tail->p_value / 1.5611197394469214e-28 - 1.0) < 1e-9,
                           "the small tail of a negative correlation");
                  t.expect(!kendall(Values{1, 1, 1}, Values{1, 2, 3}), "constant");
              })
        .test("fisher",
              [](TestContext& t) {
                  is(t, fisher_exact(8, 2, 1, 5), 20, 0.034965034965034975, "two sided");
                  is(t, fisher_exact(8, 2, 1, 5, less), 20, 0.9991258741258742, "less");
                  is(t, fisher_exact(8, 2, 1, 5, greater), 20, 0.024475524475524483, "greater");
                  is(t, fisher_exact(180, 220, 140, 260), 1.5194805194805194,
                     0.004848076401257889, "large");
                  is(t, fisher_exact_table({{3, 1, 0}, {1, 4, 2}, {0, 2, 5}}),
                     0.0008398464280817251, 0.04655034507975694, "3 x 3");
                  is(t, fisher_exact_table({{8, 2}, {1, 5}}), 0.023601398601398604,
                     0.034965034965034975, "2 x 2");
                  t.expect(!fisher_exact(0, 0, 3, 4), "empty row");
                  t.expect(!fisher_exact(-1, 1, 1, 1), "negative");
              })
        .test("mcnemar_and_cochran",
              [](TestContext& t) {
                  is(t, mcnemar(5, 15), 5, 0.04138946533203125, "exact");
                  is(t, mcnemar(5, 15, asymptotic), 5.0, 0.025347318677468325, "chi square");
                  is(t, mcnemar(5, 15, asymptotic, true), 4.05, 0.04417134490844271, "corrected");
                  // By hand: column totals 5, 4, 1 of 10 ones; row sums 2, 2, 2, 1, 2, 1.
                  const auto q = cochran_q(
                      {{1, 1, 0}, {1, 1, 0}, {1, 1, 0}, {1, 0, 0}, {1, 0, 1}, {0, 1, 0}});
                  is(t, q, 6.0 * (25 + 16 + 1 - 100.0 / 3) / (30 - 18),
                     std::exp(-(6.0 * (42 - 100.0 / 3) / 12) / 2), "cochran");
                  t.expect(!cochran_q({{1, 1}, {0, 0}}), "no discordance");
              })
        .test("permutation_and_bootstrap",
              [](TestContext& t) {
                  // All 10 splits of {1..5} into 3 and 2: only {1,2,3}|{4,5} and its mirror
                  // {3,4,5}|{1,2} reach |difference| 2.5.
                  const auto p =
                      permutation_test(Values{1, 2, 3}, Values{4, 5}, mean_difference);
                  t.expect(p && p->exact && p->permutations == 10 && close(p->p_value, 0.2) &&
                               close(p->statistic, -2.5),
                           "exact permutation");
                  // The p-value has no units.
                  const auto small = permutation_test(Values{1e-13, 2e-13, 3e-13}, Values{4e-13, 5e-13},
                                                      mean_difference);
                  t.expect(small && close(small->p_value, 0.2), "data of size 1e-13");
                  const auto one = permutation_test(kX, kY, mean_difference,
                                                    Alternative::two_sided, 2000, 7);
                  const auto two = permutation_test(kX, kY, mean_difference,
                                                    Alternative::two_sided, 2000, 7);
                  const auto exact = permutation_test(kX, kY, mean_difference,
                                                      Alternative::two_sided, 100000);
                  t.with(one, "reproducible", [&](const auto& one_value) {
                      t.expect(!one_value.exact && one_value.p_value == two->p_value, "reproducible");
                      t.expect(exact && exact->exact && exact->permutations == 48620 &&
                                   std::abs(exact->p_value - one_value.p_value) < 0.03,
                               "Monte Carlo near exact");
                  });
                  const Statistic mean = [](std::span<const double> v) {
                      return real_mean(v).value_or(std::nan(""));
                  };
                  const auto b = bootstrap_interval(kZ, mean, 11);
                  const auto again = bootstrap_interval(kZ, mean, 11);
                  t.expect(b && again && b->lower == again->lower && b->upper == again->upper,
                           "reproducible bootstrap");
                  // The standard error of a mean is s sqrt((n-1)/n) / sqrt(n).
                  t.with(real_variance(kZ, 0), "real_variance gives a value", [&](const auto& value) {
                      const double se = std::sqrt(value / 20.0);
                      t.expect(b && std::abs(b->standard_error - se) < 0.03 * se, "standard error");
                      const auto pct =
                          bootstrap_interval(kZ, mean, 11, 0.95, BootstrapMethod::percentile);
                      const auto basic =
                          bootstrap_interval(kZ, mean, 11, 0.95, BootstrapMethod::basic);
                      t.expect(pct && basic &&
                                   close(basic->lower, 2 * pct->estimate - pct->upper) &&
                                   close(basic->upper, 2 * pct->estimate - pct->lower),
                               "basic reflects percentile");
                      t.expect(pct && std::abs(pct->lower - (pct->estimate - 1.96 * se)) < 0.25 * se,
                               "near the normal interval");
                  });
              })
        .test("density_and_distribution",
              [](TestContext& t) {
                  const Values x{1, 2, 3, 4, 10};
                  t.with(real_variance(x), "real_variance gives a value", [&](const auto& value) {
                      const double sd = std::sqrt(value);
                      const auto h = kernel_bandwidth(x, BandwidthRule::silverman);
                      t.expect(h && close(*h, 0.9 * std::min(sd, 2.0 / 1.34) * std::pow(5.0, -0.2)),
                               "silverman");
                      t.expect(close(kernel_bandwidth(x, BandwidthRule::scott),
                                     sd * std::pow(5.0, -0.2)),
                               "scott");
                  });
                  const auto f = kernel_density(Values{0.0}, Values{0.0, 1.0}, 2.0);
                  const double peak = 1.0 / (2.0 * std::sqrt(2.0 * std::numbers::pi));
                  t.expect(f && close((*f)[0], peak) && close((*f)[1], peak * std::exp(-0.125)),
                           "density");
                  const auto cv = kernel_bandwidth(kZ, BandwidthRule::cross_validation);
                  t.expect(cv && *cv > 0.05 && *cv < 2.0, "cross validation");
                  const auto e = empirical_distribution(Values{3, 1, 3, 2});
                  t.expect(e && e->points == Values{1, 2, 3} && e->cdf == Values{0.25, 0.5, 1.0},
                           "ecdf");
                  t.expect(e && close(e->half_width, std::sqrt(std::log(40.0) / 8.0)) &&
                               e->lower[0] == 0.0 && e->upper[2] == 1.0,
                           "DKW band");
              })
        .run();
}
