// Known-answer tests for nimblecas.bayes.
// @author Olumuyiwa Oluwasanmi
//
// References: SciPy 1.16 (beta, betabinom, nbinom, lomax, gamma, t, norm, multivariate_normal,
// multivariate_t, dirichlet_multinomial) and scipy.integrate.quad of prior times likelihood.

import std;
import nimblecas.bayes;
import nimblecas.core;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto close(const Result<double>& a, double b, double tolerance = 1e-10) -> bool {
    return a.transform([&](double value) { return std::abs(value - b) <= tolerance * std::abs(b) + 1e-12; }).value_or(false);
}

const std::vector<double> kData{1.2, 0.4, 2.5, 1.9, 0.7};
const std::vector<std::int64_t> kCounts{3, 0, 5, 2, 4};

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.bayes")
        .test("beta_binomial",
              [](TestContext& t) {
                  t.with(beta_binomial_posterior({2, 3}, 7, 20), "beta_binomial_posterior gives a value", [&](const auto& post) {
                      t.expect(post.a == 9 && post.b == 16, "posterior");
                  });
                  t.with(beta_credible_interval({9, 17}, 0.95), "beta_credible_interval gives a value", [&](const auto& i) {
                      t.expect(close(i.lower, 0.17971682058365537) &&
                                   close(i.upper, 0.5350007174973723),
                               "interval");
                  });
                  t.expect(close(beta_binomial_log_marginal({2, 3}, 7, 20),
                                 -2.5376572151735277),
                           "marginal");
                  t.with(beta_binomial_predictive({9, 17}, 4), "beta_binomial_predictive gives a value", [&](const auto& p) {
                      t.expect(close(p[0], 0.2039914108879627) && close(p[4], 0.020841227737779442),
                               "predictive");
                  });
                  t.expect(!beta_binomial_posterior({0, 1}, 0, 1) &&
                               !beta_binomial_posterior({1, 1}, 2, 1),
                           "domain");
              })
        .test("gamma_families",
              [](TestContext& t) {
                  t.with(gamma_poisson_posterior({2, 1.5}, kCounts), "gamma_poisson_posterior gives a value", [&](const auto& post) {
                      t.expect(post.shape == 16 && post.rate == 6.5, "Poisson posterior");
                      t.expect(close(gamma_poisson_log_marginal({2, 1.5}, kCounts),
                                     -11.689085453287476),
                               "Poisson marginal");
                      t.expect(close(gamma_poisson_predictive(post, 3), 0.1959475603246316),
                               "negative binomial");
                  });
                  t.with(gamma_exponential_posterior({2, 1.5}, kData), "gamma_exponential_posterior gives a value", [&](const auto& e) {
                      t.expect(e.shape == 7 && close(e.rate, 8.2), "exponential posterior");
                      t.expect(close(gamma_exponential_log_marginal({2, 1.5}, kData),
                                     -7.338757651665022),
                               "exponential marginal");
                      t.expect(close(gamma_exponential_predictive(e, 0.8),
                                     0.40537310471888416),
                               "Lomax");
                      t.with(gamma_credible_interval(e, 0.9), "gamma_credible_interval gives a value", [&](const auto& i) {
                          t.expect(close(i.lower, 0.4006482551091062) &&
                                       close(i.upper, 1.444194591758572),
                                   "interval");
                      });
                  });
              })
        .test("normal_families",
              [](TestContext& t) {
                  t.expect(close(normal_mean_log_marginal({1, 0.5}, 2.0, kData),
                                 -7.540247947753612),
                           "known variance marginal");
                  t.with(normal_mean_posterior({1, 0.5}, 2.0, kData), "normal_mean_posterior gives a value", [&](const auto& m) {
                      // precision 1/0.5 + 5/2 = 4.5
                      t.expect(close(m.variance, 1 / 4.5) && close(m.mean, (2 + 6.7 / 2) / 4.5),
                               "posterior");
                      t.expect_that(normal_mean_predictive(m, 2.0), [&](const auto& value) { return close(value.variance, 2 + 1 / 4.5); }, "predictive");
                  });
                  const NormalInverseGamma prior{0.5, 2, 3, 4};
                  t.expect(close(normal_inverse_gamma_log_marginal(prior, kData),
                                 -7.643027046553074),
                           "multivariate t");
                  t.with(normal_inverse_gamma_posterior(prior, kData), "normal_inverse_gamma_posterior gives a value", [&](const auto& p) {
                      t.expect(close(p.mean, 1.1) && p.kappa == 7 && p.shape == 5.5 &&
                                   close(p.scale, 5.99),
                               "normal inverse gamma");
                      t.with(normal_inverse_gamma_predictive(p), "normal_inverse_gamma_predictive gives a value", [&](const auto& s) {
                          t.with(student_credible_interval(s, 0.95), "student_credible_interval gives a value", [&](const auto& i) {
                              t.expect(close(i.lower, -1.3555294905578092) &&
                                           close(i.upper, 3.5555294905578094),
                                       "Student interval");
                          });
                      });
                      t.expect_that(normal_inverse_gamma_mean(p), [&](const auto& value) { return close(value.scale, std::sqrt(5.99 / 5.5 / 7)); }, "mean marginal");
                  });
                  t.with(normal_credible_interval({1, 4}, 0.99), "normal_credible_interval gives a value", [&](const auto& n) {
                      t.expect(close(n.lower, -4.151658607097802) &&
                                   close(n.upper, 6.151658607097801),
                               "normal interval");
                  });
              })
        .test("large_parameters",
              [](TestContext& t) {
                  // mpmath, 60 digits.
                  const auto is = [&](const Result<double>& v, double expected, std::string_view what) {
                      t.expect(v && close(*v, expected, 1e-13), what);
                  };
                  is(beta_binomial_log_marginal({9e7, 9e7}, 5, 10), -1.402042745865807, "beta binomial");
                  is(gamma_poisson_predictive({9e7, 9e7}, 3), 0.06131324053586949, "Poisson");
                  is(gamma_exponential_log_marginal({9e7, 9e7}, std::vector<double>{1, 2}),
                     -3.0000000055555556, "exponential");
                  is(dirichlet_multinomial_log_marginal(std::vector<double>{3e7, 3e7, 3e7},
                                                        std::vector<std::int64_t>{1, 2, 3}),
                     -2.497329203119891, "Dirichlet");
                  is(normal_inverse_gamma_log_marginal({0, 99999990.0, 1e7, 1e7},
                                                       std::vector<double>{1, 2}),
                     -4.33787696890937, "normal inverse gamma");
                  // A vague prior far away leaves the mean of the data.
                  const auto m = normal_mean_posterior({1e20, 1e60}, 1.0, std::vector<double>{5.0});
                  t.expect(m && m->mean == 5.0 && m->variance == 1.0, "vague normal prior");
                  const auto g = normal_inverse_gamma_posterior({1e18, 1e-30, 2, 3},
                                                                std::vector<double>{5, 7});
                  t.expect(g && close(g->mean, 6.0000000000005, 1e-14), "vague joint prior");
                  const auto p = normal_mean_posterior({1.0, 1e-200}, 1e200, std::vector<double>{5.0});
                  t.expect(p && p->mean == 1.0 && p->variance == 1e-200, "certain prior");
                  // SciPy isf(5e-13).
                  const auto c = gamma_credible_interval({2, 3}, 1.0 - 1e-12);
                  t.expect(c && close(c->upper, 10.605026179929096, 1e-9), "far upper end");
              })
        .test("dirichlet_multinomial",
              [](TestContext& t) {
                  const std::vector<double> prior{1, 2, 0.5};
                  const std::vector<std::int64_t> counts{2, 3, 1};
                  t.expect(dirichlet_multinomial_posterior(prior, counts) ==
                               std::vector<double>{3, 5, 1.5},
                           "posterior");
                  t.expect(close(dirichlet_multinomial_log_marginal(prior, counts),
                                 -3.215961425880147),
                           "marginal");
              })
        .run();
}
