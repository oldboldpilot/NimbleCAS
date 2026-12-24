// Known-answer tests for nimblecas.survival.
// @author Olumuyiwa Oluwasanmi
//
// References: NumPy 2 and SciPy 1.16 on the data below (scipy.stats.ecdf and logrank;
// scipy.optimize on the partial and Weibull likelihoods written out directly, with numerical
// second derivatives for the standard errors).

import std;
import nimblecas.core;
import nimblecas.statbase;
import nimblecas.survival;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Values = std::vector<double>;

auto close(double a, double b, double tolerance = 1e-9) -> bool {
    return std::abs(a - b) <= tolerance * std::abs(b) + 1e-12;
}

const Values kTimes {6.0, 7.0, 3.0, 2.0, 12.0, 10.0, 1.0, 3.0, 24.0, 4.0, 4.0, 3.0, 1.0, 4.0, 1.0, 4.0, 2.0, 5.0, 1.0, 24.0, 5.0, 7.0, 1.0, 6.0, 1.0, 3.0, 1.0, 9.0, 12.0, 1.0};
const std::vector<int> kEvents {0, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1, 1, 0, 0, 1, 1, 1, 1, 0, 1};
const std::vector<Values> kX{
    {-0.65, -0.17},
    {1.66, 0.66},
    {-1.64, -0.01},
    {-0.62, 0.15},
    {-1.61, 0.24},
    {0.24, 1.58},
    {0.32, 0.51},
    {-1.49, 2.25},
    {-1.92, 1.1},
    {-0.33, -0.88},
    {-0.66, -0.67},
    {0.38, -0.11},
    {1.48, -1.83},
    {-0.0, -0.89},
    {0.78, -2.12},
    {-0.34, 0.21},
    {-1.48, 0.99},
    {0.18, 1.01},
    {0.96, -0.98},
    {-0.8, -0.2},
    {0.75, 0.85},
    {-0.71, -0.61},
    {-0.8, -0.58},
    {-0.24, -0.13},
    {2.06, -0.51},
    {-0.29, 0.46},
    {-0.95, -0.37},
    {0.01, 0.77},
    {-1.32, 1.37},
    {-0.35, 0.17}};

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.survival")
        .test("kaplan_meier_and_nelson_aalen",
              [](TestContext& t) {
                  t.with(kaplan_meier(kTimes, kEvents), "kaplan_meier gives a value", [&](const auto& s) {
                      const auto& k = s.steps[3];
                      t.expect(k.time == 4 && k.at_risk == 16 && k.events == 2, "counts");
                      t.expect(close(k.estimate, 0.5409090909090909) &&
                                   close(k.variance, 0.00896206642875031),
                               "estimate and Greenwood");
                      t.expect(close(k.lower, 0.34168055673191927) &&
                                   close(k.upper, 0.7035356991610993),
                               "log-log interval");
                      t.expect(close(s.steps.back().estimate, 0.14086174242424243) &&
                                   close(s.steps.back().variance, 0.01234764706084362),
                               "last step");
                      t.expect(s.median == 5.0, "median");
                  });
                  t.with(nelson_aalen(kTimes, kEvents), "nelson_aalen gives a value", [&](const auto& h) {
                      t.expect(close(h.steps[3].estimate, 0.5659090909090909) &&
                                   close(h.steps[3].variance, 0.026111398071625345),
                               "Nelson-Aalen");
                  });
                  t.expect(!kaplan_meier(Values{1, 2}, std::vector<int>{0, 0}), "no events");
                  t.expect(!kaplan_meier(Values{-1}, std::vector<int>{1}), "negative time");
              })
        .test("log_rank",
              [](TestContext& t) {
                  std::vector<std::size_t> three;
                  std::vector<std::size_t> two;
                  for (std::size_t i = 0; i < kTimes.size(); ++i) {
                      three.push_back(i % 3);
                      two.push_back(kX[i][0] > 0 ? 1 : 0);
                  }
                  t.with(log_rank(kTimes, kEvents, three), "log_rank gives a value", [&](const auto& a) {
                      t.expect(close(a.chi_square, 0.5539887560498776) && a.df == 2 &&
                                   close(a.p_value, 0.758058758885966) &&
                                   close(a.expected[1], 7.4348484848484855),
                               "three groups");
                  });
                  t.with(log_rank(kTimes, kEvents, two), "log_rank gives a value", [&](const auto& b) {
                      t.expect(close(b.chi_square, 2.2215787563478466) &&
                                   close(b.p_value, 0.13609382950691884),
                               "two groups");
                  });
              })
        .test("cox",
              [](TestContext& t) {
                  t.with(RealMatrix::from_rows(kX), "from_rows gives a value", [&](const auto& x) {
                      const auto check = [&](CoxTies ties, const Values& beta, const Values& se,
                                             double value, double null, double hazard) {
                          const auto f = fit_cox(kTimes, kEvents, x, ties);
                          if (!f) {
                              t.expect(false, to_string_view(f.error()));
                              return;
                          }
                          for (std::size_t j = 0; j < 2; ++j) {
                              t.expect(close(f->coefficients[j], beta[j], 1e-6), "coefficient");
                              t.expect(close(f->standard_errors[j], se[j], 1e-4), "error");
                          }
                          t.expect(close(f->log_likelihood, value) &&
                                       close(f->null_log_likelihood, null),
                                   "likelihoods");
                          t.expect(close(f->baseline_hazard.back(), hazard, 1e-6), "baseline");
                      };
                      check(CoxTies::efron, {0.620367992682691, -0.8413249420022566}, {0.2566851066141549, 0.2974549858040734}, -44.52801176574706, -51.71331403886769, 3.080370082250962);
                      check(CoxTies::breslow, {0.5156793097482893, -0.7090139232449647}, {0.2527624744886444, 0.290619287244987}, -47.11065379823707, -52.73524649455477, 2.7280527798999747);
                  });
                  t.expect_that(RealMatrix::from_rows({{3}, {2}, {1}}), [&](const auto& value) {
                      return !fit_cox(Values{1, 2, 3}, std::vector<int>{1, 1, 1}, value);
                  }, "monotone likelihood");
                  t.expect_that(RealMatrix::from_rows({{1}, {1}}), [&](const auto& value) {
                      return !fit_cox(Values{1, 2}, std::vector<int>{1, 1}, value);
                  }, "constant covariate");
                  // mpmath: the largest predictors leave the risk set first.
                  t.with(RealMatrix::from_rows({{900}, {800}, {0}, {-5}, {3}, {1}}), "from_rows gives a value", [&](const auto& value) {
                      const auto wide = cox_log_likelihood(
                          Values{1, 2, 3, 4, 5, 6}, std::vector<int>(6, 1),
                          value, Values{1.0});
                      t.expect(wide && close(*wide, -11.424280494045327, 1e-12), "predictors 900 apart");
                  });
              })
        .test("parametric",
              [](TestContext& t) {
                  t.with(fit_exponential_survival(kTimes, kEvents), "fit_exponential_survival gives a value", [&](const auto& e) {
                      t.expect(close(e.rate, 0.11377245508982035) &&
                                   close(e.log_likelihood, -60.29754183175598),
                               "exponential");
                  });
                  t.with(fit_weibull(kTimes, kEvents), "fit_weibull gives a value", [&](const auto& w) {
                      t.expect(close(w.shape, 0.9484468200461327, 1e-7) &&
                                   close(w.scale, 8.813301592996606, 1e-7) &&
                                   close(w.log_likelihood, -60.25097661572572, 1e-9),
                               "Weibull");
                      t.expect(close(w.shape_error, 0.16691898526125004, 1e-4) &&
                                   close(w.scale_error, 2.1347602188873784, 1e-4),
                               "Weibull errors");
                  });
                  t.expect(!fit_weibull(Values{2, 2}, std::vector<int>{1, 1}), "degenerate");
              })
        .run();
}
