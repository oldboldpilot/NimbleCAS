// Known-answer tests for nimblecas.timeseries.
// @author Olumuyiwa Oluwasanmi
//
// References, computed with NumPy and SciPy 1.16 on the data below: dense multivariate normal
// likelihoods and conditional Gaussian forecasts built from psi weights for ARIMA and the
// structural models (maximized by Nelder-Mead); a direct recursion for GARCH and Holt-Winters;
// least squares for the unit root regressions and the VAR. The Dickey-Fuller and KPSS
// critical values were checked by Monte Carlo (T = 100 and 1000).

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.statbase;
import nimblecas.testing;
import nimblecas.timeseries;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Values = std::vector<double>;

auto close(const Result<double>& a, const Result<double>& b, double tolerance = 1e-9) -> bool {
    return zip_results(a, b).transform(unpacked([&](double x, double y) { return std::abs(x - y) <= tolerance * std::abs(y) + 1e-12; })).value_or(false);
}

auto all_close(const Result<Values>& a, const Values& b, double tolerance = 1e-9) -> bool {
    return a.transform([&](const Values& value) { return value.size() == b.size() && std::ranges::equal(value, b, [tolerance](double x, double y) {
               return close(x, y, tolerance);
           }); }).value_or(false);
}

// ARMA(1,1), phi 0.6, theta 0.4, mean 2.
const Values kArma{
    3.373, 4.593, 3.535, 2.419, 1.605, 2.122, 2.245, 2.871, 0.974, 2.212, 2.657, 3.036, 2.757,
    2.021, 2.324, 3.204, 2.85, 2.276, 2.79, 1.878, 0.064, 0.628, 0.664, -0.99, -1.376, -0.819,
    -1.072, -1.813, -0.848, 1.203, 1.648, 0.952, 1.459, 2.546, 2.315, 2.613, 3.629, 3.187, 1.816,
    1.912, 2.334, 3.398, 1.994, 0.821, 0.19, -1.155, -0.46, 1.102, 0.934, 2.45, 3.646, 3.944,
    3.819, 4.208, 2.375, 2.306, 3.032, 1.093, 1.096, 1.346, 2.289, 2.047, 1.834, 2.236, 1.403,
    1.89, 2.068, 2.491, 1.97, 2.859, 3.555, 2.997, 3.159, 4.208, 5.62, 3.315, 3.043, 3.444,
    2.958, 1.531, 2.573, 1.585, 1.813, 3.417, 1.771, 0.92, -0.078, 0.474, 2.696, 5.047, 2.859,
    1.229, 2.011, 3.868, 4.173, 2.726, 2.435, 2.363, 2.007, 1.188};

// GARCH(1,1), omega 0.1, alpha 0.15, beta 0.75.
const Values kGarch{
    0.3873, 0.2876, -0.0814, -0.1823, -1.0052, -0.4098, 0.9787, -0.1636, -1.1669, 1.1913, 0.5060,
    1.9106, 0.0703, -0.4724, -1.3884, 1.3751, 2.8064, -1.2110, -0.9041, 0.7743, -1.0016, -0.3134,
    -0.3704, 0.1882, 0.9952, 0.0206, 0.7965, -0.3657, 0.2721, -1.6943, -1.4510, 0.8598, -0.6150,
    0.5715, 0.5080, 1.1803, 0.7730, 0.9484, -0.1052, -0.6115, -0.6256, -0.4104, -0.9149, -0.4636,
    -0.0758, 0.1955, -0.2532, -1.3983, -0.0642, 0.1876, 0.8573, 0.4761, -0.5161, -0.5710, 1.5776,
    0.7317, 1.7196, 2.3373, -1.1046, 0.4949, 0.5371, 0.6064, 0.5515, 0.1941, 0.1555, -1.2586,
    -0.1537, -0.6481, 0.1075, -0.3760, 0.4816, 0.6289, 0.2394, 0.2365, 0.0675, -0.3156, -0.1149,
    -0.3389, 0.2654, 0.0096, 0.3883, -0.8984, 0.6667, -0.5857, -0.5658, -0.1521, -0.4172, 0.2134,
    -0.4100, -0.7620, -0.6374, 1.0050, 0.0368, -0.9185, 0.0070, -1.2232, 1.5886, -1.5766, 0.5406,
    0.5702, -1.4309, 0.3203, 0.9813, 0.4607, 0.2421, 0.8240, 0.1409, 0.2771, -0.0998, 0.4756,
    -0.7038, 0.6100, -0.3917, -0.8261, 0.2905, 1.2973, 0.8563, -0.4625, 0.5987, -0.3815, -0.1001,
    0.0687, -1.7075, 0.1862, -0.9287, -0.6390, -1.3112, -1.4790, -1.0078, 0.8692, 1.7028,
    -0.0289, 1.1393, -0.2783, -1.8588, 0.1727, 0.4674, -0.4194, 0.2778, 0.4942, -0.7200, -1.2350,
    -0.2044, -0.1823, -0.2875, 0.7716, 1.3885, -0.3897, 0.6168, 0.8101, 0.6194, 0.8909, -0.3397,
    0.6138, 1.6606, 0.8110, -0.6081, 0.5692, 1.1337, 0.3496, -0.5013, 1.3197, -1.1921, 0.5023,
    -0.0152, -1.0429, 1.1148, 0.3324, -1.0446, 0.5596, -0.3850, -1.6133, -0.6990, 0.2563, 0.5753,
    0.1447, 0.0371, 0.3662, -0.1601, 0.8613, 0.1164, 0.2203, 0.3932, -0.7620, -0.5386, 1.1602,
    0.2873, -0.2301, 0.2656, -0.3618, 0.2053, -0.4772, 0.1989, -1.1105, 1.0784, -0.4492, -1.3281,
    -0.2116, -0.3270, 0.1274, -0.9065, 0.3309, 2.8904, -1.7299, 0.4682, -0.3898, 0.2199, -1.8871,
    -1.3849, 0.5580, -0.0430, 1.6669, -0.8024, 0.1886, 2.8866, -1.1058, -1.2287, -0.0460,
    -0.0524, 0.9009, 0.1344, -0.7218, 0.1961, 2.2867, 1.5302, -3.4492, -0.2475, -1.3520, 0.9155,
    -0.2356, 2.3632, 1.3363, 1.2313, 0.2476, -0.0482, 0.3685, 1.2954, 0.5609, -0.3465, 1.1743,
    0.1866, -0.0700, -0.6669, -0.4733, -0.5160, -2.2225, 1.1665, 0.6437, -0.2278, 1.0225, 0.4322,
    0.3442, -2.1595, -0.2728, 0.5680, 1.6119, 2.0507, 1.8382, -1.5814, -3.0014, 0.9631, 0.0426,
    1.3208, -0.1677, 0.2632, -1.6338, 0.5282, -0.4842, 0.3541, 0.4325, -0.1044, 0.2644, -0.0108,
    0.5755, 0.3823, -0.4085, -0.4332, 1.2760, -0.0877, 0.8061, 0.3274, -0.4498, -0.5836, 0.0935,
    0.1914, 0.4441, -0.9149, -0.4670, -0.0732, 1.1842, -2.0038, 0.4895, -0.5581, 0.4200, -0.4502,
    0.3175, 1.2939, 0.3292, 0.3789, 0.3108};

// Level, trend 0.3 and a period of 4.
const Values kSeason{
    11.62, 9.57, 7.5, 12.49, 13.18, 10.39, 9.18, 14.08, 14.14, 12.43, 10.49, 15.93, 15.9, 12.85,
    10.99, 16.36, 17.27, 14.16, 11.66, 17.68, 17.29, 15.38, 13.0, 18.27, 19.26, 16.46, 13.97,
    20.47, 21.48, 16.96, 16.91, 20.96};

// y1 depends on lagged y2.
const std::vector<Values> kVar{
    {0.0, 0.0}, {-1.445, 1.299}, {0.29, -0.362}, {-0.277, -1.625}, {-1.136, 0.449}, {-2.104,
    -0.302}, {-1.026, 0.958}, {1.22, -0.17}, {-0.199, 0.399}, {-0.303, -0.19}, {0.853, 1.633},
    {1.345, 0.298}, {1.363, -1.798}, {-0.056, -1.6}, {1.721, 0.24}, {1.098, -0.122}, {-2.015,
    0.676}, {0.892, -0.526}, {0.919, 0.565}, {-0.863, 1.105}, {1.366, 0.56}, {0.844, 0.956},
    {-0.737, 0.38}, {0.838, -1.128}, {0.96, -0.757}, {-1.903, -0.333}, {-2.057, 0.219}, {-2.113,
    1.116}, {-1.349, 0.691}, {-0.992, -0.116}, {0.65, 0.181}, {0.002, -1.197}, {0.682, 0.374},
    {0.164, 0.355}, {-0.805, -0.908}, {-1.592, 0.081}, {-0.468, -0.721}, {0.215, 0.568}, {0.508,
    1.209}, {0.45, 0.25}, {0.798, 0.041}, {1.209, -1.24}, {1.534, -1.153}, {0.141, -1.724},
    {-0.019, 0.757}, {1.364, 1.06}, {-0.451, -0.464}, {-0.874, -1.074}, {0.256, -0.138}, {0.049,
    0.446}, {-0.749, -0.774}, {-1.566, 0.265}, {-0.335, 0.658}, {1.174, -1.16}, {-0.438, -0.2},
    {-1.648, -0.592}, {-0.047, 0.925}, {1.423, 0.321}, {0.628, 1.176}, {0.412, 0.691}};

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.timeseries")
        .test("correlations",
              [](TestContext& t) {
                  // 1 2 3 4: deviations -1.5 -0.5 0.5 1.5.
                  const Values x{1, 2, 3, 4};
                  t.expect(all_close(sample_autocovariance(x, 3),
                                     {1.25, 0.3125, -0.375, -0.5625}),
                           "autocovariance");
                  t.expect(all_close(sample_acf(x, 2), {1, 0.25, -0.3}), "acf");
                  t.with(sample_pacf(x, 2), "sample_pacf gives a value", [&](const auto& pacf) {
                      t.expect(close(pacf[1], 0.25) &&
                                   close(pacf[2], (-0.3 - 0.0625) / (1 - 0.0625)),
                               "pacf");
                  });
                  t.expect(!sample_acf(Values{2, 2, 2}, 1), "constant");
                  // Fractions from exact sums; the level is a power of 2, so that the data are exact.
                  Values high{3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5, 8, 9, 7, 9};
                  for (double& v : high) {
                      v += 0x1p52;
                  }
                  t.expect(all_close(sample_acf(high, 2), {1, 0.25938743038981704, 0.17629276054097054}, 1e-14),
                           "a level far above the variation");
                  t.expect(!levinson_durbin(Values{1, 2}), "not positive definite");
                  t.with(yule_walker_fit(kArma, 3), "yule_walker_fit gives a value", [&](const auto& yw) {
                      t.expect(all_close(yw.coefficients,
                                         {0.9183974486026876, -0.38557831572735046,
                                          0.2174368613777292}),
                               "Yule-Walker");
                  });
                  t.with(ljung_box(kArma, 10, 1), "ljung_box gives a value", [&](const auto& lb) {
                      t.expect(close(lb.statistic, 114.00441962968512) && lb.df == 9 &&
                                   close(lb.p_value, 2.2451258040364562e-20, 1e-8),
                               "Ljung-Box");
                  });
              })
        .test("arima_likelihood_and_fit",
              [](TestContext& t) {
                  const ArimaOrder order{.p = 2, .q = 1, .include_mean = true};
                  const ArimaCoefficients c{.ar = {0.5, -0.2}, .ma = {0.3}, .seasonal_ar = {},
                                            .seasonal_ma = {}, .mean = 1.5, .variance = 1.3};
                  t.expect(close(arima_log_likelihood(kArma, order, c),
                                 -145.2455140615974),
                           "exact likelihood");
                  const auto check = [&](std::size_t p, std::size_t q, const Values& expected,
                                         double variance, double log_likelihood) {
                      const auto f =
                          fit_arima(kArma, {.p = p, .q = q, .include_mean = true});
                      if (!f) {
                          t.expect(false, to_string_view(f.error()));
                          return;
                      }
                      Values got = f->coefficients.ar;
                      got.insert(got.end(), f->coefficients.ma.begin(), f->coefficients.ma.end());
                      got.push_back(f->coefficients.mean);
                      t.expect(all_close(got, expected, 1e-5), "coefficients");
                      t.expect(close(f->coefficients.variance, variance, 1e-5) &&
                                   close(f->log_likelihood, log_likelihood, 1e-9),
                               "variance and likelihood");
                      t.expect(f->standard_errors.size() == expected.size(), "errors");
                  };
                  check(1, 0, {0.7348944400760175, 2.0898404352147995}, 0.8979987419941692,
                        -136.90286305299463);
                  check(1, 1, {0.5591520516458635, 0.39338555876688386, 2.072102597053988},
                        0.840326235109384, -133.6659382271567);
                  check(0, 2, {0.9623832810007125, 0.38421227043721207, 2.070172072264899},
                        0.8725675012272356, -135.56803801499515);
                  t.expect(!arima_log_likelihood(kArma, {.p = 1},
                                                 {.ar = {1.1}, .ma = {}, .seasonal_ar = {},
                                                  .seasonal_ma = {}}),
                           "explosive");
                  t.expect(!fit_arima(Values(30, 1.0), {.p = 1}), "constant");
              })
        .test("arima_seasonal_and_forecast",
              [](TestContext& t) {
                  // A seasonal MA(1) of period 4 is an MA(4) with three zeros.
                  const ArimaCoefficients seasonal{.ar = {}, .ma = {}, .seasonal_ar = {},
                                                   .seasonal_ma = {0.5}, .mean = 2.0};
                  const ArimaCoefficients plain{.ar = {}, .ma = {0, 0, 0, 0.5},
                                                .seasonal_ar = {}, .seasonal_ma = {},
                                                .mean = 2.0};
                  t.expect(close(arima_log_likelihood(
                                     kArma, {.seasonal_q = 1, .period = 4, .include_mean = true},
                                     seasonal)
                                     ,
                                 arima_log_likelihood(kArma, {.q = 4, .include_mean = true}, plain)
                                     ),
                           "seasonal");
                  const auto f = arima_forecast(
                      kArma, {.p = 1, .d = 1, .q = 1},
                      {.ar = {0.5}, .ma = {0.3}, .seasonal_ar = {}, .seasonal_ma = {},
                       .variance = 1.2},
                      4);
                  if (!f) {
                      t.expect(false, "forecast");
                      return;
                  }
                  t.expect(all_close(f->variance, {1.2, 5.088, 10.896, 17.808}), "variances");
                  t.expect(all_close(f->mean, {0.6102755114913059, 0.32141326723695884, 0.17698214510978527, 0.10476658404619843}), "means");
              })
        .test("garch",
              [](TestContext& t) {
                  const auto f = garch_filter(
                      kGarch, {.mean = 0.05, .omega = 0.2, .alpha = {0.1}, .beta = {0.7}});
                  t.expect(f && close(f->log_likelihood, -396.46772396957624), "likelihood");
                  const auto g = fit_garch(kGarch, 1, 1);
                  if (!g) {
                      t.expect(false, to_string_view(g.error()));
                      return;
                  }
                  const auto& c = g->coefficients;
                  t.expect(close(g->log_likelihood, -394.500257209045, 1e-8) &&
                               close(c.mean, 0.042443423051201606, 1e-3) &&
                               close(c.omega, 0.11466102167403508, 1e-3) &&
                               close(c.alpha[0], 0.1309861244692287, 1e-3) &&
                               close(c.beta[0], 0.7384461348328875, 1e-3),
                           "quasi maximum likelihood");
                  const GarchCoefficients k{.omega = 0.1, .alpha = {0.1}, .beta = {0.8}};
                  t.with(garch_forecast(kGarch, k, 3), "garch_forecast gives a value", [&](const auto& ahead) {
                      t.expect(close(ahead[1], 0.1 + 0.9 * ahead[0]) &&
                                   close(ahead[2], 0.1 + 0.9 * ahead[1]),
                               "forecast recursion");
                  });
                  t.expect(!garch_filter(kGarch, {.omega = 0.0, .alpha = {0.1}, .beta = {}}),
                           "omega");
              })
        .test("exponential_smoothing",
              [](TestContext& t) {
                  SmoothingSpec spec{.trend = true, .seasonality = Seasonality::additive,
                                     .period = 4, .alpha = 0.3, .beta = 0.1, .gamma = 0.2};
                  t.with(exponential_smoothing(kSeason, spec), "exponential_smoothing gives a value", [&](const auto& a) {
                      t.expect(close(a.sum_squared_errors, 13.754264260887478) &&
                                   all_close(smoothing_forecast(a, 5), {21.69686156043567, 18.994897988084013, 17.340795664500494, 22.697084479089565, 22.96847740883259}),
                               "additive");
                  });
                  spec.seasonality = Seasonality::multiplicative;
                  t.with(exponential_smoothing(kSeason, spec), "exponential_smoothing gives a value", [&](const auto& m) {
                      t.expect(close(m.sum_squared_errors, 28.219933103055943) &&
                                   all_close(smoothing_forecast(m, 5), {22.853252306126613, 18.9741542446346, 16.06662772725286, 23.865980078227466, 24.384561472177566}),
                               "multiplicative");
                  });
                  const auto best = exponential_smoothing(
                      kSeason,
                      {.trend = true, .seasonality = Seasonality::additive, .period = 4,
                       .alpha = {}, .beta = {}, .gamma = {}});
                  t.expect(best && close(best->sum_squared_errors, 12.023077236199772, 1e-6),
                           "optimized");
                  // Level 2, then 3, then 3.
                  t.with(exponential_smoothing(
                                     Values{2, 4, 3},
                                     {.alpha = 0.5, .beta = {}, .gamma = {}}), "exponential_smoothing gives a value", [&](const auto& s) {
                      t.expect(s.fitted == Values{2, 3} && s.level == 3, "simple");
                  });
              })
        .test("unit_roots",
              [](TestContext& t) {
                  const std::array<double, 3> expected{-1.8046737843810001, -3.2175405684679905, -3.387179969805485};
                  const std::array<Deterministic, 3> terms{
                      Deterministic::none, Deterministic::constant, Deterministic::trend};
                  for (std::size_t i = 0; i < 3; ++i) {
                      t.with(adf_test(kArma, 2, terms.at(i)), "adf_test gives a value", [&](const auto& r) {
                          t.expect(close(r.statistic, expected.at(i)), "statistic");
                      });
                  }
                  t.with(adf_test(kArma, 2), "adf_test gives a value", [&](const auto& r) {
                      // MacKinnon's surface at T = 97.
                      t.expect(close(r.critical_5,
                                     -2.86154 - 2.8903 / 97 - 4.234 / 9409 - 40.040 / 912673),
                               "critical value");
                  });
                  t.expect_that(zip_results(kpss_test(kArma, Deterministic::constant, 4), kpss_test(kArma, Deterministic::trend, 4)), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return close(first.statistic, 0.23326105264871078) && close(second.statistic, 0.09767725428400217);
                  }, "KPSS");
                  t.expect_that(kpss_test(kArma), [&](const auto& value) { return value.lags == 4; }, "default lags");
                  t.expect(!kpss_test(Values{1, 2, 3, 4, 5}, Deterministic::trend),
                           "exact trend");
              })
        .test("vector_autoregression",
              [](TestContext& t) {
                  t.with(RealMatrix::from_rows(kVar), "from_rows gives a value", [&](const auto& data) {
                      t.with(fit_var(data, 2), "fit_var gives a value", [&](const auto& f) {
                          t.expect(close(f.intercept[0], -0.003685060757616963) &&
                                       close(f.coefficients[0].at(0, 1), 0.1891479264250796) &&
                                       close(f.coefficients[1].at(1, 1), -0.17918681559889965),
                                   "coefficients");
                          t.expect(close(f.covariance.at(0, 1), -0.05509905942466745) &&
                                       close(f.log_likelihood, -149.60704015432347) &&
                                       close(f.aic, -0.17206309301443323),
                                   "covariance and likelihood");
                          t.with(var_forecast(data, f, 3), "var_forecast gives a value", [&](const auto& ahead) {
                              t.expect(close(ahead.mean.at(2, 0), -0.09191505935845776) &&
                                           close(ahead.mean.at(2, 1), -0.03419642221070371) &&
                                           close(ahead.mean_square[2].at(0, 0), 1.2253794676578864),
                                       "forecast");
                          });
                      });
                      const std::vector<std::size_t> first{0};
                      const std::vector<std::size_t> second{1};
                      t.with(zip_results(granger_causality(data, 2, 0, second), granger_causality(data, 2, 1, first)), "granger_causality gives a value", [&](const auto& made) {
                          const auto& [a, b] = made;
                          t.expect(close(a.f, 0.6651141412006208) &&
                                       close(a.p_value, 0.5184537304640899) &&
                                       close(b.f, 1.2949125870184583) &&
                                       close(b.p_value, 0.28244564104041087),
                                   "Granger");
                      });
                  });
              })
        .test("decomposition",
              [](TestContext& t) {
                  // A line plus a fixed pattern that sums to zero is recovered.
                  Values y;
                  for (std::size_t i = 0; i < 48; ++i) {
                      const Values pattern{3, -1, -2, 0};
                      y.push_back(1.0 + 0.5 * static_cast<double>(i) + pattern.at(i % 4));
                  }
                  t.with(stl_decompose(y, {.period = 4}), "stl_decompose gives a value", [&](const auto& d) {
                      for (std::size_t i = 0; i < y.size(); ++i) {
                          t.expect(std::abs(d.trend[i] - (1.0 + 0.5 * static_cast<double>(i))) <
                                           1e-9 &&
                                       std::abs(d.remainder[i]) < 1e-9,
                                   "line and pattern");
                      }
                  });
                  t.expect(!stl_decompose(y, {.period = 4, .seasonal_window = 4}), "even window");
              })
        .test("structural_models",
              [](TestContext& t) {
                  const auto a = structural_filter(kArma, StructuralModel::local_level,
                                                   {.observation = 0.8, .level = 0.5});
                  t.expect(a && close(a->log_likelihood, -151.46930748163788), "local level");
                  const auto b = structural_filter(
                      kArma, StructuralModel::local_linear_trend,
                      {.observation = 0.8, .level = 0.5, .slope = 0.1});
                  t.expect(b && close(b->log_likelihood, -161.8494122448041), "local trend");
                  const Values head(kArma.begin(), kArma.begin() + 6);
                  const auto s = structural_filter(head, StructuralModel::local_level,
                                                   {.observation = 0.8, .level = 0.5});
                  t.expect(s && all_close(s->level, {3.5749704798732633, 3.701202029794053, 3.2700598483361256, 2.6733300720882776, 2.2355565908956025, 2.1918809790126783}), "smoothed level");
                  const auto u = structural_filter(
                      head, StructuralModel::local_linear_trend,
                      {.observation = 0.8, .level = 0.5, .slope = 0.1});
                  t.expect(u && all_close(u->level, {3.892061516286906, 3.8711121078902697, 3.334100077389189, 2.63199620269834, 2.0739513494401463, 1.8437787462951514}, 1e-8) &&
                               all_close(u->slope, {-0.3453628560759526, -0.41024554561181586, -0.4497749381698262, -0.43883854342363215, -0.4040608867105259, -0.4040608867105258}, 1e-8),
                           "smoothed trend");
                  const auto f = fit_structural(kArma, StructuralModel::local_level);
                  t.expect(f && close(f->log_likelihood, -142.29484929228036, 1e-8) &&
                               close(f->variances.level, 1.0374506455919394, 1e-4) &&
                               f->variances.observation < 1e-6,
                           "maximum likelihood");
                  t.with(structural_forecast(
                                         Values{1, 3}, StructuralModel::local_level,
                                         {.observation = 1, .level = 1}, 2), "structural_forecast gives a value", [&](const auto& ahead) {
                      // After y0 = 1 (variance 1) and y1 = 3: gain 2/3, level 7/3.
                      t.expect(close(ahead.mean[0], 7.0 / 3) && close(ahead.variance[0], 8.0 / 3) &&
                                   close(ahead.variance[1], 11.0 / 3),
                               "forecast");
                  });
              })
        .run();
}
