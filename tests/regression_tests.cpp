// Known-answer tests for nimblecas.regression.
// @author Olumuyiwa Oluwasanmi
//
// References: GLM values by Fisher scoring in mpmath at 40 digits; one-way ANOVA, Tukey,
// studentized range and false discovery rate values from SciPy 1.16; two-way and repeated
// measures sums of squares by projection in NumPy; Dunnett probabilities by scipy.integrate;
// quantile regression from scipy.optimize.linprog; M-estimates by scipy.optimize.root; elastic
// net by L-BFGS-B on the split-variable form; Theil-Sen from scipy.stats.theilslopes.

import std;
import nimblecas.core;
import nimblecas.regression;
import nimblecas.statbase;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Values = std::vector<double>;

auto close(double a, const Result<double>& b, double tolerance = 1e-9) -> bool {
    return b.transform([&](double value) { return std::abs(a - value) <= tolerance * std::max(std::abs(value), 1e-3); }).value_or(false);
}

auto line(const Values& x) -> RealMatrix {
    RealMatrix m(x.size(), 2);
    for (std::size_t i = 0; i < x.size(); ++i) {
        m.set(i, 0, 1.0);
        m.set(i, 1, x[i]);
    }
    return m;
}

const Values kX{0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5};
const Values kBinary{0, 0, 0, 1, 0, 1, 0, 1, 1, 1};
const Values kCounts{2, 1, 4, 3, 6, 8, 7, 12, 15, 21};
const Values kGamma{9.1, 6.2, 4.4, 3.9, 3.1, 2.6, 2.5, 2.0, 1.9, 1.7};

struct Reference {
    double b0, b1, se0, se1, deviance, null_deviance, log_likelihood, pearson;
};

auto check(TestContext& t, const Values& y, GlmSpec spec, Reference r, std::string_view name)
    -> void {
    const auto fit = fit_glm(line(kX), y, spec);
    if (!fit) {
        t.expect(false, std::format("{}: {}", name, to_string_view(fit.error())));
        return;
    }
    t.expect(close(fit->coefficients[0], r.b0, 1e-8) && close(fit->coefficients[1], r.b1, 1e-8),
             std::format("{} coefficients {} {}", name, fit->coefficients[0],
                         fit->coefficients[1]));
    t.expect(close(fit->standard_errors[0], r.se0, 1e-7) &&
                 close(fit->standard_errors[1], r.se1, 1e-7),
             std::format("{} standard errors {} {}", name, fit->standard_errors[0],
                         fit->standard_errors[1]));
    t.expect(close(fit->deviance, r.deviance, 1e-9) &&
                 close(fit->null_deviance, r.null_deviance, 1e-9),
             std::format("{} deviances {} {}", name, fit->deviance, fit->null_deviance));
    t.expect(close(fit->log_likelihood, r.log_likelihood, 1e-9),
             std::format("{} log likelihood {}", name, fit->log_likelihood));
    t.expect(close(fit->pearson_chi_square, r.pearson, 1e-7),
             std::format("{} Pearson {}", name, fit->pearson_chi_square));
    t.expect(close(fit->aic, -2 * r.log_likelihood + 4) &&
                 close(fit->bic, -2 * r.log_likelihood + 2 * std::log(10.0)),
             std::format("{} AIC BIC", name));
    double leverage = 0.0;
    double squares = 0.0;
    for (std::size_t i = 0; i < y.size(); ++i) {
        leverage += fit->leverage[i];
        squares += fit->deviance_residuals[i] * fit->deviance_residuals[i];
    }
    t.expect(close(leverage, 2.0) && close(squares, r.deviance),
             std::format("{} leverage and residuals", name));
}

const SampleGroups kGroups{{6, 8, 4, 5, 3, 4}, {8, 12, 9, 11, 6, 8}, {13, 9, 11, 8, 7, 12}};

const Values kRx{1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12};
const Values kRy{2.9, 5.2, 6.8, 9.1, 11.0, 30.0, 15.2, 16.8, 19.1, 21.0, 22.9, 5.0};

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.regression")
        .test("glm_binomial",
              [](TestContext& t) {
                  check(t, kBinary, {GlmFamily::binomial, GlmLink::logit},
                        {-3.72188168470515, 1.35341152171096, 2.34793490878361, 0.79580975854587,
                         8.67022287466939, 13.8629436111989, -4.3351114373347, 7.59574980832993},
                        "logit");
                  check(t, kBinary, {GlmFamily::binomial, GlmLink::probit},
                        {-2.29419682151526, 0.834253389641911, 1.28537917209164,
                         0.431430785770773, 8.52717932742997, 13.8629436111989,
                         -4.26358966371498, 7.52523216262814},
                        "probit");
                  check(t, kBinary, {GlmFamily::binomial, GlmLink::cloglog},
                        {-3.18200956241942, 0.963957762811798, 1.78874831137795,
                         0.521144994073095, 8.52028105045408, 13.8629436111989,
                         -4.26014052522704, 7.46274741869482},
                        "cloglog");
                  const Values trials{10, 12, 9, 15, 11, 8, 14, 10, 13, 12};
                  const Values successes{1, 2, 2, 6, 5, 4, 9, 7, 11, 11};
                  Values proportions;
                  for (std::size_t i = 0; i < trials.size(); ++i) {
                      proportions.push_back(successes[i] / trials[i]);
                  }
                  check(t, proportions,
                        {.family = GlmFamily::binomial, .link = GlmLink::logit, .weights = trials},
                        {-2.50176199392795, 0.909286377036499, 0.542937110194823,
                         0.178377431793562, 0.76614458756914, 36.2007875213662,
                         -13.0748915797215, 0.770479817491919},
                        "grouped logit");
              })
        .test("glm_counts",
              [](TestContext& t) {
                  check(t, kCounts, {GlmFamily::poisson, GlmLink::log},
                        {0.23348957123961, 0.557084115085946, 0.370041506111079,
                         0.0934540924910398, 2.30526089287579, 44.6544297432279,
                         -19.1818583103953, 2.1585938156001},
                        "poisson log");
                  check(t, kCounts, {GlmFamily::poisson, GlmLink::identity},
                        {-0.569764292526382, 3.07991428819141, 0.993079230844908,
                         0.49993840510176, 7.32539936854039, 44.6544297432279,
                         -21.6919275482276, 7.23495151725627},
                        "poisson identity");
                  check(t, kCounts,
                        {.family = GlmFamily::negative_binomial, .link = GlmLink::log, .shape = 2.0},
                        {0.225711904844479, 0.559608444265613, 0.637498563194692,
                         0.190513500231133, 0.868927899525229, 9.97038850232048,
                         -25.8264605020392, 0.761635853358678},
                        "negative binomial");
                  Values offset;
                  for (std::size_t i = 0; i < kX.size(); ++i) {
                      offset.push_back(std::log(1.0 + static_cast<double>(i % 3)));
                  }
                  const auto fit = fit_glm(
                      line(kX), kCounts,
                      {.family = GlmFamily::poisson, .link = GlmLink::log, .offset = offset});
                  t.expect(fit && close(fit->coefficients[0], -0.614040257673109, 1e-8) &&
                               close(fit->coefficients[1], 0.615441717581842, 1e-8) &&
                               close(fit->deviance, 15.7691863241755),
                           "offset");
                  const auto predicted =
                      glm_predict(line({6.0}), Values{0.23348957123961, 0.557084115085946},
                                  GlmLink::log);
                  t.expect(predicted && close(predicted->front(),
                                              std::exp(0.23348957123961 + 6 * 0.557084115085946)),
                           "predict");
              })
        .test("glm_nearly_separated",
              [](TestContext& t) {
                  // Barely overlapping classes: the estimate exists and is very large.
                  // mpmath Newton at 40 digits.
                  const auto first = fit_glm(
                      line({-0.0015798554611208234, -5.449004115123764e-09, 0.0009316278405602896,
                            2.5, -2.8371105960358163}),
                      Values{0, 1, 0, 1, 0}, {GlmFamily::binomial, GlmLink::logit});
                  t.expect(first && close(first->coefficients[0], -0.64379354, 1e-7) &&
                               close(first->coefficients[1], 311.05984, 1e-7),
                           first ? "first" : to_string_view(first.error()));
                  const auto second = fit_glm(
                      line({2.0047630711409754, 2.794091651644706, -0.5, 1.9999977951206998,
                            1.99999999999848}),
                      Values{1, 1, 0, 1, 0}, {GlmFamily::binomial, GlmLink::logit});
                  t.expect(second && close(second->coefficients[0], -3513.594, 1e-6) &&
                               close(second->coefficients[1], 1756.7982, 1e-6),
                           second ? "second" : to_string_view(second.error()));
              })
        .test("glm_continuous",
              [](TestContext& t) {
                  check(t, kGamma, {GlmFamily::gamma, GlmLink::inverse},
                        {0.057547381706831, 0.105338629854557, 0.00440323893655842,
                         0.00253404817423762, 0.011887775286216, 2.89323541688707,
                         7.61673288893289, 0.0119681370928144},
                        "gamma inverse");
                  check(t, kGamma, {GlmFamily::gamma, GlmLink::log},
                        {2.14993464618227, -0.351973771254967, 0.0963014091181238,
                         0.0310407547741549, 0.151658692980523, 2.89323541688707,
                         -5.17390146084879, 0.158982195396622},
                        "gamma log");
                  check(t, {2.1, 3.9, 6.2, 7.8, 10.1, 12.2, 13.8, 16.1, 18.2, 19.7},
                        {GlmFamily::gaussian, GlmLink::identity},
                        {0.0733333333333333, 3.9769696969697, 0.136211362791565,
                         0.0439048976394541, 0.318060606060606, 326.529, 3.05110677924724,
                         0.318060606060606},
                        "gaussian");
              })
        .test("glm_large_shapes_and_tiny_responses",
              [](TestContext& t) {
                  // mpmath at 40 digits. As the shape grows, the negative binomial becomes the
                  // Poisson distribution.
                  const RealMatrix one = with_intercept(RealMatrix(6, 0));
                  const Values y{3, 5, 2, 7, 1, 4};
                  for (const auto& [shape, expected] :
                       {std::pair{1.0, -14.5482354956544}, std::pair{1e8, -12.3913879264510},
                        std::pair{1e12, -12.3913879331170}, std::pair{1e15, -12.3913879331177}}) {
                      const auto fit = fit_glm(one, y, {.family = GlmFamily::negative_binomial,
                                                        .link = GlmLink::log, .shape = shape});
                      t.expect(fit && close(fit->log_likelihood, expected, 1e-12),
                               std::format("negative binomial, shape {}", shape));
                  }
                  t.expect(fit_glm(one, y, {.family = GlmFamily::poisson, .link = GlmLink::log, .max_iterations = 100'000}).has_value() &&
                               fit_glm(one, y, {.family = GlmFamily::poisson, .link = GlmLink::log, .max_iterations = std::numeric_limits<int>::max()}) ==
                                   std::unexpected(MathError::domain_error),
                           "the most iterations, and more");
                  // The mean of the responses is the estimate, however small one of them is.
                  const auto tiny = fit_glm(one, Values{1e-20, 1, 2, 3, 4, 5},
                                            {.family = GlmFamily::gamma, .link = GlmLink::log});
                  // 2 sum (r - 1 - log r) with r = y / 2.5
                  t.expect(tiny && close(tiny->coefficients[0], std::log(2.5), 1e-10) &&
                               close(tiny->deviance, 93.5239090166876, 1e-12),
                           "gamma with a response of 1e-20");
              })
        .test("glm_refusals",
              [](TestContext& t) {
                  const Values separated{0, 0, 0, 0, 0, 1, 1, 1, 1, 1};
                  const auto x = line(kX);
                  auto fit = fit_glm(x, separated, {GlmFamily::binomial, GlmLink::logit});
                  t.expect(!fit && fit == std::unexpected(MathError::undefined_value),
                           "complete separation");
                  t.expect(glm_separated(x, separated, GlmFamily::binomial) == true, "separated");
                  t.expect(glm_separated(x, kBinary, GlmFamily::binomial) == false, "overlap");
                  // Quasi-complete: one tie at the boundary.
                  const Values tied{1, 2, 3, 3, 4, 5};
                  const Values y{0, 0, 0, 1, 1, 1};
                  t.expect(glm_separated(line(tied), y, GlmFamily::binomial) == true, "quasi");
                  // A group with only zero counts has no finite log mean.
                  RealMatrix groups(4, 2);
                  for (std::size_t i = 0; i < 4; ++i) {
                      groups.set(i, i / 2, 1.0);
                  }
                  const Values counts{0, 0, 3, 5};
                  fit = fit_glm(groups, counts, {GlmFamily::poisson, GlmLink::log});
                  t.expect(!fit && fit == std::unexpected(MathError::undefined_value), "zero group");
                  fit = fit_glm(x, Values(10, 3.0), {GlmFamily::gaussian, GlmLink::identity});
                  t.expect(!fit && fit == std::unexpected(MathError::undefined_value), "perfect fit");
                  t.expect(!fit_glm(x, kCounts, {GlmFamily::poisson, GlmLink::logit}), "link");
                  t.expect(!fit_glm(x, kCounts, {GlmFamily::binomial, GlmLink::logit}), "support");
                  t.expect(!fit_glm(line(Values(10, 1.0)), kCounts,
                                    {GlmFamily::poisson, GlmLink::log}),
                           "rank");
              })
        .test("anova_one_way_and_contrast",
              [](TestContext& t) {
                  t.with(anova_one_way(kGroups), "anova_one_way gives a value", [&](const auto& a) {
                      t.expect(close(a.rows[0].sum_squares, 84.0) && close(a.rows[1].sum_squares, 68.0),
                               "sums of squares");
                      t.expect(close(a.rows[0].f, 9.264705882352942) &&
                                   close(a.rows[0].p_value, 0.0023987773293929083),
                               "F and p");
                  });
                  t.with(linear_contrast(kGroups, Values{-1, 0.5, 0.5}), "linear_contrast gives a value", [&](const auto& c) {
                      // Estimate 4.5, pooled variance 68/15, sum c^2/n = 1/4.
                      t.expect(close(c.estimate, 4.5) &&
                                   close(c.standard_error, std::sqrt(68.0 / 15 / 4)) && c.df == 15,
                               "contrast");
                      t.expect(close(c.p_value, student_t_two_sided(c.t, 15)) &&
                                   close(c.p_value_scheffe, f_sf(c.t * c.t / 2, 2, 15)),
                               "contrast p-values");
                  });
                  t.expect(!linear_contrast(kGroups, Values{1, 0, 0}), "not a contrast");
                  t.expect(!anova_one_way({{1, 1}, {2, 2}}), "no residual variation");
                  t.expect(!anova_one_way({{1}, {2}}), "no residual degrees of freedom");
              })
        .test("anova_two_way",
              [](TestContext& t) {
                  const std::vector<TwoWayObservation> data{
                      {0, 0, 4},  {0, 0, 5},  {0, 0, 6},  {0, 1, 7},  {0, 1, 9},
                      {1, 0, 6},  {1, 0, 7},  {1, 1, 12}, {1, 1, 11}, {1, 1, 14},
                      {1, 1, 13}, {0, 2, 3},  {1, 2, 8},  {1, 2, 9}};
                  t.with(anova_two_way(data, SumsOfSquares::sequential), "anova_two_way gives a value", [&](const auto& one) {
                      t.expect(close(one.rows[0].sum_squares, 64.38095238095237) &&
                                   close(one.rows[1].sum_squares, 64.55555555555557) &&
                                   close(one.rows[2].sum_squares, 8.777777777777782) &&
                                   close(one.rows[3].sum_squares, 10.0) && one.rows[3].df == 8,
                               "type I");
                      t.expect(close(one.rows[0].p_value, 9.458381858817045e-05) &&
                                   close(one.rows[1].p_value, 0.0003236532385898571),
                               "type I p");
                      t.with(anova_two_way(data, SumsOfSquares::hierarchical), "anova_two_way gives a value", [&](const auto& two) {
                          t.expect(close(two.rows[0].sum_squares, 41.08888888888889) &&
                                       close(two.rows[0].p_value, 0.0004372801495586149) &&
                                       close(two.rows[1].sum_squares, one.rows[1].sum_squares),
                                   "type II");
                          t.expect(close(two.rows[2].p_value, 0.08043095388091914), "interaction");
                      });
                  });
                  const std::vector<TwoWayObservation> hole{
                      {0, 0, 1}, {0, 0, 2}, {0, 1, 3}, {1, 0, 4}, {1, 0, 6}};
                  t.expect(!anova_two_way(hole, SumsOfSquares::sequential), "empty cell");
              })
        .test("anova_repeated",
              [](TestContext& t) {
                  t.with(RealMatrix::from_rows({{45, 50, 55}, {42, 42, 45}, {36, 41, 43},
                                                        {39, 35, 40}, {51, 55, 59}, {44, 49, 56}}), "from_rows gives a value", [&](const auto& m) {
                      t.with(anova_repeated_measures(m), "anova_repeated_measures gives a value", [&](const auto& a) {
                          t.expect(close(a.table.rows[0].sum_squares, 143.44444444444423) &&
                                       close(a.table.rows[1].sum_squares, 658.2777777777778) &&
                                       close(a.table.rows[2].sum_squares, 57.222222222222285),
                                   "sums of squares");
                          t.expect(close(a.table.rows[0].f, 12.53398058252424), "F");
                          t.expect(close(a.epsilon_greenhouse_geisser, 0.6383795545243163) &&
                                       close(a.epsilon_huynh_feldt, 0.7601649772445159),
                                   "epsilons");
                          t.expect(close(a.p_greenhouse_geisser, 0.00898521528478086, 1e-8) &&
                                       close(a.p_huynh_feldt, 0.005284457777114261, 1e-8),
                                   "corrected p");
                      });
                  });
              })
        .test("p_adjust",
              [](TestContext& t) {
                  const Values p{0.01, 0.04, 0.03, 0.005, 0.2};
                  const auto check_all = [&](PAdjust m, const Values& expected,
                                             std::string_view name) {
                      t.with(adjust_p_values(p, m), "adjust_p_values gives a value", [&](const auto& a) {
                          for (std::size_t i = 0; i < p.size(); ++i) {
                              t.expect(close(a[i], expected[i], 1e-7), name);
                          }
                      });
                  };
                  // Bonferroni, Holm and Hochberg by hand.
                  check_all(PAdjust::bonferroni, {0.05, 0.2, 0.15, 0.025, 1.0}, "bonferroni");
                  check_all(PAdjust::holm, {0.04, 0.09, 0.09, 0.025, 0.2}, "holm");
                  check_all(PAdjust::hochberg, {0.04, 0.08, 0.08, 0.025, 0.2}, "hochberg");
                  check_all(PAdjust::benjamini_hochberg, {0.025, 0.05, 0.05, 0.025, 0.2}, "BH");
                  check_all(PAdjust::benjamini_yekutieli,
                            {0.05708333, 0.11416667, 0.11416667, 0.05708333, 0.45666667}, "BY");
                  t.expect(!adjust_p_values(Values{0.5, 1.5}, PAdjust::holm), "not a p-value");
              })
        .test("studentized_range",
              [](TestContext& t) {
                  struct Case {
                      double q;
                      std::size_t k;
                      double df, sf, tolerance;
                  };
                  for (const auto& c : {Case{3.5, 3, 15, 0.06291535464371001, 1e-9},
                                        Case{2.0, 5, 4, 0.6515100585257539, 1e-9},
                                        Case{6.0, 10, 60, 0.002905262951117482, 1e-8},
                                        Case{4.0, 3, 1, 0.319802274228682, 1e-8},
                                        Case{12.0, 4, 30, 1.0645462844571796e-08, 1e-5},
                                        Case{5.0, 20, 1000, 0.052965240451883555, 1e-8}}) {
                      const auto sf = studentized_range_sf(c.q, c.k, c.df);
                      t.expect(sf && close(*sf, c.sf, c.tolerance) &&
                                   std::abs(*sf - c.sf) <= c.tolerance * c.sf + 1e-12,
                               std::format("sf({}, {}, {}) = {}", c.q, c.k, c.df, sf.value_or(-1)));
                      const auto cdf = studentized_range_cdf(c.q, c.k, c.df);
                      t.expect(cdf && close(*cdf, 1.0 - c.sf, 1e-9), "cdf");
                  }
                  // Two groups: the range is sqrt 2 |t|.
                  const auto two = studentized_range_sf(3.0, 2, 7);
                  t.expect(two && close(*two,
                                        student_t_two_sided(3.0 / std::numbers::sqrt2, 7)),
                           "k = 2");
                  const auto q = studentized_range_quantile(0.95, 3, 15);
                  t.expect(q && close(*q, 3.6733776588970946, 1e-9), "quantile 0.95");
                  const auto r = studentized_range_quantile(0.99, 6, 8);
                  t.expect(r && close(*r, 6.959422654899752, 1e-8), "quantile 0.99");
                  t.expect(!studentized_range_sf(1.0, 1, 5), "one group");
                  t.expect(!studentized_range_quantile(1.0, 3, 5), "p = 1");
              })
        .test("studentized_range_many_degrees",
              [](TestContext& t) {
                  // The range of two is |T| sqrt 2.
                  for (const double df : {9e6, 2e7, 1e9, 1e13, 1e17}) {
                      const auto p = studentized_range_sf(20.0, 2, df);
                      const auto s = student_t_two_sided(20.0 / std::numbers::sqrt2, df);
                      t.expect(p && s && std::abs(*p / *s - 1.0) < 1e-10, std::format("df = {}", df));
                  }
                  // SciPy's log_ndtr and Gauss-Legendre quadrature over both variables.
                  const auto p = studentized_range_sf(30.0, 5, 2e7);
                  t.expect(p && std::abs(*p / 7.23135618e-99 - 1.0) < 5e-9, "five groups");
                  t.expect(studentized_range_sf(1e308, 11, 1e12) == Result<double>{0.0}, "far out");
              })
        .test("tukey_and_dunnett",
              [](TestContext& t) {
                  t.with(tukey_hsd(kGroups), "tukey_hsd gives a value", [&](const auto& tukey) {
                      t.expect(tukey.size() == 3 && close(tukey[0].difference, -4.0), "pairs");
                      t.expect(close(tukey[0].upper - tukey[0].difference, 3.192999, 1e-6), "width");
                      t.expect(std::abs(tukey[0].p_value - 0.014) < 5e-4 &&
                                   std::abs(tukey[2].p_value - 0.701) < 5e-4,
                               "p");
                  });
                  t.with(dunnett(kGroups), "dunnett gives a value", [&](const auto& d) {
                      t.expect(d.size() == 2 && d[0].first == 1 && d[0].second == 0, "order");
                      t.expect(close(d[0].p_value, 0.009976363948255695, 1e-7) &&
                                   close(d[1].p_value, 0.001921476116842779, 1e-7),
                               std::format("Dunnett p {} {}", d[0].p_value, d[1].p_value));
                      t.expect(close((d[0].upper - d[0].difference) / d[0].standard_error,
                                     2.439190101028721, 1e-8),
                               "Dunnett critical value");
                  });
                  const SampleGroups unequal{{6, 8, 4, 5, 3, 4}, {8, 12, 9, 11},
                                             {13, 9, 11, 8, 7, 12, 10, 9}};
                  t.with(dunnett(unequal), "dunnett gives a value", [&](const auto& u) {
                      t.expect(close(u[0].p_value, 0.0020000647381691887, 1e-7) &&
                                   close(u[1].p_value, 0.0005274268169279016, 1e-7),
                               std::format("unequal Dunnett {} {}", u[0].p_value, u[1].p_value));
                  });
              })
        .test("robust",
              [](TestContext& t) {
                  t.with(robust_regression(line(kRx), kRy, RobustLoss::huber), "robust_regression gives a value", [&](const auto& h) {
                      t.expect(close(h.coefficients[0], 1.12082694, 1e-7) &&
                                   close(h.coefficients[1], 1.97986218, 1e-7) &&
                                   close(h.scale, 0.23731852296915806, 1e-7),
                               "huber");
                      t.expect(close(h.standard_errors[0], 0.15940784, 1e-6) &&
                                   close(h.standard_errors[1], 0.02165926, 1e-6),
                               "huber errors");
                  });
                  t.with(robust_regression(line(kRx), kRy, RobustLoss::bisquare), "robust_regression gives a value", [&](const auto& b) {
                      t.expect(close(b.coefficients[0], 1.01661033, 1e-7) &&
                                   close(b.coefficients[1], 1.99727382, 1e-7),
                               "bisquare");
                      t.expect(close(b.standard_errors[0], 0.11340787, 1e-6), "bisquare errors");
                      t.expect(b.weights[5] == 0.0 && b.weights[11] == 0.0, "outliers rejected");
                  });
                  const auto exact = robust_regression(line(kX), Values(10, 2.0),
                                                       RobustLoss::huber);
                  t.expect(!exact && exact == std::unexpected(MathError::undefined_value), "zero scale");
              })
        .test("quantile_and_theil_sen",
              [](TestContext& t) {
                  struct Case {
                      double tau, b0, b1, objective;
                  };
                  for (const auto& c : {Case{0.5, 1.21428571428571, 1.97142857142857,
                                             19.07142857142857},
                                        Case{0.25, 0.914285714285714, 1.98571428571429, 19.6},
                                        Case{0.9, 1.55, 1.95, 17.32}}) {
                      const auto q = quantile_regression(line(kRx), kRy, c.tau);
                      t.expect(q && close(q->coefficients[0], c.b0, 1e-8) &&
                                   close(q->coefficients[1], c.b1, 1e-8) &&
                                   close(q->objective, c.objective) && q->duality_gap < 1e-9,
                               std::format("tau {}", c.tau));
                  }
                  const auto lad = least_absolute_deviations(line(kRx), kRy);
                  t.expect(lad && close(lad->objective, 19.07142857142857), "LAD");
                  // Ties everywhere: the median of 0, 0, 0, 1, 1 is 0.
                  RealMatrix ones(5, 1);
                  for (std::size_t i = 0; i < 5; ++i) {
                      ones.set(i, 0, 1.0);
                  }
                  const auto m = quantile_regression(ones, Values{0, 0, 0, 1, 1}, 0.5);
                  t.expect(m && m->coefficients[0] == 0.0 && close(m->objective, 1.0), "ties");
                  RealMatrix flat(3, 2);
                  for (std::size_t i = 0; i < 3; ++i) {
                      flat.set(i, 0, 1.0);
                  }
                  flat.set(0, 1, -1.0);
                  flat.set(1, 1, 4.0);
                  flat.set(2, 1, 3.0);
                  const auto z = quantile_regression(flat, Values{0, 0, 0}, 0.75);
                  t.expect(z && z->objective == 0.0 && z->coefficients[1] == 0.0, "zero response");
                  t.with(theil_sen(kRx, kRy), "theil_sen gives a value", [&](const auto& ts) {
                      t.expect(close(ts.slope, 1.9732142857142856) &&
                                   close(ts.intercept, 1.2008928571428568),
                               "Theil-Sen");
                  });
                  t.expect(!theil_sen(Values{1, 1}, Values{1, 2}), "no slope");
                  t.expect(!quantile_regression(line(kRx), kRy, 0.0), "tau");
              })
        .test("elastic_net",
              [](TestContext& t) {
                  t.with(RealMatrix::from_rows({{1, 2, 0.5}, {2, 1, 1.5}, {3, 4, 1.0},
                                                        {4, 3, 3.5}, {5, 6, 2.0}, {6, 5, 4.0},
                                                        {7, 9, 2.5}, {8, 7, 6.0}}), "from_rows gives a value", [&](const auto& x) {
                      const Values y{3.1, 3.9, 7.2, 7.8, 11.1, 11.9, 15.2, 14.8};
                      t.with(elastic_net(x, y, 0.5), "elastic_net gives a value", [&](const auto& lasso) {
                          t.expect(close(lasso.coefficients[0], 1.16567657, 1e-6) &&
                                       close(lasso.coefficients[1], 0.61584158, 1e-6) &&
                                       lasso.coefficients[2] == 0.0 &&
                                       close(lasso.intercept, 1.2811881188, 1e-6) &&
                                       close(lasso.objective, 0.9463778877887, 1e-9),
                                   "lasso");
                      });
                      t.with(elastic_net(x, y, 1.0, 0.5), "elastic_net gives a value", [&](const auto& net) {
                          t.expect(close(net.coefficients[0], 0.90990434, 1e-5) &&
                                       close(net.coefficients[1], 0.73548881, 1e-5) &&
                                       close(net.coefficients[2], 0.08851386, 1e-4) &&
                                       close(net.objective, 1.3368605970731, 1e-8),
                                   "elastic net");
                          t.expect(net.duality_gap >= 0 && net.duality_gap < 1e-8, "gap");
                      });
                      t.with(elastic_net_lambda_max(x, y), "elastic_net_lambda_max gives a value", [&](double top) {
                          t.with(elastic_net(x, y, top), "elastic_net gives a value", [&](const auto& zero) {
                              t.expect(std::ranges::all_of(zero.coefficients,
                                                           [](double b) { return b == 0.0; }),
                                       "lambda max");
                          });
                          t.with(elastic_net(x, y, 0.99 * top), "elastic_net gives a value", [&](const auto& one) {
                              t.expect(std::ranges::any_of(one.coefficients,
                                                           [](double b) { return b != 0.0; }),
                                       "below lambda max");
                          });
                      });
                      t.expect(!elastic_net(x, y, 0.0) && !elastic_net(x, y, 1.0, 0.0), "domain");
                  });
              })
        .run();
}
