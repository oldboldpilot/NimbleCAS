// Tests for nimblecas.riskextra: extended risk/portfolio numerics, French depreciation,
// and continuous-compounding / odd-period annuity variants.
// @author Olumuyiwa Oluwasanmi
//
// Every numeric expectation is an ORACLE re-derived by hand or by an independent identity:
//   * corr2cov and cov2corr are mutual inverses (round-trip identity).
//   * LPM_2 below the mean equals the semivariance, == variance/2 on a symmetric sample.
//   * exponentially-weighted moments reduce to the population moment at lambda == 1 and to a
//     hand-summed weighted average at lambda == 0.5.
//   * simulated correlated draws recover the input correlation at large n (loose tolerance)
//     and are bit-reproducible under a fixed seed.
//   * the two-phase simplex reproduces small LP optima computed by hand; the active-set QP
//     returns the boxed weights on a tight 2-asset box and the analytic min-variance weights
//     when the box is slack.
//   * the CVaR (Rockafellar-Uryasev) program matches a hand solution on a 1-asset and a
//     symmetric 2-asset instance.
//   * AMORLINC's schedule sums to cost - salvage; AMORDEGRC's first charge is
//     coefficient * straight-line-rate * cost.
//   * effective/nominal continuous compounding are inverses; the amortisation schedule closes
//     to a zero balance with interest + principal == payment each period.

import std;
import nimblecas.core;
import nimblecas.riskextra;
import nimblecas.testing;

using namespace nimblecas::riskextra;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::Result;

namespace {

[[nodiscard]] auto close(const Result<double>& a, double b, double tol = 1e-9) -> bool {
    return a.transform([&](double value) { return std::abs(value - b) < tol; }).value_or(false);
}

// Independent Pearson correlation over two equal-length columns (population moments), used to
// check the recovered correlation of simulated draws without depending on nimblecas.analytics.
[[nodiscard]] auto pearson(const std::vector<double>& x, const std::vector<double>& y) -> double {
    const double n = static_cast<double>(x.size());
    double mx = 0.0;
    double my = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) { mx += x[i]; my += y[i]; }
    mx /= n; my /= n;
    double sxy = 0.0;
    double sxx = 0.0;
    double syy = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        sxy += (x[i] - mx) * (y[i] - my);
        sxx += (x[i] - mx) * (x[i] - mx);
        syy += (y[i] - my) * (y[i] - my);
    }
    return sxy / std::sqrt(sxx * syy);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.riskextra")
        .test("corr2cov and cov2corr round-trip",
              [](TestContext& t) {
                  const std::vector<std::vector<double>> corr{{1.0, 0.5}, {0.5, 1.0}};
                  const std::array<double, 2> sd{2.0, 3.0};
                  t.with(corr2cov(corr, sd), "corr2cov gives a value", [&](auto cov) {
                      // Sigma = [[4, 3], [3, 9]].
                      t.expect(close(cov[0][0], 4.0) && close(cov[1][1], 9.0) && close(cov[0][1], 3.0),
                               "corr2cov -> [[4,3],[3,9]]");
                      t.with(cov2corr(cov), "cov2corr gives a value", [&](auto back) {
                          t.expect(close(back[0][0], 1.0) && close(back[1][1], 1.0) && close(back[0][1], 0.5),
                                   "cov2corr recovers the correlation (round-trip identity)");
                          // cov2corr then corr2cov is also the identity.
                          t.with(corr2cov(back, sd), "corr2cov gives a value", [&](auto cov2) {
                              t.expect(close(cov2[0][1], 3.0) && close(cov2[0][0], 4.0),
                                       "corr2cov o cov2corr == identity");
                          });
                      });
                  });
                  // A zero-variance diagonal makes the correlation undefined.
                  const std::vector<std::vector<double>> bad{{0.0, 0.0}, {0.0, 1.0}};
                  t.expect(!cov2corr(bad).has_value(), "cov2corr rejects zero variance");
              })
        .test("lower partial moment and downside deviation",
              [](TestContext& t) {
                  // Symmetric sample about mean 0: {-2,-1,1,2}. LPM_2(0) = (4+1)/4 = 1.25.
                  const std::array<double, 4> r{-2.0, -1.0, 1.0, 2.0};
                  t.expect(close(lower_partial_moment(r, 2.0, 0.0), 1.25),
                           "LPM_2 below mean == 1.25");
                  // Population variance = (4+1+1+4)/4 = 2.5; semivariance is exactly half.
                  t.expect(close(lower_partial_moment(r, 2.0, 0.0), 2.5 / 2.0),
                           "LPM_2 below mean == variance/2 (symmetric)");
                  // LPM_1(0) = (2+1)/4 = 0.75; downside deviation = sqrt(1.25).
                  t.expect(close(lower_partial_moment(r, 1.0, 0.0), 0.75), "LPM_1 == 0.75");
                  t.expect(close(downside_deviation(r, 0.0), std::sqrt(1.25)),
                           "downside deviation == sqrt(LPM_2)");
                  // LPM_0 counts the strictly-below fraction: 2 of 4 == 0.5.
                  t.expect(close(lower_partial_moment(r, 0.0, 0.0), 0.5), "LPM_0 == 0.5");
                  t.expect(!lower_partial_moment({}, 2.0, 0.0).has_value(), "empty -> error");
              })
        .test("exponentially-weighted moments",
              [](TestContext& t) {
                  const std::array<double, 4> x{1.0, 2.0, 3.0, 4.0};
                  // lambda == 1: equal weights -> ordinary mean 2.5.
                  t.expect(close(ew_mean(x, 1.0), 2.5), "ew_mean(lambda=1) == mean");
                  // lambda == 0.5: weights (from oldest) 0.125,0.25,0.5,1 -> 6.125 / 1.875.
                  t.expect(close(ew_mean(x, 0.5), 6.125 / 1.875),
                           "ew_mean(lambda=0.5) == hand-summed weighted average");
                  // lambda == 1 covariance is the ordinary (n-1) SAMPLE covariance.
                  const std::array<double, 3> a{1.0, 2.0, 3.0};
                  t.expect(close(ew_cov(a, a, 1.0), 1.0),
                           "ew_cov(lambda=1) == sample variance 1.0");
                  const std::vector<std::vector<double>> series{{1.0, 2.0, 3.0}, {3.0, 2.0, 1.0}};
                  t.with(ew_covariance_matrix(series, 1.0), "ew_covariance_matrix gives a value", [&](auto m) {
                      // Sample cov of ascending vs descending 1,2,3 is -1.0; sample var is 1.0.
                      t.expect(close(m[0][1], -1.0) && close(m[0][0], 1.0),
                               "ew covariance matrix (lambda=1) == sample cov");
                  });
                  t.expect(!ew_mean(x, 0.0).has_value() && !ew_mean(x, 1.5).has_value(),
                           "lambda outside (0,1] -> error");
              })
        .test("simulate correlated returns recovers correlation and is reproducible",
              [](TestContext& t) {
                  const std::array<double, 2> mu{0.0, 0.0};
                  const std::vector<std::vector<double>> cov{{1.0, 0.5}, {0.5, 1.0}};
                  t.with(simulate_correlated_returns(mu, cov, 40000, 12345), "simulate_correlated_returns gives a value", [&](auto draws) {
                      t.expect(draws.size() == 40000 && draws[0].size() == 2, "shape n x d");
                      std::vector<double> c0(draws.size());
                      std::vector<double> c1(draws.size());
                      for (std::size_t i = 0; i < draws.size(); ++i) { c0[i] = draws[i][0]; c1[i] = draws[i][1]; }
                      t.expect(close(pearson(c0, c1), 0.5, 0.03),
                               "recovered correlation ~= 0.5 at large n");
                      // Reproducibility: same seed -> identical first sample.
                      t.with(simulate_correlated_returns(mu, cov, 40000, 12345), "simulate_correlated_returns gives a value", [&](auto again) {
                          t.expect(draws[0][0] == again[0][0] && draws[7][1] == again[7][1],
                                   "fixed seed is bit-reproducible");
                      });
                  });
                  // Non-positive-definite covariance is refused, not factored into garbage.
                  const std::vector<std::vector<double>> bad{{1.0, 2.0}, {2.0, 1.0}};
                  t.expect(!simulate_correlated_returns(mu, bad, 10, 1).has_value(),
                           "non-PD covariance -> error");
              })
        .test("linprog reproduces small LP optima",
              [](TestContext& t) {
                  // min -x0 - 2 x1  s.t. x0 + x1 <= 4, x0 <= 2, x >= 0. Optimum (0,4), obj -8.
                  const std::array<double, 2> c{-1.0, -2.0};
                  const std::vector<std::vector<double>> A_le{{1.0, 1.0}, {1.0, 0.0}};
                  const std::array<double, 2> b_le{4.0, 2.0};
                  t.with(linprog(c, A_le, b_le, {}, {}), "linprog gives a value", [&](auto r) {
                      t.expect(r.status == LinProgStatus::optimal, "bounded LP is optimal");
                      t.expect(close(r.objective, -8.0) && close(r.x[0], 0.0) && close(r.x[1], 4.0),
                               "LP optimum (0,4), obj -8");
                  });
                  // Equality: min x0 + x1 s.t. x0 + x1 == 3 -> obj 3.
                  const std::array<double, 2> c2{1.0, 1.0};
                  const std::vector<std::vector<double>> A_eq{{1.0, 1.0}};
                  const std::array<double, 1> b_eq{3.0};
                  t.with(linprog(c2, {}, {}, A_eq, b_eq), "linprog gives a value", [&](const auto& r2) {
                      t.expect(r2.status == LinProgStatus::optimal && close(r2.objective, 3.0),
                               "equality-constrained optimum == 3");
                  });
                  // Infeasible: x0 + x1 == 3 and x0 + x1 <= 1.
                  const std::vector<std::vector<double>> A_le3{{1.0, 1.0}};
                  const std::array<double, 1> b_le3{1.0};
                  t.with(linprog(c2, A_le3, b_le3, A_eq, b_eq), "linprog gives a value", [&](const auto& r3) {
                      t.expect(r3.status == LinProgStatus::infeasible, "conflicting constraints -> infeasible");
                  });
                  // Unbounded: min -x0 with no constraints.
                  const std::array<double, 1> c4{-1.0};
                  t.with(linprog(c4, {}, {}, {}, {}), "linprog gives a value", [&](const auto& r4) {
                      t.expect(r4.status == LinProgStatus::unbounded, "descent with no bound -> unbounded");
                  });
              })
        .test("a frontier with short positions reaches the highest return",
              [](TestContext& t) {
                  const std::vector<std::vector<double>> cov{{0.04, 0.01}, {0.01, 0.09}};
                  const std::array<double, 2> mu{0.05, 0.15};
                  // Weights from -1/2 to 3/2. The most is (-1/2, 3/2): return 0.2 and variance
                  // 0.25 * 0.04 - 1.5 * 0.01 + 2.25 * 0.09 = 0.1975.
                  t.expect_that(constrained_frontier(cov, mu, 5, std::array{1.5, 1.5}, std::array{-0.5, -0.5}),
                                [](const std::vector<FrontierPoint>& f) {
                                    return close(f.back().ret, 0.2, 1e-9) && close(f.back().risk, std::sqrt(0.1975), 1e-9) &&
                                           close(f.back().weights.at(0), -0.5, 1e-9);
                                },
                                "the highest return needs a short position");
                  // The first asset at most -1/2, where the variance falls towards 8/11.
                  t.expect_that(constrained_min_variance(cov, std::array{-0.5, 2.0}, std::array{-1.0, 0.0}),
                                [](const std::vector<double>& w) { return close(w.at(0), -0.5, 1e-9) && close(w.at(1), 1.5, 1e-9); },
                                "a box that allows only a short position");
              })
        .test("portfolios whose assets all return the same",
              [](TestContext& t) {
                  t.expect_that(constrained_efficient_portfolio(std::vector<std::vector<double>>{{0.04}}, std::array{0.07}, 0.07, std::array{1.0}),
                                [](const FrontierPoint& p) { return close(p.weights.at(0), 1.0, 1e-12) && close(p.risk, 0.2, 1e-12) && close(p.ret, 0.07, 1e-12); },
                                "one asset");
                  // Only the variance decides: 0.08/0.11 = 8/11 of the first.
                  const std::vector<std::vector<double>> cov{{0.04, 0.01}, {0.01, 0.09}};
                  const std::array<double, 2> mu{0.1, 0.1};
                  const std::array<double, 2> box{1.0, 1.0};
                  t.expect_that(constrained_frontier(cov, mu, 3, box),
                                [](const std::vector<FrontierPoint>& f) {
                                    return f.size() == 3 && std::ranges::all_of(f, [](const FrontierPoint& p) { return close(p.weights.at(0), 8.0 / 11.0, 1e-9); });
                                },
                                "two assets of equal return");
                  t.expect(constrained_efficient_portfolio(cov, mu, 0.11, box) == std::unexpected(nimblecas::MathError::domain_error), "another return than theirs");
              })
        .test("amorlinc writes off no more than cost less salvage",
              [](TestContext& t) {
                  // 100 to write off at 500 a year: all of it in the first year, and nothing after.
                  for (std::int64_t period = 0; period < 4; ++period) {
                      t.expect_that(amorlinc(1000.0, 900.0, period, 0.5, 1.0), [&](double v) { return v == (period == 0 ? 100.0 : 0.0); }, std::format("period {}", period));
                  }
              })
        .test("pay_per at small rates",
              [](TestContext& t) {
                  // pv r / (1 - (1 + r)^-n) with mpmath at 40 digits.
                  t.expect_that(pay_per(1e-8, 360, 100000.0), [](double v) { return close(v, 277.77827916696666, 1e-12); }, "1e-8 a month");
                  t.expect_that(pay_per(1e-20, 10, 1000.0), [](double v) { return close(v, 100.0, 1e-12); }, "a rate that 1 + r loses");
              })
        .test("pay_odd compounded at small rates",
              [](TestContext& t) {
                  // pv ((1 + r)^f - 1) with mpmath at 40 digits.
                  t.expect_that(pay_odd(1e-9, 1.5, 1e6, false), [](double v) { return close(v, 0.0015000000003750001, 1e-17); }, "one and a half periods at 1e-9");
              })
        .test("amortize keeps its balances over many payments",
              [](TestContext& t) {
                  // Before the last payment P what is owed is P/(1 + r), so here a third: P = 1/2 but for
                  // 1.5^-148. A rounding error in an early balance would grow by 1.5 in every period.
                  t.expect_that(amortize(0.5, 148, 1.0),
                                [](const AmortSchedule& s) {
                                    bool split = true;
                                    for (std::size_t k = 0; k < 148; ++k) { split = split && close(s.interest.at(k) + s.principal.at(k), s.payment, 1e-15); }
                                    return split && close(s.balance.at(146), 1.0 / 3.0, 1e-15) && s.balance.at(147) == 0.0 &&
                                           close(std::ranges::fold_left(s.principal, 0.0, std::plus{}), 1.0, 1e-14);
                                },
                                "148 payments at one half");
              })
        .test("weighted covariance with a small decay",
              [](TestContext& t) {
                  const std::array<double, 3> x{1.0, 2.0, 4.0};
                  const std::array<double, 3> y{3.0, 5.0, -1.0};
                  // The definition with mpmath at 40 digits. For a decay near 0 only the newest pair and
                  // the one before count: (4 - 2)(-1 - 5)/2 = -6.
                  t.expect_that(ew_cov(x, y, 1e-9), [](double v) { return close(v, -6.0, 1e-14); }, "decay 1e-9");
                  t.expect_that(ew_cov(x, y, 1e-17), [](double v) { return close(v, -6.0, 1e-14); }, "decay 1e-17");
              })
        .test("a matrix that is not symmetric is no covariance",
              [](TestContext& t) {
                  const std::vector<std::vector<double>> skew{{1.0, 0.9}, {0.1, 1.0}};
                  t.expect(simulate_correlated_returns(std::array{0.0, 0.0}, skew, 5, 1) == std::unexpected(nimblecas::MathError::domain_error), "simulation");
                  t.expect(constrained_min_variance(skew, std::array{1.0, 1.0}) == std::unexpected(nimblecas::MathError::domain_error), "least variance");
              })
        .test("least variance for covariances of any size",
              [](TestContext& t) {
                  const std::array<std::array<double, 4>, 4> base{{{4, 1, -1, 0}, {1, 3, 1, 1}, {-1, 1, 5, 2}, {0, 1, 2, 6}}};
                  struct Case {
                      std::array<double, 4> low, high, best;
                  };
                  // By trying every choice of bounds in fractions.
                  const std::array<Case, 2> cases{Case{{}, {0.3, 0.3, 0.3, 0.3}, {0.3, 0.3, 19.0 / 70.0, 9.0 / 70.0}},
                                                  Case{{0.1, 0.1, 0.1, 0.1}, {0.5, 0.2, 0.5, 1.0}, {24.0 / 61.0, 0.2, 88.0 / 305.0, 36.0 / 305.0}}};
                  for (int k = -16; k <= 12; ++k) {
                      const double size = std::pow(10.0, k);
                      std::vector<std::vector<double>> cov;
                      for (const auto& row : base) {
                          cov.emplace_back();
                          for (const double v : row) { cov.back().push_back(v * size); }
                      }
                      for (const Case& c : cases) {
                          t.expect_that(constrained_min_variance(cov, c.high, c.low),
                                        [&](const std::vector<double>& w) { return std::ranges::equal(w, c.best, [](double a, double b) { return close(a, b, 1e-12); }); },
                                        std::format("covariances of 1e{}", k));
                      }
                  }
              })
        .test("corr2cov refuses a covariance beyond the range of a double",
              [](TestContext& t) {
                  const std::vector<std::vector<double>> one{{1.0, 1e-200}, {1e-200, 1.0}};
                  t.expect(corr2cov(one, std::array{1e200, 1.0}) == std::unexpected(nimblecas::MathError::overflow), "a variance of 1e400");
                  t.expect_that(corr2cov(std::vector<std::vector<double>>{{1.0}}, std::array{1e150}),
                                [](const std::vector<std::vector<double>>& c) { return close(c.at(0).at(0) / 1e300, 1.0, 1e-15); }, "1e300 fits");
              })
        .test("linprog in any units",
              [](TestContext& t) {
                  // min -3x - 5y with x <= 4, 2y <= 12, 3x + 2y <= 18 and x + y + z = 10. The third and the
                  // second limit hold: y = 6, x = 2, z = 2, cost -36. The same in other units: unknown j is
                  // counted in 2^-u_j, constraint i is multiplied by 2^r_i, all amounts by 2^a, costs by 2^p.
                  const std::vector<std::vector<double>> rows{{1.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {3.0, 2.0, 0.0}, {1.0, 1.0, 1.0}};
                  const std::array<double, 4> limits{4.0, 12.0, 18.0, 10.0};
                  const std::array<double, 3> costs{-3.0, -5.0, 0.0};
                  const std::array<double, 3> best{2.0, 6.0, 2.0};
                  for (int k = 0; k < 400; ++k) {
                      const auto power = [k](int which) { return std::ldexp(1.0, (k * (7 * which + 3) + 11 * which) % 61 - 30); };
                      const double amount = power(7);
                      const double price = power(8);
                      std::vector<std::vector<double>> a;
                      std::vector<double> b;
                      for (std::size_t i = 0; i < rows.size(); ++i) {
                          const double r = power(static_cast<int>(i) + 3);
                          a.emplace_back();
                          for (std::size_t j = 0; j < 3; ++j) { a.back().push_back(rows.at(i).at(j) * r * power(static_cast<int>(j))); }
                          b.push_back(limits.at(i) * r * amount);
                      }
                      std::vector<double> c;
                      for (std::size_t j = 0; j < 3; ++j) { c.push_back(costs.at(j) * power(static_cast<int>(j)) * price); }
                      const std::span<const std::vector<double>> all{a};
                      const std::span<const double> sides{b};
                      t.expect_that(linprog(c, all.first(3), sides.first(3), all.last(1), sides.last(1)),
                                    [&](const LinProgResult& r) {
                                        bool same = r.status == LinProgStatus::optimal && close(r.objective / price / amount, -36.0, 1e-11);
                                        for (std::size_t j = 0; same && j < 3; ++j) {
                                            same = close(r.x.at(j) * power(static_cast<int>(j)) / amount, best.at(j), 1e-11);
                                        }
                                        return same;
                                    },
                                    std::format("units {}", k));
                      // z = x + y + 9 and x + y + z = 8 have no solution; without a limit on y there is no least cost.
                      std::vector<std::vector<double>> apart{a.back()};
                      for (std::size_t j = 0; j < 2; ++j) { apart.back().at(j) = -apart.back().at(j); }
                      apart.push_back(a.back());
                      const std::array<double, 2> both{b.back() * 0.9, b.back() * 0.8};
                      t.expect_that(linprog(c, {}, {}, apart, both), [](const LinProgResult& r) { return r.status == LinProgStatus::infeasible; },
                                    std::format("no solution, units {}", k));
                      t.expect_that(linprog(c, all.first(1), sides.first(1), {}, {}), [](const LinProgResult& r) { return r.status == LinProgStatus::unbounded; },
                                    std::format("no least cost, units {}", k));
                  }
              })
        .test("box-constrained mean-variance QP",
              [](TestContext& t) {
                  const std::vector<std::vector<double>> cov{{0.01, 0.0}, {0.0, 0.04}};
                  // Slack box [0,1]^2: analytic min-variance weights 1/var proportions (0.8,0.2).
                  const std::array<double, 2> ub_slack{1.0, 1.0};
                  t.with(constrained_min_variance(cov, ub_slack), "constrained_min_variance gives a value", [&](auto w0) {
                      t.expect(close(w0[0], 0.8, 1e-6) && close(w0[1], 0.2, 1e-6),
                               "slack box -> analytic (0.8,0.2)");
                  });
                  // Tight box on asset 0 (<= 0.3) forces the boxed weights (0.3,0.7).
                  const std::array<double, 2> ub_tight{0.3, 1.0};
                  t.with(constrained_min_variance(cov, ub_tight), "constrained_min_variance gives a value", [&](auto w1) {
                      t.expect(close(w1[0], 0.3, 1e-6) && close(w1[1], 0.7, 1e-6),
                               "tight box -> boxed weights (0.3,0.7)");
                      t.expect(close(w1[0] + w1[1], 1.0, 1e-9), "boxed weights fully invested");
                  });
                  // Efficient portfolio at a return target: 2 equalities pin (0.5,0.5).
                  const std::array<double, 2> mu{0.05, 0.15};
                  t.with(constrained_efficient_portfolio(cov, mu, 0.10, ub_slack), "constrained_efficient_portfolio gives a value", [&](auto pt) {
                      t.expect(close(pt.weights[0], 0.5, 1e-6) && close(pt.ret, 0.10, 1e-9),
                               "efficient portfolio hits target return with (0.5,0.5)");
                  });
                  // Frontier is non-decreasing in return.
                  t.with(constrained_frontier(cov, mu, 5, ub_slack), "constrained_frontier gives a value", [&](auto ef) {
                      bool monotone = ef.size() == 5;
                      for (std::size_t i = 1; i < ef.size(); ++i) {
                          if (ef[i].ret < ef[i - 1].ret - 1e-9) { monotone = false; }
                      }
                      t.expect(monotone, "constrained frontier non-decreasing in return");
                  });
                  // Infeasible box (uppers cannot reach the fully-invested budget).
                  const std::array<double, 2> ub_bad{0.2, 0.2};
                  t.expect(!constrained_min_variance(cov, ub_bad).has_value(),
                           "sum(upper) < 1 -> infeasible");
              })
        .test("the risk of a portfolio is the square root of w' C w",
              [](TestContext& t) {
                  const std::vector<std::vector<double>> cov{{0.04, 0.01}, {0.01, 0.09}};
                  const std::array<double, 2> mu{0.05, 0.15};
                  const std::array<double, 2> box{1.0, 1.0};
                  const auto risk_of = [&](const std::vector<double>& w) {
                      return std::sqrt(w.at(0) * w.at(0) * 0.04 + 2.0 * w.at(0) * w.at(1) * 0.01 + w.at(1) * w.at(1) * 0.09);
                  };
                  // A return of 0.10 needs halves: 0.25 * 0.04 + 0.5 * 0.01 + 0.25 * 0.09 = 0.0375.
                  t.expect_that(constrained_efficient_portfolio(cov, mu, 0.10, box),
                                [](const FrontierPoint& p) { return close(p.risk, std::sqrt(0.0375), 1e-12); },
                                "half of each asset");
                  // Least variance: 0.08/0.11 = 8/11 of the first, variance (0.04 * 0.09 - 0.0001)/0.11.
                  // Highest return: the second alone, with its deviation 0.3.
                  t.expect_that(constrained_frontier(cov, mu, 5, box),
                                [&](const std::vector<FrontierPoint>& f) {
                                    return f.size() == 5 && close(f.front().risk, std::sqrt(0.0035 / 0.11), 1e-9) &&
                                           close(f.back().risk, 0.3, 1e-9) &&
                                           std::ranges::all_of(f, [&](const FrontierPoint& p) { return close(p.risk, risk_of(p.weights), 1e-12); });
                                },
                                "every point of the frontier");
              })
        .test("CVaR-optimal weights (Rockafellar-Uryasev)",
              [](TestContext& t) {
                  // Single asset, 2 scenarios, beta 0.5 (worst-1-of-2 tail). Losses {-0.10, 0.20};
                  // CVaR_0.5 == 0.20, weight forced to 1 by the budget.
                  const std::vector<std::vector<double>> s1{{0.10}, {-0.20}};
                  t.with(cvar_optimal_weights(s1, 0.5), "cvar_optimal_weights gives a value", [&](auto r1) {
                      t.expect(close(r1.weights[0], 1.0, 1e-6), "single asset weight == 1");
                      t.expect(close(r1.cvar, 0.20, 1e-6), "single-asset CVaR_0.5 == 0.20");
                  });
                  // Symmetric 2-asset instance: the equal-weight book zeroes both losses, so the
                  // minimum CVaR is 0 at (0.5,0.5) (the unique minimiser).
                  const std::vector<std::vector<double>> s2{{0.10, -0.10}, {-0.10, 0.10}};
                  t.with(cvar_optimal_weights(s2, 0.5), "cvar_optimal_weights gives a value", [&](auto r2) {
                      t.expect(close(r2.weights[0], 0.5, 1e-6) && close(r2.weights[1], 0.5, 1e-6),
                               "symmetric CVaR optimum == (0.5,0.5)");
                      t.expect(close(r2.cvar, 0.0, 1e-6), "symmetric min CVaR == 0");
                      t.expect(close(r2.weights[0] + r2.weights[1], 1.0, 1e-6), "CVaR weights sum to 1");
                  });
                  // Validation.
                  t.expect(!cvar_optimal_weights(s2, 1.0).has_value(), "beta >= 1 -> error");
                  t.expect(!cvar_optimal_weights({}, 0.5).has_value(), "empty scenarios -> error");
              })
        .test("French depreciation: AMORLINC and AMORDEGRC",
              [](TestContext& t) {
                  // AMORLINC: cost 1000, salvage 100, rate 0.25, full first period.
                  // one_rate 250, base 900, f0 250 -> n_full = floor(650/250) = 2.
                  t.expect(close(amorlinc(1000.0, 100.0, 0, 0.25, 1.0), 250.0),
                           "AMORLINC period 0 == 250");
                  t.expect(close(amorlinc(1000.0, 100.0, 2, 0.25, 1.0), 250.0),
                           "AMORLINC full period == 250");
                  t.expect(close(amorlinc(1000.0, 100.0, 3, 0.25, 1.0), 150.0),
                           "AMORLINC final period == remainder 150");
                  t.expect(close(amorlinc(1000.0, 100.0, 4, 0.25, 1.0), 0.0),
                           "AMORLINC beyond life == 0");
                  double sum = 0.0;
                  for (std::int64_t p = 0; p <= 4; ++p) {
                      t.with(amorlinc(1000.0, 100.0, p, 0.25, 1.0), "amorlinc gives a value", [&](const auto& value) {
                          sum += value;
                      });
                  }
                  t.expect(close(sum, 900.0), "AMORLINC schedule sums to cost - salvage");
                  // AMORDEGRC coefficient table.
                  t.expect(close(amordegrc_coefficient(4.0), 1.5) &&
                               close(amordegrc_coefficient(5.0), 2.0) &&
                               close(amordegrc_coefficient(10.0), 2.5),
                           "AMORDEGRC coefficient table (1.5 / 2.0 / 2.5)");
                  // Year-1 charge == coefficient * straight-line-rate * cost.
                  // life 4 -> coeff 1.5, accelerated rate 0.375: 0.375 * 1000 == 375.
                  t.expect(close(amordegrc(1000.0, 0.0, 0, 0.25, 1.0), 375.0),
                           "AMORDEGRC period 0 == coeff*rate*cost == 375");
                  // life 5 -> coeff 2.0: 0.2*2.0*1000 == 400.
                  t.expect(close(amordegrc(1000.0, 0.0, 0, 0.2, 1.0), 400.0),
                           "AMORDEGRC (life 5) period 0 == 400");
                  // Prorated first period (half a year): round(0.5 * 375) == 188 (half-up).
                  t.expect(close(amordegrc(1000.0, 0.0, 0, 0.25, 0.5), 188.0),
                           "AMORDEGRC prorated first period == 188");
              })
        .test("continuous compounding and annuity variants",
              [](TestContext& t) {
                  // e^0.1 - 1 and its inverse.
                  t.expect(close(effective_continuous(0.1), std::exp(0.1) - 1.0),
                           "effective_continuous(0.1) == e^0.1 - 1");
                  t.expect_that(effective_continuous(0.1), [&](const auto& value) {
                      return close(nominal_continuous(value), 0.1);
                  }, "nominal_continuous o effective_continuous == identity");
                  t.expect(!nominal_continuous(-1.0).has_value(), "effective <= -1 -> error");
                  // Level payment: 1000 at 10% over 3 periods -> 402.11480...
                  t.with(pay_per(0.1, 3, 1000.0), "pay_per gives a value", [&](double pmt) {
                      t.expect(close(pmt, 1000.0 * 0.1 / (1.0 - std::pow(1.1, -3.0)), 1e-9),
                               "pay_per matches the annuity formula");
                      // Amortisation closes to a zero balance; interest+principal == payment.
                      t.with(amortize(0.1, 3, 1000.0), "amortize gives a value", [&](auto sch) {
                          t.expect(close(sch.interest[0], 100.0) && close(sch.principal[0], pmt - 100.0, 1e-9),
                                   "first period interest 100, principal payment-100");
                          t.expect(close(sch.balance.back(), 0.0, 1e-9), "amortisation closes to zero balance");
                          double principal_sum = 0.0;
                          for (const double p : sch.principal) { principal_sum += p; }
                          t.expect(close(principal_sum, 1000.0, 1e-9), "principal repayments sum to the loan");
                      });
                      // Odd-period interest: full period, simple -> pv*rate.
                      t.expect(close(pay_odd(0.1, 1.0, 1000.0), 100.0), "pay_odd full period == pv*rate");
                      // Uniform payment with no odd period reduces to pay_per.
                      t.expect(close(pay_uni(0.1, 3, 1000.0, 0.0), pmt, 1e-9),
                               "pay_uni(odd=0) == pay_per");
                      // Capitalised odd-period interest raises the level payment.
                      t.expect_that(pay_uni(0.1, 3, 1000.0, 0.5), [&](const auto& value) { return value > pmt; }, "capitalised odd interest raises the payment");
                  });
              })
        .test("depreciation with a hostile tiny rate does not invoke float->int64 UB",
              [](TestContext& t) {
                  // A near-zero rate makes the internal period count ~1e298; the pre-cast clamp
                  // must keep the float->int64 conversion well-defined (regression for the audit).
                  const auto al = amorlinc(1000.0, 100.0, 5, 1e-300, 1.0);
                  t.expect(al.transform([](double x) { return std::isfinite(x); }).value_or(true),
                           "amorlinc(tiny rate) -> finite or error, no UB");
                  const auto ad = amordegrc(1000.0, 100.0, 5, 1e-300, 1.0);
                  t.expect(ad.transform([](double x) { return std::isfinite(x); }).value_or(true),
                           "amordegrc(tiny rate) -> finite or error, no UB");
                  // Overflow path: individually-finite cost/rate whose product is +inf makes the
                  // internal `full` a NaN; it must be refused before the int64 cast (no UB).
                  const auto ov = amorlinc(1e200, 0.0, 1, 1e200, 1.0);
                  t.expect(!ov.has_value(), "amorlinc(overflowing cost*rate) -> domain_error");
              })
        .test("a CVaR instance at the documented scenario/asset caps still fits the simplex",
              [](TestContext& t) {
                  // Invariant (riskextra.cppm kMaxScenarios note): a within-cap CVaR always fits
                  // the LP tableau. Regression for the kMaxLpCells bound, which must not reject a
                  // large-scenario instance (1024 x 8 => ~1.07e6 tableau cells).
                  constexpr std::size_t S = 1024;
                  constexpr std::size_t N = 8;
                  std::vector<std::vector<double>> scen(S, std::vector<double>(N, 0.0));
                  for (std::size_t i = 0; i < S; ++i) {
                      for (std::size_t j = 0; j < N; ++j) {
                          // Deterministic, finite, asset-dependent returns with dispersion.
                          const double phase = static_cast<double>(i) * 0.01 +
                                               static_cast<double>(j);
                          scen[i][j] = 0.001 * static_cast<double>(j + 1) +
                                       0.02 * std::sin(phase) - 0.01;
                      }
                  }
                  const auto r = cvar_optimal_weights(scen, 0.95);
                  t.expect(r.has_value(),
                           "1024-scenario x 8-asset CVaR fits the tableau (not over-rejected)");
                  if (r.has_value()) {
                      double wsum = 0.0;
                      t.with(r, "r has a value", [&](const auto& value) {
                          for (const double w : value.weights) { wsum += w; }
                      });
                      t.expect(std::abs(wsum - 1.0) < 1e-6, "CVaR weights sum to 1");
                  }
              })
        .run();
}
