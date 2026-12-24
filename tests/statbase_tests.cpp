// Known-answer tests for nimblecas.statbase. The linear algebra values are hand derivations; the
// tail probabilities are from mpmath / published tables.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.statbase;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto close(const Result<double>& a, double b, double tolerance = 1e-12) -> bool {
    return a.transform([&](double value) { return std::abs(value - b) <= tolerance * std::max(1.0, std::abs(b)); }).value_or(false);
}

auto relative(const Result<double>& a, double b, double tolerance) -> bool {
    return a && std::abs(*a - b) <= tolerance * std::abs(b);
}

auto matrix(std::vector<std::vector<double>> rows) -> RealMatrix {
    return RealMatrix::from_rows(rows).transform([&](const auto& value) -> RealMatrix { return value; }).value_or(RealMatrix{});
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.statbase")
        .test("matrix_basics",
              [](TestContext& t) {
                  const auto a = matrix({{1, 2}, {3, 4}, {5, 6}});
                  t.expect(a.rows() == 3 && a.cols() == 2 && a.at(2, 1) == 6.0, "shape");
                  t.expect(a.column(1) == std::vector<double>{2, 4, 6}, "column");
                  t.with(real_product(real_transpose(a), a), "real_product gives a value", [&](const auto& gram) {
                      t.expect(gram == matrix({{35, 44}, {44, 56}}), "A'A");
                  });
                  t.expect(with_intercept(a).at(1, 0) == 1.0 && with_intercept(a).at(1, 2) == 4.0,
                           "intercept column");
                  t.expect(!RealMatrix::from_rows({{1.0}, {1.0, 2.0}}), "ragged");
                  t.expect(!real_product(a, a), "shape mismatch");
              })
        .test("least_squares_by_hand",
              [](TestContext& t) {
                  // x = 0..3, y = 1, 3, 4, 8: slope 11/5, intercept 7/10, RSS 9/5.
                  const auto x = matrix({{1, 0}, {1, 1}, {1, 2}, {1, 3}});
                  const std::vector<double> y{1, 3, 4, 8};
                  t.with(householder_least_squares(x, y), "householder_least_squares gives a value", [&](const auto& fit) {
                      t.expect(close(fit.coefficients[0], 0.7) && close(fit.coefficients[1], 2.2),
                               "coefficients");
                      t.expect(close(fit.residual_sum_squares, 1.8), "rss");
                      t.expect(close(fit.unscaled_covariance.at(0, 0), 0.7) &&
                                   close(fit.unscaled_covariance.at(0, 1), -0.3) &&
                                   close(fit.unscaled_covariance.at(1, 1), 0.2),
                               "(X'X)^-1");
                  });
                  t.expect(!householder_least_squares(matrix({{1, 2}, {2, 4}, {3, 6}}),
                                                      std::vector<double>{1, 2, 3}),
                           "rank deficiency");
              })
        .test("cholesky_and_eigen",
              [](TestContext& t) {
                  const auto a = matrix({{4, 2}, {2, 3}});
                  t.with(spd_cholesky(a), "spd_cholesky gives a value", [&](const auto& l) {
                      t.expect(close(l.at(0, 0), 2) && close(l.at(1, 0), 1) &&
                                   close(l.at(1, 1), std::sqrt(2.0)),
                               "factor");
                  });
                  t.with(spd_solve(a, std::vector<double>{2, 1}), "spd_solve gives a value", [&](const auto& x) {
                      t.expect(close(x[0], 0.5) && close(x[1], 0.0), "solve");
                  });
                  t.expect_that(spd_inverse(a), [&](const auto& value) { return close(value.at(1, 1), 0.5); }, "inverse");
                  t.expect(close(spd_log_determinant(a), std::log(8.0)), "log det");
                  t.expect(!spd_cholesky(matrix({{1, 2}, {2, 1}})), "indefinite");
                  // Eigenvalues of the second difference matrix: 2 - sqrt 2, 2, 2 + sqrt 2.
                  t.with(symmetric_eigen(matrix({{2, -1, 0}, {-1, 2, -1}, {0, -1, 2}})), "symmetric_eigen gives a value", [&](const auto& e) {
                      t.expect(close(e.values[0], 2 + std::numbers::sqrt2) && close(e.values[1], 2) &&
                                   close(e.values[2], 2 - std::numbers::sqrt2),
                               "eigenvalues");
                      t.expect(close(std::abs(e.vectors.at(1, 0)), std::numbers::sqrt2 / 2),
                               "eigenvector");
                  });
              })
        .test("summaries",
              [](TestContext& t) {
                  const std::vector<double> x{3, 1, 4, 1, 5, 9, 2, 6};
                  t.expect(close(real_mean(x), 31.0 / 8.0), "mean");
                  t.expect(close(real_variance(x), (173.0 - 961.0 / 8.0) / 7.0),
                           "variance");
                  t.expect(close(sample_median(x), 3.5), "median");
                  t.expect(average_ranks(x) ==
                               std::vector<double>{4, 1.5, 5, 1.5, 6, 8, 3, 7},
                           "ranks");
                  const std::vector<double> shifted{1e9 + 1, 1e9 + 2, 1e9 + 3};
                  t.expect(close(real_variance(shifted), 1.0), "variance of a far sample");
                  t.expect(!real_mean(std::vector<double>{}), "empty mean");
                  t.expect(!real_variance(std::vector<double>{1.0}), "one point, ddof 1");
              })
        .test("tails",
              [](TestContext& t) {
                  // mpmath: erfc(10/sqrt 2); Student t with 1 df is Cauchy; chi^2 with 2 df is
                  // exponential; F(2, 2) has P(F >= x) = 1 / (1 + x).
                  t.expect(relative(normal_two_sided(10.0), 1.5239706048321052e-23, 1e-13),
                           "normal");
                  t.expect(relative(student_t_two_sided(1.0, 1.0), 0.5, 1e-13), "t at 1");
                  t.expect(relative(student_t_two_sided(1e-3, 1.0),
                                    1.0 - 2.0 / std::numbers::pi * std::atan(1e-3), 1e-13),
                           "t near 0");
                  t.expect(relative(student_t_two_sided(1e8, 1.0),
                                    2.0 / std::numbers::pi * std::atan(1e-8), 1e-12),
                           "t far tail");
                  // mpmath betainc: 8.71993991990549e-11.
                  t.expect(relative(student_t_two_sided(11.0 / std::numbers::sqrt2, 63.0),
                                    8.71993991990549e-11, 1e-10),
                           "small t tail below sqrt df");
                  t.expect(relative(chi_square_sf(100.0, 2.0), std::exp(-50.0), 1e-12), "chi^2");
                  t.expect(relative(f_sf(9.0, 2.0, 2.0), 0.1, 1e-13), "F");
                  // mpmath, integrals of the densities.
                  t.expect(relative(student_t_two_sided(0.5, 1e14), 0.61707507745197493, 1e-13) &&
                               relative(student_t_two_sided(5.0, 1e10), 5.7330315342206475e-7, 1e-12),
                           "t with many degrees of freedom");
                  t.expect(relative(student_t_two_sided(1e160, 1.0), 6.366197723675813e-161, 1e-13) &&
                               relative(student_t_two_sided(1e200, 0.01), 0.0097052657151174, 1e-12),
                           "t whose square overflows");
                  t.expect(relative(f_sf(3.0, 2.0, 1e14), std::exp(-3.0), 1e-12), "F, df2 = 1e14");
                  t.expect(relative(chi_square_sf(20000.0, 20000.0), 0.49867019166004480, 1e-13),
                           "chi^2 at a mean of 20000");
              })
        .test("equal_and_large_numbers",
              [](TestContext& t) {
                  const std::vector<double> same(7, 0.1);
                  t.expect(nimblecas::real_variance(same) == 0.0, "the variance of equal numbers is exactly 0");
                  const std::vector<double> large{1.5e308, 1.5e308, 1.5e308};
                  t.expect(nimblecas::real_mean(large) == 1.5e308, "the sum is out of range, the mean is not");
              })
        .test("one_factor_for_several_sides",
              [](TestContext& t) {
                  // [[4, 2], [2, 3]] has the inverse [[3, -2], [-2, 4]] / 8.
                  const auto factor = nimblecas::RealMatrix::from_rows({{4.0, 2.0}, {2.0, 3.0}}).and_then(nimblecas::spd_cholesky);
                  const auto solves = [&factor](std::vector<double> b, std::vector<double> want) {
                      return factor.and_then([&b](const nimblecas::RealMatrix& l) { return nimblecas::cholesky_solve(l, b); })
                          .transform([&want](const std::vector<double>& x) {
                              return std::ranges::equal(x, want, [](double p, double q) { return std::abs(p - q) < 1e-15; });
                          })
                          .value_or(false);
                  };
                  t.expect(solves({8.0, 0.0}, {3.0, -2.0}) && solves({0.0, 8.0}, {-2.0, 4.0}), "the columns of the inverse");
                  t.expect(!solves({1.0}, {1.0}), "a side of another length");
              })
        .run();
}
