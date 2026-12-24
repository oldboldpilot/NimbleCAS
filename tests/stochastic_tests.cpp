// Tests for nimblecas.stochastic: Markov chains (exact stationary/hitting), WSS sample
// analysis, AR/MA/ARMA correlation, power spectral density (numeric), ergodicity.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.matrix;
import nimblecas.stats;
import nimblecas.stochastic;
import nimblecas.testing;

using nimblecas::MathError;
using nimblecas::Matrix;
using nimblecas::Rational;
using nimblecas::StabilityCertificate;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

[[nodiscard]] auto rat(std::int64_t n, std::int64_t d) -> Rational {
    return Rational::make(n, d).value_or(Rational::from_int(-987654321));
}

[[nodiscard]] auto ints(const std::vector<std::int64_t>& vs) -> std::vector<Rational> {
    std::vector<Rational> out;
    out.reserve(vs.size());
    for (const std::int64_t v : vs) {
        out.push_back(Rational::from_int(v));
    }
    return out;
}

// Build a Matrix from an initializer of rational rows (asserts on success for tests).
[[nodiscard]] auto mat(std::vector<std::vector<Rational>> rows) -> Matrix {
    return Matrix::from_rows(std::move(rows)).value_or(Matrix::zero(0, 0));
}

[[nodiscard]] auto close(double got, double expected, double tol = 1e-9) -> bool {
    return std::abs(got - expected) < tol;
}

// Verify pi P == pi exactly (pi as a row vector against transition matrix P).
[[nodiscard]] auto pi_fixed_point(const std::vector<Rational>& pi, const Matrix& p) -> bool {
    const std::size_t n = pi.size();
    for (std::size_t j = 0; j < n; ++j) {
        Rational acc;  // 0/1
        for (std::size_t i = 0; i < n; ++i) {
            acc = (acc + pi[i].multiply(p.at(i, j))).value_or(Rational::from_int(-987654321));
        }
        if (!(acc == pi[j])) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] auto sum_is_one(const std::vector<Rational>& pi) -> bool {
    Rational acc;  // 0/1
    for (const Rational& v : pi) {
        acc = acc.add(v).value_or(Rational::from_int(-987654321));
    }
    return acc == Rational::from_int(1);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.stochastic")
        .test("markov_stationary_2x2_exact",
              [](TestContext& t) {
                  // P = [[3/4, 1/4], [1/2, 1/2]] -> pi = [2/3, 1/3].
                  const auto p = mat({{rat(3, 4), rat(1, 4)}, {rat(1, 2), rat(1, 2)}});
                  t.with(nimblecas::stationary_distribution(p), "stationary_distribution gives a value", [&](auto pi) {
                      t.expect(pi.size() == 2, "pi has two components");
                      t.expect(pi[0] == rat(2, 3) && pi[1] == rat(1, 3), "pi == [2/3, 1/3]");
                      t.expect(pi_fixed_point(pi, p), "pi P == pi exactly");
                      t.expect(sum_is_one(pi), "sum pi == 1");
                  });
              })
        .test("markov_stationary_3x3_exact",
              [](TestContext& t) {
                  // P = [[1/2,1/2,0],[1/4,1/2,1/4],[0,1/2,1/2]] -> pi = [1/4,1/2,1/4].
                  const auto p = mat({{rat(1, 2), rat(1, 2), Rational{}},
                                      {rat(1, 4), rat(1, 2), rat(1, 4)},
                                      {Rational{}, rat(1, 2), rat(1, 2)}});
                  t.with(nimblecas::stationary_distribution(p), "stationary_distribution gives a value", [&](auto pi) {
                      t.expect(pi[0] == rat(1, 4) && pi[1] == rat(1, 2) && pi[2] == rat(1, 4),
                               "pi == [1/4, 1/2, 1/4]");
                      t.expect(pi_fixed_point(pi, p), "pi P == pi exactly (3x3)");
                      t.expect(sum_is_one(pi), "sum pi == 1 (3x3)");
                  });
              })
        .test("n_step_transition_row_stochastic",
              [](TestContext& t) {
                  const auto p = mat({{rat(3, 4), rat(1, 4)}, {rat(1, 2), rat(1, 2)}});
                  // P^0 == identity.
                  t.with(nimblecas::n_step_transition(p, 0), "n_step_transition gives a value", [&](const auto& p0) {
                      t.expect(p0.is_equal(Matrix::identity(2)), "P^0 == I");
                  });
                  // P^1 == P.
                  t.with(nimblecas::n_step_transition(p, 1), "n_step_transition gives a value", [&](const auto& p1) {
                      t.expect(p1.is_equal(p), "P^1 == P");
                  });
                  // P^3 stays row-stochastic exactly.
                  t.with(nimblecas::n_step_transition(p, 3), "n_step_transition gives a value", [&](const auto& p3) {
                      t.expect(nimblecas::is_stochastic(p3) == true, "P^3 is row-stochastic");
                  });
              })
        .test("is_stochastic_true_and_false",
              [](TestContext& t) {
                  const auto good = mat({{rat(3, 4), rat(1, 4)}, {rat(1, 2), rat(1, 2)}});
                  t.expect(nimblecas::is_stochastic(good) == true, "valid row-stochastic P");
                  // Row 0 sums to 3/4 != 1.
                  const auto bad_sum = mat({{rat(1, 2), rat(1, 4)}, {rat(1, 2), rat(1, 2)}});
                  t.expect(nimblecas::is_stochastic(bad_sum) == false, "row not summing to 1");
                  // A negative entry.
                  const auto bad_neg = mat({{rat(3, 2), rat(-1, 2)}, {rat(1, 2), rat(1, 2)}});
                  t.expect(nimblecas::is_stochastic(bad_neg) == false, "negative entry rejected");
                  // Non-square is not stochastic.
                  const auto rect = mat({{rat(1, 2), rat(1, 4), rat(1, 4)}});
                  t.expect(nimblecas::is_stochastic(rect) == false, "non-square is not stochastic");
              })
        .test("irreducible_and_aperiodic",
              [](TestContext& t) {
                  const auto p = mat({{rat(3, 4), rat(1, 4)}, {rat(1, 2), rat(1, 2)}});
                  t.expect(nimblecas::is_irreducible(p) == true, "chain is irreducible");
                  t.expect(nimblecas::is_aperiodic(p) == true, "chain is aperiodic");
                  // A pure cycle 0->1->2->0 is irreducible but has period 3.
                  const auto cyc = mat({{Rational{}, Rational::from_int(1), Rational{}},
                                        {Rational{}, Rational{}, Rational::from_int(1)},
                                        {Rational::from_int(1), Rational{}, Rational{}}});
                  t.expect(nimblecas::is_irreducible(cyc) == true, "cycle is irreducible");
                  t.expect(nimblecas::is_aperiodic(cyc) == false, "cycle is periodic (period 3)");
              })
        .test("mean_first_passage_and_recurrence",
              [](TestContext& t) {
                  const auto p = mat({{rat(3, 4), rat(1, 4)}, {rat(1, 2), rat(1, 2)}});
                  t.with(nimblecas::mean_first_passage_times(p), "mean_first_passage_times gives a value", [&](const auto& m) {
                      // Mean recurrence times are 1/pi_i: 1/(2/3)=3/2, 1/(1/3)=3.
                      t.expect(m.at(0, 0) == rat(3, 2), "mean recurrence of state 0 == 3/2");
                      t.expect(m.at(1, 1) == Rational::from_int(3), "mean recurrence of state 1 == 3");
                      // First passage 0->1 is 4 and 1->0 is 2 for this chain.
                      t.expect(m.at(0, 1) == Rational::from_int(4), "E[hit 1 | start 0] == 4");
                      t.expect(m.at(1, 0) == Rational::from_int(2), "E[hit 0 | start 1] == 2");
                  });
              })
        .test("ergodic_stationary_mean_exact",
              [](TestContext& t) {
                  const auto p = mat({{rat(3, 4), rat(1, 4)}, {rat(1, 2), rat(1, 2)}});
                  // f(state) = [3, 0]; stationary mean = 2/3*3 + 1/3*0 = 2.
                  const auto f = ints({3, 0});
                  t.with(nimblecas::ergodic_mean(p, std::span<const Rational>{f}), "ergodic_mean gives a value", [&](const auto& em) {
                      t.expect(em == Rational::from_int(2), "ergodic (space) mean == 2");
                  });
              })
        .test("ctmc_stationary_exact",
              [](TestContext& t) {
                  // Generator Q = [[-1, 1], [2, -2]] -> pi Q = 0 -> pi = [2/3, 1/3].
                  const auto q = mat({{rat(-1, 1), rat(1, 1)}, {rat(2, 1), rat(-2, 1)}});
                  t.expect(nimblecas::is_generator(q) == true, "Q is a valid generator");
                  t.with(nimblecas::ctmc_stationary_distribution(q), "ctmc_stationary_distribution gives a value", [&](auto pi) {
                      t.expect(pi[0] == rat(2, 3) && pi[1] == rat(1, 3), "CTMC pi == [2/3, 1/3]");
                      t.expect(sum_is_one(pi), "CTMC sum pi == 1");
                  });
                  // A matrix whose row does not sum to 0 is not a generator.
                  const auto notgen = mat({{rat(-1, 1), rat(2, 1)}, {rat(2, 1), rat(-2, 1)}});
                  t.expect(nimblecas::is_generator(notgen) == false, "row-sum != 0 rejected");
              })
        .test("autocovariance_exact_R0_is_variance",
              [](TestContext& t) {
                  const auto x = ints({1, 2, 3});
                  const std::span<const Rational> sx{x};
                  // Biased R(0) equals the population variance 2/3.
                  t.with(nimblecas::autocovariance_at(sx, 0, true), "autocovariance_at gives a value", [&](const auto& r0) {
                      t.expect(r0 == rat(2, 3), "biased R(0) == 2/3");
                      t.expect(r0 == nimblecas::variance(sx, false),
                               "R(0) == population variance");
                  });
                  // Autocorrelation is 1 at lag 0.
                  t.with(nimblecas::autocorrelation(sx, 1, true), "autocorrelation gives a value", [&](auto rho) {
                      t.expect(rho[0] == Rational::from_int(1), "rho(0) == 1");
                  });
                  // A record with genuine lag-1 structure: {1,2,1,2}, rho(1) = -3/4.
                  const auto y = ints({1, 2, 1, 2});
                  t.with(nimblecas::autocorrelation(std::span<const Rational>{y}, 1, true), "autocorrelation gives a value", [&](auto rhoy) {
                      t.expect(rhoy[1] == rat(-3, 4), "rho(1) of {1,2,1,2} == -3/4");
                  });
              })
        .test("cross_covariance_exact",
              [](TestContext& t) {
                  const auto x = ints({1, 2, 3});
                  const auto y = ints({3, 2, 1});
                  // Biased lag-0 cross-covariance == population covariance == -2/3.
                  t.with(nimblecas::cross_covariance_at(std::span<const Rational>{x},
                                                           std::span<const Rational>{y}, 0, true), "cross_covariance_at gives a value", [&](const auto& c0) {
                      t.expect(c0 == rat(-2, 3), "cross-cov at lag 0 == -2/3");
                  });
                  // Self cross-covariance at lag 0 equals the biased autocovariance.
                  t.with(nimblecas::cross_covariance_at(std::span<const Rational>{x},
                                                             std::span<const Rational>{x}, 0, true), "cross_covariance_at gives a value", [&](const auto& self) {
                      t.expect(self == nimblecas::autocovariance_at(std::span<const Rational>{x}, 0, true)
                                           ,
                               "cross-cov(x,x,0) == autocov(x,0)");
                  });
              })
        .test("is_wss_diagnostic",
              [](TestContext& t) {
                  // A repeating record: the two halves match exactly -> WSS-consistent.
                  const auto stat = ints({1, 2, 1, 2, 1, 2, 1, 2});
                  t.expect(nimblecas::is_wss(std::span<const Rational>{stat}, 1) == true,
                           "repeating record diagnoses as WSS");
                  // A record with a mean shift between halves -> not WSS.
                  const auto shift = ints({1, 1, 1, 1, 5, 5, 5, 5});
                  t.expect(nimblecas::is_wss(std::span<const Rational>{shift}, 1) == false,
                           "mean-shifted record diagnoses as non-WSS");
              })
        .test("ar1_yule_walker_exact",
              [](TestContext& t) {
                  // AR(1) with phi = 1/2: rho(k) = (1/2)^k exactly.
                  const auto ar = std::vector<Rational>{rat(1, 2)};
                  t.with(nimblecas::yule_walker_autocorrelation(std::span<const Rational>{ar}, 4), "yule_walker_autocorrelation gives a value", [&](auto rho) {
                      t.expect(rho[0] == Rational::from_int(1), "rho(0) == 1");
                      t.expect(rho[1] == rat(1, 2), "rho(1) == 1/2");
                      t.expect(rho[2] == rat(1, 4), "rho(2) == 1/4");
                      t.expect(rho[3] == rat(1, 8), "rho(3) == 1/8");
                      t.expect(rho[4] == rat(1, 16), "rho(4) == 1/16");
                  });
                  // Process variance with sigma^2 = 1: gamma(0) = 1 / (1 - 1/4) = 4/3.
                  t.with(nimblecas::ar_autocovariance(std::span<const Rational>{ar},
                                                            Rational::from_int(1), 2), "ar_autocovariance gives a value", [&](auto gamma) {
                      t.expect(gamma[0] == rat(4, 3), "AR(1) variance gamma(0) == 4/3");
                      t.expect(gamma[1] == rat(2, 3), "gamma(1) == gamma(0)*rho(1) == 2/3");
                  });
              })
        .test("ar_stationarity_certificate",
              [](TestContext& t) {
                  // |phi| < 1 -> root 1/phi = 2 outside unit circle -> stable.
                  const auto stable = std::vector<Rational>{rat(1, 2)};
                  t.expect(nimblecas::ar_is_stationary(std::span<const Rational>{stable}) ==
                               StabilityCertificate::stable,
                           "AR(1) phi=1/2 is stationary");
                  // phi = 2 -> root 1/2 inside unit circle -> unstable.
                  const auto unstable = std::vector<Rational>{Rational::from_int(2)};
                  t.expect(nimblecas::ar_is_stationary(std::span<const Rational>{unstable}) ==
                               StabilityCertificate::unstable,
                           "AR(1) phi=2 is non-stationary");
                  // Phi(z) = 1 - z^2/2 has roots +-sqrt(2): irrational, unenumerated over Q.
                  const auto irr = std::vector<Rational>{Rational{}, rat(1, 2)};
                  t.expect(nimblecas::ar_is_stationary(std::span<const Rational>{irr}) ==
                               StabilityCertificate::indeterminate,
                           "irrational roots -> indeterminate (honest)");
              })
        .test("ma1_autocovariance_exact",
              [](TestContext& t) {
                  // MA(1) theta = 1/3, sigma^2 = 1: gamma(0)=10/9, gamma(1)=1/3, gamma(2)=0.
                  const auto ma = std::vector<Rational>{rat(1, 3)};
                  t.with(nimblecas::ma_autocovariance(std::span<const Rational>{ma},
                                                            Rational::from_int(1), 3), "ma_autocovariance gives a value", [&](auto gamma) {
                      t.expect(gamma[0] == rat(10, 9), "MA(1) gamma(0) == 10/9");
                      t.expect(gamma[1] == rat(1, 3), "MA(1) gamma(1) == 1/3");
                      t.expect(gamma[2] == Rational{}, "MA(1) gamma(2) == 0");
                      t.expect(gamma[3] == Rational{}, "MA(1) gamma(3) == 0");
                  });
                  // MA(1) with |theta| < 1 is invertible.
                  t.expect(nimblecas::ma_is_invertible(std::span<const Rational>{ma}) ==
                               StabilityCertificate::stable,
                           "MA(1) theta=1/3 is invertible");
              })
        .test("psd_white_noise_flat_numeric",
              [](TestContext& t) {
                  // White-noise autocovariance R = [1, 0, 0]: S(f) is flat at 1.
                  const auto acov = ints({1, 0, 0});
                  t.with(nimblecas::power_spectral_density(std::span<const Rational>{acov}, 5), "power_spectral_density gives a value", [&](const auto& spec) {
                      t.expect(spec.values.size() == 5, "spectrum has 5 samples");
                      bool flat = true;
                      for (const double v : spec.values) {
                          flat = flat && close(v, 1.0);
                      }
                      t.expect(flat, "white-noise PSD is flat at 1.0");
                  });
                  // ARMA closed form with no AR/MA terms and sigma^2 = 2 is flat at 2.
                  const std::vector<Rational> none;
                  t.with(nimblecas::arma_spectral_density(std::span<const Rational>{none},
                                                                std::span<const Rational>{none}, 2.0, 4), "arma_spectral_density gives a value", [&](const auto& aspec) {
                      bool flat2 = true;
                      for (const double v : aspec.values) {
                          flat2 = flat2 && close(v, 2.0);
                      }
                      t.expect(flat2, "white-noise ARMA PSD is flat at sigma^2 = 2");
                  });
              })
        .test("domain_errors",
              [](TestContext& t) {
                  // Non-square P -> stationary_distribution domain_error.
                  const auto rect = mat({{rat(1, 2), rat(1, 4), rat(1, 4)}});
                  t.expect(nimblecas::stationary_distribution(rect) ==
                               std::unexpected(MathError::domain_error),
                           "non-square P is domain_error");
                  // Non-stochastic square P -> domain_error.
                  const auto bad = mat({{rat(1, 2), rat(1, 4)}, {rat(1, 2), rat(1, 2)}});
                  t.expect(nimblecas::stationary_distribution(bad) ==
                               std::unexpected(MathError::domain_error),
                           "non-stochastic P is domain_error");
                  // Too-short record: lag >= N.
                  const auto x = ints({1, 2});
                  t.expect(nimblecas::autocovariance_at(std::span<const Rational>{x}, 2, true) ==
                               std::unexpected(MathError::domain_error),
                           "lag >= N is domain_error");
                  // is_wss on a too-short record.
                  const auto tiny = ints({1, 2});
                  t.expect(nimblecas::is_wss(std::span<const Rational>{tiny}, 1) ==
                               std::unexpected(MathError::domain_error),
                           "is_wss with max_lag too large is domain_error");
              })
        .test("absorbing_chain_fundamental_exact",
              [](TestContext& t) {
                  // States {0,1} transient, {2} absorbing. From 0: ->1 or ->2 (1/2 each);
                  // from 1: ->0 or ->2 (1/2 each). Q = [[0,1/2],[1/2,0]], R = [[1/2],[1/2]].
                  const auto p = mat({{Rational{}, rat(1, 2), rat(1, 2)},
                                      {rat(1, 2), Rational{}, rat(1, 2)},
                                      {Rational{}, Rational{}, Rational::from_int(1)}});
                  t.with(nimblecas::absorbing_analysis(p), "absorbing_analysis gives a value", [&](auto ac) {
                      t.expect(ac.transient.size() == 2 && ac.transient[0] == 0 && ac.transient[1] == 1,
                               "transient states are {0, 1}");
                      t.expect(ac.absorbing.size() == 1 && ac.absorbing[0] == 2,
                               "absorbing state is {2}");
                      // N = (I - Q)^{-1} = [[4/3, 2/3], [2/3, 4/3]].
                      t.expect(ac.fundamental.at(0, 0) == rat(4, 3) && ac.fundamental.at(0, 1) == rat(2, 3),
                               "N row 0 == [4/3, 2/3]");
                      t.expect(ac.fundamental.at(1, 0) == rat(2, 3) && ac.fundamental.at(1, 1) == rat(4, 3),
                               "N row 1 == [2/3, 4/3]");
                      // Expected steps to absorption t = N 1 == [2, 2].
                      t.expect(ac.expected_steps.size() == 2 &&
                                   ac.expected_steps[0] == Rational::from_int(2) &&
                                   ac.expected_steps[1] == Rational::from_int(2),
                               "expected steps to absorption == [2, 2]");
                      // Only one absorbing state: absorbed there with probability 1.
                      t.expect(ac.absorption_probabilities.at(0, 0) == Rational::from_int(1) &&
                                   ac.absorption_probabilities.at(1, 0) == Rational::from_int(1),
                               "absorption probabilities == [[1], [1]]");
                  });
                  // A chain with no absorbing state is not an absorbing chain.
                  const auto noabs = mat({{rat(3, 4), rat(1, 4)}, {rat(1, 2), rat(1, 2)}});
                  t.expect(nimblecas::absorbing_analysis(noabs) == std::unexpected(MathError::domain_error),
                           "no absorbing state is domain_error");
              })
        .test("resolvent_exact_at_rational_s",
              [](TestContext& t) {
                  // Q = [[-1, 1], [2, -2]], s = 1: (sI - Q) = [[2,-1],[-2,3]], det 4,
                  // inverse [[3/4,1/4],[1/2,1/2]].
                  const auto q = mat({{rat(-1, 1), rat(1, 1)}, {rat(2, 1), rat(-2, 1)}});
                  t.with(nimblecas::markov_resolvent(q, Rational::from_int(1)), "markov_resolvent gives a value", [&](const auto& rv) {
                      t.expect(rv.at(0, 0) == rat(3, 4) && rv.at(0, 1) == rat(1, 4), "resolvent row 0");
                      t.expect(rv.at(1, 0) == rat(1, 2) && rv.at(1, 1) == rat(1, 2), "resolvent row 1");
                  });
                  // s = 0 is an eigenvalue of a generator (rows sum to 0) -> singular.
                  t.expect(nimblecas::markov_resolvent(q, Rational{}) == std::unexpected(MathError::domain_error),
                           "s at an eigenvalue is domain_error");
              })
        .test("gamblers_ruin_symmetric_exact",
              [](TestContext& t) {
                  // {0..4}, p = 1/2: ruin prob from k = (4 - k)/4.
                  const auto half = rat(1, 2);
                  t.expect(nimblecas::gamblers_ruin_probability(4, 1, half) == rat(3, 4),
                           "ruin(4, 1, 1/2) == 3/4");
                  t.expect(nimblecas::gamblers_ruin_probability(4, 2, half) == rat(1, 2),
                           "ruin(4, 2, 1/2) == 1/2");
                  t.expect(nimblecas::gamblers_ruin_probability(4, 3, half) == rat(1, 4),
                           "ruin(4, 3, 1/2) == 1/4");
                  // Boundaries.
                  t.expect_that(nimblecas::gamblers_ruin_probability(4, 0, half), [&](const auto& value) {
                      return value == Rational::from_int(1);
                  }, "ruin at barrier 0 == 1");
                  t.expect(nimblecas::gamblers_ruin_probability(4, 4, half) == Rational{},
                           "ruin at barrier N == 0");
                  // Duration k(N - k): D(1) = 3, D(2) = 4.
                  t.expect_that(nimblecas::gamblers_ruin_duration(4, 1, half), [&](const auto& value) {
                      return value == Rational::from_int(3);
                  }, "duration(4, 1, 1/2) == 3");
                  t.expect_that(nimblecas::gamblers_ruin_duration(4, 2, half), [&](const auto& value) {
                      return value == Rational::from_int(4);
                  }, "duration(4, 2, 1/2) == 4");
              })
        .test("gamblers_ruin_biased_exact",
              [](TestContext& t) {
                  // {0,1,2}, p = 2/3 (r = q/p = 1/2), k = 1: ruin = 1/3, duration = 1.
                  const auto p23 = rat(2, 3);
                  t.expect(nimblecas::gamblers_ruin_probability(2, 1, p23) == rat(1, 3),
                           "biased ruin(2, 1, 2/3) == 1/3");
                  t.expect_that(nimblecas::gamblers_ruin_duration(2, 1, p23), [&](const auto& value) {
                      return value == Rational::from_int(1);
                  }, "biased duration(2, 1, 2/3) == 1");
                  // p outside (0, 1) is a domain_error.
                  t.expect(nimblecas::gamblers_ruin_probability(4, 1, Rational{}) ==
                               std::unexpected(MathError::domain_error),
                           "p = 0 is domain_error");
                  t.expect(nimblecas::gamblers_ruin_probability(4, 1, Rational::from_int(1)) ==
                               std::unexpected(MathError::domain_error),
                           "p = 1 is domain_error");
              })
        .test("birth_death_stationary_exact",
              [](TestContext& t) {
                  // 3 states, birth = [1, 1], death = [2, 2]: unnormalised [1, 1/2, 1/4],
                  // total 7/4 -> pi = [4/7, 2/7, 1/7].
                  const auto birth = std::vector<Rational>{Rational::from_int(1), Rational::from_int(1)};
                  const auto death = std::vector<Rational>{Rational::from_int(2), Rational::from_int(2)};
                  t.with(nimblecas::birth_death_stationary(std::span<const Rational>{birth},
                                                              std::span<const Rational>{death}), "birth_death_stationary gives a value", [&](auto pi) {
                      t.expect(pi.size() == 3, "three-state stationary law");
                      t.expect(pi[0] == rat(4, 7) && pi[1] == rat(2, 7) && pi[2] == rat(1, 7),
                               "pi == [4/7, 2/7, 1/7]");
                      t.expect(sum_is_one(pi), "birth-death pi sums to 1");
                  });
                  // A negative rate is a domain_error.
                  const auto badrate = std::vector<Rational>{rat(-1, 1), Rational::from_int(1)};
                  t.expect(nimblecas::birth_death_stationary(std::span<const Rational>{badrate},
                                                             std::span<const Rational>{death})
                                    == std::unexpected(MathError::domain_error),
                           "negative rate is domain_error");
              })
        .test("too_many_lags_are_refused_before_any_memory_is_taken",
              [](TestContext& t) {
                  constexpr std::size_t most = std::numeric_limits<std::size_t>::max();
                  const std::vector<Rational> x{Rational::from_int(1), Rational::from_int(2), Rational::from_int(4)};
                  for (const std::size_t lag : {std::size_t{3}, most - 1, most}) {
                      t.expect_error(nimblecas::autocovariance(x, lag, true), MathError::domain_error, "no pair is so far apart");
                      t.expect_error(nimblecas::cross_covariance(x, x, lag, true), MathError::domain_error, "nor in two samples");
                  }
                  for (const std::size_t lag : {nimblecas::kMaxLag + 1, most}) {
                      t.expect_error(nimblecas::yule_walker_autocorrelation(x, lag), MathError::domain_error, "the lags of an AR process");
                      t.expect_error(nimblecas::ma_autocovariance(x, x.front(), lag), MathError::domain_error, "the lags of an MA process");
                      t.expect_error(nimblecas::arma_spectral_density({}, x, 1.0, lag), MathError::domain_error, "the frequencies");
                  }
              })
        .test("arima_differencing_exact",
              [](TestContext& t) {
                  // nabla^1 {1,4,9,16} == {3,5,7}.
                  const auto x = ints({1, 4, 9, 16});
                  t.with(nimblecas::difference(std::span<const Rational>{x}, 1), "difference gives a value", [&](auto d1) {
                      t.expect(d1.size() == 3 && d1[0] == Rational::from_int(3) &&
                                   d1[1] == Rational::from_int(5) && d1[2] == Rational::from_int(7),
                               "nabla^1 {1,4,9,16} == {3,5,7}");
                      // Round-trip: integrate back with the dropped leading value x_0 = 1.
                      const auto c1 = ints({1});
                      t.with(nimblecas::integrate(std::span<const Rational>{d1},
                                                       std::span<const Rational>{c1}), "integrate gives a value", [&](const auto& back) {
                          t.expect(back == x, "integrate(nabla x, {x_0}) == x");
                      });
                  });
                  // nabla^2 {1,4,9,16} == {2,2}; integrate back with [x_0, (nabla x)_0] = [1, 3].
                  t.with(nimblecas::difference(std::span<const Rational>{x}, 2), "difference gives a value", [&](auto d2) {
                      t.expect(d2.size() == 2 && d2[0] == Rational::from_int(2) &&
                                   d2[1] == Rational::from_int(2),
                               "nabla^2 {1,4,9,16} == {2,2}");
                      const auto c2 = ints({1, 3});
                      t.with(nimblecas::integrate(std::span<const Rational>{d2},
                                                        std::span<const Rational>{c2}), "integrate gives a value", [&](const auto& back2) {
                          t.expect(back2 == x, "integrate(nabla^2 x, {x_0, (nabla x)_0}) == x");
                      });
                  });
                  // Differencing past the record length is a domain_error.
                  t.expect(nimblecas::difference(std::span<const Rational>{x}, 5) ==
                               std::unexpected(MathError::domain_error),
                           "d > N is domain_error");
              })
        .test("pacf_durbin_levinson_ar1_exact",
              [](TestContext& t) {
                  // AR(1) phi = 1/2: autocov proportional to rho(k) = (1/2)^k -> [1, 1/2, 1/4].
                  // PACF == [1/2, 0]: phi_{1,1} = 1/2, phi_{2,2} = 0 (AR(1) cuts off after lag 1).
                  const auto acov = std::vector<Rational>{Rational::from_int(1), rat(1, 2), rat(1, 4)};
                  t.with(nimblecas::partial_autocorrelation(std::span<const Rational>{acov}), "partial_autocorrelation gives a value", [&](auto pacf) {
                      t.expect(pacf.size() == 2, "two partial autocorrelations");
                      t.expect(pacf[0] == rat(1, 2), "phi_{1,1} == 1/2");
                      t.expect(pacf[1] == Rational{}, "phi_{2,2} == 0 (AR(1) cutoff)");
                  });
                  // Feeding the Yule-Walker autocorrelation of the same AR(1) gives the same PACF.
                  const auto ar = std::vector<Rational>{rat(1, 2)};
                  t.with(nimblecas::yule_walker_autocorrelation(std::span<const Rational>{ar}, 2), "yule_walker_autocorrelation gives a value", [&](auto rho) {
                      t.with(nimblecas::partial_autocorrelation(std::span<const Rational>{rho}), "partial_autocorrelation gives a value", [&](auto pacf2) {
                          t.expect(pacf2[0] == rat(1, 2) && pacf2[1] == Rational{},
                                   "PACF from Yule-Walker rho matches");
                      });
                  });
                  // A constant series (gamma(0) = 0) is a division_by_zero.
                  const auto zeros = ints({0, 0});
                  t.expect(nimblecas::partial_autocorrelation(std::span<const Rational>{zeros})
                                    == std::unexpected(MathError::division_by_zero),
                           "gamma(0) = 0 is division_by_zero");
              })
        .run();
}
