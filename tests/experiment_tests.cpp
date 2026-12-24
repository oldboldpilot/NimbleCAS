// Known-answer tests for nimblecas.experiment.
// @author Olumuyiwa Oluwasanmi
//
// References: SciPy 1.16 (stats.nct, ncf, t, f) for noncentral distributions and power; the
// standard 2^(5-2) design with D = AB, E = AC; the Fano plane; the known D-optimal two level
// designs.

import std;
import nimblecas.core;
import nimblecas.experiment;
import nimblecas.statbase;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto close(const Result<double>& a, double b, double tolerance = 1e-9) -> bool {
    return a.transform([&](double value) { return std::abs(value - b) <= tolerance * std::abs(b) + 1e-13; }).value_or(false);
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.experiment")
        .test("factorials",
              [](TestContext& t) {
                  const std::vector<std::size_t> levels{2, 3};
                  t.with(full_factorial(levels), "full_factorial gives a value", [&](const auto& f) {
                      t.expect(f.rows() == 6 && f.at(3, 0) == 1 && f.at(3, 1) == 1 && f.at(5, 1) == 2,
                               "mixed levels");
                  });
                  // D = AB (bits 0, 1), E = AC (bits 0, 2).
                  const std::vector<DesignWord> g{{0b011, 1}, {0b101, 1}};
                  t.with(fractional_factorial(3, g), "fractional_factorial gives a value", [&](const auto& d) {
                      t.expect(d.design.rows() == 8 && d.design.cols() == 5 && d.resolution == 3,
                               "2^(5-2)");
                      // I = ABD = ACE = BCDE.
                      std::set<std::uint32_t> words;
                      for (const auto& w : d.defining_relation) {
                          words.insert(w.factors);
                      }
                      t.expect(words == std::set<std::uint32_t>{0b01011, 0b10101, 0b11110},
                               "defining relation");
                      // A = BD = CE = ABCDE.
                      std::set<std::uint32_t> aliases;
                      t.with(effect_aliases(d, 0b00001), "effect_aliases gives a value", [&](const auto& value) {
                          for (const auto& w : value) {
                              aliases.insert(w.factors);
                          }
                      });
                      t.expect(aliases == std::set<std::uint32_t>{0b01010, 0b10100, 0b11111},
                               "aliases of A");
                  });
                  t.expect(!fractional_factorial(2, std::vector<DesignWord>{{0b100, 1}}),
                           "generator outside the base");
              })
        .test("blocks_and_surfaces",
              [](TestContext& t) {
                  t.with(balanced_incomplete_blocks(7, 3), "balanced_incomplete_blocks gives a value", [&](const auto& fano) {
                      t.expect(fano.blocks.size() == 7 && fano.replications == 3 && fano.lambda == 1,
                               "Fano plane");
                  });
                  t.with(balanced_incomplete_blocks(6, 3), "balanced_incomplete_blocks gives a value", [&](const auto& six) {
                      t.expect(six.blocks.size() == 10 && six.lambda == 2, "(6,3,2)");
                  });
                  t.with(latin_square(5, 9), "latin_square gives a value", [&](const auto& l) {
                      for (std::size_t i = 0; i < 5; ++i) {
                          std::set<std::size_t> row(l[i].begin(), l[i].end());
                          std::set<std::size_t> column;
                          for (const auto& line : l) {
                              column.insert(line[i]);
                          }
                          t.expect(row.size() == 5 && column.size() == 5, "Latin");
                      }
                  });
                  t.with(central_composite(2, 3), "central_composite gives a value", [&](const auto& c) {
                      t.expect(c.rows() == 11 && close(c.at(4, 0), -std::sqrt(2.0)) &&
                                   c.at(8, 0) == 0,
                               "central composite");
                  });
                  t.with(box_behnken(3, 3), "box_behnken gives a value", [&](const auto& b) {
                      t.expect(b.rows() == 15 && b.at(0, 2) == 0 && b.at(4, 1) == 0, "Box-Behnken");
                  });
                  t.expect(box_behnken(6, 1) == std::unexpected(MathError::not_implemented), "six");
              })
        .test("d_optimal",
              [](TestContext& t) {
                  // Model 1, x1, x2 on the 3 x 3 grid: the four corners, det = 4^3.
                  std::vector<std::vector<double>> rows;
                  for (const double a : {-1.0, 0.0, 1.0}) {
                      for (const double b : {-1.0, 0.0, 1.0}) {
                          rows.push_back({1, a, b});
                      }
                  }
                  t.with(RealMatrix::from_rows(rows).and_then([&](const auto& value) { return d_optimal(value, 4, 1); }), "from_rows gives a value", [&](const auto& d) {
                      t.expect(close(d.log_determinant, std::log(64.0)), "corners");
                      t.expect(d.runs == std::vector<std::size_t>{0, 2, 6, 8}, "which runs");
                  });
              })
        .test("noncentral_t_accuracy",
              [](TestContext& t) {
                  // mpmath quadrature, 30 digits.
                  for (const auto& [x, df, nc, expected] :
                       {std::array{2.0, 1.2, 0.3, 0.81389463229859329},
                           std::array{-2.0, 1.5, 1.0, 0.021143862859543301},
                           std::array{1.0, 2.5, 0.0, 0.79796948636086327},
                           std::array{-40.0, 200.0, 0.0, 1.1243698267601665e-97},
                           std::array{-1000.0, 1.5, 2.0, 1.8435434664107622e-7},
                           std::array{2.0, 100000000.0, 1.0, 0.84134474243898211}}) {
                      const auto p = noncentral_t_cdf(x, df, nc);
                      t.expect(p && std::abs(*p / expected - 1.0) < 1e-11,
                               std::format("nct({}, {}, {})", x, df, nc));
                  }
                  // Without an effect the power is the level.
                  const auto a = power_anova(0.0, 3, 20, 1e-12);
                  t.expect(a && std::abs(*a / 1e-12 - 1.0) < 1e-9, "power of ANOVA at a tiny level");
              })
        .test("noncentral_distributions",
              [](TestContext& t) {
                  const auto nct = [&](double x, double df, double nc, double expected) {
                      t.expect(close(noncentral_t_cdf(x, df, nc), expected), "nct");
                  };
                  nct(2.0, 10, 1.5, 0.6591540724421909);
                  nct(-1.0, 5, 0.5, 0.08244409105672337);
                  nct(3.0, 1, 2.0, 0.5248571617336879);
                  nct(2.1, 58, 2.5, 0.34399109146653933);
                  nct(1.0, 2, -1.0, 0.9579437362562951);
                  nct(5.0, 3, 4.0, 0.5862625421019767);
                  nct(40, 4, 20, 0.9090401872375166);
                  const auto ncf = [&](double x, double a, double b, double nc, double expected) {
                      t.expect(close(noncentral_f_cdf(x, a, b, nc), expected, 1e-8),
                               "ncf");
                  };
                  ncf(3.0, 3, 20, 5.0, 0.6136366015817301);
                  ncf(2.5, 2, 97, 12.0, 0.08112256423851245);
                  ncf(1.0, 5, 10, 0.0, 0.5348805734622);
                  ncf(4.0, 1, 8, 300.0, 1.664611717348129e-40);
              })
        .test("power",
              [](TestContext& t) {
                  t.expect(close(power_t_test(0.5, 64, 0.05, TDesign::two_sample),
                                 0.8014595579287103),
                           "two sample");
                  t.expect(sample_size_t_test(0.5, 0.05, 0.8, TDesign::two_sample) == 64,
                           "n = 64");
                  t.expect(close(power_t_test(0.8, 15, 0.01, TDesign::one_sample, false),
                                 0.6805257743882545),
                           "one sample");
                  t.expect(close(power_anova(0.25, 4, 45, 0.05), 0.8039869128651757) &&
                               sample_size_anova(0.25, 4, 0.05, 0.8) == 45,
                           "ANOVA");
                  t.expect(close(power_anova(0.4, 3, 10, 0.01), 0.20711166126046196),
                           "ANOVA small");
                  t.expect(close(power_two_proportions(0.3, 0.5, 93, 0.05),
                                 0.8000055747840035) &&
                               sample_size_two_proportions(0.3, 0.5, 0.05, 0.8) == 93,
                           "proportions");
                  t.expect(!sample_size_t_test(0.0, 0.05, 0.8, TDesign::one_sample), "no effect");
              })
        .run();
}
