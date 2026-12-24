// Tests for nimblecas.fft: the O(n log n) numeric FFT (radix-2 Cooley-Tukey +
// Bluestein chirp-z), its inverse, the real-input convenience, and FFT-based linear
// convolution. All checks are tolerance-based — this is a NUMERICAL module.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.fft;
import nimblecas.testing;

using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using cd = std::complex<double>;

// Two complex numbers agree within tol (default 1e-9) in both parts.
[[nodiscard]] auto approx(const cd& a, const cd& b, double tol = 1e-9) -> bool {
    return std::abs(a.real() - b.real()) <= tol && std::abs(a.imag() - b.imag()) <= tol;
}

// Two complex vectors are equal length and agree elementwise within tol.
[[nodiscard]] auto approx_vec(std::span<const cd> a, std::span<const cd> b,
                              double tol = 1e-9) -> bool {
    if (a.size() != b.size()) {
        return false;
    }
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (!approx(a[i], b[i], tol)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] auto approx_real(std::span<const double> a, std::span<const double> b,
                               double tol = 1e-9) -> bool {
    if (a.size() != b.size()) {
        return false;
    }
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (std::abs(a[i] - b[i]) > tol) {
            return false;
        }
    }
    return true;
}

// Reference naive DFT for cross-checking: X_k = sum_j x_j exp(-2*pi*i*k*j/n).
[[nodiscard]] auto naive_dft(std::span<const cd> x) -> std::vector<cd> {
    const std::size_t n = x.size();
    std::vector<cd> out(n);
    for (std::size_t k = 0; k < n; ++k) {
        cd acc{0.0, 0.0};
        for (std::size_t j = 0; j < n; ++j) {
            const double angle = -2.0 * std::numbers::pi *
                                 (static_cast<double>(k) * static_cast<double>(j)) /
                                 static_cast<double>(n);
            acc += x[j] * std::polar(1.0, angle);
        }
        out[k] = acc;
    }
    return out;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.fft")
        // fft of a constant vector: only the DC (k=0) bin is non-zero.
        .test("fft_constant_vector",
              [](TestContext& t) {
                  const std::vector<cd> x = {cd{1, 0}, cd{1, 0}, cd{1, 0}, cd{1, 0}};
                  t.with(nimblecas::fft(x), "fft gives a value", [&](const auto& X) {
                      const std::vector<cd> expect = {cd{4, 0}, cd{0, 0}, cd{0, 0}, cd{0, 0}};
                      t.expect(approx_vec(X, expect), "fft({1,1,1,1}) == {4,0,0,0}");
                  });
              })
        // fft of a unit impulse at index 0: a flat all-ones spectrum.
        .test("fft_impulse",
              [](TestContext& t) {
                  const std::vector<cd> x = {cd{1, 0}, cd{0, 0}, cd{0, 0}, cd{0, 0}};
                  t.with(nimblecas::fft(x), "fft gives a value", [&](const auto& X) {
                      const std::vector<cd> expect = {cd{1, 0}, cd{1, 0}, cd{1, 0}, cd{1, 0}};
                      t.expect(approx_vec(X, expect), "fft({1,0,0,0}) == {1,1,1,1}");
                  });
              })
        // fft agrees with a hand-computed / naive DFT on a length-4 example.
        .test("fft_matches_naive_dft_len4",
              [](TestContext& t) {
                  const std::vector<cd> x = {cd{1, 0}, cd{2, -1}, cd{0, -1}, cd{-1, 2}};
                  t.with(nimblecas::fft(x), "fft gives a value", [&](const auto& X) {
                      const auto ref = naive_dft(x);
                      t.expect(approx_vec(X, ref), "fft == naive DFT on a length-4 complex vector");
                      // Hand-computed X_0 is the plain sum of the samples = 2 + 0i.
                      t.expect(approx(X[0], cd{2, 0}), "X[0] == sum of samples == 2+0i");
                  });
              })
        // ifft(fft(x)) round-trips a fixed length-8 vector.
        .test("ifft_fft_roundtrip_len8",
              [](TestContext& t) {
                  const std::vector<cd> x = {cd{0.5, -1.0}, cd{2.0, 0.3},  cd{-1.5, 0.7},
                                             cd{3.1, -2.2}, cd{0.0, 1.0},  cd{-0.4, -0.9},
                                             cd{1.7, 0.2},  cd{-2.3, 1.1}};
                  t.with(nimblecas::fft(x), "fft gives a value", [&](const auto& X) {
                      t.with(nimblecas::ifft(X), "ifft gives a value", [&](const auto& y) {
                          t.expect(approx_vec(x, y), "ifft(fft(x)) == x for a length-8 vector");
                      });
                  });
              })
        // Bluestein path: non-power-of-two lengths must still round-trip and match naive DFT.
        .test("fft_non_power_of_two_len6",
              [](TestContext& t) {
                  const std::vector<cd> x = {cd{1, 0},  cd{2, 1}, cd{-1, 0},
                                             cd{0, -2}, cd{3, 1}, cd{-2, 0}};
                  t.with(nimblecas::fft(x), "fft gives a value", [&](const auto& X) {
                      const auto ref = naive_dft(x);
                      t.expect(approx_vec(X, ref), "fft (Bluestein, n=6) matches naive DFT");
                      t.with(nimblecas::ifft(X), "ifft gives a value", [&](const auto& y) {
                          t.expect(approx_vec(x, y), "ifft(fft(x)) == x for n=6 (Bluestein)");
                      });
                  });
              })
        // Bluestein on a prime length (n=5) — exercises the general-length path again.
        .test("fft_prime_length_len5",
              [](TestContext& t) {
                  const std::vector<cd> x = {cd{1, 0}, cd{0, 1}, cd{-1, 0}, cd{0, -1}, cd{2, 2}};
                  t.with(nimblecas::fft(x), "fft gives a value", [&](const auto& X) {
                      const auto ref = naive_dft(x);
                      t.expect(approx_vec(X, ref), "fft (Bluestein, n=5) matches naive DFT");
                  });
              })
        // fft_real embeds real samples and agrees with the naive DFT.
        .test("fft_real_matches_naive",
              [](TestContext& t) {
                  const std::vector<double> r = {1.0, -2.0, 3.0, 0.5};
                  std::vector<cd> embed(r.size());
                  for (std::size_t i = 0; i < r.size(); ++i) {
                      embed[i] = cd{r[i], 0.0};
                  }
                  t.with(nimblecas::fft_real(r), "fft_real gives a value", [&](const auto& X) {
                      const auto ref = naive_dft(embed);
                      t.expect(approx_vec(X, ref), "fft_real matches naive DFT of the embedded samples");
                  });
              })
        // Linear convolution via FFT: {1,2,3} * {1,1} == {1,3,5,3}.
        .test("convolve_linear_example",
              [](TestContext& t) {
                  const std::vector<double> a = {1.0, 2.0, 3.0};
                  const std::vector<double> b = {1.0, 1.0};
                  t.with(nimblecas::convolve(a, b), "convolve gives a value", [&](const auto& c) {
                      const std::vector<double> expect = {1.0, 3.0, 5.0, 3.0};
                      t.expect(approx_real(c, expect), "convolve({1,2,3},{1,1}) == {1,3,5,3}");
                      t.expect(c.size() == 4, "linear convolution length == la + lb - 1");
                  });
              })
        // Cross-check convolve against a direct O(n*m) computation on a larger example.
        .test("convolve_matches_direct",
              [](TestContext& t) {
                  const std::vector<double> a = {2.0, -1.0, 0.5, 3.0, 1.0};
                  const std::vector<double> b = {1.0, 4.0, -2.0};
                  t.with(nimblecas::convolve(a, b), "convolve gives a value", [&](const auto& c) {
                      std::vector<double> direct(a.size() + b.size() - 1, 0.0);
                      for (std::size_t i = 0; i < a.size(); ++i) {
                          for (std::size_t j = 0; j < b.size(); ++j) {
                              direct[i + j] += a[i] * b[j];
                          }
                      }
                      t.expect(approx_real(c, direct), "FFT convolution matches direct convolution");
                  });
              })
        // Empty-input contract: fft / ifft / fft_real / convolve all return empty, not error.
        .test("empty_inputs_yield_empty",
              [](TestContext& t) {
                  const std::vector<cd> ec{};
                  const std::vector<double> er{};
                  t.expect_that(nimblecas::fft(ec), [&](const auto& value) { return value.empty(); }, "fft of empty is empty");
                  t.expect_that(nimblecas::ifft(ec), [&](const auto& value) { return value.empty(); }, "ifft of empty is empty");
                  t.expect_that(nimblecas::fft_real(er), [&](const auto& value) { return value.empty(); }, "fft_real of empty is empty");
                  t.expect_that(nimblecas::convolve(er, er), [&](const auto& value) { return value.empty(); }, "convolve of empty is empty");
              })
        // A single element transforms to itself (both radix-2 and the length-1 trivial case).
        .test("fft_length_one_identity",
              [](TestContext& t) {
                  const std::vector<cd> x = {cd{3.5, -1.25}};
                  t.with(nimblecas::fft(x), "fft gives a value", [&](const auto& X) {
                      t.expect(X.size() == 1 && approx(X[0], cd{3.5, -1.25}),
                               "fft of a single sample is that sample");
                  });
              })
        .test("non_finite_samples_and_results_are_refused",
              [](TestContext& t) {
                  constexpr double most = std::numeric_limits<double>::max();
                  const std::vector<double> bad{1.0, std::numeric_limits<double>::quiet_NaN()};
                  const std::vector<double> huge{most, most};
                  t.expect(nimblecas::fft_real(bad) ==
                               std::unexpected(nimblecas::MathError::domain_error),
                           "NaN sample");
                  t.expect(nimblecas::fft_real(huge) ==
                               std::unexpected(nimblecas::MathError::overflow),
                           "the sum of two largest doubles");
              })
        // The transform of a unit impulse at 1 is the list of the roots of unity themselves. Roots from a chain
        // of products were wrong by 1e-12 at this length.
        .test("each root of unity to the last digits, for long signals",
              [](TestContext& t) {
                  for (const std::size_t n : {std::size_t{65536}, std::size_t{10000}, std::size_t{10007}, std::size_t{19683}, std::size_t{74}}) {
                      std::vector<cd> impulse(n);
                      impulse.at(1) = 1.0;
                      const double worst = nimblecas::fft(impulse)
                                               .transform([n](const std::vector<cd>& spectrum) {
                                                   double apart = 0.0;
                                                   for (std::size_t k = 0; k < n; ++k) {
                                                       const double turn = 2.0 * static_cast<double>(k) / static_cast<double>(n);
                                                       apart = std::max(apart, std::abs(spectrum.at(k) - std::polar(1.0, -std::numbers::pi * turn)));
                                                   }
                                                   return apart;
                                               })
                                               .value_or(1.0);
                      t.expect(worst < 4e-15, std::format("length {}: {}", n, worst));
                  }
              })
        .run();
}
