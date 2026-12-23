// Tests for nimblecas.dsp: windowed FIR, Butterworth/Chebyshev-I IIR, biquads, freqz.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dsp;
import nimblecas.testing;

using nimblecas::MathError;
using nimblecas::dsp::WindowType;
using nimblecas::dsp::biquad_filter;
using nimblecas::dsp::butterworth_lowpass;
using nimblecas::dsp::chebyshev1_lowpass;
using nimblecas::dsp::fir_bandpass;
using nimblecas::dsp::fir_filter;
using nimblecas::dsp::fir_highpass;
using nimblecas::dsp::fir_lowpass;
using nimblecas::dsp::freqz;
using nimblecas::dsp::freqz_sos;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

auto main() -> int {
    return TestSuite("nimblecas.dsp")
        .test("fir_lowpass_highpass_and_bandpass",
              [](TestContext& t) {
                  auto lp = fir_lowpass(31, 0.25, WindowType::hamming);
                  t.expect(lp.has_value() && lp->size() == 31, "31-tap FIR lowpass created");
                  if (!lp) return;

                  const std::vector<double> a_unity{1.0};
                  const std::vector<double> w3{0.0, 0.25 * std::numbers::pi, std::numbers::pi};
                  auto H = freqz(*lp, a_unity, w3);
                  t.expect(H.has_value() && H->size() == 3, "freqz succeeds");
                  if (H) {
                      t.expect(std::abs(std::abs((*H)[0]) - 1.0) < 1e-12, "DC gain == 1.0");
                      t.expect(std::abs((*H)[2]) < 0.02, "Nyquist attenuated");
                  }

                  auto hp = fir_highpass(31, 0.5, WindowType::blackman);
                  t.expect(hp.has_value(), "31-tap FIR highpass created");
                  if (hp) {
                      const std::vector<double> w2{0.0, std::numbers::pi};
                      auto Hhp = freqz(*hp, a_unity, w2);
                      t.expect(Hhp && std::abs((*Hhp)[0]) < 0.02 && std::abs(std::abs((*Hhp)[1]) - 1.0) < 0.02,
                               "highpass rejects DC and passes Nyquist");
                  }

                  auto bp = fir_bandpass(31, 0.2, 0.6, WindowType::hann);
                  t.expect(bp.has_value(), "31-tap FIR bandpass created");

                  // Impulse response of fir_filter equals taps
                  std::vector<double> impulse(31, 0.0);
                  impulse[0] = 1.0;
                  auto y = fir_filter(*lp, impulse);
                  t.expect(y.has_value() && y->size() == 31 && std::abs((*y)[15] - (*lp)[15]) < 1e-12,
                           "fir_filter impulse response matches taps");
              })
        .test("butterworth_and_chebyshev1_iir_responses",
              [](TestContext& t) {
                  // 4th-order Butterworth lowpass at cutoff_norm = 0.5 (omega = pi/2)
                  auto bw = butterworth_lowpass(4, 0.5);
                  t.expect(bw.has_value() && bw->size() == 2, "4th-order Butterworth -> 2 biquads");
                  if (!bw) return;

                  const std::vector<double> w_bw{0.0, 0.5 * std::numbers::pi, 0.99 * std::numbers::pi};
                  auto Hbw = freqz_sos(*bw, w_bw);
                  t.expect(Hbw.has_value(), "freqz_sos succeeds");
                  if (Hbw) {
                      t.expect(std::abs(std::abs((*Hbw)[0]) - 1.0) < 1e-12, "Butterworth DC gain == 1.0");
                      // At -3dB cutoff: |H| == 1/sqrt(2) ~ 0.70710678
                      t.expect(std::abs(std::abs((*Hbw)[1]) - std::numbers::sqrt2 * 0.5) < 1e-6,
                               "Butterworth cutoff magnitude == 1/sqrt(2)");
                      t.expect(std::abs((*Hbw)[2]) < 1e-4, "Butterworth stopband attenuated");
                  }

                  // Step response converges toward 1.0
                  std::vector<double> step(64, 1.0);
                  auto y = biquad_filter(*bw, step);
                  t.expect(y.has_value() && std::abs(y->back() - 1.0) < 1e-3,
                           "Butterworth step response settles to 1.0");

                  // 3rd-order Chebyshev Type I with 1 dB ripple
                  auto ch = chebyshev1_lowpass(3, 1.0, 0.4);
                  t.expect(ch.has_value() && ch->size() == 2, "3rd-order Chebyshev-I -> 2 sections");
                  if (ch) {
                      const std::vector<double> w_ch{0.0, 0.4 * std::numbers::pi, 0.95 * std::numbers::pi};
                      auto Hch = freqz_sos(*ch, w_ch);
                      t.expect(Hch.has_value(), "Chebyshev freqz_sos succeeds");
                      if (Hch) {
                          t.expect(std::abs(std::abs((*Hch)[0]) - 1.0) < 1e-12, "odd Chebyshev DC == 1");
                          t.expect(std::abs((*Hch)[2]) < 0.01, "Chebyshev stopband attenuated");
                      }
                  }
              })
        .test("invalid_parameters_return_domain_error",
              [](TestContext& t) {
                  auto even_fir = fir_lowpass(10, 0.5);
                  t.expect(!even_fir.has_value() && even_fir == std::unexpected(MathError::domain_error),
                           "even tap count -> domain_error");
                  auto bad_bw = butterworth_lowpass(4, 1.2);
                  t.expect(!bad_bw.has_value() && bad_bw == std::unexpected(MathError::domain_error),
                           "cutoff >= 1 -> domain_error");
              })
        .run();
}
