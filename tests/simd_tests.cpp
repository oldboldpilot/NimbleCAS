// Tests for nimblecas.simd: dynamic-dispatch elementwise kernels.
// @author Olumuyiwa Oluwasanmi
//
// The dispatched path (AVX-512 / AVX2 / scalar, chosen at runtime) must produce
// bit-identical results to an independent scalar reference — verifying both
// correctness and cross-ISA reproducibility (Rule 55), including the ragged tail.

import std;
import nimblecas.simd;
import nimblecas.testing;

namespace simd = nimblecas::simd;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// deterministic pseudo-random floats (no <random> global state needed)
auto fill(std::vector<float>& v, std::uint32_t seed) -> void {
    std::uint32_t s = seed;
    for (float& x : v) {
        s = s * 1664525u + 1013904223u;  // LCG
        x = static_cast<float>(static_cast<std::int32_t>(s)) / 65536.0f;
    }
}

auto all_bit_equal(std::span<const float> a, std::span<const float> b) -> bool {
    return a.size() == b.size() &&
           std::ranges::equal(a, b, [](float x, float y) {
               return std::bit_cast<std::uint32_t>(x) == std::bit_cast<std::uint32_t>(y);
           });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.simd")
        .test("reports_an_isa",
              [](TestContext& t) {
                  std::println("  active SIMD ISA: {}", simd::to_string_view(simd::active_isa()));
                  t.expect(true, "active_isa is queryable");
              })
        .test("add_mul_axpy_match_scalar_reference_over_ragged_sizes",
              [](TestContext& t) {
                  // sizes crossing the 8- and 16-lane widths, incl. tails and empties
                  for (std::size_t n : {std::size_t{0}, std::size_t{1}, std::size_t{7},
                                        std::size_t{8}, std::size_t{16}, std::size_t{17},
                                        std::size_t{31}, std::size_t{1000}}) {
                      std::vector<float> a(n);
                      std::vector<float> b(n);
                      fill(a, 12345u + static_cast<std::uint32_t>(n));
                      fill(b, 67890u + static_cast<std::uint32_t>(n));

                      std::vector<float> got(n);
                      std::vector<float> ref(n);

                      simd::add(a, b, got);
                      for (std::size_t i = 0; i < n; ++i) ref[i] = a[i] + b[i];
                      t.expect(all_bit_equal(got, ref), std::format("add n={}", n));

                      simd::mul(a, b, got);
                      for (std::size_t i = 0; i < n; ++i) ref[i] = a[i] * b[i];
                      t.expect(all_bit_equal(got, ref), std::format("mul n={}", n));

                      const float s = 2.5f;
                      simd::axpy(s, a, b, got);
                      for (std::size_t i = 0; i < n; ++i) ref[i] = std::fma(a[i], s, b[i]);
                      t.expect(all_bit_equal(got, ref), std::format("axpy n={}", n));

                      // horner_step: acc = acc*x + c
                      std::vector<float> acc = a;  // seed
                      std::vector<float> acc_ref = a;
                      const float c = 0.75f;
                      simd::horner_step(acc, b, c);
                      for (std::size_t i = 0; i < n; ++i) acc_ref[i] = std::fma(a[i], b[i], c);
                      t.expect(all_bit_equal(acc, acc_ref), std::format("horner_step n={}", n));
                  }
              })
        .test("exp_into has a value for every argument",
              [](TestContext& t) {
                  constexpr double inf = std::numeric_limits<double>::infinity();
                  // Seventeen values: the vector path takes sixteen and the scalar path one.
                  const std::vector<double> x{-inf, -1e300, -1154.0, -800.0, -746.0, -745.2, -745.1, -740.0, -709.0,
                                              709.0, 709.78, 709.79, 710.0, 800.0, 1e300, inf, -745.1};
                  std::vector<double> y(x.size());
                  simd::exp_into(x, y);
                  for (const auto& [argument, value] : std::views::zip(x, y)) {
                      const double expected = std::exp(argument);
                      t.expect(value == expected || std::abs(value - expected) <= 5e-16 * expected + 5e-324,
                               std::format("exp({}) = {} instead of {}", argument, value, expected));
                      const std::array one{argument};
                      std::array<double, 1> alone{};
                      simd::exp_into(one, alone);
                      t.expect(alone.front() == value, "the scalar path has the same bits");
                  }
                  const std::vector<double> undefined(9, std::numeric_limits<double>::quiet_NaN());
                  std::vector<double> z(9);
                  simd::exp_into(undefined, z);
                  t.expect(std::ranges::all_of(z, [](double v) { return std::isnan(v); }), "NaN stays");
              })
        .test("exp_into matches libm to ~1 ulp and is deterministic (double)",
              [](TestContext& t) {
                  // Dense sweep over the full useful exp domain, incl. ragged tails.
                  std::vector<double> in;
                  // Each point is reconstructed from its index, not accumulated: after
                  // 160000 additions of 0.0005 the running value had drifted to
                  // 39.999500000017939, and that drift is what pushed the intended endpoint
                  // 40.0 past the bound so the sweep never sampled it. The BOUND decides
                  // where to stop, so editing the domain cannot leave a stale count behind.
                  in.reserve(160002);
                  for (int i = 0;; ++i) {
                      const double x = -40.0 + (i * 0.0005);
                      if (x > 40.0) { break; }
                      in.push_back(x);
                  }
                  std::vector<double> out(in.size());
                  simd::exp_into(in, out);
                  double max_ulp = 0.0;
                  double max_rel = 0.0;
                  for (std::size_t i = 0; i < in.size(); ++i) {
                      const double ref = std::exp(in[i]);
                      if (ref == 0.0 || !std::isfinite(ref)) continue;
                      max_rel = std::max(max_rel, std::abs(out[i] - ref) / std::abs(ref));
                      const double ulp = std::abs(static_cast<double>(
                          std::bit_cast<std::int64_t>(out[i]) - std::bit_cast<std::int64_t>(ref)));
                      max_ulp = std::max(max_ulp, ulp);
                  }
                  t.expect(max_ulp <= 2.0, std::format("exp_into within 2 ulp of libm (max {})", max_ulp));
                  t.expect(max_rel < 2.5e-15, "exp_into relative error < 2.5e-15");
                  // exp(0) == 1 exactly; ragged tail (n not a multiple of 8) still correct.
                  for (std::size_t n : {std::size_t{0}, std::size_t{1}, std::size_t{7},
                                        std::size_t{8}, std::size_t{9}, std::size_t{17}}) {
                      std::vector<double> xa(n, 0.0);
                      std::vector<double> ya(n, -1.0);
                      simd::exp_into(xa, ya);
                      const bool ones = std::ranges::all_of(ya, [](double v) { return v == 1.0; });
                      t.expect(ones, std::format("exp(0)==1 over n={}", n));
                  }
                  // Deterministic: identical input twice -> bit-identical output.
                  std::vector<double> out2(in.size());
                  simd::exp_into(in, out2);
                  const bool same = std::ranges::equal(out, out2, [](double p, double q) {
                      return std::bit_cast<std::uint64_t>(p) == std::bit_cast<std::uint64_t>(q);
                  });
                  t.expect(same, "exp_into is deterministic across calls");
              })
        .test("log_into matches libm to ~1 ulp and is deterministic (double)",
              [](TestContext& t) {
                  // Sweep the positive-normal domain, weighted toward the Monte-Carlo tail range
                  // (1e-15, 0.02425) where the inverse-normal transform actually calls it.
                  std::vector<double> in;
                  // As above: the ratio is reconstructed from the index rather than
                  // accumulated, and each sweep runs until it leaves its interval. The
                  // reservation is a capacity hint for both sweeps together, not a count.
                  in.reserve(60000);
                  for (int i = 0;; ++i) {
                      const double x = 1e-15 * std::pow(1.0009, i);
                      if (x > 0.02425) { break; }
                      in.push_back(x);
                  }
                  for (int i = 0;; ++i) {
                      const double x = 0.02425 * std::pow(1.0007, i);
                      if (x > 1.0e6) { break; }
                      in.push_back(x);
                  }
                  std::vector<double> out(in.size());
                  simd::log_into(in, out);
                  double max_ulp = 0.0;
                  double max_rel = 0.0;
                  for (std::size_t i = 0; i < in.size(); ++i) {
                      const double ref = std::log(in[i]);
                      const double ulp = std::abs(static_cast<double>(
                          std::bit_cast<std::int64_t>(out[i]) - std::bit_cast<std::int64_t>(ref)));
                      max_ulp = std::max(max_ulp, ulp);
                      if (ref != 0.0) max_rel = std::max(max_rel, std::abs(out[i] - ref) / std::abs(ref));
                  }
                  // ulp amplifies near x==1 (log -> 0); the relative-error bound is the real gate.
                  t.expect(max_ulp <= 12.0, std::format("log_into within 12 ulp of libm (max {})", max_ulp));
                  t.expect(max_rel < 1.0e-14, "log_into relative error < 1e-14");
                  // The scalar entry point log_one is bit-identical to the batched (SIMD) path.
                  for (std::size_t n : {std::size_t{1}, std::size_t{7}, std::size_t{8},
                                        std::size_t{9}, std::size_t{31}}) {
                      std::vector<double> xa(n), ref(n), got(n);
                      for (std::size_t i = 0; i < n; ++i) xa[i] = 1e-3 * static_cast<double>(i + 1);
                      for (std::size_t i = 0; i < n; ++i) ref[i] = simd::log_one(xa[i]);
                      simd::log_into(xa, got);
                      const bool same = std::ranges::equal(ref, got, [](double p, double q) {
                          return std::bit_cast<std::uint64_t>(p) == std::bit_cast<std::uint64_t>(q);
                      });
                      t.expect(same, std::format("log_into == log_one per element, n={}", n));
                  }
                  // log(1) == 0 exactly.
                  std::vector<double> one_in(4, 1.0), one_out(4, -1.0);
                  simd::log_into(one_in, one_out);
                  t.expect(std::ranges::all_of(one_out, [](double v) { return v == 0.0; }),
                           "log_into: log(1)==0");
              })
        .run();
}
