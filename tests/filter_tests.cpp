// Tests for nimblecas.filter (Binary Fuse & XOR Filters, ROADMAP §9).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.filter;
import nimblecas.testing;

using nimblecas::BinaryFuse16;
using nimblecas::BinaryFuse8;
using nimblecas::predefined_function_filter;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

auto main() -> int {
    return TestSuite("nimblecas.filter")
        .test("empty_filter_rejects_everything",
              [](TestContext& t) {
                  std::vector<std::uint64_t> empty;
                  auto f = BinaryFuse8::build(empty);
                  t.expect(f.has_value(), "empty build succeeds");
                  if (f) {
                      t.expect_eq(f->size(), std::size_t{0}, "size == 0");
                      t.expect(!f->contains(0ULL), "0 rejected");
                      t.expect(!f->contains(42ULL), "42 rejected");
                  }
              })
        .test("zero_false_negatives_and_low_fp_rate_8bit",
              [](TestContext& t) {
                  std::vector<std::uint64_t> keys;
                  keys.reserve(2000);
                  for (std::uint64_t i = 0; i < 2000; ++i) {
                      keys.push_back(i * 1000003ULL + 17ULL);
                  }
                  auto f = BinaryFuse8::build(keys);
                  t.expect(f.has_value(), "BinaryFuse8 builds on 2000 keys");
                  if (!f) return;

                  t.expect_eq(f->size(), std::size_t{2000}, "2000 unique keys");
                  for (const auto k : keys) {
                      t.expect(f->contains(k), "no false negatives");
                  }

                  std::size_t fps = 0;
                  for (std::uint64_t i = 0; i < 5000; ++i) {
                      if (f->contains(9000000000ULL + i)) ++fps;
                  }
                  // Theoretical FP rate ~1/256 (~19.5 out of 5000); allow generous margin <= 60.
                  t.expect(fps <= 60, "8-bit FP rate bounded (< 1.2%)");
              })
        .test("binary_fuse_16_very_low_fp_rate",
              [](TestContext& t) {
                  std::vector<std::uint64_t> keys;
                  for (std::uint64_t i = 1; i <= 1024; ++i) {
                      keys.push_back(i * 0x9e3779b97f4a7c15ULL);
                  }
                  auto f = BinaryFuse16::build(keys);
                  t.expect(f.has_value(), "BinaryFuse16 builds on 1024 keys");
                  if (!f) return;

                  for (const auto k : keys) {
                      t.expect(f->contains(k), "no false negatives in 16-bit filter");
                  }

                  std::size_t fps = 0;
                  for (std::uint64_t i = 0; i < 10000; ++i) {
                      if (f->contains(0xdeadbeef00000000ULL + i)) ++fps;
                  }
                  // Theoretical FP rate ~1/65536 (~0.15 out of 10000); allow <= 5.
                  t.expect(fps <= 5, "16-bit FP rate bounded (< 0.05%)");
              })
        .test("predefined_function_filter_recalls_builtins_and_rejects_user_vars",
              [](TestContext& t) {
                  const auto& pf = predefined_function_filter();
                  t.expect(pf.size() == 52, "52 predefined functions indexed");
                  t.expect(pf.contains_string("sin"), "sin hits");
                  t.expect(pf.contains_string("lambertW"), "lambertW hits");
                  t.expect(pf.contains_string("airyBi"), "airyBi hits");
                  t.expect(!pf.contains_string("my_custom_var_xyz_123"), "custom var rejected");
                  t.expect(!pf.contains_string("alpha_beta_gamma_456"), "custom var 2 rejected");
              })
        .run();
}
