// Tests for the SIMD runtime that nimblecas.logic_compile puts beside the C++ it emits.
// The expected values are worked by hand from the range of int64.
// @author Olumuyiwa Oluwasanmi

#if defined(__x86_64__) || defined(__i386__)
#include <cpuid.h>
#endif

import std;
import nimblecas.testing;

#include "simd_batch.inc"

using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

constexpr std::int64_t kMin = std::numeric_limits<std::int64_t>::min();
constexpr std::int64_t kMax = std::numeric_limits<std::int64_t>::max();

struct Case {
    std::int64_t a;
    std::int64_t b;
    std::optional<std::int64_t> value;
};

const std::vector<nc_isa> kPaths{nc_isa::scalar, nc_isa::avx2, nc_isa::avx512};

// Every case, on every path that this machine has, at every position of a vector and of the tail.
template <typename Batch>
auto check(TestContext& t, Batch batch, const std::vector<Case>& cases, std::string_view name) -> void {
    for (const nc_isa isa : kPaths) {
        if (!nc_can_run(isa)) {
            continue;
        }
        for (std::size_t shift = 0; shift < 20; ++shift) {
            std::vector<std::int64_t> a(shift, 1);
            std::vector<std::int64_t> b(shift, 1);
            for (const Case& c : cases) {
                a.push_back(c.a);
                b.push_back(c.b);
            }
            std::vector<std::int64_t> out(a.size());
            std::vector<unsigned char> ok(a.size(), 7);
            bool good = batch(isa, a, b, out, ok);
            const auto values = std::span{out}.subspan(shift);
            const auto flags = std::span{ok}.subspan(shift);
            for (const auto& [c, v, f] : std::views::zip(cases, values, flags)) {
                good = good && f == (c.value ? 1 : 0) && (!c.value || *c.value == v);
            }
            t.expect(good, name);
        }
    }
}

template <typename Batch>
auto check_flags(TestContext& t, Batch batch, std::array<unsigned char, 5> expected, std::string_view name) -> void {
    const std::vector<std::int64_t> a{kMin, kMax, -1, 5, 0};
    const std::vector<std::int64_t> b{kMax, kMin, 0, 5, -1};
    for (const nc_isa isa : kPaths) {
        std::vector<std::int64_t> left;
        std::vector<std::int64_t> right;
        std::vector<unsigned char> want;
        for (int i = 0; i < 7; ++i) {
            left.append_range(a);
            right.append_range(b);
            want.append_range(expected);
        }
        std::vector<unsigned char> out(left.size(), 7);
        t.expect(batch(isa, left, right, out) == nc_can_run(isa), "a path runs where the machine has it");
        t.expect(!nc_can_run(isa) || out == want, name);
    }
}

}  // namespace

auto main() -> int {
    return TestSuite("simd_batch runtime")
        .test("sums_and_differences",
              [](TestContext& t) {
                  check(t, nc_add_batch_with,
                        {{kMax, 1, {}}, {kMax, 0, kMax}, {kMin, -1, {}}, {kMin, kMax, -1}, {kMin, kMin, {}},
                         {-3, 5, 2}, {kMax - 1, 1, kMax}, {kMin + 1, -1, kMin}, {kMax, kMax, {}}},
                        "a + b");
                  check(t, nc_sub_batch_with,
                        {{kMin, 1, {}}, {0, kMin, {}}, {-1, kMin, kMax}, {kMax, -1, {}}, {kMin, kMin, 0},
                         {kMax, kMax, 0}, {5, 7, -2}, {kMin + 1, 1, kMin}, {kMax, kMin, {}}},
                        "a - b");
              })
        .test("products",
              [](TestContext& t) {
                  constexpr std::int64_t k31 = std::int64_t{1} << 31;
                  constexpr std::int64_t k32 = std::int64_t{1} << 32;
                  check(t, nc_mul_batch_with,
                        {{kMin, -1, {}}, {kMin, 1, kMin}, {-k31, -k31, std::int64_t{1} << 62},
                         {k31 - 1, k31 - 1, 4611686014132420609}, {k31, k31, std::int64_t{1} << 62},
                         {k32, k31, {}}, {k32, -k31, kMin}, {kMax, 2, {}}, {kMax, 0, 0}, {-7, 6, -42}},
                        "a * b");
                  // Small factors only, so that the vector path multiplies.
                  check(t, nc_mul_batch_with,
                        {{-k31, -k31, std::int64_t{1} << 62}, {-k31, k31 - 1, -4611686016279904256},
                         {k31 - 1, -1, 1 - k31}, {0, -k31, 0}, {3, 4, 12}, {-3, 4, -12}, {-1, -1, 1}, {65536, 65536, k32}},
                        "a * b with 32-bit factors");
              })
        .test("quotients",
              [](TestContext& t) {
                  check(t, nc_quot_batch_with,
                        {{1, 0, {}}, {kMin, -1, {}}, {kMin, 1, kMin}, {-7, 2, -3}, {7, -2, -3}, {-7, -2, 3},
                         {kMax, -1, -kMax}, {0, 5, 0}, {kMin, kMin, 1}},
                        "a / b towards 0");
              })
        .test("comparisons",
              [](TestContext& t) {
                  check_flags(t, nc_cmp_lt_batch_with, {1, 0, 1, 0, 0}, "a < b");
                  check_flags(t, nc_cmp_le_batch_with, {1, 0, 1, 1, 0}, "a <= b");
                  check_flags(t, nc_cmp_eq_batch_with, {0, 0, 0, 1, 0}, "a == b");
              })
        .test("lengths_must_agree",
              [](TestContext& t) {
                  const std::vector<std::int64_t> a(9, 2);
                  const std::vector<std::int64_t> shorter(8, 2);
                  std::vector<std::int64_t> out(9, 5);
                  std::vector<unsigned char> ok(9, 5);
                  t.expect(!nc_add_batch(a, shorter, out, ok) && out == std::vector<std::int64_t>(9, 5), "b is shorter");
                  t.expect(!nc_mul_batch(a, a, out, std::span{ok}.first(3)), "ok is shorter");
                  t.expect(!nc_cmp_lt_batch(a, a, std::span{ok}.first(3)), "out is shorter");
                  t.expect(nc_add_batch({}, {}, {}, {}), "no lanes");
                  t.expect(nc_can_run(nc_detect_isa()), "the detected path can run");
              })
        .run();
}
