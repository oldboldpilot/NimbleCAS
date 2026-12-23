// The Metal kernels against the functions of the CPU. They compute in float, so they agree to
// about six digits. Exit status 77 (skipped) without a Metal device.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.gpu;
import nimblecas.sde;
import nimblecas.special;
import nimblecas.testing;

using nimblecas::Result;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Vector = std::vector<double>;

// The largest relative difference between the device and the CPU over `x`.
auto check(TestContext& t, std::string_view name, const Vector& x, auto device, auto cpu,
           double tolerance) -> void {
    const Result<Vector> values = device(x);
    t.expect(values.has_value(), std::format("{} runs", name));
    if (!values) {
        return;
    }
    for (const auto& [xi, value] : std::views::zip(x, *values)) {
        const Result<double> expected = cpu(xi);
        t.expect(expected && std::abs(value - *expected) <= tolerance * std::abs(*expected),
                 std::format("{}({}) = {}, on the CPU {}", name, xi, value,
                             expected.value_or(std::numeric_limits<double>::quiet_NaN())));
    }
}

// from, from + step, ..., with `count` values.
auto grid(double from, double step, int count) -> Vector {
    Vector x;
    for (int i = 0; i < count; ++i) {
        x.push_back(from + step * i);
    }
    return x;
}

constexpr auto dawson_device = [](const Vector& x) { return nimblecas::gpu::dawson_batch(x); };
constexpr auto dawson_cpu = [](double x) -> Result<double> { return nimblecas::dawson(x); };
constexpr auto erfi_device = [](const Vector& x) { return nimblecas::gpu::erfi_batch(x); };
constexpr auto erfi_cpu = [](double x) -> Result<double> { return nimblecas::erfi(x); };

}  // namespace

auto main() -> int {
    if (!nimblecas::gpu::available()) {
        std::println("SKIP: no Metal device");
        return 77;
    }
    return TestSuite("nimblecas.gpu on Metal")
        .test("dawson_agrees_with_the_cpu",
              [](TestContext& t) {
                  check(t, "dawson", grid(-12.0, 0.17, 142), dawson_device, dawson_cpu, 3e-6);
              })
        .test("dawson_of_a_large_argument_is_one_over_twice_it",
              [](TestContext& t) {
                  // From 4.3e8 on, the step counter of the sampling formula left the int range.
                  const Vector x{1e2, -1e3, 1e6, 4.3e8, -1e12, 1e19, 1e30, -1e37};
                  check(t, "dawson", x, dawson_device,
                        [](double v) -> Result<double> {
                            return 0.5 / v * (1.0 + 0.5 / (v * v));
                        },
                        1e-6);
              })
        .test("erfi_agrees_with_the_cpu",
              [](TestContext& t) {
                  check(t, "erfi", grid(-8.0, 0.13, 124), erfi_device, erfi_cpu, 2e-5);
              })
        .test("lambert_w0_and_dilog_agree_with_the_cpu",
              [](TestContext& t) {
                  check(t, "lambert_w0", grid(-0.3, 0.37, 100),
                        [](const Vector& x) { return nimblecas::gpu::lambert_w0_batch(x); },
                        [](double x) { return nimblecas::lambert_w0(x); }, 5e-6);
                  check(t, "dilog", grid(-6.0, 0.07, 100),
                        [](const Vector& x) { return nimblecas::gpu::dilog_batch(x); },
                        [](double x) { return nimblecas::dilog(x); }, 1e-5);
              })
        .test("arguments_that_are_not_finite_are_refused",
              [](TestContext& t) {
                  const double inf = std::numeric_limits<double>::infinity();
                  const double nan = std::numeric_limits<double>::quiet_NaN();
                  for (const double bad : {inf, -inf, nan}) {
                      t.expect(!nimblecas::gpu::dawson_batch(Vector{bad}), "dawson");
                      t.expect(!nimblecas::gpu::erfi_batch(Vector{bad}), "erfi");
                  }
              })
        .test("the_paths_of_a_stochastic_equation_are_those_of_the_cpu",
              [](TestContext& t) {
                  // The same random stream drives both, so each path agrees and not only the mean.
                  namespace gpu = nimblecas::gpu;
                  const auto drift = [](double x) { return 0.05 * x; };
                  const auto diffusion = [](double x) { return 0.2 * x; };
                  const auto slope = [](double) { return 0.2; };
                  for (const bool milstein : {false, true}) {
                      const auto device = gpu::sde_gbm_terminal_batch(
                          100.0, 0.05, 0.2, 1.0, 16, 500, 42,
                          milstein ? gpu::SdeGpuScheme::milstein
                                   : gpu::SdeGpuScheme::euler_maruyama);
                      const auto cpu = nimblecas::simulate_terminal(drift, diffusion, slope, 100.0,
                                                                    1.0, 16, 500, 42, milstein);
                      t.expect(device && cpu && device->size() == cpu->size(), "both run");
                      if (!device || !cpu) {
                          continue;
                      }
                      const double worst = std::ranges::max(std::views::zip_transform(
                          [](double a, double b) { return std::abs(a / b - 1.0); }, *device, *cpu));
                      t.expect(worst < 1e-4, std::format("largest difference {}", worst));
                  }
              })
        .test("a_function_without_a_metal_kernel_behaves_as_without_a_device",
              [](TestContext& t) {
                  t.expect(!nimblecas::gpu::cuda_available(), "this is not a CUDA build");
                  const auto points = nimblecas::gpu::halton_batch(1, 2, 1);
                  t.expect(points == Vector{0.5, 0.25}, "the CPU computes Halton points");
                  t.expect(nimblecas::gpu::nqueens_count(6) ==
                               std::unexpected(nimblecas::MathError::gpu_error),
                           "a function without a CPU path reports gpu_error");
              })
        .run();
}
