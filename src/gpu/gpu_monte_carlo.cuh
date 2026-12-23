// The parts that the CUDA Monte Carlo pricers share.
// @author Olumuyiwa Oluwasanmi
#ifndef NIMBLECAS_GPU_MONTE_CARLO_CUH
#define NIMBLECAS_GPU_MONTE_CARLO_CUH

#include "gpu_device_buffer.cuh"
#include "gpu_random.cuh"

namespace nimblecas::gpu_dev {

using gpu_bridge::BsOption;
using gpu_bridge::McEstimate;

// Paths are summed in order inside a segment of this size. It must equal
// nimblecas::gpu::kGpuMcSegPaths, whose overflow guard describes this launch, and it must not
// depend on the device, or the results would.
inline constexpr std::uint64_t kSegmentPaths = 4096;

__host__ __device__ inline auto segment_count(std::uint64_t paths) -> std::uint64_t {
    return (paths + kSegmentPaths - 1) / kSegmentPaths;
}
__device__ inline auto segment_end(std::uint64_t start, std::uint64_t paths) -> std::uint64_t {
    return cuda::std::min(start + kSegmentPaths, paths);
}

struct Sums {
    double sum;
    double sum_sq;
    __device__ auto operator+=(const Sums& other) -> Sums& {
        sum += other.sum;
        sum_sq += other.sum_sq;
        return *this;
    }
    __device__ auto add(double sample) -> void {
        sum += sample;
        sum_sq += sample * sample;
    }
};

inline auto mean_and_error(const Sums& s, std::uint64_t paths) -> McEstimate {
    const auto np = static_cast<double>(paths);
    const double mean = s.sum / np;
    const double var = (s.sum_sq - np * mean * mean) / (np > 1.0 ? np - 1.0 : 1.0);
    return {mean, sqrt(var > 0.0 ? var / np : 0.0)};
}

// What a path needs of an option when time is cut into equal steps.
struct PathOption {
    double spot;
    double strike;
    double drift;
    double vol_sqrt_dt;
    double discount;
    int is_call;
};
// Computed on the host, whose compiler may contract differently from that of the CPU pricer: a
// difference of an ulp, far below the sampling error.
inline auto path_option(const BsOption& o, int steps) -> PathOption {
    const double dt = o.time / static_cast<double>(steps);
    return {o.spot,
            o.strike,
            (o.rate - o.dividend - 0.5 * o.volatility * o.volatility) * dt,
            o.volatility * sqrt(dt),
            exp(-o.rate * o.time),
            o.is_call};
}

__device__ inline auto exercise_value(int is_call, double strike, double s) -> double {
    return is_call != 0 ? fmax(s - strike, 0.0) : fmax(strike - s, 0.0);
}

// Acklam's approximation of the normal quantile, with the fused operations of nimblecas.rng.
__device__ inline auto acklam_central(double p) -> double {
    const double q = p - 0.5;
    const double r = q * q;
    double num = -3.969683028665376e+01;
    num = fma(num, r, 2.209460984245205e+02);
    num = fma(num, r, -2.759285104469687e+02);
    num = fma(num, r, 1.383577518672690e+02);
    num = fma(num, r, -3.066479806614716e+01);
    num = fma(num, r, 2.506628277459239e+00);
    num = num * q;
    double den = -5.447609879822406e+01;
    den = fma(den, r, 1.615858368580409e+02);
    den = fma(den, r, -1.556989798598866e+02);
    den = fma(den, r, 6.680131188771972e+01);
    den = fma(den, r, -1.328068155288572e+01);
    den = fma(den, r, 1.0);
    return num / den;
}
__device__ inline auto acklam_tail(double q) -> double {
    double num = -7.784894002430293e-03;
    num = fma(num, q, -3.223964580411365e-01);
    num = fma(num, q, -2.400758277161838e+00);
    num = fma(num, q, -2.549732539343734e+00);
    num = fma(num, q, 4.374664141464968e+00);
    num = fma(num, q, 2.938163982698783e+00);
    double den = 7.784695709041462e-03;
    den = fma(den, q, 3.224671290700398e-01);
    den = fma(den, q, 2.445134137142996e+00);
    den = fma(den, q, 3.754408661907416e+00);
    den = fma(den, q, 1.0);
    return num / den;
}
__device__ inline auto normal_draw(std::uint64_t key, std::uint64_t counter) -> double {
    const double u = fmin(fmax(uniform_unit(counter_u64(key, counter)), 1e-15), 1.0 - 1e-15);
    if (u < 0.02425) {
        return acklam_tail(sqrt(-2.0 * log(u)));
    }
    if (u <= 1.0 - 0.02425) {
        return acklam_central(u);
    }
    return -acklam_tail(sqrt(-2.0 * log(1.0 - u)));
}

// Path is a function object: path(option, key, p) is the discounted payoff of path p.
template <typename Path>
__global__ void path_segments_kernel(Path path, DeviceView<const PathOption> options,
                                     std::uint64_t paths, std::uint64_t key,
                                     DeviceView<Sums> partials) {
    const auto total = static_cast<long long>(partials.size());
    const auto segments = static_cast<long long>(partials.size() / options.size());
    for (long long i = first_item(); i < total; i += item_stride()) {
        const long long option = i / segments;
        const PathOption o = options[option];
        const std::uint64_t start = static_cast<std::uint64_t>(i - option * segments) * kSegmentPaths;
        const std::uint64_t end = segment_end(start, paths);
        Sums sums{0.0, 0.0};
        for (std::uint64_t p = start; p < end; ++p) {
            sums.add(path(o, key, p));
        }
        partials[i] = sums;
    }
}

template <typename Path>
auto price_by_paths(Path path, HostView<const BsOption> options, int steps, std::uint64_t paths,
                    std::uint64_t seed, HostView<McEstimate> estimates) -> int {
    if (options.empty()) {
        return 0;
    }
    constexpr std::uint64_t limit = cuda::std::numeric_limits<int>::max();
    if (steps < 1 || paths == 0 || paths > limit * kSegmentPaths ||
        options.size() > limit / segment_count(paths)) {
        return static_cast<int>(cudaErrorInvalidValue);
    }
    const std::size_t total = options.size() * segment_count(paths);
    DeviceRun run;
    const auto dev_options = run.upload_converted<PathOption>(
        options, [steps](const BsOption& o) { return path_option(o, steps); });
    const auto partials = run.allocate<Sums>(total);
    const auto sums = run.allocate<Sums>(options.size());
    run.launch([&] {
        path_segments_kernel<<<choose_blocks(total), kThreads>>>(
            path, DeviceView<const PathOption>{dev_options.view()}, paths, splitmix64(seed),
            partials.view());
    });
    run.launch([&] {
        sum_kernel<<<static_cast<int>(options.size()), kThreads>>>(
            DeviceView<const Sums>{partials.view()}, sums.view());
    });
    run.synchronize();
    run.download_converted(sums, estimates,
                           [paths](const Sums& s) { return mean_and_error(s, paths); });
    return run.status();
}

}  // namespace nimblecas::gpu_dev

#endif  // NIMBLECAS_GPU_MONTE_CARLO_CUH
