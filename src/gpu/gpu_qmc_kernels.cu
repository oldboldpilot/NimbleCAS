// CUDA kernels for quasi-Monte Carlo point sets.
// @author Olumuyiwa Oluwasanmi

#include "gpu_device_buffer.cuh"

namespace {

using namespace nimblecas::gpu_bridge;
using namespace nimblecas::gpu_dev;

// Warnock: D2*^2 = 3^-d - (2^{1-d}/N) sum_i prod_k (1 - x_ik^2)
//                  + (1/N^2) sum_i sum_j prod_k (1 - max(x_ik, x_jk)).
// A thread adds the terms of its points i to both sums; each block writes one partial sum.
__global__ void l2_star_discrepancy_kernel(DeviceView<const double> points, int dimension,
                                           DeviceView<double> partials) {
    __shared__ double cells[kThreads];
    const auto n = static_cast<long long>(points.size() / dimension);
    const double inv_n = 1.0 / static_cast<double>(n);
    const double inv_n2 = inv_n * inv_n;
    const double coeff_s1 = -pow(2.0, 1.0 - static_cast<double>(dimension)) * inv_n;

    double mine = 0.0;
    for (long long i = first_item(); i < n; i += item_stride()) {
        const auto xi = points.subspan(i * dimension, dimension);
        double p1 = 1.0;
        for (int k = 0; k < dimension; ++k) {
            p1 *= (1.0 - xi[k] * xi[k]);
        }
        double s2 = 0.0;
        for (long long j = 0; j < n; ++j) {
            const auto xj = points.subspan(j * dimension, dimension);
            double p2 = 1.0;
            for (int k = 0; k < dimension; ++k) {
                p2 *= (1.0 - fmax(xi[k], xj[k]));
            }
            s2 += p2;
        }
        mine += coeff_s1 * p1 + inv_n2 * s2;
    }

    const double total = tree_sum(cells, mine);
    if (threadIdx.x == 0) {
        partials[blockIdx.x] = total;
    }
}

__global__ void sobol_batch_kernel(DeviceView<const std::uint32_t> directions, std::uint64_t n0,
                                   int dimension, DeviceView<double> points) {
    constexpr int kBits = 32;
    const auto count = static_cast<long long>(points.size() / dimension);
    for (long long i = first_item(); i < count; i += item_stride()) {
        const std::uint64_t n = n0 + static_cast<std::uint64_t>(i);
        const auto gray = static_cast<std::uint32_t>(n ^ (n >> 1));
        const auto point = points.subspan(i * dimension, dimension);
        for (int d = 0; d < dimension; ++d) {
            const auto direction = directions.subspan(d * kBits, kBits);
            std::uint32_t x = 0;
            int bit = 0;
            for (std::uint32_t g = gray; g != 0; g >>= 1) {
                if ((g & 1U) != 0) {
                    x ^= direction[bit];
                }
                ++bit;
            }
            point[d] = static_cast<double>(x) * 2.3283064365386962890625e-10;  // 2^-32
        }
    }
}

__global__ void halton_batch_kernel(DeviceView<const int> primes, std::uint64_t n0,
                                    DeviceView<double> points) {
    const int dimension = static_cast<int>(primes.size());
    const auto count = static_cast<long long>(points.size() / dimension);
    for (long long i = first_item(); i < count; i += item_stride()) {
        const auto point = points.subspan(i * dimension, dimension);
        for (int d = 0; d < dimension; ++d) {
            const auto base = static_cast<std::uint64_t>(primes[d]);
            const double inv_base = 1.0 / static_cast<double>(base);
            double value = 0.0;
            double weight = inv_base;
            for (std::uint64_t m = n0 + static_cast<std::uint64_t>(i); m > 0; m /= base) {
                value += static_cast<double>(m % base) * weight;
                weight *= inv_base;
            }
            point[d] = value;
        }
    }
}

}  // namespace

namespace nimblecas::gpu_bridge {

auto l2_star_discrepancy(HostView<const double> points, int dimension, double& discrepancy)
    -> int {
    discrepancy = 0.0;
    if (points.empty() || dimension <= 0) {
        return 0;
    }
    const int blocks = choose_blocks(static_cast<long long>(points.size() / dimension));
    DeviceRun run;
    const PinnedView pin_points{points};
    const auto dev_points = run.upload(points);
    const auto partials = run.allocate<double>(blocks);
    const auto sum = run.allocate<double>(1);
    run.launch([&] {
        l2_star_discrepancy_kernel<<<blocks, kThreads>>>(dev_points.view(), dimension,
                                                         partials.view());
    });
    run.launch([&] {
        sum_kernel<<<1, kThreads>>>(DeviceView<const double>{partials.view()}, sum.view());
    });
    run.synchronize();
    const double total = run.read(sum);
    if (run.ok()) {
        const double d2 = pow(3.0, -static_cast<double>(dimension)) + total;
        discrepancy = sqrt(fmax(d2, 0.0));
    }
    return run.status();
}

auto sobol_batch(HostView<const std::uint32_t> directions, std::uint64_t n0, int dimension,
                 HostView<double> points) -> int {
    if (points.empty() || dimension <= 0) {
        return 0;
    }
    const int blocks = choose_blocks(static_cast<long long>(points.size() / dimension));
    DeviceRun run;
    const PinnedView pin_points{points};
    const auto dev_directions = run.upload(directions);
    const auto dev_points = run.allocate<double>(points.size());
    run.launch([&] {
        sobol_batch_kernel<<<blocks, kThreads>>>(
            dev_directions.view(), n0, dimension, dev_points.view());
    });
    run.synchronize();
    run.download(dev_points, points);
    return run.status();
}

auto halton_batch(HostView<const int> primes, std::uint64_t n0, HostView<double> points) -> int {
    if (points.empty() || primes.empty()) {
        return 0;
    }
    const int blocks = choose_blocks(static_cast<long long>(points.size() / primes.size()));
    DeviceRun run;
    const PinnedView pin_points{points};
    const auto dev_primes = run.upload(primes);
    const auto dev_points = run.allocate<double>(points.size());
    run.launch([&] {
        halton_batch_kernel<<<blocks, kThreads>>>(
            dev_primes.view(), n0, dev_points.view());
    });
    run.synchronize();
    run.download(dev_points, points);
    return run.status();
}

}  // namespace nimblecas::gpu_bridge
