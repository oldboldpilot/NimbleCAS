// CUDA Longstaff-Schwartz pricing of American options.
// @author Olumuyiwa Oluwasanmi

#include <cuda/std/optional>

#include "gpu_monte_carlo.cuh"

namespace {

using namespace nimblecas::gpu_dev;
using Vector3 = cuda::std::array<double, 3>;
using Matrix3 = cuda::std::array<Vector3, 3>;

// The normal equations of the regression of the continuation value on {1, m, m^2} with
// m = s / strike, so that their conditioning does not depend on the unit of money.
struct Moments {
    double m0, m1, m2, m3, m4;  // sums of the powers of s
    double b0, b1, b2;          // sums of y s^k
    __device__ auto operator+=(const Moments& o) -> Moments& {
        m0 += o.m0;
        m1 += o.m1;
        m2 += o.m2;
        m3 += o.m3;
        m4 += o.m4;
        b0 += o.b0;
        b1 += o.b1;
        b2 += o.b2;
        return *this;
    }
};

// prices holds one row of all paths for each date.
__global__ void lsm_forward_kernel(PathOption o, int steps, std::uint64_t key,
                                   DeviceView<double> prices, DeviceView<double> cash) {
    const auto paths = static_cast<long long>(cash.size());
    for (long long p = first_item(); p < paths; p += item_stride()) {
        double s = o.spot;
        long long cell = p;
        prices[cell] = s;
        const std::uint64_t first = static_cast<std::uint64_t>(p) * static_cast<std::uint64_t>(steps);
        for (int t = 0; t < steps; ++t) {
            const double z = normal_draw(key, first + static_cast<std::uint64_t>(t));
            s *= exp(fma(o.vol_sqrt_dt, z, o.drift));
            cell += paths;
            prices[cell] = s;
        }
        cash[p] = exercise_value(o.is_call, o.strike, s);
    }
}

__global__ void lsm_moments_kernel(PathOption o, DeviceView<const double> prices,
                                   DeviceView<double> cash, DeviceView<Moments> partials) {
    const auto segments = static_cast<long long>(partials.size());
    for (long long segment = first_item(); segment < segments; segment += item_stride()) {
        const std::uint64_t start = static_cast<std::uint64_t>(segment) * kSegmentPaths;
        const std::uint64_t end = segment_end(start, cash.size());
        Moments m{};
        for (std::uint64_t p = start; p < end; ++p) {
            cash[p] *= o.discount;
            const double s = prices[p];
            if (exercise_value(o.is_call, o.strike, s) > 0.0) {
                const double y = cash[p];
                const double x = s / o.strike;
                const double x2 = x * x;
                m.m0 += 1.0;
                m.m1 += x;
                m.m2 += x2;
                m.m3 += x2 * x;
                m.m4 += x2 * x2;
                m.b0 += y;
                m.b1 += x * y;
                m.b2 += x2 * y;
            }
        }
        partials[segment] = m;
    }
}

__global__ void lsm_exercise_kernel(PathOption o, double beta0, double beta1, double beta2,
                                    DeviceView<const double> prices, DeviceView<double> cash) {
    const auto paths = static_cast<long long>(cash.size());
    for (long long p = first_item(); p < paths; p += item_stride()) {
        const double s = prices[p];
        const double exercise = exercise_value(o.is_call, o.strike, s);
        if (exercise > 0.0) {
            const double x = s / o.strike;
            const double continuation = beta0 + beta1 * x + beta2 * (x * x);
            if (exercise > continuation) {
                cash[p] = exercise;
            }
        }
    }
}

__global__ void lsm_discount_kernel(double discount, DeviceView<const double> cash,
                                    DeviceView<Sums> partials) {
    const auto segments = static_cast<long long>(partials.size());
    for (long long segment = first_item(); segment < segments; segment += item_stride()) {
        const std::uint64_t start = static_cast<std::uint64_t>(segment) * kSegmentPaths;
        const std::uint64_t end = segment_end(start, cash.size());
        Sums sums{0.0, 0.0};
        for (std::uint64_t p = start; p < end; ++p) {
            sums.add(cash[p] * discount);
        }
        partials[segment] = sums;
    }
}

// Gauss-Jordan elimination with partial pivoting, as in the CPU pricer; none if a is singular.
auto solve3(Matrix3 a, Vector3 b) -> cuda::std::optional<Vector3> {
    for (int col = 0; col < 3; ++col) {
        int pivot = col;
        for (int r = col + 1; r < 3; ++r) {
            if (fabs(a[r][col]) > fabs(a[pivot][col])) {
                pivot = r;
            }
        }
        if (fabs(a[pivot][col]) < 1e-14) {
            return cuda::std::nullopt;
        }
        cuda::std::swap(a[col], a[pivot]);
        cuda::std::swap(b[col], b[pivot]);
        for (int r = 0; r < 3; ++r) {
            if (r == col) {
                continue;
            }
            const double factor = a[r][col] / a[col][col];
            for (int c = col; c < 3; ++c) {
                a[r][c] -= factor * a[col][c];
            }
            b[r] -= factor * b[col];
        }
    }
    return Vector3{b[0] / a[0][0], b[1] / a[1][1], b[2] / a[2][2]};
}

}  // namespace

namespace nimblecas::gpu_bridge {

auto lsm_american_batch(HostView<const BsOption> options, int steps, std::uint64_t paths,
                        std::uint64_t seed, HostView<McEstimate> estimates) -> int {
    if (options.empty()) {
        return 0;
    }
    constexpr std::uint64_t max_cells = 500000000;
    if (paths < 4 || steps < 1 || steps > 100000 ||
        paths > max_cells / (static_cast<std::uint64_t>(steps) + 1) ||
        cuda::std::any_of(options.begin(), options.end(), [](const BsOption& o) {
            return o.spot <= 0.0 || o.volatility <= 0.0 || o.time <= 0.0 || o.strike <= 0.0;
        })) {
        return static_cast<int>(cudaErrorInvalidValue);
    }
    DeviceRun run;
    const auto prices = run.allocate<double>(paths * (static_cast<std::uint64_t>(steps) + 1));
    const auto cash = run.allocate<double>(paths);
    const auto partial_moments = run.allocate<Moments>(segment_count(paths));
    const auto moments = run.allocate<Moments>(1);
    const auto partial_sums = run.allocate<Sums>(segment_count(paths));
    const auto sums = run.allocate<Sums>(1);
    const int path_blocks = choose_blocks(static_cast<long long>(paths));
    const int segment_blocks = choose_blocks(static_cast<long long>(segment_count(paths)));

    auto estimate = estimates.begin();
    for (const BsOption& option : options) {
        PathOption o = path_option(option, steps);
        o.discount = exp(-option.rate * (option.time / static_cast<double>(steps)));  // one step
        run.launch([&] {
            lsm_forward_kernel<<<path_blocks, kThreads>>>(o, steps, splitmix64(seed),
                                                          prices.view(), cash.view());
        });
        for (int t = steps - 1; run.ok() && t >= 1; --t) {
            const DeviceView<const double> row =
                prices.view().subspan(static_cast<std::uint64_t>(t) * paths, paths);
            run.launch([&] {
                lsm_moments_kernel<<<segment_blocks, kThreads>>>(o, row, cash.view(),
                                                                 partial_moments.view());
            });
            run.launch([&] {
                sum_kernel<<<1, kThreads>>>(DeviceView<const Moments>{partial_moments.view()},
                                            moments.view());
            });
            const Moments m = run.read(moments);
            if (m.m0 < 3.0) {
                continue;  // too few paths in the money for three coefficients
            }
            const auto beta = solve3(Matrix3{Vector3{m.m0, m.m1, m.m2}, Vector3{m.m1, m.m2, m.m3},
                                             Vector3{m.m2, m.m3, m.m4}},
                                     Vector3{m.b0, m.b1, m.b2});
            if (beta) {
                run.launch([&] {
                    lsm_exercise_kernel<<<path_blocks, kThreads>>>(o, (*beta)[0], (*beta)[1],
                                                                   (*beta)[2], row, cash.view());
                });
            }
        }
        run.launch([&] {
            lsm_discount_kernel<<<segment_blocks, kThreads>>>(o.discount, cash.view(),
                                                              partial_sums.view());
        });
        run.launch([&] {
            sum_kernel<<<1, kThreads>>>(DeviceView<const Sums>{partial_sums.view()}, sums.view());
        });
        const Sums total = run.read(sums);
        if (!run.ok()) {
            break;
        }
        const McEstimate e = mean_and_error(total, paths);
        const double immediate = option.is_call != 0 ? fmax(option.spot - option.strike, 0.0)
                                                     : fmax(option.strike - option.spot, 0.0);
        *estimate++ = {fmax(e.price, immediate), e.std_error};
    }
    return run.status();
}

}  // namespace nimblecas::gpu_bridge
