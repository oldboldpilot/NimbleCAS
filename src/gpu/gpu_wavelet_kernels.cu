// CUDA kernels for batched wavelet transforms with an arbitrary filter bank.
// @author Olumuyiwa Oluwasanmi

#include "gpu_device_buffer.cuh"

namespace {

using namespace nimblecas::gpu_bridge;
using namespace nimblecas::gpu_dev;

struct Coefficients {
    double approximation;
    double detail;
};

// The two filters applied to the periodic signal from the sample `start` on.
__device__ inline auto filter_at(DeviceView<const double> signal, long long start,
                                 DeviceView<const double> lo, DeviceView<const double> hi)
    -> Coefficients {
    const auto len = static_cast<long long>(signal.size());
    const int taps = static_cast<int>(lo.size());
    Coefficients c{0.0, 0.0};
    for (int k = 0; k < taps; ++k) {
        const int sample = static_cast<int>((start + k) % len);
        const double x = signal[sample];
        c.approximation = fma(lo[k], x, c.approximation);
        c.detail = fma(hi[k], x, c.detail);
    }
    return c;
}

// `step` is the distance between output coefficients in samples: 2 for the decimated transform
// and 1 for the stationary one. A thread computes both coefficients of one position.
__global__ void wavelet_kernel(DeviceView<const double> in, int batch, int len, int step,
                               DeviceView<const double> lo, DeviceView<const double> hi,
                               DeviceView<double> out) {
    const int positions = len / step;
    const long long total = static_cast<long long>(batch) * positions;
    for (long long item = first_item(); item < total; item += item_stride()) {
        const long long signal = item / positions;
        const long long i = item - signal * positions;
        const Coefficients c = filter_at(in.subspan(signal * len, len), i * step, lo, hi);
        const auto block = out.subspan(signal * 2 * positions, 2LL * positions);
        block[i] = c.approximation;
        block.subspan(positions)[i] = c.detail;
    }
}

auto transform(HostView<const double> data, int batch, HostView<const double> lo,
               HostView<const double> hi, HostView<double> out, int step) -> int {
    if (batch <= 0 || data.empty() || lo.empty()) {
        return 0;
    }
    const int len = static_cast<int>(data.size() / batch);
    if (len % step != 0) {
        return static_cast<int>(cudaErrorInvalidValue);
    }
    DeviceRun run;
    const PinnedView pin_data{data};
    const PinnedView pin_out{out};
    const PinnedView pin_lo{lo};
    const PinnedView pin_hi{hi};
    const auto dev_in = run.upload(data);
    const auto dev_out = run.allocate<double>(out.size());
    const auto dev_lo = run.upload(lo);
    const auto dev_hi = run.upload(hi);
    run.launch([&] {
        wavelet_kernel<<<choose_blocks(static_cast<long long>(data.size()) / step), kThreads>>>(
            dev_in.view(), batch, len, step, dev_lo.view(), dev_hi.view(), dev_out.view());
    });
    run.synchronize();
    run.download(dev_out, out);
    return run.status();
}

}  // namespace

namespace nimblecas::gpu_bridge {

auto dwt_batch(HostView<const double> data, int batch, HostView<const double> lo,
               HostView<const double> hi, HostView<double> out) -> int {
    return transform(data, batch, lo, hi, out, 2);
}

auto swt_batch(HostView<const double> data, int batch, HostView<const double> lo,
               HostView<const double> hi, HostView<double> out) -> int {
    return transform(data, batch, lo, hi, out, 1);
}

}  // namespace nimblecas::gpu_bridge
