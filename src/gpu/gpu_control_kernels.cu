// CUDA kernels for Bode and Nyquist frequency-response sweeps.
// @author Olumuyiwa Oluwasanmi

#include "gpu_device_buffer.cuh"

namespace {

using namespace nimblecas::gpu_bridge;
using namespace nimblecas::gpu_dev;

struct Complex {
    double re;
    double im;
};

// The polynomial with the real coefficients `coeffs` (low degree first) at i * w.
__device__ inline auto eval_on_axis(DeviceView<const double> coeffs, double w) -> Complex {
    Complex acc{0.0, 0.0};
    for (int k = static_cast<int>(coeffs.size()) - 1; k >= 0; --k) {
        acc = {-acc.im * w + coeffs[k], acc.re * w};
    }
    return acc;
}

// Smith's scaled division, which the std::complex of the CPU path uses too. Dividing by
// |d|^2 instead overflows once |d| > 1.34e154 and underflows below 1.5e-162, and a denominator
// of high order reaches both at the ends of a sweep.
__device__ inline auto divide(Complex n, Complex d) -> Complex {
    if (d.re == 0.0 && d.im == 0.0) {
        // A pole on the axis: infinite, as std::complex has it, where Smith's r would be 0/0.
        const double infinite = copysign(cuda::std::numeric_limits<double>::infinity(), d.re);
        return {infinite * n.re, infinite * n.im};
    }
    if (fabs(d.re) >= fabs(d.im)) {
        const double r = d.im / d.re;
        const double t = 1.0 / (d.re + d.im * r);
        return {(n.re + n.im * r) * t, (n.im - n.re * r) * t};
    }
    const double r = d.re / d.im;
    const double t = 1.0 / (d.re * r + d.im);
    return {(n.re * r + n.im) * t, (n.im * r - n.re) * t};
}

__global__ void bode_sweep_kernel(DeviceView<const double> numerator,
                                  DeviceView<const double> denominator,
                                  DeviceView<const double> omegas,
                                  DeviceView<double> magnitude_db, DeviceView<double> phase_deg) {
    constexpr double rad_to_deg = 180.0 / 3.141592653589793238462643383279502884;
    const auto count = static_cast<long long>(omegas.size());
    for (long long i = first_item(); i < count; i += item_stride()) {
        const double w = omegas[i];
        const Complex h = divide(eval_on_axis(numerator, w), eval_on_axis(denominator, w));
        magnitude_db[i] = 20.0 * log10(hypot(h.re, h.im));
        phase_deg[i] = atan2(h.im, h.re) * rad_to_deg;
    }
}

__global__ void nyquist_sweep_kernel(DeviceView<const double> numerator,
                                     DeviceView<const double> denominator,
                                     DeviceView<const double> omegas, DeviceView<double> re,
                                     DeviceView<double> im) {
    const auto count = static_cast<long long>(omegas.size());
    for (long long i = first_item(); i < count; i += item_stride()) {
        const double w = omegas[i];
        const Complex h = divide(eval_on_axis(numerator, w), eval_on_axis(denominator, w));
        re[i] = h.re;
        im[i] = h.im;
    }
}

}  // namespace

namespace nimblecas::gpu_bridge {

auto bode_sweep(HostView<const double> numerator, HostView<const double> denominator,
                HostView<const double> omegas, HostView<double> magnitude_db,
                HostView<double> phase_deg) -> int {
    if (omegas.empty()) {
        return 0;
    }
    DeviceRun run;
    const auto dev_num = run.upload(numerator);
    const auto dev_den = run.upload(denominator);
    const auto dev_omegas = run.upload(omegas);
    const auto dev_magnitude = run.allocate<double>(omegas.size());
    const auto dev_phase = run.allocate<double>(omegas.size());
    run.launch([&] {
        bode_sweep_kernel<<<choose_blocks(omegas.size()), kThreads>>>(
            dev_num.view(), dev_den.view(), dev_omegas.view(), dev_magnitude.view(),
            dev_phase.view());
    });
    run.synchronize();
    run.download(dev_magnitude, magnitude_db);
    run.download(dev_phase, phase_deg);
    return run.status();
}

auto nyquist_sweep(HostView<const double> numerator, HostView<const double> denominator,
                   HostView<const double> omegas, HostView<double> re, HostView<double> im)
    -> int {
    if (omegas.empty()) {
        return 0;
    }
    DeviceRun run;
    const auto dev_num = run.upload(numerator);
    const auto dev_den = run.upload(denominator);
    const auto dev_omegas = run.upload(omegas);
    const auto dev_re = run.allocate<double>(omegas.size());
    const auto dev_im = run.allocate<double>(omegas.size());
    run.launch([&] {
        nyquist_sweep_kernel<<<choose_blocks(omegas.size()), kThreads>>>(
            dev_num.view(), dev_den.view(), dev_omegas.view(), dev_re.view(), dev_im.view());
    });
    run.synchronize();
    run.download(dev_re, re);
    run.download(dev_im, im);
    return run.status();
}

}  // namespace nimblecas::gpu_bridge
