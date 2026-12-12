// ROCm / HIP backend for nimblecas.special and nimblecas.sde (compiled by hipcc).
// @author Olumuyiwa Oluwasanmi
#include <hip/hip_runtime.h>
#include <stdint.h>

#include "gpu_bridge.h"
#include "gpu_special_sde_device.cuh"

namespace {

constexpr int kBlockSize = 256;

template <int Op>
__global__ void special_hip_kernel(const double* x, int n, double* out, int* status) {
    const int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= n) return;
    int st = 0;
    double res = 0.0;
    if constexpr (Op == 0) res = nimblecas::gpu_dev::lambert_w0_dev(x[idx], &st);
    if constexpr (Op == 1) res = nimblecas::gpu_dev::dawson_dev(x[idx], &st);
    if constexpr (Op == 2) res = nimblecas::gpu_dev::erfi_dev(x[idx], &st);
    if constexpr (Op == 3) res = nimblecas::gpu_dev::dilog_dev(x[idx], &st);
    out[idx] = res;
    status[idx] = st;
}

__global__ void sde_hip_kernel(int model, int scheme, double x0, double p1, double p2, double p3,
                               double T, uint64_t steps, uint64_t paths, uint64_t seed,
                               double* out) {
    const uint64_t idx =
        static_cast<uint64_t>(blockIdx.x) * static_cast<uint64_t>(blockDim.x) + threadIdx.x;
    if (idx >= paths) return;
    out[idx] = nimblecas::gpu_dev::sde_terminal_dev(model, scheme, x0, p1, p2, p3, T, steps, seed,
                                                    idx);
}

template <int Op>
int run_special_hip(const double* x, int n, double* out, int* out_status) {
    if (n <= 0) return 0;
    double* d_x = nullptr;
    double* d_out = nullptr;
    int* d_st = nullptr;
    const size_t bytes_d = static_cast<size_t>(n) * sizeof(double);
    const size_t bytes_i = static_cast<size_t>(n) * sizeof(int);
    hipError_t err = hipMalloc(&d_x, bytes_d);
    if (err != hipSuccess) return static_cast<int>(err);
    err = hipMalloc(&d_out, bytes_d);
    if (err != hipSuccess) { hipFree(d_x); return static_cast<int>(err); }
    err = hipMalloc(&d_st, bytes_i);
    if (err != hipSuccess) { hipFree(d_x); hipFree(d_out); return static_cast<int>(err); }
    err = hipMemcpy(d_x, x, bytes_d, hipMemcpyHostToDevice);
    if (err == hipSuccess) {
        const int blocks = (n + kBlockSize - 1) / kBlockSize;
        hipLaunchKernelGGL(special_hip_kernel<Op>, dim3(blocks), dim3(kBlockSize), 0, 0,
                           d_x, n, d_out, d_st);
        err = hipGetLastError();
        if (err == hipSuccess) err = hipDeviceSynchronize();
        if (err == hipSuccess) err = hipMemcpy(out, d_out, bytes_d, hipMemcpyDeviceToHost);
        if (err == hipSuccess) err = hipMemcpy(out_status, d_st, bytes_i, hipMemcpyDeviceToHost);
    }
    hipFree(d_x);
    hipFree(d_out);
    hipFree(d_st);
    return static_cast<int>(err);
}

}  // namespace

extern "C" {

int nimblecas_gpu_device_count(void) {
    int count = 0;
    if (hipGetDeviceCount(&count) != hipSuccess) return 0;
    return count;
}

int nimblecas_gpu_lambert_w0_batch(const double* x, int n, double* out, int* out_status) {
    return run_special_hip<0>(x, n, out, out_status);
}
int nimblecas_gpu_dawson_batch(const double* x, int n, double* out, int* out_status) {
    return run_special_hip<1>(x, n, out, out_status);
}
int nimblecas_gpu_erfi_batch(const double* x, int n, double* out, int* out_status) {
    return run_special_hip<2>(x, n, out, out_status);
}
int nimblecas_gpu_dilog_batch(const double* x, int n, double* out, int* out_status) {
    return run_special_hip<3>(x, n, out, out_status);
}

int nimblecas_gpu_sde_terminal_batch(int model, int scheme, double x0, double p1, double p2,
                                     double p3, double T, uint64_t steps, uint64_t paths,
                                     uint64_t seed, double* out_terminals) {
    if (paths == 0) return 0;
    double* d_out = nullptr;
    const size_t bytes = static_cast<size_t>(paths) * sizeof(double);
    hipError_t err = hipMalloc(&d_out, bytes);
    if (err != hipSuccess) return static_cast<int>(err);
    const unsigned int blocks = static_cast<unsigned int>((paths + kBlockSize - 1) / kBlockSize);
    hipLaunchKernelGGL(sde_hip_kernel, dim3(blocks), dim3(kBlockSize), 0, 0,
                       model, scheme, x0, p1, p2, p3, T, steps, paths, seed, d_out);
    err = hipGetLastError();
    if (err == hipSuccess) err = hipDeviceSynchronize();
    if (err == hipSuccess) err = hipMemcpy(out_terminals, d_out, bytes, hipMemcpyDeviceToHost);
    hipFree(d_out);
    return static_cast<int>(err);
}

}  // extern "C"
