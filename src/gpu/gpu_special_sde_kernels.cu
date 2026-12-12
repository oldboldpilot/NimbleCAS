// CUDA kernels for nimblecas.special and nimblecas.sde.
// @author Olumuyiwa Oluwasanmi
#include <cuda_runtime.h>
#include <stdint.h>

#include "gpu_bridge.h"
#include "gpu_special_sde_device.cuh"

namespace {

constexpr int kBlockSize = 256;

template <int Op>
__global__ void special_kernel(const double* x, int n, double* out, int* status) {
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

__global__ void sde_kernel(int model, int scheme, double x0, double p1, double p2, double p3,
                           double T, uint64_t steps, uint64_t paths, uint64_t seed,
                           double* out) {
    const uint64_t idx =
        static_cast<uint64_t>(blockIdx.x) * static_cast<uint64_t>(blockDim.x) + threadIdx.x;
    if (idx >= paths) return;
    out[idx] = nimblecas::gpu_dev::sde_terminal_dev(model, scheme, x0, p1, p2, p3, T, steps, seed,
                                                    idx);
}

template <int Op>
int run_special_cuda(const double* x, int n, double* out, int* out_status) {
    if (n <= 0) return 0;
    double* d_x = nullptr;
    double* d_out = nullptr;
    int* d_st = nullptr;
    const size_t bytes_d = static_cast<size_t>(n) * sizeof(double);
    const size_t bytes_i = static_cast<size_t>(n) * sizeof(int);
    cudaError_t err = cudaMalloc(&d_x, bytes_d);
    if (err != cudaSuccess) return static_cast<int>(err);
    err = cudaMalloc(&d_out, bytes_d);
    if (err != cudaSuccess) { cudaFree(d_x); return static_cast<int>(err); }
    err = cudaMalloc(&d_st, bytes_i);
    if (err != cudaSuccess) { cudaFree(d_x); cudaFree(d_out); return static_cast<int>(err); }
    err = cudaMemcpy(d_x, x, bytes_d, cudaMemcpyHostToDevice);
    if (err == cudaSuccess) {
        const int blocks = (n + kBlockSize - 1) / kBlockSize;
        special_kernel<Op><<<blocks, kBlockSize>>>(d_x, n, d_out, d_st);
        err = cudaGetLastError();
        if (err == cudaSuccess) err = cudaDeviceSynchronize();
        if (err == cudaSuccess) err = cudaMemcpy(out, d_out, bytes_d, cudaMemcpyDeviceToHost);
        if (err == cudaSuccess) err = cudaMemcpy(out_status, d_st, bytes_i, cudaMemcpyDeviceToHost);
    }
    cudaFree(d_x);
    cudaFree(d_out);
    cudaFree(d_st);
    return static_cast<int>(err);
}

}  // namespace

extern "C" {

int nimblecas_gpu_lambert_w0_batch(const double* x, int n, double* out, int* out_status) {
    return run_special_cuda<0>(x, n, out, out_status);
}
int nimblecas_gpu_dawson_batch(const double* x, int n, double* out, int* out_status) {
    return run_special_cuda<1>(x, n, out, out_status);
}
int nimblecas_gpu_erfi_batch(const double* x, int n, double* out, int* out_status) {
    return run_special_cuda<2>(x, n, out, out_status);
}
int nimblecas_gpu_dilog_batch(const double* x, int n, double* out, int* out_status) {
    return run_special_cuda<3>(x, n, out, out_status);
}

int nimblecas_gpu_sde_terminal_batch(int model, int scheme, double x0, double p1, double p2,
                                     double p3, double T, uint64_t steps, uint64_t paths,
                                     uint64_t seed, double* out_terminals) {
    if (paths == 0) return 0;
    double* d_out = nullptr;
    const size_t bytes = static_cast<size_t>(paths) * sizeof(double);
    cudaError_t err = cudaMalloc(&d_out, bytes);
    if (err != cudaSuccess) return static_cast<int>(err);
    const unsigned int blocks = static_cast<unsigned int>((paths + kBlockSize - 1) / kBlockSize);
    sde_kernel<<<blocks, kBlockSize>>>(model, scheme, x0, p1, p2, p3, T, steps, paths, seed, d_out);
    err = cudaGetLastError();
    if (err == cudaSuccess) err = cudaDeviceSynchronize();
    if (err == cudaSuccess) err = cudaMemcpy(out_terminals, d_out, bytes, cudaMemcpyDeviceToHost);
    cudaFree(d_out);
    return static_cast<int>(err);
}

}  // extern "C"
