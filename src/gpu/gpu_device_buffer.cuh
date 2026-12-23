// Ownership, views, transfers and launches of CUDA device memory for the kernels in src/gpu.
// @author Olumuyiwa Oluwasanmi
//
// The kernels take DeviceView (cuda::std::span) and the drivers own memory in Buffer, so the
// address that the CUDA runtime needs appears in this file only. Nothing here throws or needs
// the libstdc++ runtime: the objects link into programs that use libc++.
#ifndef NIMBLECAS_GPU_DEVICE_BUFFER_CUH
#define NIMBLECAS_GPU_DEVICE_BUFFER_CUH

// nvcc includes the CUDA runtime header itself at the top of every .cu file.
#include <cuda/std/algorithm>
#include <cuda/std/array>
#include <cuda/std/limits>
#include <cuda/std/span>
#include <cuda/std/type_traits>
#include <memory>

#include "gpu_bridge.h"

namespace nimblecas::gpu_dev {

using gpu_bridge::HostView;
template <typename T>
using DeviceView = cuda::std::span<T>;

// Every launch uses blocks of this many threads unless its kernel says otherwise. It is a
// power of two, as tree_sum requires, and part of the documented shape of the reductions.
inline constexpr int kThreads = 256;

// Owns an object that a runtime call will create; empty until then.
template <typename T, typename Destroy>
auto owner_of(Destroy& destroy) -> std::unique_ptr<T, Destroy&> {
    return {std::shared_ptr<T>{}.get(), destroy};
}

// Page-locked host memory reports a failure to allocate by a status, where new would throw.
enum class Memory { device, host };

template <typename T, Memory kMemory = Memory::device>
class Buffer {
public:
    // The elements are not initialized. An empty buffer still owns one element, because a
    // kernel argument needs a valid address.
    [[nodiscard]] auto allocate(std::size_t count) -> cudaError_t {
        const std::size_t bytes = cuda::std::max<std::size_t>(count, 1) * sizeof(T);
        cudaError_t error = cudaSuccess;
        if constexpr (kMemory == Memory::device) {
            error = cudaMalloc(std::out_ptr(owned_), bytes);
        } else {
            error = cudaMallocHost(std::out_ptr(owned_), bytes);
        }
        size_ = error == cudaSuccess ? count : 0;
        return error;
    }
    [[nodiscard]] auto view() const -> cuda::std::span<T> { return {owned_.get(), size_}; }

private:
    static constexpr auto& kFree = [] -> auto& {
        if constexpr (kMemory == Memory::device) {
            return cudaFree;
        } else {
            return cudaFreeHost;
        }
    }();
    std::unique_ptr<T[], decltype(kFree)> owned_ = owner_of<T[]>(kFree);
    std::size_t size_ = 0;
};

// Page-locks a large host view while it lives, so that copies use DMA directly. Registration
// has a fixed cost, hence the threshold; when it fails the copies are only slower.
template <typename T>
class PinnedView {
public:
    explicit PinnedView(HostView<T> view) : view_{view} {
        if (view.size_bytes() >= kThresholdBytes) {
            registered_ = cudaHostRegister(&writable(), view.size_bytes(),
                                           cudaHostRegisterDefault) == cudaSuccess;
            if (!registered_) {
                cudaGetLastError();
            }
        }
    }
    ~PinnedView() {
        if (registered_ && cudaHostUnregister(&writable()) != cudaSuccess) {
            cudaGetLastError();  // the transfers have completed
        }
    }
    PinnedView(const PinnedView&) = delete;
    auto operator=(const PinnedView&) -> PinnedView& = delete;

private:
    static constexpr std::size_t kThresholdBytes = 256 * 1024;
    // The runtime takes a mutable address even for memory that it only reads.
    auto writable() const -> cuda::std::remove_const_t<T>& {
        return const_cast<cuda::std::remove_const_t<T>&>(view_.front());
    }

    HostView<T> view_;
    bool registered_ = false;
};

// One sequence of runtime calls. It keeps the first error, and after an error every later step
// does nothing, so a driver reads as a straight line and returns status() at its end.
class DeviceRun {
public:
    [[nodiscard]] auto ok() const -> bool { return error_ == cudaSuccess; }
    // 0, or the CUDA error code of the first step that failed.
    [[nodiscard]] auto status() const -> int { return static_cast<int>(error_); }

    auto check(cudaError_t step) -> void {
        if (ok() && step != cudaSuccess) {
            error_ = step;
            cudaGetLastError();  // or the next driver would take this error for its own
        }
    }

    template <typename T>
    [[nodiscard]] auto allocate(std::size_t count) -> Buffer<T> {
        Buffer<T> buffer;
        if (ok()) {
            check(buffer.allocate(count));
        }
        return buffer;
    }
    template <typename T>
    [[nodiscard]] auto upload(HostView<T> host) -> Buffer<cuda::std::remove_const_t<T>> {
        auto buffer = allocate<cuda::std::remove_const_t<T>>(host.size());
        transfer(host, buffer.view(), cudaMemcpyHostToDevice);
        return buffer;
    }
    // Uploads convert(s) for every s. The converted elements pass through a block on the stack,
    // because this code must not make a host allocation that can throw.
    template <typename T, typename S, typename Convert>
    [[nodiscard]] auto upload_converted(HostView<const S> source, Convert convert) -> Buffer<T> {
        auto buffer = allocate<T>(source.size());
        cuda::std::array<T, 256> chunk;
        for (std::size_t at = 0; ok() && at < source.size(); at += chunk.size()) {
            const auto part =
                source.subspan(at, cuda::std::min(chunk.size(), source.size() - at));
            cuda::std::transform(part.begin(), part.end(), chunk.begin(), convert);
            const auto ready = HostView<T>{chunk}.first(part.size());
            transfer(ready, buffer.view().subspan(at, part.size()), cudaMemcpyHostToDevice);
        }
        return buffer;
    }
    template <typename T>
    auto download(const Buffer<T>& from, HostView<T> to) -> void {
        transfer(from.view(), to, cudaMemcpyDeviceToHost);
    }
    template <typename T, typename D, typename Convert>
    auto download_converted(const Buffer<T>& from, HostView<D> to, Convert convert) -> void {
        cuda::std::array<T, 256> chunk;
        for (std::size_t at = 0; ok() && at < to.size(); at += chunk.size()) {
            const auto part = HostView<T>{chunk}.first(cuda::std::min(chunk.size(), to.size() - at));
            transfer(from.view().subspan(at, part.size()), part, cudaMemcpyDeviceToHost);
            if (ok()) {
                cuda::std::transform(part.begin(), part.end(), to.subspan(at).begin(), convert);
            }
        }
    }
    // The first element, or T{} after an error.
    template <typename T>
    [[nodiscard]] auto read(const Buffer<T>& from) -> T {
        T value{};
        transfer(from.view().first(ok() ? 1 : 0), HostView<T>{&value, 1}, cudaMemcpyDeviceToHost);
        return value;
    }
    template <typename T>
    auto write(DeviceView<T> to, T value) -> void {
        transfer(HostView<T>{&value, 1}, to, cudaMemcpyHostToDevice);
    }
    template <typename T>
    auto copy(DeviceView<T> from, DeviceView<cuda::std::remove_const_t<T>> to) -> void {
        transfer(from, to, cudaMemcpyDeviceToDevice);
    }
    template <typename T>
    auto fill_bytes(const Buffer<T>& buffer, int byte) -> void {
        if (ok()) {
            check(cudaMemset(buffer.view().data(), byte, buffer.view().size_bytes()));
        }
    }

    // `start` launches one kernel.
    template <typename Start>
    auto launch(Start start) -> void {
        if (ok()) {
            start();
            check(cudaGetLastError());
        }
    }
    auto synchronize() -> void {
        if (ok()) {
            check(cudaDeviceSynchronize());
        }
    }

private:
    template <typename From, typename To>
    auto transfer(From from, To to, cudaMemcpyKind kind) -> void {
        if (ok() && !from.empty()) {
            check(cudaMemcpy(to.data(), from.data(), from.size_bytes(), kind));
        }
    }

    cudaError_t error_ = cudaSuccess;
};

// 32 blocks for each multiprocessor of the current device, or 0 when it cannot be queried.
inline auto block_limit() -> int {
    int device = 0;
    int multiprocessors = 0;
    if (cudaGetDevice(&device) != cudaSuccess ||
        cudaDeviceGetAttribute(&multiprocessors, cudaDevAttrMultiProcessorCount, device) !=
            cudaSuccess) {
        cudaGetLastError();
        return 0;
    }
    return multiprocessors * 32;
}

// Blocks for `work` items that kernels share by grid stride: enough to occupy the device, never
// more than there is work for. The value affects speed only.
inline auto choose_blocks(long long work, int threads = kThreads) -> int {
    const long long needed = cuda::std::max(1LL, (work + threads - 1) / threads);
    const long long limit = block_limit();
    return static_cast<int>(cuda::std::min<long long>(
        limit > 0 ? cuda::std::min(limit, needed) : needed, cuda::std::numeric_limits<int>::max()));
}

// Grid stride: thread t takes the items first_item(), first_item() + item_stride(), ...
__device__ inline auto first_item() -> long long {
    return static_cast<long long>(blockIdx.x) * blockDim.x + threadIdx.x;
}
__device__ inline auto item_stride() -> long long {
    return static_cast<long long>(gridDim.x) * blockDim.x;
}

// The sum of `mine` over the kThreads threads of the block, which must all call it. `cells` is
// shared memory. The shape of the tree is fixed, so the result does not depend on the grid.
template <typename T>
__device__ inline auto tree_sum(T (&cells)[kThreads], T mine) -> T {
    const int tid = static_cast<int>(threadIdx.x);
    cells[tid] = mine;
    __syncthreads();
    for (int half = kThreads / 2; half > 0; half /= 2) {
        const int partner = tid + half;
        if (tid < half) {
            cells[tid] += cells[partner];
        }
        __syncthreads();
    }
    const T total = cells[0];
    __syncthreads();  // every thread has read the total before the cells are used again
    return total;
}

// a . b, by the threads of one block.
__device__ inline auto block_dot(DeviceView<const double> a, DeviceView<const double> b,
                                 double (&cells)[kThreads]) -> double {
    double mine = 0.0;
    const int n = static_cast<int>(a.size());
    for (int i = static_cast<int>(threadIdx.x); i < n; i += kThreads) {
        mine += a[i] * b[i];
    }
    return tree_sum(cells, mine);
}

// sums[b] = the sum of group b of `partials`, which holds equal groups, one for each sum. Launch
// it with one block for each group.
template <typename T>
__global__ void sum_kernel(DeviceView<const T> partials, DeviceView<T> sums) {
    __shared__ T cells[kThreads];
    const std::size_t group_size = partials.size() / sums.size();
    const auto group = partials.subspan(blockIdx.x * group_size, group_size);
    T mine{};
    const int count = static_cast<int>(group_size);
    for (int i = static_cast<int>(threadIdx.x); i < count; i += kThreads) {
        mine += group[i];
    }
    const T total = tree_sum(cells, mine);
    if (threadIdx.x == 0) {
        sums[blockIdx.x] = total;
    }
}

}  // namespace nimblecas::gpu_dev

#endif  // NIMBLECAS_GPU_DEVICE_BUFFER_CUH
