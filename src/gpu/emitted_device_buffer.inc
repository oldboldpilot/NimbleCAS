// The device memory of the CUDA files that logic_compile, sat_compile and csp_compile emit: one
// string literal, included as the initializer of a constant. Each emitted file carries a copy, so
// that it stands alone; the guard lets one program include several of them.
// @author Olumuyiwa Oluwasanmi
R"cuda(#ifndef NC_DEVICE_BUFFER
#define NC_DEVICE_BUFFER
#include <cstddef>
#include <cuda/std/span>
#include <memory>

template <class T>
using nc_span = cuda::std::span<T>;

// What a host launcher reports. `failed` is a CUDA call that failed, so the search did not run to
// its end and nothing is known; it is never `exhausted`.
enum class nc_outcome { found, exhausted, failed };

// Waits for the kernels launched before it. A launch that was refused shows only in
// cudaGetLastError, a kernel that crashed only after the wait, so both are asked.
[[nodiscard]] inline auto nc_kernels_ran() -> bool {
    return cudaGetLastError() == cudaSuccess && cudaDeviceSynchronize() == cudaSuccess;
}

struct nc_free_device {
    template <class Owned>
    auto operator()(Owned owned) const -> void { cudaFree(owned); }
};

// `count` elements of device memory, not initialized, freed on every path. Kernels take view().
// The buffer converts to false when the allocation failed.
template <class T>
class nc_device_buffer {
public:
    explicit nc_device_buffer(std::size_t count) {
        auto address = owned_.release();
        if (cudaMalloc(&address, count * sizeof(T)) == cudaSuccess) {
            owned_.reset(address);
            size_ = count;
        }
    }
    explicit operator bool() const { return static_cast<bool>(owned_); }
    [[nodiscard]] auto view() const -> nc_span<T> { return {owned_.get(), size_}; }
    // Both are false when the sizes differ or the copy failed.
    [[nodiscard]] auto upload(nc_span<const T> host) const -> bool {
        return host.size() == size_ && cudaMemcpy(view().data(), host.data(), host.size_bytes(),
                                                  cudaMemcpyHostToDevice) == cudaSuccess;
    }
    [[nodiscard]] auto download(nc_span<T> host) const -> bool {
        return host.size() == size_ && cudaMemcpy(host.data(), view().data(), host.size_bytes(),
                                                  cudaMemcpyDeviceToHost) == cudaSuccess;
    }

private:
    std::unique_ptr<T[], nc_free_device> owned_;
    std::size_t size_ = 0;
};
#endif  // NC_DEVICE_BUFFER

)cuda"
