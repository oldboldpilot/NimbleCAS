// ROCm / HIP backend for nimblecas.special and nimblecas.sde (compiled by hipcc).
// @author Olumuyiwa Oluwasanmi
#include <hip/hip_runtime.h>

#include <memory>
#include <span>

#include "gpu_bridge.h"
#include "gpu_special_sde_device.cuh"

namespace {

using namespace nimblecas::gpu_bridge;
using namespace nimblecas::gpu_dev;

constexpr int kBlockSize = 256;

struct FreeDevice {
    auto operator()(auto owned) const -> void { hipFree(owned); }
};

// Device memory, freed on every path. The elements are not initialized.
template <typename T>
class HipBuffer {
public:
    explicit HipBuffer(std::size_t count) {
        auto address = owned_.release();
        status_ = hipMalloc(&address, count * sizeof(T));
        if (status_ == hipSuccess) {
            owned_.reset(address);
            size_ = count;
        }
    }
    [[nodiscard]] auto status() const -> hipError_t { return status_; }
    [[nodiscard]] auto view() const -> std::span<T> { return {owned_.get(), size_}; }

private:
    std::unique_ptr<T[], FreeDevice> owned_;
    std::size_t size_ = 0;
    hipError_t status_ = hipSuccess;
};

template <typename From, typename To>
auto copy_bytes(From from, To to, hipMemcpyKind kind) -> hipError_t {
    return hipMemcpy(to.data(), from.data(), from.size_bytes(), kind);
}

template <typename Function>
__global__ void special_hip_kernel(Function function, std::span<const double> x,
                                   std::span<double> values, std::span<int> status) {
    const std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < x.size()) {
        values[i] = function(x[i], status[i]);
    }
}

__global__ void sde_hip_kernel(SdeProblem problem, std::span<double> terminals) {
    const std::size_t i = static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < terminals.size()) {
        terminals[i] = sde_terminal(problem, i);
    }
}

auto finish_kernel() -> hipError_t {
    const hipError_t launched = hipGetLastError();
    return launched == hipSuccess ? hipDeviceSynchronize() : launched;
}

template <typename Function>
auto evaluate(Function function, HostView<const double> x, HostView<double> values,
              HostView<int> status) -> int {
    if (x.empty()) {
        return 0;
    }
    const HipBuffer<double> dev_x{x.size()};
    const HipBuffer<double> dev_values{x.size()};
    const HipBuffer<int> dev_status{x.size()};
    for (const hipError_t error : {dev_x.status(), dev_values.status(), dev_status.status()}) {
        if (error != hipSuccess) {
            return static_cast<int>(error);
        }
    }
    hipError_t error = copy_bytes(x, dev_x.view(), hipMemcpyHostToDevice);
    if (error == hipSuccess) {
        const auto blocks = static_cast<unsigned int>((x.size() + kBlockSize - 1) / kBlockSize);
        hipLaunchKernelGGL(special_hip_kernel<Function>, dim3(blocks), dim3(kBlockSize), 0, 0,
                           function, std::span<const double>{dev_x.view()}, dev_values.view(),
                           dev_status.view());
        error = finish_kernel();
    }
    if (error == hipSuccess) {
        error = copy_bytes(dev_values.view(), values, hipMemcpyDeviceToHost);
    }
    if (error == hipSuccess) {
        error = copy_bytes(dev_status.view(), status, hipMemcpyDeviceToHost);
    }
    return static_cast<int>(error);
}

}  // namespace

namespace nimblecas::gpu_bridge {

auto device_count() -> int {
    int count = 0;
    return hipGetDeviceCount(&count) == hipSuccess ? count : 0;
}

auto lambert_w0_batch(HostView<const double> x, HostView<double> values, HostView<int> status)
    -> int {
    return evaluate(LambertW0{}, x, values, status);
}
auto dawson_batch(HostView<const double> x, HostView<double> values, HostView<int> status)
    -> int {
    return evaluate(Dawson{}, x, values, status);
}
auto erfi_batch(HostView<const double> x, HostView<double> values, HostView<int> status) -> int {
    return evaluate(Erfi{}, x, values, status);
}
auto dilog_batch(HostView<const double> x, HostView<double> values, HostView<int> status) -> int {
    return evaluate(Dilog{}, x, values, status);
}

auto sde_terminal_batch(const SdeProblem& problem, HostView<double> terminals) -> int {
    if (terminals.empty()) {
        return 0;
    }
    const HipBuffer<double> dev_terminals{terminals.size()};
    if (dev_terminals.status() != hipSuccess) {
        return static_cast<int>(dev_terminals.status());
    }
    const auto blocks =
        static_cast<unsigned int>((terminals.size() + kBlockSize - 1) / kBlockSize);
    hipLaunchKernelGGL(sde_hip_kernel, dim3(blocks), dim3(kBlockSize), 0, 0, problem,
                       dev_terminals.view());
    hipError_t error = finish_kernel();
    if (error == hipSuccess) {
        error = copy_bytes(dev_terminals.view(), terminals, hipMemcpyDeviceToHost);
    }
    return static_cast<int>(error);
}

}  // namespace nimblecas::gpu_bridge
