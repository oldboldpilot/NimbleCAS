// CUDA kernels for nimblecas.special and nimblecas.sde.
// @author Olumuyiwa Oluwasanmi

#include "gpu_device_buffer.cuh"
#include "gpu_special_sde_device.cuh"

namespace {

using namespace nimblecas::gpu_bridge;
using namespace nimblecas::gpu_dev;

template <typename Function>
__global__ void special_kernel(Function function, DeviceView<const double> x,
                               DeviceView<double> values, DeviceView<int> status) {
    const auto count = static_cast<long long>(x.size());
    for (long long i = first_item(); i < count; i += item_stride()) {
        values[i] = function(x[i], status[i]);
    }
}

__global__ void sde_kernel(SdeProblem p, DeviceView<double> terminals) {
    const auto paths = static_cast<long long>(terminals.size());
    for (long long i = first_item(); i < paths; i += item_stride()) {
        terminals[i] = sde_terminal(p, static_cast<std::uint64_t>(i));
    }
}

template <typename Function>
auto evaluate(Function function, HostView<const double> x, HostView<double> values,
              HostView<int> status) -> int {
    if (x.empty()) {
        return 0;
    }
    DeviceRun run;
    const auto dev_x = run.upload(x);
    const auto dev_values = run.allocate<double>(x.size());
    const auto dev_status = run.allocate<int>(x.size());
    run.launch([&] {
        special_kernel<<<choose_blocks(x.size()), kThreads>>>(
            function, DeviceView<const double>{dev_x.view()}, dev_values.view(),
            dev_status.view());
    });
    run.synchronize();
    run.download(dev_values, values);
    run.download(dev_status, status);
    return run.status();
}

}  // namespace

namespace nimblecas::gpu_bridge {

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
    DeviceRun run;
    const auto dev_terminals = run.allocate<double>(terminals.size());
    run.launch([&] {
        sde_kernel<<<choose_blocks(terminals.size()), kThreads>>>(problem, dev_terminals.view());
    });
    run.synchronize();
    run.download(dev_terminals, terminals);
    return run.status();
}

}  // namespace nimblecas::gpu_bridge
