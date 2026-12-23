// CUDA kernels for payoff and P&L grids of option strategies and futures.
// @author Olumuyiwa Oluwasanmi

#include "gpu_device_buffer.cuh"

namespace {

using namespace nimblecas::gpu_bridge;
using namespace nimblecas::gpu_dev;

// The _rn operations are never contracted, so each point has the rounding of the CPU reference.
__global__ void strategy_grid_kernel(DeviceView<const SweepLeg> legs,
                                     DeviceView<const double> prices, bool net_of_premium,
                                     DeviceView<double> out) {
    const auto points = static_cast<long long>(prices.size());
    for (long long j = first_item(); j < points; j += item_stride()) {
        const double s = prices[j];
        double payoff = 0.0;
        double cost = 0.0;
        for (const SweepLeg l : legs) {
            double tv = s;
            if (l.right == 0) {
                tv = fmax(__dsub_rn(s, l.strike), 0.0);
            } else if (l.right == 1) {
                tv = fmax(__dsub_rn(l.strike, s), 0.0);
            }
            payoff = __dadd_rn(payoff, __dmul_rn(l.quantity, tv));
            cost = __dadd_rn(cost, __dmul_rn(l.quantity, l.premium));
        }
        out[j] = net_of_premium ? __dsub_rn(payoff, cost) : payoff;
    }
}

__global__ void futures_grid_kernel(DeviceView<const FuturesSweepLeg> legs,
                                    DeviceView<const double> prices, DeviceView<double> out) {
    const auto points = static_cast<long long>(prices.size());
    for (long long j = first_item(); j < points; j += item_stride()) {
        const double s = prices[j];
        double total = 0.0;
        for (const FuturesSweepLeg l : legs) {
            total = __dadd_rn(total, __dmul_rn(l.scaled_quantity, __dsub_rn(s, l.entry_price)));
        }
        out[j] = total;
    }
}

}  // namespace

namespace nimblecas::gpu_bridge {

auto strategy_grid(HostView<const SweepLeg> legs, HostView<const double> prices,
                   bool net_of_premium, HostView<double> out) -> int {
    if (prices.empty()) {
        return 0;
    }
    DeviceRun run;
    const auto dev_legs = run.upload(legs);
    const auto dev_prices = run.upload(prices);
    const auto dev_out = run.allocate<double>(out.size());
    run.launch([&] {
        strategy_grid_kernel<<<choose_blocks(prices.size()), kThreads>>>(
            dev_legs.view(), dev_prices.view(), net_of_premium, dev_out.view());
    });
    run.synchronize();
    run.download(dev_out, out);
    return run.status();
}

auto futures_grid(HostView<const FuturesSweepLeg> legs, HostView<const double> prices,
                  HostView<double> out) -> int {
    if (prices.empty()) {
        return 0;
    }
    DeviceRun run;
    const auto dev_legs = run.upload(legs);
    const auto dev_prices = run.upload(prices);
    const auto dev_out = run.allocate<double>(out.size());
    run.launch([&] {
        futures_grid_kernel<<<choose_blocks(prices.size()), kThreads>>>(
            dev_legs.view(), dev_prices.view(), dev_out.view());
    });
    run.synchronize();
    run.download(dev_out, out);
    return run.status();
}

}  // namespace nimblecas::gpu_bridge
