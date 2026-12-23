// CUDA Monte Carlo pricing of arithmetic-average Asian options.
// @author Olumuyiwa Oluwasanmi

#include "gpu_monte_carlo.cuh"

namespace {

using namespace nimblecas::gpu_dev;

struct AsianPath {
    int steps;
    __device__ auto operator()(const PathOption& o, std::uint64_t key, std::uint64_t p) const
        -> double {
        double s = o.spot;
        double total = 0.0;
        const std::uint64_t first = p * static_cast<std::uint64_t>(steps);
        for (int t = 0; t < steps; ++t) {
            const double z = normal_draw(key, first + static_cast<std::uint64_t>(t));
            s *= exp(o.drift + o.vol_sqrt_dt * z);
            total += s;
        }
        return exercise_value(o.is_call, o.strike, total / static_cast<double>(steps)) *
               o.discount;
    }
};

}  // namespace

namespace nimblecas::gpu_bridge {

auto mc_asian_batch(HostView<const BsOption> options, int steps, std::uint64_t paths,
                    std::uint64_t seed, HostView<McEstimate> estimates) -> int {
    return price_by_paths(AsianPath{steps}, options, steps, paths, seed, estimates);
}

}  // namespace nimblecas::gpu_bridge
