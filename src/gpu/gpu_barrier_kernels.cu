// CUDA Monte Carlo pricing of options with one barrier.
// @author Olumuyiwa Oluwasanmi

#include "gpu_monte_carlo.cuh"

namespace {

using namespace nimblecas::gpu_dev;

struct BarrierPath {
    int steps;
    double barrier;
    bool knock_in;
    __device__ auto operator()(const PathOption& o, std::uint64_t key, std::uint64_t p) const
        -> double {
        const bool below_spot = barrier < o.spot;
        double s = o.spot;
        bool hit = barrier == o.spot;  // touched before the first step
        const std::uint64_t first = p * static_cast<std::uint64_t>(steps);
        for (int t = 0; t < steps; ++t) {
            const double z = normal_draw(key, first + static_cast<std::uint64_t>(t));
            s *= exp(o.drift + o.vol_sqrt_dt * z);
            if (below_spot ? s <= barrier : s >= barrier) {
                hit = true;
            }
        }
        return hit == knock_in ? exercise_value(o.is_call, o.strike, s) * o.discount : 0.0;
    }
};

}  // namespace

namespace nimblecas::gpu_bridge {

auto mc_barrier_batch(HostView<const BsOption> options, double barrier, bool knock_in, int steps,
                      std::uint64_t paths, std::uint64_t seed, HostView<McEstimate> estimates)
    -> int {
    if (barrier <= 0.0 && !options.empty()) {
        return static_cast<int>(cudaErrorInvalidValue);
    }
    return price_by_paths(BarrierPath{steps, barrier, knock_in}, options, steps, paths, seed,
                          estimates);
}

}  // namespace nimblecas::gpu_bridge
