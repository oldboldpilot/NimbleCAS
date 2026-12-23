// The counter-based random stream of nimblecas.rng for device code (CUDA and HIP).
// @author Olumuyiwa Oluwasanmi
#ifndef NIMBLECAS_GPU_RANDOM_CUH
#define NIMBLECAS_GPU_RANDOM_CUH

#include <cstdint>

namespace nimblecas::gpu_dev {

__host__ __device__ inline auto splitmix64(std::uint64_t x) -> std::uint64_t {
    x += 0x9E3779B97F4A7C15ULL;
    std::uint64_t z = x;
    z = (z ^ (z >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27U)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31U);
}

__device__ inline auto rotate_left(std::uint64_t v, unsigned r) -> std::uint64_t {
    return (v << r) | (v >> (64U - r));
}

// Threefry-2x64-20, folded to one word: the same bits as nimblecas::counter_u64(key, counter).
__device__ inline auto counter_u64(std::uint64_t key, std::uint64_t counter) -> std::uint64_t {
    constexpr std::uint64_t parity = 0x1BD11BDAA9FC1A22ULL;
    const std::uint64_t k1 = splitmix64(key);
    const std::uint64_t schedule[3] = {key, k1, parity ^ key ^ k1};
    const unsigned rotation[8] = {16U, 42U, 12U, 31U, 16U, 32U, 24U, 21U};
    std::uint64_t x0 = counter + key;
    std::uint64_t x1 = k1;
    for (unsigned r = 0; r < 20U; ++r) {
        const unsigned round = r % 8U;
        x0 += x1;
        x1 = rotate_left(x1, rotation[round]);
        x1 ^= x0;
        if (r % 4U == 3U) {
            const unsigned s = r / 4U + 1U;
            const unsigned first = s % 3U;
            const unsigned second = (s + 1U) % 3U;
            x0 += schedule[first];
            x1 += schedule[second] + s;
        }
    }
    return x0 ^ x1;
}

// The top 53 bits as a multiple of 2^-53 in [0, 1).
__device__ inline auto uniform_unit(std::uint64_t bits) -> double {
    return static_cast<double>(bits >> 11U) * (1.0 / 9007199254740992.0);
}

}  // namespace nimblecas::gpu_dev

#endif  // NIMBLECAS_GPU_RANDOM_CUH
