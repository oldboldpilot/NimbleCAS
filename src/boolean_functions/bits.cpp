// Bitwise tricks and permutation networks.
// @author Olumuyiwa Oluwasanmi

module nimblecas.boolean_functions;

import std;
import nimblecas.core;

namespace nimblecas::boolean {

namespace {

constexpr std::array<std::uint64_t, 6> kMagic{0x5555555555555555, 0x3333333333333333, 0x0F0F0F0F0F0F0F0F,
                                              0x00FF00FF00FF00FF, 0x0000FFFF0000FFFF, 0x00000000FFFFFFFF};
constexpr std::uint64_t kHigh = 0x8080808080808080;

auto network_shift(std::size_t stage) -> int { return stage <= 5 ? 32 >> stage : 1 << (stage - 5); }

}  // namespace

auto magic_mask(std::size_t k) -> std::uint64_t {
    return k < kMagic.size() ? kMagic[k] : ~std::uint64_t{0};
}

auto ruler(std::uint64_t x) -> int {
    if (x == 0) {
        return 64;
    }
    const std::uint64_t lowest = x & (~x + 1);
    int place = 0;
    for (std::size_t k = 0; k < kMagic.size(); ++k) {
        place += (lowest & kMagic[k]) == 0 ? 1 << k : 0;
    }
    return place;
}

auto sideways_sum(std::uint64_t x) -> int {
    x -= (x >> 1) & kMagic[0];
    x = (x & kMagic[1]) + ((x >> 2) & kMagic[1]);
    x = (x + (x >> 4)) & kMagic[2];
    return static_cast<int>((x * 0x0101010101010101) >> 56);
}

auto reversed_bits(std::uint64_t x) -> std::uint64_t {
    for (std::size_t k = 0; k < kMagic.size(); ++k) {
        x = delta_swap(x, kMagic[k], 1 << k);
    }
    return x;
}

auto gathered(std::uint64_t x, std::uint64_t mask) -> std::uint64_t {
    std::uint64_t out = 0;
    for (std::uint64_t to = 1; mask != 0; mask &= mask - 1, to <<= 1) {
        out |= (x & mask & (~mask + 1)) != 0 ? to : 0;
    }
    return out;
}
auto scattered(std::uint64_t x, std::uint64_t mask) -> std::uint64_t {
    std::uint64_t out = 0;
    for (; mask != 0; mask &= mask - 1, x >>= 1) {
        out |= (x & 1) != 0 ? mask & (~mask + 1) : 0;
    }
    return out;
}

// Exchanges the two middle quarters of ever smaller blocks.
auto zipped(std::uint64_t x) -> std::uint64_t {
    x = delta_swap(x, 0x00000000FFFF0000, 16);
    x = delta_swap(x, 0x0000FF000000FF00, 8);
    x = delta_swap(x, 0x00F000F000F000F0, 4);
    x = delta_swap(x, 0x0C0C0C0C0C0C0C0C, 2);
    return delta_swap(x, 0x2222222222222222, 1);
}
auto unzipped(std::uint64_t x) -> std::uint64_t {
    x = delta_swap(x, 0x2222222222222222, 1);
    x = delta_swap(x, 0x0C0C0C0C0C0C0C0C, 2);
    x = delta_swap(x, 0x00F000F000F000F0, 4);
    x = delta_swap(x, 0x0000FF000000FF00, 8);
    return delta_swap(x, 0x00000000FFFF0000, 16);
}

auto transposed_8x8(std::uint64_t x) -> std::uint64_t {
    x = delta_swap(x, 0x00AA00AA00AA00AA, 7);
    x = delta_swap(x, 0x0000CCCC0000CCCC, 14);
    return delta_swap(x, 0x00000000F0F0F0F0, 28);
}

auto next_same_weight(std::uint64_t x) -> Result<std::uint64_t> {
    const std::uint64_t lowest = x & (~x + 1);
    const std::uint64_t carried = x + lowest;  // the lowest run of ones becomes a single one above it
    if (x == 0 || carried == 0) {
        return make_error<std::uint64_t>(MathError::domain_error);
    }
    return carried | ((x ^ carried) >> 2) / lowest;
}

auto select_one(std::uint64_t x, int r) -> std::optional<int> {
    if (r < 0 || r >= sideways_sum(x)) {
        return std::nullopt;
    }
    int place = 0;
    for (int half = 32; half > 0; half /= 2) {
        const int below = sideways_sum((x >> place) & ((std::uint64_t{1} << half) - 1));
        if (r >= below) {
            r -= below;
            place += half;
        }
    }
    return place;
}

auto zero_bytes(std::uint64_t x) -> std::uint64_t {
    return kHigh & ~(x | ((x & ~kHigh) + ~kHigh));  // no carry leaves a byte
}
auto less_bytes(std::uint64_t x, std::uint64_t y) -> std::uint64_t {
    // The high bit of z is set where the low seven bits of x are not less than those of y.
    const std::uint64_t z = (x | kHigh) - (y & ~kHigh);
    return kHigh & ((~x & y) | (~(x ^ y) & ~z));
}

auto PermutationNetwork::make(std::span<const std::size_t> source) -> Result<PermutationNetwork> {
    if (source.size() != 64) {
        return make_error<PermutationNetwork>(MathError::domain_error);
    }
    std::array<std::size_t, 64> target{};  // where the bit at a place has to go
    target.fill(64);
    for (std::size_t i = 0; i < 64; ++i) {
        if (source[i] >= 64 || target.at(source[i]) != 64) {
            return make_error<PermutationNetwork>(MathError::domain_error);
        }
        target.at(source[i]) = i;
    }
    PermutationNetwork network;
    for (std::size_t stage = 0; stage < 5; ++stage) {
        // Places that differ by the shift are partners. A first swap puts one of each two partners
        // in the lower half and the other in the upper one, a last swap does the same for their
        // targets, and what is between permutes each half. So going from a bit to the partner of
        // its target and on to the partner of its place must change the half at every step.
        const std::size_t shift = std::size_t{32} >> stage;
        std::array<std::size_t, 64> from{};
        for (std::size_t i = 0; i < 64; ++i) {
            from.at(target.at(i)) = i;
        }
        std::array<std::optional<bool>, 64> upper{};
        std::array<std::size_t, 64> inner{};
        for (std::size_t start = 0; start < 64; ++start) {
            for (std::size_t at = start; !upper.at(at);) {
                upper.at(at) = false;
                const std::size_t other = from.at(target.at(at) ^ shift);
                upper.at(other) = true;
                at = other ^ shift;
            }
        }
        const auto place = [&](std::size_t i, bool up) { return up ? i | shift : i & ~shift; };
        for (std::size_t i = 0; i < 64; ++i) {
            const bool up = upper.at(i).value_or(false);
            if ((i & shift) == 0 && up) {
                network.masks_.at(stage) |= std::uint64_t{1} << i;
            }
            if ((target.at(i) & shift) == 0 && up) {
                network.masks_.at(10 - stage) |= std::uint64_t{1} << target.at(i);
            }
            inner.at(place(i, up)) = place(target.at(i), up);
        }
        target = inner;
    }
    for (std::size_t i = 0; i < 64; i += 2) {
        network.masks_.at(5) |= target.at(i) != i ? std::uint64_t{1} << i : 0;
    }
    return network;
}

auto PermutationNetwork::permuted(std::uint64_t x) const -> std::uint64_t {
    for (std::size_t stage = 0; stage < masks_.size(); ++stage) {
        x = delta_swap(x, masks_[stage], network_shift(stage));
    }
    return x;
}
auto PermutationNetwork::inverse(std::uint64_t x) const -> std::uint64_t {
    for (std::size_t stage = masks_.size(); stage-- > 0;) {
        x = delta_swap(x, masks_[stage], network_shift(stage));
    }
    return x;
}

}  // namespace nimblecas::boolean
