// NimbleCAS Binary Fuse & XOR Filters (ROADMAP §9).
// @author Olumuyiwa Oluwasanmi
//
// Fast O(1) negative-rejection membership filters with zero false negatives and
// ~1.125x-1.25x space overhead (Graf & Lemire, 2022), backing predefined function
// lookup and structural-fingerprint identity recall.
//
// HONESTY: A Binary Fuse filter is a probabilistic membership structure with
// ZERO false negatives (every inserted key always returns true) and a bounded
// false-positive rate (~2^-8 for BinaryFuse8, ~2^-16 for BinaryFuse16). Callers
// must confirm positive hits against the exact backing table.

export module nimblecas.filter;

import std;
import nimblecas.core;

export namespace nimblecas {

// 64-bit SplitMix mixing function (bijective on uint64_t).
[[nodiscard]] constexpr auto filter_mix64(std::uint64_t x) noexcept -> std::uint64_t {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Stable 64-bit FNV-1a + SplitMix64 hash for function/symbol names.
[[nodiscard]] constexpr auto hash_string_64(std::string_view sv) noexcept -> std::uint64_t {
    std::uint64_t h = 14695981039346656037ULL;
    for (unsigned char c : sv) {
        h ^= static_cast<std::uint64_t>(c);
        h *= 1099511628211ULL;
    }
    return filter_mix64(h);
}

template <typename FingerprintT>
class BinaryFuseFilter {
public:
    BinaryFuseFilter() = default;

    [[nodiscard]] static auto build(std::span<const std::uint64_t> keys)
        -> Result<BinaryFuseFilter<FingerprintT>>;

    [[nodiscard]] static auto build_strings(std::span<const std::string_view> names)
        -> Result<BinaryFuseFilter<FingerprintT>>;

    [[nodiscard]] auto contains(std::uint64_t key) const noexcept -> bool;

    [[nodiscard]] auto contains_string(std::string_view name) const noexcept -> bool {
        return contains(hash_string_64(name));
    }

    [[nodiscard]] auto size() const noexcept -> std::size_t { return key_count_; }
    [[nodiscard]] auto table_size() const noexcept -> std::size_t { return fingerprints_.size(); }
    [[nodiscard]] auto bit_width() const noexcept -> std::size_t {
        return sizeof(FingerprintT) * 8;
    }

private:
    struct SlotTriple {
        std::uint32_t h0;
        std::uint32_t h1;
        std::uint32_t h2;
    };

    [[nodiscard]] auto slots_for(std::uint64_t hash) const noexcept -> SlotTriple {
        const std::uint64_t hi =
            static_cast<std::uint64_t>((static_cast<unsigned __int128>(hash) *
                                        segment_count_length_) >> 64);
        const std::uint32_t seg = static_cast<std::uint32_t>(hi >> segment_length_bits_);
        const std::uint32_t mask = segment_length_ - 1U;
        const std::uint32_t h0 = static_cast<std::uint32_t>(hi);
        const std::uint32_t h1 = (seg + 1U) * segment_length_ +
                                 (static_cast<std::uint32_t>(hash >> 20) & mask);
        const std::uint32_t h2 = (seg + 2U) * segment_length_ +
                                 (static_cast<std::uint32_t>(hash >> 40) & mask);
        return SlotTriple{h0, h1, h2};
    }

    [[nodiscard]] static auto fingerprint(std::uint64_t hash) noexcept -> FingerprintT {
        const std::uint64_t mixed = filter_mix64(hash ^ 0xa0761d6478bd642fULL);
        return static_cast<FingerprintT>(mixed);
    }

    std::size_t key_count_{0};
    std::uint64_t seed_{0};
    std::uint32_t segment_length_{0};
    std::uint32_t segment_length_bits_{0};
    std::uint32_t segment_count_{0};
    std::uint32_t segment_count_length_{0};
    std::vector<FingerprintT> fingerprints_;
};

using BinaryFuse8 = BinaryFuseFilter<std::uint8_t>;
using BinaryFuse16 = BinaryFuseFilter<std::uint16_t>;

template <typename FingerprintT>
auto BinaryFuseFilter<FingerprintT>::contains(std::uint64_t key) const noexcept -> bool {
    if (key_count_ == 0 || fingerprints_.empty()) {
        return false;
    }
    const std::uint64_t h = filter_mix64(key ^ seed_);
    const auto [h0, h1, h2] = slots_for(h);
    const FingerprintT f = fingerprint(h);
    const FingerprintT xored = static_cast<FingerprintT>(
        fingerprints_[h0] ^ fingerprints_[h1] ^ fingerprints_[h2]);
    return xored == f;
}

template <typename FingerprintT>
auto BinaryFuseFilter<FingerprintT>::build(std::span<const std::uint64_t> keys)
    -> Result<BinaryFuseFilter<FingerprintT>> {
    std::vector<std::uint64_t> uniq(keys.begin(), keys.end());
    std::ranges::sort(uniq);
    const auto [first, last] = std::ranges::unique(uniq);
    uniq.erase(first, last);

    BinaryFuseFilter<FingerprintT> out;
    out.key_count_ = uniq.size();
    if (uniq.empty()) {
        return out;
    }

    const std::size_t n = uniq.size();
    std::uint32_t seg_bits = 4;
    if (n >= 16) {
        const double ln_n = std::log(static_cast<double>(n));
        const double arity_log = ln_n / std::log(3.33);
        const auto est = static_cast<std::uint32_t>(std::max(4.0, std::floor(arity_log + 2.25)));
        seg_bits = std::min<std::uint32_t>(est, 18U);
    }
    out.segment_length_bits_ = seg_bits;
    out.segment_length_ = 1U << seg_bits;

    const double size_factor =
        (n < 64) ? 2.0 : std::max(1.125, 0.875 + 0.25 * std::log(1000000.0) / std::log(static_cast<double>(n)));
    const auto capacity = static_cast<std::uint32_t>(std::ceil(static_cast<double>(n) * size_factor));
    std::uint32_t seg_count =
        (capacity + out.segment_length_ - 1U) / out.segment_length_;
    if (seg_count < 3U) seg_count = 3U;
    out.segment_count_ = seg_count - 2U;
    out.segment_count_length_ = out.segment_count_ * out.segment_length_;
    const std::uint32_t array_len = (out.segment_count_ + 2U) * out.segment_length_;

    std::vector<std::uint64_t> xor2(array_len, 0ULL);
    std::vector<std::uint32_t> count(array_len, 0U);
    std::vector<std::uint32_t> alone(array_len, 0U);
    std::vector<std::uint64_t> reverse_order(n, 0ULL);
    std::vector<std::uint8_t> reverse_h(n, 0U);

    for (std::uint64_t attempt = 0; attempt < 64; ++attempt) {
        out.seed_ = filter_mix64(0x517cc1b727220a95ULL + attempt);
        std::ranges::fill(xor2, 0ULL);
        std::ranges::fill(count, 0U);

        for (const std::uint64_t k : uniq) {
            const std::uint64_t h = filter_mix64(k ^ out.seed_);
            const auto [h0, h1, h2] = out.slots_for(h);
            xor2[h0] ^= h;
            xor2[h1] ^= h;
            xor2[h2] ^= h;
            ++count[h0];
            ++count[h1];
            ++count[h2];
        }

        std::uint32_t q_size = 0;
        for (std::uint32_t i = 0; i < array_len; ++i) {
            if (count[i] == 1U) {
                alone[q_size++] = i;
            }
        }

        std::size_t stack_size = 0;
        while (q_size > 0) {
            const std::uint32_t idx = alone[--q_size];
            if (count[idx] != 1U) continue;
            const std::uint64_t h = xor2[idx];
            const auto [h0, h1, h2] = out.slots_for(h);

            std::uint8_t found = 0;
            if (h1 == idx) found = 1;
            else if (h2 == idx) found = 2;

            reverse_order[stack_size] = h;
            reverse_h[stack_size] = found;
            ++stack_size;

            xor2[h0] ^= h;
            xor2[h1] ^= h;
            xor2[h2] ^= h;
            if (--count[h0] == 1U) alone[q_size++] = h0;
            if (--count[h1] == 1U) alone[q_size++] = h1;
            if (--count[h2] == 1U) alone[q_size++] = h2;
        }

        if (stack_size == n) {
            out.fingerprints_.assign(array_len, FingerprintT{0});
            for (std::size_t i = stack_size; i-- > 0;) {
                const std::uint64_t h = reverse_order[i];
                const auto [h0, h1, h2] = out.slots_for(h);
                const FingerprintT f = fingerprint(h);
                switch (reverse_h[i]) {
                case 0:
                    out.fingerprints_[h0] = static_cast<FingerprintT>(
                        f ^ out.fingerprints_[h1] ^ out.fingerprints_[h2]);
                    break;
                case 1:
                    out.fingerprints_[h1] = static_cast<FingerprintT>(
                        f ^ out.fingerprints_[h0] ^ out.fingerprints_[h2]);
                    break;
                default:
                    out.fingerprints_[h2] = static_cast<FingerprintT>(
                        f ^ out.fingerprints_[h0] ^ out.fingerprints_[h1]);
                    break;
                }
            }
            return out;
        }
    }

    return make_error<BinaryFuseFilter<FingerprintT>>(MathError::domain_error);
}

template <typename FingerprintT>
auto BinaryFuseFilter<FingerprintT>::build_strings(std::span<const std::string_view> names)
    -> Result<BinaryFuseFilter<FingerprintT>> {
    std::vector<std::uint64_t> hashes;
    hashes.reserve(names.size());
    for (const auto sv : names) {
        hashes.push_back(hash_string_64(sv));
    }
    return build(hashes);
}

// Prebuilt BinaryFuse16 covering NimbleCAS's predefined mathematical functions
// for O(1) negative rejection during parsing and symbolic lookup (ROADMAP §9).
[[nodiscard]] auto predefined_function_filter() -> const BinaryFuse16& {
    static const BinaryFuse16 filter = [] {
        static constexpr std::array<std::string_view, 52> kFuncs = {
            "sin", "cos", "tan", "cot", "sec", "csc",
            "asin", "acos", "atan", "acot", "asec", "acsc", "atan2",
            "sinh", "cosh", "tanh", "coth", "sech", "csch",
            "asinh", "acosh", "atanh", "acoth", "asech", "acsch",
            "exp", "ln", "log", "log10", "log2", "sqrt", "abs", "sign",
            "erf", "erfc", "erfi", "dawson", "fresnelC", "fresnelS",
            "gamma", "lgamma", "digamma", "polygamma", "lambertW", "wrightOmega",
            "Ei", "E1", "li", "Si", "Ci", "airyAi", "airyBi"
        };
        auto built = BinaryFuse16::build_strings(kFuncs);
        return built.value_or(BinaryFuse16{});
    }();
    return filter;
}

}  // namespace nimblecas
