// Membership filters: small tables that say "certainly not in the set" or "probably in it".
// @author Olumuyiwa Oluwasanmi
//
// A key that is in the set is always found. A key that is not is found with a small probability, so a
// caller asks the exact table when the filter says yes. A filter saves time only where most of the
// answers are no and the exact table is slow or far away: docs/reference/filter.md has measurements.
//
//   XorFilter<F>         a fixed set, 1.23 fingerprints a key: T. M. Graf and D. Lemire, Xor Filters:
//                        Faster and Smaller Than Bloom and Cuckoo Filters, ACM JEA 25 (2020)
//   BinaryFuseFilter<F>  a fixed set, 1.13 fingerprints a key for a large one: T. M. Graf and D. Lemire,
//                        Binary Fuse Filters: Fast and Smaller Than Xor Filters, ACM JEA 27 (2022)
//   CuckooFilter         keys come and go: B. Fan, D. G. Andersen, M. Kaminsky and M. Mitzenmacher,
//                        Cuckoo Filter: Practically Better Than Bloom, CoNEXT 2014
//
// Keys are 64-bit numbers; hash_string_64 makes one from a text. Two texts with the same number are one
// key, which happens with probability 2^-64 for a pair. The hash functions are fixed, so somebody who
// chooses the keys can make a filter useless, but never wrong.

export module nimblecas.filter;

import std;
import nimblecas.core;
import nimblecas.rng;

export namespace nimblecas {

// FNV-1a, then splitmix64: the same number on every platform.
[[nodiscard]] constexpr auto hash_string_64(std::string_view sv) noexcept -> std::uint64_t {
    std::uint64_t h = 14695981039346656037ULL;
    for (const char c : sv) {
        h = (h ^ static_cast<unsigned char>(c)) * 1099511628211ULL;
    }
    return splitmix64(h);
}

// The largest number of keys of a filter.
inline constexpr std::size_t kMaxFilterKeys = std::size_t{1} << 28U;

// Where the three fingerprints of a hash value stand: one in each third of the table.
class XorSlots {
public:
    XorSlots() = default;
    // Room for 1.23 n + 32 fingerprints.
    explicit XorSlots(std::size_t keys) : third_(static_cast<std::uint32_t>((123 * keys / 100 + 32) / 3 + 1)) {}

    [[nodiscard]] constexpr auto table_size() const noexcept -> std::size_t { return 3 * std::size_t{third_}; }
    [[nodiscard]] constexpr auto places(std::uint64_t hash) const noexcept -> std::array<std::uint32_t, 3> {
        const auto in_third = [this](std::uint64_t bits) {
            return static_cast<std::uint32_t>(((bits & 0xFFFFFFFFU) * third_) >> 32U);
        };
        return {in_third(hash), third_ + in_third(std::rotl(hash, 21)), 2 * third_ + in_third(std::rotl(hash, 42))};
    }

private:
    std::uint32_t third_{1};
};

// One in each of three consecutive segments of the table; the length of a segment is a power of two.
class FuseSlots {
public:
    FuseSlots() = default;
    // The sizes of table 1 of the article.
    explicit FuseSlots(std::size_t keys);

    [[nodiscard]] constexpr auto table_size() const noexcept -> std::size_t { return std::size_t{starts_} + 2 * std::size_t{length_}; }
    [[nodiscard]] constexpr auto places(std::uint64_t hash) const noexcept -> std::array<std::uint32_t, 3> {
        const auto first = static_cast<std::uint32_t>((static_cast<unsigned __int128>(hash) * starts_) >> 64U);
        const std::uint32_t inside = length_ - 1;
        // The high bits choose the first place, two groups of 18 low ones move the others within their segments.
        return {first, (first + length_) ^ (static_cast<std::uint32_t>(hash >> 18U) & inside),
                (first + 2 * length_) ^ (static_cast<std::uint32_t>(hash) & inside)};
    }

private:
    std::uint32_t length_{4};  // of a segment, at most 2^18
    std::uint32_t starts_{4};  // the length of all segments that can be the first of three
};

// The filter for a fixed set of keys: the exclusive or of three fingerprints of the table is the
// fingerprint of a key. A foreign key is taken for one with probability 2^-bit_width().
template <class Fingerprint, class Slots>
class ThreeWiseFilter {
public:
    ThreeWiseFilter() = default;

    // Repeated keys count once. not_implemented above kMaxFilterKeys. For an empty set every answer is no.
    [[nodiscard]] static auto build(std::span<const std::uint64_t> keys) -> Result<ThreeWiseFilter>;
    // The same for the hash_string_64 of texts.
    [[nodiscard]] static auto build_strings(std::span<const std::string_view> names) -> Result<ThreeWiseFilter>;

    [[nodiscard]] constexpr auto contains(std::uint64_t key) const noexcept -> bool {
        if (fingerprints_.empty()) {
            return false;
        }
        const std::uint64_t hash = splitmix64(key ^ seed_);
        const auto [a, b, c] = slots_.places(hash);
        return static_cast<Fingerprint>(fingerprints_[a] ^ fingerprints_[b] ^ fingerprints_[c]) == fingerprint(hash);
    }
    [[nodiscard]] constexpr auto contains_string(std::string_view name) const noexcept -> bool { return contains(hash_string_64(name)); }

    // The number of different keys, of fingerprints in the table, and of bits of a fingerprint.
    [[nodiscard]] constexpr auto size() const noexcept -> std::size_t { return key_count_; }
    [[nodiscard]] constexpr auto table_size() const noexcept -> std::size_t { return fingerprints_.size(); }
    [[nodiscard]] constexpr auto bit_width() const noexcept -> std::size_t { return std::numeric_limits<Fingerprint>::digits; }

private:
    [[nodiscard]] static constexpr auto fingerprint(std::uint64_t hash) noexcept -> Fingerprint {
        return static_cast<Fingerprint>(hash ^ (hash >> 32U));
    }

    Slots slots_;
    std::uint64_t seed_{0};
    std::size_t key_count_{0};
    std::vector<Fingerprint> fingerprints_;
};

template <class Fingerprint>
using XorFilter = ThreeWiseFilter<Fingerprint, XorSlots>;
using XorFilter8 = XorFilter<std::uint8_t>;
using XorFilter16 = XorFilter<std::uint16_t>;

template <class Fingerprint>
using BinaryFuseFilter = ThreeWiseFilter<Fingerprint, FuseSlots>;
using BinaryFuse8 = BinaryFuseFilter<std::uint8_t>;
using BinaryFuse16 = BinaryFuseFilter<std::uint16_t>;

// A filter to which keys are added and from which they are taken away: 16-bit fingerprints in buckets of
// four, each key in one of two buckets. A foreign key is taken for one with probability 2^-13 at most.
class CuckooFilter {
public:
    // Room for `capacity` different keys. not_implemented above kMaxFilterKeys.
    [[nodiscard]] static auto make(std::size_t capacity) -> Result<CuckooFilter>;

    // Adds a key. A key that is added twice is there twice, and has to be erased twice. False when there is
    // no room: the filter is as it was. That happens near slot_count() keys, and at the latest when a key is
    // added for the ninth time.
    [[nodiscard]] auto insert(std::uint64_t key) -> bool;
    // Takes a key away, once; false when it is not there. Only for a key that was added: for another one,
    // which looks the same with the probability above, a key of the set would be taken.
    auto erase(std::uint64_t key) -> bool;

    [[nodiscard]] constexpr auto contains(std::uint64_t key) const noexcept -> bool {
        const auto [mark, first, second] = home(key);
        return std::ranges::contains(buckets_[first], mark) || std::ranges::contains(buckets_[second], mark);
    }

    [[nodiscard]] constexpr auto size() const noexcept -> std::size_t { return key_count_; }
    // The number of places for fingerprints; keys fill 95 of 100 of them.
    [[nodiscard]] constexpr auto slot_count() const noexcept -> std::size_t { return 4 * buckets_.size(); }

private:
    using Bucket = std::array<std::uint16_t, 4>;  // 0 for a free place
    struct Home {
        std::uint16_t mark;  // the fingerprint, not 0
        std::size_t first;
        std::size_t second;
    };
    explicit CuckooFilter(std::size_t buckets) : buckets_(buckets) {}

    [[nodiscard]] constexpr auto other(std::size_t bucket, std::uint16_t mark) const noexcept -> std::size_t {
        return (bucket ^ (splitmix64(mark) | 1U)) & (buckets_.size() - 1);  // never the same bucket
    }
    [[nodiscard]] constexpr auto home(std::uint64_t key) const noexcept -> Home {
        const std::uint64_t hash = splitmix64(key);
        const auto high = static_cast<std::uint16_t>(hash >> 48U);
        const auto mark = static_cast<std::uint16_t>(high == 0 ? 1U : high);
        const std::size_t first = hash & (buckets_.size() - 1);
        return {.mark = mark, .first = first, .second = other(first, mark)};
    }

    std::vector<Bucket> buckets_;  // a power of two of them
    std::size_t key_count_{0};
};

// The names of 52 elementary and special functions.
[[nodiscard]] auto predefined_function_filter() -> const BinaryFuse16&;

}  // namespace nimblecas
