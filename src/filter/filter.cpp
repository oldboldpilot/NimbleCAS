// The implementation of nimblecas.filter.
// @author Olumuyiwa Oluwasanmi

module nimblecas.filter;

import std;
import nimblecas.core;
import nimblecas.rng;

namespace nimblecas {

namespace {

constexpr std::uint64_t kAttempts = 100;  // one fails with a probability below 0.2
constexpr int kMostMoves = 500;           // of the article on cuckoo filters

// The keys that have a place in the table, as their number and the exclusive or of their hash values: when
// there is one, that is its hash value.
struct Cell {
    std::uint64_t hashes{0};
    std::uint32_t count{0};
};
// A key, and the place that no key after it in the order uses.
struct Placed {
    std::uint64_t hash;
    std::uint32_t place;
};

// The hash values in an order in which each has a place of its own (algorithm 3 of the article on xor
// filters). Shorter than `hashes` when there is no such order.
template <class Slots>
auto peel(std::span<const std::uint64_t> hashes, const Slots& slots, std::vector<Cell>& cells) -> std::vector<Placed> {
    std::ranges::fill(cells, Cell{});
    for (const std::uint64_t hash : hashes) {
        for (const std::uint32_t place : slots.places(hash)) {
            Cell& cell = cells[place];
            cell.hashes ^= hash;
            ++cell.count;
        }
    }
    std::vector<std::uint32_t> alone;
    std::vector<Placed> order;
    order.reserve(hashes.size());
    for (std::uint32_t start = 0; start < cells.size(); ++start) {
        alone.push_back(start);
        while (!alone.empty()) {
            const std::uint32_t place = alone.back();
            alone.pop_back();
            if (cells[place].count != 1) {
                continue;
            }
            const std::uint64_t hash = cells[place].hashes;
            order.push_back({.hash = hash, .place = place});
            for (const std::uint32_t used : slots.places(hash)) {
                Cell& cell = cells[used];
                cell.hashes ^= hash;
                if (--cell.count == 1) {
                    alone.push_back(used);
                }
            }
        }
    }
    return order;
}

}  // namespace

FuseSlots::FuseSlots(std::size_t keys) {
    const double n = std::log(static_cast<double>(std::max<std::size_t>(keys, 2)));
    length_ = 1U << static_cast<unsigned>(std::min(18.0, std::floor(n / std::log(3.33) + 2.25)));
    const double room = static_cast<double>(keys) * (0.875 + 0.25 * std::max(1.0, std::log(1e6) / n));
    const auto segments = static_cast<std::uint32_t>(std::ceil(room / length_));
    starts_ = (std::max(segments, 3U) - 2) * length_;
}

template <class Fingerprint, class Slots>
auto ThreeWiseFilter<Fingerprint, Slots>::build(std::span<const std::uint64_t> keys) -> Result<ThreeWiseFilter> {
    if (keys.size() > kMaxFilterKeys) {
        return make_error<ThreeWiseFilter>(MathError::not_implemented);
    }
    std::vector<std::uint64_t> different(keys.begin(), keys.end());
    std::ranges::sort(different);
    const auto repeated = std::ranges::unique(different);
    different.erase(repeated.begin(), repeated.end());

    ThreeWiseFilter out;
    out.key_count_ = different.size();
    if (different.empty()) {
        return out;
    }
    out.slots_ = Slots(different.size());
    std::vector<Cell> cells(out.slots_.table_size());
    std::vector<std::uint64_t> hashes(different.size());
    for (std::uint64_t attempt = 1; attempt <= kAttempts; ++attempt) {
        out.seed_ = splitmix64(attempt);
        std::ranges::transform(different, hashes.begin(), [&](std::uint64_t key) { return splitmix64(key ^ out.seed_); });
        const auto order = peel(hashes, out.slots_, cells);
        if (order.size() < hashes.size()) {
            continue;
        }
        out.fingerprints_.assign(cells.size(), Fingerprint{0});
        for (const auto& [hash, place] : order | std::views::reverse) {
            // The place itself still holds 0.
            Fingerprint value = fingerprint(hash);
            for (const std::uint32_t used : out.slots_.places(hash)) {
                value = static_cast<Fingerprint>(value ^ out.fingerprints_[used]);
            }
            out.fingerprints_[place] = value;
        }
        return out;
    }
    return make_error<ThreeWiseFilter>(MathError::not_converged);
}

template <class Fingerprint, class Slots>
auto ThreeWiseFilter<Fingerprint, Slots>::build_strings(std::span<const std::string_view> names) -> Result<ThreeWiseFilter> {
    return build(names | std::views::transform(hash_string_64) | std::ranges::to<std::vector>());
}

template class ThreeWiseFilter<std::uint8_t, XorSlots>;
template class ThreeWiseFilter<std::uint16_t, XorSlots>;
template class ThreeWiseFilter<std::uint8_t, FuseSlots>;
template class ThreeWiseFilter<std::uint16_t, FuseSlots>;

auto CuckooFilter::make(std::size_t capacity) -> Result<CuckooFilter> {
    if (capacity > kMaxFilterKeys) {
        return make_error<CuckooFilter>(MathError::not_implemented);
    }
    // 95 of 100 places can be filled; a small table needs more room, as its buckets fill unevenly.
    return CuckooFilter(std::bit_ceil((capacity * 100 / 95 + 16) / 4));
}

auto CuckooFilter::insert(std::uint64_t key) -> bool {
    auto [mark, first, second] = home(key);
    const auto add = [this](std::size_t bucket, std::uint16_t value) {
        const auto room = std::ranges::find(buckets_[bucket], std::uint16_t{0});
        if (room == buckets_[bucket].end()) {
            return false;
        }
        *room = value;
        ++key_count_;
        return true;
    };
    if (add(first, mark) || add(second, mark)) {
        return true;
    }
    // Both are full: another fingerprint makes room and goes to its other bucket, and so on.
    std::vector<std::pair<std::size_t, std::size_t>> moves;
    std::uint64_t random = splitmix64(key ^ key_count_);
    std::size_t bucket = (random >> 32U) % 2 == 0 ? first : second;
    for (int move = 0; move < kMostMoves; ++move) {
        random = splitmix64(random);
        const std::size_t place = random % 4;
        moves.emplace_back(bucket, place);
        std::swap(mark, buckets_[bucket][place]);
        bucket = other(bucket, mark);
        if (add(bucket, mark)) {
            return true;
        }
    }
    // The fingerprint in hand belongs to a key of the set: everything goes back.
    for (const auto& [from, place] : moves | std::views::reverse) {
        std::swap(mark, buckets_[from][place]);
    }
    return false;
}

auto CuckooFilter::erase(std::uint64_t key) -> bool {
    const auto [mark, first, second] = home(key);
    for (const std::size_t bucket : {first, second}) {
        if (const auto found = std::ranges::find(buckets_[bucket], mark); found != buckets_[bucket].end()) {
            *found = 0;
            --key_count_;
            return true;
        }
    }
    return false;
}

auto predefined_function_filter() -> const BinaryFuse16& {
    static const BinaryFuse16 filter = [] {
        static constexpr auto names = std::to_array<std::string_view>(
            {"sin",     "cos",      "tan",         "cot",      "sec",       "csc",    "asin",   "acos",      "atan",
             "acot",    "asec",     "acsc",        "atan2",    "sinh",      "cosh",   "tanh",   "coth",      "sech",
             "csch",    "asinh",    "acosh",       "atanh",    "acoth",     "asech",  "acsch",  "exp",       "ln",
             "log",     "log10",    "log2",        "sqrt",     "abs",       "sign",   "erf",    "erfc",      "erfi",
             "dawson",  "fresnelC", "fresnelS",    "gamma",    "lgamma",    "digamma", "polygamma", "lambertW", "wrightOmega",
             "Ei",      "E1",       "li",          "Si",       "Ci",        "airyAi", "airyBi"});
        return BinaryFuse16::build_strings(names).value_or(BinaryFuse16{});
    }();
    return filter;
}

}  // namespace nimblecas
