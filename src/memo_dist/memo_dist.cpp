// Implementation of nimblecas.memo_dist.
// @author Olumuyiwa Oluwasanmi

module;
#include <cassert>  // assert is a macro, which import std does not have

module nimblecas.memo_dist;

import std;
import nimblecas.core;
import nimblecas.taskdag;

namespace nimblecas {

auto content_key(std::span<const std::byte> bytes) noexcept -> ContentKey {
    constexpr std::uint64_t fnv_prime = 0x00000100000001b3ULL;
    constexpr std::uint64_t hi_offset_basis = 0xcbf29ce484222325ULL;
    constexpr std::uint64_t lo_offset_basis = 0x9e3779b97f4a7c15ULL;

    std::uint64_t hi = hi_offset_basis;
    std::uint64_t lo = lo_offset_basis;

    for (const std::byte b : bytes) {
        const auto byte_val = static_cast<std::uint64_t>(static_cast<std::uint8_t>(b));
        hi ^= byte_val;
        hi *= fnv_prime;

        lo ^= (byte_val ^ 0xA5ULL);
        lo *= fnv_prime;
    }

    return ContentKey{.hi = hi, .lo = lo};
}

auto to_hex(const ContentKey& key) -> std::string {
    return std::format("{:016x}{:016x}", key.hi, key.lo);
}

auto is_memoizable_status(int status) noexcept -> bool {
    // 0 == ok, 1 == math_error: both are deterministic functions of the input.
    // 2 == bridge_error (and any unknown status): transient transport/system failure,
    // not deterministic, MUST NOT be memoized.
    return status == 0 || status == 1;
}

InProcessMemo::InProcessMemo(std::size_t shard_count, std::size_t max_entries,
                             std::size_t max_value_bytes)
    : max_entries_(max_entries), max_value_bytes_(max_value_bytes) {
    // Clamp rather than assert: a caller asking for zero shards wants a working table, not a
    // crash, and an assert placed after the clamp could never fire anyway.
    // The upper clamp keeps a wild count from becoming an allocation failure.
    shard_count = std::clamp(shard_count, std::size_t{1}, kMaxMemoShards);
    shards_.reserve(shard_count);
    for (std::size_t i = 0; i < shard_count; ++i) {
        shards_.push_back(std::make_unique<Shard>());
    }
}

auto InProcessMemo::name() const -> std::string_view {
    return "in_process";
}

auto InProcessMemo::lookup(const ContentKey& key, std::span<const std::byte> full_key)
    -> Result<std::optional<Payload>> {
    assert(!shards_.empty() && "InProcessMemo has no shards");
    const std::size_t shard_idx = static_cast<std::size_t>(key.hi % shards_.size());
    Shard& shard = *shards_[shard_idx];

    const std::lock_guard<std::mutex> lock(shard.m);
    const auto it = shard.buckets.find(key.lo);
    if (it == shard.buckets.end()) {
        misses_.fetch_add(1, std::memory_order_relaxed);
        return std::optional<Payload>{std::nullopt};
    }

    for (const Entry& entry : it->second) {
        // ── EXACTNESS RULE (Code Policy Rule 32) ───────────────────────────
        // A 128-bit ContentKey fingerprint is not a mathematical proof of byte
        // equality. To guarantee that a cache hit is observationally identical to
        // executing the underlying pure computation, we verify the full key bytes
        // byte-for-byte. A fingerprint collision must cost a lost cache entry
        // (treated as a miss), NEVER a wrong answer.
        if (entry.key.size() == full_key.size() &&
            std::equal(entry.key.begin(), entry.key.end(), full_key.begin())) {
            hits_.fetch_add(1, std::memory_order_relaxed);
            return std::optional<Payload>{entry.value};
        }
    }

    // No entry matched full_key byte-for-byte. `key_mismatches` counts only a GENUINE
    // fingerprint collision — a non-empty bucket whose occupants all disagree with
    // full_key — because that counter is the evidence that the exactness rule fired.
    // An empty bucket is an ordinary miss and must NOT be reported as a collision, or
    // the one statistic that proves the rule works becomes noise.
    //
    // A mismatch is ALSO a miss: `hits + misses` must equal the number of lookups, or
    // measured hit rates silently under-count their denominator.
    // Count a mismatch only for an occupant whose FULL 128-bit fingerprint equals `key`
    // while its bytes differ. Sharing a bucket is not a collision: the bucket is addressed
    // by (hi % shard_count, lo), so occupants may differ in `hi` entirely. Counting those
    // would let ordinary traffic inflate the one statistic offered as evidence that the
    // exactness rule fired.
    //
    // A mismatch is ALSO a miss: `hits + misses` must equal the number of lookups, or
    // measured hit rates silently under-count their denominator.
    const bool true_collision =
        std::ranges::any_of(it->second, [&key](const Entry& e) { return e.fp == key; });
    if (true_collision) {
        mismatches_.fetch_add(1, std::memory_order_relaxed);
    }
    misses_.fetch_add(1, std::memory_order_relaxed);
    return std::optional<Payload>{std::nullopt};
}

auto InProcessMemo::publish(const ContentKey& key, std::span<const std::byte> full_key,
                            std::span<const std::byte> value) -> Result<void> {
    assert(!shards_.empty() && "InProcessMemo has no shards");
    const std::size_t shard_idx = static_cast<std::size_t>(key.hi % shards_.size());
    Shard& shard = *shards_[shard_idx];

    const std::lock_guard<std::mutex> lock(shard.m);

    // Look the bucket up with find(), NEVER with operator[]. operator[] would
    // default-construct an EMPTY bucket, and the capacity check below can then return
    // before anything is inserted — leaving that empty bucket behind for good. A later
    // lookup would find it, match none of its (zero) occupants, and report a fingerprint
    // collision that never happened, corrupting the very counter that evidences the
    // exactness rule.
    const auto it = shard.buckets.find(key.lo);

    if (it != shard.buckets.end()) {
        for (const Entry& entry : it->second) {
            // EXACTNESS RULE: byte-for-byte verification.
            if (entry.key.size() == full_key.size() &&
                std::equal(entry.key.begin(), entry.key.end(), full_key.begin())) {
                // First writer wins: pure operations guarantee identical results.
                // Counts as a successful publish.
                publishes_.fetch_add(1, std::memory_order_relaxed);
                return {};
            }
        }
    }

    // Oversize values are refused, but only AFTER the duplicate scan above: re-publishing a
    // key already held is a no-op, and reporting it as a capacity rejection would misattribute
    // it. Refusing to cache is not an error either way -- the caller simply recomputes.
    if (value.size() > max_value_bytes_) {
        rejected_.fetch_add(1, std::memory_order_relaxed);
        return {};
    }

    // Check table entry capacity.
    // Bounded-capacity, no-eviction table: when capacity is reached, new entries are
    // rejected without eviction to ensure deterministic and reproducible execution.
    // The bound is advisory under concurrency (two threads on different shards may both
    // observe headroom and both insert); it caps growth, it is not a hard invariant.
    if (total_entries_.load(std::memory_order_relaxed) >= max_entries_) {
        rejected_.fetch_add(1, std::memory_order_relaxed);
        return {};
    }

    // Build the entry BEFORE touching the map. If either copy throws, the map is untouched
    // and no empty bucket is left behind for a later lookup to find.
    Entry entry{.fp = key,
                .key = Payload(full_key.begin(), full_key.end()),
                .value = Payload(value.begin(), value.end())};

    std::vector<Entry>& bucket =
        (it != shard.buckets.end()) ? it->second : shard.buckets[key.lo];
    bucket.push_back(std::move(entry));
    total_entries_.fetch_add(1, std::memory_order_relaxed);
    publishes_.fetch_add(1, std::memory_order_relaxed);
    return {};
}

auto InProcessMemo::stats() const -> MemoStats {
    return MemoStats{
        .hits = hits_.load(std::memory_order_relaxed),
        .misses = misses_.load(std::memory_order_relaxed),
        .publishes = publishes_.load(std::memory_order_relaxed),
        .key_mismatches = mismatches_.load(std::memory_order_relaxed),
        .rejected = rejected_.load(std::memory_order_relaxed)
    };
}

auto InProcessMemo::size() const noexcept -> std::size_t {
    return total_entries_.load(std::memory_order_relaxed);
}

// ---------------------------------------------------------------------------
// FileMemo implementation
// ---------------------------------------------------------------------------
namespace filememo_detail {

// Record framing, little-endian throughout so a store written on one machine is readable on
// another — the same reason ContentKey is defined by byte arithmetic rather than std::hash.
//
//   u32 magic | u16 version=1 | u16 reserved=0 | u64 fp_hi | u64 fp_lo
//   u32 key_len | u32 value_len | key bytes | value bytes | u64 checksum
//
// The checksum covers the header, the key and the value — everything before itself — so a
// record boundary cannot be shifted, nor the key/value split moved, without failing it.
//
// The ContentKey is STORED, not recomputed on load. `publish` indexes under the key the caller
// supplied, and the interface nowhere requires that to equal content_key(full_key); recomputing
// it at load would silently re-key such an entry and make it unreachable after a restart, so
// FileMemo would honour a different contract than InProcessMemo across exactly one event.
inline constexpr std::uint32_t k_record_magic = 0x524D434E;  // bytes 'N','C','M','R' on disk
inline constexpr std::uint16_t k_record_version = 1;
inline constexpr std::size_t k_header_bytes = 32;
inline constexpr std::size_t k_checksum_bytes = 8;
inline constexpr std::size_t k_min_record_bytes = k_header_bytes + k_checksum_bytes;

// The six little-endian pack/unpack helpers below keep every operand of every shift and mask
// UNSIGNED, and shift by an unsigned amount. That is not pedantry about a lint. `std::uint16_t`
// promotes to `int` before any arithmetic, so the obvious spelling of these functions --
// `v >> 8`, or `static_cast<std::uint16_t>(b[off + 1]) << 8` -- is signed arithmetic on what is
// purely a bit pattern, and the reader has to reconstruct the promotion rules to convince
// themselves the sign bit can never be reached. Doing the work in `std::uint32_t`/`std::uint64_t`
// with `U`-suffixed shift counts removes the question rather than answering it.
inline auto put_u16(std::uint16_t v, Payload& out) -> void {
    const auto wide = static_cast<std::uint32_t>(v);
    out.push_back(static_cast<std::byte>(wide & 0xFFU));
    out.push_back(static_cast<std::byte>((wide >> 8U) & 0xFFU));
}

inline auto put_u32(std::uint32_t v, Payload& out) -> void {
    for (std::size_t i = 0; i < 4; ++i) {
        out.push_back(static_cast<std::byte>((v >> (8U * i)) & 0xFFU));
    }
}

inline auto put_u64(std::uint64_t v, Payload& out) -> void {
    for (std::size_t i = 0; i < 8; ++i) {
        out.push_back(static_cast<std::byte>((v >> (8U * i)) & 0xFFU));
    }
}

[[nodiscard]] inline auto get_u16(std::span<const std::byte> b, std::size_t off) -> std::uint16_t {
    const auto lo = static_cast<std::uint32_t>(b[off]);
    const auto hi = static_cast<std::uint32_t>(b[off + 1]);
    return static_cast<std::uint16_t>(lo | (hi << 8U));
}

[[nodiscard]] inline auto get_u32(std::span<const std::byte> b, std::size_t off) -> std::uint32_t {
    std::uint32_t v = 0;
    for (std::size_t i = 0; i < 4; ++i) {
        v |= static_cast<std::uint32_t>(b[off + i]) << (8U * i);
    }
    return v;
}

[[nodiscard]] inline auto get_u64(std::span<const std::byte> b, std::size_t off) -> std::uint64_t {
    std::uint64_t v = 0;
    for (std::size_t i = 0; i < 8; ++i) {
        v |= static_cast<std::uint64_t>(b[off + i]) << (8U * i);
    }
    return v;
}

// Reuse the module's own fingerprint as the record checksum. It is not cryptographic and does
// not need to be: it guards against a torn write and bit rot, not an adversary with write
// access, and a record that passes it is STILL verified by a full-key comparison before its
// value is served.
[[nodiscard]] inline auto checksum(std::span<const std::byte> bytes) noexcept -> std::uint64_t {
    return content_key(bytes).hi;
}

}  // namespace filememo_detail

auto FileMemo::create(std::filesystem::path path, std::size_t max_value_bytes)
    -> Result<std::unique_ptr<FileMemo>> {
    namespace fd = filememo_detail;

    auto memo = std::make_unique<FileMemo>(PrivateTag{});
    memo->path_ = std::move(path);
    memo->max_value_bytes_ = max_value_bytes;

    std::error_code ec;
    if (!std::filesystem::exists(memo->path_, ec)) {
        // Create, then reopen for update: opening a missing file with in|out fails rather than
        // creating it, which is why this is two steps.
        std::ofstream make(memo->path_, std::ios::binary | std::ios::app);
        if (!make) {
            return make_error<std::unique_ptr<FileMemo>>(MathError::domain_error);
        }
    }

    memo->file_.open(memo->path_, std::ios::binary | std::ios::in | std::ios::out);
    if (!memo->file_) {
        return make_error<std::unique_ptr<FileMemo>>(MathError::domain_error);
    }

    {
        std::error_code size_ec;
        const auto initial = std::filesystem::file_size(memo->path_, size_ec);
        if (size_ec) {
            return make_error<std::unique_ptr<FileMemo>>(MathError::domain_error);
        }
        memo->file_size_ = initial;
    }

    // A first write that was torn leaves the start of the magic; anything else is not a log.
    if (memo->file_size_ > 0) {
        Payload magic;
        fd::put_u32(fd::k_record_magic, magic);
        std::array<char, 4> first{};
        memo->file_.read(first.data(), static_cast<std::streamsize>(first.size()));
        const auto got = static_cast<std::size_t>(memo->file_.gcount());
        if (memo->file_.bad() ||
            !std::ranges::equal(std::as_bytes(std::span<const char>(first)).first(got),
                                std::span<const std::byte>(magic).first(got))) {
            return make_error<std::unique_ptr<FileMemo>>(MathError::domain_error);
        }
        memo->file_.clear();
    }

    // Index what is already on disk, stopping at the FIRST record that does not verify.
    std::uintmax_t offset = 0;
    for (;;) {
        ContentKey fp{};
        Payload key;
        Payload value;
        const ReadOutcome outcome = memo->read_record_at(offset, fp, key, value);
        if (outcome == ReadOutcome::io_error) {
            // NOT end-of-log. Everything past here is unknown, and taking it for EOF would let
            // the next publish overwrite healthy durable records at this offset. Refuse.
            return make_error<std::unique_ptr<FileMemo>>(MathError::domain_error);
        }
        if (outcome == ReadOutcome::end) {
            break;
        }
        auto& bucket = memo->index_[fp];
        const bool already = std::ranges::any_of(bucket, [&](const Located& loc) {
            ContentKey k_fp{};
            Payload k;
            Payload v;
            return memo->read_record_at(loc.offset, k_fp, k, v) == ReadOutcome::ok && k == key;
        });
        // First writer wins on disk exactly as in memory: the ops are pure, so a later record
        // for the same key carries the same value, and preferring the earlier one keeps the
        // store's meaning independent of append order.
        if (!already && value.size() <= max_value_bytes) {
            bucket.push_back(Located{.fp = fp, .offset = offset});
        }
        offset += static_cast<std::uintmax_t>(fd::k_header_bytes + key.size() + value.size() +
                                              fd::k_checksum_bytes);
    }
    memo->good_prefix_ = offset;

    if (memo->file_size_ > offset) {
        // A damaged or truncated tail. CUT IT, rather than leaving it and appending over it.
        // Leaving it would keep the store permanently flagged as damaged even after a repair,
        // and worse: a repair record shorter than the remnant leaves the remnant's middle
        // sitting on a record boundary, where bytes an op's own RESULT controlled become parse
        // candidates. Truncation removes that class entirely.
        memo->damaged_ = true;
        std::error_code trunc_ec;
        std::filesystem::resize_file(memo->path_, offset, trunc_ec);
        if (trunc_ec) {
            return make_error<std::unique_ptr<FileMemo>>(MathError::domain_error);
        }
        memo->file_size_ = offset;
        // The stream cached a size from before the truncation; reopen so later reads and the
        // append cursor agree with the file that now exists.
        memo->file_.close();
        memo->file_.open(memo->path_, std::ios::binary | std::ios::in | std::ios::out);
        if (!memo->file_) {
            return make_error<std::unique_ptr<FileMemo>>(MathError::domain_error);
        }
    }

    memo->file_.clear();
    memo->file_.seekp(static_cast<std::streamoff>(offset), std::ios::beg);
    if (!memo->file_) {
        return make_error<std::unique_ptr<FileMemo>>(MathError::domain_error);
    }

    return memo;
}

auto FileMemo::read_record_at(std::uintmax_t offset, ContentKey& out_fp, Payload& out_key,
                              Payload& out_value) -> ReadOutcome {
    namespace fd = filememo_detail;

    // A record cannot even fit: cleanly out of records, not an error.
    if (offset > file_size_ || file_size_ - offset < fd::k_min_record_bytes) {
        return ReadOutcome::end;
    }

    file_.clear();
    file_.seekg(static_cast<std::streamoff>(offset), std::ios::beg);
    if (file_.bad()) {
        return ReadOutcome::io_error;
    }
    if (!file_) {
        return ReadOutcome::end;
    }

    std::array<char, fd::k_header_bytes> header_buf{};
    file_.read(header_buf.data(), static_cast<std::streamsize>(header_buf.size()));
    if (file_.bad()) {
        return ReadOutcome::io_error;
    }
    if (file_.gcount() != static_cast<std::streamsize>(header_buf.size())) {
        return ReadOutcome::end;
    }
    const auto header = std::as_bytes(std::span<const char>(header_buf));

    if (fd::get_u32(header, 0) != fd::k_record_magic ||
        fd::get_u16(header, 4) != fd::k_record_version) {
        return ReadOutcome::end;
    }
    // `reserved` must be zero. Accepting a non-zero value would forfeit the field for any
    // future use, because old readers would already have tolerated records that set it.
    if (fd::get_u16(header, 6) != 0) {
        return ReadOutcome::end;
    }

    const ContentKey fp{.hi = fd::get_u64(header, 8), .lo = fd::get_u64(header, 16)};
    const std::uint32_t key_len = fd::get_u32(header, 24);
    const std::uint32_t value_len = fd::get_u32(header, 28);

    // Bound the allocation BEFORE reserving anything: no more than the file holds. key_len and
    // value_len are u32, so `need` cannot overflow uintmax_t, and `offset` never exceeds the file
    // size. The configured value bound is not applied here, or a store reopened with a smaller
    // one would take its own records for damage and cut them off.
    const std::uintmax_t need = static_cast<std::uintmax_t>(fd::k_header_bytes) + key_len +
                                value_len + fd::k_checksum_bytes;
    if (need > file_size_ - offset) {
        return ReadOutcome::end;
    }

    std::vector<char> body_chars(static_cast<std::size_t>(key_len) + value_len);
    if (!body_chars.empty()) {
        file_.read(body_chars.data(), static_cast<std::streamsize>(body_chars.size()));
        if (file_.bad()) {
            return ReadOutcome::io_error;
        }
        if (file_.gcount() != static_cast<std::streamsize>(body_chars.size())) {
            return ReadOutcome::end;
        }
    }
    const auto body = std::as_bytes(std::span<const char>(body_chars));

    std::array<char, fd::k_checksum_bytes> sum_buf{};
    file_.read(sum_buf.data(), static_cast<std::streamsize>(sum_buf.size()));
    if (file_.bad()) {
        return ReadOutcome::io_error;
    }
    if (file_.gcount() != static_cast<std::streamsize>(sum_buf.size())) {
        return ReadOutcome::end;
    }
    const std::uint64_t stored = fd::get_u64(std::as_bytes(std::span<const char>(sum_buf)), 0);

    Payload covered;
    covered.reserve(fd::k_header_bytes + body.size());
    covered.insert(covered.end(), header.begin(), header.end());
    covered.insert(covered.end(), body.begin(), body.end());
    if (fd::checksum(covered) != stored) {
        return ReadOutcome::end;
    }

    out_fp = fp;
    out_key.assign(body.begin(), body.begin() + static_cast<std::ptrdiff_t>(key_len));
    out_value.assign(body.begin() + static_cast<std::ptrdiff_t>(key_len), body.end());
    return ReadOutcome::ok;
}

auto FileMemo::name() const -> std::string_view {
    return "file";
}

auto FileMemo::lookup(const ContentKey& key, std::span<const std::byte> full_key)
    -> Result<std::optional<Payload>> {
    const std::lock_guard<std::mutex> lock(m_);

    const auto it = index_.find(key);
    if (it == index_.end()) {
        misses_.fetch_add(1, std::memory_order_relaxed);
        return std::optional<Payload>{std::nullopt};
    }

    bool true_collision = false;
    for (const Located& loc : it->second) {
        ContentKey stored_fp{};
        Payload stored_key;
        Payload stored_value;
        if (read_record_at(loc.offset, stored_fp, stored_key, stored_value) != ReadOutcome::ok) {
            // Indexed but no longer readable. A miss, and the task is recomputed -- never a
            // guess at what the record used to hold.
            continue;
        }
        // ── EXACTNESS RULE (Code Policy Rule 32) ───────────────────────────
        // The checksum proves the record is INTACT; it does not prove it is THIS key. Only a
        // full byte comparison does, and a fingerprint collision must cost an entry rather than
        // yield another task's answer.
        if (stored_key.size() == full_key.size() &&
            std::equal(stored_key.begin(), stored_key.end(), full_key.begin())) {
            hits_.fetch_add(1, std::memory_order_relaxed);
            return std::optional<Payload>{std::move(stored_value)};
        }
        // Count a mismatch only for a record whose FULL 128-bit fingerprint equals `key` while
        // its bytes differ -- the same strict definition InProcessMemo uses, so the counter
        // means the same thing in both and cannot be inflated by ordinary traffic.
        if (stored_fp == key) {
            true_collision = true;
        }
    }

    if (true_collision) {
        mismatches_.fetch_add(1, std::memory_order_relaxed);
    }
    misses_.fetch_add(1, std::memory_order_relaxed);
    return std::optional<Payload>{std::nullopt};
}

auto FileMemo::publish(const ContentKey& key, std::span<const std::byte> full_key,
                       std::span<const std::byte> value) -> Result<void> {
    namespace fd = filememo_detail;

    const std::lock_guard<std::mutex> lock(m_);

    // Already held? First writer wins, and re-appending would grow the log without adding
    // information. Counted as a publish, matching InProcessMemo.
    if (const auto it = index_.find(key); it != index_.end()) {
        for (const Located& loc : it->second) {
            ContentKey k_fp{};
            Payload k;
            Payload v;
            if (read_record_at(loc.offset, k_fp, k, v) == ReadOutcome::ok &&
                k.size() == full_key.size() && std::equal(k.begin(), k.end(), full_key.begin())) {
                publishes_.fetch_add(1, std::memory_order_relaxed);
                return {};
            }
        }
    }

    if (value.size() > max_value_bytes_ ||
        full_key.size() > std::numeric_limits<std::uint32_t>::max() ||
        value.size() > std::numeric_limits<std::uint32_t>::max()) {
        rejected_.fetch_add(1, std::memory_order_relaxed);
        return {};
    }

    Payload record;
    record.reserve(fd::k_header_bytes + full_key.size() + value.size() + fd::k_checksum_bytes);
    fd::put_u32(fd::k_record_magic, record);
    fd::put_u16(fd::k_record_version, record);
    fd::put_u16(0, record);  // reserved
    fd::put_u64(key.hi, record);
    fd::put_u64(key.lo, record);
    fd::put_u32(static_cast<std::uint32_t>(full_key.size()), record);
    fd::put_u32(static_cast<std::uint32_t>(value.size()), record);
    record.insert(record.end(), full_key.begin(), full_key.end());
    record.insert(record.end(), value.begin(), value.end());
    fd::put_u64(fd::checksum(record), record);

    const std::uintmax_t offset = good_prefix_;

    file_.clear();
    file_.seekp(static_cast<std::streamoff>(offset), std::ios::beg);
    // The stream writes char; the copy costs nothing beside the write and flush.
    std::vector<char> chars(record.size());
    std::ranges::transform(record, chars.begin(),
                           [](std::byte b) { return static_cast<char>(b); });
    file_.write(chars.data(), static_cast<std::streamsize>(chars.size()));
    // Flush before checking: a buffered failure surfaces here rather than being swallowed.
    file_.flush();
    if (!file_) {
        // A write that did not land must not be indexed -- indexing it would promise a record
        // the file does not contain. `good_prefix_` is left where it was, so the next publish
        // overwrites whatever partial bytes reached the disk.
        file_.clear();
        std::error_code resync_ec;
        if (const auto actual = std::filesystem::file_size(path_, resync_ec); !resync_ec) {
            file_size_ = std::max(file_size_, actual);
        }
        rejected_.fetch_add(1, std::memory_order_relaxed);
        return {};
    }

    good_prefix_ = offset + record.size();
    file_size_ = std::max(file_size_, good_prefix_);
    index_[key].push_back(Located{.fp = key, .offset = offset});
    publishes_.fetch_add(1, std::memory_order_relaxed);
    return {};
}

auto FileMemo::stats() const -> MemoStats {
    return MemoStats{.hits = hits_.load(std::memory_order_relaxed),
                     .misses = misses_.load(std::memory_order_relaxed),
                     .publishes = publishes_.load(std::memory_order_relaxed),
                     .key_mismatches = mismatches_.load(std::memory_order_relaxed),
                     .rejected = rejected_.load(std::memory_order_relaxed)};
}

auto FileMemo::size() const -> std::size_t {
    const std::lock_guard<std::mutex> lock(m_);
    std::size_t n = 0;
    for (const auto& [fp, bucket] : index_) {
        n += bucket.size();
    }
    return n;
}

auto FileMemo::log_was_damaged() const -> bool {
    const std::lock_guard<std::mutex> lock(m_);
    return damaged_;
}

auto FileMemo::good_prefix_bytes() const -> std::uintmax_t {
    const std::lock_guard<std::mutex> lock(m_);
    return good_prefix_;
}

}  // namespace nimblecas
