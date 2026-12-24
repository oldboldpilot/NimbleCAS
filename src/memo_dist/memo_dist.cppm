// NimbleCAS content-addressed distributed memoization module (ROADMAP §6.2).
// @author Olumuyiwa Oluwasanmi
//
// WHAT THIS IS. A deterministic, content-addressed memoization layer for task-DAG execution
// and distributed evaluation. The task-DAG codec emits a canonical, fixed-width little-endian
// byte encoding for every task (registry fingerprint, OpId, and arguments). Two tasks represent
// the identical mathematical computation if and only if those canonical byte representations
// are equal AND the same implementations sit behind those op ids. This module provides a fast
// 128-bit ContentKey fingerprint for sharding and bucket indexing, coupled with full-key
// verification to ensure zero false hits.
//
// THAT PROVISO IS NOT A FORMALITY. TaskRegistry::fingerprint() is FNV-1a over the sorted op-ID
// STRINGS -- it hashes names, not bodies. Editing an op's implementation without changing its
// id moves nothing, so every existing entry stays live and keeps serving the old code's
// results. A per-call cache never sees this because it dies with the call; a memo that outlives
// the run, which is the whole point here, turns it into a wrong answer that persists. Any
// semantic change to a registered op REQUIRES a version bump (<domain>.<op>/vN) or a discarded
// memo. Nothing enforces that -- the /vN grammar is checked syntactically, never semantically.
//
// It deliberately does NOT key on Expr::structural_hash(): that is built from std::hash, whose
// values are implementation-defined and therefore differ across standard libraries, library
// versions, and size_t widths. A fingerprint that changes when the process changes cannot
// address content across a cluster. ContentKey is defined by arithmetic on byte values alone.
//
// DETERMINISM & EXACTNESS CONTRACT. A memo hit MUST be observationally indistinguishable from
// executing the underlying pure TaskFn. Because a 128-bit hash is not a proof of equality,
// lookup always performs byte-for-byte comparison of the full key bytes against stored entries.
// A fingerprint collision results in a key_mismatches count and returns nullopt (treated as a
// miss) — it NEVER returns an incorrect cached result. key_mismatches counts only a TRUE
// 128-bit collision: sharing a bucket is not one, because a bucket is addressed by
// (hi % shard_count, lo) and its occupants may differ in hi entirely.
//
// VALUE SHIPPABILITY & DETERMINISTIC ERROR CACHING. Only results that are pure, deterministic
// functions of their input arguments may be cached. Successful evaluations (ok) and domain/math
// failures (math_error) are deterministic and memoizable. Ephemeral coordination or transport
// failures (bridge_error) reflect transient cluster state rather than input semantics and MUST
// NOT be memoized, preventing temporary transport blips from poisoning future lookups.
//
// ── HONESTY BOUNDARY (Rule 32) ───────────────────────────────────────────────────────────
// The memoization layer is strictly EXACT: all lookups are verified against full canonical key
// bytes. Fingerprints are used solely for O(1) routing and collision-bucket indexing, never as
// probabilistic proofs of equality. The in-process memo operates with bounded capacity and NO
// eviction: once capacity or value-size bounds are reached, publishing requests are safely
// rejected rather than evicting entries, preserving bit-identical reproducibility across runs.

export module nimblecas.memo_dist;

import std;
import nimblecas.core;
import nimblecas.taskdag;

export namespace nimblecas {

// 128-bit content fingerprint computed strictly from canonical byte representations.
// Stable across processes, architectures, and standard library implementations.
struct ContentKey {
    std::uint64_t hi{0};
    std::uint64_t lo{0};

    [[nodiscard]] friend auto operator==(const ContentKey&, const ContentKey&) noexcept -> bool = default;
    [[nodiscard]] friend auto operator<=>(const ContentKey&, const ContentKey&) noexcept = default;
};

// Computes a deterministic 128-bit ContentKey over an arbitrary byte sequence: two 64-bit
// FNV-1a lanes with distinct offset bases, the second folding each byte XORed with 0xA5 so the
// lanes consume different streams.
//
// This is a FINGERPRINT, not a collision-resistant hash, and nothing here claims otherwise: two
// FNV-1a lanes sharing one prime are not an independent 128-bit function, and FNV is not
// cryptographic. It is chosen for what this module actually needs — determinism across processes,
// architectures, and standard libraries, at one multiply per byte. Correctness never rests on it;
// every hit is confirmed by a full-key byte comparison (see the exactness rule in lookup).
[[nodiscard]] auto content_key(std::span<const std::byte> bytes) noexcept -> ContentKey;

// Formats a ContentKey as 32 lowercase hexadecimal characters (hi followed by lo).
[[nodiscard]] auto to_hex(const ContentKey& key) -> std::string;

// Telemetry counters for memo lookups, publications, collisions, and capacity rejections.
struct MemoStats {
    std::uint64_t hits{0};
    std::uint64_t misses{0};
    std::uint64_t publishes{0};
    std::uint64_t key_mismatches{0};  // fingerprint collided, full key differed -> treated as MISS
    std::uint64_t rejected{0};        // publish refused (over capacity / oversize value)

    [[nodiscard]] friend auto operator==(const MemoStats&, const MemoStats&) noexcept -> bool = default;
};

// Abstract interface for content-addressed task memoization.
class DistributedMemo {
public:
    DistributedMemo() = default;
    virtual ~DistributedMemo() = default;
    DistributedMemo(const DistributedMemo&) = delete;
    auto operator=(const DistributedMemo&) -> DistributedMemo& = delete;
    DistributedMemo(DistributedMemo&&) = delete;
    auto operator=(DistributedMemo&&) -> DistributedMemo& = delete;

    // Implementations MUST be thread-safe: the advertised deployment is one table shared by
    // several executors, and nothing above this interface serialises access to it.
    [[nodiscard]] virtual auto name() const -> std::string_view = 0;

    // Returns the stored value, or nullopt for a miss. A fingerprint collision whose
    // stored full key differs from `full_key` MUST return nullopt (a miss), never the
    // colliding value.
    [[nodiscard]] virtual auto lookup(const ContentKey& key, std::span<const std::byte> full_key)
        -> Result<std::optional<Payload>> = 0;

    // Publishes a computed result under `key` with its verifying `full_key`.
    [[nodiscard]] virtual auto publish(const ContentKey& key, std::span<const std::byte> full_key,
                                       std::span<const std::byte> value) -> Result<void> = 0;

    // A snapshot, not an atomic one: the counters are read independently, so a caller reading
    // stats() WHILE other threads are using the table may observe hits + misses momentarily
    // disagreeing with the number of lookups. The identity holds once the traffic stops.
    [[nodiscard]] virtual auto stats() const -> MemoStats = 0;
};

// The most shards an InProcessMemo uses; a larger request is cut to this.
inline constexpr std::size_t kMaxMemoShards = 4096;

// Thread-safe, bounded-capacity, in-process implementation of DistributedMemo.
// Uses a two-level sharded bucket table with full-key verification and zero eviction.
class InProcessMemo final : public DistributedMemo {
public:
    explicit InProcessMemo(std::size_t shard_count = 32,
                           std::size_t max_entries = 100'000,
                           std::size_t max_value_bytes = std::size_t{16} * 1024 * 1024);

    [[nodiscard]] auto name() const -> std::string_view override;

    [[nodiscard]] auto lookup(const ContentKey& key, std::span<const std::byte> full_key)
        -> Result<std::optional<Payload>> override;

    [[nodiscard]] auto publish(const ContentKey& key, std::span<const std::byte> full_key,
                               std::span<const std::byte> value) -> Result<void> override;

    [[nodiscard]] auto stats() const -> MemoStats override;

    [[nodiscard]] auto size() const noexcept -> std::size_t;

private:
    struct Entry {
        // The full fingerprint, not just the bytes. The bucket is addressed by
        // (hi % shard_count, lo), so `hi` is otherwise never compared in full and two
        // entries can share a bucket while their 128-bit keys differ. Keeping the key here
        // lets `key_mismatches` mean what it claims: a genuine ContentKey collision.
        ContentKey fp{};
        Payload key;
        Payload value;
    };

    struct Shard {
        mutable std::mutex m;
        std::unordered_map<std::uint64_t, std::vector<Entry>> buckets;
    };

    std::size_t max_entries_{100'000};
    std::size_t max_value_bytes_{std::size_t{16} * 1024 * 1024};
    std::vector<std::unique_ptr<Shard>> shards_;
    std::atomic<std::size_t> total_entries_{0};

    mutable std::atomic<std::uint64_t> hits_{0};
    mutable std::atomic<std::uint64_t> misses_{0};
    mutable std::atomic<std::uint64_t> publishes_{0};
    mutable std::atomic<std::uint64_t> mismatches_{0};
    mutable std::atomic<std::uint64_t> rejected_{0};
};


// ---------------------------------------------------------------------------
// FileMemo — the same table, made DURABLE (ROADMAP §6.2)
// ---------------------------------------------------------------------------
//
// InProcessMemo dies with the process, so a coordinator restart re-executes everything it
// had already computed. FileMemo outlives the process: an APPEND-ONLY log on disk plus an
// in-memory index of where each record lives.
//
// Append-only suits the data: a memo entry is immutable by construction, because the value is
// a pure function of the key, so nothing ever needs rewriting. The one place the writer does
// NOT simply append is when it repairs a damaged tail, and that case is handled by truncating
// at open (below) rather than by seeking past unverified bytes.
//
// ── HONESTY BOUNDARY (Rule 32) ───────────────────────────────────────────────────────────
//
//   * A hit is confirmed by a FULL-KEY byte comparison, so a ContentKey collision costs an
//     entry, never an answer.
//   * Every record carries its own checksum. A truncated record is caught by the length bound
//     and a damaged one by the checksum; either way it is a MISS and the task is recomputed.
//     A damaged store can cost work; it cannot produce a wrong value.
//   * Loading stops at the FIRST unreadable record rather than skipping it, and the log is then
//     TRUNCATED to the end of the last good record. Scanning past a bad record for ones that
//     merely look right is how a corrupt log starts serving plausible garbage -- and leaving
//     the bytes in place is worse, because a value's own bytes can contain something that
//     parses as a record, and after a short repair those bytes would land on a record boundary.
//   * A genuine I/O ERROR while loading is NOT treated as end-of-log. Refusing to open is the
//     only safe response: a short read taken for EOF would truncate a healthy log at the point
//     the error happened, destroying durable records.
//
// DURABILITY IS BOUNDED, AND THE BOUND IS STATED RATHER THAN OVERSOLD. Every publish issues a
// write and flushes it out of the library's buffers, so records survive the PROCESS dying --
// a crash, a kill, an exit. They are NOT proof against POWER LOSS: reaching stable storage
// needs fsync/fdatasync/FlushFileBuffers, and std::fstream exposes no file descriptor to call
// it on. There is deliberately no "sync" option, because through this API it could only close
// and reopen the stream, which pushes the library's buffers into the OS page cache -- exactly
// what flush() already did -- and would charge two syscalls per publish for no added
// guarantee. Power-loss durability needs the native file API and is not implemented; it is
// better to say so than to ship a flag whose name promises it.
//
// NOT EVERY FILE IS A LOG. A non-empty file that does not begin as a record does is refused
// (domain_error) and left as it was, so that a wrong path cannot empty somebody's file. A record
// whose value is over this store's max_value_bytes stays in the log and is not served.
//
// SINGLE WRITER PER PATH. Nothing locks the file. Two FileMemo objects over one path each keep
// their own append offset and will overwrite each other's records. A reader rejects the
// wreckage rather than serving it, so this cannot produce a wrong ANSWER, but it can destroy a
// store. One process, one FileMemo per path. Many threads through ONE FileMemo are fine.
//
// UNBOUNDED, unlike InProcessMemo. There is no max_entries analogue and nothing is ever
// evicted: the log grows until the disk does not accept it, after which publishes are refused
// and the store keeps serving what it already holds. InProcessMemo's entry bound exists to keep
// behaviour reproducible; here the bound is the filesystem.
class FileMemo final : public DistributedMemo {
  public:
    // Opens (creating if absent) the log at `path` and indexes what is already there, then
    // truncates any damaged tail. `create()` rather than a throwing constructor: a bad path, an
    // unreadable file, or a missing directory are ordinary runtime conditions, and so is an I/O
    // error mid-log -- all of them return an honest error instead of a half-built object.
    [[nodiscard]] static auto create(std::filesystem::path path,
                                     std::size_t max_value_bytes = std::size_t{16} * 1024 * 1024)
        -> Result<std::unique_ptr<FileMemo>>;

    ~FileMemo() override = default;

    [[nodiscard]] auto name() const -> std::string_view override;

    [[nodiscard]] auto lookup(const ContentKey& key, std::span<const std::byte> full_key)
        -> Result<std::optional<Payload>> override;

    [[nodiscard]] auto publish(const ContentKey& key, std::span<const std::byte> full_key,
                               std::span<const std::byte> value) -> Result<void> override;

    [[nodiscard]] auto stats() const -> MemoStats override;

    // Records successfully indexed from the log.
    [[nodiscard]] auto size() const -> std::size_t;

    // Whether the log carried a damaged or truncated tail when it was opened, which was then
    // cut away. A boolean, not a count: loading stops at the first bad record, so how many
    // records were lost beyond it is exactly what cannot be known. Worth surfacing because it
    // is otherwise invisible -- the store simply behaves as though it holds less.
    [[nodiscard]] auto log_was_damaged() const -> bool;

    // Byte length of the log's verified prefix, which is also the offset the next record is
    // appended at. After open this is the whole file, because a damaged tail is truncated.
    [[nodiscard]] auto good_prefix_bytes() const -> std::uintmax_t;

  private:
    // Private-tag construction so make_unique works without exposing the constructor, and
    // without the raw `new` the code policy bans.
    struct PrivateTag {
        explicit PrivateTag() = default;
    };

  public:
    constexpr explicit FileMemo(PrivateTag) {}

  private:
    struct Located {
        ContentKey fp{};
        std::uintmax_t offset{0};
    };

    enum class ReadOutcome : std::uint8_t {
        ok,        // a complete, checksum-verified record
        end,       // cleanly out of records: EOF or a short/damaged tail
        io_error,  // the stream itself failed; the log's contents are UNKNOWN past here
    };

    [[nodiscard]] auto read_record_at(std::uintmax_t offset, ContentKey& out_fp, Payload& out_key,
                                      Payload& out_value) -> ReadOutcome;

    std::filesystem::path path_;
    std::size_t max_value_bytes_{std::size_t{16} * 1024 * 1024};
    std::uintmax_t good_prefix_{0};
    bool damaged_{false};

    // Cached because read_record_at consults it to bound an allocation, and that runs once per
    // record on the dispatch path -- a stat() per lookup against a 17 us/task coordinator floor
    // is not free. Only this class writes the file, and always under m_, so it cannot drift.
    std::uintmax_t file_size_{0};

    // One mutex for the whole store. FileMemo is bounded by disk, not by lock contention, and
    // sharding would buy nothing while making the append order -- which IS the file format --
    // harder to reason about.
    mutable std::mutex m_;
    std::map<ContentKey, std::vector<Located>> index_;
    std::fstream file_;

    mutable std::atomic<std::uint64_t> hits_{0};
    mutable std::atomic<std::uint64_t> misses_{0};
    mutable std::atomic<std::uint64_t> publishes_{0};
    mutable std::atomic<std::uint64_t> mismatches_{0};
    mutable std::atomic<std::uint64_t> rejected_{0};
};

// A result may be memoized only if it is a deterministic FUNCTION OF THE KEY.
// ok (0) and math_error (1) qualify: a pure op given identical bytes always produces them.
// bridge_error (2) does NOT: it reports a transport/coordination failure, a property of the
// cluster at one moment, not of the input. Caching it would make a transient network
// fault permanent and would be a wrong answer on every later lookup.
[[nodiscard]] auto is_memoizable_status(int status) noexcept -> bool;

}  // namespace nimblecas
