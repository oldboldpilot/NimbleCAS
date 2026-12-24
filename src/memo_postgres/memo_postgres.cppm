// NimbleCAS PostgreSQL-backed distributed memoization.
// @author Olumuyiwa Oluwasanmi
//
// A `DistributedMemo` whose table lives in PostgreSQL, so a memo survives not merely the
// coordinator process (which `FileMemo` already achieves) but the MACHINE -- and, more to the
// point, is shared by executors that have no filesystem in common. That is the gap this closes:
// `InProcessMemo` is one process, `FileMemo` is one filesystem, and a cluster is neither.
//
// OPT-IN, AND WHY. This is the only module in the repository with a third-party runtime
// dependency: it links libpq. The whole build is otherwise dependency-free by policy, so this
// module is gated behind the `NIMBLECAS_POSTGRES` CMake option and is not built unless asked for.
// Nothing else in the repository imports it.
//
// EXACTNESS IS PRESERVED ACROSS THE WIRE. `DistributedMemo` requires that a fingerprint collision
// whose stored full key differs from the caller's return a MISS, never the colliding value, and
// that requirement does not weaken because the table is remote. The query selects by fingerprint
// and the full key is then compared byte for byte here, so a colliding row is rejected on the
// spot. The 128-bit fingerprint is an INDEX, never an identity: it narrows the scan and decides
// nothing. Putting the full key in the WHERE clause instead would be equally correct and would
// cost one thing worth keeping -- a collision and an absent row would become the same empty
// result set, and `key_mismatches` could then only ever be a guess.
//
// WHAT A FAILURE MEANS HERE. Every libpq failure -- a refused connection, a dropped socket, a
// query error, a server that went away mid-transaction -- is `MathError::distributed_error`, the
// transport-class code, and never a miss. That distinction is the honesty boundary of this module
// and it runs the opposite way to the obvious convenience: reporting a broken connection as a
// cache miss would let a run continue and silently recompute everything, which looks like it
// worked. A miss means "the table does not have this"; an error means "the table could not be
// asked". A caller that wants the former behaviour can choose it; this module will not choose it
// for them.
//
// THREAD SAFETY. `DistributedMemo` implementations must be thread-safe, and a `PGconn` is not: it
// carries one connection's protocol state and two threads sharing it corrupt each other's results.
// A small POOL of connections is therefore opened at construction and handed out under a mutex.
// The pool size is the concurrency ceiling, not a hint: a thread that finds the pool empty waits.
//
// WHAT IS NOT CLAIMED. Nothing here is transactional across more than one statement, because
// nothing needs to be: a publish is a single idempotent INSERT and a lookup is a single SELECT.
// There is no eviction, no TTL and no size cap on the table -- the table grows until somebody
// deletes from it, and that is a deployment decision rather than one this module should make
// silently. No performance claim is made anywhere: the round trip to a database is obviously
// dearer than a hash lookup, and whether memoizing is worth it depends entirely on what the task
// costs to recompute.

module;

#include <libpq-fe.h>

export module nimblecas.memo_postgres;

import std;
import nimblecas.core;
import nimblecas.memo_dist;
import nimblecas.taskdag;

export namespace nimblecas {

// A connection of libpq, closed at the end of its life.
using PgConnection = std::unique_ptr<PGconn, decltype(PQfinish)&>;

// The most connections a pool may hold, and the longest table name: PostgreSQL cuts
// identifiers at 63 bytes, and the longer index name made from the table adds nine.
inline constexpr std::size_t kMaxPostgresPool = 1024;
inline constexpr std::size_t kMaxMemoTableName = 54;

// The most bytes that a full key and its value may have together. They travel as two hexadecimal
// digits for each byte, and PostgreSQL takes and gives messages of less than 2^30 bytes.
inline constexpr std::size_t kMaxMemoBytes = std::size_t{500} << 20U;

// A `DistributedMemo` backed by a PostgreSQL table.
//
// The table is created if it does not exist, together with the unique index that makes `publish`
// idempotent. Two coordinators pointed at the same table share their results; that is the point.
class PostgresMemo final : public DistributedMemo {
  public:
    // Connects and ensures the schema. `create()` rather than a throwing constructor, for the
    // same reason as `FileMemo`: an unreachable host, bad credentials, or a database the user
    // cannot create a table in are ordinary runtime conditions, and all of them return an honest
    // error instead of a half-built object.
    //
    // `conninfo` is a libpq connection string ("host=... dbname=... user=..." or a postgresql://
    // URI). Callers are strongly advised to include `connect_timeout`, because libpq's default is
    // to wait indefinitely and a memo that hangs is worse than one that fails.
    //
    // `table` must be a plain identifier -- letters, digits and underscores, not starting with a
    // digit. It is validated rather than escaped, because it is interpolated into the DDL and the
    // only safe interpolation is one that cannot carry anything but an identifier. A value enters a
    // statement as a decimal integer or as hexadecimal digits, which cannot carry anything either.
    //
    // `pool_size` connections are opened; it is the ceiling on concurrent database work.
    // domain_error for an empty conninfo, a zero pool size or value bound, a pool above
    // kMaxPostgresPool, or a table that is no plain identifier or is over kMaxMemoTableName.
    [[nodiscard]] static auto create(std::string conninfo, std::string table = "nimblecas_memo",
                                     std::size_t pool_size = 4,
                                     std::size_t max_value_bytes = std::size_t{16} * 1024 * 1024)
        -> Result<std::unique_ptr<PostgresMemo>>;

    ~PostgresMemo() override;
    PostgresMemo(const PostgresMemo&) = delete;
    auto operator=(const PostgresMemo&) -> PostgresMemo& = delete;
    PostgresMemo(PostgresMemo&&) = delete;
    auto operator=(PostgresMemo&&) -> PostgresMemo& = delete;

    [[nodiscard]] auto name() const -> std::string_view override;

    // A hit requires the full key to match exactly; a fingerprint collision is a miss. A
    // transport failure is `distributed_error` and is NOT reported as a miss. domain_error for a
    // full key above kMaxMemoBytes.
    [[nodiscard]] auto lookup(const ContentKey& key, std::span<const std::byte> full_key)
        -> Result<std::optional<Payload>> override;

    // Idempotent: publishing the same key and full key twice keeps the first value and is not an
    // error. `domain_error` if the value exceeds `max_value_bytes`, or with the full key
    // kMaxMemoBytes.
    [[nodiscard]] auto publish(const ContentKey& key, std::span<const std::byte> full_key,
                               std::span<const std::byte> value) -> Result<void> override;

    [[nodiscard]] auto stats() const -> MemoStats override;

    // The number of rows currently in the table. Exposed for operational use -- there is no
    // eviction, so this is how a deployment finds out how large the memo has become.
    [[nodiscard]] auto row_count() -> Result<std::uint64_t>;

    // Deletes every row. Provided because a test needs a clean table and an operator needs a way
    // to reclaim the space; it is deliberately explicit rather than any kind of automatic policy.
    [[nodiscard]] auto clear() -> Result<void>;

    // Whether `table` is a plain SQL identifier. Exposed because the check is the whole reason
    // interpolating the table name is safe, and a caller may want to apply it before calling.
    [[nodiscard]] static auto is_plain_identifier(std::string_view table) noexcept -> bool;

  private:
    // Only `create()` can name the tag, so only it can construct a memo.
    struct PrivateTag {
        explicit PrivateTag() = default;
    };

  public:
    PostgresMemo(PrivateTag, std::string conninfo, std::string table,
                 std::size_t max_value_bytes);

  private:

    // One pooled connection, returned to the pool by the guard's destructor.
    class Lease;

    [[nodiscard]] auto acquire() -> Lease;

    std::string conninfo_;
    std::string table_;
    std::size_t max_value_bytes_{0};

    mutable std::mutex mutex_;
    std::condition_variable available_;
    std::vector<PgConnection> free_;  // the idle connections; a Lease holds each of the others

    mutable std::atomic<std::uint64_t> hits_{0};
    mutable std::atomic<std::uint64_t> misses_{0};
    mutable std::atomic<std::uint64_t> publishes_{0};
    mutable std::atomic<std::uint64_t> key_mismatches_{0};
    mutable std::atomic<std::uint64_t> rejected_{0};
};

}  // namespace nimblecas
