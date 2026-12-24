// Implementation of nimblecas.memo_postgres.
// @author Olumuyiwa Oluwasanmi

module;
#include <libpq-fe.h>

module nimblecas.memo_postgres;

import std;
import nimblecas.core;
import nimblecas.memo_dist;
import nimblecas.taskdag;

namespace nimblecas {

class PostgresMemo::Lease {
  public:
    Lease(PostgresMemo& owner, PgConnection connection)
        : owner_(owner), connection_(std::move(connection)) {}
    // Returning a connection to the pool must not throw: this is a destructor, and an escaping
    // exception here terminates the process. `free_` is reserved to the pool size at construction
    // and can never hold more connections than that, so the push_back below writes into memory
    // that already exists: it cannot allocate and cannot reach the length check the analyser is
    // following. The diagnostic is attached to the destructor, so the suppression belongs on the
    // line before it.
    // NOLINTNEXTLINE(bugprone-exception-escape)
    ~Lease() {
        if (connection_) {  // empty after a move
            {
                const std::lock_guard<std::mutex> lock(owner_.get().mutex_);
                owner_.get().free_.push_back(std::move(connection_));
            }
            owner_.get().available_.notify_one();
        }
    }
    Lease(const Lease&) = delete;
    auto operator=(const Lease&) -> Lease& = delete;
    Lease(Lease&&) noexcept = default;
    auto operator=(Lease&&) -> Lease& = delete;

    [[nodiscard]] auto connection() const noexcept -> const PgConnection& { return connection_; }

  private:
    std::reference_wrapper<PostgresMemo> owner_;
    PgConnection connection_;
};

namespace {

// A libpq result, always cleared. PGresult is a C allocation and every early return below would
// otherwise leak it.
using PgResult = std::unique_ptr<PGresult, decltype(PQclear)&>;

constexpr std::string_view kDigits = "0123456789abcdef";

// As PostgreSQL writes it with encode(..., 'hex').
[[nodiscard]] auto hex(std::span<const std::byte> bytes) -> std::string {
    std::string out;
    out.reserve(2 * bytes.size());
    for (const std::byte b : bytes) {
        out += kDigits.at(std::to_integer<std::size_t>(b >> 4));
        out += kDigits.at(std::to_integer<std::size_t>(b & std::byte{0x0f}));
    }
    return out;
}

[[nodiscard]] auto unhex(std::string_view text) -> std::optional<Payload> {
    if (text.size() % 2 != 0 || text.find_first_not_of(kDigits) != std::string_view::npos) {
        return std::nullopt;
    }
    Payload out;
    out.reserve(text.size() / 2);
    for (; !text.empty(); text.remove_prefix(2)) {
        out.push_back(static_cast<std::byte>(16 * kDigits.find(text.front()) + kDigits.find(text.at(1))));
    }
    return out;
}

[[nodiscard]] auto execute(const PgConnection& connection, const std::string& sql) -> PgResult {
    return PgResult{PQexec(connection.get(), sql.c_str()), PQclear};
}

// The bytes of one field, valid while `result` lives; nullopt outside the result, which is where
// libpq has no value to give.
[[nodiscard]] auto field(const PgResult& result, int row, int column)
    -> std::optional<std::string_view> {
    if (row < 0 || row >= PQntuples(result.get()) || column < 0 ||
        column >= PQnfields(result.get())) {
        return std::nullopt;
    }
    const int length = PQgetlength(result.get(), row, column);
    if (length < 0) {
        return std::nullopt;
    }
    return std::string_view{PQgetvalue(result.get(), row, column),
                            static_cast<std::size_t>(length)};
}

// The two halves of a ContentKey as BIGINTs. Postgres has no unsigned 64-bit type, so each half
// travels as its two's-complement bit pattern reinterpreted as a signed value -- a total,
// reversible mapping, and the only one that does not lose a bit. The column is an index, never
// something to do arithmetic on, so the sign it appears to have does not matter.
[[nodiscard]] auto as_signed(std::uint64_t v) noexcept -> std::int64_t {
    return static_cast<std::int64_t>(v);
}

}  // namespace

auto PostgresMemo::is_plain_identifier(std::string_view table) noexcept -> bool {
    if (table.empty() || table.size() > 63) {  // Postgres truncates identifiers past 63 bytes
        return false;
    }
    const char first = table.front();
    const bool first_ok = (first >= 'a' && first <= 'z') || (first >= 'A' && first <= 'Z') ||
                          first == '_';
    if (!first_ok) {
        return false;
    }
    return std::ranges::all_of(table, [](char c) {
        return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') ||
               c == '_';
    });
}

PostgresMemo::PostgresMemo(PrivateTag, std::string conninfo, std::string table,
                           std::size_t max_value_bytes)
    : conninfo_(std::move(conninfo)), table_(std::move(table)), max_value_bytes_(max_value_bytes) {}

PostgresMemo::~PostgresMemo() = default;

auto PostgresMemo::acquire() -> Lease {
    std::unique_lock<std::mutex> lock(mutex_);
    available_.wait(lock, [this] { return !free_.empty(); });
    PgConnection connection = std::move(free_.back());
    free_.pop_back();
    lock.unlock();
    // A connection can die between leases -- the server restarts, an idle timeout fires, a
    // network blip drops the socket -- and libpq does not reconnect on its own. Without this,
    // the Lease destructor would hand the dead connection straight back to the pool and that
    // slot would return `distributed_error` for every future lease, turning a transient blip
    // into permanent loss of 1/pool_size of the capacity. PQreset reuses the stored parameters,
    // so a failure here simply leaves the connection bad and the caller gets an honest
    // transport error from the query it was about to run.
    if (PQstatus(connection.get()) != CONNECTION_OK) {
        PQreset(connection.get());
    }
    return Lease{*this, std::move(connection)};
}

auto PostgresMemo::create(std::string conninfo, std::string table, std::size_t pool_size,
                          std::size_t max_value_bytes)
    -> Result<std::unique_ptr<PostgresMemo>> {
    using Ret = std::unique_ptr<PostgresMemo>;
    if (conninfo.empty() || pool_size == 0 || max_value_bytes == 0) {
        return make_error<Ret>(MathError::domain_error);
    }
    // A longer name would have both index names cut to one, leaving publish without its unique
    // index; a wild pool size would fail to allocate.
    if (pool_size > kMaxPostgresPool || table.size() > kMaxMemoTableName) {
        return make_error<Ret>(MathError::domain_error);
    }
    if (!is_plain_identifier(table)) {
        // Refused rather than quoted. A table name that needs escaping is a name this module
        // will not interpolate, and interpolation is unavoidable for DDL.
        return make_error<Ret>(MathError::domain_error);
    }

    auto memo = std::make_unique<PostgresMemo>(PrivateTag{}, std::move(conninfo),
                                               std::move(table), max_value_bytes);

    // Reserved BEFORE anything is opened, and load-bearing rather than an optimisation: the
    // Lease destructor returns a connection by pushing here, and a destructor that allocates is
    // a destructor that can terminate the process.
    memo->free_.reserve(pool_size);

    for ([[maybe_unused]] const auto i : std::views::iota(std::size_t{0}, pool_size)) {
        PgConnection connection{PQconnectdb(memo->conninfo_.c_str()), PQfinish};
        // Connections already opened are closed when `memo` goes out of scope, so a partial pool
        // never leaks.
        if (!connection || PQstatus(connection.get()) != CONNECTION_OK) {
            return make_error<Ret>(MathError::distributed_error);
        }
        memo->free_.push_back(std::move(connection));
    }

    // The schema. The unique index is what makes `publish` idempotent: it is on the fingerprint
    // plus a DIGEST of the full key rather than the full key itself, because a btree entry has a
    // size limit and a full key is arbitrarily long.
    //
    // `IF NOT EXISTS` is NOT atomic against concurrent DDL -- the existence check and the
    // catalogue insert are separate, so two coordinators starting simultaneously can still
    // collide on pg_class and one of them gets a duplicate-object error. That is a real race and
    // not a hypothetical, so it is retried once: by the time the retry runs the other party has
    // finished and `IF NOT EXISTS` finds the objects present. If it fails twice the error is
    // reported honestly rather than papered over.
    const std::string ddl = std::format(
        "CREATE TABLE IF NOT EXISTS {} ("
        "  key_hi BIGINT NOT NULL,"
        "  key_lo BIGINT NOT NULL,"
        "  full_key BYTEA NOT NULL,"
        "  value BYTEA NOT NULL,"
        "  created TIMESTAMPTZ NOT NULL DEFAULT now()"
        "); "
        "CREATE INDEX IF NOT EXISTS {}_key_idx ON {} (key_hi, key_lo); "
        "CREATE UNIQUE INDEX IF NOT EXISTS {}_uniq_idx ON {} (key_hi, key_lo, md5(full_key));",
        memo->table_, memo->table_, memo->table_, memo->table_, memo->table_);

    const auto succeeded = [](const PgResult& result) {
        return result && PQresultStatus(result.get()) == PGRES_COMMAND_OK;
    };
    {
        const Lease lease = memo->acquire();
        if (!succeeded(execute(lease.connection(), ddl)) &&
            !succeeded(execute(lease.connection(), ddl))) {
            return make_error<Ret>(MathError::distributed_error);
        }
    }
    return memo;
}

auto PostgresMemo::name() const -> std::string_view { return "postgres_memo"; }

auto PostgresMemo::lookup(const ContentKey& key, std::span<const std::byte> full_key)
    -> Result<std::optional<Payload>> {
    using Ret = std::optional<Payload>;
    if (full_key.size() > kMaxMemoBytes) {
        return make_error<Ret>(MathError::domain_error);
    }
    const std::string wanted_key = hex(full_key);
    const auto lease = acquire();
    // Selected by FINGERPRINT, then verified here byte for byte.
    //
    // Matching the full key in the WHERE clause would also be correct -- a colliding row would
    // not match and the result would be a miss -- but it would make a collision and an absent
    // row the same empty result set, and `key_mismatches` could then only ever be a guess. The
    // fingerprint is an index; the full key decides; and doing the deciding here is what lets
    // the counter mean what the other backends make it mean. A fingerprint normally selects
    // exactly one row, so this fetches no more than the other formulation would.
    const std::string sql =
        std::format("SELECT encode(full_key, 'hex'), encode(value, 'hex') FROM {} "
                    "WHERE key_hi = '{}'::bigint AND key_lo = '{}'::bigint",
                    table_, as_signed(key.hi), as_signed(key.lo));

    const PgResult res = execute(lease.connection(), sql);
    if (!res || PQresultStatus(res.get()) != PGRES_TUPLES_OK) {
        // A failed query is NOT a miss. Reporting it as one would let a run continue and quietly
        // recompute everything while looking healthy.
        return make_error<Ret>(MathError::distributed_error);
    }
    const int rows = PQntuples(res.get());
    bool saw_fingerprint = false;
    for (const int r : std::views::iota(0, rows)) {
        const auto stored_key = field(res, r, 0);
        if (!stored_key) {
            return make_error<Ret>(MathError::distributed_error);
        }
        saw_fingerprint = true;
        if (*stored_key != wanted_key) {
            continue;  // the fingerprint collided; this row is somebody else's
        }
        auto stored_value = field(res, r, 1).and_then(unhex);
        if (!stored_value) {
            return make_error<Ret>(MathError::distributed_error);
        }
        hits_.fetch_add(1, std::memory_order_relaxed);
        return stored_value;
    }
    // Nothing matched. If rows existed under this fingerprint, every one of them belonged to a
    // different key -- which is the collision case, and it is still a MISS.
    if (saw_fingerprint) {
        key_mismatches_.fetch_add(1, std::memory_order_relaxed);
    }
    misses_.fetch_add(1, std::memory_order_relaxed);
    return Ret{std::nullopt};
}

auto PostgresMemo::publish(const ContentKey& key, std::span<const std::byte> full_key,
                           std::span<const std::byte> value) -> Result<void> {
    if (value.size() > max_value_bytes_ || full_key.size() > kMaxMemoBytes ||
        value.size() > kMaxMemoBytes - full_key.size()) {
        rejected_.fetch_add(1, std::memory_order_relaxed);
        return make_error<void>(MathError::domain_error);
    }
    // ON CONFLICT DO NOTHING against the unique index: publishing the same result twice, which
    // two workers racing on the same task will do, keeps the first row and is not an error.
    const std::string sql = std::format(
        "INSERT INTO {} (key_hi, key_lo, full_key, value) VALUES "
        "('{}'::bigint, '{}'::bigint, decode('{}', 'hex'), decode('{}', 'hex')) "
        "ON CONFLICT DO NOTHING",
        table_, as_signed(key.hi), as_signed(key.lo), hex(full_key), hex(value));
    const auto lease = acquire();
    const PgResult res = execute(lease.connection(), sql);
    if (!res || PQresultStatus(res.get()) != PGRES_COMMAND_OK) {
        return make_error<void>(MathError::distributed_error);
    }
    // A row that was not inserted means an entry for this fingerprint AND this full key already
    // existed: two workers raced on the same task and both published. That is the idempotent
    // case and is counted as an ordinary publish -- it is emphatically not a key mismatch, since
    // a genuine collision carries a different full key, hence a different digest, and inserts a
    // row of its own.
    publishes_.fetch_add(1, std::memory_order_relaxed);
    return {};
}

auto PostgresMemo::stats() const -> MemoStats {
    return MemoStats{.hits = hits_.load(std::memory_order_relaxed),
                     .misses = misses_.load(std::memory_order_relaxed),
                     .publishes = publishes_.load(std::memory_order_relaxed),
                     .key_mismatches = key_mismatches_.load(std::memory_order_relaxed),
                     .rejected = rejected_.load(std::memory_order_relaxed)};
}

auto PostgresMemo::row_count() -> Result<std::uint64_t> {
    const auto lease = acquire();
    const std::string sql = std::format("SELECT count(*) FROM {}", table_);
    const PgResult res = execute(lease.connection(), sql);
    if (!res || PQresultStatus(res.get()) != PGRES_TUPLES_OK || PQntuples(res.get()) != 1) {
        return make_error<std::uint64_t>(MathError::distributed_error);
    }
    const auto text = field(res, 0, 0);
    if (!text) {
        return make_error<std::uint64_t>(MathError::distributed_error);
    }
    std::uint64_t out = 0;
    const auto [ec, used] = parse_number(*text, out);
    // The standard defines from_chars success as a VALUE-INITIALISED error code, and std::errc
    // has no zero-valued enumerator to name, so testing for it must construct one. That is the
    // correct idiom rather than an accidental default-initialised enum.
    // NOLINTNEXTLINE(bugprone-invalid-enum-default-initialization)
    const bool parsed_ok = ec == std::errc{};
    if (!parsed_ok || used != text->size()) {
        return make_error<std::uint64_t>(MathError::distributed_error);
    }
    return out;
}

auto PostgresMemo::clear() -> Result<void> {
    const auto lease = acquire();
    const std::string sql = std::format("DELETE FROM {}", table_);
    const PgResult res = execute(lease.connection(), sql);
    if (!res || PQresultStatus(res.get()) != PGRES_COMMAND_OK) {
        return make_error<void>(MathError::distributed_error);
    }
    return {};
}

}  // namespace nimblecas
