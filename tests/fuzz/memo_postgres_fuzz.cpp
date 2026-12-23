// Fuzz tests for nimblecas.memo_postgres (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// What needs no server always runs: the argument checks, identifier validation against its
// definition, and that an unreachable server is an error. The comparison of the table with a
// std::map needs NIMBLECAS_POSTGRES_DSN; without it that law is skipped and the run says so.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.memo_dist;
import nimblecas.memo_postgres;
import nimblecas.taskdag;

using namespace nimblecas;

namespace {

// Nothing listens on port 1.
const std::string kNoServer = "host=127.0.0.1 port=1 connect_timeout=2";

auto server() -> std::optional<std::string> {
    static const auto found = [] {
        auto dsn = environment_variable("NIMBLECAS_POSTGRES_DSN");
        return dsn && dsn->empty() ? std::optional<std::string>{} : dsn;
    }();
    return found;
}

auto identifier(const std::string& s) -> fuzz::Verdict {
    const auto letter = [](char c) {
        return (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || c == '_';
    };
    const bool want = !s.empty() && s.size() <= 63 && letter(s.front()) &&
                      std::ranges::all_of(s, [&](char c) {
                          return letter(c) || (c >= '0' && c <= '9');
                      });
    return PostgresMemo::is_plain_identifier(s) == want ? fuzz::pass() : fuzz::Verdict{s};
}

// With no server every call ends in an error: a bad argument is domain_error, and a good one
// is distributed_error.
auto refused(const std::string& table, std::size_t pool, std::size_t max_value)
    -> fuzz::Verdict {
    const bool good = pool >= 1 && pool <= kMaxPostgresPool && max_value >= 1 &&
                      table.size() <= kMaxMemoTableName &&
                      PostgresMemo::is_plain_identifier(table);
    // One connection attempt is enough to see the transport error.
    const auto memo = PostgresMemo::create(kNoServer, table, pool, max_value);
    const auto want = good ? MathError::distributed_error : MathError::domain_error;
    return !memo && memo.error() == want ? fuzz::pass() : fuzz::Verdict{"create"};
}

// One table, one run: the calls of a PostgresMemo, or why there are none.
auto session(const std::string& conninfo, const std::string& payload) -> Result<std::string> {
    auto memo = PostgresMemo::create(conninfo, "nimblecas_memo_fuzz", 2, 4096);
    if (!memo) {
        return make_error<std::string>(memo.error());
    }
    PostgresMemo& table = **memo;
    const auto bytes = std::as_bytes(std::span{payload});
    const ContentKey key = content_key(bytes);
    if (const auto cleared = table.clear(); !cleared) {
        return make_error<std::string>(cleared.error());
    }
    const auto published = table.publish(key, bytes, bytes);
    const auto again = table.publish(key, bytes, bytes);
    const auto found = table.lookup(key, bytes);
    const auto rows = table.row_count();
    if (!published || !again || !found || !rows) {
        return make_error<std::string>(MathError::distributed_error);
    }
    const bool same = *found && std::ranges::equal(**found, bytes);
    const MemoStats s = table.stats();
    return std::format("{} {} {} {}", table.name(), same, *rows, s.hits);
}

auto live(const std::string& payload) -> fuzz::Verdict {
    const auto dsn = server();
    if (!dsn) {
        return fuzz::skip();
    }
    const auto got = session(*dsn, payload);
    return got && *got == "postgres_memo true 1 1" ? fuzz::pass() : fuzz::Verdict{"live table"};
}

// libpq accepts an empty handle and closes nothing. Live connections are closed by the
// sessions above.
auto close_nothing(std::size_t n) -> std::size_t {
    for (std::size_t i = 0; i < n % 3; ++i) {
        const PgConnection connection{};
        PgConnectionCloser{}.operator()(connection.get());
    }
    return n % 3;
}

}  // namespace

auto main() -> int {
    if (!server()) {
        std::println("memo_postgres_fuzz: NIMBLECAS_POSTGRES_DSN is not set; the tests against "
                     "a live server are SKIPPED");
    }
    const auto names = fuzz::one_of(std::vector<std::string>{
        "", "memo", "_m1", "1m", "m;drop table x", "m m", "m\"", std::string(54, 'a'),
        std::string(55, 'a'), std::string(64, 'a'), "Memo_9"});
    const auto size = fuzz::mapped(fuzz::integers(0, 3),
                                   [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto any_size = fuzz::mixed(size, fuzz::Arbitrary<std::size_t>::make(), 0.3);
    const auto payloads = fuzz::one_of(std::vector<std::string>{"", "a", "abc", "0123456789"});
    fuzz::Suite suite("fuzz: nimblecas.memo_postgres", 20);
    suite
        .function("PostgresMemo",
                  [](const std::string& payload) { return session(kNoServer, payload).has_value(); },
                  payloads)
        .function("is_plain_identifier",
                  [](const std::string& s) { return PostgresMemo::is_plain_identifier(s); }, names)
        .function("PgConnectionCloser", close_nothing, any_size)
        .law("identifier", identifier, names)
        .law("refused", refused, names, any_size, any_size);
    if (server()) {
        suite.law("live", live, payloads);
    }
    return suite.run();
}
