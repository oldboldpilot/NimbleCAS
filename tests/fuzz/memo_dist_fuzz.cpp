// Fuzz tests for nimblecas.memo_dist (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Both tables are compared with a std::map that takes the same operations: the first value
// published for a key is the value served. A log that is cut or has a byte changed may forget,
// but may never serve another value.

import std;
import nimblecas.core;
import nimblecas.fuzz;
import nimblecas.memo_dist;
import nimblecas.taskdag;

using namespace nimblecas;

namespace {

using Codes = std::vector<std::int64_t>;
using Model = std::map<Payload, Payload>;

auto bytes(std::int64_t code, std::size_t length) -> Payload {
    Payload out;
    for (std::size_t i = 0; i < length; ++i) {
        out.push_back(static_cast<std::byte>((static_cast<std::size_t>(code) + i * 7) & 0xFFU));
    }
    return out;
}

// A small set of keys, so that they meet again; some share a fingerprint given by the caller.
auto key_of(std::int64_t code) -> Payload {
    return bytes(code % 6, static_cast<std::size_t>(code % 6));
}
auto fingerprint(std::int64_t code) -> ContentKey {
    return code % 6 > 3 ? ContentKey{1, 2} : content_key(key_of(code));
}

// Nothing here may throw: an escaping exception opens a dialog on Windows.
auto temporary_directory() -> std::filesystem::path {
    std::error_code error;
    return std::filesystem::temp_directory_path(error);
}

class Scratch {
public:
    explicit Scratch(std::uint64_t tag)
        : path_(temporary_directory() /
                std::format("nimblecas_memo_fuzz_{}_{}.log",
                            std::chrono::steady_clock::now().time_since_epoch().count(), tag)) {
        remove();
    }
    Scratch(const Scratch&) = delete;
    auto operator=(const Scratch&) -> Scratch& = delete;
    Scratch(Scratch&&) = delete;
    auto operator=(Scratch&&) -> Scratch& = delete;
    ~Scratch() { remove(); }
    [[nodiscard]] auto path() const -> const std::filesystem::path& { return path_; }

private:
    auto remove() const -> void {
        std::error_code ignored;
        std::filesystem::remove(path_, ignored);
    }
    std::filesystem::path path_;
};

// Publishes and looks up as the codes say. False when the table and the model part.
auto drive(DistributedMemo& memo, Model& model, const Codes& codes, std::size_t max_value)
    -> bool {
    for (const std::int64_t code : codes) {
        const Payload key = key_of(code);
        const ContentKey fp = fingerprint(code);
        if (code / 6 % 2 == 0) {
            const Payload value = bytes(code / 12, static_cast<std::size_t>(code / 12 % 9));
            if (!memo.publish(fp, key, value)) {
                return false;
            }
            if (value.size() <= max_value) {
                model.try_emplace(key, value);
            }
        } else {
            const auto got = memo.lookup(fp, key);
            const auto want = model.find(key);
            if (!got || got->has_value() != (want != model.end()) ||
                (*got && **got != want->second)) {
                return false;
            }
        }
    }
    return true;
}

auto in_process(const Codes& codes, std::size_t shards, std::size_t max_value)
    -> fuzz::Verdict {
    InProcessMemo memo(shards, 1000, max_value);
    Model model;
    const std::size_t lookups = static_cast<std::size_t>(
        std::ranges::count_if(codes, [](std::int64_t c) { return c / 6 % 2 != 0; }));
    if (!drive(memo, model, codes, max_value)) {
        return "differs from the model";
    }
    const MemoStats s = memo.stats();
    return memo.size() == model.size() && s.hits + s.misses == lookups && s == memo.stats()
               ? fuzz::pass()
               : fuzz::Verdict{"counts"};
}

auto reopened(const Codes& first, const Codes& second, std::size_t max_value)
    -> fuzz::Verdict {
    const Scratch scratch{first.size()};
    Model model;
    {
        auto memo = FileMemo::create(scratch.path());
        if (!memo || !drive(**memo, model, first, 64)) {
            return "first run";
        }
    }
    // A smaller bound hides the long values and keeps them.
    {
        auto small = FileMemo::create(scratch.path(), max_value);
        if (!small || (*small)->log_was_damaged()) {
            return "reopened with a smaller bound";
        }
        for (const auto& [key, value] : model) {
            std::int64_t code = 0;
            while (key_of(code) != key) {
                ++code;
            }
            const auto got = (*small)->lookup(fingerprint(code), key);
            if (!got || got->has_value() != (value.size() <= max_value)) {
                return "the bound";
            }
        }
    }
    auto memo = FileMemo::create(scratch.path());
    if (!memo || (*memo)->log_was_damaged() || (*memo)->size() != model.size()) {
        return "not all came back";
    }
    return drive(**memo, model, second, 16 * 1024 * 1024) ? fuzz::pass()
                                                          : fuzz::Verdict{"after reopening"};
}

auto damaged(const Codes& codes, std::size_t at, std::int64_t change, bool cut)
    -> fuzz::Verdict {
    const Scratch scratch{at};
    Model model;
    std::uintmax_t length = 0;
    {
        auto memo = FileMemo::create(scratch.path());
        if (!memo || !drive(**memo, model, codes, 64)) {
            return "first run";
        }
        length = (*memo)->good_prefix_bytes();
    }
    if (length == 0) {
        return fuzz::skip();
    }
    const std::uintmax_t where = at % length;
    if (cut) {
        std::error_code error;
        std::filesystem::resize_file(scratch.path(), where, error);
        if (error) {
            return "the log could not be cut";
        }
    } else {
        std::fstream file(scratch.path(), std::ios::binary | std::ios::in | std::ios::out);
        file.seekg(static_cast<std::streamoff>(where));
        const int old = file.get();
        file.seekp(static_cast<std::streamoff>(where));
        file.put(static_cast<char>(old ^ static_cast<int>(change % 255 + 1)));
    }
    auto memo = FileMemo::create(scratch.path());
    if (!memo) {
        // Only a log whose very start is changed is taken for another file.
        return !cut && where < 4 ? fuzz::pass() : fuzz::Verdict{"refused"};
    }
    for (std::int64_t code = 0; code < 6; ++code) {
        const Payload key = key_of(code);
        const auto got = (*memo)->lookup(fingerprint(code), key);
        const auto want = model.find(key);
        if (!got || (*got && (want == model.end() || **got != want->second))) {
            return std::format("wrong value after damage at {}", where);
        }
    }
    return fuzz::pass();
}

// A file that is not a log is refused and left alone.
auto foreign(const std::string& text) -> fuzz::Verdict {
    const Scratch scratch{text.size()};
    std::ofstream(scratch.path(), std::ios::binary) << text;
    const std::string magic = "NCMR";
    const bool may_be_log =
        magic.starts_with(text.substr(0, std::min(text.size(), magic.size())));
    const auto memo = FileMemo::create(scratch.path());
    if (memo.has_value() != may_be_log) {
        return "accepted or refused wrongly";
    }
    std::error_code error;
    return may_be_log || std::filesystem::file_size(scratch.path(), error) == text.size()
               ? fuzz::pass()
               : fuzz::Verdict{"the file was changed"};
}

auto keys(const std::string& a, const std::string& b) -> fuzz::Verdict {
    const auto of = [](const std::string& s) { return content_key(std::as_bytes(std::span{s})); };
    const ContentKey x = of(a);
    const ContentKey y = of(b);
    const std::string hex = to_hex(x);
    return hex.size() == 32 && (x == y) == (a == b) && ((x <=> y) == 0) == (x == y) &&
                   (hex == to_hex(y)) == (x == y)
               ? fuzz::pass()
               : fuzz::Verdict{hex};
}

auto statuses(int status) -> fuzz::Verdict {
    return is_memoizable_status(status) == (status == 0 || status == 1)
               ? fuzz::pass()
               : fuzz::Verdict{std::to_string(status)};
}

auto table(std::size_t shards, std::size_t entries, std::size_t max_value, const std::string& s)
    -> Result<std::size_t> {
    InProcessMemo memo(shards, entries, max_value);
    const auto value = std::as_bytes(std::span{s});
    const auto published = memo.publish(content_key(value), value, value);
    const auto found = memo.lookup(content_key(value), value);
    if (!published || !found) {
        return make_error<std::size_t>(MathError::domain_error);
    }
    return memo.size() + (memo.name() == "in_process" ? 1 : 0) +
           static_cast<std::size_t>(memo.stats().rejected);
}

auto file_table(const std::string& s, std::size_t max_value) -> Result<std::size_t> {
    const Scratch scratch{s.size() + 1};
    return FileMemo::create(scratch.path(), max_value).and_then([&](const auto& memo) -> Result<std::size_t> {
        DistributedMemo& table = *memo;
        const auto value = std::as_bytes(std::span{s});
        const auto published = table.publish(content_key(value), value, value);
        const auto found = table.lookup(content_key(value), value);
        if (!published || !found) {
            return make_error<std::size_t>(MathError::domain_error);
        }
        return (memo)->size() + table.name().size() +
               static_cast<std::size_t>(table.stats().publishes) +
               static_cast<std::size_t>((memo)->good_prefix_bytes()) +
               static_cast<std::size_t>((memo)->log_was_damaged());
    });
}

}  // namespace

auto main() -> int {
    const auto codes = fuzz::vectors_of(fuzz::integers(0, 1199), 0, 20);
    const auto size = fuzz::mapped(fuzz::integers(0, 80),
                                   [](std::int64_t v) { return static_cast<std::size_t>(v); });
    const auto any_size = fuzz::mixed(size, fuzz::Arbitrary<std::size_t>::make(), 0.3);
    const auto text = fuzz::one_of(std::vector<std::string>{
        "", "N", "NC", "NCMR", "NCMRx", "Nope", "a longer text that is not a log", "x"});
    return fuzz::Suite("fuzz: nimblecas.memo_dist", 100)
        .function("content_key",
                  [](const std::string& s) {
                      return content_key(std::as_bytes(std::span{s})).lo;
                  },
                  text)
        .function("to_hex",
                  [](std::uint64_t hi, std::uint64_t lo) { return to_hex({hi, lo}); },
                  fuzz::Arbitrary<std::uint64_t>::make(),
                  fuzz::Arbitrary<std::uint64_t>::make())
        .function("is_memoizable_status", is_memoizable_status, fuzz::Arbitrary<int>::make())
        .function("InProcessMemo", table, any_size, any_size, any_size, text)
        .function("FileMemo", file_table, text, any_size)
        .law("keys", keys, text, text)
        .law("statuses", statuses, fuzz::Arbitrary<int>::make())
        .law("in_process", in_process, codes, any_size, size)
        .law("reopened", reopened, codes, codes, size)
        .law("damaged", damaged, codes, any_size, fuzz::integers(0, 1000),
             fuzz::Arbitrary<bool>::make())
        .law("foreign", foreign, text)
        .run();
}
