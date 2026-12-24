// Fuzz tests for nimblecas.byte_stream (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// What was written is read back, and no bytes whatever make the reader read beyond them.

import std;
import nimblecas.core;
import nimblecas.byte_stream;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Bytes = std::vector<std::byte>;
using i64 = std::int64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

auto written(const std::vector<i64>& values, const std::string& text) -> Bytes {
    Bytes out;
    append_u64(out, values.size());
    append_i64s(out, values);
    append_u64(out, text.size());
    append_text(out, text);
    append_i64(out, -1);
    return out;
}
auto round_trip(const std::vector<i64>& values, const std::string& text) -> fuzz::Verdict {
    const Bytes bytes = written(values, text);
    ByteReader in{bytes};
    const bool same = in.i64s() == values && in.text() == text && in.i64() == -1;
    return holds(same && in.good() && in.finish(1).has_value() && bytes.size() == 8 * values.size() + text.size() + 24, "read something else than was written");
}
// One byte per place, the lowest first.
auto places(i64 v) -> fuzz::Verdict {
    Bytes out;
    append_i64(out, v);
    std::uint64_t rest = std::bit_cast<std::uint64_t>(v);
    for (const std::byte b : out) {
        if (std::to_integer<std::uint64_t>(b) != rest % 256) {
            return "a byte in the wrong place";
        }
        rest /= 256;
    }
    ByteReader in{out};
    return holds(out.size() == 8 && rest == 0 && in.u64() == std::bit_cast<std::uint64_t>(v) && little_endian(little_endian(7)) == 7, "the number did not come back");
}
// A prefix is refused, and so is anything with a byte changed so that a length is too large.
auto cut(const std::vector<i64>& values, const std::string& text, i64 place) -> fuzz::Verdict {
    const Bytes bytes = written(values, text);
    ByteReader in{std::span{bytes}.first(static_cast<std::size_t>(place) % bytes.size())};
    const auto numbers = in.i64s();
    const auto characters = in.text();
    const i64 last = in.i64();
    return holds(!in.good() && last == 0 && !in.finish(1) && numbers.size() <= values.size() && characters.size() <= text.size(), "accepted a part");
}
auto arbitrary_bytes(const std::vector<i64>& raw, i64 width) -> fuzz::Verdict {
    Bytes bytes;
    std::ranges::transform(raw, std::back_inserter(bytes), [](i64 v) { return static_cast<std::byte>(v); });
    ByteReader in{bytes, 0};
    const std::size_t n = in.count(static_cast<std::size_t>(width));
    std::vector<i64> slots(n);
    in.read(slots);
    in.require(n % 2 == 0);
    const auto text = in.text();
    return holds(n <= bytes.size() && text.size() <= bytes.size(), "more than there are bytes");
}

}  // namespace

auto main() -> int {
    const auto numbers = fuzz::vectors_of(fuzz::Arbitrary<i64>::make(), 0, 20);
    return fuzz::Suite("fuzz: nimblecas.byte_stream")
        .law("round_trip", round_trip, numbers, fuzz::any_string(40))
        .law("places", places, fuzz::Arbitrary<i64>::make())
        .law("cut", cut, numbers, fuzz::any_string(40), fuzz::integers(0, 1000))
        .law("arbitrary_bytes", arbitrary_bytes, fuzz::vectors_of(fuzz::mixed(fuzz::integers(0, 3), fuzz::integers(0, 255), 0.1), 0, 80), fuzz::integers(0, 9))
        .excluded("little_endian", "law places")
        .excluded("append_u64", "law round_trip")
        .excluded("append_i64", "law places")
        .excluded("append_i64s", "law round_trip")
        .excluded("append_text", "law round_trip")
        .run();
}
