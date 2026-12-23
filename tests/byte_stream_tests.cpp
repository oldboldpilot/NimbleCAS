// Tests for nimblecas.byte_stream.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.byte_stream;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Bytes = std::vector<std::byte>;
constexpr std::int64_t kLowest = std::numeric_limits<std::int64_t>::min();

auto bytes_of(std::initializer_list<int> values) -> Bytes {
    Bytes out;
    std::ranges::transform(values, std::back_inserter(out), [](int v) { return static_cast<std::byte>(v); });
    return out;
}

auto layout(TestContext& t) -> void {
    Bytes out;
    append_u64(out, 0x0102030405060708ULL);
    t.expect(out == bytes_of({8, 7, 6, 5, 4, 3, 2, 1}), "the lowest byte comes first");
    append_i64(out, -2);
    t.expect(out.size() == 16 && std::ranges::equal(out | std::views::drop(8), bytes_of({254, 255, 255, 255, 255, 255, 255, 255})), "two's complement");
    t.expect_eq(little_endian(little_endian(0x0102030405060708ULL)), 0x0102030405060708ULL, "little_endian is its own inverse");
}
auto reading_back(TestContext& t) -> void {
    Bytes out;
    append_u64(out, 77);
    append_u64(out, 3);
    append_i64s(out, std::array<std::int64_t, 3>{1, -1, kLowest});
    append_u64(out, 3);
    append_text(out, "a\xff ");
    ByteReader in{out, 77};
    t.expect(in.i64s() == std::vector<std::int64_t>{1, -1, kLowest}, "the integers");
    t.expect_eq(in.text(), std::string{"a\xff "}, "the text");
    t.expect(in.good() && in.finish(5) == Result<int>{5}, "all was read");
}
auto refusals(TestContext& t) -> void {
    const auto refused = [&](const Result<int>& result, std::string_view what) { t.expect_error(result, MathError::syntax_error, what); };
    Bytes one;
    append_u64(one, 9);
    refused(ByteReader(one, 8).finish(0), "another mark");
    refused(ByteReader(std::span{one}.first(7), 9).finish(0), "a mark that is cut off");
    refused(ByteReader(one).finish(0), "bytes that are left");
    ByteReader beyond{one};
    t.expect_eq(beyond.u64(), 9ULL, "the number that is there");
    t.expect_eq(beyond.u64(), 0ULL, "0 after the end");
    refused(beyond.finish(0), "read beyond the end");
}
// Lengths that no memory could hold.
auto corrupt_lengths(TestContext& t) -> void {
    for (const std::uint64_t huge : {std::uint64_t{1}, std::uint64_t{1} << 61U, std::numeric_limits<std::uint64_t>::max()}) {
        Bytes length;
        append_u64(length, huge);
        ByteReader integers{length};
        t.expect(integers.i64s().empty() && !integers.good(), "no integers are left for this length");
        ByteReader characters{length};
        t.expect(characters.text().empty() && !characters.good(), "no characters are left for this length");
        ByteReader items{length};
        t.expect(items.count(0) == 0 && !items.good(), "items without a width are refused");
    }
}
auto after_a_failure(TestContext& t) -> void {
    Bytes two;
    append_i64s(two, std::array<std::int64_t, 2>{1, 2});
    ByteReader failed{two};
    failed.require(true);
    t.expect_eq(failed.i64(), std::int64_t{1}, "a condition that holds changes nothing");
    failed.require(false);
    t.expect_eq(failed.i64(), std::int64_t{0}, "nothing is read after a refusal");
    t.expect_error(failed.finish(0), MathError::syntax_error, "the refusal is reported");
    std::array<std::int64_t, 3> slots{7, 7, 7};
    ByteReader few{two};
    few.read(slots);
    t.expect(slots == std::array<std::int64_t, 3>{} && !few.good(), "three slots for two integers");
}

}  // namespace

auto main() -> int {
    return TestSuite{"nimblecas.byte_stream"}
        .test("layout", layout)
        .test("reading_back", reading_back)
        .test("refusals", refusals)
        .test("corrupt_lengths", corrupt_lengths)
        .test("after_a_failure", after_a_failure)
        .run();
}
