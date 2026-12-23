// Integers and text in a sequence of bytes, for the payloads that one process writes and another reads.
// Integers have 64 bits, little-endian on every machine; signed ones are their two's complement.
// @author Olumuyiwa Oluwasanmi

export module nimblecas.byte_stream;

import std;
import nimblecas.core;

export namespace nimblecas {

// The bodies are here so that the calls in the loops over a payload are inlined.

[[nodiscard]] constexpr auto little_endian(std::uint64_t v) -> std::uint64_t {
    return std::endian::native == std::endian::little ? v : std::byteswap(v);
}

constexpr auto append_u64(std::vector<std::byte>& out, std::uint64_t v) -> void {
    out.append_range(std::bit_cast<std::array<std::byte, 8>>(little_endian(v)));
}
constexpr auto append_i64(std::vector<std::byte>& out, std::int64_t v) -> void { append_u64(out, std::bit_cast<std::uint64_t>(v)); }

// The integers one after the other, without their number.
constexpr auto append_i64s(std::vector<std::byte>& out, std::span<const std::int64_t> values) -> void {
    for (const std::int64_t v : values) {
        append_i64(out, v);
    }
}
// The characters, without their number.
constexpr auto append_text(std::vector<std::byte>& out, std::string_view text) -> void {
    out.append_range(text | std::views::transform([](char c) { return static_cast<std::byte>(c); }));
}

// Reads such bytes in order. Once something is missing or was refused, every further read gives 0 or
// nothing, and finish reports syntax_error: the check of each single read is left to the end. No read goes
// beyond the bytes, and a number of items is accepted only if the bytes that are left can hold them, so
// a corrupt length costs no memory.
class ByteReader {
public:
    constexpr explicit ByteReader(std::span<const std::byte> bytes) : rest_(bytes) {}
    // The bytes have to begin with this mark.
    constexpr ByteReader(std::span<const std::byte> bytes, std::uint64_t mark) : rest_(bytes) { require(u64() == mark); }

    [[nodiscard]] constexpr auto u64() -> std::uint64_t {
        if (rest_.size() < 8) {
            require(false);
            return 0;
        }
        std::array<std::byte, 8> raw{};
        std::ranges::copy(rest_.first<8>(), raw.begin());
        rest_ = rest_.subspan(8);
        return little_endian(std::bit_cast<std::uint64_t>(raw));
    }
    [[nodiscard]] constexpr auto i64() -> std::int64_t { return std::bit_cast<std::int64_t>(u64()); }
    // A number of items of at least `width` bytes each.
    [[nodiscard]] constexpr auto count(std::size_t width) -> std::size_t {
        const std::uint64_t n = u64();
        require(width > 0 && n <= rest_.size() / std::max(width, std::size_t{1}));
        return failed_ ? 0 : static_cast<std::size_t>(n);
    }
    // As many integers as there are slots; zeros when there are fewer.
    constexpr auto read(std::span<std::int64_t> slots) -> void {
        require(slots.size() <= rest_.size() / 8);
        std::ranges::generate(slots, [this] { return i64(); });
    }
    // A number of integers and the integers.
    [[nodiscard]] constexpr auto i64s() -> std::vector<std::int64_t> {
        std::vector<std::int64_t> out(count(8));
        read(out);
        return out;
    }
    // A number of characters and the characters.
    [[nodiscard]] constexpr auto text() -> std::string {
        const std::size_t n = count(1);
        const auto characters = rest_.first(n) | std::views::transform([](std::byte b) { return static_cast<char>(b); });
        rest_ = rest_.subspan(n);
        return {characters.begin(), characters.end()};
    }

    // What the bytes say has to be true.
    constexpr auto require(bool condition) -> void {
        if (!condition) {
            failed_ = true;
            rest_ = {};
        }
    }
    [[nodiscard]] constexpr auto good() const -> bool { return !failed_; }
    // The value made from the bytes; syntax_error after a failure or when bytes are left.
    template <typename T>
    [[nodiscard]] constexpr auto finish(T value) const -> Result<T> {
        return failed_ || !rest_.empty() ? make_error<T>(MathError::syntax_error) : Result<T>{std::move(value)};
    }

private:
    std::span<const std::byte> rest_;
    bool failed_ = false;
};

}  // namespace nimblecas
