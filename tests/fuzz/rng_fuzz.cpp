// Fuzz tests for nimblecas.rng (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The counter core against a second Threefry-2x64 written from the paper, which is first held
// against the published test vectors; the mixer against its inverse; the draws against the range,
// the order and the frequencies they promise.

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.fuzz;

using namespace nimblecas;
using fuzz::Verdict;

namespace {

using Word = std::uint64_t;
using Block = std::array<Word, 2>;

[[nodiscard]] auto word(std::int64_t v) -> Word { return static_cast<Word>(v); }
[[nodiscard]] auto holds(bool right, std::string_view what) -> Verdict { return right ? fuzz::pass() : Verdict{std::string(what)}; }

// Threefry-2x64 with 20 rounds: Salmon, Moraes, Dror and Shaw (2011), table 2.
[[nodiscard]] auto threefry(Block x, const Block& key) -> Block {
    constexpr std::array<int, 8> turns{16, 42, 12, 31, 16, 32, 24, 21};
    const std::array<Word, 3> k{key[0], key[1], 0x1BD11BDAA9FC1A22U ^ key[0] ^ key[1]};
    x = {x[0] + k[0], x[1] + k[1]};
    for (std::size_t round = 1; round <= 20; ++round) {
        const Word sum = x[0] + x[1];
        x = {sum, std::rotl(x[1], turns.at((round - 1) % 8)) ^ sum};
        if (round % 4 == 0) {
            const std::size_t s = round / 4;
            x = {x[0] + k.at(s % 3), x[1] + k.at((s + 1) % 3) + s};
        }
    }
    return x;
}
[[nodiscard]] auto reference_is_right() -> bool {
    constexpr Word ones = ~Word{0};
    return threefry({0, 0}, {0, 0}) == Block{0xc2b6e3a8c2c69865U, 0x6f81ed42f350084dU} &&
           threefry({ones, ones}, {ones, ones}) == Block{0xe02cb7c4d95d277aU, 0xd06633d0893b8b68U} &&
           threefry({0x243f6a8885a308d3U, 0x13198a2e03707344U}, {0xa4093822299f31d0U, 0x082efa98ec4e6c89U}) == Block{0x263c7d30bb0f0af1U, 0x56be8361d3311526U};
}
auto counter_law(std::int64_t key, std::int64_t counter) -> Verdict {
    static const bool right = reference_is_right();
    const Block b = threefry({word(counter), 0}, {word(key), splitmix64(word(key))});
    return holds(right, "the reference of this test").or_else([&] { return holds(counter_u64(word(key), word(counter)) == (b[0] ^ b[1]), "another value than Threefry"); });
}
auto batch_law(std::int64_t key, std::int64_t base, std::int64_t size) -> Verdict {
    std::vector<Word> out(static_cast<std::size_t>(size) + 2, 7);
    counter_u64_batch(word(key), word(base), std::span{out}.subspan(1, static_cast<std::size_t>(size)));
    for (std::size_t i = 0; i < static_cast<std::size_t>(size); ++i) {
        if (out.at(i + 1) != counter_u64(word(key), word(base) + i)) {
            return std::format("element {}", i);
        }
    }
    return holds(out.front() == 7 && out.back() == 7, "wrote beside its range");
}

// x ^ (x >> n) undone.
[[nodiscard]] auto unshift(Word y, unsigned n) -> Word {
    Word x = y;
    for (unsigned done = n; done < 64; done += n) {
        x = y ^ (x >> n);
    }
    return x;
}
[[nodiscard]] auto inverse_of(Word odd) -> Word {
    Word x = odd;  // Newton's iteration doubles the right bits
    for (int i = 0; i < 6; ++i) {
        x *= 2 - odd * x;
    }
    return x;
}
auto mixer_law(std::int64_t v) -> Verdict {
    const Word x = word(v);
    Word y = unshift(splitmix64(x), 31);
    y = unshift(y * inverse_of(0x94D049BB133111EBU), 27);
    y = unshift(y * inverse_of(0xBF58476D1CE4E5B9U), 30);
    static_assert(splitmix64(0) == 0xe220a8397b1dcdafU);  // the first value of the published generator
    return holds(y - 0x9E3779B97F4A7C15U == x, "not the inverse");
}

// --- Draws -------------------------------------------------------------------

auto unit_law(std::int64_t bits) -> Verdict {
    const double u = uniform_unit(word(bits));
    return holds(u >= 0.0 && u < 1.0 && static_cast<Word>(std::ldexp(u, 53)) == word(bits) >> 11U, "not the leading 53 bits");
}
auto double_law(std::int64_t bits, double lo, double hi) -> Verdict {
    const auto r = uniform_double(word(bits), lo, hi);
    if (std::isnan(lo) || std::isnan(hi) || hi < lo || !std::isfinite(hi - lo)) {
        return holds(!r.has_value(), "a value for no range");
    }
    return r.transform([&](double v) { return holds(v >= lo && (v < hi || lo == hi), std::format("{} is not in the range", v)); }).value_or("refused");
}
auto int_law(std::int64_t bits, std::int64_t lo, std::int64_t hi) -> Verdict {
    const auto r = uniform_int(word(bits), lo, hi);
    if (hi < lo) {
        return holds(r == std::unexpected(MathError::domain_error), "a value for no range");
    }
    return r.transform([&](std::int64_t v) {
        const Word offset = word(v) - word(lo);
        const Word width = word(hi) - word(lo) + 1;  // 0 for all 64 bits
        return holds(v >= lo && v <= hi && (width == 0 ? word(v) == word(bits) : (word(bits) - offset) % width == 0), "not the remainder");
    }).value_or("refused");
}
// Pearson's statistic of n draws in k equal cells has mean k - 1 and variance 2 (k - 1).
[[nodiscard]] auto even(const std::vector<int>& counts, double n) -> bool {
    const auto cells = static_cast<double>(counts.size());
    double sum = 0.0;
    for (const int c : counts) {
        const double off = c - n / cells;
        sum += off * off * cells / n;
    }
    return std::abs(sum - (cells - 1.0)) < 7.0 * std::sqrt(2.0 * (cells - 1.0)) + 12.0;
}
auto frequency_law(std::int64_t seed, std::int64_t cells) -> Verdict {
    Rng rng = Rng::seeded(word(seed));
    const auto k = static_cast<std::size_t>(cells);
    std::vector<int> whole(k);
    std::vector<int> real(k);
    std::vector<int> pairs(k);
    std::vector<int> children(k);
    for (int i = 0; i < 4000; ++i) {
        const auto cell = [&](double u) { return static_cast<std::size_t>(u * static_cast<double>(cells)); };
        whole.at(static_cast<std::size_t>(rng.next_int(-5, cells - 6).value_or(cells) + 5)) += 1;
        const double u = rng.next_double(2.0, 4.0).value_or(9.0) / 2.0 - 1.0;
        real.at(cell(u)) += 1;
        // The sum of two draws modulo 1 is even only when they do not depend on each other.
        const double sum = u + rng.next_unit();
        pairs.at(cell(sum - std::floor(sum))) += 1;
        Rng child = rng.split(static_cast<Word>(i));
        children.at(cell(child.next_unit())) += 1;
    }
    return holds(even(whole, 4000), "integers").or_else([&] { return holds(even(real, 4000), "real numbers"); }).or_else([&] { return holds(even(pairs, 4000), "neighbouring draws"); }).or_else([&] {
        return holds(even(children, 4000), "first draws of the children");
    });
}
// The stream is the counter core walked in order, whatever draws from it.
auto stream_law(std::int64_t seed, std::int64_t skip, std::int64_t fill, std::int64_t index) -> Verdict {
    Rng rng = Rng::seeded(word(seed));
    const Word key = rng.key();
    if (key != splitmix64(word(seed)) || rng.counter() != 0) {
        return "the start";
    }
    for (std::int64_t i = 0; i < skip; ++i) {
        if (rng.next_u64() != counter_u64(key, word(i))) {
            return "next_u64";
        }
    }
    std::vector<Word> block(static_cast<std::size_t>(fill));
    rng.fill_u64(block);
    for (std::size_t i = 0; i < block.size(); ++i) {
        if (block.at(i) != counter_u64(key, word(skip) + i)) {
            return "fill_u64";
        }
    }
    const Word at = word(skip) + word(fill);
    Rng child = rng.split(word(index));
    Rng twin = rng.split(word(index));
    Rng other = rng.split(word(index) + 1);
    const bool apart = child.key() == twin.key() && child.next_u64() == twin.next_u64() && child.key() != other.key() && child.key() != key && twin.counter() == 1;
    const bool draws = rng.counter() == at && rng.next_unit() == uniform_unit(counter_u64(key, at)) && rng.next_double(-3.0, 5.0) == uniform_double(counter_u64(key, at + 1), -3.0, 5.0) &&
                       rng.next_int(-3, 50) == uniform_int(counter_u64(key, at + 2), -3, 50) && rng.counter() == at + 3;
    return holds(apart, "children").or_else([&] { return holds(draws, "the draws"); });
}

}  // namespace

auto main() -> int {
    using Limits = std::numeric_limits<std::int64_t>;
    const auto any = fuzz::mixed(fuzz::integers(Limits::min(), Limits::max()), fuzz::integers(-3, 3), 0.2);
    const auto size = fuzz::integers(0, 40);
    // Ranges of a few steps of a double, where rounding could reach the end.
    const auto narrow = fuzz::one_of(std::vector<double>{1.0, std::nextafter(1.0, 2.0), std::nextafter(std::nextafter(1.0, 2.0), 2.0), 1.0 + 1e-15, 0.0, 5e-324, 1e-323, 1e16, 1e16 + 2.0});
    const auto real = fuzz::mixed(fuzz::any_real(), narrow, 0.6);
    return fuzz::Suite("fuzz: nimblecas.rng", 1000)
        .function("splitmix64", mixer_law, any)
        .function("counter_u64", counter_law, any, any)
        .function("counter_u64_batch", batch_law, any, any, size)
        .function("uniform_unit", unit_law, any)
        .function("uniform_double", double_law, any, real, real)
        .function("uniform_int", int_law, any, any, any)
        .function("seeded", stream_law, any, size, size, any)
        .function("next_u64", stream_law, any, size, size, any)
        .function("fill_u64", stream_law, any, size, size, any)
        .function("split", stream_law, any, size, size, any)
        .function("key", stream_law, any, size, size, any)
        .function("counter", stream_law, any, size, size, any)
        .function("next_unit", frequency_law, any, fuzz::integers(2, 40))
        .function("next_double", frequency_law, any, fuzz::integers(2, 40))
        .function("next_int", frequency_law, any, fuzz::integers(2, 40))
        .run();
}
