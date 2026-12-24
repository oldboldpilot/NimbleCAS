// Fuzz tests for nimblecas.color_arguments (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A colour is the same after it was written, and in hexadecimal digits of either case.

import std;
import nimblecas.core;
import nimblecas.graphics;
import nimblecas.library;
import nimblecas.color_arguments;
import nimblecas.fuzz;
import nimblecas.value_fuzz;

using namespace nimblecas;
using value_fuzz::read_again;

namespace {

constexpr auto kWords = std::to_array<std::string_view>({"red", "\"#1f77b4\"", "#1F77b4", "#12345", "#1234567", "#12345g", "grey", "nocolour"});

auto reads_back(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto part = [&] { return static_cast<std::uint8_t>(s.below(256)); };
    const graphics::Color all{part(), part(), part(), part()};
    const graphics::Color opaque{all.r, all.g, all.b, 255};
    const bool good = Conversion<graphics::Color>::from(read_again(Conversion<graphics::Color>::to(all))) == all &&
                      Conversion<graphics::Color>::from(Value{std::format("#{:02x}{:02X}{:02x}", all.r, all.g, all.b)}) == opaque;
    return good ? fuzz::pass() : fuzz::Verdict{"another colour"};
}
auto anything(std::uint64_t seed) -> fuzz::Verdict { return value_fuzz::refused_or_read<graphics::Color>(seed, kWords); }

}  // namespace

auto main() -> int {
    [[maybe_unused]] const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.color_arguments", 600)
        .law("reads_back", reads_back, seeds)
        .law("anything", anything, seeds)
        .run();
}
