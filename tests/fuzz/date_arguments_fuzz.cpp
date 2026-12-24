// Fuzz tests for nimblecas.date_arguments (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A date is the same after it was written; a day that no calendar has is refused.

import std;
import nimblecas.core;
import nimblecas.finance;
import nimblecas.finance.date;
import nimblecas.library;
import nimblecas.date_arguments;
import nimblecas.fuzz;
import nimblecas.value_fuzz;

using namespace nimblecas;
using value_fuzz::read_again;

namespace {

constexpr auto kWords = std::to_array<std::string_view>({"2026-12-23", "2026-2-30", "2024-02-29", "1899-12-31", "2026-12", "2026-12-23-1", "-5-1-1", "99999999999-1-1"});

auto reads_back(std::int64_t year, std::int64_t month, std::int64_t day) -> fuzz::Verdict {
    constexpr auto lengths = std::to_array<std::int64_t>({31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31});
    const bool leap = (year % 4 == 0 && year % 100 != 0) || year % 400 == 0;
    const bool real = month >= 1 && month <= 12 && day >= 1 && day <= lengths.at(static_cast<std::size_t>(std::clamp<std::int64_t>(month - 1, 0, 11))) + (month == 2 && leap ? 1 : 0);
    const auto date = Conversion<finance::Date>::from(Value{std::format("{}-{}-{}", year, month, day)});
    if (date.has_value() != real) {
        return real ? "refused" : "read";
    }
    return !date || Conversion<finance::Date>::from(read_again(Conversion<finance::Date>::to(*date))) == date ? fuzz::pass() : fuzz::Verdict{"another date"};
}
auto anything(std::uint64_t seed) -> fuzz::Verdict { return value_fuzz::refused_or_read<finance::Date>(seed, kWords); }

}  // namespace

auto main() -> int {
    [[maybe_unused]] const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.date_arguments", 600)
        .law("reads_back", reads_back, fuzz::integers(1850, 2450), fuzz::integers(0, 13), fuzz::integers(0, 32))
        .law("anything", anything, seeds)
        .run();
}
