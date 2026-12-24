// Fuzz tests for nimblecas.chart_arguments (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// An interval is the same after it was written, with ends at infinity too.

import std;
import nimblecas.core;
import nimblecas.charts;
import nimblecas.library;
import nimblecas.chart_arguments;
import nimblecas.fuzz;
import nimblecas.value_fuzz;

using namespace nimblecas;
using value_fuzz::read_again;

namespace {

constexpr auto kWords = std::to_array<std::string_view>({"low", "high", "with_low", "with_high", "infinity", "-infinity", "true", "0", "1/2"});

auto same(const charts::Interval& a, const charts::Interval& b) -> bool {
    return a.low == b.low && a.high == b.high && a.with_low == b.with_low && a.with_high == b.with_high;
}
auto reads_back(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    constexpr double none = std::numeric_limits<double>::infinity();
    const double low = s.chance(0.2) ? -none : s.unit() * 1e3 - 500.0;
    const double high = s.chance(0.2) ? none : s.unit() * 1e-3;
    const bool with_low = s.chance(0.5) && std::isfinite(low);
    const bool with_high = s.chance(0.5) && std::isfinite(high);
    const charts::Interval x{low, high, with_low, with_high};
    const auto back = Conversion<charts::Interval>::from(read_again(Conversion<charts::Interval>::to(x)));
    return back && same(*back, x) ? fuzz::pass() : fuzz::Verdict{std::format("[{}, {}, {}, {}]", low, high, with_low, with_high)};
}
auto anything(std::uint64_t seed) -> fuzz::Verdict { return value_fuzz::refused_or_read<charts::Interval>(seed, kWords, same); }

}  // namespace

auto main() -> int {
    [[maybe_unused]] const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.chart_arguments", 600)
        .law("reads_back", reads_back, seeds)
        .law("anything", anything, seeds)
        .run();
}
