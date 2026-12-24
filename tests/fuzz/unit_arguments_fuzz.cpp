// Fuzz tests for nimblecas.unit_arguments (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A quantity and a unit are the same after they were written.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.units;
import nimblecas.library;
import nimblecas.library.bigrational;
import nimblecas.unit_arguments;
import nimblecas.fuzz;
import nimblecas.value_fuzz;

using namespace nimblecas;
using value_fuzz::read_again;

namespace {

constexpr auto kWords = std::to_array<std::string_view>({"3 m", "-7/2 km/h", "m^2 kg/s^3", "N m", "s^(1/2)", "degC", "1", "5 nothing", "m/", "1e30 eV"});

auto reads_back(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    constexpr auto names = std::to_array<std::string_view>({"m", "km/h", "kg m^2/s^2", "J/(mol K)", "s^(1/2)", "1"});
    const auto unit = Conversion<units::Unit>::from(Value{std::string{names.at(s.below(names.size()))}});
    if (!unit || Conversion<units::Unit>::from(read_again(Conversion<units::Unit>::to(*unit))) != unit) {
        return "a unit";
    }
    const auto n = BigRational::from_int(static_cast<std::int64_t>(s.below(200)) - 100);
    const units::Quantity x{n.divide(BigRational::from_int(1 + static_cast<std::int64_t>(s.below(9)))).value_or(n), *unit};
    const auto back = Conversion<units::Quantity>::from(read_again(Conversion<units::Quantity>::to(x)));
    return back == x ? fuzz::pass() : fuzz::Verdict{"a quantity"};
}
auto anything(std::uint64_t seed) -> fuzz::Verdict { return value_fuzz::refused_or_read<units::Quantity>(seed, kWords); }
auto any_unit(std::uint64_t seed) -> fuzz::Verdict { return value_fuzz::refused_or_read<units::Unit>(seed, kWords); }

}  // namespace

auto main() -> int {
    [[maybe_unused]] const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.unit_arguments", 600)
        .law("reads_back", reads_back, seeds)
        .law("anything", anything, seeds)
        .law("any_unit", any_unit, seeds)
        .run();
}
