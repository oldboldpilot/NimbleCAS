// Fuzz tests for nimblecas.root_arguments (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A sum of square roots is the same after it was written.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.root_sums;
import nimblecas.library;
import nimblecas.library.bigrational;
import nimblecas.root_arguments;
import nimblecas.fuzz;
import nimblecas.value_fuzz;

using namespace nimblecas;
using value_fuzz::read_again;

namespace {

constexpr auto kWords = std::to_array<std::string_view>({"1/2 + sqrt(5)/2", "sqrt(2)", "sqrt(sqrt(2))", "1/(sqrt(3) - 1)", "sqrt(-1)", "x", "sqrt(8)^2", "1/0", "2^(1/2)"});

auto reads_back(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    RootSum sum = RootSum::from_int(static_cast<std::int64_t>(s.below(11)) - 5);
    for (std::uint64_t k = s.below(3); k > 0; --k) {
        const auto under = BigRational::from_int(static_cast<std::int64_t>(s.below(31)));
        const auto factor = BigRational::from_int(static_cast<std::int64_t>(s.below(11)) - 5);
        sum = sum.add(RootSum::root_of(under).value_or(RootSum{}).scale(factor));
    }
    return Conversion<RootSum>::from(read_again(Conversion<RootSum>::to(sum))) == sum ? fuzz::pass() : fuzz::Verdict{sum.to_string()};
}
auto anything(std::uint64_t seed) -> fuzz::Verdict { return value_fuzz::refused_or_read<RootSum>(seed, kWords); }

}  // namespace

auto main() -> int {
    [[maybe_unused]] const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.root_arguments", 600)
        .law("reads_back", reads_back, seeds)
        .law("anything", anything, seeds)
        .run();
}
