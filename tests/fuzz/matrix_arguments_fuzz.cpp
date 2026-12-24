// Fuzz tests for nimblecas.matrix_arguments (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A matrix is the same after it was written.

import std;
import nimblecas.core;
import nimblecas.statbase;
import nimblecas.library;
import nimblecas.matrix_arguments;
import nimblecas.fuzz;
import nimblecas.value_fuzz;

using namespace nimblecas;
using value_fuzz::read_again;

namespace {

constexpr auto kWords = std::to_array<std::string_view>({"1", "1/3", "x", "[1, 2]", "[[1, 2], [3, 4]]", "[]"});

auto rows_of(fuzz::Source& s) -> std::vector<std::vector<double>> {
    const std::size_t columns = 1 + s.below(4);
    std::vector<std::vector<double>> rows(1 + s.below(4), std::vector<double>(columns));
    for (double& v : rows | std::views::join) {
        v = (s.unit() - 0.5) * (s.chance(0.2) ? 1e200 : 10.0);
    }
    return rows;
}

auto reads_back(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    return RealMatrix::from_rows(rows_of(s))
        .transform([](const RealMatrix& m) {
            return Conversion<RealMatrix>::from(read_again(Conversion<RealMatrix>::to(m))) == m ? fuzz::pass() : fuzz::Verdict{"another matrix"};
        })
        .value_or("no matrix");
}
auto anything(std::uint64_t seed) -> fuzz::Verdict { return value_fuzz::refused_or_read<RealMatrix>(seed, kWords); }

}  // namespace

auto main() -> int {
    [[maybe_unused]] const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.matrix_arguments", 600)
        .law("reads_back", reads_back, seeds)
        .law("anything", anything, seeds)
        .run();
}
