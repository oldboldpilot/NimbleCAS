// Fuzz tests for nimblecas.solid_arguments (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A solid is the same after it was written.

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.root_sums;
import nimblecas.space_geometry;
import nimblecas.polyhedra;
import nimblecas.library;
import nimblecas.library.bigrational;
import nimblecas.solid_arguments;
import nimblecas.fuzz;
import nimblecas.value_fuzz;

using namespace nimblecas;
using value_fuzz::read_again;

namespace {

constexpr auto kWords = std::to_array<std::string_view>({"corners", "faces", "cube", "octahedron", "x", "y", "z", "[0, 1, 2]", "[[0, 0, 0], [1, 0, 0]]", "[]", "sqrt(2)"});

auto reads_back(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const auto kind = static_cast<geometry::UniformSolid>(s.below(5));
    return geometry::uniform_solid(kind)
        .transform([&](geometry::Polyhedron solid) {
            const auto factor = BigRational::from_int(1 + static_cast<std::int64_t>(s.below(9)));
            for (auto& corner : solid.corners) {
                corner.x = corner.x.scale(factor);
            }
            return Conversion<geometry::Polyhedron>::from(read_again(Conversion<geometry::Polyhedron>::to(solid))) == solid ? fuzz::pass() : fuzz::Verdict{"another solid"};
        })
        .value_or("no solid");
}
auto anything(std::uint64_t seed) -> fuzz::Verdict { return value_fuzz::refused_or_read<geometry::Polyhedron>(seed, kWords); }

}  // namespace

auto main() -> int {
    [[maybe_unused]] const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.solid_arguments", 600)
        .law("reads_back", reads_back, seeds)
        .law("anything", anything, seeds)
        .run();
}
