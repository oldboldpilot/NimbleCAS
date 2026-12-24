// Fuzz tests for nimblecas.link_arguments (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A link is the same after it was written; anything else is refused or read.

import std;
import nimblecas.core;
import nimblecas.knots;
import nimblecas.library;
import nimblecas.link_arguments;
import nimblecas.fuzz;
import nimblecas.value_fuzz;

using namespace nimblecas;
using topology::Link;

namespace {

auto same(const Link& a, const Link& b) -> bool { return a.pd() == b.pd() && a.free_loops() == b.free_loops(); }

auto reads_back(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    const std::size_t strands = 2 + s.below(3);
    std::vector<int> word(s.below(9));
    std::ranges::generate(word, [&] {
        const int g = 1 + static_cast<int>(s.below(strands - 1));
        return s.chance(0.5) ? g : -g;
    });
    const auto braid = Conversion<Link>::from(Value{Record{{"braid", Conversion<std::vector<int>>::to(word)}, {"strands", Conversion<std::size_t>::to(strands)}}});
    return Link::from_braid(word, strands)
        .transform([&](const Link& link) -> fuzz::Verdict {
            const auto back = Conversion<Link>::from(value_fuzz::read_again(Conversion<Link>::to(link)));
            return braid && same(*braid, link) && back && same(*back, link) ? fuzz::pass() : fuzz::Verdict{"another link"};
        })
        .value_or("no link");
}
auto anything(std::uint64_t seed) -> fuzz::Verdict {
    constexpr auto kWords = std::to_array<std::string_view>({"trefoil", "braid", "strands", "crossings", "free_loops", "[1, 1, 1]", "[[1, 5, 2, 4], [3, 1, 4, 6], [5, 3, 6, 2]]", "[1, 1, 2, 2]", "3", "-2", "unknown"});
    return value_fuzz::refused_or_read<Link>(seed, kWords, same);
}

}  // namespace

auto main() -> int {
    const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.link_arguments", 600).law("reads_back", reads_back, seeds).law("anything", anything, seeds).run();
}
