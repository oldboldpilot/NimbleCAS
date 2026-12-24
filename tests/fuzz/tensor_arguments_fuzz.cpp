// Fuzz tests for nimblecas.tensor_arguments (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// A tensor is the same after it was written.

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.tensor_algebra;
import nimblecas.library;
import nimblecas.library.symbolic;
import nimblecas.tensor_arguments;
import nimblecas.fuzz;
import nimblecas.value_fuzz;

using namespace nimblecas;
using value_fuzz::read_again;

namespace {

constexpr auto kWords = std::to_array<std::string_view>({"coordinates", "positions", "components", "up", "down", "t", "[t, x]", "[up]", "[]", "[1, x]"});

auto same(const Tensor& a, const Tensor& b) -> bool {
    return a.coords() == b.coords() && a.positions() == b.positions() &&
           std::ranges::equal(a.components(), b.components(), [](const Expr& x, const Expr& y) { return x.to_string() == y.to_string(); });
}
auto reads_back(std::uint64_t seed) -> fuzz::Verdict {
    fuzz::Source s(seed);
    std::vector<std::string> coordinates{"t", "x", "y"};
    coordinates.resize(1 + s.below(3));
    std::vector<Position> places(s.below(4));
    std::ranges::generate(places, [&] { return s.chance(0.5) ? Position::up : Position::down; });
    std::size_t count = 1;
    for (std::size_t i = 0; i < places.size(); ++i) {
        count *= coordinates.size();
    }
    std::vector<Expr> components(count, Expr::integer(0));
    std::ranges::generate(components, [&] { return s.chance(0.5) ? Expr::symbol("t") : Expr::integer(static_cast<std::int64_t>(s.below(19)) - 9); });
    return Tensor::make(coordinates, places, components)
        .transform([](const Tensor& t) {
            const auto back = Conversion<Tensor>::from(read_again(Conversion<Tensor>::to(t)));
            return back && same(*back, t) ? fuzz::pass() : fuzz::Verdict{"another tensor"};
        })
        .value_or("no tensor");
}
auto anything(std::uint64_t seed) -> fuzz::Verdict { return value_fuzz::refused_or_read<Tensor>(seed, kWords, same); }

}  // namespace

auto main() -> int {
    [[maybe_unused]] const auto seeds = fuzz::Arbitrary<std::uint64_t>::make();
    return fuzz::Suite("fuzz: nimblecas.tensor_arguments", 600)
        .law("reads_back", reads_back, seeds)
        .law("anything", anything, seeds)
        .run();
}
