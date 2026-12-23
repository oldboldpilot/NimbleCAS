// Tests for nimblecas.conley_morse on the logistic map, whose recurrent set is known: for
// r = 2.5 the fixed points 0 (repelling) and 0.6 (attracting); for r = 3.2 the points 0, 1 - 1/r
// and the two-cycle ((r + 1) +- sqrt((r - 3) (r + 1))) / (2 r).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.conley_morse;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Vec = std::vector<double>;
using Sizes = std::vector<std::size_t>;

auto holds(const MorseDecomposition& m, double x, std::size_t n) -> bool {
    const auto box = static_cast<std::size_t>(x * static_cast<double>(n));
    return std::ranges::any_of(m.sets, [box](const MorseSet& s) { return std::ranges::binary_search(s.boxes, box); });
}

auto logistic(TestContext& t) -> void {
    const auto m = morse_decomposition(logistic_enclosure(2.5), Vec{0}, Vec{1}, Sizes{1024});
    t.expect(m.has_value(), "decomposition");
    if (m) {
        t.expect(holds(*m, 0.0, 1024) && holds(*m, 0.6, 1024) && !holds(*m, 0.3, 1024), "what is covered");
        // Every set is at one of the two fixed points. Near 0.6 the grid also keeps a pair of
        // boxes that swap, which holds no recurrent point: an outer approximation may do that.
        t.expect(std::ranges::all_of(m->sets,
                                     [](const MorseSet& s) {
                                         return std::ranges::all_of(s.boxes, [](std::size_t b) {
                                             return b == 0 || (b >= 612 && b <= 616);
                                         });
                                     }),
                 "nothing elsewhere");
        const auto number = [&m](std::size_t box) {
            std::size_t k = 0;
            while (k < m->sets.size() && !std::ranges::binary_search(m->sets[k].boxes, box)) {
                ++k;
            }
            return k;
        };
        const std::size_t zero = number(0);
        const std::size_t sink = number(614);
        t.expect(std::ranges::find(m->order, std::pair{zero, sink}) != m->order.end(), "from 0 to 0.6");
        t.expect(std::ranges::none_of(m->order, [sink](const auto& e) { return e.first == sink; }), "0.6 is last");
    }
    const auto two = morse_decomposition(logistic_enclosure(3.2), Vec{0}, Vec{1}, Sizes{4096});
    const double root = std::sqrt(0.2 * 4.2);
    t.expect(two && holds(*two, (4.2 + root) / 6.4, 4096) && holds(*two, (4.2 - root) / 6.4, 4096) &&
                 holds(*two, 1 - 1 / 3.2, 4096) && holds(*two, 0.0, 4096) && !holds(*two, 0.2, 4096),
             "the cycle and the fixed points at 3.2");
}

auto henon(TestContext& t) -> void {
    const auto m = morse_decomposition(henon_enclosure(1.4, 0.3), Vec{-2, -0.6}, Vec{2, 0.6}, Sizes{128, 128});
    t.expect(m && !m->sets.empty(), "Henon");
    if (m) {
        // The saddle fixed point in the attractor.
        const double x = (-0.7 + std::sqrt(0.49 + 5.6)) / 2.8;
        const auto column = static_cast<std::size_t>((x + 2) / 4 * 128);
        const auto row = static_cast<std::size_t>((0.3 * x + 0.6) / 1.2 * 128);
        const std::size_t box = row * 128 + column;
        t.expect(std::ranges::any_of(m->sets,
                                     [box](const MorseSet& s) { return std::ranges::binary_search(s.boxes, box); }),
                 "holds the fixed point");
    }
}

auto errors(TestContext& t) -> void {
    const auto map = logistic_enclosure(2);
    t.expect(!morse_decomposition(map, Vec{1}, Vec{0}, Sizes{4}), "empty domain");
    t.expect(!morse_decomposition(map, Vec{0}, Vec{1}, Sizes{0}), "no boxes");
    t.expect(morse_decomposition(map, Vec{0}, Vec{1}, Sizes{1'000'000}) == std::unexpected(MathError::not_implemented), "big");
    t.expect(!morse_decomposition(map, Vec{0, 0}, Vec{1, 1}, Sizes{2, 2}), "wrong dimension");
    // A map that leaves the domain has nothing recurrent in it.
    const BoxEnclosure away = [](std::span<const double>, std::span<const double>, std::span<double> l,
                                 std::span<double> h) -> Result<void> {
        l.front() = 5;
        h.front() = 6;
        return {};
    };
    const auto none = morse_decomposition(away, Vec{0}, Vec{1}, Sizes{8});
    t.expect(none && none->sets.empty() && none->order.empty(), "escapes");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.conley_morse")
        .test("logistic", logistic)
        .test("Henon", henon)
        .test("errors", errors)
        .run();
}
