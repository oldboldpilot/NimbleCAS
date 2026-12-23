// Tests for nimblecas.fractals: the dimensions log 2 / log 3 of Cantor's set and log 3 / log 2 of
// Sierpinski's triangle, and points whose membership is classical (0, -1, -2, i, 1 against M).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.planar_systems;
import nimblecas.fractals;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto dimension(TestContext& t) -> void {
    const auto cantor = similarity_dimension(std::vector<double>{1.0 / 3, 1.0 / 3});
    const double d = std::log(2.0) / std::log(3.0);
    t.expect(cantor && cantor->lower <= d + 1e-15 && d <= cantor->upper + 1e-15 && cantor->upper - cantor->lower < 1e-12,
             "Cantor");
    const auto gasket = similarity_dimension(std::vector<double>{0.5, 0.5, 0.5});
    t.expect(gasket && std::abs(gasket->lower - std::log(3.0) / std::log(2.0)) < 1e-12, "Sierpinski");
    const std::vector<AffineMap2d> thirds{{1.0 / 3, 0, 0, 1.0 / 3, 0, 0}, {1.0 / 3, 0, 0, 1.0 / 3, 2.0 / 3, 0}};
    const auto points = ifs_attractor(thirds, 1000, 7);
    t.expect(points && points->size() == 1000 &&
                 std::ranges::all_of(*points,
                                     [](const std::array<double, 2>& p) {
                                         return p[0] >= 0 && p[0] <= 1 && p[1] == 0 &&
                                                !(p[0] > 0.34 && p[0] < 0.66);
                                     }),
             "Cantor's set");
    t.expect(points == ifs_attractor(thirds, 1000, 7), "same seed");
}

auto mandelbrot(TestContext& t) -> void {
    const auto is = [](double re, double im, DynamicsVerdict v) {
        const auto m = mandelbrot_membership(re, im, 1000);
        return m && m->in_set == v;
    };
    t.expect(is(0, 0, DynamicsVerdict::proved) && is(-1, 0, DynamicsVerdict::proved) &&
                 is(-0.1, 0.6, DynamicsVerdict::proved),
             "cardioid and disc");
    t.expect(is(1, 0, DynamicsVerdict::refuted) && is(0.3, 0.6, DynamicsVerdict::refuted) &&
                 is(5, 5, DynamicsVerdict::refuted),
             "outside");
    // In the set but on its boundary or in a smaller bulb: nothing is claimed.
    t.expect(is(-2, 0, DynamicsVerdict::undecided) && is(0, 1, DynamicsVerdict::undecided) &&
                 is(0.25, 0, DynamicsVerdict::undecided) && is(-0.12, 0.75, DynamicsVerdict::undecided),
             "undecided");
}

auto julia(TestContext& t) -> void {
    const auto inside = julia_membership(0, 0, 0.5, 0.5, 100);
    t.expect(inside && inside->in_set == DynamicsVerdict::proved, "unit disc");
    const auto outside = julia_membership(0, 0, 1.01, 0, 100);
    t.expect(outside && outside->in_set == DynamicsVerdict::refuted, "outside the disc");
    const auto circle = julia_membership(0, 0, 1, 0, 100);
    t.expect(circle && circle->in_set == DynamicsVerdict::undecided, "on the circle");
}

auto errors(TestContext& t) -> void {
    t.expect(!similarity_dimension(std::vector<double>{1.0}) && !similarity_dimension(std::vector<double>{}), "ratios");
    t.expect(!ifs_attractor({}, 1, 0), "no maps");
    const std::vector<AffineMap2d> growing{{3, 0, 0, 3, 1, 1}};
    t.expect(ifs_attractor(growing, 10'000, 0) == std::unexpected(MathError::overflow), "not contracting");
    t.expect(!mandelbrot_membership(std::nan(""), 0, 1), "nan");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.fractals")
        .test("dimension and attractor", dimension)
        .test("Mandelbrot", mandelbrot)
        .test("Julia", julia)
        .test("errors", errors)
        .run();
}
