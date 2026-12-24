// Tests for nimblecas.certified_roots against zeros in closed form; that of cos(x) = x is from mpmath.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.certified_roots;
import nimblecas.core;
import nimblecas.interval_arithmetic;
import nimblecas.testing;

using namespace nimblecas;
using std::numbers::pi;
using testing::TestContext;
using testing::TestSuite;
using Complex = std::complex<double>;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

auto show(const std::vector<RootBox>& boxes) -> std::string {
    std::string text;
    for (const auto& x : boxes | std::views::join) {
        text += std::format("[{}, {}] ", x.lower(), x.upper());
    }
    return text;
}
// Exactly these zeros, each to about 1e-14, and nothing undecided.
auto exactly(TestContext& t, const Result<EnclosedRoots>& r, const std::vector<std::vector<double>>& zeros, std::string_view what)
    -> void {
    bool right = r && r->undecided.empty() && r->proved.size() == zeros.size();
    if (right) {
        for (const auto& [box, zero] : std::views::zip(r->proved, zeros)) {
            for (const auto& [x, z] : std::views::zip(box, zero)) {
                // The reference is a double next to the zero.
                const double slack = 1e-15 * std::max(1.0, std::abs(z));
                right = right && x.width() <= 20.0 * slack && x.lower() <= z + slack && z - slack <= x.upper();
            }
        }
    }
    t.expect(right, r ? std::format("{}: proved {}undecided {}", what, show(r->proved), show(r->undecided)) : std::format("{}: refused", what));
}

auto one_variable(TestContext& t) -> void {
    exactly(t, enclose_roots([](const EnclosedJet& x) { return enclose_cos(x) - x; }, {-10.0, 10.0}), {{0.73908513321516064}}, "cos x = x");
    exactly(t, enclose_roots([](const EnclosedJet& x) { return enclose_sin(x); }, {-10.0, 10.0}),
            {{-3.0 * pi}, {-2.0 * pi}, {-pi}, {0.0}, {pi}, {2.0 * pi}, {3.0 * pi}}, "sin");
    exactly(t, enclose_roots([](const EnclosedJet& x) { return enclose_square(x) - 2.0; }, {-3.0, 3.0}),
            {{-std::numbers::sqrt2}, {std::numbers::sqrt2}}, "x^2 = 2");
    exactly(t, enclose_roots([](const EnclosedJet& x) { return enclose_power(x, 3) - x; }, {-2.0, 2.0}), {{-1.0}, {0.0}, {1.0}}, "x^3 = x");
    exactly(t, enclose_roots([](const EnclosedJet& x) { return enclose_exp(x) + 1.0; }, {-100.0, 100.0}), {}, "no zero");
    exactly(t, enclose_roots([](const EnclosedJet& x) { return x; }, {0.0, 1.0}), {{0.0}}, "at an end");
    exactly(t, enclose_roots([](const EnclosedJet& x) { return (x - 1.0) * (x - 1.0009765625); }, {0.0, 2.0}), {{1.0}, {1.0009765625}},
            "two zeros 1/1024 apart");
    // sin(1/x) has zeros at 1/(k pi).
    const auto many = enclose_roots([](const EnclosedJet& x) { return enclose_sin(EnclosedJet{1.0} / x); }, {0.01, 1.0});
    t.expect(many && many->proved.size() == 31 && many->undecided.empty(), "31 zeros of sin(1/x)");
}
auto not_simple(TestContext& t) -> void {
    const auto twice = enclose_roots([](const EnclosedJet& x) { return enclose_square(x - 0.5) * (x - 2.0); }, {-3.0, 3.0});
    t.expect(twice && twice->proved.size() == 1 && twice->proved.front().front().contains(2.0) && twice->undecided.size() == 1 &&
                 twice->undecided.front().front().contains(0.5) && twice->undecided.front().front().width() < 1e-4,
             "a double zero is undecided");
    const auto pole = enclose_roots([](const EnclosedJet& x) { return EnclosedJet{1.0} / x; }, {-1.0, 1.0});
    t.expect(pole && pole->proved.empty() && pole->undecided.size() == 1 && pole->undecided.front().front().contains(0.0), "a pole is no zero");
    const auto edge = enclose_roots([](const EnclosedJet& x) { return enclose_sqrt(x) - 1.0; }, {-1.0, 4.0}, {.width = 1e-3});
    t.expect(edge && edge->proved.size() == 1 && edge->proved.front().front().contains(1.0), "beside points without a value");
}
auto systems(TestContext& t) -> void {
    // x^2 + y^2 = 4 and x y = 1: x + y = +-sqrt(6), x - y = +-sqrt(2)
    const double p = 0.5 * (std::sqrt(6.0) + std::sqrt(2.0));
    const double q = 0.5 * (std::sqrt(6.0) - std::sqrt(2.0));
    exactly(t, enclose_solutions([](std::span<const EnclosedJet> x) {
                return std::vector{enclose_square(x[0]) + enclose_square(x[1]) - 4.0, x[0] * x[1] - 1.0}; },
                {{-5.0, 5.0}, {-5.0, 5.0}}), {{-p, -q}, {-q, -p}, {q, p}, {p, q}}, "a circle and a hyperbola");
    exactly(t, enclose_solutions([](std::span<const EnclosedJet> x) {
                return std::vector{enclose_square(x[0]) - x[1] - 1.0, enclose_square(x[1]) - x[2] - 1.0, enclose_square(x[2]) - 1.0}; },
                {{0.1, 5.0}, {0.1, 5.0}, {0.1, 5.0}}), {{std::sqrt(1.0 + std::numbers::sqrt2), std::numbers::sqrt2, 1.0}}, "a chain of quadratics");
    exactly(t, enclose_solutions([](std::span<const EnclosedJet> x) {
                return std::vector{2.0 * x[0] + x[1] - 3.0, EnclosedJet{1.0}}; }, {{0.0, 1.0}, {0.0, 1.0}}), {}, "an equation 1 = 0");
}
auto discs(TestContext& t) -> void {
    const auto cube = polynomial_root_discs(std::vector<Complex>{-1.0, 0.0, 0.0, 1.0});
    t.expect(cube && cube->size() == 3 && std::ranges::all_of(*cube, [](const RootDisc& d) { return d.count == 1 && d.radius < 1e-14; }) &&
                 std::abs(cube->back().centre - 1.0) <= cube->back().radius, "z^3 = 1");
    // z^2 (z - 1)^2 (z + 2) = 2 z^2 - 3 z^3 + z^5
    const auto repeated = polynomial_root_discs(std::vector<Complex>{0.0, 0.0, 2.0, -3.0, 0.0, 1.0, 0.0});
    t.expect(repeated && repeated->size() == 3, "three discs");
    if (repeated && repeated->size() == 3) {
        const auto& d = *repeated;
        t.expect(d[0].count == 1 && std::abs(d[0].centre + 2.0) <= d[0].radius && d[0].radius < 1e-13, "the zero -2");
        t.expect(d[1].count == 2 && d[1].centre == Complex{} && d[1].radius == 0.0, "the double zero 0");
        t.expect(d[2].count == 2 && std::abs(d[2].centre - 1.0) <= d[2].radius && d[2].radius < 1e-5, "the double zero 1");
    }
    // Zeros at -3 + 6i, 3 + 6i, 6i and 4i, whose values underflow.
    // (z + 3i)^4 (z - 3 - 2i)^3: every disc holds as many of its zeros as it says.
    const auto two = polynomial_root_discs(std::vector<Complex>{{729.0, -3726.0}, {-3753.0, 1944.0}, {2673.0, 378.0}, {-825.0, -864.0}, {63.0, 350.0}, {33.0, -72.0}, {-9.0, 6.0}, 1.0});
    const auto held = [](const RootDisc& d) { return (std::abs(d.centre - Complex{0.0, -3.0}) <= d.radius ? 4UZ : 0UZ) + (std::abs(d.centre - Complex{3.0, 2.0}) <= d.radius ? 3UZ : 0UZ); };
    t.expect(two.transform([&](const auto& all) { return std::ranges::all_of(all, [&](const RootDisc& d) { return d.count == held(d); }); }) == true, "zeros of order 4 and 3");
    const auto row = polynomial_root_discs(std::vector<Complex>{1080.0, Complex{0.0, 738.0}, -189.0, Complex{0.0, -22.0}, 1.0});
    t.expect(row && row->size() == 4 && std::ranges::all_of(*row, [](const RootDisc& d) { return d.radius < 1e-12; }), "zeros in a row");
    t.expect(polynomial_root_discs(std::vector<Complex>{1.0, 0.0, 5e-324, 1e308}).has_value() &&
                 polynomial_root_discs(std::vector<Complex>{{5e-324, 7e6}, {-18.5, 5e-324}, {1e-56, 27.8}, {2e-308, 1.797e308},
                                                            {-1.797e308, -1.797e308}, {0.013, -30.0}, {1.0, 13.5}, {26.2, 4e90},
                                                            {0.0, -15.7}, {5e-6, -7e48}, {1.8e46, -24.9}, {30.0, -7.5}}) ==
                     std::unexpected(MathError::overflow), "coefficients of extreme sizes");
    // The zeros are 1e-8 (1 + 1e-16) and 1e8 (1 - 1e-16).
    const auto spread = polynomial_root_discs(std::vector<Complex>{1.0, -1e8, 1.0});
    t.expect(spread && spread->size() == 2 && std::abs(spread->front().centre - 1e-8) < 1e-22 && spread->front().radius < 1e-20, "zeros of two sizes");
    t.expect(polynomial_root_discs(std::vector<Complex>{3.0}) == std::vector<RootDisc>{}, "a constant");
    const auto linear = polynomial_root_discs(std::vector<Complex>{Complex{0.0, -3.0}, 2.0});
    t.expect(linear && linear->size() == 1 && std::abs(linear->front().centre - Complex{0.0, 1.5}) <= linear->front().radius + 1e-300 &&
                 linear->front().radius < 1e-15, "2 z = 3i");
}
auto refusals(TestContext& t) -> void {
    const auto bad = MathError::domain_error;
    const auto identity = [](const EnclosedJet& x) { return x; };
    t.expect(enclose_roots(identity, {0.0, kInf}) == std::unexpected(bad), "an infinite range");
    t.expect(enclose_roots(identity, {0.0, 1.0}, {.width = 0.0}) == std::unexpected(bad), "no width");
    t.expect(enclose_roots([](const EnclosedJet& x) { return enclose_sin(100.0 * x); }, {0.0, 100.0}, {.max_boxes = 100}) ==
                 std::unexpected(MathError::not_converged), "too many boxes");
    t.expect(enclose_solutions([](std::span<const EnclosedJet> x) { return std::vector{x[0]}; }, {{0.0, 1.0}, {0.0, 1.0}}) ==
                 std::unexpected(bad), "one equation for two variables");
    t.expect(enclose_solutions([](std::span<const EnclosedJet>) { return std::vector<EnclosedJet>{}; }, {}) == std::unexpected(bad), "no variables");
    t.expect(polynomial_root_discs(std::vector<Complex>{0.0, 0.0}) == std::unexpected(bad), "the zero polynomial");
    t.expect(polynomial_root_discs(std::vector<Complex>{kInf, 1.0}) == std::unexpected(bad), "an infinite coefficient");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.certified_roots")
        .test("one variable", one_variable)
        .test("zeros that are not simple", not_simple)
        .test("systems", systems)
        .test("discs", discs)
        .test("refusals", refusals)
        .run();
}
