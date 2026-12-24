// Tests for nimblecas.field_propagators. References: mpmath 1.3 with 30 digits, by the integral over all wave numbers of exp(-i E t) / (2 E) on a turned path, and
// for a temperature by that with the number of Bose; nimblecas.free_green for the retarded one.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.field_propagators;
import nimblecas.free_green;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Z = std::complex<double>;
using enum Propagator;
constexpr auto kDomain = std::unexpected(MathError::domain_error);
constexpr double kPi = std::numbers::pi;
constexpr Z kI{0.0, 1.0};

auto near(const Result<Z>& got, Z want, double error = 1e-14) -> bool { return got.transform([&](Z v) { return std::abs(v - want) <= error * std::abs(want); }) == true; }
auto value(const Result<ConeValue>& g) -> Result<Z> { return g.transform([](const ConeValue& v) { return v.value; }); }
auto shell(const Result<ConeValue>& g) -> double { return g.transform([](const ConeValue& v) { return v.shell; }).value_or(-1.0); }

auto vacuum(TestContext& t) -> void {
    // W = <phi phi_0> at t = 2, r = 0.75 for the mass 1.5.
    const std::array<Z, 3> w{Z{-0.110210530931547131, 0.0443057455543531193}, Z{-0.0151407404947971265, 0.0401616896584395003}, Z{0.00827345050375093742, 0.0133893007646647508}};
    const std::array outside{0.0257320116864277927, 0.0124571940162791252, 0.00676928484074380363};  // at t = 0.5, r = 1.25
    for (const auto& [i, inside] : std::views::enumerate(w)) {
        const int d = static_cast<int>(i) + 1;
        const auto at = [&](Propagator which, double time) { return value(field_propagator(which, d, 1.5, time, 0.75)); };
        t.expect(near(at(greater, 2), kI * inside, 1e-13) && near(at(lesser, 2), kI * std::conj(inside), 1e-13) && near(at(greater, -2), kI * std::conj(inside), 1e-13), std::format("Wightman {}", d));
        t.expect(near(at(feynman, 2), kI * inside, 1e-13) && near(at(feynman, -2), kI * inside, 1e-13) && near(at(dyson, 2), kI * std::conj(inside), 1e-13) && near(at(keldysh, -2), 2.0 * kI * inside.real(), 1e-13), std::format("orders {}", d));
        t.with(wave_free(d, {.mass = 2.25}, 2, 0.75), "a wave", [&](const RetardedValue& g) { t.expect(near(at(retarded, 2), g.inside, 1e-13) && near(at(advanced, -2), g.inside, 1e-13) && at(retarded, -2) == Z{} && at(advanced, 2) == Z{}, std::format("causal {}", d)); });
        const double far = outside.at(static_cast<std::size_t>(i));
        t.expect(near(value(field_propagator(feynman, d, 1.5, 0.5, 1.25)), kI * far, 1e-13) && near(value(field_propagator(greater, d, 1.5, -0.5, 1.25)), kI * far, 1e-13) && value(field_propagator(retarded, d, 1.5, 0.5, 1.25)) == Z{}, std::format("outside of the cone {}", d));
    }
    // Without mass: i / (4 pi^2 (r^2 - t^2)) with the shell, i / (4 pi sqrt(r^2 - t^2)), and 1 / 2 inside of the cone on the line.
    t.expect(near(value(field_propagator(feynman, 3, 0, 2, 1)), -kI / (12 * kPi * kPi)) && near(value(field_propagator(feynman, 2, 0, 1, 2)), kI / (4 * kPi * std::sqrt(3.0))) && near(value(field_propagator(retarded, 1, 0, 2, 1)), 0.5) && near(value(field_propagator(retarded, 2, 0, 2, 1)), 1 / (2 * kPi * std::sqrt(3.0))), "no mass");
    const auto front = [&](Propagator which, double time) { return shell(field_propagator(which, 3, 1.5, time, 0.25)) * kPi; };
    t.expect(std::abs(front(retarded, 2) - 1) < 1e-15 && front(retarded, -2) == 0 && std::abs(front(advanced, -2) - 1) < 1e-15 && std::abs(front(feynman, -2) - 0.5) < 1e-15 && std::abs(front(dyson, 2) + 0.5) < 1e-15 && std::abs(front(greater, -2) + 0.5) < 1e-15 && std::abs(front(lesser, -2) - 0.5) < 1e-15 && front(keldysh, 2) == 0, "shells");
}

auto warm(TestContext& t) -> void {
    const std::array inside{-0.0330824347553788649, -0.00857047293668443478, -0.00133657592512049425};
    const std::array outside{0.0165268368317794479, 0.00556605790086999547, 0.00196392781925592411};
    for (const auto& [i, heat] : std::views::enumerate(inside)) {
        const int d = static_cast<int>(i) + 1;
        const auto added = [&](Propagator which, double time, double r) {
            return value(field_propagator(which, d, 1.5, time, r, 0.8)).and_then([&](Z hot) { return value(field_propagator(which, d, 1.5, time, r)).transform([&](Z cold) { return hot - cold; }); });
        };
        t.expect(near(added(greater, 2, 0.75), kI * heat, 1e-11) && near(added(feynman, -2, 0.75), kI * heat, 1e-11) && near(added(keldysh, 0.5, 1.25), 2.0 * kI * outside.at(static_cast<std::size_t>(i)), 1e-11), std::format("radiation {}", d));
        t.expect(added(retarded, 2, 0.75) == Z{}, "the commutator is a number");
    }
    // Without mass, in closed form; at r = 0 its value is -T^2 / (4 sinh(pi T t)^2).
    const double cold = 1 / (4 * kPi * kPi * (0.5625 - 4));
    t.expect(near(value(field_propagator(greater, 3, 0, 2, 0.75, 0.8)), kI * (cold + 0.00721008757365692954), 1e-13) && near(value(field_propagator(greater, 3, 0, 0.5, 1.25, 0.8)), kI * (1 / (4 * kPi * kPi * 1.3125) + 0.0328398575374859684), 1e-13), "light");
    t.expect(near(value(field_propagator(greater, 3, 0, 1, 0, 0.5)), -kI * 0.0625 / std::pow(std::sinh(kPi / 2), 2), 1e-13) && near(value(field_propagator(greater, 3, 1e-9, 1, 0.5)), value(field_propagator(greater, 3, 0, 1, 0.5)).value_or(0.0), 1e-12), "limits");
}

auto oscillator(TestContext& t) -> void {
    // E = 2, T = 2 / log(3): the number of Bose is 1 / 2.
    const double temperature = 2 / std::log(3.0);
    const Z w{2 * std::cos(1.0) / 4, -std::sin(1.0) / 4};
    t.expect(near(mode_propagator(greater, 2, 0.5, temperature), kI * w) && near(mode_propagator(feynman, 2, -0.5, temperature), kI * w) && near(mode_propagator(retarded, 2, 0.5, temperature), std::sin(1.0) / 2) && near(mode_propagator(advanced, 2, -0.5), std::sin(1.0) / 2) && near(mode_propagator(keldysh, 2, 0.5), 0.5 * kI * std::cos(1.0)), "times");
    const auto lines = [&](Propagator which, double p, double above, double below) {
        return propagator_lines(which, 2, 1, temperature).transform([&](const PropagatorLines& v) { return std::abs(v.principal - p) < 1e-15 && std::abs(v.at_energy - kI * kPi / 4.0 * above) < 1e-14 && std::abs(v.at_minus_energy - kI * kPi / 4.0 * below) < 1e-14; }) == true;
    };
    const double p = 1.0 / 3;
    t.expect(lines(retarded, p, 1, -1) && lines(advanced, p, -1, 1) && lines(feynman, p, 2, 2) && lines(dyson, -p, 2, 2) && lines(greater, 0, 3, 1) && lines(lesser, 0, 1, 3) && lines(keldysh, 0, 4, 4), "lines");
}

auto refused(TestContext& t) -> void {
    t.expect(field_propagator(feynman, 1, 0, 2, 1) == kDomain && field_propagator(keldysh, 2, 0, 2, 1, 1) == kDomain && field_propagator(feynman, 3, 1, 1, 1) == kDomain && field_propagator(feynman, 4, 1, 2, 1) == kDomain && field_propagator(feynman, 3, -1, 2, 1) == kDomain && field_propagator(feynman, 3, 1, 2, 1, -1) == kDomain, "fields");
    t.expect(field_propagator(feynman, 3, 1e-3, 2, 1, 1) == std::unexpected(MathError::not_converged) && field_propagator(retarded, 3, 1e-3, 2, 1, 1).has_value(), "too many images");
    t.expect(propagator_lines(feynman, 2, -2) == kDomain && propagator_lines(greater, 2, -2).has_value() && mode_propagator(feynman, 0, 1) == kDomain && mode_propagator(feynman, 1, 1, std::numeric_limits<double>::infinity()) == kDomain, "modes");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.field_propagators").test("vacuum", vacuum).test("warm", warm).test("oscillator", oscillator).test("refused", refused).run(); }
