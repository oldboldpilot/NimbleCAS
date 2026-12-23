// Tests for nimblecas.discrete_maps against closed forms: the logistic map's fixed points and
// two-cycle, Henon's fixed point, the golden mean shift (Lind and Marcus, Introduction to Symbolic
// Dynamics), Sharkovskii's order, and the superstable logistic three-cycle r = 3.8318740552833.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.discrete_maps;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Vec = std::vector<double>;

auto orbits(TestContext& t) -> void {
    const auto path = map_orbit(logistic_map(4), Vec{0.25}, 2);
    t.expect(path && path->size() == 3 && (*path)[1][0] == 0.75 && (*path)[2][0] == 0.75, "logistic orbit");
    const auto web = cobweb(logistic_map(2), 0.25, 1);
    t.expect(web && web->size() == 3 && web->at(1).y == 0.375 && web->at(2).x == 0.375, "cobweb");
    const auto standard = map_orbit(standard_map(1.0), Vec{std::numbers::pi, 0.0}, 1);
    t.expect(standard && std::abs((*standard)[1][0] - std::numbers::pi) < 1e-15, "standard map fixed point");
    const auto baker = map_orbit(baker_map(), Vec{0.75, 0.5}, 1);
    t.expect(baker && (*baker)[1] == Vec{0.5, 0.75}, "baker");
    const auto tent = map_orbit(tent_map(2), Vec{0.3}, 1);
    t.expect(tent && (*tent)[1][0] == 0.6, "tent");
}

auto periodic(TestContext& t) -> void {
    // Fixed point 1 - 1/r with multiplier 2 - r.
    const auto fixed = find_periodic_point(logistic_map(2.5), Vec{0.55}, 1);
    t.expect(fixed && std::abs(fixed->orbit[0][0] - 0.6) < 1e-12 &&
                 std::abs(fixed->multipliers[0] - std::complex<double>{-0.5, 0}) < 1e-8 &&
                 fixed->stability == MapStability::attracting,
             "attracting fixed point");
    // The two-cycle at r = 3.2 has multiplier 4 + 2 r - r^2 = 0.16.
    const auto two = find_periodic_point(logistic_map(3.2), Vec{0.5}, 2);
    t.expect(two && two->orbit.size() == 2 && std::abs(two->multipliers[0].real() - 0.16) < 1e-7, "two-cycle");
    const auto same = find_periodic_point(logistic_map(2.5), Vec{0.55}, 6);
    t.expect(same && same->orbit.size() == 1, "least period");
    // At the doubling itself the multiplier is -1 and the search for period 4 is degenerate.
    const auto edge = find_periodic_point(logistic_map(3.000000000199286), Vec{0.6666666667553}, 4);
    t.expect(edge && edge->orbit.size() == 1 && std::abs(edge->orbit[0][0] - (1.0 - 1.0 / 3.000000000199286)) < 1e-10,
             "least period at the doubling");
    // Just below the doubling there is no 2-cycle to be found near the fixed point.
    const auto below = find_periodic_point(logistic_map(2.9999999999977787), Vec{0.666668}, 2);
    t.expect(!below || below->orbit.size() == 1, "no spurious cycle");
    // Henon a = 1.4, b = 0.3: x = (b - 1 + sqrt((1 - b)^2 + 4 a)) / (2 a), a saddle.
    const double x = (-0.7 + std::sqrt(0.49 + 5.6)) / 2.8;
    const auto henon = find_periodic_point(henon_map(1.4, 0.3), Vec{0.6, 0.2}, 1);
    t.expect(henon && std::abs(henon->orbit[0][0] - x) < 1e-12 && henon->stability == MapStability::saddle, "Henon");
    const auto kneading = kneading_sequence(logistic_map(3.8318740552833), 0.5, 6, 1e-9);
    t.expect(kneading && *kneading == "RLCRLC", "superstable three-cycle");
    const auto determinant = kneading_determinant("RLC");
    t.expect(determinant && *determinant == std::vector<int>({1, -1, -1, 0}), "determinant");
}

auto units(TestContext& t) -> void {
    // x -> 3.2 x (1 - x / S): the 2-cycle is S (4.2 +- sqrt(0.84)) / 6.4, with multiplier 0.16.
    const double low = (4.2 - std::sqrt(0.84)) / 6.4;
    for (const double size : {1.0, 1e-8, 1e-12, 1e12}) {
        const DiscreteMap f = [size](std::span<const double> x, std::span<double> out) -> Result<void> {
            out.front() = 3.2 * x.front() * (1.0 - x.front() / size);
            return {};
        };
        const auto two = find_periodic_point(f, Vec{0.5 * size}, 2);
        t.expect(two && two->orbit.size() == 2 && std::abs(two->orbit[0][0] / size - low) < 1e-12 &&
                     std::abs(two->multipliers[0].real() - 0.16) < 1e-6 && two->stability == MapStability::attracting,
                 std::format("a 2-cycle of size {}", size));
        const DiscreteMap sine = [size](std::span<const double> x, std::span<double> out) -> Result<void> {
            out.front() = 0.9 * size * std::sin(std::numbers::pi * x.front() / size);
            return {};
        };
        // The fixed point of 0.9 sin(pi x), and 0.9 pi cos(pi x) there (mpmath).
        const auto one = find_periodic_point(sine, Vec{0.6 * size}, 1);
        t.expect(one && std::abs(one->orbit[0][0] / size - 0.7104167292817497) < 1e-12 &&
                     std::abs(one->multipliers[0].real() + 1.7358772649089133) < 1e-5,
                 std::format("a sine map of size {}", size));
    }
}

auto rotation(TestContext& t) -> void {
    const auto rigid = rotation_number([](double x) { return x + 0.3; }, 0.1, 1000);
    t.expect(rigid && std::abs(rigid->value - 0.3) < 1e-12 && rigid->error_bound == 0.001, "rigid rotation");
    // The Arnold map locks onto 0 for |omega| < k / (2 pi).
    const auto locked = rotation_number(
        [](double x) { return x + 0.05 + 0.5 / (2 * std::numbers::pi) * std::sin(2 * std::numbers::pi * x); }, 0.0,
        2000);
    t.expect(locked && std::abs(locked->value) <= locked->error_bound, "tongue");
}

auto order(TestContext& t) -> void {
    t.expect(sharkovskii_precedes(3, 5).value() && sharkovskii_precedes(5, 6).value() &&
                 sharkovskii_precedes(6, 12).value() && sharkovskii_precedes(12, 8).value() &&
                 sharkovskii_precedes(8, 4).value() && sharkovskii_precedes(2, 1).value() &&
                 !sharkovskii_precedes(4, 3).value() && !sharkovskii_precedes(7, 7).value(),
             "order");
    const auto forced = sharkovskii_forced(6, 12);
    t.expect(forced && *forced == std::vector<std::uint64_t>({1, 2, 4, 6, 8, 10, 12}), "period 6 forces");
}

auto shifts(TestContext& t) -> void {
    const std::vector<std::uint32_t> golden{1, 1, 1, 0};
    const auto h = subshift_entropy(golden, 2);
    const double exact = std::log(std::numbers::phi);
    t.expect(h && h->lower <= exact && exact <= h->upper && h->upper - h->lower < 1e-11, "entropy");
    // Lucas numbers.
    const auto p = subshift_periodic_points(golden, 2, 10);
    t.expect(p && *p == BigInt::from_i64(123), "periodic points");
    const auto z = subshift_zeta_denominator(golden, 2);
    t.expect(z && z->size() == 3 && (*z)[1] == BigInt::from_i64(-1) && (*z)[2] == BigInt::from_i64(-1), "zeta");
    const std::vector<std::uint32_t> cycle{0, 1, 1, 0};
    const auto flat = subshift_entropy(cycle, 2);
    t.expect(flat && flat->lower == 0.0 && flat->upper < 1e-11, "a cycle has entropy 0");
}

auto errors(TestContext& t) -> void {
    t.expect(map_orbit(logistic_map(4), Vec{0.1, 0.2}, 1) == std::unexpected(MathError::domain_error), "size");
    t.expect(map_orbit(logistic_map(1e300), Vec{1e10}, 1) == std::unexpected(MathError::undefined_value), "not finite");
    t.expect(!find_periodic_point(logistic_map(4), Vec{0.1}, 0), "period 0");
    t.expect(!find_periodic_point([](std::span<const double> x, std::span<double> out) -> Result<void> {
                 out.front() = x.front() + 1.0;
                 return {};
             }, Vec{0}, 1),
             "no fixed point");
    t.expect(subshift_entropy(std::vector<std::uint32_t>{0}, 1) == std::unexpected(MathError::undefined_value), "empty shift");
    t.expect(subshift_entropy(std::vector<std::uint32_t>{1, 1, 1}, 2) == std::unexpected(MathError::domain_error), "shape");
    t.expect(!sharkovskii_precedes(0, 1) && !kneading_determinant("LX"), "bad input");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.discrete_maps")
        .test("orbits", orbits)
        .test("periodic points", periodic)
        .test("units", units)
        .test("rotation number", rotation)
        .test("Sharkovskii", order)
        .test("shifts", shifts)
        .test("errors", errors)
        .run();
}
