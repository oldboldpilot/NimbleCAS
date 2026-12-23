// Tests for nimblecas.chaos against exact or published values: the logistic map at r = 4 has
// exponent ln 2; the cat map has ln of the golden mean squared; Henon's exponents are 0.4192 and
// -1.6232 and its correlation dimension 1.22 (Sprott, Chaos and Time-Series Analysis); the Lorenz
// exponents are 0.906, 0, -14.572 (the same); a linear flow has its eigenvalues' real parts.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.odesolve;
import nimblecas.discrete_maps;
import nimblecas.chaos;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Vec = std::vector<double>;

auto first_coordinate(const DiscreteMap& f, Vec x, std::size_t count) -> Vec {
    Vec out;
    const auto orbit = map_orbit(f, x, count + 100);
    if (orbit) {
        for (std::size_t i = 100; i < orbit->size(); ++i) {
            out.push_back((*orbit)[i][0]);
        }
    }
    return out;
}

auto exponents(TestContext& t) -> void {
    const auto logistic = map_lyapunov_spectrum(logistic_map(4), Vec{0.3}, 100000);
    t.expect(logistic && std::abs(logistic->exponents[0] - std::numbers::ln2) < 2e-3, "ln 2");
    const DiscreteMap cat = [](std::span<const double> x, std::span<double> out) -> Result<void> {
        out.front() = std::fmod(2 * x.front() + x.back(), 1.0);
        out.back() = std::fmod(x.front() + x.back(), 1.0);
        return {};
    };
    const auto c = map_lyapunov_spectrum(cat, Vec{0.123, 0.456}, 5000);
    const double golden = 2 * std::log(std::numbers::phi);
    t.expect(c && std::abs(c->exponents[0] - golden) < 1e-3 && std::abs(c->exponents[1] + golden) < 1e-3, "cat map");
    const auto henon = map_lyapunov_spectrum(henon_map(1.4, 0.3), Vec{0, 0}, 100000);
    t.expect(henon && std::abs(henon->exponents[0] - 0.419) < 5e-3 &&
                 std::abs(henon->exponents[0] + henon->exponents[1] - std::log(0.3)) < 1e-6,
             "Henon");
    const OdeRhs lorenz = [](double, std::span<const double> x, std::span<double> d) -> Result<void> {
        d[0] = 10 * (x[1] - x[0]);
        d[1] = x[0] * (28 - x[2]) - x[1];
        d[2] = x[0] * x[1] - 8.0 / 3 * x[2];
        return {};
    };
    const auto l = flow_lyapunov_spectrum(lorenz, Vec{1, 1, 1}, 1000.0);
    t.expect(l && std::abs(l->exponents[0] - 0.906) < 0.03 && std::abs(l->exponents[1]) < 0.01 &&
                 std::abs(l->exponents[0] + l->exponents[1] + l->exponents[2] + 41.0 / 3) < 1e-3,
             "Lorenz");
    if (l) {
        const auto d = kaplan_yorke_dimension(l->exponents);
        t.expect(d && std::abs(*d - 2.06) < 0.01, "Kaplan-Yorke");
    }
    t.expect(kaplan_yorke_dimension(Vec{-1, -2}).value() == 0.0 && kaplan_yorke_dimension(Vec{1, -1}).value() == 2.0 &&
                 kaplan_yorke_dimension(Vec{-2, 1}).value() == 1.5,
             "formula");
}

auto dimensions(TestContext& t) -> void {
    const auto henon = map_orbit(henon_map(1.4, 0.3), Vec{0, 0}, 5100);
    t.expect(henon.has_value(), "orbit");
    if (henon) {
        const std::vector<Vec> points(henon->begin() + 101, henon->end());
        const auto d = correlation_dimension(points, 0.005, 0.2, 12);
        t.expect(d && std::abs(d->value - 1.22) < 0.06, "correlation dimension of Henon");
    }
    std::vector<Vec> line;
    for (int i = 0; i < 4000; ++i) {
        line.push_back({i / 4000.0, 2 * i / 4000.0});
    }
    const auto box = box_counting_dimension(line, 0.01, 0.1, 8);
    t.expect(box && std::abs(box->value - 1.0) < 0.05, "a segment");
}

auto dimensions_at_extreme_radii(TestContext& t) -> void {
    // Three radii 1e-300, 1, 1e300: no pair, no pair closer than 1 (the bins are half open), all 3.
    // Only one radius has pairs, so that no line can be fitted.
    t.expect(correlation_dimension({{0.0}, {2.0}, {5.0}}, 1e-300, 1e300, 3) ==
                 std::unexpected(MathError::domain_error),
             "the ratio of the radii overflows");
    // With pairs at both: C(1) = 1 and C(1e300) = 3, so the slope is log 3 / log 1e300.
    const auto wide = correlation_dimension({{0.0}, {0.5}, {5.0}}, 1e-300, 1e300, 3);
    t.expect(wide && std::abs(wide->value - std::log(3.0) / std::log(1e300)) < 1e-15, "log 3 / log 1e300");
    std::vector<Vec> small;
    std::vector<Vec> plain;
    std::vector<Vec> large;
    for (int i = 0; i < 400; ++i) {
        plain.push_back({i / 400.0});
        small.push_back({i / 400.0 * 1e-200});
        large.push_back({i / 400.0 * 1e200});
    }
    const auto at = [](const std::vector<Vec>& points, double unit) {
        return correlation_dimension(points, 0.0213 * unit, 0.217 * unit, 8);
    };
    const auto want = at(plain, 1.0);
    const auto below = at(small, 1e-200);
    const auto above = at(large, 1e200);
    t.expect(want && std::abs(want->value - 1.0) < 0.1, "a segment");
    t.expect(want && below && std::abs(below->value - want->value) < 1e-9, "scaled by 1e-200");
    t.expect(want && above && std::abs(above->value - want->value) < 1e-9, "scaled by 1e200");
    t.expect(box_counting_dimension({{1e300}, {-1e300}}, 1e-300, 1e-299, 4) ==
                 std::unexpected(MathError::overflow),
             "box numbers beyond a double");
}

auto embedding(TestContext& t) -> void {
    const auto e = delay_embedding(Vec{1, 2, 3, 4, 5}, 2, 2);
    t.expect(e && *e == std::vector<Vec>({{1, 3}, {2, 4}, {3, 5}}), "vectors");
    // Henon's x determines the state from two delays.
    const Vec x = first_coordinate(henon_map(1.4, 0.3), Vec{0, 0}, 2000);
    const auto f = false_neighbour_fractions(x, 3, 1);
    t.expect(f && (*f)[0] > 0.3 && (*f)[1] < 0.02 && (*f)[2] < 0.02, "false neighbours");
}

auto zero_one(TestContext& t) -> void {
    const auto chaotic = zero_one_test(first_coordinate(logistic_map(4), Vec{0.3}, 2000));
    t.expect(chaotic && *chaotic > 0.9, "chaotic");
    const auto periodic = zero_one_test(first_coordinate(logistic_map(3.2), Vec{0.3}, 2000));
    t.expect(periodic && std::abs(*periodic) < 0.1, "periodic");
    Vec quasi;
    for (int i = 0; i < 2000; ++i) {
        quasi.push_back(std::cos(i * std::numbers::sqrt2 * 0.1));
    }
    const auto q = zero_one_test(quasi);
    t.expect(q && std::abs(*q) < 0.2, "quasiperiodic");
}

auto units(TestContext& t) -> void {
    // x -> S 0.95 sin(pi x / S): the exponent does not depend on S. The reference is the average of
    // log |0.95 pi cos(pi x)| over the same orbit for S = 1.
    double x = 0.3;
    double sum = 0.0;
    for (int k = 0; k < 20'000; ++k) {
        sum += std::log(std::abs(0.95 * std::numbers::pi * std::cos(std::numbers::pi * x)));
        x = 0.95 * std::sin(std::numbers::pi * x);
    }
    for (const double size : {1.0, 1e-6, 1e-12}) {
        const DiscreteMap sine = [size](std::span<const double> from, std::span<double> to) -> Result<void> {
            to.front() = size * 0.95 * std::sin(std::numbers::pi * from.front() / size);
            return {};
        };
        const auto s = map_lyapunov_spectrum(sine, Vec{0.3 * size}, 20'000);
        t.expect(s && std::abs(s->exponents.front() - sum / 20'000) < 0.02, std::format("a sine map of size {}", size));
    }
    const Vec chaotic = first_coordinate(logistic_map(3.97), Vec{0.3}, 2000);
    for (const auto& [factor, offset] : {std::pair{1.0, 0.0}, {1.0, 1e4}, {1e-160, 0.0}, {1e160, 0.0}}) {
        Vec series = chaotic;
        for (double& v : series) {
            v = factor * v + offset;
        }
        t.expect(zero_one_test(series).value_or(0) > 0.99, std::format("chaos in other units: {} {}", factor, offset));
    }
    // Points on a line, 1e-170 long.
    std::vector<Vec> line;
    for (int k = 0; k < 500; ++k) {
        line.push_back({1e-170 * std::fmod(0.6180339887498949 * k, 1.0)});
    }
    const auto d = correlation_dimension(line, 1e-172, 1e-171, 8);
    t.expect(d && std::abs(d->value - 1.0) < 0.1, "a tiny line");
    // In the coordinates (x + y, x - y) the weak direction of this map drowns in the errors of the differences.
    const DiscreteMap flat = [](std::span<const double> from, std::span<double> to) -> Result<void> {
        const double u = 0.5 * (from.front() + from.back());
        const double v = 0.5 * (from.front() - from.back());
        const double next = std::sin(3.0 * u);
        to.front() = next + 1e-14 * v;
        to.back() = next - 1e-14 * v;
        return {};
    };
    t.expect(map_lyapunov_spectrum(flat, Vec{0.3, 0.2}, 1000) == std::unexpected(MathError::not_converged), "no digits left");
}

auto errors(TestContext& t) -> void {
    t.expect(map_lyapunov_spectrum(logistic_map(4), Vec{0.3}, 1) == std::unexpected(MathError::domain_error), "iterations");
    // At r = 2 the orbit settles on 1/2 where the derivative vanishes.
    t.expect(!map_lyapunov_spectrum(tent_map(0), Vec{0.3}, 10), "a tangent vector vanishes");
    t.expect(!kaplan_yorke_dimension(Vec{}), "empty");
    t.expect(!correlation_dimension({{0}, {1}}, 1.0, 0.5, 4), "radii");
    t.expect(!delay_embedding(Vec{1, 2}, 3, 1), "short");
    // Four radii from the smallest double to 1; the pairs lie below the last only.
    t.expect(correlation_dimension({{0.0}, {0.5}, {0.75}}, std::numeric_limits<double>::denorm_min(), 1.0, 4) ==
                 std::unexpected(MathError::domain_error),
             "radii whose ratio overflows");
    t.expect(!zero_one_test(Vec(100, 1.0)), "short series");
    t.expect(zero_one_test(Vec(300, 1.0)).value() == 0.0, "constant");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.chaos")
        .test("Lyapunov exponents", exponents)
        .test("dimensions", dimensions)
        .test("dimensions at extreme radii", dimensions_at_extreme_radii)
        .test("embedding", embedding)
        .test("0-1 test", zero_one)
        .test("units", units)
        .test("errors", errors)
        .run();
}
