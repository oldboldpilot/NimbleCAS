// Tests for nimblecas.riemann_theta. Reference values: the defining sum over a box, by mpmath 1.3 with
// 50 digits, and closed forms.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.riemann_theta;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using Complex = std::complex<double>;

namespace {

// Relative to the modulus.
auto near(TestContext& t, const Result<Complex>& got, Complex want, std::string_view what, double tolerance = 4e-16) -> void {
    const Complex v = got.value_or(Complex{std::nan("")});
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {} + {} i, not {} + {} i", what, v.real(), v.imag(), want.real(), want.imag()));
}
[[maybe_unused]] auto near(TestContext& t, const Result<double>& got, double want, std::string_view what, double tolerance = 4e-16) -> void {
    const double v = got.value_or(std::nan(""));
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {}, not {}", what, v, want));
}

const std::vector<Complex> kZ{{0.25, 0.5}, {-0.75, 0.125}};
const std::vector<Complex> kOmega{{0.5, 1.0}, {0.25, -0.25}, {0.25, -0.25}, {-1.0, 0.75}};

auto direct_sums(TestContext& t) -> void {
    near(t, riemann_theta(kZ, kOmega), {0.9957784847473150424, 0.17364529815622626216}, "two variables");
    near(t, riemann_theta(kZ, kOmega, {{0.5, 0.25}, {0.0, 0.5}}), {2.190757806144606436, -1.6717227690451906604}, "a characteristic");
    near(t, scaled_riemann_theta(kZ, kOmega), {0.34121996652224380518, 0.059502433253162663931}, "scaled");
    near(t, riemann_theta(std::vector<Complex>{{0.0, 0.5}, 0.25, -0.125},
                          std::vector<Complex>{{0.0, 1.0}, {0.5, 0.25}, 0.0, {0.5, 0.25}, {0.0, 1.5}, 0.25, 0.0, 0.25, {0.25, 1.25}}),
         {2.0437423001228195965, -0.0019306902626777521585}, "three variables");
}

auto special_values(TestContext& t) -> void {
    // theta(0 | i) = pi^(1/4) / Gamma(3/4).
    const double root = std::pow(std::numbers::pi, 0.25) / std::tgamma(0.75);
    near(t, riemann_theta(std::vector<Complex>{0.0}, std::vector<Complex>{{0.0, 1.0}}), root, "one variable", 1e-15);
    // An odd characteristic: the terms cancel in pairs.
    t.expect(riemann_theta(std::vector<Complex>{0.0}, std::vector<Complex>{{0.0, 1.0}}, {{0.5}, {0.5}}) == Complex{}, "an exact zero");
    std::vector<Complex> diagonal(16);
    for (const std::size_t i : {0UZ, 5UZ, 10UZ, 15UZ}) {
        diagonal[i] = Complex{0.0, 4.0};
    }
    const double each = 1.0 + 2.0 * std::exp(-4.0 * std::numbers::pi) + 2.0 * std::exp(-16.0 * std::numbers::pi);
    near(t, riemann_theta(std::vector<Complex>(4), diagonal), std::pow(each, 4), "a product of four", 2e-15);
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto open = std::unexpected(MathError::not_implemented);
    const std::vector<Complex> one{0.0};
    t.expect(riemann_theta({}, {}) == domain && riemann_theta(kZ, one) == domain && riemann_theta(kZ, kOmega, {{0.0}, {0.0, 0.0}}) == domain, "sizes");
    t.expect(riemann_theta(one, std::vector<Complex>{1.0}) == domain && riemann_theta(one, std::vector<Complex>{{0.0, std::nan("")}}) == domain, "not positive");
    t.expect(riemann_theta(kZ, std::vector<Complex>{{0.0, 1.0}, 0.5, 0.25, {0.0, 1.0}}) == domain, "not symmetric");
    t.expect(riemann_theta(kZ, std::vector<Complex>{{0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}, {0.0, 1.0}}) == domain, "semidefinite");
    std::vector<Complex> large(49);
    for (std::size_t i = 0; i < 49; i += 8) {
        large[i] = Complex{0.0, 9.0};
    }
    t.expect(riemann_theta(std::vector<Complex>(7), large) == open && riemann_theta(one, std::vector<Complex>{{0.0, 1e-12}}) == open, "too large");
    t.expect(riemann_theta(std::vector<Complex>{{0.0, 1000.0}}, std::vector<Complex>{{0.0, 1.0}}) == std::unexpected(MathError::overflow), "overflow");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.riemann_theta")
        .test("direct sums", direct_sums)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
