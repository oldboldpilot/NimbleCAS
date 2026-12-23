// Tests for nimblecas.meijer_g. Reference values are from separate mpmath programs: sums of residues
// and the Mellin-Barnes integral.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.meijer_g;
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
auto values(TestContext& t) -> void {
    near(t, meijer_g(1, 0, std::vector<Complex>{}, std::vector<Complex>{{0.5, 0.0}}, {2.0, 0.0}), {0.1913929930208218479, 0.0}, "meijer_g");
    near(t, meijer_g(2, 0, std::vector<Complex>{}, std::vector<Complex>{{0.0, 0.0}, {0.0, 0.0}}, {1.5, 0.0}), {0.1323994279009284112, 0.0}, "meijer_g");
    near(t, meijer_g(2, 0, std::vector<Complex>{}, std::vector<Complex>{{0.25, 0.0}, {-1.75, 0.0}}, {3.0, 1.0}), {0.01525636803529051213, -0.02162544599794037885}, "meijer_g");
    near(t, meijer_g(2, 1, std::vector<Complex>{{0.5, 0.0}}, std::vector<Complex>{{0.0, 0.0}, {1.0, 0.0}}, {0.75, 0.0}), {1.149100359179128874, 0.0}, "meijer_g");
    near(t, meijer_g(1, 2, std::vector<Complex>{{0.5, 0.0}, {0.25, 0.0}}, std::vector<Complex>{{0.0, 0.0}, {-0.5, 0.0}}, {0.5, 0.0}), {2.205507018328712897, 0.0}, "meijer_g");
    near(t, meijer_g(1, 2, std::vector<Complex>{{0.5, 0.0}, {0.25, 0.0}}, std::vector<Complex>{{0.0, 0.0}, {-0.5, 0.0}}, {-3.0, 0.0}), {1.612296893505853516, -2.097886558173042184}, "meijer_g");
    near(t, meijer_g(3, 0, std::vector<Complex>{{1.5, 0.0}}, std::vector<Complex>{{0.0, 0.0}, {0.5, 0.0}, {1.0, 0.0}}, {2.5, 0.0}), {0.04669750806521367083, 0.0}, "meijer_g");
    near(t, meijer_g(2, 2, std::vector<Complex>{{0.5, 0.0}, {1.0, 0.0}}, std::vector<Complex>{{1.5, 0.0}, {1.25, 0.0}}, {4.0, 0.0}), {0.5617852778093519472, 0.0}, "meijer_g");
    near(t, meijer_g(3, 1, std::vector<Complex>{{-0.5, 0.0}, {2.0, 0.0}}, std::vector<Complex>{{0.0, 0.0}, {1.0, 0.0}, {2.0, 0.0}, {0.25, 0.0}}, {1.0, -1.0}), {-0.06777351086811028178, 0.0717530186115457995}, "meijer_g");
    near(t, meijer_g(0, 2, std::vector<Complex>{{0.5, 0.0}, {0.75, 0.0}}, std::vector<Complex>{{1.5, 0.0}}, {0.75, 0.0}), {0.1652312425947734124, 0.0}, "meijer_g");
    near(t, meijer_g(1, 1, std::vector<Complex>{{-0.5, 0.0}}, std::vector<Complex>{{0.25, 0.5}}, {-6.0, 0.0}), {-0.01757261187883892351, 0.07635962852489375522}, "meijer_g");
    // On the unit circle and next to it for p = q = 3: by the Mellin-Barnes integral.
    const std::vector<Complex> a{0.5, 0.25, 0.75};
    const std::vector<Complex> b{0.0, 0.375, 0.625};
    near(t, meijer_g(2, 2, a, b, 1.0), 0.4634117476957236704, "z = 1");
    near(t, meijer_g(2, 2, a, b, 0.99), 0.4666177960285046849, "below 1");
    near(t, meijer_g(2, 2, a, b, 1.01), 0.4602442032575334474, "above 1");
    near(t, meijer_g(2, 2, a, b, {0.7, 0.72}), {0.4396553079776256803, -0.2642724268849720248}, "|z| near 1");
    near(t, meijer_g(3, 3, std::vector<Complex>{0.5, 0.5, 0.5}, std::vector<Complex>{0.0, 0.0, 0.0}, 1.0), 99.93117221575685126, "equal parameters at 1");
}

using List = std::vector<Complex>;
auto special_values(TestContext& t) -> void {
    // Elementary cases of 16.18.
    near(t, meijer_g(1, 0, List{}, List{0.0}, 2.0), Complex{std::exp(-2.0)}, "exp(-z)");
    near(t, meijer_g(1, 1, List{0.5}, List{0.0}, 3.0), Complex{std::sqrt(std::numbers::pi) / 2.0}, "Gamma(1/2) (1 + z)^(-1/2)");
    near(t, meijer_g(1, 2, List{1.0, 1.0}, List{1.0, 0.0}, 0.5), Complex{std::log(1.5)}, "ln(1 + z)");
    near(t, meijer_g(1, 2, List{1.0, 1.0}, List{1.0, 0.0}, 7.0), Complex{std::log(8.0)}, "ln(1 + z), |z| > 1");
    near(t, meijer_g(1, 0, List{}, List{0.5, 0.0}, 1.0), Complex{std::sin(2.0) / std::sqrt(std::numbers::pi)}, "sine");
    // For m = 0 no pole is left inside of the loop, and for m = n = 0 neither outside.
    t.expect(meijer_g(0, 0, List{}, List{0.5}, 1.0) == Complex{} && meijer_g(0, 1, List{0.5}, List{0.25}, 0.5) == Complex{}, "m = 0");
    // G^(1,0)_(1,1)(z; 2; 0) = 1 - z for |z| < 1 and 0 for |z| > 1.
    near(t, meijer_g(1, 0, List{2.0}, List{0.0}, 0.25), Complex{0.75}, "1 - z");
    t.expect(meijer_g(1, 0, List{2.0}, List{0.0}, 4.0) == Complex{}, "0 for |z| > 1");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    t.expect(meijer_g(2, 0, List{}, List{0.0}, 1.0) == domain && meijer_g(-1, 0, List{}, List{0.0}, 1.0) == domain && meijer_g(0, 1, List{}, List{0.0}, 1.0) == domain, "m and n");
    t.expect(meijer_g(1, 0, List{}, List{0.0}, 0.0) == domain && meijer_g(1, 0, List{}, List{{0.0, std::nan("")}}, 1.0) == domain, "arguments");
    t.expect(meijer_g(1, 1, List{1.0}, List{0.0}, 0.5) == domain, "poles that meet");
    t.expect(meijer_g(1, 0, List{}, List(41, 0.25), 1.0) == std::unexpected(MathError::not_implemented), "too many parameters");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.meijer_g")
        .test("values", values)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
