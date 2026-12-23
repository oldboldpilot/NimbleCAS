// Tests for nimblecas.heun_functions. The tables are from a separate program in mpmath with 40 digits:
// Taylor series continued along a path, roots of the continued fraction, and matrix eigenvalues.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.heun_functions;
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
auto local(TestContext& t) -> void {
    near(t, heun_l({{2.0, 0.0}, {0.5, 0.0}, {1.0, 0.0}, {0.5, 0.0}, {1.5, 0.0}, {0.5, 0.0}}, {0.5, 0.0}), 1.102869008419289114, "heun_l");
    near(t, heun_l({{2.0, 0.0}, {0.5, 0.0}, {1.0, 0.0}, {0.5, 0.0}, {1.5, 0.0}, {0.5, 0.0}}, {-3.0, 0.0}), 0.733696552377958499, "heun_l");
    near(t, heun_l({{-1.0, 1.0}, {2.0, 0.0}, {0.5, -1.0}, {2.0, 0.0}, {1.0, 0.0}, {-0.5, 0.0}}, {2.0, 1.0}), {0.7732459762588388001, -0.7402192567803105994}, "heun_l");
    near(t, heun_l({{0.5, 0.0}, {-1.0, 0.0}, {3.0, 0.0}, {0.25, 0.0}, {0.75, 0.0}, {2.0, 0.0}}, {1.0, -0.5}), {6.203033818521173464, 1.962799489557954953}, "heun_l");
    near(t, heun_l({{4.0, 0.0}, {30.0, 0.0}, {-2.5, 0.0}, {3.0, 0.0}, {2.0, 0.0}, {1.0, 0.0}}, {3.0, 0.125}), {-44.18511785704336504, -13.40201027553286058}, "heun_l");
    near(t, heun_l_derivative({{2.0, 0.0}, {0.5, 0.0}, {1.0, 0.0}, {0.5, 0.0}, {1.5, 0.0}, {0.5, 0.0}}, {0.5, 0.0}), 0.2594035904067202071, "heun_l_derivative");
    near(t, heun_l_derivative({{2.0, 0.0}, {0.5, 0.0}, {1.0, 0.0}, {0.5, 0.0}, {1.5, 0.0}, {0.5, 0.0}}, {-3.0, 0.0}), 0.05142558732013900229, "heun_l_derivative");
    near(t, heun_l_derivative({{-1.0, 1.0}, {2.0, 0.0}, {0.5, -1.0}, {2.0, 0.0}, {1.0, 0.0}, {-0.5, 0.0}}, {2.0, 1.0}), {0.2570247310092238742, -0.02241096528536011718}, "heun_l_derivative");
    near(t, heun_l_derivative({{0.5, 0.0}, {-1.0, 0.0}, {3.0, 0.0}, {0.25, 0.0}, {0.75, 0.0}, {2.0, 0.0}}, {1.0, -0.5}), {6.55994652194172941, -8.839643236932026141}, "heun_l_derivative");
    near(t, heun_l_derivative({{4.0, 0.0}, {30.0, 0.0}, {-2.5, 0.0}, {3.0, 0.0}, {2.0, 0.0}, {1.0, 0.0}}, {3.0, 0.125}), {90.18265021020787896, -89.48916548119335672}, "heun_l_derivative");
}
auto analytic_functions(TestContext& t) -> void {
    near(t, heun_f_eigenvalue(0, {2.0, 0.5, 0.5, 1.0, 1.0}), 0.1411149944769350011, "heun_f_eigenvalue");
    near(t, heun_f_eigenvalue(3, {2.0, 1.5, 0.5, 1.0, 0.5}), -14.54267290547389414, "heun_f_eigenvalue");
    near(t, heun_f_eigenvalue(5, {5.0, 1.0, 2.0, 0.25, 3.0}), -162.299819050870666, "heun_f_eigenvalue");
    near(t, heun_f(0, {2.0, 0.5, 0.5, 1.0, 1.0}, {0.75, 0.0}), 1.062972418183366369, "heun_f");
    near(t, heun_f(3, {2.0, 1.5, 0.5, 1.0, 0.5}, {-1.5, 0.0}), 22.27041002276229633, "heun_f");
    near(t, heun_f(5, {5.0, 1.0, 2.0, 0.25, 3.0}, {0.5, 0.5}), {-215.3529255837664049, -404.7044784749668957}, "heun_f");
}
auto polynomials(TestContext& t) -> void {
    near(t, heun_p_eigenvalue(1, 0, {2.0, 0.0, 1.5, 0.5, 1.0}), -3.0, "heun_p_eigenvalue");
    near(t, heun_p_eigenvalue(3, 1, {2.0, 0.0, 1.5, 0.5, 1.0}), -9.493460691050399573, "heun_p_eigenvalue");
    near(t, heun_p_eigenvalue(4, 4, {-1.5, 0.0, 2.0, 1.0, 0.5}), 31.21274699880424136, "heun_p_eigenvalue");
    near(t, heun_p_eigenvalue(4, 0, {0.5, 0.0, 8.0, 0.5, 1.0}), -29.52010405083685975, "heun_p_eigenvalue");
    near(t, heun_p(1, 0, {2.0, 0.0, 1.5, 0.5, 1.0}, {0.75, 0.0}), -1.25, "heun_p");
    near(t, heun_p(3, 1, {2.0, 0.0, 1.5, 0.5, 1.0}, {3.0, -1.0}), {14.80623303059412824, 22.84391003744004845}, "heun_p");
    near(t, heun_p(4, 4, {-1.5, 0.0, 2.0, 1.0, 0.5}, {-2.0, 0.0}), 2700.219056031023508, "heun_p");
    near(t, heun_p(4, 0, {0.5, 0.0, 8.0, 0.5, 1.0}, {1.25, 0.0}), 18973.46958391212558, "heun_p");
}

auto special_values(TestContext& t) -> void {
    // epsilon = 0 and q = a alpha beta: the hypergeometric function, here -ln(1 - z) / z (31.7.1).
    const HeunParameters log{3.0, 3.0, 1.0, 1.0, 2.0, 1.0};
    near(t, heun_l(log, 0.5), Complex{2.0 * std::numbers::ln2}, "2F1(1, 1; 2; 1/2)");
    near(t, heun_l(log, Complex{0.0, -1.0}), -std::log(Complex{1.0, 1.0}) / Complex{0.0, -1.0}, "2F1(1, 1; 2; -i)", 1e-15);
    // The first coefficient of the series is q / (a gamma).
    const HeunParameters p{4.0, 3.0, 2.0, 0.5, 1.5, 1.0};
    t.expect(heun_l(p, 0.0) == Complex{1.0}, "Hl = 1 at 0");
    near(t, heun_l_derivative(p, 0.0), Complex{0.5}, "Hl' at 0");
    // n = 0: the constant with q = 0.
    t.expect(heun_p_eigenvalue(0, 0, {2.0, 0.0, 1.5, 0.5, 1.0}) == 0.0 && heun_p(0, 0, {2.0, 0.0, 1.5, 0.5, 1.0}, {3.0, 1.0}) == Complex{1.0}, "n = 0");
    // n = 1: q^2 + (epsilon + gamma + a (gamma + delta) - beta .. ) q has the root of 31.5.2 with 1 - z / z_0.
    const HeunRealParameters one{2.0, 0.0, 1.5, 0.5, 1.0};
    const double q = heun_p_eigenvalue(1, 0, one).value_or(0.0);
    near(t, heun_p(1, 0, one, Complex{0.75}), Complex{1.0 + 0.75 * q}, "n = 1");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto missing = std::unexpected(MathError::not_implemented);
    const double nan = std::nan("");
    const HeunParameters p{4.0, 3.0, 2.0, 0.5, 1.5, 1.0};
    t.expect(heun_l(p, {nan, 0.0}) == domain && heun_l(p, 1.0) == domain && heun_l(p, 2.0) == domain, "z");
    t.expect(heun_l({{0.5, 0.25}, 3.0, 2.0, 0.5, 1.5, 1.0}, {1.5, 0.75}) == domain, "a on the line");
    t.expect(heun_l(p, {-27.5, -4e272}) == missing && heun_l(p, {2.0, 1e-300}) == missing, "far away, and next to 1");
    t.expect(heun_l({0.0, 3.0, 2.0, 0.5, 1.5, 1.0}, 0.5) == domain && heun_l_derivative({4.0, 3.0, 2.0, 0.5, -1.0, 1.0}, 0.5) == domain, "a = 0 and gamma = -1");
    const HeunRealParameters r{2.0, 0.5, 0.5, 1.0, 1.0};
    t.expect(heun_f_eigenvalue(-1, r) == domain && heun_f(0, r, 2.0) == domain && heun_f_eigenvalue(0, {0.5, 0.5, 0.5, 1.0, 1.0}) == domain, "Hf");
    t.expect(heun_f_eigenvalue(301, r) == missing, "m > 300");
    t.expect(heun_p_eigenvalue(2, 3, r) == domain && heun_p(-1, 0, r, 0.5) == domain && heun_p_eigenvalue(2, 0, {2.0, 0.0, -1.0, 1.0, 1.0}) == domain, "Hp");
    t.expect(heun_p_eigenvalue(301, 0, r) == missing, "n > 300");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.heun_functions")
        .test("local solutions", local)
        .test("analytic functions", analytic_functions)
        .test("polynomials", polynomials)
        .test("special values", special_values)
        .test("refusals", refusals)
        .run();
}
