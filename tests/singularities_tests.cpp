// Tests for nimblecas.singularities: residues and Laurent series from Ahlfors, Complex Analysis, 5.1
// and Brown and Churchill, Complex Variables, chapters 5 to 7, each also derived by hand, and
// checked with sympy 1.14 (residue, series).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.expr_operators;
import nimblecas.complex_expressions;
import nimblecas.singularities;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using C = std::complex<double>;
using Kind = SingularityKind;

auto read(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("unreadable")); }
auto is_same(const Result<Expr>& e, std::string_view want) -> bool {
    const auto d = e ? cartesian_form(*e - read(want)) : make_error<Expr>(MathError::undefined_value);
    return d && vanishes(*d);
}
auto residue(std::string_view f, std::string_view at) -> Result<Expr> { return complex_residue(read(f), "z", read(at)); }
auto kind(std::string_view f, std::string_view at) -> std::optional<std::pair<Kind, std::int64_t>> {
    const auto s = singularity_at(read(f), "z", read(at));
    return s ? std::optional{std::pair{s->kind, s->order}} : std::nullopt;
}
auto series(std::string_view f, std::string_view at, std::int64_t from, std::vector<std::string> want) -> bool {
    const auto c = laurent_coefficients(read(f), "z", read(at), from, from + std::ssize(want) - 1);
    return c && std::ranges::equal(*c, want, [](const Expr& a, const std::string& b) { return is_same(a, b); });
}

auto residues(TestContext& t) -> void {
    t.expect(is_same(residue("1/(z^2 + 1)", "i"), "-i/2"), "1/(z^2 + 1) at i");
    t.expect(is_same(residue("exp(z)/z^3", "0"), "1/2"), "exp(z)/z^3");
    t.expect(is_same(residue("cot(z)", "pi"), "1"), "cot");
    t.expect(is_same(residue("pi*cot(pi*z)/z^2", "0"), "-pi^2/3"), "the sum of 1/n^2");
    t.expect(is_same(residue("1/(z^4 + 1)", "exp(i*pi/4)"), "-(1 + i)*2^(1/2)/8"), "1/(z^4 + 1)");
    t.expect(is_same(residue("1/sin(z)^2", "0"), "0") && kind("1/sin(z)^2", "0") == std::pair<Kind, std::int64_t>{Kind::pole, -2}, "csc^2");
    t.expect(is_same(residue("z^2/((z - 1)^2*(z + 2))", "1"), "5/9"), "a double pole");
    t.expect(is_same(residue("exp(i*a*z)/(z^2 + 4)", "2*i"), "-i*exp(-2*a)/4"), "a parameter");
    t.expect(is_same(residue("tan(z)", "pi/2"), "-1") && is_same(residue("1/(exp(z) - 1)", "2*pi*i"), "1"), "tan, 1/(e^z - 1)");
    t.expect(is_same(residue("exp(1/z)", "0"), "1") && is_same(residue("z^2*sin(1/z)", "0"), "-1/6"), "essential");
    t.expect(is_same(residue("(z + 1)^2*exp(2/z)", "0"), "2 + 2*2 + 4/3"), "a polynomial times exp(2/z)");
    t.expect(is_same(residue_at_infinity(read("1/z"), "z"), "-1") && is_same(residue_at_infinity(read("z^3/(z^2+1)"), "z"), "1"), "infinity");
}

auto kinds(TestContext& t) -> void {
    t.expect(kind("sin(z)/z", "0") == std::pair<Kind, std::int64_t>{Kind::removable, 0}, "sin z/z");
    t.expect(kind("(1 - cos(z))/z^2", "0") == std::pair<Kind, std::int64_t>{Kind::removable, 0}, "removable");
    t.expect(kind("sin(z)^3", "pi") == std::pair<Kind, std::int64_t>{Kind::removable, 3}, "a zero of order 3");
    t.expect(kind("1/(z - sin(z))", "0") == std::pair<Kind, std::int64_t>{Kind::pole, -3}, "z - sin z");
    t.expect(kind("exp(1/z^2)", "0") == std::pair<Kind, std::int64_t>{Kind::essential, 0}, "exp(1/z^2)");
    t.expect(kind("exp(1/z)*exp(-1/z)*z^2", "0") == std::pair<Kind, std::int64_t>{Kind::removable, 2}, "the essential parts cancel");
    t.expect(kind("cosh(1/z)^2 - sinh(1/z)^2", "0") == std::pair<Kind, std::int64_t>{Kind::removable, 0}, "cosh^2 - sinh^2");
    t.expect(kind("0*z", "1") == std::pair<Kind, std::int64_t>{Kind::removable, 0}, "0");
    const auto infinite = singularity_at(read("exp(1/z)/(1 - z)"), "z", read("0"));
    t.expect(infinite && infinite->kind == Kind::essential && !infinite->residue, "the residue is e - 1, an infinite sum");
    t.expect(complex_residue(read("tan(1/z)"), "z", read("0")) == std::unexpected(MathError::not_implemented), "poles pile up at 0");
    t.expect(complex_residue(read("ln(z)"), "z", read("0")) == std::unexpected(MathError::not_implemented), "a branch point");
    t.expect(complex_residue(read("sqrt(z)"), "z", read("-1")) == std::unexpected(MathError::not_implemented), "on the cut");
    t.expect(complex_residue(read("abs(z)"), "z", read("0")) == std::unexpected(MathError::domain_error), "abs");
    t.expect(complex_residue(read("1/(z - z)"), "z", read("0")) == std::unexpected(MathError::division_by_zero), "1/0");
}

auto laurent(TestContext& t) -> void {
    t.expect(series("1/(z*(1 - z))", "0", -2, {"0", "1", "1", "1"}), "near 0");
    t.expect(series("cot(z)", "0", -1, {"1", "0", "-1/3", "0", "-1/45", "0", "-2/945"}), "cot (DLMF 4.19.6)");
    t.expect(series("1/(exp(z) - 1)", "0", -1, {"1", "-1/2", "1/12", "0", "-1/720"}), "Bernoulli numbers");
    t.expect(series("exp(1/z)", "0", -4, {"1/24", "1/6", "1/2", "1", "1", "0"}), "exp(1/z)");
    t.expect(series("ln(1 + z)", "0", 0, {"0", "1", "-1/2", "1/3"}) && series("(1 + z)^(1/2)", "0", 0, {"1", "1/2", "-1/8"}), "ln and sqrt");
    t.expect(series("atan(z)", "0", 0, {"0", "1", "0", "-1/3", "0", "1/5"}), "atan");
    t.expect(series("asin(z)", "0", 1, {"1", "0", "1/6", "0", "3/40"}) && series("acos(z)", "0", 0, {"pi/2", "-1"}), "asin");
    t.expect(series("asinh(z) - atanh(z)", "0", 1, {"0", "0", "-1/2"}), "asinh and atanh");
    t.expect(series("sech(z)", "0", 0, {"1", "0", "-1/2", "0", "5/24"}) && series("coth(z)", "0", -1, {"1", "0", "1/3"}), "sech and coth");
    // 1/((z - 1)(z - 2)) between the poles and beyond them.
    const Expr f = read("1/((z - 1)*(z - 2))");
    const auto middle = annulus_coefficients(f, "z", read("0"), 1.5, -3, 1);
    t.expect(middle && is_same(middle->at(0), "-1") && is_same(middle->at(2), "-1") && is_same(middle->at(3), "-1/2") && is_same(middle->at(4), "-1/4"),
             "1 < |z| < 2");
    const auto outside = annulus_coefficients(f, "z", read("0"), 3.0, -4, 0);
    t.expect(outside && is_same(outside->at(0), "7") && is_same(outside->at(1), "3") && is_same(outside->at(2), "1") && is_same(outside->at(3), "0") &&
                 is_same(outside->at(4), "0"),
             "|z| > 2");
    t.expect(annulus_coefficients(f, "z", read("0"), 2.0, 0, 0) == std::unexpected(MathError::domain_error), "a pole on the circle");
    t.expect(laurent_coefficients(f, "z", read("0"), 3, 2) == std::unexpected(MathError::domain_error), "from > to");
}

auto discs(TestContext& t) -> void {
    const auto in = [](std::string_view f, double r) { return isolated_singularities(read(f), "z", {0.0, 0.0}, r); };
    const auto refused = [&](std::string_view f, double r) { return in(f, r).transform([](const auto& v) { return v.size(); }); };
    const auto csc = in("1/sin(pi*z)", 2.5);
    t.expect_that(csc, [&](const auto& got) { return got.front().residue.transform([&](const auto& value) { return got.size() == 5 && is_same(got.front().point, "0") && is_same(value, "1/pi") &&
                 std::ranges::all_of(got, [](const Singularity& s) { return s.kind == Kind::pole && s.order == -1; }); }).value_or(false); },
             "1/sin(pi z)");
    const auto quartic = in("1/(z^4 + 1)", 2.0);
    t.expect(quartic && quartic->size() == 4, "four roots of -1");
    const auto golden = in("1/(z^2 - z - 1)", 1.0);
    t.expect_that(golden, [&](const auto& got) { return got.front().residue.transform([&](const auto& value) { return got.size() == 1 && is_same(got.front().point, "(1 - 5^(1/2))/2") && is_same(value, "-5^(-1/2)"); }).value_or(false); },
             "one of two");
    const auto mixed = in("exp(1/z)*sin(z)/(z*(z - 2)^2)", 3.0);
    t.expect(mixed && mixed->size() == 2 && mixed->front().kind == Kind::essential && mixed->back().order == -2, "exp(1/z) and a pole");
    const auto wave = in("1/(cosh(z) - 1)", 7.0);
    t.expect(wave && wave->size() == 3 && std::ranges::all_of(*wave, [](const Singularity& s) { return s.order == -2; }), "cosh z = 1");
    const auto half = in("1/(2 + cos(z))", 4.0);
    t.expect_that(half, [&](const auto& got) { return got.size() == 4 && std::abs(std::abs(eval_complex(got.front().point, {}).value_or(std::complex<double>{std::nan("")})) - std::hypot(std::numbers::pi, std::acosh(2.0))) < 1e-12; },
             "cos z = -2");
    const auto gaussian = in("1/(z^2 + i*z + 2)", 5.0);
    t.expect(gaussian && gaussian->size() == 2 && is_same(gaussian->front().point, "i"), "coefficients with i");
    const auto cubic = in("1/((z^3 - 1)*(z^3 + z^2*(2 - i) - 2*i*z^2))", 1.5);
    t.expect(cubic && std::ranges::any_of(*cubic, [](const Singularity& s) { return s.order == -2; }), "z^2 factored out");
    t.expect(refused("1/(z + exp(z))", 5.0) == std::unexpected(MathError::not_implemented), "a transcendental equation");
    t.expect(refused("1/(z^5 - z + 1)", 5.0) == std::unexpected(MathError::not_implemented), "no radicals");
    t.expect(refused("ln(z)", 1.0) == std::unexpected(MathError::not_implemented), "a branch point");
    t.expect(refused("1/z", -1.0) == std::unexpected(MathError::domain_error), "a negative radius");
    t.expect_that(in("exp(z) + z^2", 9.0), [&](const auto& value) { return value.empty(); }, "an entire function");
    const auto zeros = complex_zeros(read("z^3*(z - 1)^2*sin(z)/(z + 1)"), "z", {}, 2.0);
    t.expect(zeros && zeros->size() == 2 && zeros->front().multiplicity == 4 && zeros->back().multiplicity == 2, "zeros");
    // An exponent that is not simplified.
    t.expect(is_same(complex_residue(Expr::power(Expr::symbol("z"), Expr::product({read("-1"), read("1")})), "z", read("0")), "1"), "z^(-1*1)");
    t.expect_that(complex_zeros(read("exp(z)"), "z", {}, 9.0), [&](const auto& value) { return value.empty(); }, "exp has none");
    t.expect(complex_zeros(read("z - z"), "z", {}, 1.0).transform([](const auto& v) { return v.size(); }) == std::unexpected(MathError::domain_error), "the zero function");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.singularities")
        .test("residues", residues)
        .test("kinds", kinds)
        .test("laurent", laurent)
        .test("discs", discs)
        .run();
}
