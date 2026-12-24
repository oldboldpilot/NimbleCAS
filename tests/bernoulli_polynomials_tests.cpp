// Tests for nimblecas.bernoulli_polynomials. Reference values are from sympy and, for the generalized polynomials,
// from a series of the generating function there.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.diophantine;
import nimblecas.bernoulli_polynomials;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto r(std::string_view s) -> BigRational { return BigRational::from_string(s).value_or(BigRational{}); }
// The coefficients from degree 0.
auto check(TestContext& t, const Result<BigRationalPoly>& p, std::initializer_list<std::string_view> want, std::string_view what) -> void {
    const BigRationalPoly expected = BigRationalPoly::from_coeffs(want | std::views::transform(r) | std::ranges::to<std::vector>());
    t.expect(p.transform([&](const BigRationalPoly& v) { return v.is_equal(expected); }).value_or(false), what);
}

auto polynomials(TestContext& t) -> void {
    check(t, bernoulli_polynomial(7), {"0", "1/6", "0", "-7/6", "0", "7/2", "-7/2", "1"}, "B_7(x)");
    check(t, bernoulli_polynomial(0), {"1"}, "B_0(x)");
    check(t, bernoulli_polynomial(1), {"-1/2", "1"}, "B_1(x)");
    check(t, euler_polynomial(6), {"0", "-3", "0", "5", "0", "-3", "1"}, "E_6(x)");
    check(t, euler_polynomial(0), {"1"}, "E_0(x)");
    check(t, generalized_bernoulli_polynomial(4, 3), {"19/10", "-9", "12", "-6", "1"}, "B_4^(3)(x)");
    check(t, generalized_euler_polynomial(4, 3), {"-3", "0", "9", "-6", "1"}, "E_4^(3)(x)");
    check(t, generalized_bernoulli_polynomial(3, -2), {"3/2", "7/2", "3", "1"}, "B_3^(-2)(x)");
    check(t, generalized_euler_polynomial(3, -2), {"5/2", "9/2", "3", "1"}, "E_3^(-2)(x)");
    check(t, power_sum_polynomial(3), {"0", "0", "1/4", "1/2", "1/4"}, "the sum of cubes");
    check(t, power_sum_polynomial(0), {"0", "1"}, "the sum of m ones");
}
auto numbers(TestContext& t) -> void {
    t.expect(bernoulli_number(60) == r("-1215233140483755572040304994079820246041491/56786730"), "B_60");
    t.expect(bernoulli_number(1) == r("-1/2") && bernoulli_number(9) == r("0"), "B_1 and B_9");
    t.expect_that(bernoulli_numbers(60), [](const std::vector<BigRational>& v) { return v.size() == 61 && v.back() == r("-1215233140483755572040304994079820246041491/56786730"); }, "B_0 .. B_60");
    t.expect_error(bernoulli_numbers(5001), MathError::not_implemented, "more than 5000");
    const auto list = [](auto f) { return std::views::iota(0, 10) | std::views::transform([&](int n) { return f(n).value_or(BigInt::from_i64(-999)).to_string(); }) | std::ranges::to<std::vector>(); };
    t.expect(list(genocchi_number) == std::vector<std::string>{"0", "1", "-1", "0", "1", "0", "-3", "0", "17", "0"}, "Genocchi numbers");
    t.expect(list(tangent_number) == std::vector<std::string>{"0", "1", "0", "2", "0", "16", "0", "272", "0", "7936"}, "tangent numbers");
}
auto periodic(TestContext& t) -> void {
    // B_2(x) = x^2 - x + 1/6, E_1(x) = x - 1/2.
    t.expect(periodic_bernoulli(2, r("-5/3")) == r("-1/18") && periodic_bernoulli(2, r("7")) == r("1/6"), "B~_2");
    t.expect(periodic_euler(1, r("-2/3")) == r("1/6") && periodic_euler(1, r("9/4")) == r("-1/4") && periodic_euler(1, r("-1")) == r("1/2"), "E~_1");
}
auto characters(TestContext& t) -> void {
    // The character modulo 4 with chi(3) = -1.
    const auto number = [&](std::int64_t n, std::uint64_t modulus = 4, std::uint64_t index = 1) {
        return diophantine::dirichlet_character(modulus, index).and_then([&](const auto& chi) { return character_bernoulli_number(n, chi); }).transform([](const CyclotomicRational& v) {
            return v.numerator.coefficients.front().to_string() + "/" + v.denominator.to_string();
        }).value_or("no value");
    };
    t.expect(number(1) == "-1/2" && number(3) == "3/2" && number(5) == "-25/2" && number(2) == "0/1", "B_(n, chi) modulo 4");
    // The sum begins with a = 1: B_1(1) and not B_1(0).
    t.expect(number(1, 1, 0) == "1/2" && number(2, 1, 0) == "1/6", "B_(n, chi) modulo 1");
}
auto refusals(TestContext& t) -> void {
    const auto is = [](MathError e) { return [e](const auto& v) { return v.error_or(MathError::syntax_error) == e; }; };
    const auto domain = is(MathError::domain_error);
    const auto large = is(MathError::not_implemented);
    t.expect(domain(bernoulli_polynomial(-1)) && domain(euler_polynomial(-1)) && domain(generalized_euler_polynomial(-1, 2)) && domain(genocchi_number(-1)) && domain(tangent_number(-1)) && domain(power_sum_polynomial(-1)) && domain(periodic_euler(-1, r("1"))), "a negative order");
    t.expect(large(bernoulli_polynomial(401)) && large(euler_polynomial(401)) && large(generalized_bernoulli_polynomial(151, 1)) && large(generalized_bernoulli_polynomial(3, -101)), "a large order");
    t.expect(domain(character_bernoulli_number(1, diophantine::DirichletCharacter{})) && domain(character_bernoulli_number(1, diophantine::DirichletCharacter{2, 1, {std::nullopt, 5}})), "a malformed character");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.bernoulli_polynomials").test("polynomials", polynomials).test("numbers", numbers).test("periodic functions", periodic).test("characters", characters).test("refusals", refusals).run();
}
