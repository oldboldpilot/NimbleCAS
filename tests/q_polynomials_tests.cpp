// Tests for nimblecas.q_polynomials. Reference values: the defining sums of DLMF in the exact rational
// arithmetic of Python, and identities.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigratpoly.ratpoly;
import nimblecas.orthopoly;
import nimblecas.q_polynomials;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto rational(std::string_view s) -> BigRational { return BigRational::from_string(s).value_or(BigRational::from_int(-987654321)); }
auto equal(TestContext& t, const Result<BigRational>& got, std::string_view want, std::source_location at = std::source_location::current()) -> void {
    t.expect(got == rational(want), std::format("line {}: {}, not {}", at.line(), got ? got->to_string() : "an error", want));
}
auto at(const Result<BigRationalPoly>& p, const BigRational& x) -> Result<BigRational> {
    return p.and_then([&](const BigRationalPoly& f) { return f.evaluate(x); });
}

auto table(TestContext& t) -> void {
    equal(t, at(q_hahn(4, rational("2/3"), rational("-1/2"), 6, rational("1/3")), rational("2/5")), "211396157867771412653/202467079321439625000");
    equal(t, at(big_q_jacobi(4, rational("2/3"), rational("-1/2"), rational("5"), rational("1/3")), rational("2/5")), "-39023045728/1113246028125");
    equal(t, at(little_q_jacobi(4, rational("2/3"), rational("-1/2"), rational("1/3")), rational("2/5")), "-111948491057131/24592616803125");
    equal(t, at(q_laguerre(4, rational("2/3"), rational("1/3")), rational("2/5")), "1264003265081/1228219200000");
    equal(t, at(stieltjes_wigert(4, rational("1/3")), rational("2/5")), "1667304157/1166400000");
    equal(t, at(discrete_q_hermite_1(4, rational("1/3")), rational("2/5")), "-33836/455625");
    equal(t, at(discrete_q_hermite_2(4, rational("1/3")), rational("2/5")), "266516/625");
    equal(t, at(askey_wilson(4, rational("2/3"), rational("-1/2"), rational("5"), rational("3/4"), rational("1/3")), rational("13/12")), "54620039075/125524238436");
    equal(t, at(al_salam_chihara(4, rational("2/3"), rational("-1/2"), rational("1/3")), rational("13/12")), "5740/729");
    equal(t, at(continuous_q_ultraspherical(4, rational("2/3"), rational("1/3")), rational("13/12")), "1952993/663552");
    equal(t, at(continuous_q_hermite(4, rational("1/3")), rational("13/12")), "42211/3888");
    equal(t, at(continuous_q_inverse_hermite(4, rational("1/3")), rational("5/12")), "35617/1296");
    equal(t, at(continuous_q_jacobi(4, rational("2/3"), rational("-1/2"), rational("1/3")), rational("13/12")), "236147035729/247571251200");
    equal(t, at(q_racah(4, rational("2/3"), rational("-1/2"), rational("5"), rational("3/4"), rational("1/3")), rational("2/5")), "3058938401299/322770546875");
    equal(t, exact_q_pochhammer(rational("2/3"), rational("1/3"), 5), "3331825/14348907");
    equal(t, exact_q_pochhammer(rational("2/3"), rational("1/3"), -3), "-1/85");
    equal(t, exact_basic_hypergeometric(3, std::vector{rational("2/3")}, std::vector{rational("-1/2"), rational("5")}, rational("1/3"), rational("3/4")), "20819/4864");
    equal(t, exact_basic_hypergeometric(3, std::vector{rational("2/3"), rational("3/4")}, {}, rational("1/3"), rational("-1/2")), "1424325/512");
    equal(t, q_binomial(7, 3, rational("1/3")), "925771/531441");
    equal(t, q_stirling(5, 3, rational("1/3")), "775/81");
    equal(t, q_euler_number(5, 2, rational("1/3")), "220/177147");
    // 17.3.7: beta_1 = 1 / (1 - q) - 2 q^x / (1 - q^2), and beta_2 at q = 1/2 and q^x = 3.
    equal(t, q_bernoulli_polynomial(1, rational("1/2")).transform([](const auto& p) { return p.coefficient(1); }), "-8/3");
    equal(t, q_bernoulli_polynomial(1, rational("1/2")).transform([](const auto& p) { return p.coefficient(0); }), "2");
    equal(t, q_bernoulli_polynomial(2, rational("1/2")).and_then([](const auto& p) { return p.evaluate(rational("3")); }), "236/7");
    equal(t, at(q_hahn(4, rational("2/3"), rational("-1/2"), 6, rational("-5/2")), rational("2/5")), "-1721588506681204145733971/320622843614217109504");
    equal(t, at(big_q_jacobi(4, rational("2/3"), rational("-1/2"), rational("5"), rational("-5/2")), rational("2/5")), "99567532383339768821/59604414352913760000");
    equal(t, at(little_q_jacobi(4, rational("2/3"), rational("-1/2"), rational("-5/2")), rational("2/5")), "-2125835868751849701/125152240000000000");
    equal(t, at(q_laguerre(4, rational("2/3"), rational("-5/2")), rational("2/5")), "-8320/3968853");
    equal(t, at(stieltjes_wigert(4, rational("-5/2")), rational("2/5")), "234106777/47626236");
    equal(t, at(discrete_q_hermite_1(4, rational("-5/2")), rational("2/5")), "13776499/40000");
    equal(t, at(discrete_q_hermite_2(4, rational("-5/2")), rational("2/5")), "36048/78125");
    equal(t, at(askey_wilson(4, rational("2/3"), rational("-1/2"), rational("5"), rational("3/4"), rational("-5/2")), rational("13/12")), "11090531276461/1572864");
    equal(t, at(al_salam_chihara(4, rational("2/3"), rational("-1/2"), rational("-5/2")), rational("13/12")), "-3737/256");
    equal(t, at(continuous_q_ultraspherical(4, rational("2/3"), rational("-5/2")), rational("13/12")), "-40428224/4111522821");
    equal(t, at(continuous_q_hermite(4, rational("-5/2")), rational("13/12")), "26945/2592");
    equal(t, at(continuous_q_inverse_hermite(4, rational("-5/2")), rational("5/12")), "3455701/810000");
    equal(t, at(continuous_q_jacobi(4, rational("2/3"), rational("-1/2"), rational("-5/2")), rational("13/12")), "5647462340608/2063585638428363");
    equal(t, at(q_racah(4, rational("2/3"), rational("-1/2"), rational("5"), rational("3/4"), rational("-5/2")), rational("2/5")), "604049615061376623992712/5172998126475375151841875");
    equal(t, exact_q_pochhammer(rational("2/3"), rational("-5/2"), 5), "1564403/1944");
    equal(t, exact_q_pochhammer(rational("2/3"), rational("-5/2"), -3), "421875/497743");
    equal(t, exact_basic_hypergeometric(3, std::vector{rational("2/3")}, std::vector{rational("-1/2"), rational("5")}, rational("-5/2"), rational("3/4")), "821227969/808582500");
    equal(t, exact_basic_hypergeometric(3, std::vector{rational("2/3"), rational("3/4")}, {}, rational("-5/2"), rational("-1/2")), "26000840653/26367187500");
    equal(t, q_binomial(7, 3, rational("-5/2")), "196627431/4096");
    equal(t, q_stirling(5, 3, rational("-5/2")), "351/16");
    equal(t, q_euler_number(5, 2, rational("-5/2")), "-38671875/1024");
}

auto identities(TestContext& t) -> void {
    // [5, 2] = 1 + q + 2 q^2 + 2 q^3 + 2 q^4 + q^5 + q^6 (26.9.8).
    t.with(gaussian_polynomial(5, 2), "gaussian_polynomial gives a value", [&](const auto& value) {
        t.expect(value.to_string("q") == "1 + (1)*q + (2)*q^2 + (2)*q^3 + (2)*q^4 + (1)*q^5 + (1)*q^6", value.to_string("q"));
    });
    equal(t, q_binomial(10, 4, rational("1")), "210");
    equal(t, q_binomial(4, 2, rational("-1")), "2");
    equal(t, q_binomial(4, 5, rational("3")), "0");
    // beta = q gives U_n.
    t.expect_that(zip_results(continuous_q_ultraspherical(5, rational("1/3"), rational("1/3")), chebyshev_u(5)), [&](const auto& made) {
        const auto& [first, second] = made;
        return first.is_equal(to_bigratpoly(second));
    }, "U_5");
    const auto f = BigRationalPoly::from_coeffs({rational("0"), rational("1"), rational("2"), rational("3")});
    const auto d = q_derivative(f, rational("2"));
    t.with(d, "d has a value", [&](const auto& value) {
        t.expect(value.to_string() == "1 + (6)*x + (21)*x^2", value.to_string());
    });
    t.expect_that(d.and_then([&](const auto& value) { return q_antiderivative(value, rational("2")); }), [&](const auto& got) {
        return got.is_equal(f);
    }, "the antiderivative");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto open = std::unexpected(MathError::not_implemented);
    const auto refused = [](const Result<BigRationalPoly>& p, const std::unexpected<MathError>& e) {
        return p.transform([](const BigRationalPoly&) { return 0; }) == e;
    };
    const auto zero = rational("0");
    const auto one = rational("1");
    const auto half = rational("1/2");
    t.expect(refused(stieltjes_wigert(-1, half), domain) && refused(stieltjes_wigert(201, half), open) && refused(stieltjes_wigert(2, one), domain) &&
                 refused(stieltjes_wigert(2, rational("-1")), domain),
             "Stieltjes-Wigert");
    t.expect(refused(q_hahn(3, half, half, 2, half), domain) && refused(q_hahn(3, half, half, 3, zero), domain), "q-Hahn");
    // 1 - a q^2 = 0 for a = 4 and q = 1/2.
    t.expect(refused(big_q_jacobi(3, rational("4"), half, half, half), domain) && big_q_jacobi(1, rational("4"), half, half, half).has_value(), "big q-Jacobi");
    t.expect(refused(continuous_q_jacobi(2, zero, half, half), domain) && refused(continuous_q_inverse_hermite(2, zero), domain), "the Askey-Wilson class");
    // 1 - a / q = 0.
    t.expect(exact_q_pochhammer(half, half, -1) == domain, "a pole of the factorial");
    t.expect(exact_q_pochhammer(half, zero, -1) == domain && exact_q_pochhammer(half, half, 201) == open, "the factorial");
    const auto code = [](const auto& r) { return r.error_or(MathError::syntax_error); };
    t.expect(code(q_bernoulli_polynomial(-1, rational("1/2"))) == MathError::domain_error && code(q_bernoulli_polynomial(3, zero)) == MathError::domain_error && code(q_bernoulli_polynomial(3, one)) == MathError::domain_error && code(q_bernoulli_polynomial(1, rational("-1"))) == MathError::domain_error, "q-Bernoulli");
    t.expect(exact_basic_hypergeometric(2, {}, {}, zero, one) == domain && q_stirling(3, 2, one) == domain && q_euler_number(3, 2, zero) == domain, "sums");
    t.expect(refused(gaussian_polynomial(-1, 0), domain), "the Gaussian polynomial");
    t.expect(refused(q_antiderivative(BigRationalPoly::from_coeffs({zero, one}), rational("-1")), domain), "1 + q = 0");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.q_polynomials").test("table", table).test("identities", identities).test("refusals", refusals).run();
}
