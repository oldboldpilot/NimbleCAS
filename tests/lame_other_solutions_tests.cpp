// Tests for nimblecas.lame_other_solutions. The tables are from another program in mpmath with 34 to 40 digits: quadrature of
// 29.17.1, the condition that the Frobenius series at a pole has no logarithm, a Taylor integrator, and shooting.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.lame_functions;
import nimblecas.lame_other_solutions;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;
using Complex = std::complex<double>;

namespace {

auto near(TestContext& t, const Result<Complex>& got, Complex want, std::string_view what, double tolerance = 4e-16) -> void {
    t.expect_that(got, [&](Complex v) { return std::abs(v - want) <= tolerance * std::abs(want); }, what);
}
auto near(TestContext& t, const Result<double>& got, double want, std::string_view what, double tolerance = 4e-16) -> void {
    t.expect_that(got, [&](double v) { return std::abs(v - want) <= tolerance * std::abs(want); }, what);
}

auto second(TestContext& t) -> void {
    using enum LamePolynomial;
    near(t, lame_polynomial_second(s, 0, 0, 0.25, {0.5, 0.25}), {-0.61922563446516700761, -0.4496082338105394629}, "beside sn, k^2 = 1/4");
    near(t, lame_polynomial_second(s, 0, 0, 0.5, {1, 1.5}), {0.20240288099317195296, -0.15362704068695236527}, "beside sn, k^2 = 1/2");
    near(t, lame_polynomial_second(s, 0, 0, 0.75, -2.0), {0.78619405488914804623, 1.4629433970316599533}, "beside sn, k^2 = 3/4");
    near(t, lame_polynomial_second(c, 0, 0, 0.25, {0.5, 0.25}), {0.38850272692793736444, -0.58760857344853991918}, "beside cn, k^2 = 1/4");
    near(t, lame_polynomial_second(c, 0, 0, 0.5, {1, 1.5}), {0.16797892354599006812, 0.20559866008509832483}, "beside cn, k^2 = 1/2");
    near(t, lame_polynomial_second(c, 0, 0, 0.75, -2.0), {-1.801461919708791779, -0.063721313809960107892}, "beside cn, k^2 = 3/4");
    near(t, lame_polynomial_second(d, 0, 0, 0.25, {0.5, 0.25}), {0.61320866552988861302, -1.3043479554193699125}, "beside dn, k^2 = 1/4");
    near(t, lame_polynomial_second(d, 0, 0, 0.5, {1, 1.5}), {0.31673140044958939198, 0.36116856493923248432}, "beside dn, k^2 = 1/2");
    near(t, lame_polynomial_second(d, 0, 0, 0.75, -2.0), {-2.3818191682910711144, -0.49258875573005194226}, "beside dn, k^2 = 3/4");
    // Near i K' = 1.8540746773013719184 i, where E is c t^(-nu) and F is t^(nu+1) / ((2 nu + 1) c), for nu = 4 and nu = 7.
    const Complex near_pole{1e-3, 1.8540746773013719};
    const auto product = [&](LamePolynomial kind, int n) { return zip_results(lame_polynomial_second(kind, n, 1, 0.5, near_pole), complex_lame_polynomial(kind, n, 1, 0.5, near_pole)).transform([](const auto& v) { return std::get<0>(v) * std::get<1>(v) * 1e3; }); };
    near(t, product(u, 2), 1.0 / 9.0, "0 at i K', nu = 4", 1e-5);
    near(t, product(scd, 2), 1.0 / 15.0, "0 at i K', nu = 7", 1e-5);
}

auto algebraic(TestContext& t) -> void {
    near(t, lame_algebraic_eigenvalue(0, 0, 0.25), 0.3125, "(1 + k^2) / 4");
    near(t, lame_algebraic_eigenvalue(1, 0, 0.5), 1.0089745962155613532, "nu = 3/2");
    near(t, lame_algebraic_eigenvalue(1, 1, 0.5), 2.7410254037844386468, "nu = 3/2");
    near(t, lame_algebraic_eigenvalue(2, 1, 0.25), 3.2073668962062940139, "nu = 5/2");
    near(t, lame_algebraic_eigenvalue(5, 0, 0.75), 4.7576451451753963712, "nu = 11/2");
    near(t, lame_algebraic_eigenvalue(5, 3, 0.75), 25.11230511241284875, "nu = 11/2");
    near(t, lame_algebraic_eigenvalue(5, 5, 0.75), 33.080634731350856906, "nu = 11/2");
    near(t, lame_algebraic_ec(1, 0, 0.5, 0.5), 1.5666099888700576331, "even");
    near(t, lame_algebraic_es(1, 0, 0.5, 0.5), 1.5122925154219735144, "odd");
    near(t, lame_algebraic_ec(2, 1, 0.25, -3.0), 0.73149007861942840373, "even");
    near(t, lame_algebraic_es(2, 1, 0.25, -3.0), -0.033151732851937131661, "odd");
    near(t, lame_algebraic_ec(2, 2, 0.25, {0.75, 1}), {-1.4656086715748170188, 4.7036173762858524781}, "even, complex z");
    near(t, lame_algebraic_es(2, 2, 0.25, {0.75, 1}), {2.3398234720590270335, 0.73562431649974288629}, "odd, complex z");
    near(t, lame_algebraic_ec(5, 3, 0.75, {2.5, -2.25}), {0.79475244967988179281, 0.54883686024165481648}, "even, complex z");
    near(t, lame_algebraic_es(5, 3, 0.75, {2.5, -2.25}), {-0.57051390893737048483, -0.29089774264983470809}, "odd, complex z");
}

auto wangerin(TestContext& t) -> void {
    near(t, lame_wangerin_eigenvalue(0.5, 0, 0.25), 2.0517279399131717407, "nu = 1/2");
    near(t, lame_wangerin(0.5, 0, 0.25, 0.75), 0.57359288405973940326, "nu = 1/2");
    near(t, lame_wangerin_eigenvalue(0.0, 3, 0.5), 11.484320176738079965, "nu = 0: (4 pi / (2 K))^2");
    near(t, lame_wangerin(0.0, 3, 0.5, 1.0), -0.07222147337482442813, "nu = 0: a sine");
    near(t, lame_wangerin_eigenvalue(-0.5, 1, 0.5), 1.547634009911641149, "nu = -1/2");
    near(t, lame_wangerin(-0.5, 1, 0.5, 0.25), 0.48701617458957705456, "nu = -1/2");
    t.expect(lame_wangerin(1.5, 2, 0.5, 0.0) == 0.0, "at 0");
}

auto refusals(TestContext& t) -> void {
    const auto domain = std::unexpected(MathError::domain_error);
    const auto missing = std::unexpected(MathError::not_implemented);
    using enum LamePolynomial;
    t.expect(lame_polynomial_second(u, 1, 2, 0.5, 1.0) == domain && lame_polynomial_second(u, 1, 0, 1.0, 1.0) == domain && lame_polynomial_second(u, 1, 0, 0.5, std::nan("")) == domain, "second");
    t.expect(lame_algebraic_eigenvalue(-1, 0, 0.5) == domain && lame_algebraic_eigenvalue(2, 3, 0.5) == domain && lame_algebraic_ec(2, 1, 0.0, 1.0) == domain && lame_algebraic_es(1, 0, 0.5, {0.0, 3.0}) == domain, "algebraic");
    t.expect(lame_wangerin_eigenvalue(-0.75, 0, 0.5) == domain && lame_wangerin_eigenvalue(1.0, -1, 0.5) == domain && lame_wangerin(1.0, 0, 0.5, -0.1) == domain && lame_wangerin(1.0, 0, 0.5, 4.0) == domain, "Wangerin");
    t.expect(lame_algebraic_eigenvalue(301, 0, 0.5) == missing && lame_wangerin_eigenvalue(301.0, 0, 0.5) == missing && lame_wangerin_eigenvalue(1.0, 0, 0.9999) == missing && lame_algebraic_ec(1, 0, 0.5, 1e16) == missing, "too large");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.lame_other_solutions").test("second", second).test("algebraic", algebraic).test("wangerin", wangerin).test("refusals", refusals).run(); }
