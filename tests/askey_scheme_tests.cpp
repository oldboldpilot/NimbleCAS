// Tests for nimblecas.askey_scheme. Reference values are from a separate program in rational arithmetic with
// another formula than the module: the recurrences where the module sums a series, and the series where it uses a
// recurrence.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.askey_scheme;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto r(std::int64_t a, std::int64_t b = 1) -> BigRational { return BigRational::make(BigInt::from_i64(a), BigInt::from_i64(b)).value_or(BigRational{}); }
auto same(const Result<BigRationalPoly>& p, const BigRationalPoly& want) -> bool { return p.transform([&](const BigRationalPoly& v) { return v.is_equal(want); }).value_or(false); }
auto value(TestContext& t, const Result<BigRationalPoly>& p, const BigRational& x, std::string_view want) -> void {
    const std::string got = p.and_then([&](const BigRationalPoly& f) { return f.evaluate(x); }).transform([](const BigRational& v) { return v.to_string(); }).value_or("no value");
    t.expect(got == want, std::format("{}, not {}", got, want));
}
auto poly(std::vector<BigRational> c) -> BigRationalPoly { return BigRationalPoly::from_coeffs(std::move(c)); }

auto values(TestContext& t) -> void {
    const BigRational x = r(3, 7);
    value(t, shifted_chebyshev_t(5), x, "-11041/16807");
    value(t, shifted_chebyshev_u(4), x, "1829/2401");
    value(t, shifted_legendre(6), x, "-3137/16807");
    value(t, exact_jacobi(5, r(1, 3), r(-5, 2)), x, "-4887341/14002632");
    value(t, exact_jacobi(4, r(-2), r(-1)), x, "220/2401");
    value(t, exact_ultraspherical(6, r(-3, 4)), x, "-2802497/120472576");
    value(t, exact_laguerre(5, r(-7, 2)), x, "-654747/21512960");
    value(t, hahn_polynomial(5, r(1, 2), r(2, 3), 9), x, "-129621629/110270727");
    value(t, krawtchouk_polynomial(6, r(2, 5), 6), x, "-44439987/3764768");
    value(t, meixner_polynomial(5, r(7, 2), r(1, 3)), x, "-6282509/4588311");
    value(t, charlier_polynomial(6, r(5, 3)), x, "-577532093/73530625");
    value(t, continuous_hahn_polynomial(5, {r(1, 2), r(1, 3)}, {r(3, 4), r(-2)}), x, "-2732254745/14751744");
    value(t, continuous_hahn_polynomial(4, {r(1, 2), r(1, 3)}, {r(3, 4), r(-2)}), x, "432979465/14751744");
    value(t, continuous_hahn_polynomial(3, {r(1, 2), r(1, 3)}, {r(3, 4), r(-2)}), x, "2221405/296352");
    value(t, meixner_pollaczek_polynomial(5, r(3, 4), r(1, 2)), x, "-15652639143/13445600000");
    value(t, wilson_polynomial(4, r(1, 2), r(1, 3), r(5, 4), r(2)), x, "-133983541175/2765952");
    value(t, continuous_dual_hahn_polynomial(5, r(1, 2), r(1, 3), r(5, 4)), x, "92000625816625/44609273856");
    value(t, racah_polynomial(4, r(-8), r(1, 2), r(1, 3), r(5, 4)), x, "489883059041/427752940160");
    value(t, dual_hahn_polynomial(5, r(1, 2), r(1, 3), 8), x, "494669101823/660399131700");
    value(t, pollaczek_polynomial(5, r(3, 4), r(1, 2), r(-2, 3), r(0)), r(3, 5), "308344729/583200000");
}
auto small_orders(TestContext& t) -> void {
    t.expect(same(shifted_chebyshev_t(2), poly({r(1), r(-8), r(8)})), "T*_2 = 8 x^2 - 8 x + 1");
    t.expect(same(shifted_legendre(2), poly({r(1), r(-6), r(6)})), "P*_2 = 6 x^2 - 6 x + 1");
    t.expect(same(bessel_polynomial(3, r(2)), poly({r(1), r(6), r(15), r(15)})), "y_3 = 15 x^3 + 15 x^2 + 6 x + 1");
    // The numerator polynomials of the Legendre functions Q_n: W_2 = 5 x^2 / 2 - 2 / 3.
    t.expect(same(associated_jacobi(2, r(0), r(0), r(1)), poly({r(-2, 3), r(0), r(5, 2)})), "associated Legendre");
    t.expect(same(associated_laguerre(1, r(1, 2), r(1)), poly({r(7, 4), r(-1, 2)})), "associated Laguerre");
    t.expect(same(associated_hermite(2, r(1, 2)), poly({r(-3), r(0), r(4)})), "associated Hermite");
    t.expect(disk_polynomial(4, 2, r(1, 2)) == std::vector{r(143, 15), r(-176, 15), r(16, 5)}, "R_(4,2)");
    const auto triangle = triangle_polynomial(4, 2, r(1, 2), r(1, 3), r(-1, 4)).value_or(std::vector<BigRationalPoly>{});
    BigRational sum;
    for (const BigRationalPoly& p : triangle | std::views::reverse) {
        sum = sum.multiply(r(2, 5)).add(p.evaluate(r(3, 7)).value_or(BigRational{}));
    }
    t.expect(triangle.size() == 3 && sum == r(21940193, 35562240), "P_(4,2) on the triangle");
}
auto refusals(TestContext& t) -> void {
    const auto is = [](MathError e) { return [e](const auto& r) { return r.error_or(MathError::syntax_error) == e; }; };
    const auto domain = is(MathError::domain_error);
    const auto large = is(MathError::not_implemented);
    t.expect(domain(shifted_chebyshev_t(-1)) && domain(exact_jacobi(-1, r(0), r(0))) && domain(wilson_polynomial(-1, r(1), r(1), r(1), r(1))) && domain(disk_polynomial(-1, 2, r(0))), "a negative order");
    t.expect(domain(hahn_polynomial(4, r(1), r(1), 3)) && domain(krawtchouk_polynomial(4, r(1, 2), 3)) && domain(dual_hahn_polynomial(4, r(1), r(1), 3)) && domain(triangle_polynomial(1, 2, r(0), r(0), r(0))), "n above N");
    constexpr std::int64_t huge = std::numeric_limits<std::int64_t>::max();
    t.expect(triangle_polynomial(huge, huge, r(0), r(0), r(0)) == std::unexpected(MathError::not_implemented), "an order whose double has no 64 bits");
    t.expect(domain(krawtchouk_polynomial(1, r(0), 3)) && domain(charlier_polynomial(1, r(0))) && domain(meixner_polynomial(2, r(-1), r(1, 2))) && domain(hahn_polynomial(2, r(-1), r(1), 3)), "a denominator 0");
    t.expect(large(associated_hermite(201, r(0))) && large(continuous_hahn_polynomial(201, {r(1), r(0)}, {r(1), r(0)})) && large(disk_polynomial(1, 201, r(0))), "a large order");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.askey_scheme").test("values", values).test("small orders", small_orders).test("refusals", refusals).run(); }
