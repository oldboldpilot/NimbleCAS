// Tests for nimblecas.painleve_rational. The polynomials are those of DLMF 32.8.7 and of a separate computer
// algebra program, which also checked that the six families solve the fourth equation.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.painleve_rational;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

// Coefficients from the constant term up.
auto poly(std::initializer_list<std::int64_t> c) -> BigRationalPoly {
    return BigRationalPoly::from_coeffs(c | std::views::transform([](std::int64_t v) { return BigRational::from_int(v); }) | std::ranges::to<std::vector>());
}
auto is(const BigRationalPoly& want) {
    return [want](const BigRationalPoly& p) { return p.is_equal(want); };
}
auto rational(std::string_view text) -> BigRational { return BigRational::from_string(text).value_or(BigRational::from_int(-999)); }

auto polynomials(TestContext& t) -> void {
    t.expect_that(yablonskii_vorobev_polynomial(0), is(poly({1})), "Q_0");
    t.expect_that(yablonskii_vorobev_polynomial(1), is(poly({0, 1})), "Q_1");
    t.expect_that(yablonskii_vorobev_polynomial(3), is(poly({-80, 0, 0, 20, 0, 0, 1})), "Q_3");
    t.expect_that(yablonskii_vorobev_polynomial(4), is(poly({0, 11200, 0, 0, 0, 0, 0, 60, 0, 0, 1})), "Q_4");
    t.expect_that(yablonskii_vorobev_polynomial(6),
                  is(poly({-38'635'520'000, 0, 0, 19'317'760'000, 0, 0, 1'448'832'000, 0, 0, -17'248'000, 0, 0, 627'200, 0, 0, 18'480, 0, 0, 280, 0, 0, 1})), "Q_6");
    t.expect_that(generalized_hermite_polynomial(1, 2), is(poly({2, 0, 4})), "H_(1,2)");
    t.expect_that(generalized_hermite_polynomial(2, 1), is(poly({-2, 0, 4})), "H_(2,1), Hermite's H_2");
    t.expect_that(generalized_hermite_polynomial(3, 2), is(poly({72, 0, 144, 0, -96, 0, 64})), "H_(3,2)");
    t.expect_that(generalized_hermite_polynomial(3, 3), is(poly({0, -4320, 0, 0, 0, 2304, 0, 0, 0, 512})), "H_(3,3)");
    t.expect_that(generalized_okamoto_polynomial(0, 2).transform([](const auto& p) { return p.scale(BigRational::from_int(2)); }), is(poly({-3, 0, 2})), "Q_(0,2)");
    t.expect_that(generalized_okamoto_polynomial(2, 1).transform([](const auto& p) { return p.scale(BigRational::from_int(4)); }), is(poly({-9, 0, 12, 0, 4})), "Q_(2,1)");
    t.expect_that(generalized_okamoto_polynomial(2, 2).transform([](const auto& p) { return p.scale(BigRational::from_int(16)); }), is(poly({-567, 0, 0, 0, -504, 0, 0, 0, 16})), "Q_(2,2)");
}

auto solutions(TestContext& t) -> void {
    // 32.8.1 and 32.8.2: 1 / z - 3 z^2 / (z^3 + 4) = (4 - 2 z^3) / (z^4 + 4 z).
    t.expect_that(painleve2_rational(1), [](const auto& s) { return s.numerator.is_equal(poly({-1})) && s.denominator.is_equal(poly({0, 1})); }, "-1 / z");
    t.expect_that(painleve2_rational(2), [](const auto& s) { return s.numerator.is_equal(poly({4, 0, 0, -2})) && s.denominator.is_equal(poly({0, 4, 0, 0, 1})) && s.alpha == BigRational::from_int(2); }, "alpha = 2");
    t.expect_that(painleve2_rational(-2), [](const auto& s) { return s.numerator.is_equal(poly({-4, 0, 0, 2})); }, "alpha = -2");
    t.expect_that(painleve2_rational(0), [](const auto& s) { return s.numerator.is_zero() && s.denominator.is_equal(poly({1})); }, "alpha = 0");
    // 32.8.16 to 32.8.18: +-1 / z, -2z and -2z / 3 for (alpha, beta) = (+-2, -2), (0, -2) and (0, -2/9).
    using enum PainleveFourFamily;
    t.expect_that(painleve4_rational(hermite_first, 0, 1), [](const auto& s) { return s.alpha == BigRational::from_int(2) && s.beta == BigRational::from_int(-2) && s.numerator.is_equal(poly({1})) && s.denominator.is_equal(poly({0, 1})); }, "1 / z");
    t.expect_that(painleve4_rational(hermite_second, 1, 0), [](const auto& s) { return s.alpha == BigRational::from_int(-2) && s.numerator.is_equal(poly({-1})); }, "-1 / z");
    t.expect_that(painleve4_rational(hermite_third, 0, 0), [](const auto& s) { return s.alpha == BigRational::from_int(0) && s.beta == BigRational::from_int(-2) && s.numerator.is_equal(poly({0, -2})); }, "-2z");
    t.expect_that(painleve4_rational(okamoto_third, 0, 0), [](const auto& s) { return s.beta == rational("-2/9") && s.numerator.coefficient(1) == rational("-2/3") && s.denominator.is_equal(poly({1})); }, "-2z / 3");
}

auto refusals(TestContext& t) -> void {
    using enum PainleveFourFamily;
    const auto domain = MathError::domain_error;
    const auto large = MathError::not_implemented;
    t.expect_error(yablonskii_vorobev_polynomial(-1), domain, "n < 0");
    t.expect_error(yablonskii_vorobev_polynomial(26), large, "n > 25");
    t.expect_error(generalized_hermite_polynomial(0, -1), domain, "n < 0");
    t.expect_error(generalized_okamoto_polynomial(26, 0), large, "m > 25");
    t.expect_error(generalized_okamoto_polynomial(12, 12), large, "the degree 408");
    t.expect_error(generalized_hermite_polynomial(25, 15), large, "the degree 375");
    t.expect_error(painleve2_rational(std::numeric_limits<std::int64_t>::min()), large, "a large n");
    t.expect_error(painleve4_rational(hermite_first, 2, 0), domain, "w = 0");
    t.expect_error(painleve4_rational(hermite_second, 0, 2), domain, "w = 0");
    t.expect_error(painleve4_rational(hermite_third, 25, 0), large, "m = 25");
    t.expect_error(painleve4_rational(static_cast<PainleveFourFamily>(17), 1, 1), domain, "no family");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.painleve_rational").test("polynomials", polynomials).test("solutions", solutions).test("refusals", refusals).run();
}
