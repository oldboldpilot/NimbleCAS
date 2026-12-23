// Tests for nimblecas.mvresultant. The resultants and discriminants are from sympy (resultant,
// discriminant, subresultants) and from hand derivation.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.bigint;
import nimblecas.mvpoly;
import nimblecas.mvresultant;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto q(std::int64_t v) -> BigRational { return BigRational::from_int(v); }
auto X(std::size_t e = 1) -> MvPoly { return MvPoly::variable("x", e); }
auto Y(std::size_t e = 1) -> MvPoly { return MvPoly::variable("y", e); }
auto A(std::size_t e = 1) -> MvPoly { return MvPoly::variable("a", e); }
auto k(std::int64_t v) -> MvPoly { return MvPoly::constant(q(v)); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.mvresultant")
        .test("resultant_closed_forms",
              [](TestContext& t) {
                  // res(x^2 - a, x^2 - b; x) = (a - b)^2.
                  const auto r1 = resultant_in(X(2) - A(), X(2) - MvPoly::variable("b"), "x");
                  t.expect(r1 && *r1 == (A() - MvPoly::variable("b")).pow(2), "(a-b)^2");
                  // res(x*y - 1, x^2 + y^2 - 4; x) = y^4 - 4 y^2 + 1.
                  const auto r2 = resultant_in(X() * Y() - k(1), X(2) + Y(2) - k(4), "x");
                  t.expect(r2 && *r2 == Y(4) - k(4) * Y(2) + k(1), "y^4 - 4 y^2 + 1");
                  // res(x^2 y + 1, x + y; x) = y^3 + 1.
                  const auto r3 = resultant_in(X(2) * Y() + k(1), X() + Y(), "x");
                  t.expect(r3 && *r3 == Y(3) + k(1), "y^3 + 1");
                  // res(x^4 + x^2 + a, x^2 + a; x) = a^4.
                  const auto r4 = resultant_in(X(4) + X(2) + A(), X(2) + A(), "x");
                  t.expect(r4 && *r4 == A(4), "a^4");
                  // A common factor makes the resultant zero.
                  const auto r5 = resultant_in((X() - A()) * (X() + k(1)), (X() - A()) * (X() + k(2)), "x");
                  t.expect(r5 && r5->is_zero(), "common factor");
              })
        .test("discriminant_closed_forms",
              [](TestContext& t) {
                  // disc(x^2 + b x + c; x) = b^2 - 4 c.
                  const auto d1 = discriminant_in(X(2) + MvPoly::variable("b") * X() + MvPoly::variable("c"), "x");
                  t.expect(d1 && *d1 == MvPoly::variable("b", 2) - k(4) * MvPoly::variable("c"), "b^2 - 4 c");
                  // disc(x^3 + a x + b; x) = -4 a^3 - 27 b^2.
                  const auto d2 = discriminant_in(X(3) + A() * X() + MvPoly::variable("b"), "x");
                  t.expect(d2 && *d2 == k(-4) * A(3) - k(27) * MvPoly::variable("b", 2), "-4 a^3 - 27 b^2");
                  // A polynomial free of x has no discriminant in x.
                  t.expect(discriminant_in(A() + Y(), "x") == std::unexpected(MathError::domain_error), "free of x");
              })
        .test("pseudo_division_identity",
              [](TestContext& t) {
                  // lc(b)^power a = q b + r, deg_x r < deg_x b.
                  const MvPoly a = X(3) * Y() + X() * A() + k(1);
                  const MvPoly b = Y() * X(2) + k(1);
                  const auto pd = pseudo_divide(a, b, "x");
                  t.expect(pd.has_value(), "divides");
                  const MvPoly lead = Y();  // lc_x(b)
                  const MvPoly scaled = a.scalar_mul(q(1)) * (lead.pow(static_cast<std::size_t>(pd->power)));
                  t.expect(scaled == pd->quotient * b + pd->remainder, "the identity");
                  t.expect(pd->remainder.degree_in("x") < b.degree_in("x"), "remainder degree");
                  t.expect(pseudo_divide(a, k(0) * X(), "x") == std::unexpected(MathError::division_by_zero), "zero divisor");
              })
        .test("coefficients_and_content",
              [](TestContext& t) {
                  const MvPoly p = Y() * X(2) + (A() + k(1)) * X() + k(3);
                  const auto c = coefficients_in(p, "x");
                  t.expect(c && c->size() == 3 && c->at(0) == k(3) && c->at(2) == Y(), "coefficients low degree first");
                  t.expect(leading_coefficient_in(p, "x") == Y(), "leading coefficient in x");
                  // content in x of 6 x^2 y + 3 x y = 3 x y * (2 x + 1); the content is 3 y up to a unit, made monic -> y.
                  const auto cont = content_in(k(6) * X(2) * Y() + k(3) * X() * Y(), "x");
                  t.expect(cont && *cont == Y(), "content in x");
                  const auto value = replace_variable(p, "x", q(2));
                  t.expect(value && *value == k(4) * Y() + k(2) * A() + k(5), "value at x = 2");
              })
        .test("subresultants_detect_common_factor",
              [](TestContext& t) {
                  // S_0 is the resultant.
                  const MvPoly a = X(4) + X(2) + A();
                  const MvPoly b = X(2) + A();
                  const auto s = subresultants(a, b, "x");
                  t.expect(s && s->size() == 2 && s->front() == A(4), "S_0 is the resultant");
                  // Two polynomials sharing (x - a): the resultant vanishes, and at a generic a the gcd has degree 1,
                  // so the principal subresultant psc_1 is nonzero and psc_0 = 0.
                  const MvPoly f = (X() - A()) * (X(2) + k(1));
                  const MvPoly g = (X() - A()) * (X() + k(2));
                  const auto psc = principal_subresultants(f, g, "x");
                  t.expect(psc && psc->size() == 2 && psc->at(0).is_zero() && !psc->at(1).is_zero(), "gcd of degree 1");
              })
        .run();
}
