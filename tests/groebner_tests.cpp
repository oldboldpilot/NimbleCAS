// Tests for nimblecas.groebner.
// @author Olumuyiwa Oluwasanmi
//
// Known answers: examples from Cox, Little and O'Shea, "Ideals, Varieties, and Algorithms"
// (sections 2.3, 2.7, 2.8 and 3.3), each confirmed with sympy 1.14 (groebner, reduced, solve),
// and small cases derived by hand.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigmatrix;
import nimblecas.mvpoly;
import nimblecas.groebner;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Polys = std::vector<MvPoly>;

const MvPoly x = MvPoly::variable("x");
const MvPoly y = MvPoly::variable("y");
const MvPoly z = MvPoly::variable("z");
const MvPoly t = MvPoly::variable("t");
const MvPoly u = MvPoly::variable("u");
const MvPoly v = MvPoly::variable("v");
const MvPoly one = MvPoly::one();

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return *BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d));
}
auto k(std::int64_t n, std::int64_t d = 1) -> MvPoly { return MvPoly::constant(q(n, d)); }

const auto lex3 = MonomialOrder::lex({"x", "y", "z"});
const auto lex2 = MonomialOrder::lex({"x", "y"});
const auto xy = std::vector<std::string>{"x", "y"};
const auto xyz = std::vector<std::string>{"x", "y", "z"};

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.groebner")
        .test("leading_terms_by_order",
              [](TestContext& c) {
                  // CLO 2.2: 4xy^2z + 4z^2 - 5x^3 + 7x^2z^2.
                  const auto f = k(4) * x * y.pow(2) * z + k(4) * z.pow(2) - k(5) * x.pow(3) +
                                 k(7) * x.pow(2) * z.pow(2);
                  const auto lead = [&](const MonomialOrder& o) {
                      const auto term = leading_term(f, o);
                      return term ? MvPoly::from_terms({*term}) : MvPoly::zero();
                  };
                  c.expect(lead(lex3) == k(-5) * x.pow(3), "lex");
                  c.expect(lead(MonomialOrder::grlex(xyz)) == k(7) * x.pow(2) * z.pow(2), "grlex");
                  c.expect(lead(MonomialOrder::grevlex(xyz)) == k(4) * x * y.pow(2) * z, "grevlex");
                  c.expect(lead(MonomialOrder::elimination({"z"}, {"x", "y"})) ==
                               k(7) * x.pow(2) * z.pow(2),
                           "block order: z first");
                  c.expect(!leading_term(MvPoly::zero(), lex3), "zero has no leading term");
                  c.expect(!leading_term(f, lex2), "z is not in the ring");
              })
        .test("division",
              [](TestContext& c) {
                  // CLO 2.3 example 2 and the remark after it: the divisor order matters.
                  const auto f = x.pow(2) * y + x * y.pow(2) + y.pow(2);
                  const auto a = divide(f, {x * y - one, y.pow(2) - one}, lex2);
                  c.expect(a && a->quotients == Polys{x + y, one} && a->remainder == x + y + one,
                           "(xy-1, y^2-1)");
                  const auto b = divide(f, {y.pow(2) - one, x * y - one}, lex2);
                  c.expect(b && b->quotients == Polys{x + one, x} && b->remainder == k(2) * x + one,
                           "(y^2-1, xy-1)");
                  const auto zero = divide(f, {MvPoly::zero()}, lex2);
                  c.expect(!zero && zero == std::unexpected(MathError::division_by_zero), "zero divisor");
                  const auto s = s_polynomial(x.pow(3) * y.pow(2) - x.pow(2) * y.pow(3) + x,
                                              k(3) * x.pow(4) * y + y.pow(2),
                                              MonomialOrder::grlex(xy));
                  // CLO 2.6: the S-polynomial is -x^3 y^3 + x^2 - y^3 / 3.
                  c.expect(s && *s == k(-1) * x.pow(3) * y.pow(3) + x.pow(2) - k(1, 3) * y.pow(3),
                           "S-polynomial");
              })
        .test("reduced_bases",
              [](TestContext& c) {
                  const auto a = groebner_basis(
                      {x.pow(3) - k(2) * x * y, x.pow(2) * y - k(2) * y.pow(2) + x},
                      MonomialOrder::grlex(xy));
                  c.expect(a && *a == Polys{x.pow(2), x * y, y.pow(2) - k(1, 2) * x}, "CLO 2.7");
                  const auto b = groebner_basis(
                      {x.pow(2) + y.pow(2) + z.pow(2) - one, x.pow(2) + z.pow(2) - y, x - z}, lex3);
                  c.expect(b && *b == Polys{x - z, y - k(2) * z.pow(2),
                                            z.pow(4) + k(1, 2) * z.pow(2) - k(1, 4)},
                           "CLO 2.8");
                  const auto none = groebner_basis({MvPoly::zero()}, lex2);
                  c.expect(none && none->empty(), "zero ideal");
                  const auto all = groebner_basis({x, x - one}, lex2);
                  c.expect(all && *all == Polys{one}, "unit ideal");
                  const auto spent = groebner_basis(
                      {x.pow(3) - k(2) * x * y, x.pow(2) * y - k(2) * y.pow(2) + x}, lex2,
                      Limits{5});
                  c.expect(!spent && spent == std::unexpected(MathError::not_converged), "budget");
                  c.expect(!groebner_basis({z}, lex2), "foreign variable");
                  c.expect(!groebner_basis({x}, MonomialOrder::lex({"x", "x"})), "repeated name");
              })
        .test("membership",
              [](TestContext& c) {
                  // The twisted cubic: xz - y^2 is in <x - z^2, y - z^3> only if z^3(1 - z^3) is 0.
                  const Polys ideal{x - z.pow(2), y - z.pow(3)};
                  const auto no = membership_certificate(x * z - y.pow(2), ideal, lex3);
                  c.expect(no && !no->has_value(), "not a member");
                  const auto f = x.pow(3) - y.pow(2);  // = z^6 - z^6 on the curve
                  const auto yes = membership_certificate(f, ideal, lex3);
                  c.expect(yes && yes->has_value() &&
                               (**yes)[0] * ideal[0] + (**yes)[1] * ideal[1] == f,
                           "cofactors");
                  const auto in = ideal_member(f, ideal, lex3);
                  c.expect(in && *in, "member");
                  const auto same = ideal_equal({x + y, x - y}, {x, y}, lex2);
                  c.expect(same && *same, "equal ideals");
                  const auto different = ideal_equal({x.pow(2), y}, {x, y}, lex2);
                  c.expect(different && !*different, "different ideals");
                  const auto radical = radical_member(x, {x.pow(3), y}, xy);
                  c.expect(radical && *radical, "x is in the radical of <x^3, y>");
                  const auto not_radical = radical_member(x + one, {x.pow(3), y}, xy);
                  c.expect(not_radical && !*not_radical, "x + 1 is not");
              })
        .test("ideal_operations",
              [](TestContext& c) {
                  const auto order = MonomialOrder::grevlex(xy);
                  const auto is = [](const Result<Polys>& got, const Polys& want) {
                      return got && *got == want;
                  };
                  c.expect(is(ideal_sum({x.pow(2)}, {y}, order), {x.pow(2), y}), "sum");
                  c.expect(is(ideal_product({x, y}, {x}, order), {x.pow(2), x * y}), "product");
                  c.expect(is(ideal_intersection({x.pow(2) * y}, {x * y.pow(2)}, order),
                              {x.pow(2) * y.pow(2)}),
                           "intersection of principal ideals is the lcm");
                  c.expect(is(ideal_quotient({x * y, y.pow(2)}, {y}, order), {x, y}), "quotient");
                  c.expect(is(ideal_quotient({x * y}, {x, y}, order), {x * y}), "by two");
                  c.expect(is(ideal_quotient({x}, {}, order), {one}), "by zero");
                  c.expect(is(saturation({x.pow(3) * y}, {x}, order), {y}), "saturation");
                  c.expect(is(saturation({x.pow(2), x * y}, {x, y}, order), {x}),
                           "removes the embedded point");
              })
        .test("elimination_and_implicitization",
              [](TestContext& c) {
                  const auto order = MonomialOrder::grevlex(xyz);
                  const auto cubic = eliminate({x - t, y - t.pow(2), z - t.pow(3)}, {"t"}, xyz);
                  const auto want = groebner_basis({x.pow(2) - y, x * y - z, y.pow(2) - x * z},
                                                   order);
                  c.expect(cubic && want && *cubic == *want, "twisted cubic");
                  // CLO 3.3: the tangent surface of the twisted cubic.
                  const auto surface = implicitize(
                      {t + u, t.pow(2) + k(2) * t * u, t.pow(3) + k(3) * t.pow(2) * u},
                      {one, one, one}, {"t", "u"}, xyz);
                  c.expect(surface &&
                               *surface == Polys{x.pow(2) * y.pow(2) - k(4, 3) * x.pow(3) * z +
                                                 k(2) * x * y * z - k(4, 3) * y.pow(3) -
                                                 k(1, 3) * z.pow(2)},
                           "tangent surface");
                  // CLO 3.3: (u^2/v, v^2/u, u) lies on x^2 y - z^3.
                  const auto rational = implicitize({u.pow(2), v.pow(2), u}, {v, u, one},
                                                    {"u", "v"}, xyz);
                  c.expect(rational && *rational == Polys{x.pow(2) * y - z.pow(3)}, "rational");
                  const auto circle = implicitize(
                      {one - t.pow(2), k(2) * t}, {one + t.pow(2), one + t.pow(2)}, {"t"}, xy);
                  c.expect(circle && *circle == Polys{x.pow(2) + y.pow(2) - one}, "circle");
                  c.expect(!implicitize({t}, {MvPoly::zero()}, {"t"}, {"x"}), "zero denominator");
                  c.expect(!implicitize({t}, {one}, {"t"}, {"t"}), "parameter as coordinate");
              })
        .test("dimension_and_quotient",
              [](TestContext& c) {
                  const auto dim = [](const Polys& g) {
                      const auto d = ideal_dimension(g, {"x", "y", "z"});
                      return d ? *d : -99;
                  };
                  c.expect(dim({}) == 3 && dim({one}) == -1 && dim({x * y, x * z}) == 2 &&
                               dim({x - z.pow(2), y - z.pow(3)}) == 1 &&
                               dim({x.pow(2), y.pow(3), z}) == 0,
                           "dimensions");
                  const auto basis = quotient_basis({x.pow(2), y.pow(2)}, xy);
                  c.expect(basis && *basis == Polys{one, y, x, x * y}, "standard monomials");
                  c.expect(!quotient_basis({x}, xy), "positive dimension");
                  // Q[x,y]/(x^2 - 2, y - x): basis {1, x}, multiplication by y is that by x.
                  const auto m = multiplication_matrix("y", {x.pow(2) - k(2), y - x}, {"y", "x"});
                  c.expect(m && m->rows() == 2 && m->at(0, 0).is_zero() && m->at(0, 1) == q(2) &&
                               m->at(1, 0) == q(1) && m->at(1, 1).is_zero(),
                           "multiplication matrix");
                  c.expect(!multiplication_matrix("w", {x}, {"x"}), "unknown variable");
              })
        .test("zero_dimensional_systems",
              [](TestContext& c) {
                  using Points = std::vector<std::vector<BigRational>>;
                  const auto a = solve_system(
                      {x.pow(2) + k(2) * y.pow(2) - k(3), x.pow(2) + x * y + y.pow(2) - k(3)}, xy);
                  c.expect(a && a->distinct == 4 && a->with_multiplicity == 4 &&
                               a->rational_points == Points{{q(-1), q(-1)}, {q(1), q(1)}} &&
                               !a->all_rational(),
                           "two rational and two irrational");
                  c.expect(a && a->eliminants[1].is_equal(BigRationalPoly::from_coeffs(
                                                        {q(0), q(-1), q(0), q(1)})),
                           "y^3 - y");
                  const auto b = solve_system({y - x.pow(2), y.pow(2) - one}, xy);
                  c.expect(b && b->distinct == 4 &&
                               b->rational_points == Points{{q(-1), q(1)}, {q(1), q(1)}},
                           "complex solutions are counted");
                  const auto m = solve_system(
                      {(k(3) * x - k(1000000007)).pow(2), y * (k(5) * y + k(2))}, xy);
                  c.expect(m && m->with_multiplicity == 4 && m->distinct == 2 &&
                               m->all_rational() &&
                               m->rational_points == Points{{q(1000000007, 3), q(-2, 5)},
                                                            {q(1000000007, 3), q(0)}},
                           "multiplicity and large rationals");
                  const auto none = solve_system({x, x - one}, xy);
                  c.expect(none && none->distinct == 0 && none->rational_points.empty(),
                           "no solutions");
                  c.expect(!solve_system({x * y}, xy), "infinitely many");
              })
        .run();
}
