// Tests for nimblecas.clifford_versors with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: rotations about the axes and their products worked by hand; the theorem of Mozzi and Chasles for screws; boosts by
// the hyperbolic functions; Roelfs and De Keninck, arXiv:2107.03771, for the decomposition of bivectors.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.clifford_algebra;
import nimblecas.clifford_versors;
import nimblecas.quaternion;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using E = CliffordElement<BigRational>;
using D = CliffordElement<double>;
using Rows = std::vector<std::vector<BigRational>>;
constexpr double kPi = std::numbers::pi;

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto cl(std::size_t p, std::size_t q = 0, std::size_t z = 0) -> CliffordAlgebra { return CliffordAlgebra::make({p, q, z}).value_or(CliffordAlgebra{}); }
auto ex(const CliffordAlgebra& a, const std::map<std::uint32_t, std::int64_t>& terms, std::int64_t denominator = 1) -> E {
    std::map<std::uint32_t, BigRational> exact;
    for (const auto& [m, v] : terms) {
        exact.emplace(m, r(v, denominator));
    }
    return E::from_terms(a, exact).value_or(E{});
}
auto num(const CliffordAlgebra& a, const std::map<std::uint32_t, double>& terms) -> D { return D::from_terms(a, terms).value_or(D{}); }
auto near_to(const D& b, double tolerance = 1e-14) {
    return [b, tolerance](const D& a) {
        return a.subtract(b).transform([&](const D& d) { return std::ranges::all_of(d.coefficients(), [&](double v) { return std::abs(v) <= tolerance; }); }) == true;
    };
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.clifford_versors")
        .test("versors",
              [](TestContext& t) {
                  const auto a = cl(3);
                  t.expect_eq(versor_norm(ex(a, {{0, 3}, {3, 4}})), r(25), "3 + 4 e12");
                  t.expect(is_versor(ex(a, {{1, 1}, {2, 2}})) && !is_in_pin(ex(a, {{1, 1}, {2, 2}})), "a vector of length sqrt 5");
                  t.expect(is_in_pin(ex(a, {{7, 1}})) && !is_in_spin(ex(a, {{7, 1}})), "I is in Pin(3)");
                  t.expect(is_in_spin(ex(a, {{0, 3}, {6, 4}}, 5)), "(3 + 4 e23) / 5 is in Spin(3)");
                  t.expect(!is_versor(ex(a, {{0, 1}, {1, 1}})), "1 + e1 is neither even nor odd");
                  t.expect(!is_versor(ex(cl(4), {{0, 1}, {15, 1}})), "1 + e1234 takes vectors to vectors plus trivectors");
                  t.expect(!is_versor(ex(cl(1, 1), {{1, 1}, {2, 1}})), "a null vector");
                  // V reverse(V) = 1 - I^2 = 2, but V e1 reverse(V) = -2 e1 I.
                  t.expect(!is_versor(ex(cl(6), {{0, 1}, {63, 1}})), "1 + I in six dimensions");
                  t.expect(is_in_pin(ex(cl(1, 1), {{2, 1}})), "e2 with the square -1");
              })
        .test("actions",
              [](TestContext& t) {
                  const auto a = cl(3);
                  t.expect_eq(apply_versor(ex(a, {{1, 1}, {2, 1}}), ex(a, {{1, 1}, {4, 5}})), ex(a, {{2, -1}, {4, 5}}), "the reflection in e1 + e2");
                  t.expect_eq(versor_matrix(ex(a, {{0, 1}, {3, -1}})), Rows{{r(0), r(-1), r(0)}, {r(1), r(0), r(0)}, {r(0), r(0), r(1)}}, "1 - e12: a quarter turn from e1 to e2");
                  t.expect_eq(versor_matrix(ex(a, {{7, 1}})), Rows{{r(-1), r(0), r(0)}, {r(0), r(-1), r(0)}, {r(0), r(0), r(-1)}}, "I: the inversion");
                  t.expect_error(apply_versor(ex(a, {{0, 1}, {1, 1}}), ex(a, {{1, 1}})), MathError::domain_error, "1 + e1");
                  t.expect_error(versor_matrix(ex(a, {})), MathError::domain_error, "0");
              })
        .test("matrices_to_versors",
              [](TestContext& t) {
                  const auto a = cl(3);
                  // The cyclic exchange e1 -> e2 -> e3 -> e1 is a third of a turn about (1, 1, 1).
                  const Rows cycle{{r(0), r(0), r(1)}, {r(1), r(0), r(0)}, {r(0), r(1), r(0)}};
                  t.with(versor_of_matrix(a, cycle), "the cyclic exchange", [&](const ReflectionFactors<BigRational>& f) {
                      t.expect_eq(f.vectors.size(), 2UZ, "two reflections");
                      t.expect_eq(versor_matrix(f.versor), cycle, "back");
                  });
                  t.expect_that(versor_of_matrix(a, Rows{{r(1), r(0), r(0)}, {r(0), r(1), r(0)}, {r(0), r(0), r(1)}}),
                                [&](const auto& f) { return f.vectors.empty() && f.versor == ex(a, {{0, 1}}); }, "the identity");
                  t.expect_error(versor_of_matrix(a, Rows{{r(2), r(0), r(0)}, {r(0), r(1), r(0)}, {r(0), r(0), r(1)}}), MathError::domain_error, "a stretch");
                  t.expect_error(versor_of_matrix(a, Rows{{r(1)}}), MathError::domain_error, "another size");
                  // The translation by 2 of the line x = 0 of plane projective geometry: e1 -> e1 - 2 e3.
                  t.with(versor_of_matrix(cl(2, 0, 1), Rows{{r(1), r(0), r(0)}, {r(0), r(1), r(0)}, {r(-2), r(0), r(1)}}), "a translation", [&](const auto& f) {
                      t.expect(f.vectors.size() == 2 && f.versor.inverse().and_then([&](const E& i) { return i.multiply(f.versor); }) == ex(cl(2, 0, 1), {{0, 1}}), "a versor");
                  });
                  t.expect_error(versor_of_matrix(cl(1, 0, 1), Rows{{r(1), r(0)}, {r(0), r(2)}}), MathError::domain_error, "e2 -> 2 e2 for a null e2");
              })
        .test("quaternions",
              [](TestContext& t) {
                  const auto q = Quaternion<BigRational>::make(r(1), r(2), r(3), r(4));
                  const auto p = Quaternion<BigRational>::make(r(5), r(6), r(7), r(8));
                  const auto rotor = [](const Result<Quaternion<BigRational>>& v) { return v.and_then(rotor_of_quaternion<BigRational>); };
                  t.expect_eq(rotor(q), ex(cl(3), {{0, 1}, {6, -2}, {5, 3}, {3, -4}}), "1 + 2 i + 3 j + 4 k");
                  t.expect_eq(rotor(q).and_then(quaternion_of_rotor<BigRational>), q, "back");
                  t.expect_eq(zip_results(rotor(q), rotor(p)).and_then([](const auto& f) { return std::get<0>(f).multiply(std::get<1>(f)); }),
                              rotor(zip_results(q, p).and_then([](const auto& f) { return std::get<0>(f).multiply(std::get<1>(f)); })), "products");
                  t.expect_error(quaternion_of_rotor(ex(cl(3), {{1, 1}})), MathError::domain_error, "a vector");
              })
        .test("rotor_between",
              [](TestContext& t) {
                  const auto a = cl(3);
                  const double h = std::sqrt(0.5);
                  t.expect_that(rotor_between(num(a, {{1, 2.0}}), num(a, {{2, 5.0}})), near_to(num(a, {{0, h}, {3, -h}})), "from e1 to e2");
                  t.expect_error(rotor_between(num(a, {{1, 1.0}}), num(a, {{1, -1.0}})), MathError::domain_error, "opposite directions");
                  t.expect_error(rotor_between(num(cl(1, 1), {{1, 1.0}}), num(cl(1, 1), {{2, 1.0}})), MathError::domain_error, "time and space");
              })
        .test("decomposition",
              [](TestContext& t) {
                  const auto parts = [&](const D& b, std::size_t count, std::string_view what) {
                      t.with(commuting_blades(b), what, [&](const std::vector<D>& blades) {
                          t.expect_eq(blades.size(), count, std::format("{}: number of blades", what));
                      });
                  };
                  t.expect_that(commuting_blades(num(cl(4), {{3, 1.0}, {12, 3.0}})), [](const auto& b) {
                      return b.size() == 2 && near_to(num(cl(4), {{12, 3.0}}))(b.front()) && near_to(num(cl(4), {{3, 1.0}}))(b.back());
                  }, "e12 + 3 e34");
                  parts(num(cl(4), {{3, 1.0}, {12, 1.0}}), 2, "e12 + e34, with equal squares");
                  parts(num(cl(3), {{3, 1.0}, {5, 2.0}, {6, 3.0}}), 1, "three dimensions");
                  parts(num(cl(6), {{3, 1.0}, {12, 1.0}, {48, 1.0}}), 3, "three equal ones");
                  parts(num(cl(1, 3), {{3, 0.5}, {12, 2.0}}), 2, "a boost and a rotation");
                  parts(num(cl(1, 3), {{3, 1.0}, {6, 1.0}}), 1, "a null bivector of space-time");
                  // A screw: a rotation about a line beside the origin and a step along it.
                  t.expect_that(commuting_blades(num(cl(3, 0, 1), {{3, 1.0}, {9, 7.0}, {12, 0.25}})), [](const auto& b) {
                      return b.size() == 2 && near_to(num(cl(3, 0, 1), {{3, 1.0}, {9, 7.0}}))(b.front()) && near_to(num(cl(3, 0, 1), {{12, 0.25}}))(b.back());
                  }, "Mozzi and Chasles");
                  t.expect_that(commuting_blades(num(cl(2), {})), [](const auto& b) { return b.empty(); }, "0");
                  t.expect_error(commuting_blades(num(cl(2), {{1, 1.0}})), MathError::domain_error, "a vector");
                  t.expect_error(commuting_blades(num(cl(2, 2), {{3, 1.0}, {12, -1.0}, {5, 1.0}, {10, 1.0}})), MathError::not_implemented, "complex squares in Cl(2, 2)");
              })
        .test("logarithms",
              [](TestContext& t) {
                  const auto a = cl(3);
                  t.expect_that(rotor_log(num(a, {{0, std::cos(1.0)}, {6, std::sin(1.0)}})), near_to(num(a, {{6, 1.0}})), "e^e23");
                  t.expect_that(rotor_log(num(a, {{0, std::cos(2.0)}, {6, std::sin(2.0)}})), near_to(num(a, {{6, 2.0}})), "e^(2 e23), beyond a quarter turn");
                  t.expect_that(rotor_log(num(a, {{6, 1.0}})).and_then([](const D& l) { return l.exp(); }), near_to(num(a, {{6, 1.0}})), "e23, a half turn");
                  // Quarter turns about z and x: a third of a turn, so a blade of the length pi / 3.
                  const D z = num(a, {{0, std::sqrt(0.5)}, {3, -std::sqrt(0.5)}});
                  const D x = num(a, {{0, std::sqrt(0.5)}, {6, -std::sqrt(0.5)}});
                  t.expect_that(x.multiply(z).and_then(rotor_log), near_to(num(a, {{3, -kPi / 3 / std::sqrt(3.0)}, {5, -kPi / 3 / std::sqrt(3.0)}, {6, -kPi / 3 / std::sqrt(3.0)}})), "x after z");
                  t.expect_that(rotor_log(num(a, {{0, 1.0}})), near_to(num(a, {})), "1");
                  t.expect_that(rotor_log(num(a, {{0, -1.0}})).and_then([](const D& l) { return l.exp(); }), near_to(num(a, {{0, -1.0}})), "-1");
                  t.expect_that(rotor_log(num(cl(1, 1), {{0, std::cosh(0.75)}, {3, std::sinh(0.75)}})), near_to(num(cl(1, 1), {{3, 0.75}})), "a boost");
                  t.expect_error(rotor_log(num(cl(1, 1), {{0, -std::cosh(0.75)}, {3, std::sinh(0.75)}})), MathError::domain_error, "minus a boost of the plane");
                  t.expect_that(rotor_log(num(cl(1, 3), {{0, -std::cosh(0.75)}, {3, std::sinh(0.75)}})).and_then([](const D& l) { return l.exp(); }),
                                near_to(num(cl(1, 3), {{0, -std::cosh(0.75)}, {3, std::sinh(0.75)}})), "minus a boost of space-time");
                  t.expect_that(rotor_log(num(cl(3, 0, 1), {{0, 1.0}, {9, 100.0}, {12, -5.0}})), near_to(num(cl(3, 0, 1), {{9, 100.0}, {12, -5.0}})), "a translation");
                  t.expect_error(rotor_log(num(a, {{0, 2.0}})), MathError::domain_error, "2");
                  t.expect_error(rotor_log(num(a, {{1, 1.0}})), MathError::domain_error, "a vector");
              })
        .test("interpolation",
              [](TestContext& t) {
                  const auto a = cl(3);
                  const auto turn = [&](double angle) { return num(a, {{0, std::cos(angle / 2)}, {3, -std::sin(angle / 2)}}); };
                  t.expect_that(interpolate_rotors(turn(0.5), turn(1.5), 0.25), near_to(turn(0.75)), "a quarter of the way");
                  t.expect_that(interpolate_rotors(turn(0.5), turn(1.5), 0.0), near_to(turn(0.5)), "the start");
                  t.expect_that(turn(1.5).negate().and_then([&](const D& m) { return interpolate_rotors(turn(0.5), m, 1.0); }), near_to(turn(1.5)), "the short way");
                  t.expect_error(interpolate_rotors(turn(0.5), num(a, {{0, 3.0}}), 0.5), MathError::domain_error, "no rotor");
              })
        .run();
}
