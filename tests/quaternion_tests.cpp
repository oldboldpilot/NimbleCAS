// Tests for nimblecas.quaternion with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: the Hamilton relations and the hand expansion of products; the octonion table
// published as the Cayley-Dickson construction (the seven triples 123, 145, 176, 246, 257, 347,
// 365); rotations of the coordinate axes worked by hand; exp, log and power from mpmath 1.3 at
// 40 digits.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.quaternion;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Q = Quaternion<double>;
using E = Quaternion<BigRational>;

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return *BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d));
}
auto ex(std::int64_t w, std::int64_t x, std::int64_t y, std::int64_t z) -> E {
    return *E::make(r(w), r(x), r(y), r(z));
}
auto qd(double w, double x, double y, double z) -> Q { return *Q::make(w, x, y, z); }

auto close(double a, double b, double tolerance = 1e-14) -> bool {
    return std::abs(a - b) <= tolerance * std::max(1.0, std::abs(b));
}
auto close(const Result<Q>& a, const std::array<double, 4>& b, double tolerance = 1e-14) -> bool {
    return a && std::ranges::equal(a->components(), b, [&](double x, double y) {
               return close(x, y, tolerance);
           });
}
auto close(const Result<Vector3>& a, const Vector3& b) -> bool {
    return a && std::ranges::equal(*a, b, [](double x, double y) { return close(x, y); });
}

}  // namespace

auto main() -> int {
    constexpr double pi = std::numbers::pi;
    constexpr double inf = std::numeric_limits<double>::infinity();
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    constexpr double huge = std::numeric_limits<double>::max();
    constexpr double tiny = std::numeric_limits<double>::denorm_min();

    return TestSuite("nimblecas.quaternion")
        .test("hamilton_relations",
              [](TestContext& t) {
                  const E i = ex(0, 1, 0, 0);
                  const E j = ex(0, 0, 1, 0);
                  const E k = ex(0, 0, 0, 1);
                  const E minus_one = ex(-1, 0, 0, 0);
                  t.expect(*i.multiply(i) == minus_one && *j.multiply(j) == minus_one &&
                               *k.multiply(k) == minus_one,
                           "squares");
                  t.expect(*i.multiply(j) == k && *j.multiply(k) == i && *k.multiply(i) == j,
                           "cyclic");
                  t.expect(*j.multiply(i) == k.negate(), "anticommute");
                  t.expect_that(i.multiply(j), [&](const auto& value) { return *value.multiply(k) == minus_one; }, "ijk = -1");
                  // (1+2i+3j+4k)(5+6i+7j+8k), expanded by hand.
                  t.expect(*ex(1, 2, 3, 4).multiply(ex(5, 6, 7, 8)) == ex(-60, 12, 30, 24),
                           "product");
              })
        .test("exact_algebra",
              [](TestContext& t) {
                  const E q = ex(1, 2, 3, 4);
                  t.expect(*q.norm_squared() == r(30), "norm");
                  t.expect(*q.inverse() == *E::make(r(1, 30), r(-1, 15), r(-1, 10), r(-2, 15)),
                           "inverse");
                  t.expect(q.conjugate() == ex(1, -2, -3, -4), "conjugate");
                  t.expect_that(q.subtract(q), [&](const auto& value) { return *q.add(q) == ex(2, 4, 6, 8) && value.is_zero(); }, "sum");
                  t.expect(*q.scale(r(1, 2)) == *E::make(r(1, 2), r(1), r(3, 2), r(2)), "scale");
                  t.expect(*q.dot(ex(1, 1, 1, 1)) == r(10), "dot");
                  const E d = ex(0, 1, 1, 0);
                  t.expect(*d.multiply(*q.divide_left(d)) == q, "left division");
                  t.expect_that(q.divide_right(d), [&](const auto& value) { return *value.multiply(d) == q; }, "right division");
                  t.expect(*q.divide_left(d) != *q.divide_right(d), "the two differ");
                  t.expect(q.divide_left(E{}) == std::unexpected(MathError::division_by_zero), "by zero");
                  t.expect(E{}.inverse() == std::unexpected(MathError::division_by_zero), "inverse of 0");
                  // (1+i+j+k)^2 = -2 + 2i + 2j + 2k, and ^3 = -8.
                  t.expect(*ex(1, 1, 1, 1).pow(3) == ex(-8, 0, 0, 0), "cube");
                  t.expect(*q.pow(-1) == *q.inverse() && *q.pow(0) == ex(1, 0, 0, 0), "powers");
                  t.expect(q.pow(5000) == std::unexpected(MathError::not_implemented), "power limit");
                  t.with(E::make(r(1), r(-1), r(0), r(3, 4)), "make gives a value", [&](const auto& value) {
                      t.expect_eq(value.to_string(),
                                  std::string{"1 - i + 3/4k"}, "text");
                  });
                  t.expect_eq(E{}.to_string(), std::string{"0"}, "zero text");
              })
        .test("double_range",
              [=](TestContext& t) {
                  t.expect(Q::make(nan, 0, 0, 0) == std::unexpected(MathError::domain_error), "nan");
                  t.expect(Q::make(0, 0, inf, 0) == std::unexpected(MathError::domain_error), "inf");
                  t.expect(close(*qd(1e200, 1e200, 1e200, 1e200).norm(), 2e200), "norm, large");
                  t.expect(*qd(3 * tiny, 4 * tiny, 0, 0).norm() == 5 * tiny, "norm, subnormal");
                  t.expect(qd(huge, huge, 0, 0).norm() == std::unexpected(MathError::overflow), "norm");
                  t.expect(qd(1e200, 0, 0, 0).norm_squared() == std::unexpected(MathError::overflow), "sq");
                  t.expect(close(qd(1e200, 1e200, 0, 0).inverse(), {5e-201, -5e-201, 0, 0}),
                           "inverse, large");
                  t.expect(qd(tiny, 0, 0, 0).inverse() == std::unexpected(MathError::overflow), "inverse");
                  // The inverse of the divisor overflows but the quotient does not.
                  t.expect(close(qd(tiny, 0, 0, 0).divide_left(qd(tiny, 0, 0, 0)), {1, 0, 0, 0}),
                           "tiny / tiny");
                  t.expect(close(qd(1e300, 0, 0, 0).divide_right(qd(0, 1e300, 0, 0)),
                                 {0, -1, 0, 0}),
                           "large / large");
                  t.expect(qd(1e200, 0, 0, 0).multiply(qd(1e200, 0, 0, 0)) ==
                               std::unexpected(MathError::overflow),
                           "product out of range");
                  t.expect(*qd(1e300, 1e-300, 0, 0).multiply(qd(1, 0, 0, 0)) ==
                               qd(1e300, 1e-300, 0, 0),
                           "1 keeps small components");
                  t.expect_that(qd(1e300, 1e-300, 0, 0).divide_right(qd(1, 0, 0, 0)), [&](const auto& value) {
                      return value.x() == 1e-300;
                  }, "division by 1 keeps small components");
              })
        .test("exp_log_power",
              [=](TestContext& t) {
                  // mpmath, 40 digits.
                  t.expect(close(qd(1, 2, 3, 4).exp(),
                                 {1.6939227236833003, -0.78955962454155853, -1.1843394368123378,
                                  -1.5791192490831171}),
                           "exp");
                  t.expect(close(qd(1, 2, 3, 4).log(),
                                 {1.7005986908310777, 0.51519029266408502, 0.77278543899612753,
                                  1.03038058532817}),
                           "log");
                  t.expect(close(qd(1, 2, 3, 4).power(0.5),
                                 {1.7996146219471075, 0.55567452487024248, 0.83351178730536373,
                                  1.111349049740485}),
                           "square root");
                  t.expect(close(qd(-1, 0, 0, 0).log(), {0, pi, 0, 0}), "log -1 is pi i");
                  t.expect(close(qd(-1, -1e-30, 0, 0).log(), {0, -pi, 0, 0}), "below the cut");
                  t.expect(Q{}.log() == std::unexpected(MathError::domain_error), "log 0");
                  t.expect(close(qd(huge, huge, huge, huge).log(),
                                 {710.47586007394394, 0.60459978807807262, 0.60459978807807262,
                                  0.60459978807807262}),
                           "log past the range of the norm");
                  t.expect(qd(800, 0, 0, 0).exp() == std::unexpected(MathError::overflow), "exp");
                  // e^710 overflows, e^710 cos(0.9) and e^710 sin(0.9) do not.
                  t.expect(close(qd(710, 0.9, 0, 0).exp(),
                                 {1.3886734157106116e308, 1.7499482163014255e308, 0, 0}, 1e-12),
                           "exp near the top");
                  t.expect(qd(0, 1e10, 1e10, 0).exp() == std::unexpected(MathError::not_implemented),
                           "a phase that cannot be resolved");
                  t.expect_that(Q{}.power(2.0), [&](const auto& value) { return value.is_zero() && *Q{}.power(0.0) == qd(1, 0, 0, 0); }, "0^t");
                  t.expect(Q{}.power(-1.0) == std::unexpected(MathError::division_by_zero), "0^-1");
                  t.expect(qd(1, 0, 0, 0).power(nan) == std::unexpected(MathError::domain_error), "nan");
                  t.expect(*qd(0, 1, 0, 0).pow(1000000) == qd(1, 0, 0, 0), "i^1000000");
                  t.expect(qd(0, 1, 0, 0).power(1e15) == std::unexpected(MathError::not_implemented),
                           "a power whose angle is lost");
              })
        .test("rotations",
              [=](TestContext& t) {
                  const Q quarter = *Q::from_axis_angle({0, 0, 2}, pi / 2);
                  t.expect(close(quarter.rotate({1, 0, 0}), {0, 1, 0}), "x goes to y");
                  t.expect(close(quarter.rotate({0, 1, 0}), {-1, 0, 0}), "y goes to -x");
                  t.expect(close(qd(5, 0, 0, 5).rotate({1, 0, 0}), {0, 1, 0}), "any multiple");
                  t.expect(Q{}.rotate({1, 0, 0}) == std::unexpected(MathError::division_by_zero), "zero");
                  t.expect(quarter.rotate({nan, 0, 0}) == std::unexpected(MathError::domain_error), "nan");
                  t.expect(Q::from_axis_angle({0, 0, 0}, 1) == std::unexpected(MathError::domain_error),
                           "no axis");
                  const auto a = quarter.to_axis_angle();
                  t.expect(a && close(a->angle, pi / 2) && close(a->axis[2], 1), "axis angle");
                  t.expect_that(Q::make(-3, 0, 0, 0).and_then([&](const auto& value) { return value.to_axis_angle(); }), [&](const auto& got) {
                      return got.angle == 0.0;
                  }, "identity");
                  // One matrix for each branch of the trace test.
                  const std::array<std::pair<RotationMatrix, Q>, 4> cases{{
                      {{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, qd(1, 0, 0, 0)},
                      {{{{1, 0, 0}, {0, -1, 0}, {0, 0, -1}}}, qd(0, 1, 0, 0)},
                      {{{{-1, 0, 0}, {0, 1, 0}, {0, 0, -1}}}, qd(0, 0, 1, 0)},
                      {{{{-1, 0, 0}, {0, -1, 0}, {0, 0, 1}}}, qd(0, 0, 0, 1)},
                  }};
                  for (const auto& [matrix, q] : cases) {
                      const auto back = Q::from_rotation_matrix(matrix);
                      t.expect(back && *back == q, "from " + q.to_string());
                      t.expect(*q.to_rotation_matrix() == matrix, "to " + q.to_string());
                  }
                  const RotationMatrix mirror{{{1, 0, 0}, {0, 1, 0}, {0, 0, -1}}};
                  const RotationMatrix sheared{{{1, 0.1, 0}, {0, 1, 0}, {0, 0, 1}}};
                  const RotationMatrix broken{{{1, 0, 0}, {0, nan, 0}, {0, 0, 1}}};
                  for (const auto& bad : {mirror, sheared, broken}) {
                      t.expect(Q::from_rotation_matrix(bad) == std::unexpected(MathError::domain_error),
                               "not a rotation");
                  }
              })
        .test("euler_angles",
              [=](TestContext& t) {
                  const auto yawed = Q::from_euler({.yaw = pi / 2});
                  t.expect(close(yawed->rotate({1, 0, 0}), {0, 1, 0}), "yaw turns x to y");
                  const auto pitched = Q::from_euler({.pitch = pi / 2});
                  t.expect(close(pitched->rotate({1, 0, 0}), {0, 0, -1}), "pitch lowers x to -z");
                  const auto rolled = Q::from_euler({.roll = pi / 2});
                  t.expect(close(rolled->rotate({0, 1, 0}), {0, 0, 1}), "roll turns y to z");
                  const auto plain = Q::from_euler({.yaw = 0.3, .pitch = -0.4, .roll = 2.5});
                  const auto back = plain->to_euler();
                  t.expect(back && !back->gimbal_lock && close(back->yaw, 0.3) &&
                               close(back->pitch, -0.4) && close(back->roll, 2.5),
                           "round trip");
                  for (const double pitch : {pi / 2, -pi / 2}) {
                      const auto q = Q::from_euler({.yaw = 0.7, .pitch = pitch, .roll = 0.2});
                      const auto a = q->to_euler();
                      t.expect(a && a->gimbal_lock && a->roll == 0.0 &&
                                   close(a->yaw, pitch > 0 ? 0.5 : 0.9) && close(a->pitch, pitch),
                               "gimbal lock keeps yaw -+ roll");
                  }
                  t.expect(Q{}.to_euler() == std::unexpected(MathError::division_by_zero), "zero");
                  t.expect(Q::from_euler({.yaw = inf}) == std::unexpected(MathError::domain_error), "inf");
              })
        .test("slerp",
              [=](TestContext& t) {
                  const Q one = qd(1, 0, 0, 0);
                  const Q half = qd(0, 0, 0, 1);
                  const double h = std::sqrt(0.5);
                  t.expect(close(slerp(one, half, 0.5), {h, 0, 0, h}), "midpoint");
                  t.expect(close(slerp(one, qd(-1, 0, 0, 0), 0.5), {1, 0, 0, 0}), "q and -q");
                  // Short arc: the far representative is negated first.
                  t.expect(close(slerp(one, qd(-h, 0, 0, -h), 0.5),
                                 {std::cos(pi / 8), 0, 0, std::sin(pi / 8)}),
                           "short arc");
                  t.expect(close(slerp(one, qd(1, 1e-12, 0, 0), 0.25), {1, 2.5e-13, 0, 0}),
                           "nearly parallel");
                  t.expect(close(slerp(one, qd(-1, 1e-12, 0, 0), 0.25), {1, -2.5e-13, 0, 0}),
                           "nearly opposite");
                  // a . b = 0 exactly: b is taken as given, whatever normalizing rounds to.
                  const double n = std::sqrt(19.0);
                  t.expect(close(slerp(qd(3, -3, 0, 0), qd(-3, -3, 1, 0), 1.0),
                                 {-3 / n, -3 / n, 1 / n, 0}),
                           "orthogonal ends");
                  t.expect(close(slerp(qd(3e-320, -3e-320, 0, 0), qd(-3e300, -3e300, 1e300, 0), 1.0),
                                 {-3 / n, -3 / n, 1 / n, 0}),
                           "orthogonal ends, far apart in size");
                  // Fuzz seed 3: orthogonal again, raw and already normalized.
                  const Q left = qd(3, -3, 0, 2);
                  const Q right = qd(-3, -3, 2, 0);
                  const double m = std::sqrt(22.0);
                  const std::array<double, 4> end{-3 / m, -3 / m, 2 / m, 0};
                  t.expect(close(slerp(left, right, 1.0), end), "orthogonal, raw");
                  t.expect(close(slerp(*left.normalized(), *right.normalized(), 1.0), end),
                           "orthogonal, normalized");
                  t.expect(close(slerp(right, left, 1.0), {3 / m, -3 / m, 0, 2 / m}),
                           "orthogonal, swapped");
                  t.expect(slerp(one, half, 1.5) == std::unexpected(MathError::domain_error), "t");
                  t.expect(slerp(one, half, nan) == std::unexpected(MathError::domain_error), "nan");
                  t.expect(slerp(Q{}, half, 0.5) == std::unexpected(MathError::division_by_zero), "zero");
              })
        .test("octonion_table",
              [](TestContext& t) {
                  // table[a][b] = sign * unit, from the published triples.
                  constexpr std::array<std::array<int, 3>, 7> triples{
                      {{1, 2, 3}, {1, 4, 5}, {1, 7, 6}, {2, 4, 6}, {2, 5, 7}, {3, 4, 7},
                       {3, 6, 5}}};
                  std::map<std::pair<int, int>, std::pair<int, int>> table;
                  for (int a = 0; a < 8; ++a) {
                      table[{0, a}] = table[{a, 0}] = {1, a};
                      if (a > 0) {
                          table[{a, a}] = {-1, 0};
                      }
                  }
                  for (const auto& [a, b, c] : triples) {
                      for (const auto& [x, y, z] :
                           {std::array{a, b, c}, std::array{b, c, a}, std::array{c, a, b}}) {
                          table[{x, y}] = {1, z};
                          table[{y, x}] = {-1, z};
                      }
                  }
                  t.expect(table.size() == 64, "the triples fix all 64 products");
                  for (const auto& [key, value] : table) {
                      const auto unit = [](int i) {
                          return *Octonion::basis(static_cast<std::size_t>(i));
                      };
                      const Octonion expected = unit(value.second).scale(r(value.first));
                      t.expect(unit(key.first).multiply(unit(key.second)) == expected,
                               std::format("e{} e{}", key.first, key.second));
                  }
              })
        .test("octonion_algebra",
              [](TestContext& t) {
                  const auto e = [](std::size_t i) { return *Octonion::basis(i); };
                  t.expect(Octonion::basis(8) == std::unexpected(MathError::domain_error), "no e8");
                  t.expect(e(1).multiply(e(2)).multiply(e(4)) !=
                               e(1).multiply(e(2).multiply(e(4))),
                           "not associative");
                  const Octonion a = Octonion::make(
                      {r(1), r(2), r(3), r(4), r(5), r(6), r(7), r(8)});
                  t.expect(a.norm_squared() == r(204), "norm");
                  t.expect(a.multiply(*a.inverse()) == e(0), "inverse");
                  t.expect(a.conjugate().coefficients()[7] == r(-8) &&
                               a.conjugate().coefficients()[0] == r(1),
                           "conjugate");
                  t.expect(Octonion{}.inverse() == std::unexpected(MathError::division_by_zero), "zero");
                  const Octonion d = e(1).add(e(6));
                  t.expect(d.multiply(*a.divide_left(d)) == a, "left division");
                  t.expect_that(a.divide_right(d), [&](const auto& value) { return value.multiply(d) == a; }, "right division");
                  t.expect(a.subtract(a).is_zero() && a.add(a.negate()).is_zero(), "negate");
                  t.expect_eq(e(0).subtract(e(3).scale(r(2))).add(e(7)).to_string(),
                              std::string{"1 - 2e3 + e7"}, "text");
              })
        .run();
}
