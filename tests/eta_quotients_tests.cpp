// Tests for nimblecas.eta_quotients with known answers.
// @author Olumuyiwa Oluwasanmi
//
// The examples and the number of forms for Gamma_0(36) are those of Rouse and Webb (arXiv:1311.1460); values are from mpmath.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.testing;
import nimblecas.q_products;
import nimblecas.eta_quotients;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
auto big(std::int64_t n) -> BigInt { return BigInt::from_i64(n); }
auto eta(std::map<std::int64_t, std::int64_t> e) -> EtaQuotient { return EtaQuotient::make(std::move(e)).value_or(EtaQuotient{}); }
auto relation(const std::vector<EtaTerm>& terms) -> Result<bool> { return eta_relation(terms).transform([](const EtaRelation& v) { return v.holds; }); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.eta_quotients")
        .test("discriminant",
              [](TestContext& t) {
                  const auto delta = eta({{1, 24}});
                  t.expect_eq(delta.weight(), r(12), "weight");
                  t.expect_eq(delta.leading_power(), r(1), "q");
                  t.expect_eq(delta.series(5), QSeries{big(1), big(-24), big(252), big(-1472), big(4830)}, "Ramanujan's tau");
                  t.expect_eq(eta_level(delta), EtaLevel{1, big(1)}, "level 1");
                  t.expect(is_cuspidal(delta) && is_holomorphic(delta), "a cusp form");
                  t.expect_eq(delta.to_string(), "eta(z)^24", "text");
              })
        .test("theta",
              [](TestContext& t) {
                  const auto theta = eta({{1, -2}, {2, 5}, {4, -2}});
                  t.expect_eq(theta.weight(), r(1, 2), "weight 1/2");
                  t.expect_error(eta_level(theta), MathError::domain_error, "no whole weight");
                  t.expect_eq(theta.pow(2).and_then(eta_level), EtaLevel{4, big(-1)}, "sums of two squares: level 4 and the character -4");
                  t.expect_eq(theta.pow(4).and_then(eta_level), EtaLevel{4, big(1)}, "sums of four squares");
                  t.with(theta.pow(2).and_then([](const EtaQuotient& f) { return eta_cusps(f, 4); }), "cusps", [&](const std::vector<EtaCusps>& c) {
                      t.expect_eq(c, std::vector<EtaCusps>{{1, 1, 4, r(0)}, {2, 1, 1, r(1, 2)}, {4, 1, 1, r(0)}}, "an irregular cusp at 1/2");
                  });
                  t.expect(is_holomorphic(theta) && !is_cuspidal(theta), "holomorphic");
                  t.expect_that(eta_quotient_value(theta, {0.3, 0.7}), [](std::complex<double> v) { return std::abs(v - std::complex{0.99239875630153022, 0.023394309640825139}) < 1e-15; }, "the value");
                  t.expect_error(eta_quotient_value(theta, {0.3, -0.7}), MathError::domain_error, "below the axis");
              })
        .test("elliptic_curves",
              [](TestContext& t) {
                  // The forms of the curves of conductor 11 and 36.
                  t.expect_eq(eta_level(eta({{1, 2}, {11, 2}})), EtaLevel{11, big(1)}, "11");
                  t.expect_eq(eta_level(eta({{6, 4}})), EtaLevel{36, big(1)}, "36");
                  t.expect_eq(eta({{1, 2}, {11, 2}}).series(6), QSeries{big(1), big(-2), big(-1), big(2), big(1), big(2)}, "coefficients");
                  t.expect_eq(eta_level(eta({{1, 1}, {23, 1}})), EtaLevel{23, big(-23)}, "weight 1 and the character -23");
              })
        .test("group",
              [](TestContext& t) {
                  t.expect_eq(gamma0_index(36), big(72), "index of 36");
                  t.expect_eq(gamma0_index(1), big(1), "index of 1");
                  t.expect_error(gamma0_index(0), MathError::domain_error, "level 0");
                  t.with(eta_cusps(EtaQuotient{}, 36), "cusps of 36", [&](const std::vector<EtaCusps>& c) {
                      t.expect_eq(std::ranges::fold_left(c, std::int64_t{0}, [](std::int64_t s, const EtaCusps& x) { return s + x.count; }), 12, "12 of them");
                      t.expect_eq(std::ranges::fold_left(c, std::int64_t{0}, [](std::int64_t s, const EtaCusps& x) { return s + x.count * x.width; }), 72, "widths add up to the index");
                  });
                  t.expect_error(eta_cusps(eta({{5, 1}}), 36), MathError::domain_error, "5 does not divide 36");
              })
        .test("relations",
              [](TestContext& t) {
                  // Jacobi: theta_3^4 = theta_2^4 + theta_4^4.
                  const auto third = eta({{1, -8}, {2, 20}, {4, -8}});
                  const auto fourth = eta({{1, 8}, {2, -4}});
                  const auto second = eta({{2, -4}, {4, 8}});
                  t.expect_eq(relation({{r(1), third}, {r(-1), fourth}, {r(-16), second}}), true, "theta functions");
                  t.expect_eq(relation({{r(1), third}, {r(-1), fourth}, {r(-15), second}}), false, "with 15");
                  // Two functions of the curve X_0(6), which has genus 0: y = 1 + 8 x.
                  const auto x = eta({{1, -5}, {2, 1}, {3, -1}, {6, 5}});
                  const auto y = eta({{1, -8}, {2, 4}, {3, 8}, {6, -4}});
                  t.expect_eq(relation({{r(1), EtaQuotient{}}, {r(8), x}, {r(-1), y}}), true, "level 6");
                  t.expect_eq(relation({{r(1), EtaQuotient{}}, {r(9), x}, {r(-1), y}}), false, "with 9");
                  t.expect_eq(relation({{r(1), third}, {r(-1), third}}), true, "f - f");
                  t.expect_eq(relation({{r(1), third}, {r(1), eta({{1, 24}})}}), false, "different weights");
                  t.expect_eq(relation({}), true, "no terms");
                  t.expect_eq(relation({{r(3), third}}), false, "one term");
                  // (theta_3^4 - theta_4^4)^3 = 4096 q^3 + ..: not 0, but its first three coefficients are.
                  const auto mixed = [&](std::int64_t a, std::int64_t b) {
                      return zip_results(third.pow(a), fourth.pow(b)).and_then([](const auto& p) { return std::get<0>(p).multiply(std::get<1>(p)); }).value_or(EtaQuotient{});
                  };
                  t.expect_eq(relation({{r(1), mixed(3, 0)}, {r(-3), mixed(2, 1)}, {r(3), mixed(1, 2)}, {r(-1), mixed(0, 3)}}), false, "a sum that starts with q^3");
                  t.expect_eq(relation({{r(1), mixed(3, 0)}, {r(-3), mixed(2, 1)}, {r(3), mixed(1, 2)}, {r(-1), mixed(0, 3)}, {r(-4096), second.pow(3).value_or(EtaQuotient{})}}), true, "and what it is");
                  const auto theta = eta({{1, -2}, {2, 5}, {4, -2}});
                  const auto half = eta({{1, 1}});
                  t.expect_eq(relation({{r(1), theta}, {r(-1), half}}), false, "theta and eta");
              })
        .test("lists",
              [](TestContext& t) {
                  t.expect_eq(holomorphic_eta_quotients(36, 2).transform([](const auto& v) { return v.size(); }), std::size_t{4988}, "Rouse and Webb: 4988 of weight 2 for 36");
                  t.expect_eq(holomorphic_eta_quotients(22, 2).transform([](const auto& v) { return v.size(); }), std::size_t{4}, "4 for 22");
                  t.expect_eq(holomorphic_eta_quotients(1, 12), std::vector{eta({{1, 24}})}, "only the discriminant");
                  t.expect_eq(holomorphic_eta_quotients(4, 1, false).transform([](const auto& v) { return std::ranges::contains(v, eta({{1, -4}, {2, 10}, {4, -4}})); }), true, "sums of two squares");
                  t.expect_eq(holomorphic_eta_quotients(4, 1), std::vector<EtaQuotient>{}, "odd weights have no trivial character");
                  t.expect_error(holomorphic_eta_quotients(360, 12), MathError::not_implemented, "too many");
                  t.expect_error(holomorphic_eta_quotients(0, 2), MathError::domain_error, "level 0");
              })
        .test("maps",
              [](TestContext& t) {
                  const auto f = eta({{1, 2}, {11, 2}});
                  t.expect_that(fricke_image(f, 11), [&](const EtaFricke& w) { return w.image == f && w.square == r(121); }, "level 11");
                  t.expect_error(fricke_image(f, 12), MathError::domain_error, "12");
                  t.expect_eq(eta({{1, 4}}).rescaled(6), eta({{6, 4}}), "f(6z)");
                  t.expect_error(EtaQuotient::make({{0, 1}}), MathError::domain_error, "eta(0)");
                  t.expect_error(eta({{1, 1}}).pow(1'000'001), MathError::domain_error, "a large power");
                  t.expect_eq(EtaQuotient{}.to_string(), "1", "1");
              })
        .run();
}
