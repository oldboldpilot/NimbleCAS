// Tests for nimblecas.q_products with known answers.
// @author Olumuyiwa Oluwasanmi
//
// The expansions of the products of Rogers, Ramanujan and Gordon were computed with a separate program in Python; partitions
// and the pentagonal numbers are those of Hardy and Wright, chapter 19.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.testing;
import nimblecas.q_products;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto numbers(const std::vector<std::int64_t>& v) -> std::vector<BigInt> {
    return v | std::views::transform(&BigInt::from_i64) | std::ranges::to<std::vector>();
}
auto series_of(const std::vector<QFactor>& factors, std::size_t terms) -> Result<QSeries> { return product_series(factors, terms); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.q_products")
        .test("products",
              [](TestContext& t) {
                  t.expect_eq(series_of({{1, 1, 1, 1}}, 16), numbers({1, -1, -1, 0, 0, 1, 0, 1, 0, 0, 0, 0, -1, 0, 0, -1}), "Euler's pentagonal numbers");
                  t.expect_eq(series_of({{1, 1, 1, -1}}, 11), numbers({1, 1, 2, 3, 5, 7, 11, 15, 22, 30, 42}), "partitions");
                  t.expect_eq(series_of({{-1, 1, 1, 1}}, 11), numbers({1, 1, 1, 2, 2, 3, 4, 5, 6, 8, 10}), "partitions into different parts");
                  t.expect_eq(series_of({{1, 1, 1, 3}}, 11), numbers({1, -3, 0, 5, 0, 0, -7, 0, 0, 0, 9}), "Jacobi's cube");
                  t.expect_eq(series_of({{-1, 0, 3, 2}}, 7), numbers({4, 0, 0, 8, 0, 0, 12}), "(1 + 1)^2 (1 + q^3)^2 (1 + q^6)^2");
                  t.expect_eq(series_of({{1, 0, 1, 1}, {1, 1, 1, 1}}, 3), numbers({0, 0, 0}), "a factor 1 - 1");
                  t.expect_error(series_of({{1, 0, 1, -1}}, 3), MathError::domain_error, "1 / (1 - 1)");
                  t.expect_error(series_of({{2, 1, 1, 1}}, 3), MathError::domain_error, "no sign");
                  t.expect_error(series_of({}, 0), MathError::domain_error, "no terms");
                  t.expect_error(series_of({}, 10001), MathError::not_implemented, "many terms");
                  t.with(series_of({{1, 1, 1, -1}}, 1001), "p(1000)", [&](const QSeries& p) { t.expect_eq(p.back().to_string(), "24061467864032622473692149727991", "by MacMahon's recurrence"); });
              })
        .test("exponents",
              [](TestContext& t) {
                  t.expect_eq(series_of({{1, 1, 1, 24}}, 8).and_then(product_exponents), numbers({24, 24, 24, 24, 24, 24, 24}), "of the discriminant");
                  // The sum of q^(n^2) is eta(2z)^5 / (eta(z) eta(4z))^2.
                  t.with(theta_series(2, 0, 1, 40).and_then(product_exponents), "of the theta series", [&](const std::vector<BigInt>& a) {
                      t.expect_eq(std::vector(a.begin(), a.begin() + 8), numbers({-2, 3, -2, 1, -2, 3, -2, 1}), "exponents");
                      t.expect_eq(product_period(a), std::optional<std::size_t>{4}, "period");
                  });
                  t.expect_eq(power_product_series(numbers({-2, 3, -2, 1}), 5), numbers({1, 2, 0, 0, 2}), "back");
                  t.expect_error(product_exponents(numbers({2, 1})), MathError::domain_error, "starts with 2");
                  t.expect_eq(product_period(numbers({1, 2, 3})), std::optional<std::size_t>{}, "no period");
                  t.expect_eq(product_period(numbers({1, 2, 1})), std::optional<std::size_t>{}, "one and a half periods are not enough");
              })
        .test("dissection",
              [](TestContext& t) {
                  // Ramanujan: p(5n + 4) is a multiple of 5.
                  t.with(series_of({{1, 1, 1, -1}}, 100).and_then([](const QSeries& p) { return series_dissection(p, 5, 4); }), "p(5n + 4)", [&](const QSeries& p) {
                      t.expect(p.size() == 20 && std::ranges::all_of(p, [](const BigInt& c) { return c.mod(BigInt::from_i64(5)) == BigInt{}; }), "multiples of 5");
                      t.expect_eq(p.front(), BigInt::from_i64(5), "p(4)");
                  });
                  t.expect_error(series_dissection({}, 2, 2), MathError::domain_error, "offset");
              })
        .test("theta",
              [](TestContext& t) {
                  t.expect_eq(theta_series(3, 1, -1, 8), numbers({1, -1, -1, 0, 0, 1, 0, 1}), "pentagonal numbers");
                  t.expect_eq(theta_series(1, 1, 1, 7), numbers({2, 2, 0, 2, 0, 0, 2}), "triangular numbers, twice");
                  t.expect_eq(theta_product(3, 1, -1), std::vector<QFactor>{{1, 3, 3, 1}, {1, 2, 3, 1}, {1, 1, 3, 1}}, "three factors");
                  t.expect_error(theta_series(2, 1, 1, 5), MathError::domain_error, "half powers");
                  t.expect_error(theta_series(1, 3, 1, 5), MathError::domain_error, "b above a");
              })
        .test("two_variables",
              [](TestContext& t) {
                  t.expect_eq(jacobi_triple_series(4), LaurentQSeries{{-2, numbers({0, 0, 0, 1})}, {-1, numbers({0, -1, 0, 0})}, {0, numbers({1, 0, 0, 0})}, {1, numbers({-1, 0, 0, 0})}, {2, numbers({0, 1, 0, 0})}, {3, numbers({0, 0, 0, -1})}}, "Jacobi");
                  t.expect_eq(laurent_product_series(std::array{LaurentQFactor{1, 0, 1, 1}, LaurentQFactor{1, 1, 0, 1}, LaurentQFactor{1, -1, 1, 1}}, 40), jacobi_triple_series(40), "the triple product");
                  t.expect_eq(laurent_product_series(std::array{LaurentQFactor{1, 0, 1, 1}, LaurentQFactor{1, 1, 0, 1}, LaurentQFactor{1, -1, 1, 1}, LaurentQFactor{1, 2, 1, 2}, LaurentQFactor{1, -2, 1, 2}}, 40), quintuple_series(40), "the quintuple product");
                  t.expect_error(laurent_product_series(std::array{LaurentQFactor{1, 1001, 1, 1}}, 4), MathError::domain_error, "a large power");
              })
        .test("rogers_ramanujan",
              [](TestContext& t) {
                  t.expect_eq(andrews_gordon_series(2, 2, 20), numbers({1, 1, 1, 1, 2, 2, 3, 3, 4, 5, 6, 7, 9, 10, 12, 14, 17, 19, 23, 26}), "the first");
                  t.expect_eq(andrews_gordon_series(2, 1, 20), numbers({1, 0, 1, 1, 1, 1, 2, 2, 3, 3, 4, 4, 6, 6, 8, 9, 11, 12, 15, 16}), "the second");
                  t.expect_eq(andrews_gordon_series(3, 3, 20), numbers({1, 1, 2, 2, 3, 4, 6, 7, 10, 12, 16, 19, 25, 30, 38, 46, 57, 68, 84, 99}), "modulo 7");
                  t.expect_eq(andrews_gordon_product(2, 2), std::vector<QFactor>{{1, 1, 5, -1}, {1, 4, 5, -1}}, "1 and 4 modulo 5");
                  t.expect_error(andrews_gordon_series(2, 3, 5), MathError::domain_error, "i above k");
                  t.expect_error(andrews_gordon_product(1, 1), MathError::domain_error, "k = 1");
              })
        .run();
}
