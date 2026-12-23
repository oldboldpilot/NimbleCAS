// Tests for nimblecas.hypercomplex_products with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: Hamilton's relations; the octonion triples 123, 145, 176, 246, 257, 347, 365; products of blades by hand.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.hypercomplex_products;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using V = std::vector<BigRational>;
auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.hypercomplex_products")
        .test("signs",
              [](TestContext& t) {
                  t.expect(!negative_doubling_product(1, 2) && negative_doubling_product(2, 1) && !negative_doubling_product(0, 3), "i j = k, j i = -k, 1 k = k");
// For gammas -1 each common bit adds a sign: e1 e7 = e6 and e3 e6 = e5 there.
                  t.expect(negative_doubling_product(1, 7) && negative_doubling_product(3, 6) && negative_doubling_product(1, 6), "e1 e7 = -e6, e3 e6 = -e5, e1 e6 = -e7");
                  t.expect(!odd_blade_order(1, 2) && odd_blade_order(2, 1) && !odd_blade_order(4, 3), "e1 e2, e2 e1, e3 e12");
                  t.expect(takes_blades(BladePairs::all, 1, 1) && !takes_blades(BladePairs::disjoint, 1, 1) && takes_blades(BladePairs::contained, 1, 3) && !takes_blades(BladePairs::contained, 3, 1), "pairs");
              })
        .test("doubling",
              [](TestContext& t) {
                  // (1 + 2 i + 3 j + 4 k)(5 + 6 i + 7 j + 8 k)
                  t.expect_eq(doubling_product({r(-1), r(-1)}, V{r(1), r(2), r(3), r(4)}, V{r(5), r(6), r(7), r(8)}), V{r(-60), r(12), r(30), r(24)}, "quaternions");
                  t.expect_eq(doubling_product({r(-1), r(-1)}, std::vector{1.0, 2.0, 3.0, 4.0}, std::vector{5.0, 6.0, 7.0, 8.0}), std::vector{-60.0, 12.0, 30.0, 24.0}, "in double");
                  t.expect_eq(doubling_product({r(2, 3)}, V{r(1), r(1, 2)}, V{r(1), r(1, 2)}), V{r(7, 6), r(1)}, "(1 + e/2)^2 with e^2 = 2/3");
                  t.expect_error(doubling_product({r(0)}, V{r(1), r(1)}, V{r(1), r(1)}), MathError::domain_error, "gamma 0");
                  t.expect_error(doubling_product({r(1)}, V{r(1)}, V{r(1), r(1)}), MathError::domain_error, "one coefficient");
                  t.expect_error(doubling_product({}, std::vector{1e200}, std::vector{1e200}), MathError::overflow, "1e400");
              })
        .test("blades",
              [](TestContext& t) {
                  const V squares{r(1), r(-1), r(0), r(3, 2)};
                  const auto one = [&](std::uint32_t a, std::uint32_t b, BladePairs p) { return blade_product(squares, {{a, r(1)}}, {{b, r(1)}}, p); };
                  t.expect_eq(one(3, 3, BladePairs::all), BladeTerms{{0, r(1)}}, "(e1 e2)^2 = -e1^2 e2^2 = 1");
                  t.expect_eq(one(4, 4, BladePairs::all), BladeTerms{}, "e3^2 = 0");
                  t.expect_eq(one(9, 9, BladePairs::all), BladeTerms{{0, r(-3, 2)}}, "(e1 e4)^2 = -3/2");
                  t.expect_eq(one(2, 1, BladePairs::disjoint), BladeTerms{{3, r(-1)}}, "e2 ^ e1");
                  t.expect_eq(one(1, 3, BladePairs::contained), BladeTerms{{2, r(1)}}, "e1 _| e12 = e2");
                  t.expect_eq(one(3, 1, BladePairs::contained), BladeTerms{}, "e12 _| e1 = 0");
                  t.expect_eq(blade_product(squares, {{1, r(1, 2)}, {8, r(1, 3)}}, {{1, r(1, 2)}, {8, r(1, 3)}}, BladePairs::all), BladeTerms{{0, r(5, 12)}}, "(e1/2 + e4/3)^2 = 1/4 + 1/6");
                  t.expect_error(blade_product({r(1)}, {{2, r(1)}}, {}, BladePairs::all), MathError::domain_error, "a generator that is not there");
                  t.expect_error(blade_product(V(17), {}, {}, BladePairs::all), MathError::domain_error, "17 generators");
              })
        .test("subsets", [](TestContext& t) {
            const auto times = [](int a, int b) { return a * b; };
            t.expect_eq(subset_products(std::vector{2, 3, 5}, 1, times), std::vector{1, 2, 3, 6, 5, 10, 15, 30}, "products of 2, 3, 5");
            t.expect(subset_products(std::vector<int>(21, 1), 1, times).empty(), "21 factors");
        })
        .run();
}
