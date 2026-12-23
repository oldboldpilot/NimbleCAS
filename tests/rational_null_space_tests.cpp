// Tests for nimblecas.rational_null_space with known answers, worked by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.rational_null_space;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Basis = std::vector<std::vector<BigRational>>;
auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.rational_null_space")
        .test("small_matrices",
              [](TestContext& t) {
                  // x + 2 y + 3 z = 0 and 4 x + 5 y + 6 z = 0: x = z, y = -2 z.
                  t.expect_eq(rational_null_space({{{0, r(1)}, {1, r(2)}, {2, r(3)}}, {{0, r(4)}, {1, r(5)}, {2, r(6)}}}, 3), Basis{{r(1), r(-2), r(1)}}, "rank 2");
                  t.expect_eq(rational_null_space({{{0, r(2)}, {1, r(3)}}, {{0, r(4)}, {1, r(6)}}}, 2), Basis{{r(-3, 2), r(1)}}, "rank 1");
                  t.expect_eq(rational_null_space({{{0, r(1)}}, {{1, r(5)}}}, 2), Basis{}, "rank 2 of 2");
                  t.expect_eq(rational_null_space({}, 2), Basis{{r(1), r(0)}, {r(0), r(1)}}, "no rows");
                  t.expect_eq(rational_null_space({{{0, r(0)}}, {}}, 1), Basis{{r(1)}}, "rows of zeros");
                  t.expect_eq(rational_null_space({}, 0), Basis{}, "no columns");
              })
        .test("refused",
              [](TestContext& t) {
                  t.expect_error(rational_null_space({{{2, r(1)}}}, 2), MathError::domain_error, "a column out of range");
                  t.expect_error(rational_null_space({}, 5001), MathError::domain_error, "5001 columns");
              })
        .run();
}
