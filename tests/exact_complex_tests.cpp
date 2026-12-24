// Tests for nimblecas.exact_complex with known answers, worked by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.testing;
import nimblecas.exact_complex;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto z(std::int64_t re, std::int64_t im = 0) -> ExactComplex { return exact_complex(re, im); }
auto q(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{}); }
auto poly(std::vector<ExactComplex> c) -> ExactComplexPoly { return ExactComplexPoly{std::move(c)}; }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.exact_complex")
        .test("numbers",
              [](TestContext& t) {
                  t.expect_eq(z(1, 2) * z(3, -4), z(11, 2), "(1 + 2 i)(3 - 4 i)");
                  t.expect_eq(z(1, 2).inverse(), ExactComplex{q(1, 5), q(-2, 5)}, "1 / (1 + 2 i)");
                  t.expect_eq(z(3, -4).norm(), q(25, 1), "|3 - 4 i|^2");
                  t.expect_error(z(0).inverse(), MathError::division_by_zero, "1 / 0");
                  t.expect_eq(ExactComplex{q(1, 2), q(-3, 1)}.to_string(), "1/2 - 3 i", "text");
                  t.expect_eq(z(0, 1).to_string() + z(0, -1).to_string() + z(0).to_string(), "i-i0", "text of i, -i and 0");
              })
        .test("polynomials",
              [](TestContext& t) {
                  const auto p = poly({z(0, 1), z(1)}) * poly({z(0, -1), z(1)});
                  t.expect_eq(p, poly({z(1), z(0), z(1)}), "(z + i)(z - i) = z^2 + 1");
                  t.expect_eq(p.at(z(1, 1)), z(1, 2), "at 1 + i");
                  t.expect_eq(poly({z(1), z(0), z(0)}).degree(), std::int64_t{0}, "leading zeros go");
                  t.expect_eq(poly({z(1, 1), z(2)}).reversed(2), poly({z(0), z(2), z(1, -1)}), "z^2 conj(p(1 / conj(z)))");
                  t.expect_error(poly({z(1), z(2)}).reversed(0), MathError::domain_error, "n below the degree");
                  t.expect_eq(poly({z(2), z(3), z(1)}).divide(poly({z(1), z(1)})), std::pair{poly({z(2), z(1)}), poly({})}, "(z + 1)(z + 2) / (z + 1)");
                  t.expect_error(p.divide({}), MathError::division_by_zero, "by 0");
                  t.expect_eq(common_divisor(p * poly({z(5), z(1)}), poly({z(0, 1), z(1)}) * poly({z(7), z(2)})), poly({z(0, 1), z(1)}), "the common factor z + i");
                  t.expect_eq(p.derivative(), poly({z(0), z(2)}), "2 z");
                  t.expect_eq(poly({z(1), z(0), z(0, 2)}).to_string(), "(1) + (2 i) z^2", "text");
              })
        .test("multiplicity",
              [](TestContext& t) {
                  const auto a = poly({z(-1), z(1)});
                  const auto b = poly({z(0, 1), z(1)});
                  t.expect_eq(by_multiplicity((a * b * b * b).scaled(z(0, 3))), std::vector{a, poly({z(1)}), b}, "(z - 1)(z + i)^3");
                  t.expect_eq(by_multiplicity(poly({z(4)})).size(), std::size_t{0}, "a constant");
              })
        .test("quotients",
              [](TestContext& t) {
                  // (z^2 + 1) / (2 (z + i)) = (z - i) / 2
                  const ExactComplexQuotient f{poly({z(1), z(0), z(1)}), poly({z(0, 2), z(2)})};
                  t.expect_eq(reduced(f), ExactComplexQuotient{poly({{q(0, 1), q(-1, 2)}, {q(1, 2), q(0, 1)}}), poly({z(1)})}, "a common factor goes");
                  t.expect_eq(value_at(f, z(1)), ExactComplex{q(1, 2), q(-1, 2)}, "at 1");
                  t.expect_error(value_at(f, z(0, -1)), MathError::division_by_zero, "0 / 0 is not looked into");
                  t.expect_eq(taylor_series({poly({z(1)}), poly({z(1), z(-1)})}, z(2), 3), std::vector{z(-1), z(1), z(-1)}, "1 / (1 - z) at 2");
                  t.expect_error(taylor_series({poly({z(1)}), poly({z(1), z(-1)})}, z(1), 3), MathError::division_by_zero, "at its pole");
                  t.expect_error(reduced({poly({z(1)}), {}}), MathError::division_by_zero, "the denominator 0");
              })
        .run();
}
