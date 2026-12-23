// Tests for nimblecas.hypercomplex_integers with known answers.
// @author Olumuyiwa Oluwasanmi
//
// Sources: the numbers of integers of a norm are 24 times the sum of the odd divisors of n (hurwitz), 240 times the sum of
// the cubes of the divisors (octavian, theta series of E8), 4 (d_1 - d_3) (gaussian) and 8 times the sum of the divisors
// that 4 does not divide (Jacobi); the numbers of Hurwitz and Radon from their formula in the article
// "Hurwitz's theorem (composition algebras)" and "Radon-Hurwitz number" of Wikipedia; the rest by hand.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigmatrix;
import nimblecas.bigrational;
import nimblecas.cayley_dickson;
import nimblecas.hypercomplex_integers;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using E = CayleyDickson<BigRational>;
using enum IntegerRing;

auto r(std::int64_t n, std::int64_t d = 1) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational{});
}
// Twice the coefficients, for 2, 4 or 8 of them.
auto halves(const std::vector<std::int64_t>& twice) -> E {
    std::vector<BigRational> c;
    std::ranges::transform(twice, std::back_inserter(c), [](std::int64_t v) { return r(v, 2); });
    return CayleyDicksonAlgebra::standard(static_cast<std::size_t>(std::countr_zero(twice.size())))
        .and_then([&](const CayleyDicksonAlgebra& a) { return E::make(a, std::move(c)); })
        .value_or(E{});
}
auto element(std::vector<std::int64_t> c) -> E {
    std::ranges::for_each(c, [](std::int64_t& v) { v *= 2; });
    return halves(c);
}

auto counts(IntegerRing ring, std::int64_t last) -> std::vector<std::size_t> {
    std::vector<std::size_t> out;
    for (std::int64_t n = 0; n <= last; ++n) {
        out.push_back(integers_of_norm(ring, n).transform([](const auto& all) { return all.size(); }).value_or(0));
    }
    return out;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.hypercomplex_integers")
        .test("membership",
              [](TestContext& t) {
                  t.expect_eq(is_integral(hurwitz, halves({1, 1, -1, 3})), true, "four halves");
                  t.expect_eq(is_integral(hurwitz, halves({1, 1, -1, 2})), false, "three halves");
                  t.expect_eq(is_integral(lipschitz, halves({1, 1, -1, 3})), false, "no halves among the lipschitz integers");
                  t.expect_eq(is_integral(octavian, halves({1, 1, 0, 0, 1, 1, 0, 0})), true, "0145");
                  t.expect_eq(is_integral(octavian, halves({1, 0, 1, 0, 1, 0, 1, 0})), false, "0246, which Kirmse took");
                  t.expect_eq(is_integral(gaussian, E::make(CayleyDicksonAlgebra::standard(1).value_or(CayleyDicksonAlgebra{}), {r(1, 3), r(1)}).value_or(E{})), false, "1/3");
                  t.expect_error(is_integral(hurwitz, element({1, 2})), MathError::domain_error, "a complex number");
              })
        .test("numbers_of_integers",
              [](TestContext& t) {
                  t.expect_eq(counts(gaussian, 10), std::vector<std::size_t>{1, 4, 4, 0, 4, 8, 0, 0, 4, 4, 8}, "gaussian");
                  t.expect_eq(counts(lipschitz, 6), std::vector<std::size_t>{1, 8, 24, 32, 24, 48, 96}, "lipschitz");
                  t.expect_eq(counts(hurwitz, 7), std::vector<std::size_t>{1, 24, 24, 96, 24, 144, 96, 192}, "hurwitz");
                  t.expect_eq(counts(gravesian, 2), std::vector<std::size_t>{1, 16, 112}, "gravesian");
                  t.expect_eq(counts(octavian, 4), std::vector<std::size_t>{1, 240, 2160, 6720, 17520}, "octavian");
                  t.expect_error(integers_of_norm(octavian, 6), MathError::not_implemented, "norm 6");
                  t.expect_eq(integers_of_norm(hurwitz, -1), std::vector<E>{}, "norm -1");
              })
        .test("the_octavian_units_are_closed",
              [](TestContext& t) {
                  // All products of the vectors of a basis lie in the ring, so all products do.
                  for (const IntegerRing ring : {gaussian, lipschitz, hurwitz, gravesian, octavian}) {
                      t.with(integral_basis(ring), "a basis", [&](const std::vector<E>& basis) {
                          for (const E& x : basis) {
                              for (const E& y : basis) {
                                  t.expect_that(x.multiply(y), [&](const E& p) { return is_integral(ring, p) == true; }, "a product of the basis");
                              }
                          }
                      });
                  }
                  t.expect_that(integral_basis(hurwitz), [](const auto& b) { return b.size() == 4 && b.back() == halves({1, 1, 1, 1}); }, "the basis of the hurwitz integers");
              })
        .test("nearest",
              [](TestContext& t) {
                  t.expect_eq(nearest_integer(gaussian, halves({3, -3})), element({2, -1}), "3/2 - 3/2 i");
                  t.expect_eq(nearest_integer(hurwitz, halves({1, 1, 1, 1})), halves({1, 1, 1, 1}), "itself");
                  t.expect_that(nearest_integer(lipschitz, halves({1, 1, 1, 1})), [](const E& q) {
                      return q.subtract(halves({1, 1, 1, 1})).and_then([](const E& d) { return d.norm_squared(); }) == r(1);
                  }, "distance 1");
              })
        .test("division",
              [](TestContext& t) {
                  // By hand: (5 + 3 i) / (2 + i) = 13/5 + i/5, nearest 3, remainder 5 + 3 i - 6 - 3 i = -1.
                  t.expect_that(divide_integers(gaussian, element({5, 3}), element({2, 1}), DivisorSide::right), [](const IntegerDivision& d) {
                      return d.quotient == element({3, 0}) && d.remainder == element({-1, 0});
                  }, "5 + 3 i by 2 + i");
                  t.expect_error(divide_integers(lipschitz, element({1, 1, 1, 1}), element({2, 0, 0, 0}), DivisorSide::right), MathError::domain_error,
                                 "1 + i + j + k by 2 among the lipschitz integers");
                  t.expect_that(divide_integers(hurwitz, element({1, 1, 1, 1}), element({2, 0, 0, 0}), DivisorSide::left), [](const IntegerDivision& d) {
                      return d.quotient == halves({1, 1, 1, 1}) && d.remainder.is_zero();
                  }, "but among the hurwitz integers");
                  t.expect_error(divide_integers(hurwitz, element({1, 1, 1, 1}), element({0, 0, 0, 0}), DivisorSide::left), MathError::division_by_zero, "by 0");
                  t.expect_error(divide_integers(hurwitz, halves({1, 0, 0, 0}), element({1, 0, 0, 0}), DivisorSide::left), MathError::domain_error, "1/2 is no integer");
              })
        .test("common_divisors",
              [](TestContext& t) {
                  // 5 = (2 + i)(2 - i) and 3 + i = (1 - i)(1 + 2 i) = (1 + i)(2 - i).
                  t.expect_that(greatest_common_divisor(gaussian, element({5, 0}), element({3, 1}), DivisorSide::right), [](const E& d) { return d.norm_squared() == r(5); }, "5 and 3 + i");
                  t.expect_that(greatest_common_divisor(hurwitz, element({13, 0, 0, 0}), element({5, 1, 0, 0}), DivisorSide::left), [](const E& d) { return d.norm_squared() == r(13); },
                                "13 and 5 + i, of norm 26");
                  t.expect_error(greatest_common_divisor(octavian, element({1, 0, 0, 0, 0, 0, 0, 0}), element({1, 0, 0, 0, 0, 0, 0, 0}), DivisorSide::left), MathError::not_implemented, "octavian");
                  t.expect_eq(greatest_common_divisor(gaussian, element({0, 0}), element({0, 0}), DivisorSide::left), element({0, 0}), "0 and 0");
              })
        .test("factors",
              [](TestContext& t) {
                  const E x = element({4, 2, 6, 8});  // 2 (2 + i + 3 j + 4 k), norm 120 = 2 2 2 3 5
                  t.with(factor_hurwitz(x), "norm 120", [&](const HurwitzFactors& f) {
                      std::vector<BigRational> norms;
                      Result<E> product = element({1, 0, 0, 0});
                      for (const E& p : f.primes) {
                          norms.push_back(p.norm_squared().value_or(BigRational{}));
                          product = product.and_then([&](const E& done) { return done.multiply(p); });
                          t.expect_eq(is_integral(hurwitz, p), true, "a hurwitz integer");
                      }
                      t.expect_eq(norms, std::vector{r(2), r(2), r(2), r(3), r(5)}, "the primes");
                      t.expect_eq(product.and_then([&](const E& p) { return p.multiply(f.unit); }), x, "the product");
                      t.expect_eq(f.unit.norm_squared(), r(1), "a unit");
                  });
                  t.expect_error(factor_hurwitz(element({0, 0, 0, 0})), MathError::domain_error, "0");
                  t.expect_error(factor_hurwitz(halves({1, 0, 0, 0})), MathError::domain_error, "1/2");
              })
        .test("sums_of_squares",
              [](TestContext& t) {
                  std::vector<std::int64_t> numbers;
                  for (std::int64_t n = 1; n <= 16; ++n) {
                      numbers.push_back(hurwitz_radon_number(n).value_or(0));
                      t.expect_eq(has_square_identity(n), n == 1 || n == 2 || n == 4 || n == 8, "Hurwitz: 1, 2, 4, 8 only");
                  }
                  t.expect_eq(numbers, std::vector<std::int64_t>{1, 2, 1, 4, 1, 2, 1, 8, 1, 2, 1, 4, 1, 2, 1, 9}, "Radon and Hurwitz up to 16");
                  t.expect_eq(hurwitz_radon_number(32), 10, "32");
                  t.expect_eq(hurwitz_radon_number(64), 12, "64");
                  t.expect_eq(hurwitz_radon_number(128), 16, "128");
                  t.expect_eq(hurwitz_radon_number(256), 17, "256");
                  t.expect_error(hurwitz_radon_number(0), MathError::domain_error, "0");
                  for (const std::int64_t n : {1, 2, 3, 4, 6, 8, 12, 16, 32, 48}) {
                      t.expect_that(square_formula(n), [&](const std::vector<BigMatrix>& m) {
                          return static_cast<std::int64_t>(m.size()) == hurwitz_radon_number(n) && is_square_formula(m) && m.front() == BigMatrix::identity(static_cast<std::size_t>(n));
                      }, std::format("a formula for {} squares", n));
                  }
                  // Diophantus: (1 + 4)(9 + 16) = (3 - 8)^2 + (4 + 6)^2.
                  t.expect_that(square_formula(2), [](const auto& m) { return apply_square_formula(m, {r(1), r(2)}, {r(3), r(4)}) == std::vector{r(-5), r(10)}; }, "two squares");
                  t.expect(!is_square_formula({BigMatrix::identity(2), BigMatrix::identity(2)}), "1 and 1 do not anticommute");
                  t.expect(!is_square_formula({}) && !is_square_formula({BigMatrix::zero(2, 3)}), "no square matrices");
                  t.expect_error(apply_square_formula({BigMatrix::identity(2)}, {r(1)}, {r(1)}), MathError::domain_error, "sizes");
                  t.expect_error(square_formula(256), MathError::not_implemented, "256 squares");
              })
        .run();
}
