// Tests for nimblecas.frobenius: exact invariant factors, minimal polynomial, and the
// rational canonical (Frobenius) form over Q via the Smith normal form of x*I - A.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.eigen;
import nimblecas.frobenius;
import nimblecas.testing;

using nimblecas::MathError;
using nimblecas::Matrix;
using nimblecas::Rational;
using nimblecas::RationalPoly;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::zip_results;

namespace {

[[nodiscard]] auto ri(std::int64_t v) -> Rational {
    return Rational::from_int(v);
}

[[nodiscard]] auto mat(std::vector<std::vector<Rational>> rows) -> Matrix {
    return Matrix::from_rows(std::move(rows)).value_or(Matrix::zero(0, 0));
}

// A polynomial from integer coefficients in ascending order (constant term first).
[[nodiscard]] auto poly(const std::vector<std::int64_t>& coeffs) -> RationalPoly {
    std::vector<Rational> rc;
    rc.reserve(coeffs.size());
    for (const std::int64_t v : coeffs) {
        rc.push_back(ri(v));
    }
    return RationalPoly::from_coeffs(std::move(rc));
}

// The product of a list of polynomials (empty product == the constant 1).
[[nodiscard]] auto product(const std::vector<RationalPoly>& fs) -> RationalPoly {
    RationalPoly acc = RationalPoly::constant(ri(1));
    for (const RationalPoly& f : fs) {
        acc = acc.multiply(f).value_or(RationalPoly::constant(Rational::from_int(-987654321)));
    }
    return acc;
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.frobenius")
        .test("hidden_companion_matrix_with_large_entries",
              [](TestContext& t) {
                  // The companion matrix of x^4 + 3x^3 - 5x^2 + 7x + 11 after four changes
                  // of basis with factor 97: its one invariant factor is that polynomial.
                  const auto I = [](std::int64_t v) { return Rational::from_int(v); };
                  const auto a = Matrix::from_rows({{I(0), I(0), I(95075913820), I(-980164059)},
                                       {I(1), I(0), I(104178), I(-1171)},
                                       {I(0), I(1), I(10104781), I(-104173)},
                                       {I(0), I(0), I(980164049), I(-10104784)}});
                  t.expect(a.has_value(), "the matrix");
                  if (!a) {
                      return;
                  }
                  const auto got = nimblecas::invariant_factors_int64(*a);
                  t.expect(got.has_value() && got->size() == 1, "one factor");
                  if (got && got->size() == 1) {
                      t.expect(got->front().is_equal(nimblecas::RationalPoly::from_coeffs(
                                   {I(11), I(7), I(-5), I(3), I(1)})),
                               "the planted polynomial");
                  }
              })
        .test("order_above_the_budget_is_refused",
              [](TestContext& t) {
                  const auto got = nimblecas::invariant_factors_int64(Matrix::identity(13));
                  t.expect(!got && got == std::unexpected(MathError::not_implemented), "order 13");
              })
        .test("companion_matrix_is_its_own_rcf",
              [](TestContext& t) {
                  // A = companion(x^2 - 5x + 6) = [[0,-6],[1,5]] (char poly x^2 - 5x + 6).
                  // A cyclic (companion) matrix has a single invariant factor = its char
                  // poly, and is already in rational canonical form, so RCF(A) == A.
                  const auto A = mat({{ri(0), ri(-6)}, {ri(1), ri(5)}});
                  t.with(nimblecas::invariant_factors_int64(A), "invariant_factors_int64 gives a value", [&](auto factors) {
                      t.expect(factors.size() == 1, "one invariant factor for a companion matrix");
                      t.expect(factors[0].is_equal(poly({6, -5, 1})),
                               "invariant factor = x^2 - 5x + 6");
                  });
                  t.with(nimblecas::rational_canonical_form_int64(A), "rational_canonical_form_int64 gives a value", [&](const auto& rcf) {
                      t.expect(rcf.is_equal(A), "RCF of a companion matrix is the matrix itself");
                  });
                  t.expect_that(nimblecas::minimal_polynomial_int64(A), [&](const auto& value) {
                      return value.is_equal(poly({6, -5, 1}));
                  }, "minimal polynomial = x^2 - 5x + 6");
              })
        .test("companion_matrix_builder_matches_convention",
              [](TestContext& t) {
                  // companion_matrix(x^2 + 1) = [[0,-1],[1,0]] (right-column form).
                  t.with(nimblecas::companion_matrix(poly({1, 0, 1})), "companion_matrix gives a value", [&](const auto& c) {
                      t.expect(c.is_equal(mat({{ri(0), ri(-1)}, {ri(1), ri(0)}})),
                               "companion(x^2+1) = [[0,-1],[1,0]]");
                      // A non-monic multiple normalises to the same companion.
                      t.with(nimblecas::companion_matrix(poly({3, 0, 3})), "companion_matrix gives a value", [&](const auto& c2) {
                          t.expect(c2.is_equal(c), "non-monic 3x^2+3 gives the same companion as x^2+1");
                      });
                  });
                  // A constant polynomial has no companion.
                  t.expect(nimblecas::companion_matrix(poly({7})) == std::unexpected(MathError::domain_error),
                           "constant polynomial => domain_error");
                  t.expect(nimblecas::companion_matrix(RationalPoly{}) ==
                               std::unexpected(MathError::domain_error),
                           "zero polynomial => domain_error");
              })
        .test("diagonal_repeated_eigenvalue_invariant_factors",
              [](TestContext& t) {
                  // A = diag(2, 2, 3). Char poly (x-2)^2 (x-3). The invariant factors are
                  // (x-2) and (x-2)(x-3) = x^2 - 5x + 6 (the (x-2) blocks cannot be a single
                  // companion of (x-2)^2 because A is diagonalisable there).
                  const auto A = mat({{ri(2), ri(0), ri(0)},
                                      {ri(0), ri(2), ri(0)},
                                      {ri(0), ri(0), ri(3)}});
                  t.with(nimblecas::invariant_factors_int64(A), "invariant_factors_int64 gives a value", [&](auto factors) {
                      t.expect(factors.size() == 2, "two invariant factors for diag(2,2,3)");
                      t.expect(factors[0].is_equal(poly({-2, 1})), "f_1 = x - 2");
                      t.expect(factors[1].is_equal(poly({6, -5, 1})), "f_2 = (x-2)(x-3) = x^2-5x+6");
                  });
                  t.expect_that(nimblecas::minimal_polynomial_int64(A), [&](const auto& value) {
                      return value.is_equal(poly({6, -5, 1}));
                  }, "minimal polynomial = (x-2)(x-3)");
                  // RCF = diag( C(x-2), C(x^2-5x+6) ) = [[2,0,0],[0,0,-6],[0,1,5]].
                  t.with(nimblecas::rational_canonical_form_int64(A), "rational_canonical_form_int64 gives a value", [&](const auto& rcf) {
                      t.expect(rcf.is_equal(mat({{ri(2), ri(0), ri(0)},
                                                 {ri(0), ri(0), ri(-6)},
                                                 {ri(0), ri(1), ri(5)}})),
                               "RCF(diag(2,2,3)) = [[2,0,0],[0,0,-6],[0,1,5]]");
                  });
              })
        .test("irrational_eigenvalues_stay_exact",
              [](TestContext& t) {
                  // A = [[0,-1],[1,0]] has char poly x^2 + 1 (eigenvalues +/- i, irrational
                  // over Q). The RCF is EXACT anyway: a single invariant factor x^2+1, and
                  // the form is the companion [[0,-1],[1,0]] = A itself. This is the key
                  // advantage over the Jordan form, which would need the eigenvalues.
                  const auto A = mat({{ri(0), ri(-1)}, {ri(1), ri(0)}});
                  t.with(nimblecas::invariant_factors_int64(A), "invariant_factors_int64 gives a value", [&](auto factors) {
                      t.expect(factors.size() == 1, "single invariant factor");
                      t.expect(factors[0].is_equal(poly({1, 0, 1})), "invariant factor = x^2 + 1");
                  });
                  t.expect_that(nimblecas::rational_canonical_form_int64(A), [&](const auto& value) {
                      return value.is_equal(A);
                  }, "RCF([[0,-1],[1,0]]) = the matrix itself");
              })
        .test("identity_has_repeated_linear_invariant_factors",
              [](TestContext& t) {
                  // The 2x2 identity is diagonalisable with a double eigenvalue 1: invariant
                  // factors (x-1), (x-1); minimal polynomial x-1 (not (x-1)^2). RCF == I.
                  const auto I = Matrix::identity(2);
                  t.with(nimblecas::invariant_factors_int64(I), "invariant_factors_int64 gives a value", [&](auto factors) {
                      t.expect(factors.size() == 2, "two invariant factors for I_2");
                      t.expect(factors[0].is_equal(poly({-1, 1})), "f_1 = x - 1");
                      t.expect(factors[1].is_equal(poly({-1, 1})), "f_2 = x - 1");
                  });
                  t.expect_that(nimblecas::minimal_polynomial_int64(I), [&](const auto& value) {
                      return value.is_equal(poly({-1, 1}));
                  }, "minimal polynomial of I_2 = x - 1");
                  t.expect_that(nimblecas::rational_canonical_form_int64(I), [&](const auto& value) { return value.is_equal(I); }, "RCF(I_2) = I_2");
              })
        .test("product_of_invariant_factors_equals_characteristic_polynomial",
              [](TestContext& t) {
                  // Independent cross-check (Rule 32 honesty path): the product of the
                  // invariant factors must equal the Faddeev-LeVerrier characteristic
                  // polynomial exactly, for several distinct matrices.
                  const std::vector<Matrix> mats = {
                      mat({{ri(2), ri(1)}, {ri(0), ri(2)}}),            // Jordan block, char (x-2)^2
                      mat({{ri(1), ri(2), ri(3)},
                           {ri(0), ri(4), ri(5)},
                           {ri(0), ri(0), ri(6)}}),                     // upper triangular
                      mat({{ri(0), ri(-1)}, {ri(1), ri(0)}}),           // char x^2 + 1
                      mat({{ri(2), ri(0), ri(0)},
                           {ri(0), ri(2), ri(0)},
                           {ri(0), ri(0), ri(3)}}),                     // diag(2,2,3)
                  };
                  for (std::size_t k = 0; k < mats.size(); ++k) {
                      t.with(zip_results(nimblecas::invariant_factors_int64(mats[k]), nimblecas::characteristic_polynomial_int64(mats[k])), "invariant_factors_int64 and characteristic_polynomial_int64 give values", [&](const auto& made) {
                          const auto& [factors, charpoly] = made;
                          t.expect(product(factors).is_equal(charpoly),
                                   "prod(invariant factors) == characteristic polynomial");
                          // The minimal polynomial (last factor) always divides the char poly.
                          t.with(nimblecas::minimal_polynomial_int64(mats[k]), "minimal_polynomial_int64 gives a value", [&](const auto& mp) {
                              t.expect_that(charpoly.divide(mp), [&](const auto& value) {
                                  return value.remainder.is_zero();
                              }, "minimal polynomial divides the characteristic polynomial");
                          });
                      });
                  }
                  // The Jordan block [[2,1],[0,2]] is non-derogatory: a single invariant
                  // factor (x-2)^2, so its minimal polynomial is the full char poly.
                  t.with(nimblecas::invariant_factors_int64(mats[0]), "invariant_factors_int64 gives a value", [&](auto jf) {
                      t.expect(jf.size() == 1, "Jordan block has a single invariant factor");
                      t.expect(jf[0].is_equal(poly({4, -4, 1})), "invariant factor = (x-2)^2");
                  });
              })
        .test("non_diagonal_nilpotent_retains_polynomial_pivots",
              [](TestContext& t) {
                  // A = J_2(0) (+) J_1(0) = [[0,1,0],[0,0,0],[0,0,0]] is NON-diagonal and
                  // nilpotent (A^2 = 0, A != 0). This is the path where the SNF carries a
                  // genuine polynomial pivot through the divisibility fold rather than a
                  // scalar. Invariant factors x | x^2 (product x^3 = char poly), min poly x^2.
                  const auto A = mat({{ri(0), ri(1), ri(0)},
                                      {ri(0), ri(0), ri(0)},
                                      {ri(0), ri(0), ri(0)}});
                  t.with(nimblecas::invariant_factors_int64(A), "invariant_factors_int64 gives a value", [&](auto factors) {
                      t.expect(factors.size() == 2, "two invariant factors for J2(0)+J1(0)");
                      t.expect(factors[0].is_equal(poly({0, 1})), "f_1 = x");
                      t.expect(factors[1].is_equal(poly({0, 0, 1})), "f_2 = x^2 (chain x | x^2)");
                      t.expect_that(nimblecas::minimal_polynomial_int64(A), [&](const auto& value) {
                          return value.is_equal(poly({0, 0, 1}));
                      }, "minimal polynomial = x^2");
                      // Product of invariant factors == characteristic polynomial x^3.
                      t.with(nimblecas::characteristic_polynomial_int64(A), "characteristic_polynomial_int64 gives a value", [&](const auto& charpoly) {
                          t.expect(product(factors).is_equal(charpoly),
                                   "x * x^2 = x^3 = characteristic polynomial");
                          t.expect(charpoly.is_equal(poly({0, 0, 0, 1})), "characteristic polynomial = x^3");
                      });
                  });
                  // RCF = diag( C(x), C(x^2) ). C(x) = [[0]] (1x1); C(x^2) = [[0,0],[1,0]].
                  // Block diagonal => [[0,0,0],[0,0,0],[0,1,0]].
                  t.with(nimblecas::rational_canonical_form_int64(A), "rational_canonical_form_int64 gives a value", [&](const auto& rcf) {
                      t.expect(rcf.is_equal(mat({{ri(0), ri(0), ri(0)},
                                                 {ri(0), ri(0), ri(0)},
                                                 {ri(0), ri(1), ri(0)}})),
                               "RCF(J2(0)+J1(0)) = [[0,0,0],[0,0,0],[0,1,0]]");
                  });
              })
        .test("one_by_one_matrix",
              [](TestContext& t) {
                  // A = [[5]]: a single 1x1 companion of x - 5.
                  const auto A = mat({{ri(5)}});
                  t.with(nimblecas::invariant_factors_int64(A), "invariant_factors_int64 gives a value", [&](auto factors) {
                      t.expect(factors.size() == 1, "one invariant factor for a 1x1 matrix");
                      t.expect(factors[0].is_equal(poly({-5, 1})), "invariant factor = x - 5");
                  });
                  t.expect_that(nimblecas::minimal_polynomial_int64(A), [&](const auto& value) { return value.is_equal(poly({-5, 1})); }, "minimal polynomial = x - 5");
                  t.expect_that(nimblecas::rational_canonical_form_int64(A), [&](const auto& value) { return value.is_equal(mat({{ri(5)}})); }, "RCF([[5]]) = [[5]]");
              })
        .test("empty_matrix_conventions",
              [](TestContext& t) {
                  // The 0x0 (empty) operator: no invariant factors, minimal polynomial 1
                  // (empty product), and a 0x0 rational canonical form.
                  const Matrix empty{};
                  t.expect(empty.rows() == 0 && empty.cols() == 0, "empty matrix is 0x0");
                  t.expect_that(nimblecas::invariant_factors_int64(empty), [&](const auto& value) { return value.empty(); }, "0x0 has no invariant factors");
                  t.expect_that(nimblecas::minimal_polynomial_int64(empty), [&](const auto& value) {
                      return value.is_equal(poly({1}));
                  }, "minimal polynomial of 0x0 = constant 1");
                  t.with(nimblecas::rational_canonical_form_int64(empty), "rational_canonical_form_int64 gives a value", [&](const auto& rcf) {
                      t.expect(rcf.rows() == 0 && rcf.cols() == 0, "RCF of 0x0 is 0x0");
                      t.expect(rcf.is_equal(Matrix{}), "RCF(0x0) == the empty matrix");
                  });
              })
        .test("non_diagonal_two_nontrivial_factors",
              [](TestContext& t) {
                  // A = C(x^2+1) (+) C(x^2+1): a 4x4 direct sum of two companion blocks, NON
                  // -diagonal, with two equal degree-2 invariant factors (chain (x^2+1) |
                  // (x^2+1)). Both blocks share minimal polynomial x^2+1, so the invariant
                  // factors are [x^2+1, x^2+1], product (x^2+1)^2, and RCF == A itself.
                  const auto A = mat({{ri(0), ri(-1), ri(0), ri(0)},
                                      {ri(1), ri(0), ri(0), ri(0)},
                                      {ri(0), ri(0), ri(0), ri(-1)},
                                      {ri(0), ri(0), ri(1), ri(0)}});
                  t.with(nimblecas::invariant_factors_int64(A), "invariant_factors_int64 gives a value", [&](auto factors) {
                      t.expect(factors.size() == 2, "two invariant factors for C(x^2+1)+C(x^2+1)");
                      t.expect(factors[0].is_equal(poly({1, 0, 1})), "f_1 = x^2 + 1");
                      t.expect(factors[1].is_equal(poly({1, 0, 1})), "f_2 = x^2 + 1");
                      t.expect_that(nimblecas::minimal_polynomial_int64(A), [&](const auto& value) {
                          return value.is_equal(poly({1, 0, 1}));
                      }, "minimal polynomial = x^2 + 1");
                      t.with(nimblecas::characteristic_polynomial_int64(A), "characteristic_polynomial_int64 gives a value", [&](const auto& charpoly) {
                          t.expect(product(factors).is_equal(charpoly),
                                   "(x^2+1)^2 = characteristic polynomial");
                          t.expect(charpoly.is_equal(poly({1, 0, 2, 0, 1})),
                                   "characteristic polynomial = x^4 + 2x^2 + 1");
                      });
                  });
                  t.expect_that(nimblecas::rational_canonical_form_int64(A), [&](const auto& value) { return value.is_equal(A); }, "RCF(C(x^2+1)+C(x^2+1)) = A itself");
              })
        .test("non_square_is_domain_error",
              [](TestContext& t) {
                  const auto rect = mat({{ri(1), ri(2), ri(3)}, {ri(4), ri(5), ri(6)}});
                  t.expect(nimblecas::invariant_factors_int64(rect) == std::unexpected(MathError::domain_error),
                           "invariant_factors_int64 of a 2x3 => domain_error");
                  t.expect(nimblecas::minimal_polynomial_int64(rect) == std::unexpected(MathError::domain_error),
                           "minimal_polynomial_int64 of a 2x3 => domain_error");
                  t.expect(nimblecas::rational_canonical_form_int64(rect) ==
                               std::unexpected(MathError::domain_error),
                           "rational_canonical_form_int64 of a 2x3 => domain_error");
              })
        .run();
}
