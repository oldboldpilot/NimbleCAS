// Tests for nimblecas.bigmatrix: exact dense linear algebra over Q with an unbounded,
// overflow-free determinant (the big-backed counterpart to nimblecas.matrix).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.bigmatrix;
import nimblecas.testing;

using nimblecas::BigInt;
using nimblecas::BigMatrix;
using nimblecas::BigRational;
using nimblecas::MathError;
using nimblecas::Matrix;
using nimblecas::Rational;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;
using nimblecas::zip_results;

namespace {

auto exact_number(std::string_view text) -> BigRational { return BigRational::from_string(text).value_or(BigRational::from_int(-987654321)); }

auto matrix_of_rows(std::vector<std::vector<Rational>> rows) -> Matrix { return Matrix::from_rows(std::move(rows)).value_or(Matrix::zero(0, 0)); }

// The fallback is no right answer, so a check that meets it fails.
auto ratio(std::int64_t n, std::int64_t d) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }

// Exact BigRational fraction n/d (denominator known non-zero at each call site).
[[nodiscard]] auto brat(std::int64_t n, std::int64_t d) -> BigRational {
    return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321));
}

// The integer n lifted into Q as n/1.
[[nodiscard]] auto bi(std::int64_t v) -> BigRational {
    return BigRational::from_int(v);
}

// Build a BigMatrix from integer rows (low-index row first).
[[nodiscard]] auto bmat(const std::vector<std::vector<std::int64_t>>& rows) -> BigMatrix {
    std::vector<std::vector<BigRational>> r;
    r.reserve(rows.size());
    for (const auto& row : rows) {
        std::vector<BigRational> rr;
        rr.reserve(row.size());
        for (const std::int64_t v : row) {
            rr.push_back(BigRational::from_int(v));
        }
        r.push_back(std::move(rr));
    }
    return BigMatrix::from_rows(std::move(r)).transform([&](const auto& value) -> BigMatrix { return value; }).value_or(BigMatrix{});
}

// Build an int64-Rational Matrix from integer rows (for promotion / cross-check tests).
[[nodiscard]] auto imat(const std::vector<std::vector<std::int64_t>>& rows) -> Matrix {
    std::vector<std::vector<Rational>> r;
    r.reserve(rows.size());
    for (const auto& row : rows) {
        std::vector<Rational> rr;
        rr.reserve(row.size());
        for (const std::int64_t v : row) {
            rr.push_back(Rational::from_int(v));
        }
        r.push_back(std::move(rr));
    }
    return Matrix::from_rows(std::move(r)).value_or(Matrix::zero(0, 0));
}

// Promote an int64 Rational into a BigRational the same way BigMatrix::from_matrix does.
[[nodiscard]] auto promote(const Rational& r) -> BigRational {
    return BigRational::make(BigInt::from_i64(r.numerator()), BigInt::from_i64(r.denominator()))
        .value_or(BigRational::from_int(-987654321));
}

// 10^p as an exact BigRational integer.
[[nodiscard]] auto pow10(std::uint64_t p) -> BigRational {
    return BigRational::from_bigint(BigInt::from_u64(10).pow(p));
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.bigmatrix")
        .test("construction_and_accessors",
              [](TestContext& t) {
                  auto m = bmat({{1, 2, 3}, {4, 5, 6}});
                  t.expect(m.rows() == 2 && m.cols() == 3, "2x3 shape");
                  t.expect(!m.is_square(), "2x3 is not square");
                  t.expect(m.at(1, 2) == bi(6), "entry (1,2) is 6");
                  t.expect(BigMatrix::identity(3).is_square(), "identity is square");

                  // ragged rows are rejected
                  std::vector<std::vector<BigRational>> ragged{{bi(1), bi(2)}, {bi(3)}};
                  t.expect(BigMatrix::from_rows(std::move(ragged)) ==
                               std::unexpected(MathError::domain_error),
                           "ragged rows -> domain_error");

                  // an empty row list is rejected (unlike the empty-tolerant int64 Matrix)
                  t.expect(BigMatrix::from_rows({}) == std::unexpected(MathError::domain_error),
                           "empty row list -> domain_error");
              })
        .test("identity_zero_equality",
              [](TestContext& t) {
                  const auto id = BigMatrix::identity(3);
                  t.expect(id.at(0, 0) == bi(1) && id.at(1, 1) == bi(1) && id.at(2, 2) == bi(1),
                           "diagonal is 1");
                  t.expect(id.at(0, 1) == bi(0) && id.at(2, 0) == bi(0), "off-diagonal is 0");
                  t.expect(id == bmat({{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}), "identity(3) == I_3");
                  t.expect(id.is_equal(bmat({{1, 0, 0}, {0, 1, 0}, {0, 0, 1}})), "is_equal agrees");

                  const auto z = BigMatrix::zero(2, 3);
                  t.expect(z.rows() == 2 && z.cols() == 3, "zero(2,3) shape");
                  t.expect(z == bmat({{0, 0, 0}, {0, 0, 0}}), "zero matrix entries");

                  // A * I == A
                  auto a = bmat({{1, 2, 3}, {4, 5, 6}, {7, 8, 10}});
                  t.expect(a.multiply(BigMatrix::identity(3)) == a, "A * I == A");
              })
        .test("arithmetic_add_subtract_scale",
              [](TestContext& t) {
                  auto a = bmat({{1, 2}, {3, 4}});
                  auto b = bmat({{5, 6}, {7, 8}});
                  t.expect(a.add(b) == bmat({{6, 8}, {10, 12}}), "entrywise add");
                  t.expect(b.subtract(a) == bmat({{4, 4}, {4, 4}}), "entrywise subtract");
                  t.expect(a.scale(bi(2)) == bmat({{2, 4}, {6, 8}}), "scale by 2");
                  // scaling by 1/2 stays exact
                  t.with(a.scale(brat(1, 2)), "scale gives a value", [&](const auto& half) {
                      t.expect(half.at(0, 0) == brat(1, 2) && half.at(1, 1) == bi(2), "scale by 1/2");
                  });

                  t.expect(a.add(bmat({{1, 2, 3}})) == std::unexpected(MathError::domain_error),
                           "add with mismatched shape -> domain_error");
                  t.expect(a.subtract(bmat({{1, 2, 3}})) == std::unexpected(MathError::domain_error),
                           "subtract with mismatched shape -> domain_error");
              })
        .test("multiply_and_transpose",
              [](TestContext& t) {
                  // [[1,2],[3,4]] * [[5,6],[7,8]] = [[19,22],[43,50]]
                  t.with(bmat({{1, 2}, {3, 4}}).multiply(bmat({{5, 6}, {7, 8}})), "multiply gives a value", [&](const auto& prod) {
                      t.expect(prod == bmat({{19, 22}, {43, 50}}), "2x2 product matches hand result");
                  });

                  // transpose of a 2x3
                  t.with(bmat({{1, 2, 3}, {4, 5, 6}}).transpose(), "transpose gives a value", [&](const auto& tr) {
                      t.expect(tr == bmat({{1, 4}, {2, 5}, {3, 6}}), "transpose is 3x2");
                  });

                  // dimension-mismatch multiply -> domain_error (2x3 * 2x2)
                  auto bad = bmat({{1, 2, 3}, {4, 5, 6}}).multiply(bmat({{1, 2}, {3, 4}}));
                  t.expect(bad == std::unexpected(MathError::domain_error),
                           "inner-dim mismatch -> domain_error");
              })
        .test("determinant_small_and_edge_cases",
              [](TestContext& t) {
                  // det [[1,2],[3,4]] = 1*4 - 2*3 = -2
                  t.expect(bmat({{1, 2}, {3, 4}}).determinant() == bi(-2), "det 2x2 = -2");

                  // det [[6,1,1],[4,-2,5],[2,8,7]] = -306 (by hand)
                  t.expect(bmat({{6, 1, 1}, {4, -2, 5}, {2, 8, 7}}).determinant() ==
                               bi(-306),
                           "det 3x3 = -306");

                  // determinant of the identity is 1
                  t.expect(BigMatrix::identity(4).determinant() == bi(1), "det I_4 = 1");

                  // a singular matrix (two equal rows) has determinant 0
                  t.expect(bmat({{1, 2, 3}, {1, 2, 3}, {4, 5, 6}}).determinant() == bi(0),
                           "two equal rows -> det 0");
                  t.expect(bmat({{1, 2}, {2, 4}}).determinant() == bi(0),
                           "rank-1 2x2 -> det 0");

                  // the 0x0 determinant is the empty product 1
                  t.expect(BigMatrix::identity(0).determinant() == bi(1), "det of 0x0 = 1");

                  // a 1x1 determinant is the sole entry
                  t.expect(bmat({{7}}).determinant() == bi(7), "det 1x1 = entry");

                  // non-square determinant -> domain_error
                  t.expect(bmat({{1, 2, 3}}).determinant() == std::unexpected(MathError::domain_error),
                           "non-square det -> domain_error");
              })
        .test("determinant_needs_row_swap",
              [](TestContext& t) {
                  // A zero leading pivot forces the Bareiss row swap (and a sign flip).
                  // det [[0,1],[1,0]] = 0*0 - 1*1 = -1
                  t.expect(bmat({{0, 1}, {1, 0}}).determinant() == bi(-1),
                           "det [[0,1],[1,0]] = -1 (row swap)");
                  // det [[0,2,1],[1,0,0],[0,1,3]] = -5 (hand-checked); needs a swap at col 0
                  t.expect(bmat({{0, 2, 1}, {1, 0, 0}, {0, 1, 3}}).determinant() == bi(-5),
                           "det 3x3 with leading-zero pivot = -5");
              })
        .test("determinant_cross_check_int64_matrix",
              [](TestContext& t) {
                  // For small entries both tiers agree: promote the int64 Matrix and compare
                  // the BigMatrix determinant against the promoted Rational determinant.
                  auto a = imat({{1, 2}, {3, 4}});
                  t.with(BigMatrix::from_matrix(a), "from_matrix gives a value", [&](const auto& big) {
                      t.expect_that(zip_results(big.determinant(), a.determinant()), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return first == promote(second);
                      }, "2x2 det agrees with int64 Matrix");
                  });

                  auto b = imat({{6, 1, 1}, {4, -2, 5}, {2, 8, 7}});
                  t.with(BigMatrix::from_matrix(b), "from_matrix gives a value", [&](const auto& bigb) {
                      t.expect_that(zip_results(bigb.determinant(), b.determinant()), [&](const auto& made) {
                          const auto& [first, second] = made;
                          return first == promote(second);
                      }, "3x3 det agrees with int64 Matrix");
                      t.expect(bigb.determinant() == bi(-306), "cross-checked value is -306");
                  });
              })
        .test("determinant_overflows_int64_diagonal",
              [](TestContext& t) {
                  // diag(10^10, 10^10, 10^10): det = 10^30, far beyond the ~9.2e18 int64
                  // ceiling. The int64 Matrix::determinant would overflow here; BigMatrix is
                  // exact.
                  const std::int64_t k = 10000000000LL;  // 10^10 (fits int64)
                  auto d = bmat({{k, 0, 0}, {0, k, 0}, {0, 0, k}});
                  t.expect(d.determinant() == pow10(30), "det diag(10^10)^3 = 10^30");

                  // The int64 tier really does overflow on the same matrix: even a 2x2
                  // diag(10^10, 10^10) has det 10^20 > int64 max, surfacing as overflow.
                  auto small = imat({{k, 0}, {0, k}});
                  t.expect(small.determinant() == std::unexpected(MathError::overflow),
                           "int64 Matrix det overflows on diag(10^10, 10^10)");
                  // BigMatrix computes the same 2x2 exactly: 10^20.
                  t.expect(bmat({{k, 0}, {0, k}}).determinant() == pow10(20),
                           "BigMatrix det diag(10^10)^2 = 10^20 (exact)");
              })
        .test("determinant_overflows_int64_dense_4x4",
              [](TestContext& t) {
                  // A dense 4x4 Vandermonde on nodes {10, 20, 30, 40}. Its determinant is the
                  // product of pairwise differences:
                  //   prod_{i<j}(x_j - x_i)
                  //     = (20-10)(30-10)(40-10)(30-20)(40-20)(40-30)
                  //     = 10 * 20 * 30 * 10 * 20 * 10 = 12,000,000.
                  // (Small enough to hand-check, but its intermediate Bareiss products still
                  // exceed what a careless int64 path would hold; here we assert the exact
                  // value.)
                  auto v = bmat({{1, 10, 100, 1000},
                                 {1, 20, 400, 8000},
                                 {1, 30, 900, 27000},
                                 {1, 40, 1600, 64000}});
                  t.expect(v.determinant() == bi(12000000), "4x4 Vandermonde det");

                  // A diagonal 4x4 with 10^6 entries: det = 10^24, well past int64.
                  const std::int64_t m = 1000000LL;  // 10^6
                  auto big = bmat({{m, 0, 0, 0}, {0, m, 0, 0}, {0, 0, m, 0}, {0, 0, 0, m}});
                  t.expect(big.determinant() == pow10(24), "det diag(10^6)^4 = 10^24");
              })
        .test("determinant_multiplicativity_and_transpose",
              [](TestContext& t) {
                  // det(A*B) == det(A)*det(B) on a concrete pair.
                  auto a = bmat({{1, 2}, {3, 4}});     // det -2
                  auto b = bmat({{5, 6}, {7, 8}});     // det -2
                  t.with(zip_results(a.determinant(), b.determinant()), "determinant gives a value", [&](const auto& made) {
                      const auto& [da, db] = made;
                      t.with(a.multiply(b).and_then([&](const auto& value) { return value.determinant(); }), "multiply gives a value", [&](const auto& dab) {
                          t.expect(dab == da.multiply(db), "det(A*B) == det(A)*det(B)");
                          t.expect(dab == bi(4), "det(A*B) == 4 (hand-checked)");
                      });
                  });

                  // det(transpose) == det on a 3x3.
                  auto c = bmat({{6, 1, 1}, {4, -2, 5}, {2, 8, 7}});
                  t.expect_that(zip_results(c.transpose().and_then([&](const auto& value) { return value.determinant(); }), c.determinant()), [&](const auto& made) {
                      const auto& [first, second] = made;
                      return first == second;
                  }, "det(A^T) == det(A)");
              })
        .test("determinant_rational_entries",
              [](TestContext& t) {
                  // [[1/2, 1/3],[1/4, 1/5]]: det = 1/2*1/5 - 1/3*1/4 = 1/10 - 1/12 = 1/60.
                  t.with(BigMatrix::from_rows({{brat(1, 2), brat(1, 3)},
                                                 {brat(1, 4), brat(1, 5)}}), "from_rows gives a value", [&](const auto& m) {
                      t.expect(m.determinant() == brat(1, 60),
                               "det of a 1/2,1/3,1/4,1/5 matrix = 1/60");
                  });

                  // [[2/3, 1/6],[1/2, 3/4]]: det = 2/3*3/4 - 1/6*1/2 = 1/2 - 1/12 = 5/12.
                  t.with(BigMatrix::from_rows({{brat(2, 3), brat(1, 6)},
                                                  {brat(1, 2), brat(3, 4)}}), "from_rows gives a value", [&](const auto& m2) {
                      t.expect(m2.determinant() == brat(5, 12), "det = 5/12 (exact fraction)");
                  });
              })
        .test("from_matrix_promotion_round_trip",
              [](TestContext& t) {
                  // Integer + fractional entries survive promotion value-for-value.
                  const auto a = matrix_of_rows({{Rational::from_int(3), ratio(1, 2)},
                                              {ratio(-5, 4), Rational::from_int(0)}})
                               ;
                  t.with(BigMatrix::from_matrix(a), "from_matrix gives a value", [&](const auto& big) {
                      t.expect(big.rows() == 2 && big.cols() == 2, "promotion preserves shape");
                      t.expect(big.at(0, 0) == bi(3), "entry 3 round-trips");
                      t.expect(big.at(0, 1) == brat(1, 2), "entry 1/2 round-trips");
                      t.expect(big.at(1, 0) == brat(-5, 4), "entry -5/4 round-trips");
                      t.expect(big.at(1, 1) == bi(0), "entry 0 round-trips");
                  });

                  // A non-square Matrix promotes fine (from_matrix imposes no square rule).
                  t.with(BigMatrix::from_matrix(imat({{1, 2, 3}})), "from_matrix gives a value", [&](const auto& wide) {
                      t.expect(wide.rows() == 1 && wide.cols() == 3, "1x3 promotion shape");
                  });
              })
        .test("solve_small_exact",
              [](TestContext& t) {
                  // A = [[2,1],[1,3]], B = [[1],[2]] -> X = [[1/5],[3/5]].
                  //   2*(1/5) + 1*(3/5) = 2/5 + 3/5 = 1  ✓
                  //   1*(1/5) + 3*(3/5) = 1/5 + 9/5 = 2  ✓
                  auto a = bmat({{2, 1}, {1, 3}});
                  auto b = bmat({{1}, {2}});
                  auto r = a.solve(b);
                  const bool ok = r.has_value();
                  t.expect(ok, "2x2 solve succeeds");
                  if (!ok) {
                      return;
                  }
                  const auto& x = *r;
                  t.expect(x.rows() == 2 && x.cols() == 1, "solution is 2x1");
                  t.expect(x.at(0, 0) == brat(1, 5), "x0 == 1/5 (exact)");
                  t.expect(x.at(1, 0) == brat(3, 5), "x1 == 3/5 (exact)");

                  // Cross-check: A * X reproduces B exactly.
                  t.expect(a.multiply(x) == b, "A * X == B");
              })
        .test("solve_int64_overflowing_system",
              [](TestContext& t) {
                  // A = [[K,1],[1,K]] with K = 10^10, B = [[1],[0]].
                  //   det(A) = K^2 - 1 = 10^20 - 1 = 99999999999999999999 (> int64 max).
                  //   X = (1/det) [[K,-1],[-1,K]] [[1],[0]] = [K/det, -1/det].
                  // gcd(K, det) = 1 (det is odd and not a multiple of 5), so the reduced
                  // solution has a denominator of 10^20 - 1, well past the ~9.2e18 int64
                  // ceiling — a system the int64 Matrix::solve could not represent.
                  const std::int64_t k = 10000000000LL;  // 10^10 (fits int64)
                  auto a = bmat({{k, 1}, {1, k}});
                  auto b = bmat({{1}, {0}});
                  auto r = a.solve(b);
                  const bool ok = r.has_value();
                  t.expect(ok, "overflowing solve succeeds (bignum)");
                  if (!ok) {
                      return;
                  }
                  const auto& x = *r;
                  // Exact oracles via decimal-string BigRational construction.
                  const auto x0 = exact_number("10000000000/99999999999999999999");
                  const auto x1 = exact_number("-1/99999999999999999999");
                  t.expect(x.at(0, 0) == x0, "x0 == 10^10/(10^20-1) exactly");
                  t.expect(x.at(1, 0) == x1, "x1 == -1/(10^20-1) exactly");

                  // The denominator genuinely exceeds int64, proving the bignum advantage.
                  const auto int64_ceiling = BigRational::from_int(9223372036854775807LL);
                  const auto denom = BigRational::from_bigint(x.at(1, 0).denominator());
                  t.expect(denom > int64_ceiling,
                           "solution denominator exceeds the int64 ceiling");

                  // Cross-check: A * X reproduces B exactly.
                  t.expect(a.multiply(x) == b, "A * X == B (exact residue)");
              })
        .test("solve_singular_and_domain_errors",
              [](TestContext& t) {
                  // Singular A (rank-1) -> division_by_zero (no nonzero pivot in a column).
                  auto sing = bmat({{1, 2}, {2, 4}});
                  auto sb = bmat({{1}, {1}});
                  t.expect(sing.solve(sb) == std::unexpected(MathError::division_by_zero),
                           "singular A -> division_by_zero");

                  // Non-square A -> domain_error.
                  auto wide = bmat({{1, 2, 3}, {4, 5, 6}});
                  auto wb = bmat({{1}, {2}});
                  t.expect(wide.solve(wb) == std::unexpected(MathError::domain_error),
                           "non-square A -> domain_error");

                  // Row-count mismatch between A and B -> domain_error.
                  auto a = bmat({{2, 1}, {1, 3}});
                  auto mismatched = bmat({{1}, {2}, {3}});
                  t.expect(a.solve(mismatched) == std::unexpected(MathError::domain_error),
                           "B row-count mismatch -> domain_error");
              })
        .test("rank_over_bigrational",
              [](TestContext& t) {
                  // Rank-deficient: second row is twice the first -> rank 1.
                  t.expect(bmat({{1, 2}, {2, 4}}).rank() == 1, "rank [[1,2],[2,4]] == 1");
                  // Full-rank identity -> rank 3.
                  t.expect(BigMatrix::identity(3).rank() == 3, "rank I_3 == 3");
                  // The zero matrix has rank 0.
                  t.expect(BigMatrix::zero(3, 3).rank() == 0, "rank of zero matrix == 0");
                  // A full-rank 3x3 -> rank 3.
                  t.expect(bmat({{6, 1, 1}, {4, -2, 5}, {2, 8, 7}}).rank() == 3,
                           "rank of a nonsingular 3x3 == 3");
              })
        .run();
}
