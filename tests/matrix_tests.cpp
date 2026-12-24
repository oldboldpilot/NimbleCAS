// Tests for nimblecas.matrix: exact dense linear algebra over Q (ROADMAP 7.2).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.matrix;
import nimblecas.ratpoly.rational;
import nimblecas.testing;

using nimblecas::MathError;
using nimblecas::Matrix;
using nimblecas::Rational;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto matrix_of_rows(std::vector<std::vector<Rational>> rows) -> Matrix { return Matrix::from_rows(std::move(rows)).value_or(Matrix::zero(0, 0)); }

[[nodiscard]] auto rat(std::int64_t n, std::int64_t d) -> Rational {
    return Rational::make(n, d).value_or(Rational::from_int(-987654321));
}

[[nodiscard]] auto ri(std::int64_t v) -> Rational {
    return Rational::from_int(v);
}

// Build a Matrix from integer rows (low-index row first).
[[nodiscard]] auto mat(const std::vector<std::vector<std::int64_t>>& rows) -> Matrix {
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

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.matrix")
        .test("construction_and_accessors",
              [](TestContext& t) {
                  auto m = mat({{1, 2, 3}, {4, 5, 6}});
                  t.expect(m.rows() == 2 && m.cols() == 3, "2x3 shape");
                  t.expect(!m.is_square(), "2x3 is not square");
                  t.expect(m.at(1, 2) == ri(6), "entry (1,2) is 6");
                  t.expect(Matrix::identity(3).is_square(), "identity is square");

                  // ragged rows are rejected
                  std::vector<std::vector<Rational>> ragged{{ri(1), ri(2)}, {ri(3)}};
                  t.expect(Matrix::from_rows(std::move(ragged)) == std::unexpected(MathError::domain_error),
                           "ragged rows -> domain_error");
              })
        .test("identity_and_equality",
              [](TestContext& t) {
                  const auto id = Matrix::identity(3);
                  t.expect(id.at(0, 0) == ri(1) && id.at(1, 1) == ri(1) && id.at(2, 2) == ri(1),
                           "diagonal is 1");
                  t.expect(id.at(0, 1) == ri(0) && id.at(2, 0) == ri(0), "off-diagonal is 0");
                  t.expect(id == mat({{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}), "identity(3) == I_3");

                  // A * I == A
                  auto a = mat({{1, 2, 3}, {4, 5, 6}, {7, 8, 10}});
                  t.expect(a.multiply(Matrix::identity(3)) == a, "A * I == A");
              })
        .test("multiply_and_transpose",
              [](TestContext& t) {
                  // [[1,2],[3,4]] * [[5,6],[7,8]] = [[19,22],[43,50]]
                  t.with(mat({{1, 2}, {3, 4}}).multiply(mat({{5, 6}, {7, 8}})), "multiply gives a value", [&](const auto& prod) {
                      t.expect(prod == mat({{19, 22}, {43, 50}}), "2x2 product matches hand result");
                  });

                  // transpose of a 2x3
                  t.with(mat({{1, 2, 3}, {4, 5, 6}}).transpose(), "transpose gives a value", [&](const auto& tr) {
                      t.expect(tr == mat({{1, 4}, {2, 5}, {3, 6}}), "transpose is 3x2");
                  });

                  // dimension-mismatch multiply -> domain_error (2x3 * 2x2)
                  auto bad = mat({{1, 2, 3}, {4, 5, 6}}).multiply(mat({{1, 2}, {3, 4}}));
                  t.expect(bad == std::unexpected(MathError::domain_error), "inner-dim mismatch -> domain_error");
              })
        .test("add_subtract_scale_trace",
              [](TestContext& t) {
                  auto a = mat({{1, 2}, {3, 4}});
                  auto b = mat({{5, 6}, {7, 8}});
                  t.expect(a.add(b) == mat({{6, 8}, {10, 12}}), "entrywise add");
                  t.expect(b.subtract(a) == mat({{4, 4}, {4, 4}}), "entrywise subtract");
                  t.expect(a.scale(ri(2)) == mat({{2, 4}, {6, 8}}), "scale by 2");
                  t.expect(a.trace() == ri(5), "trace [[1,2],[3,4]] = 5");
                  t.expect(a.add(mat({{1, 2, 3}})) == std::unexpected(MathError::domain_error),
                           "add with mismatched shape -> domain_error");
                  t.expect(mat({{1, 2, 3}}).trace() == std::unexpected(MathError::domain_error),
                           "trace of non-square -> domain_error");
              })
        .test("determinant",
              [](TestContext& t) {
                  // det [[1,2],[3,4]] = 1*4 - 2*3 = -2
                  t.expect(mat({{1, 2}, {3, 4}}).determinant() == ri(-2),
                           "det 2x2 = -2");

                  // det [[6,1,1],[4,-2,5],[2,8,7]] = -306 (by hand)
                  t.expect(mat({{6, 1, 1}, {4, -2, 5}, {2, 8, 7}}).determinant() == ri(-306),
                           "det 3x3 = -306");

                  // determinant of the identity is 1
                  t.expect(Matrix::identity(4).determinant() == ri(1), "det I_4 = 1");

                  // a singular matrix has determinant 0
                  t.expect(mat({{1, 2}, {2, 4}}).determinant() == ri(0),
                           "singular det = 0");

                  // non-square determinant -> domain_error
                  t.expect(mat({{1, 2, 3}}).determinant() == std::unexpected(MathError::domain_error),
                           "non-square det -> domain_error");
              })
        .test("solve_linear_systems",
              [](TestContext& t) {
                  // 2x2: 2x + y = 3, x - y = 0  => x = y = 1
                  auto a2 = mat({{2, 1}, {1, -1}});
                  auto b2 = mat({{3}, {0}});
                  t.with(a2.solve(b2), "solve gives a value", [&](const auto& x2) {
                      t.expect(x2 == mat({{1}, {1}}), "2x2 solution is (1,1)");
                      t.expect(a2.multiply(x2) == b2, "A*x == b (2x2)");
                  });

                  // 3x3 classic system with solution (2, 3, -1)
                  auto a3 = mat({{2, 1, -1}, {-3, -1, 2}, {-2, 1, 2}});
                  auto b3 = mat({{8}, {-11}, {-3}});
                  t.with(a3.solve(b3), "solve gives a value", [&](const auto& x3) {
                      t.expect(x3 == mat({{2}, {3}, {-1}}), "3x3 solution is (2,3,-1)");
                      t.expect(a3.multiply(x3) == b3, "A*x == b (3x3)");
                  });

                  // singular system -> domain_error
                  auto sing = mat({{1, 2}, {2, 4}});
                  t.expect(sing.solve(mat({{1}, {2}})) == std::unexpected(MathError::domain_error),
                           "singular solve -> domain_error");
                  // mismatched row counts -> domain_error
                  t.expect(a2.solve(mat({{1}, {2}, {3}})) == std::unexpected(MathError::domain_error),
                           "row-count mismatch -> domain_error");
              })
        .test("inverse",
              [](TestContext& t) {
                  // inverse of [[1,2],[3,4]] is [[-2,1],[3/2,-1/2]]
                  auto a = mat({{1, 2}, {3, 4}});
                  t.with(a.inverse(), "inverse gives a value", [&](const auto& inv) {
                      const auto expected = matrix_of_rows(
                                          {{rat(-2, 1), rat(1, 1)}, {rat(3, 2), rat(-1, 2)}})
                                          ;
                      t.expect(inv == expected, "explicit 2x2 inverse");
                      t.expect_that(a.multiply(inv), [&](const auto& value) { return value == Matrix::identity(2); }, "A * A^-1 == I");
                      t.expect_that(inv.multiply(a), [&](const auto& value) { return value == Matrix::identity(2); }, "A^-1 * A == I");
                  });

                  // 3x3 inverse verified against identity
                  auto b = mat({{2, 1, -1}, {-3, -1, 2}, {-2, 1, 2}});
                  t.expect_that(b * b.inverse(), [&](const auto& value) { return value == Matrix::identity(3); }, "3x3 A * A^-1 == I");

                  // singular inverse -> domain_error
                  t.expect(mat({{1, 2}, {2, 4}}).inverse() == std::unexpected(MathError::domain_error),
                           "singular inverse -> domain_error");
                  // non-square inverse -> domain_error
                  t.expect(mat({{1, 2, 3}}).inverse() == std::unexpected(MathError::domain_error),
                           "non-square inverse -> domain_error");
              })
        .test("rank",
              [](TestContext& t) {
                  t.expect(Matrix::identity(3).rank() == 3, "rank of I_3 is 3");
                  t.expect(mat({{1, 2}, {2, 4}}).rank() == 1, "rank of a rank-1 matrix is 1");
                  t.expect(mat({{1, 2, 3}, {4, 5, 6}, {7, 8, 9}}).rank() == 2,
                           "rank of [[1..9]] is 2");
                  t.expect(Matrix::zero(2, 3).rank() == 0, "rank of the zero matrix is 0");
              })
        .test("overflow_is_reported",
              [](TestContext& t) {
                  const std::int64_t big = std::numeric_limits<std::int64_t>::max();
                  const auto a = matrix_of_rows({{ri(big), ri(big)}, {ri(big), ri(big)}});
                  // big + big overflows int64 during the entrywise sum.
                  t.expect(a.add(a) == std::unexpected(MathError::overflow),
                           "int64 overflow surfaces as MathError::overflow");
              })
        .test("rank_past_int64",
              [](TestContext& t) {
                  // By hand: the only non-zero column has two entries, so the rank is 1.
                  t.expect(mat({{0, 0, 0}, {0, 0, 1844674407370955161}, {0, 0, -12}}).rank() == 1,
                           "elimination overflows, the rank does not");
                  // The rows are independent: no multiple of one is the other.
                  const std::int64_t big = std::numeric_limits<std::int64_t>::max();
                  t.expect(mat({{big, big - 1}, {big - 1, big - 2}}).rank() == 2,
                           "determinant -1 through products near 2^126");
              })
        .test("from_entries",
              [](TestContext& t) {
                  const std::vector<Rational> entries{Rational::from_int(1), Rational::from_int(2), Rational::from_int(3), Rational::from_int(4), Rational::from_int(5), Rational::from_int(6)};
                  t.expect(Matrix::from_entries(2, 3, entries) == Matrix::from_rows({{entries[0], entries[1], entries[2]}, {entries[3], entries[4], entries[5]}}), "row by row");
                  t.expect_error(Matrix::from_entries(2, 2, entries), MathError::domain_error, "too many entries");
                  t.expect_error(Matrix::from_entries(std::size_t{1} << 63, 2, {}), MathError::domain_error, "a product that wraps to 0");
                  t.expect_that(Matrix::from_entries(0, 3, {}), [](const Matrix& m) { return m.rows() == 0 && m.cols() == 3; }, "no rows of width 3");
              })
        .run();
}
