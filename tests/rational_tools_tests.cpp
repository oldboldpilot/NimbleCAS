// Tests for nimblecas.rational_tools.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.rational_tools;
import nimblecas.testing;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

using Values = std::vector<Rational>;
constexpr std::int64_t kLargest = std::numeric_limits<std::int64_t>::max();

auto r(std::int64_t v) -> Rational { return Rational::from_int(v); }

auto numbers(TestContext& t) -> void {
    const Values v{r(1), r(2), r(4)};
    t.expect(rational_sum(v) == r(7) && rational_sum(Values{}) == r(0), "the sum");
    t.expect(rational_dot(v, v) == r(21), "1 + 4 + 16");
    t.expect(rational_dot(v, v | std::views::drop(1)) == r(10), "1*2 + 2*4: the shorter range ends the sum");
    t.expect(squared_distance(v, v | std::views::reverse) == r(18) && squared_distance(v, std::views::repeat(r(2))) == r(5), "9 + 0 + 9, and 1 + 0 + 4 about 2");
    t.expect(Rational::make(1, 3).and_then([](const Rational& x) { return rational_power(x, 4); }) == Rational::make(1, 81), "(1/3)^4");
    t.expect(rational_power(r(0), 0) == r(1) && rational_power(r(2), 62) == r(std::int64_t{1} << 62), "0^0 = 1 and 2^62");
    t.expect_error(rational_power(r(2), 63), MathError::overflow, "2^63 is too large");
    t.expect_error(rational_sum(Values{r(kLargest), r(1)}), MathError::overflow, "a sum that is too large");
    t.expect(rational_power(r(-1), std::numeric_limits<std::size_t>::max()) == r(-1), "a large odd exponent");
}
auto polynomials(TestContext& t) -> void {
    const auto p = RationalPoly::from_coeffs({r(1), r(-3), r(2)});
    t.expect(evaluate_at(p, r(1)) == r(0) && evaluate_at(p, r(3)) == r(10), "1 - 3x + 2x^2");
    t.expect(evaluate_at(RationalPoly{}, r(5)) == r(0), "the zero polynomial");
    t.expect_error(evaluate_at(p, r(kLargest)), MathError::overflow, "a value that is too large");
}
auto matrices(TestContext& t) -> void {
    const auto made = matrix_of(2, 3, [](std::size_t i, std::size_t j) { return r(static_cast<std::int64_t>(10 * i + j)); });
    t.with(made, "a matrix from its entries", [&](const Matrix& m) {
        t.expect(row_of(m, 1) == Values{r(10), r(11), r(12)} && column_of(m, 2) == Values{r(2), r(12)}, "a row and a column");
        t.expect(row_of(m, m.rows()).empty() && column_of(m, std::numeric_limits<std::size_t>::max()).empty(), "no such row or column");
    });
    t.expect_error(matrix_of(2, 2, [](std::size_t i, std::size_t) { return r(1).divide(r(static_cast<std::int64_t>(i) - 1)); }), MathError::division_by_zero,
                   "the error of an entry");
    const auto solved = [](std::vector<Values> a, const Values& b) { return Matrix::from_rows(std::move(a)).and_then([&](const Matrix& m) { return solve_vector(m, b); }); };
    t.expect(solved({{r(2), r(1)}, {r(1), r(3)}}, {r(4), r(7)}) == Values{r(1), r(2)}, "2x + y = 4, x + 3y = 7");
    t.expect_error(solved({{r(2), r(1)}, {r(1), r(3)}}, {r(4)}), MathError::domain_error, "a right-hand side of another length");
    t.expect_error(solved({{r(1), r(1)}, {r(1), r(1)}}, {r(1), r(1)}), MathError::domain_error, "a singular matrix");
}

}  // namespace

auto main() -> int { return TestSuite{"nimblecas.rational_tools"}.test("numbers", numbers).test("polynomials", polynomials).test("matrices", matrices).run(); }
