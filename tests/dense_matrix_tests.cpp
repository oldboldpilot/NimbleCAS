// Tests for nimblecas.dense_matrix: shapes, entries, products by hand, and sizes that are refused.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using C = std::complex<double>;

// Every operation can run at compile time.
static_assert([] {
    RealMatrix a(2, 3);
    a.set(0, 1, 2.0);
    a(1, 2) = 3.0;
    return a.times(a.transposed())(1, 1) == 9.0 && RealMatrix::identity(3).times(a.transposed()) == a.transposed();
}());

auto shapes(TestContext& t) -> void {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    t.expect(RealMatrix{} == RealMatrix(0, 0) && RealMatrix{} != RealMatrix(0, 3), "the empty matrix");
    t.with(RealMatrix::from_rows({{1, 2, 3}, {4, 5, 6}}), "two rows", [&](RealMatrix a) {
        t.expect(a.rows() == 2 && a.cols() == 3, "the shape");
        t.expect(std::ranges::equal(a.row(1), std::vector{4.0, 5.0, 6.0}) && a.column(2) == std::vector{3.0, 6.0}, "a row and a column");
        t.expect(std::ranges::equal(a.entries(), std::vector{1.0, 2.0, 3.0, 4.0, 5.0, 6.0}), "row by row");
        a.set(0, 0, infinity);
        t.expect(!a.finite(), "an infinite entry");
    });
    t.expect(RealMatrix::from_rows({}) == Result<RealMatrix>{RealMatrix{}}, "no rows");
    t.expect_error(RealMatrix::from_rows({{1}, {1, 2}}), MathError::domain_error, "rows of unequal length");
    t.expect_error(DenseMatrix::from_rows({{C{1, infinity}}}), MathError::domain_error, "an infinite imaginary part");
    // More entries than kMaxMatrixEntries, also where their number does not fit into 64 bits.
    t.expect(RealMatrix(kMaxMatrixEntries, 2) == RealMatrix{} && DenseMatrix::identity(std::numeric_limits<std::size_t>::max() / 2).rows() == 0, "too large");
}

auto products(TestContext& t) -> void {
    const auto product = [](const auto& a, const auto& b) {
        return a.and_then([&b](const auto& x) { return b.transform([&x](const auto& y) { return x.times(y); }); });
    };
    // [1 2 3; 4 5 6] [1 0; 2 1; 0 -1] = [5 -1; 14 -1]
    t.expect(product(RealMatrix::from_rows({{1, 2, 3}, {4, 5, 6}}), RealMatrix::from_rows({{1, 0}, {2, 1}, {0, -1}})) ==
                 RealMatrix::from_rows({{5, -1}, {14, -1}}),
             "a product by hand");
    // The Pauli matrices: x y = i z.
    const C i{0, 1};
    t.expect(product(DenseMatrix::from_rows({{0, 1}, {1, 0}}), DenseMatrix::from_rows({{0, -i}, {i, 0}})) == DenseMatrix::from_rows({{i, 0}, {0, -i}}),
             "Pauli matrices");
    t.with(DenseMatrix::from_rows({{C{1, 2}, i}, {3, 0}, {0, 4}}), "a complex matrix", [&](const DenseMatrix& a) {
        t.expect(a.transposed()(0, 0) == C{1, 2} && a.adjoint()(0, 0) == C{1, -2} && a.adjoint().rows() == 2, "transpose and adjoint");
        t.expect(a.adjoint().times(a)(1, 1) == C{17, 0}, "the square of the length of a column");
        t.expect(a.times(a) == DenseMatrix{}, "shapes that do not fit");
    });
    const RealMatrix b(2, 2, {1, 2, 3, 4});
    t.expect(b.plus(RealMatrix::identity(2), 10.0) == RealMatrix(2, 2, {11, 2, 3, 14}) && b.scaled(-1.0) == RealMatrix(2, 2, {-1, -2, -3, -4}), "a sum and a multiple");
    t.expect(b.reshaped(4, 1) == RealMatrix(4, 1, {1, 2, 3, 4}) && b.reshaped(3, 1) == RealMatrix{} && RealMatrix(2, 2, {1, 2, 3}) == RealMatrix{} &&
                 RealMatrix(3, 0, {1}) == RealMatrix{} && RealMatrix(3, 0, {}).rows() == 3,
             "entries that do not fill the shape");
    // Column sums 4 and 6; 1 + 4 + 9 + 16 = 30; |3 + 4i| = 5.
    t.expect(b.norm1() == 6.0 && std::abs(b.frobenius() - std::sqrt(30.0)) < 1e-15 && DenseMatrix(1, 1, {C{3, 4}}).norm1() == 5.0, "norms");
    t.expect(std::abs(b.scaled(1e200).frobenius() / 1e200 - std::sqrt(30.0)) < 1e-14 && std::abs(b.scaled(1e-200).frobenius() / 1e-200 - std::sqrt(30.0)) < 1e-14,
             "squares outside the range of a double");
    t.expect(b.minus(b) == RealMatrix(2, 2) && b.minus(RealMatrix(2, 1)) == RealMatrix{}, "a difference");
    t.expect(DenseMatrix::from_real(1, 2, std::array{1.0, 2.0}) == DenseMatrix::from_entries(1, 2, {C{1}, C{2}}), "a complex matrix of real entries");
    t.expect_error(RealMatrix::from_entries(2, 2, {1, 2, 3}), MathError::domain_error, "three entries for four");
    t.expect_error(RealMatrix::from_entries(1, 1, {std::numeric_limits<double>::infinity()}), MathError::domain_error, "infinite");
    t.expect(RealMatrix(2, 0).times(RealMatrix(0, 3)) == RealMatrix(2, 3), "an empty sum is 0");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.dense_matrix").test("shapes", shapes).test("products", products).run();
}
