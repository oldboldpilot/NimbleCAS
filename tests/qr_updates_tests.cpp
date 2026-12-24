// Tests for nimblecas.qr_updates: after each change Q R is the changed matrix, checked element by element.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.qr_updates;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Vector = std::vector<double>;

// The largest of |Q R - a|, |Q'Q - 1| and what R has under its diagonal.
auto fault(const UpdatedQr& f, const RealMatrix& a) -> double {
    const RealMatrix q = f.q();
    double worst = q.rows() == a.rows() && f.r().rows() == a.cols() && f.r().cols() == a.cols() ? 0.0 : 1e9;
    const auto look = [&](const RealMatrix& m) {
        for (const double v : m.entries()) {
            worst = std::max(worst, std::abs(v));
        }
    };
    look(q.times(f.r()).plus(a, -1.0));
    look(q.transposed().times(q).plus(RealMatrix::identity(a.cols()), -1.0));
    for (std::size_t i = 0; i < f.r().rows(); ++i) {
        for (std::size_t j = 0; j < i; ++j) {
            worst = std::max(worst, std::abs(f.r().at(i, j)));
        }
    }
    return worst;
}

auto every_change(TestContext& t) -> void {
    const RealMatrix a(4, 2, {1, 2, 3, 4, 5, 6, 7, 9});
    t.with(UpdatedQr::factorize(a), "4 by 2", [&](UpdatedQr f) {
        t.expect(fault(f, a) < 1e-14, "the factors");
        t.expect(f.insert_row(1, Vector{-1, 5}).has_value() && fault(f, RealMatrix(5, 2, {1, 2, -1, 5, 3, 4, 5, 6, 7, 9})) < 1e-14, "a row more");
        t.expect(f.insert_column(1, Vector{0, 1, 0, 2, -3}).has_value() && fault(f, RealMatrix(5, 3, {1, 0, 2, -1, 1, 5, 3, 0, 4, 5, 2, 6, 7, -3, 9})) < 1e-14, "a column more");
        t.expect(f.remove_row(0).has_value() && fault(f, RealMatrix(4, 3, {-1, 1, 5, 3, 0, 4, 5, 2, 6, 7, -3, 9})) < 1e-14, "the first row less");
        t.expect(f.remove_column(0).has_value() && fault(f, RealMatrix(4, 2, {1, 5, 0, 4, 2, 6, -3, 9})) < 1e-14, "the first column less");
        t.expect(f.add_product(Vector{1, 0, -1, 2}, Vector{3, 1}).has_value() && fault(f, RealMatrix(4, 2, {4, 6, 0, 4, -1, 5, 3, 11})) < 1e-14, "a product more");
        t.expect(f.remove_row(3).has_value() && f.remove_row(0).has_value() && fault(f, RealMatrix(2, 2, {0, 4, -1, 5})) < 1e-14, "square");
        // 4 y = 8 and -x + 5 y = 7.
        t.expect_that(f.solve(Vector{8, 7}), [](const Vector& x) { return std::abs(x.at(0) - 3) < 1e-13 && std::abs(x.at(1) - 2) < 1e-13; }, "a square system");
        t.expect_error(f.remove_row(0), MathError::domain_error, "fewer rows than columns");
        t.expect_error(f.insert_column(0, Vector{1, 1}), MathError::domain_error, "more columns than rows");
        t.expect(fault(f, RealMatrix(2, 2, {0, 4, -1, 5})) < 1e-14, "a refused change leaves the factors");
    });
}

auto dependent(TestContext& t) -> void {
    // A column twice, a row that alone carries a column, and a product that takes a column away.
    t.with(UpdatedQr::factorize(RealMatrix(3, 1, {1, 0, 1})), "one column", [&](UpdatedQr f) {
        t.expect(f.insert_column(1, Vector{1, 0, 1}).has_value() && fault(f, RealMatrix(3, 2, {1, 1, 0, 0, 1, 1})) < 1e-14, "the same column again");
        t.expect_error(f.solve(Vector{1, 2, 3}), MathError::domain_error, "x is not determined");
        t.expect(f.add_product(Vector{0, 1, 0}, Vector{0, 1}).has_value() && fault(f, RealMatrix(3, 2, {1, 1, 0, 1, 1, 1})) < 1e-14, "independent again");
        t.expect(f.remove_row(1).has_value() && fault(f, RealMatrix(2, 2, {1, 1, 1, 1})) < 1e-14, "the row that made them so less");
    });
    t.with(UpdatedQr::factorize(RealMatrix(3, 2)), "zeros", [&](UpdatedQr f) {
        t.expect(fault(f, RealMatrix(3, 2)) < 1e-14 && f.add_product(Vector{1, 2, 3}, Vector{4, 5}).has_value() && fault(f, RealMatrix(3, 2, {4, 5, 8, 10, 12, 15})) < 1e-14, "zeros and a product");
    });
}

auto window(TestContext& t) -> void {
    // A line through the last 20 of 2000 points of y = 2 - 3 x: the oldest row goes, a new one comes.
    RealMatrix a(20, 2);
    Vector b;
    const auto x_at = [](std::size_t i) { return std::sin(static_cast<double>(i)); };
    for (std::size_t i = 0; i < a.rows(); ++i) {
        a(i, 0) = 1.0;
        a(i, 1) = x_at(i);
        b.push_back(2.0 - 3.0 * x_at(i));
    }
    t.with(UpdatedQr::factorize(a), "the first window", [&](UpdatedQr f) {
        bool taken = true;
        for (std::size_t i = 20; i < 2000; ++i) {
            const double x = x_at(i);
            taken = taken && f.insert_row(20, Vector{1.0, x}).has_value() && f.remove_row(0).has_value();
            b.erase(b.begin());
            b.push_back(2.0 - 3.0 * x);
        }
        t.expect(taken, "every change");
        t.expect_that(f.solve(b), [](const Vector& x) { return std::abs(x.at(0) - 2.0) < 1e-11 && std::abs(x.at(1) + 3.0) < 1e-11; }, "the line after 3960 changes");
    });
}

auto refusals(TestContext& t) -> void {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    t.expect_error(UpdatedQr::factorize(RealMatrix(1, 2)), MathError::domain_error, "more columns than rows");
    t.expect_error(UpdatedQr::factorize(RealMatrix()), MathError::domain_error, "empty");
    t.expect_error(UpdatedQr::factorize(RealMatrix(1, 1, {nan})), MathError::domain_error, "not a number");
    t.with(UpdatedQr::factorize(RealMatrix(2, 1, {1e308, 1e308})), "large", [&](UpdatedQr f) {
        t.expect_error(f.insert_row(3, Vector{1}), MathError::domain_error, "no such place");
        t.expect_error(f.insert_row(0, Vector{1, 2}), MathError::domain_error, "too long a row");
        t.expect_error(f.remove_column(0), MathError::domain_error, "the only column");
        t.expect_error(f.solve(Vector{nan, 1}), MathError::domain_error, "a right side that is no number");
        t.expect_error(f.insert_row(0, Vector{1.6e308}), MathError::overflow, "a column longer than the largest number");
    });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.qr_updates")
        .test("every change of a small matrix", every_change)
        .test("dependent columns", dependent)
        .test("a window that moves over data", window)
        .test("what is refused", refusals)
        .run();
}
