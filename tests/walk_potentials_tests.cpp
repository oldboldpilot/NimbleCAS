// Tests for nimblecas.walk_potentials. References: the chain of two states by its powers; Spitzer, Principles of Random Walk (2nd ed.), section 15, for the table of the plane; the constant
// of Polya by mpmath from Watson's integral.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigrational;
import nimblecas.matrix;
import nimblecas.ratpoly.rational;
import nimblecas.testing;
import nimblecas.walk_potentials;

using namespace nimblecas;
using namespace nimblecas::green;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto part(std::int64_t a, std::int64_t b) -> Rational { return Rational::make(a, b).value_or(Rational{}); }
auto over(std::int64_t a, std::int64_t b = 1) -> BigRational { return BigRational::from_int(a).divide(BigRational::from_int(b)).value_or(BigRational{}); }
auto matrix(std::vector<std::vector<Rational>> rows) -> Matrix { return Matrix::from_rows(std::move(rows)).value_or(Matrix{}); }
auto same(const Result<Matrix>& a, const Matrix& b) -> bool { return a.transform([&](const Matrix& m) { return m.is_equal(b); }) == true; }

auto chains(TestContext& t) -> void {
    // With the rates a = 1/2 and b = 1/4: P^n - W = (1 - a - b)^n (a, -a; -b, b) / (a + b), whose sum is (a, -a; -b, b) / (a + b)^2.
    const Matrix p = matrix({{part(1, 2), part(1, 2)}, {part(1, 4), part(3, 4)}});
    t.expect(same(deviation_matrix(p), matrix({{part(8, 9), part(-8, 9)}, {part(-4, 9), part(4, 9)}})) && kemeny_constant(p) == part(4, 3), "two states");
    // Two states that change places, with period 2: in the sense of Cesaro (1, -1; -1, 1) / 4.
    const Matrix swap = matrix({{part(0, 1), part(1, 1)}, {part(1, 1), part(0, 1)}});
    t.expect(same(deviation_matrix(swap), matrix({{part(1, 4), part(-1, 4)}, {part(-1, 4), part(1, 4)}})) && kemeny_constant(swap) == part(1, 2), "a period");
    t.expect(!deviation_matrix(matrix({{part(1, 1), part(0, 1)}, {part(0, 1), part(1, 1)}})) && !deviation_matrix(matrix({{part(1, 2), part(1, 3)}, {part(1, 4), part(3, 4)}})), "refused");
}

auto plane(TestContext& t) -> void {
    const auto is = [](std::int64_t x, std::int64_t y, BigRational a, BigRational b) { return square_walk_potential(x, y) == PlanePotential{std::move(a), std::move(b)}; };
    t.expect(is(0, 0, over(0), over(0)) && is(1, 0, over(1), over(0)) && is(1, 1, over(0), over(4)) && is(2, 0, over(4), over(-8)) && is(2, 1, over(-1), over(8)) && is(2, 2, over(0), over(16, 3)), "the table of Spitzer");
    t.expect(is(-1, 2, over(-1), over(8)) && is(0, -2, over(4), over(-8)) && is(3, 0, over(17), over(-48)), "other signs, and one step more");
    // Far away it is 2 / pi log|x| + (2 gamma + log 8) / pi, although both parts have more than 200 digits.
    const auto far = [](double r) { return 2 / std::numbers::pi * std::log(r) + (2 * std::numbers::egamma + std::log(8.0)) / std::numbers::pi; };
    t.expect(square_walk_potential(300, 0).and_then([](const PlanePotential& a) { return a.to_double(); }).transform([&](double v) { return std::abs(v - far(300)) < 2e-6; }) == true, "far on the axis");
    t.expect(square_walk_potential(180, 240).and_then([](const PlanePotential& a) { return a.to_double(); }).transform([&](double v) { return std::abs(v - far(300)) < 2e-6; }) == true, "far off the axis");
    t.expect(square_walk_potential(301, 0) == std::unexpected(MathError::not_implemented) && square_walk_potential(0, std::numeric_limits<std::int64_t>::min()) == std::unexpected(MathError::not_implemented), "too far");
}

auto space(TestContext& t) -> void {
    t.expect(cubic_return_probability().transform([](double p) { return std::abs(p - 0.340537329550999) < 1e-14; }) == true, "Polya");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.walk_potentials").test("chains", chains).test("plane", plane).test("space", space).run(); }
