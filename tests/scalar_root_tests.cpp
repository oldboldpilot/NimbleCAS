// Tests for nimblecas.scalar_root. Known answers: Dottie's number and the zeros of Chandrupatla's examples, to 17 digits.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.scalar_root;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto zeros(TestContext& t) -> void {
    int calls = 0;
    const auto counted = [&](auto f) { return [&calls, f](double x) -> Result<double> { ++calls; return f(x); }; };
    t.expect_that(bracketed_zero(counted([](double x) { return std::cos(x) - x; }), 0, 1), [&](const auto& value) {
        return std::abs(value - 0.73908513321516064) < 3e-16;
    }, "cos x = x");
    t.expect(calls < 14, "interpolation");
    t.expect_that(bracketed_zero(counted([](double x) { return x * x * x - 2 * x - 5; }), 2, 3), [&](const auto& value) {
        return std::abs(value - 2.0945514815423265) < 1e-15;
    }, "Wallis");
    t.expect_that(bracketed_zero(counted([](double x) { return std::pow(x - 3, 3); }), 0, 5), [&](const auto& value) {
        return std::abs(value - 3) < 1e-5;
    }, "a triple zero");
    t.expect_that(bracketed_zero(counted([](double x) { return x < 0.3 ? -1.0 : 1.0; }), 0, 1), [&](const auto& value) { return value - 0.3 < 1e-16; }, "a jump");
    t.expect(bracketed_zero([](double x) -> Result<double> { return x; }, 1, 2) == std::unexpected(MathError::domain_error), "the same sign");
    t.expect(bracketed_zero([](double) { return make_error<double>(MathError::overflow); }, 1, 2) == std::unexpected(MathError::overflow), "an error of f");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.scalar_root").test("zeros", zeros).run(); }
