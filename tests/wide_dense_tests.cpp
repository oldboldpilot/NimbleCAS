// Tests for nimblecas.wide_dense: Hilbert and Pascal matrices, whose inverse and factor are integers.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.testing;
import nimblecas.wide_dense;
import nimblecas.widefloat;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

// The largest binary exponent of an entry of a - b.
auto distance_bits(const WideRows& a, const WideRows& b) -> std::int64_t {
    std::int64_t most = WideReal{}.exponent();
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < a[i].size(); ++j) {
            most = std::max(most, (a.at(i).at(j) - b.at(i).at(j)).exponent());
        }
    }
    return most;
}
auto choose(std::int64_t n, std::int64_t k) -> std::int64_t {
    std::int64_t out = 1;
    for (std::int64_t i = 1; i <= k; ++i) {
        out = out * (n - k + i) / i;
    }
    return out;
}
auto filled(std::int64_t n, const std::function<WideReal(std::int64_t, std::int64_t)>& entry) -> WideRows {
    WideRows out;
    for (std::int64_t i = 0; i < n; ++i) {
        out.push_back(std::ranges::to<WideRow>(std::views::iota(std::int64_t{0}, n) | std::views::transform([&](std::int64_t j) { return entry(i, j); })));
    }
    return out;
}

// 1/(i + j + 1) has the inverse (-1)^(i+j) (i+j+1) C(n+i, n-j-1) C(n+j, n-i-1) C(i+j, i)^2 (M.-D. Choi, Tricks or
// treats with the Hilbert matrix, 1983), and the condition number 3.5e13 for n = 10.
auto hilbert(TestContext& t) -> void {
    constexpr std::int64_t n = 10;
    const WideRows h = filled(n, [](std::int64_t i, std::int64_t j) { return WideReal::ratio(1, i + j + 1); });
    const WideRows inverse = filled(n, [](std::int64_t i, std::int64_t j) {
        const std::int64_t root = choose(i + j, i);
        const WideReal size = WideReal{static_cast<double>((i + j + 1) * choose(n + i, n - j - 1))} * WideReal{static_cast<double>(choose(n + j, n - i - 1) * root * root)};
        return (i + j) % 2 == 0 ? size : -size;
    });
    t.with(wide_solve(h, wide_identity(n)), "the inverse", [&](const WideRows& x) { t.expect(distance_bits(x, inverse) < -400, "integers"); });
    t.expect(distance_bits(wide_product(h, inverse), wide_identity(n)) < -440, "the product");
}
// The symmetric Pascal matrix C(i+j, i) is L L^T with L = C(i, j).
auto pascal(TestContext& t) -> void {
    const WideRows p = filled(12, [](std::int64_t i, std::int64_t j) { return WideReal{static_cast<double>(choose(i + j, i))}; });
    const WideRows l = filled(12, [](std::int64_t i, std::int64_t j) { return WideReal{j <= i ? static_cast<double>(choose(i, j)) : 0.0}; });
    t.with(wide_cholesky(p), "the factor", [&](const WideRows& x) { t.expect(distance_bits(x, l) < -450, "integers"); });
    t.expect(wide_product(l, wide_transpose(l)) == p, "the product is exact");
    t.expect(wide_rounded(l).transform([](const RealMatrix& x) { return x(11, 5); }) == Result<double>{462.0}, "C(11, 5)");
}
auto refusals(TestContext& t) -> void {
    const WideRows two{{1.0, 2.0}, {2.0, 4.0}};
    const WideRows ragged{{1.0, 2.0}, {3.0}};
    t.expect(wide_solve({{0.0, 1.0}, {2.0, 0.0}}, {{3.0}, {4.0}}) == Result<WideRows>{WideRows{{2.0}, {3.0}}}, "a pivot from another row");
    t.expect_error(wide_solve(two, wide_identity(2)), MathError::domain_error, "a singular matrix");
    t.expect_error(wide_solve({{WideReal::ratio(1, 3), WideReal::ratio(1, 7)}, {WideReal::ratio(5, 3), WideReal::ratio(5, 7)}}, wide_identity(2)), MathError::domain_error, "singular up to rounding");
    t.expect_error(wide_solve(ragged, wide_identity(2)), MathError::domain_error, "ragged");
    t.expect_error(wide_solve(wide_identity(2), wide_identity(3)), MathError::domain_error, "shapes");
    t.expect_error(wide_cholesky(two), MathError::domain_error, "not definite");
    t.expect_error(wide_cholesky(wide_zeros(2, 3)), MathError::domain_error, "not square");
    t.expect(wide_product(two, wide_identity(3)).empty() && wide_product(ragged, two).empty() && wide_transpose(ragged).empty(), "no product");
    t.expect_error(wide_rounded(ragged), MathError::domain_error, "no matrix");
    t.expect_error(wide_rounded(WideRow{WideReal{1.0} / WideReal{}}), MathError::domain_error, "an undefined number");
    t.expect_error(wide_rounded(WideRow{WideReal{1.0}.scaled(2000)}), MathError::overflow, "a large number");
    t.expect(wide_solve({}, {}) == Result<WideRows>{WideRows{}} && wide_cholesky({}) == Result<WideRows>{WideRows{}}, "nothing");
    WideRow sum{1.0, 2.0, 3.0};
    wide_accumulate(sum, 2.0, WideRow{1.0, 1.0});
    t.expect(sum == WideRow{3.0, 4.0, 3.0} && wide_dot(sum, WideRow{1.0, -1.0}) == WideReal{-1.0}, "the shorter length");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.wide_dense").test("Hilbert", hilbert).test("Pascal", pascal).test("refusals", refusals).run();
}
