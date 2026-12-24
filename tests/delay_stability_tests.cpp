// Tests for nimblecas.delay_stability. The roots of z + exp(-z) are the values of Lambert's W at -1; these and the
// other roots were computed with mpmath (lambertw, findroot). The double root and the roots on the axis are by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.eigensolve;
import nimblecas.delay_stability;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using Complex = std::complex<double>;

auto matrix(std::initializer_list<std::initializer_list<double>> rows) -> DenseMatrix {
    DenseMatrix m(rows.size(), rows.size());
    for (const auto& [i, row] : std::views::zip(std::views::iota(0UZ), rows)) {
        std::ranges::copy(row, m.row(i).begin());
    }
    return m;
}
auto scalar(double a, double b, double tau) -> LinearDelaySystem { return {.instant = matrix({{a}}), .late = {{tau, matrix({{b}})}}}; }
auto near(const DelayRoot& r, Complex want, double tolerance = 1e-9) -> bool { return std::abs(r.value - want) <= tolerance; }

const LinearDelaySystem kTwo{.instant = matrix({{-1, 2}, {0, -0.5}}), .late = {{1.0, matrix({{0.5, 0}, {-1, 0.3}})}, {0.5, matrix({{0, -0.4}, {0.2, 0.1}})}}};
const LinearDelaySystem kNeutral{.instant = matrix({{-1}}), .late = {{1.0, matrix({{-2}})}}, .late_slopes = {{1.0, matrix({{0.5}})}}};

auto roots(TestContext& t) -> void {
    const auto w = delay_roots(scalar(0, -1, 1), -2.7);
    t.expect(w && w->size() == 6 && near((*w)[0], {-0.318131505204764135, 1.33723570143068941}) && near((*w)[1], {-0.318131505204764135, -1.33723570143068941}) &&
                 near((*w)[2], {-2.06227772959828388, 7.58863117847251262}) && near((*w)[4], {-2.65319197403869729, 13.9492083345332145}),
             "Lambert's W at -1");
    const auto two = delay_roots(kTwo, -2.0);
    t.expect(two && two->size() == 4 && near((*two)[0], {0.021739386264823, 0.75851124271833}) && near((*two)[2], {-1.7086757655691, 5.3125522778961}), "two delays");
    const auto neutral = delay_roots(kNeutral, -0.55);
    t.expect(neutral && neutral->size() >= 4 && near((*neutral)[0], {0.062491712719319, 1.7147796574318}) && near((*neutral)[2], {-0.51844174298011, 6.9303261137728}), "a neutral equation");
    const auto twice = delay_roots(scalar(0, -std::exp(-1.0), 1), -1.5);
    t.expect(twice && twice->size() == 1 && near(twice->front(), -1.0, 1e-7) && twice->front().multiplicity == 2, "a double root");
    const auto equal = delay_roots({.instant = matrix({{-1, 0}, {0, -1}}), .late = {}}, -2.0);
    t.expect(equal && equal->size() == 1 && near(equal->front(), -1.0) && equal->front().multiplicity == 2, "two equal equations without delay");
    // (z - 1e-5)(z + 1e-5) = 0 with a coupling of 1: close to a double root, but two roots.
    t.expect(delay_roots({.instant = matrix({{1e-5, 1}, {0, -1e-5}}), .late = {}}, -1.0).transform([](const auto&) { return 0; }) == std::unexpected(MathError::not_converged), "two roots that nearly coincide");
    const auto nothing = delay_roots({.instant = matrix({{0}}), .late = {}, .late_slopes = {{0.7, matrix({{0.2}})}}}, -0.4);
    t.expect(nothing && nothing->size() == 1 && near(nothing->front(), 0.0), "y' = y'(t - 0.7) / 5");
    t.expect(delay_roots(scalar(0, -1, 1), 1.0).transform([](const auto& r) { return r.size(); }) == 0UZ, "no root");
}

auto stability(TestContext& t) -> void {
    const auto falls = delay_stability(scalar(0, -1, 1));
    t.expect(falls && falls->stable == true && falls->attained && std::abs(falls->abscissa + 0.318131505204764135) < 1e-9 && falls->roots.size() == 2, "y' = -y(t - 1)");
    const auto edge = delay_stability(scalar(0, -std::numbers::pi / 2, 1));
    t.expect(edge && !edge->stable && edge->roots.size() == 2 && near(edge->roots.front(), {0.0, std::numbers::pi / 2}), "roots on the axis");
    const auto grows = delay_stability(kTwo);
    t.expect(grows && grows->stable == false, "two delays, unstable");
    const auto late = delay_stability(kNeutral);
    t.expect(late && late->stable == false && std::abs(late->abscissa - 0.062491712719319) < 1e-9, "a neutral equation");
    const auto neutral = delay_stability({.instant = matrix({{-10}}), .late = {}, .late_slopes = {{1.0, matrix({{0.5}})}}});
    t.expect(neutral && neutral->stable == true && neutral->abscissa < 0.0, "a stable neutral equation");
}

auto refusals(TestContext& t) -> void {
    const auto why = [](const LinearDelaySystem& s) { return delay_roots(s, 0.0).error_or(MathError::undefined_value); };
    t.expect(why(scalar(0, 1, -1)) == MathError::domain_error && why(scalar(std::nan(""), 1, 1)) == MathError::domain_error && why({.instant = DenseMatrix{}, .late = {}}) == MathError::domain_error, "no system");
    t.expect(why({.instant = matrix({{1}}), .late = {{1.0, matrix({{1, 0}, {0, 1}})}}}) == MathError::domain_error, "sizes that do not fit");
    t.expect(why({.instant = matrix({{-1}}), .late = {}, .late_slopes = {{1.0, matrix({{1}})}}}) == MathError::not_implemented, "a neutral equation with infinitely many roots near the axis");
    t.expect(why(scalar(0, 500, 1)) == MathError::not_implemented && why({.instant = DenseMatrix(13, 13), .late = {}}) == MathError::not_implemented, "too large");
    const auto m = delay_characteristic(kNeutral, {0.0, 0.0});
    t.expect_that(m, [&](const auto& value) {
        return value(0, 0) == Complex{3.0} && delay_characteristic(scalar(0, 1, 1), -1000.0).transform([](const auto&) { return 0; }) == std::unexpected(MathError::overflow);
    }, "the matrix");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.delay_stability").test("roots", roots).test("stability", stability).test("refusals", refusals).run(); }
