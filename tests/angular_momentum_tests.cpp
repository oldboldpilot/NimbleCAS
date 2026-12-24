// Tests for nimblecas.angular_momentum. Reference values: sympy.physics.wigner and
// sympy.physics.quantum.spin, and the tables of Varshalovich et al. for the small ones.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.ratpoly.rational;
import nimblecas.angular_momentum;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto ratio(std::int64_t n, std::int64_t d) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }

// n / 2.
auto h(std::int64_t n) -> Rational { return Rational::make(n, 2).value_or(Rational::from_int(-987654321)); }
auto i(std::int64_t n) -> Rational { return Rational::from_int(n); }
auto text(const Result<SignedRoot>& r) -> std::string {
    return r ? r->to_string() : std::string{to_string_view(r.error())};
}
auto is(TestContext& t, const Result<SignedRoot>& r, std::string_view want) -> void {
    t.expect(text(r) == want, std::format("{}, not {}", text(r), want));
}
auto near(TestContext& t, const Result<double>& r, double want) -> void {
    t.expect(r && std::abs(*r - want) < 1e-14, std::format("{}, not {}", r.value_or(std::nan("")), want));
}

auto coupling(TestContext& t) -> void {
    is(t, wigner_3j(h(5), i(2), h(3), h(1), i(-1), h(1)), "-sqrt(5/84)");
    is(t, wigner_3j(i(10), i(12), i(8), i(3), i(-5), i(2)), "sqrt(51768025/14157211068)");
    is(t, clebsch_gordan(h(3), h(1), i(1), i(0), h(5), h(1)), "sqrt(3/5)");
    is(t, clebsch_gordan(h(1), h(1), h(1), h(-1), i(0), i(0)), "sqrt(1/2)");
    is(t, clebsch_gordan(h(1), h(-1), h(1), h(1), i(0), i(0)), "-sqrt(1/2)");
    is(t, wigner_3j(i(1), i(1), i(3), i(0), i(0), i(0)), "0");
    is(t, wigner_3j(i(1), i(1), i(1), i(0), i(0), i(0)), "0");
    near(t, gaunt(i(2), i(3), i(1), i(1), i(-2), i(1)), 0.261169028265408992);
}
auto recoupling(TestContext& t) -> void {
    is(t, wigner_6j(h(3), i(2), h(5), i(1), h(3), i(1)), "sqrt(7/200)");
    is(t, wigner_6j(i(8), i(7), i(6), i(5), i(6), i(7)), "sqrt(10569001/16369549560)");
    is(t, racah_w(h(1), h(1), h(1), h(1), i(1), i(1)), "sqrt(1/36)");
    is(t, wigner_9j({i(1), h(1), h(3), i(2), i(1), i(2), i(1), h(3), h(3)}), "sqrt(3/1600)");
    is(t, wigner_9j({i(3), i(2), i(4), i(2), i(3), i(4), i(3), i(3), i(2)}), "sqrt(3179/233377200)");
}
auto rotations(TestContext& t) -> void {
    near(t, wigner_small_d(i(3), i(2), i(-1), 0.7), -0.197285461796171221);
    near(t, wigner_small_d(h(5), h(3), h(-1), 2.3), -0.561039896722793746);
    near(t, wigner_small_d(h(1), h(1), h(-1), 1.0), -std::sin(0.5));
    t.expect_that(wigner_small_d(i(200), i(0), i(0), std::numbers::pi), [&](const auto& value) { return std::abs(value - 1.0) < 1e-11; }, "half a turn at the limit");
    t.with(wigner_big_d(h(1), h(1), h(1), 0.4, 0.0, 0.6), "wigner_big_d gives a value", [&](const auto& d) {
        t.expect(std::abs(d - std::polar(1.0, -0.5)) < 1e-15, "a rotation about z");
    });
}
auto small_functions(TestContext& t) -> void {
    is(t, ladder_coefficient(h(3), h(1), true), "sqrt(3)");
    is(t, ladder_coefficient(h(3), h(3), true), "0");
    is(t, ladder_coefficient(i(2), i(2), false), "sqrt(4)");
    t.expect(coupled_momenta(i(1), h(3)) == std::vector{h(1), h(3), h(5)}, "1 with 3/2");
    // The levels 2P1/2 and 2P3/2, with g_s = 2: 2/3 and 4/3.
    t.expect_that(zip_results(lande_factor(i(1), h(1), h(1), i(1), i(2)), Rational::make(2, 3)), [&](const auto& made) {
        const auto& [first, second] = made;
        return first == second;
    }, "P1/2");
    t.expect_that(zip_results(lande_factor(i(1), h(1), h(3), i(1), i(2)), Rational::make(4, 3)), [&](const auto& made) {
        const auto& [first, second] = made;
        return first == second;
    }, "P3/2");
}
auto refusals(TestContext& t) -> void {
    const auto third = ratio(1, 3);
    is(t, wigner_3j(third, i(1), i(1), i(0), i(0), i(0)), "domain error");
    t.expect(wigner_3j(i(-1), i(1), i(1), i(0), i(0), i(0)) == std::unexpected(MathError::domain_error), "j < 0");
    t.expect(wigner_3j(i(1), i(1), i(1), i(2), i(-1), i(-1)) == std::unexpected(MathError::domain_error), "m > j");
    t.expect(wigner_3j(i(1), i(1), i(1), h(1), h(-1), i(0)) == std::unexpected(MathError::domain_error), "j - m is 1/2");
    t.expect(wigner_3j(i(201), i(1), i(200), i(0), i(0), i(0)) == std::unexpected(MathError::overflow), "the limit");
    t.expect(wigner_9j({i(1)}) == std::unexpected(MathError::domain_error), "one entry");
    t.expect(!wigner_small_d(i(1), i(0), i(0), std::numeric_limits<double>::infinity()), "angle");
    t.expect(!gaunt(h(1), h(1), i(0), h(1), h(-1), i(0)), "l = 1/2");
    t.expect(!lande_factor(i(1), i(1), i(0), i(1), i(2)), "j = 0");
    t.expect(!lande_factor(i(1), i(1), i(5), i(1), i(2)), "no coupling");
    t.expect(!coupled_momenta(i(60'000), i(60'000)), "too many");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.angular_momentum")
        .test("coupling", coupling)
        .test("recoupling", recoupling)
        .test("rotations", rotations)
        .test("small_functions", small_functions)
        .test("refusals", refusals)
        .run();
}
