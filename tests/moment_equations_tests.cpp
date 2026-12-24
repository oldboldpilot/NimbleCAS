// Tests for nimblecas.moment_equations. The equations are derived by hand from the generator; the
// relations of moments and cumulants are the classical ones (Kendall and Stuart, volume 1, section 3.14).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.stochastic_calculus;
import nimblecas.moment_equations;
import nimblecas.expr_operators;
import nimblecas.expr_points;
import nimblecas.testing;

using namespace nimblecas;
using testing::expect_values;
using testing::TestContext;
using testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto ratio(std::int64_t n, std::int64_t d) -> Rational { return Rational::make(n, d).value_or(Rational::from_int(-987654321)); }

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

auto exact(TestContext& t) -> void {
    // The square root process: the noise is not a polynomial, its square is.
    const Sde root{.variables = {"x"}, .drift = {e("k*(q - x)")}, .noise = {{e("s*x^(1/2)")}}};
    t.with(moment_equations(root, 2), "moment_equations gives a value", [&](const auto& m) {
        t.expect(m.closed && m.names == std::vector<std::string>{"m_1", "m_2"}, "two moments, exact");
        expect_values(t, m.derivatives.front(), "k*(q - m_1)", "mean");
        expect_values(t, m.derivatives.back(), "2*k*q*m_1 - 2*k*m_2 + s^2*m_1", "second moment");
    });
    // Heston, as pairs of log price and variance.
    const Sde heston{.variables = {"x", "v"}, .drift = {e("-v/2"), e("k*(q - v)")},
                     .noise = {{e("v^(1/2)"), e("0")}, {e("0"), e("s*v^(1/2)")}},
                     .correlation = {{e("1"), e("r")}, {e("r"), e("1")}}};
    t.with(moment_equations(heston, 2), "moment_equations gives a value", [&](const auto& h) {
        const auto at = [&](std::string_view name) {
            return *std::next(h.derivatives.begin(), std::ranges::distance(h.names.begin(), std::ranges::find(h.names, name)));
        };
        t.expect(h.closed && h.names.size() == 5, "five moments");
        expect_values(t, at("m_2_0"), "-m_1_1 + m_0_1", "x^2");
        expect_values(t, at("m_1_1"), "-m_0_2/2 + k*q*m_1_0 - k*m_1_1 + r*s*m_0_1", "x v");
        t.with(linear_moments(h), "linear_moments gives a value", [&](const auto& linear) {
            expect_values(t, linear.constant.at(1), "k*q", "the constant of the equation of v");
        });
    });
    // A jump of size c X at the rate l: E dX^2 = l (2c + c^2) X^2.
    const Sde jump{.variables = {"x"}, .drift = {e("0")}, .noise = {{e("0")}}, .jumps = {{.size = {e("c*x")}, .intensity = e("l")}}};
    t.with(moment_equations(jump, 2), "moment_equations gives a value", [&](const auto& value) {
        expect_values(t, value.derivatives.back(), "l*(2*c + c^2)*m_2", "a jump");
    });
    // Stratonovich: dX = s X o dW has the mean x0 exp(s^2 t / 2).
    const Sde strat{.variables = {"x"}, .drift = {e("0")}, .noise = {{e("s*x")}}, .alpha = ratio(1, 2)};
    t.with(moment_equations(strat, 1), "moment_equations gives a value", [&](const auto& value) {
        expect_values(t, value.derivatives.front(), "s^2*m_1/2", "Stratonovich");
    });
}
auto closures(TestContext& t) -> void {
    const Sde cubic{.variables = {"x"}, .drift = {e("-x^3")}, .noise = {{e("s")}}};
    t.expect(!moment_equations(cubic, 2) && moment_equations(cubic, 2) == std::unexpected(MathError::undefined_value), "not closed");
    t.with(moment_equations(cubic, 2, MomentClosure::zero_cumulants), "moment_equations gives a value", [&](const auto& g) {
        t.expect(!g.closed && !linear_moments(g), "an approximation, and not linear");
        expect_values(t, g.derivatives.front(), "-(3*m_1*m_2 - 2*m_1^3)", "E x^3 of a normal law");
        expect_values(t, g.derivatives.back(), "-2*(3*m_2^2 - 2*m_1^4) + s^2", "E x^4 of a normal law");
    });
    t.with(moment_equations(cubic, 2, MomentClosure::lognormal), "moment_equations gives a value", [&](const auto& l) {
        expect_values(t, l.derivatives.front(), "-m_2^3/m_1^3", "E x^3 of a lognormal law");
    });
    t.with(moment_equations(cubic, 2, MomentClosure::zero_moments), "moment_equations gives a value", [&](const auto& z) {
        expect_values(t, z.derivatives.back(), "s^2", "nothing left");
    });
    t.with(moment_equations(cubic, 1, MomentClosure::zero_cumulants), "moment_equations gives a value", [&](const auto& value) {
        expect_values(t, value.derivatives.front(), "-m_1^3", "mean field");
    });
    // Two variables, with the theorem of Isserlis at mean 0: E x^2 y^2 = E x^2 E y^2 + 2 (E x y)^2.
    const Sde pair{.variables = {"x", "y"}, .drift = {e("x*y^2"), e("0")}, .noise = {{e("0")}, {e("1")}}};
    t.with(moment_equations(pair, 2, MomentClosure::zero_cumulants), "moment_equations gives a value", [&](const auto& value) {
        auto rate = value.derivatives.at(2);
        for (const auto name : {"m_1_0", "m_0_1"}) {
            rate = substitute(rate, e(name), e("0"));
        }
        expect_values(t, rate, "2*(m_2_0*m_0_2 + 2*m_1_1^2)", "Isserlis");
    });
}
auto cumulants(TestContext& t) -> void {
    expect_values(t, cumulant_from_moments({3}), "m_3 - 3*m_1*m_2 + 2*m_1^3", "third cumulant");
    expect_values(t, cumulant_from_moments({4}), "m_4 - 4*m_3*m_1 - 3*m_2^2 + 12*m_2*m_1^2 - 6*m_1^4", "fourth cumulant");
    expect_values(t, cumulant_from_moments({1, 1}), "m_1_1 - m_1_0*m_0_1", "covariance");
    expect_values(t, moment_from_cumulants({4}), "k_4 + 4*k_3*k_1 + 3*k_2^2 + 6*k_2*k_1^2 + k_1^4", "fourth moment");
}
auto refusals(TestContext& t) -> void {
    const Sde sine{.variables = {"x"}, .drift = {e("sin(x)")}, .noise = {{e("1")}}};
    t.expect(moment_equations(sine, 2) == std::unexpected(MathError::domain_error), "not a polynomial");
    const Sde walk{.variables = {"x"}, .drift = {e("0")}, .noise = {{e("1")}}};
    t.expect(!moment_equations(walk, 0) && !moment_equations(walk, 13) && !moment_equations(walk, 3, MomentClosure::lognormal), "orders");
    t.expect(!cumulant_from_moments({0}) && !cumulant_from_moments({7, 7}) && !linear_moments({}), "indices");
    t.expect(!cumulant_from_moments({std::numeric_limits<std::size_t>::max(), 2}), "a total order that wraps round");
    t.expect(cumulant_from_moments(MomentIndex(7, 1)) == std::unexpected(MathError::not_implemented), "seven variables: 877 terms");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.moment_equations")
        .test("exact", exact)
        .test("closures", closures)
        .test("cumulants", cumulants)
        .test("refusals", refusals)
        .run();
}
