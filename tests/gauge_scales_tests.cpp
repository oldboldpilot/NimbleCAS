// Tests for nimblecas.gauge_scales. The expansions were confirmed with mpmath: the distance from f, divided by
// the next gauge, stays bounded at small x. The sizes of the balances agree with the roots there.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.complex_expressions;
import nimblecas.gauge_scales;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

auto q(std::int64_t n, std::int64_t d = 1) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }
auto f(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }
auto power(std::int64_t n, std::int64_t d = 1) -> Gauge { return {.rates = {}, .power = q(n, d), .log_power = {}, .loglog_power = {}}; }
auto logs(std::int64_t a, std::int64_t b, std::int64_t c = 0) -> Gauge { return {.rates = {}, .power = q(a), .log_power = q(b), .loglog_power = q(c)}; }
auto rate(std::int64_t c, std::int64_t p = 1) -> Gauge { return {.rates = {{q(p), q(c)}}, .power = {}, .log_power = {}, .loglog_power = {}}; }

using Terms = std::vector<std::pair<std::string, Gauge>>;
auto is(std::string_view text, std::size_t count, const Terms& want) -> bool {
    const auto e = gauge_expansion(f(text), "x", count);
    return e && e->terms.size() == want.size() && std::ranges::all_of(std::views::zip(e->terms, want), [](const auto& pair) {
        const auto& [term, expected] = pair;
        return term.gauge == expected.second && real_form(Expr::sum({term.coefficient, Expr::product({Expr::integer(-1), f(expected.first)})})) == Expr::integer(0);
    });
}

auto order(TestContext& t) -> void {
    // Falling: e^(1/x), x^-1, L^2, L, ln L, 1, 1/L, x L, x, x^2, e^(-1/x), e^(-1/x^2).
    const std::vector<Gauge> scale{rate(1), power(-1), logs(0, 2), logs(0, 1), logs(0, 0, 1), {}, logs(0, -1), logs(1, 1), power(1), power(2), rate(-1), rate(-1, 2)};
    t.expect(is_asymptotic_sequence(scale), "one after another");
    t.expect(!is_asymptotic_sequence(std::vector<Gauge>{power(1), power(1)}), "the same twice");
    t.expect(compare_gauges(gauge_product(rate(-1), power(-100)), power(100)) < 0, "e^(-1/x) x^-100 below x^100");
    t.expect(gauge_product(rate(-1), rate(1)) == Gauge{} && gauge_power(logs(2, 4), q(1, 2)) == logs(1, 2), "a group");
    t.expect_that(eval_complex(f("exp(-1/x)*x^2*ln(1/x)"), {{"x", 0.5}}), [&](const auto& value) {
        return gauge_expression(gauge_product(rate(-1), logs(2, 1)), "x").and_then([](const Expr& e) { return eval_complex(e, {{"x", 0.5}}); }).value_or(0.0).real() == value.real();
    }, "as an expression");
}

auto expansions(TestContext& t) -> void {
    t.expect(is("sin(x)/x", 3, {{"1", {}}, {"-1/6", power(2)}, {"1/120", power(4)}}), "sin x / x");
    t.expect(is("x^x", 3, {{"1", {}}, {"-1", logs(1, 1)}, {"1/2", logs(2, 2)}}), "x^x");
    t.expect(is("(1 + x)^(1/x)", 3, {{"exp(1)", {}}, {"-exp(1)/2", power(1)}, {"11*exp(1)/24", power(2)}}), "(1 + x)^(1/x)");
    t.expect(is("tanh(1/x)", 3, {{"1", {}}, {"-2", rate(-2)}, {"2", rate(-4)}}), "tanh(1/x), beyond all powers");
    t.expect(is("1/ln(1/x + 1)", 2, {{"1", logs(0, -1)}, {"-1", logs(1, -2)}}), "1/ln(1 + 1/x)");
    t.expect(is("atan(1/x)", 3, {{"pi/2", {}}, {"-1", power(1)}, {"1/3", power(3)}}), "atan(1/x)");
    t.expect(is("sqrt(x + x^2)", 2, {{"1", power(1, 2)}, {"1/2", power(3, 2)}}), "a root");
    t.expect(is("ln(ln(1/x) + 1)", 2, {{"1", logs(0, 0, 1)}, {"1", logs(0, -1)}}), "ln ln");
    t.expect(is("exp(1/x + 1 + x)", 2, {{"exp(1)", rate(1)}, {"exp(1)", gauge_product(rate(1), power(1))}}), "exp of large, constant and small");
    t.expect(is("1/(1 - x) - 1 - x - x^2", 1, {{"1", power(3)}}), "terms that cancel");
    t.expect(is("exp(x)*exp(-x) + x^9", 2, {{"1", {}}, {"1", power(9)}}), "terms below the error of a product are left out");
    // The five large terms are the exponent: fewer of them say nothing about the size.
    Gauge large;
    for (std::int64_t p = 5; p > 0; --p) {
        large.rates.push_back({q(p), q(1)});
    }
    t.expect(is("exp(1/(x^5*(1 - x)))", 1, {{"exp(1)", large}}), "an exponent with many large terms");
    const auto cosine = gauge_expansion(f("cos(x)"), "x", 3);
    t.expect(cosine && cosine->terms.size() == 3 && cosine->remainder && compare_gauges(*cosine->remainder, power(6)) >= 0, "the rest of cos x is not below x^6");
    const auto zero = gauge_expansion(f("(x + 1)^2 - x^2 - 2*x - 1"), "x", 3);
    t.expect(zero && zero->terms.empty() && !zero->remainder, "0");
    const auto exact = gauge_expansion(f("2*x + 3/x"), "x", 5);
    t.expect(exact && exact->terms.size() == 2 && !exact->remainder, "a finite sum");
    const auto error = [](std::string_view text) { return gauge_expansion(f(text), "x", 2).error_or(MathError::undefined_value); };
    t.expect(error("sin(1/x)") == MathError::not_implemented && error("exp(ln(x)^2)") == MathError::not_implemented && error("ln(-x)") == MathError::domain_error && error("sqrt(-x)") == MathError::domain_error &&
                 error("x + y") == MathError::domain_error && error("1/(x - x)") == MathError::domain_error, "refused");
}

auto comparison(TestContext& t) -> void {
    const auto of = [](std::string_view a, std::string_view b) { return compare_orders(f(a), f(b), "x").transform([](const OrderComparison& c) { return c.relation; }); };
    t.expect(of("exp(-1/x)", "x^50") == OrderRelation::smaller && of("ln(x)^9", "x^(-1/9)") == OrderRelation::smaller && of("1/x", "ln(x)") == OrderRelation::larger, "orders");
    const auto same = compare_orders(f("1 - cos(x)"), f("x^2"), "x");
    t.expect(same && same->relation == OrderRelation::same && same->ratio == *Expr::rational(1, 2), "1 - cos x = x^2/2 + ...");
    t.expect(compare_orders(f("0"), f("x"), "x").error_or(MathError::overflow) == MathError::domain_error, "0");
    const auto c = scale_coefficients(f("exp(x)"), "x", std::vector<Gauge>{{}, power(1), power(2)});
    t.expect(c == std::vector<Expr>{Expr::integer(1), Expr::integer(1), *Expr::rational(1, 2)}, "exp in powers");
    t.expect(scale_coefficients(f("x*ln(x)"), "x", std::vector<Gauge>{{}, power(1), power(2)}).error_or(MathError::overflow) == MathError::domain_error, "a function that is missing");
}

auto balances(TestContext& t) -> void {
    const auto one = dominant_balances(f("x*y^3 - y + 1"), "y", "x");
    t.expect(one && one->size() == 2 && (*one)[0].size == power(-1, 2) && (*one)[0].powers == std::vector<std::size_t>{1, 3} && (*one)[1].size == Gauge{} &&
                 (*one)[1].powers == std::vector<std::size_t>{0, 1} && (*one)[1].coefficients == std::vector<Expr>{Expr::integer(1), Expr::integer(-1)}, "x y^3 - y + 1 = 0");
    const auto two = dominant_balances(f("y^2 - (2 + x)*y + 1"), "y", "x");
    t.expect(two && two->size() == 1 && two->front().powers == std::vector<std::size_t>{0, 1, 2}, "three terms at once");
    const auto far = dominant_balances(f("exp(-1/x)*y^2 + y + ln(x)"), "y", "x");
    t.expect(far && far->size() == 2 && far->front().size == rate(1) && far->back().size == logs(0, 1), "sizes that are no powers");
    t.expect(!dominant_balances(f("x*y^2"), "y", "x"), "one term");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.gauge_scales").test("order", order).test("expansions", expansions).test("comparison", comparison).test("balances", balances).run(); }
