// Tests for nimblecas.square_roots: identities that are checked by squaring by hand.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.evalnum;
import nimblecas.square_roots;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

// The fallback is no right answer, so a check that meets it fails.
auto expression_of(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

auto form(std::string_view text) -> Result<Expr> { return parse(text).and_then(square_root_form); }
auto equal(std::string_view a, std::string_view b) -> bool {
    const auto u = form(a);
    const auto v = form(b);
    return u && v && *u == *v;
}

auto rational_roots(TestContext& t) -> void {
    t.expect(equal("8^(1/2)", "2*2^(1/2)") && equal("(1/2)^(1/2)", "2^(1/2)/2") && equal("2^(1/2)*3^(1/2)", "6^(1/2)"), "one form");
    t.expect_that(form("5*30^(1/2)").and_then([&](const auto& value) { return eval_double(value, "x", 0.0); }), [&](const auto& got) {
        return std::abs(got - 5 * std::sqrt(30.0)) < 1e-13;
    }, "a value");
    t.expect(form("49^(1/2)") == Expr::integer(7) && form("(4/9)^(3/2)") == Expr::rational(8, 27), "squares");
    t.expect(equal("1/(1 + 2^(1/2))", "2^(1/2) - 1") && equal("1/(2^(1/2) + 3^(1/2) + 5^(1/2))", "2^(1/2)/4 + 3^(1/2)/6 - 30^(1/2)/12"), "denominators");
    t.expect(form("2^(1/2) + 3^(1/2) - (5 + 2*6^(1/2))^(1/2)") == Expr::integer(0), "0");
    t.expect(form("(-2)^(1/2)") == std::unexpected(MathError::domain_error), "a negative radicand");
    t.expect(form("1/(2^(1/2)*3^(1/2) - 6^(1/2))") == std::unexpected(MathError::division_by_zero), "1/0");
    t.expect(form("1000003^(1/2)*1000003^(1/2)") == Expr::integer(1000003), "a large prime squared");
    // 665857 - 470832 sqrt 2 = 7.5e-7, whose sign needs exact arithmetic for longer convergents.
    t.expect(form("(665857 - 470832*2^(1/2))^(1/2)*(665857 + 470832*2^(1/2))^(1/2)") == Expr::integer(1), "a small number under a root");
}

auto nested(TestContext& t) -> void {
    t.expect(equal("(3 + 2*2^(1/2))^(1/2)", "1 + 2^(1/2)") && equal("(3 - 2*2^(1/2))^(1/2)", "2^(1/2) - 1"), "3 +- 2 sqrt 2");
    t.expect(equal("(2 + 3^(1/2))^(1/2)", "(6^(1/2) + 2^(1/2))/2"), "2 + sqrt 3");
    t.expect(form("(2 + 2^(1/2))^(1/2)*(2 - 2^(1/2))^(1/2) - 2^(1/2)") == Expr::integer(0), "conjugate roots");
    t.expect(form("(5 + 5^(1/2))^(1/2)*(5 - 5^(1/2))^(1/2) - 2*5^(1/2)") == Expr::integer(0), "the regular pentagon");
    t.expect(form("(2*2^(1/2) - 2)^(1/2)*(2*2^(1/2) + 2)^(1/2)") == Expr::integer(2), "a rational product");
    // cos(pi/16) by halving, twice squared.
    t.expect(form("(2*((2 + (2 + 2^(1/2))^(1/2))^(1/2)/2)^2 - 1) - (2 + 2^(1/2))^(1/2)/2") == Expr::integer(0), "halved angles");
    t.expect(form("((1 + (1 + 2^(1/2))^(1/2))^2)^(1/2) - (1 + 2^(1/2))^(1/2)") == Expr::integer(1), "the root of a square of nested roots");
    t.expect(form("((1 - (1 + 2^(1/2))^(1/2))^2)^(1/2) - (1 + 2^(1/2))^(1/2)") == Expr::integer(-1), "the positive root");
    t.expect(form("(1 - (1 + 2^(1/2))^(1/2))^(1/2)") == std::unexpected(MathError::domain_error), "a negative number with a nested root");
    t.expect(form("(2 + 2^(1/2))^(1/2)*(3 + 2^(1/2))^(1/2) - (8 + 5*2^(1/2))^(1/2)") == Expr::integer(0), "a product of two nested roots");
    const auto r = form("1/(1 + (2 + 2^(1/2))^(1/2))");
    t.expect_that(r, [&](const auto& got) { return std::abs(eval_double(got, "x", 0.0).value_or(std::nan("")) - 1 / (1 + std::sqrt(2 + std::sqrt(2.0)))) < 1e-14; }, "a nested denominator");
}

auto other_parts(TestContext& t) -> void {
    t.expect(equal("8^(1/2)*pi - 2*2^(1/2)*pi", "0") && equal("exp(8^(1/2)*x)", "exp(2*2^(1/2)*x)"), "inside other expressions");
    t.expect(equal("pi/(1 + 2^(1/2)) + pi", "2^(1/2)*pi"), "numbers before equal terms");
    t.expect(form("x^(1/2)") == parse("x^(1/2)"), "no number");
    t.expect(is_square_root_number(expression_of("(1 + sqrt(2))^(-3/2)")) && !is_square_root_number(expression_of("2^(1/3)")) && !is_square_root_number(expression_of("pi")),
             "the kind");
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.square_roots").test("rational_roots", rational_roots).test("nested", nested).test("other_parts", other_parts).run();
}
