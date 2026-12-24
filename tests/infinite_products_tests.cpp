// Tests for nimblecas.infinite_products: closed forms from Abramowitz and Stegun 4.3.89-90, 4.5.68-69 and
// 6.1.3, and Whittaker and Watson, sections 7.5 and 12.13. The values were confirmed with mpmath.nprod.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.complex_expressions;
import nimblecas.infinite_products;
import nimblecas.testing;

using namespace nimblecas;
using testing::TestContext;
using testing::TestSuite;

namespace {

using C = std::complex<double>;
using std::numbers::pi;

auto product(std::string_view f, std::int64_t from) -> Result<Expr> { return parse(f).and_then([&](const Expr& e) { return rational_product(e, "n", from); }); }
auto is(std::string_view f, std::int64_t from, std::string_view want) -> bool {
    const auto p = product(f, from);
    const auto w = parse(want).and_then(cartesian_form);
    return p && w && *p == *w;
}
auto near(const Result<ProductValue>& p, C want, double tolerance = 1e-9) -> bool {
    return p && std::abs(p->value - want) <= tolerance && std::abs(p->value - want) <= 10 * p->error + 1e-13;
}

auto closed_forms(TestContext& t) -> void {
    t.expect(is("1 - 1/n^2", 2, "1/2") && is("(n^3 - 1)/(n^3 + 1)", 2, "2/3") && is("1 - 2/(n*(n + 1))", 2, "1/3"), "products that telescope");
    t.expect(is("4*n^2/(4*n^2 - 1)", 1, "pi/2"), "Wallis");
    t.expect(is("1 + 1/n^2", 1, "sinh(pi)/pi") && is("1 - 1/(4*n^2)", 1, "2/pi") && is("1 - 1/(9*n^2)", 1, "3*3^(1/2)/(2*pi)"), "sines");
    t.expect(is("1 - 1/(2*n + 1)^2", 1, "pi/4"), "the product of 1 - 1/(2n+1)^2");
    const auto quarter = product("1 - 1/(2*n^2)", 1);
    t.expect_that(quarter, [&](const auto& got) { return std::abs(eval_complex(got, {}).value_or(std::complex<double>{std::nan("")}) - std::sin(pi / std::sqrt(2.0)) / (pi / std::sqrt(2.0))) < 1e-14; }, "irrational zeros");
    const auto gammas = product("n*(n + 1)/((n + 1/3)*(n + 2/3))", 1);  // gamma(4/3) gamma(5/3) = 4 pi/(9 sqrt 3)
    t.expect_that(gammas, [&](const auto& got) { return std::abs(eval_complex(got, {}).value_or(std::complex<double>{std::nan("")}) - 4 * pi / (9 * std::sqrt(3.0))) < 1e-14; }, "gamma functions that combine");
    t.expect(product("(n^2 + 4*n + 1)*(n + 6)/((n^2 - 4*n)*(n + 14))", 6).has_value(), "factorials that cancel in part");
    t.expect(is("1 - 1/n^2", 1, "0"), "a factor 0");
    t.expect(product("1 - 1/n", 2) == std::unexpected(MathError::domain_error) && product("2 + 1/n^2", 1) == std::unexpected(MathError::domain_error) &&
                 product("n", 1) == std::unexpected(MathError::domain_error) && product("1 + 1/(n^2 - 9)", 1) == std::unexpected(MathError::domain_error) &&
                 product("1 + a/n^2", 1) == std::unexpected(MathError::domain_error) && product("exp(1/n^2)", 1) == std::unexpected(MathError::domain_error), "refused");
}

auto values(TestContext& t) -> void {
    const auto of = [](auto f) { return ProductFactor([f](std::int64_t n) -> C { return f(static_cast<double>(n)); }); };
    t.expect(near(infinite_product(of([](double n) { return 1 + 1 / (n * n); }), 1), std::sinh(pi) / pi), "sinh(pi)/pi");
    t.expect(near(infinite_product(of([](double n) { return 1 + std::pow(0.5, n); }), 0), 4.768462058062743, 1e-12), "a fast one: (-1; 1/2)");
    t.expect(near(infinite_product(of([](double n) { return (1 + 1 / n) * std::exp(-1 / n); }), 1), std::exp(-std::numbers::egamma)), "Euler's constant");
    const double want = std::exp(std::numbers::egamma - 1.0);
    t.expect(infinite_product(of([](double n) { return std::exp(1 / n) * (1 - 1 / n); }), 2).transform([&](const ProductValue& p) { return std::abs(p.value - want) <= p.error; }) == true, "an error that covers the rounding of the factors");
    t.expect(near(infinite_product(of([](double n) { return n - 5; }), 1), 0.0), "a factor 0");
    t.expect(infinite_product(of([](double n) { return 1 + 1 / n; }), 1).error_or(MathError::overflow) == MathError::not_converged &&
                 infinite_product(of([](double n) { return 1 / (n - 3); }), 1).error_or(MathError::overflow) == MathError::domain_error, "refused");
    // 1/gamma(z) = z exp(gamma z) times the canonical product with the zeros -1, -2, ... and p = 1.
    const C z{0.5, 0.0};
    const auto g = canonical_product([](std::int64_t n) { return C{-static_cast<double>(n), 0.0}; }, 1, z);
    t.expect(near(g, 1 / std::sqrt(pi) / (0.5 * std::exp(0.5 * std::numbers::egamma))), "1/gamma(1/2)");
    t.expect_that(weierstrass_factor({0.3, 0.1}, 2), [&](const auto& value) {
        return std::abs(value - (1.0 - C{0.3, 0.1}) * std::exp(C{0.3, 0.1} + C{0.3, 0.1} * C{0.3, 0.1} / 2.0)) < 1e-15 && weierstrass_factor(2.0, 0) == C{-1.0, 0.0};
    }, "E_p");
    const std::vector<C> zeros{{0.5, 0.0}, {0.0, 0.0}, {0.2, -0.6}};
    t.expect_that(zip_results(blaschke_product(zeros, {0.6, 0.8}), blaschke_product(zeros, 0.5), blaschke_product(std::vector<C>{{0.5, 0.0}}, 0.0)), [&](const auto& made) {
        const auto& [first, second, third] = made;
        return std::abs(std::abs(first) - 1.0) < 1e-14 && std::abs(second) == 0.0 && std::abs(third - 0.5) < 1e-15 && !blaschke_product(std::vector<C>{{1.0, 0.0}}, 0.0);
    }, "Blaschke");
}

auto known(TestContext& t) -> void {
    const std::vector<std::pair<std::string, C>> cases{{"sin", std::sin(C{0.7, 0.2})}, {"cos", std::cos(C{0.7, 0.2})}, {"sinh", std::sinh(C{0.7, 0.2})}, {"cosh", std::cosh(C{0.7, 0.2})}};
    for (const auto& [name, want] : cases) {
        const auto p = elementary_product(name, "z", "n");
        const auto v = p.and_then([](const ElementaryProduct& e) {
            return infinite_product([&](std::int64_t n) { return eval_complex(e.factor, {{"z", {0.7, 0.2}}, {"n", static_cast<double>(n)}}).value_or(C{std::nan("")}); }, e.from);
        });
        t.expect_that(eval_complex(p->first, {{"z", {0.7, 0.2}}}), [&](const auto& got) { return v && std::abs(v->value * got - want) < 1e-9; }, name);
    }
    const auto g = elementary_product("gamma", "z", "n");
    const auto v = g.and_then([](const ElementaryProduct& e) {
        return infinite_product([&](std::int64_t n) { return eval_complex(e.factor, {{"z", 0.5}, {"n", static_cast<double>(n)}}).value_or(C{std::nan("")}); }, e.from);
    });
    t.expect(v && std::abs(v->value * 2.0 - std::sqrt(pi)) < 1e-9, "gamma(1/2)");
    const auto error = [](std::string_view f, std::string_view n) { return elementary_product(f, "z", n).error_or(MathError::undefined_value); };
    t.expect(error("tan", "n") == MathError::not_implemented && error("sin", "z") == MathError::domain_error, "refused");
}

}  // namespace

auto main() -> int { return TestSuite("nimblecas.infinite_products").test("closed_forms", closed_forms).test("values", values).test("known", known).run(); }
