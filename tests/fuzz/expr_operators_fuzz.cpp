// Fuzz tests for nimblecas.expr_operators (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;
import nimblecas.evalnum;
import nimblecas.expr_operators;
import nimblecas.expr_operators.exact;
import nimblecas.expr_points;
import nimblecas.diff;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;
import nimblecas.fuzz_exact.rational;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;

using namespace nimblecas;

namespace {

auto holds(bool condition, const std::string& what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{what}; }
auto q(std::int64_t p, std::int64_t d = 1) -> BigRational { return BigRational::from_int(p).divide(BigRational::from_int(d)).value_or(BigRational::from_int(-987654321)); }

// The operators against exact arithmetic on the values.
auto arithmetic(const Expr& a, const Expr& b) -> fuzz::Verdict {
    const auto at = [](const Expr& e) { return fuzz::exact_value(e, q(2, 3), q(-7, 5)); };
    const auto u = at(a);
    const auto v = at(b);
    if (!u || !v) {
        return fuzz::Verdict{std::string{fuzz::Suite::kSkipped}};
    }
    const auto ratio = at(a / b);
    return holds(at(a + b) == u->add(*v) && at(a - b) == u->subtract(*v) && at(a * b) == u->multiply(*v) && at(-a) == u->negate() &&
                     (v->is_zero() ? !ratio : ratio && ratio == u->divide(*v)),
                 "an operator");
}
auto constants(const Rational& r, const BigRational& big) -> fuzz::Verdict {
    const auto small = exact_expr(r);
    const auto large = exact_expr(big);
    const auto back = [](const Expr& e) { return fuzz::exact_value(e, q(0), q(0)); };
    const auto same = BigRational::make(BigInt::from_i64(r.numerator()), BigInt::from_i64(r.denominator()));
    return holds(small && back(*small) == *same && (large ? back(*large) == big : large == std::unexpected(MathError::overflow)),
                 "a constant");
}

// Where e has a value, the form has the same one.
auto keeps_values(const Expr& e) -> fuzz::Verdict {
    const auto form = elementary_form(e);
    if (!form) {
        return fuzz::pass();
    }
    // No small fractions, which may be a singular point that rounding hides on one side only.
    for (const auto& [x, y] : std::vector<std::pair<double, double>>{{0.70317, 0.40139}, {-0.60271, 1.30193}, {1.90457, -0.80213}}) {
        const std::unordered_map<std::string, double> at{{"x", x}, {"y", y}};
        const auto before = eval_double(e, at);
        const auto after = eval_double(*form, at);
        if (before && std::abs(*before) < 1e6 &&
            !(after && std::abs(*after - *before) <= 1e-5 * (1 + std::abs(*before)))) {
            return "the form is " + form->to_string();
        }
    }
    return fuzz::pass();
}
// An expression that is proved to be 0 has the value 0, and differences that are 0 are found.
auto zero(const Expr& e, const Expr& f) -> fuzz::Verdict {
    const auto value = fuzz::exact_value(e, q(3, 7), q(5, 4));
    // The exact value takes a function for an unknown one, so sin(0) is not 0 there; the other value is rounded.
    const auto rounded = eval_double(e, {{"x", 3.0 / 7}, {"y", 5.0 / 4}});
    if (vanishes(e) && value && !value->is_zero() && !(rounded && std::abs(*rounded) < 1e-9)) {
        return "not 0";
    }
    return holds(!fuzz::exact_value(e * f, q(3, 7), q(5, 4)) || vanishes((e + f) * (e - f) - e * e + f * f), "0 is not seen");
}
// The mean solves the heat equation in the variance, and is the value for no variance.
auto normal_means(const std::vector<std::int64_t>& c, std::int64_t k) -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const Expr m = Expr::symbol("m");
    const Expr v = Expr::symbol("v");
    Expr f = Expr::integer(0);
    for (const auto& [i, a] : std::views::enumerate(c)) {
        f = f + Expr::integer(a) * Expr::power(x, Expr::integer(i));
    }
    f = f * exp_of(Expr::integer(k) * x / Expr::integer(4));
    const auto curvature = differentiate(f, "x").and_then([](const Expr& d) { return differentiate(d, "x"); });
    const auto mean = gaussian_mean(f, "x", m, v);
    if (!curvature || !mean) { return "differentiate or gaussian_mean gives an error"; }
    return differentiate(*mean, "v").transform([&](const auto& value) -> fuzz::Verdict { return holds(testing::same_values(gaussian_mean(f, "x", m, Expr::integer(0)), substitute(f, x, m)) &&
                     testing::same_values(gaussian_mean(*curvature, "x", m, v), Expr::integer(2) * value, 1.0, 1e-7),
                 "the heat equation"); }).value_or(fuzz::Verdict{"differentiate gives an error"});
}
auto constant(std::int64_t a, std::int64_t b, std::int64_t c) -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const Expr y = Expr::symbol("y");
    const auto n = [](std::int64_t v) { return Expr::integer(v); };
    const Expr base = x * x + n(a) * x + n(b) + y;
    const auto found = constant_in((base * (n(c) + y)) / base, "x");
    return holds(found && free_of(*found, x) && testing::same_values(*found, n(c) + y) && !constant_in(base, "x") &&
                     !constant_in(x * y, "x"),
                 "constant in x");
}
auto polynomials(const std::vector<std::int64_t>& c, std::int64_t shift) -> fuzz::Verdict {
    // Horner's form in x + shift y, with a coefficient that has a function of a third symbol.
    const Expr x = Expr::symbol("x");
    const Expr y = Expr::symbol("y");
    const Expr s = Expr::apply("sin", {Expr::symbol("z")});
    Expr p = Expr::integer(0);
    for (const std::int64_t k : c) {
        p = p * (x + Expr::integer(shift) * y) + Expr::integer(k) * s;
    }
    const std::vector<std::string> names{"x", "y"};
    const auto terms = polynomial_terms(p, names);
    if (!terms || std::ranges::any_of(*terms, [](const auto& t) { return vanishes(t.second); })) {
        return "no terms, or one that is 0";
    }
    Expr sum = Expr::integer(0);
    for (const auto& [powers, k] : *terms) {
        sum = sum + k * Expr::power(x, Expr::integer(static_cast<std::int64_t>(powers.at(0)))) *
                        Expr::power(y, Expr::integer(static_cast<std::int64_t>(powers.at(1))));
    }
    return holds(testing::same_values(sum, p) && polynomial_terms(p / x, names) == std::unexpected(MathError::domain_error),
                 "the terms do not add up");
}

auto exponentials(const std::vector<std::int64_t>& c, std::int64_t k) -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const Expr y = Expr::symbol("y");
    Expr p = Expr::integer(0);
    for (const std::int64_t v : c) {
        p = p * (x + exp_of(Expr::integer(k) * x + y)) + Expr::integer(v) * y;
    }
    const auto terms = exponential_terms(p, "x");
    if (!terms) {
        return "refused";
    }
    Expr sum = Expr::integer(0);
    for (const auto& [a, n, rate] : *terms) {
        if (!free_of(a, x) || !free_of(rate, x) || vanishes(a)) {
            return "a coefficient";
        }
        sum = sum + a * Expr::power(x, Expr::integer(static_cast<std::int64_t>(n))) * exp_of(rate * x);
    }
    const auto refused = exponential_terms(p + Expr::apply("sin", {x}), "x");
    return holds(testing::same_values(sum, p) && !refused, "the terms do not add up");
}

}  // namespace

auto main() -> int {
    using fuzz::Arbitrary;
    const auto trees = Arbitrary<Expr>::make();
    const auto small = fuzz::integers(-3, 3);
    return fuzz::Suite("fuzz: nimblecas.expr_operators", 200)
        .law("operator+, operator-, operator*, operator/", arithmetic, trees, trees)
        .law("exact_expr", constants, Arbitrary<Rational>::make(), Arbitrary<BigRational>::make())
        .function("exact_expr", [](const BigRational& r) { return exact_expr(r); }, Arbitrary<BigRational>::make())
        .function("exp_of", [](const Expr& e) { return holds(exp_of(e) == Expr::apply("exp", {e}), "exp"); }, trees)
        .function("elementary_form", elementary_form)
        .law("elementary_form: the value stays", keeps_values, trees)
        .function("gaussian_mean", normal_means, fuzz::vectors_of(fuzz::integers(-3, 3), 1, 6), fuzz::integers(-3, 3))
        .function("vanishes", zero, fuzz::expressions(1), fuzz::expressions(1))
        .function("constant_in", constant, small, small, small)
        .function("polynomial_terms", polynomials, fuzz::vectors_of(small, 1, 5), small)
        .function("exponential_terms", exponentials, fuzz::vectors_of(small, 1, 4), small)
        .run();
}
