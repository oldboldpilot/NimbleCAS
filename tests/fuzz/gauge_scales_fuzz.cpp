// Fuzz tests for nimblecas.gauge_scales (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.symbolic;
import nimblecas.tensor_algebra.zero;
import nimblecas.complex_expressions;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.gauge_scales;

using namespace nimblecas;

namespace {

using fuzz::Verdict;
using Codes = std::vector<std::int64_t>;

const Expr kX = Expr::symbol("x");
auto num(std::int64_t n) -> Expr { return Expr::integer(n); }
auto q(std::int64_t n, std::int64_t d) -> BigRational { return BigRational::make(BigInt::from_i64(n), BigInt::from_i64(d)).value_or(BigRational::from_int(-987654321)); }

// Rates in x^(-2/3) and x^(-1/3), and powers of x, L and ln L.
auto gauge(const Codes& c) -> Gauge {
    Gauge g{.rates = {}, .power = q(c.at(2), 3), .log_power = q(c.at(3), 2), .loglog_power = q(c.at(4), 1)};
    for (const auto& [power, k] : {std::pair{q(2, 3), c.at(0)}, std::pair{q(1, 3), c.at(1)}}) {
        if (k != 0) {
            g.rates.push_back({power, q(k, 1)});
        }
    }
    return g;
}
// A number that has the sign of ln g near 0: each part is far larger than the next one.
auto log_value(const Gauge& g) -> double {
    double sum = -300.0 * g.power.to_double() + 5.0 * g.log_power.to_double() + 0.01 * g.loglog_power.to_double();
    for (const ExponentialRate& r : g.rates) {
        sum += r.coefficient.to_double() * std::exp(300.0 * r.power.to_double());
    }
    return sum;
}
auto group(const Codes& c, std::int64_t p) -> Verdict {
    const Gauge a = gauge(c);
    const Gauge b = gauge(Codes(c.begin() + 5, c.end()));
    const Gauge quotient = gauge_product(a, gauge_power(b, q(-1, 1)));
    const double v = log_value(quotient);
    const auto want = quotient == Gauge{} ? std::strong_ordering::equal : v < 0.0 ? std::strong_ordering::less : std::strong_ordering::greater;
    if (compare_gauges(a, b) != want || compare_gauges(b, a) != 0 <=> want) {
        return "the order";
    }
    if (!(gauge_power(gauge_product(a, b), q(p, 2)) == gauge_product(gauge_power(a, q(p, 2)), gauge_power(b, q(p, 2)))) || !(gauge_product(quotient, b) == a)) {
        return "the group";
    }
    return is_asymptotic_sequence(std::array{a, b}) == (want > 0) ? fuzz::pass() : Verdict{"a sequence of two"};
}

auto build(const Codes& codes) -> Expr {
    Expr e = kX;
    for (const std::int64_t code : codes) {
        const std::int64_t k = code % 5 - 2;
        const auto call = [&](std::string name) { return Expr::apply(std::move(name), {e}); };
        switch (code / 5 % 12) {
            case 0: e = Expr::sum({e, num(k)}); break;
            case 1: e = Expr::product({e, num(k == 0 ? 3 : k)}); break;
            case 2: e = Expr::product({e, kX}); break;
            case 3: e = Expr::power(e, num(-1)); break;
            case 4: e = Expr::sum({e, Expr::apply("ln", {kX})}); break;
            case 5: e = call("exp"); break;
            case 6: e = call("ln"); break;
            case 7: e = call("sqrt"); break;
            case 8: e = call("sin"); break;
            case 9: e = call("tanh"); break;
            case 10: e = call("atan"); break;
            default: e = Expr::power(e, *Expr::rational(k == 0 ? 3 : k, 2));
        }
    }
    return e;
}
auto at(const Expr& e, double x) -> std::optional<double> {
    const auto v = eval_complex(e, {{"x", x}});
    return v && std::abs(v->imag()) < 1e-12 * (1e-300 + std::abs(*v)) ? std::optional{v->real()} : std::nullopt;
}
auto codes() -> fuzz::Domain<Codes> { return fuzz::vectors_of(fuzz::integers(0, 59), 1, 5); }

// The distance of f from its first terms is O(remainder): their ratio may be large, as where sqrt(x) is still above a power
// of 1/ln(1/x), but it does not grow a hundredfold from one power of ten to the next, nor from a small x to a much smaller one.
auto truncation(const Codes& c, std::int64_t count) -> Verdict {
    const Expr f = build(c);
    const auto e = gauge_expansion(f, "x", static_cast<std::size_t>(count));
    if (!e) {
        return fuzz::skip();
    }
    double before = std::numeric_limits<double>::infinity();
    for (const auto& [x, growth] : {std::pair{1e-2, 30.0}, {1e-3, 30.0}, {1e-4, 30.0}, {1e-9, 3.0}}) {
        // With a bound on its rounding error, except for the functions that have none.
        const auto box = enclose(f, {{"x", x}});
        const auto want = box ? std::optional{box->value} : box == std::unexpected(MathError::not_implemented) ? at(f, x) : std::nullopt;
        double sum = 0.0;
        double size = 0.0;
        for (const GaugeTerm& t : e->terms) {
            const auto g = gauge_expression(t.gauge, "x").transform([&](const Expr& s) { return at(Expr::product({t.coefficient, s}), x).value_or(std::nan("")); });
            sum += g.value_or(std::nan(""));
            size = std::max(size, std::abs(g.value_or(0.0)));
        }
        const double rest = e->remainder ? std::abs(gauge_expression(*e->remainder, "x").transform([&](const Expr& s) { return at(s, x).value_or(std::nan("")); }).value_or(std::nan(""))) : 0.0;
        if (!want || !std::isfinite(sum + rest)) {
            return fuzz::skip();
        }
        const double noise = box ? box->radius + 1e-13 * size : 1e-6 * std::max(size, std::abs(*want)) + 1e-9;
        const double beyond = std::max(0.0, std::abs(*want - sum) - noise);
        const double ratio = beyond == 0.0 ? 0.0 : beyond / rest;
        const bool grows = ratio > 3e3 && (e->remainder ? ratio > growth * std::max(1.0, before) : box.has_value() || x >= 1e-3);
        before = ratio;
        if (grows) {
            return std::format("{} at {}: {} is not {} + O({})", f.to_string(), x, *want, sum, rest);
        }
    }
    return fuzz::pass();
}
// exp(k x) exp(-k x) + x^n = 1 + x^n: what the errors of the factors hide must not appear.
auto hidden(std::int64_t k, std::int64_t n) -> Verdict {
    const Expr up = Expr::apply("exp", {Expr::product({num(k), kX})});
    const Expr down = Expr::apply("exp", {Expr::product({num(-k), kX})});
    const auto e = gauge_expansion(Expr::sum({Expr::product({up, down}), Expr::power(kX, num(n))}), "x", 2);
    return e && e->terms.size() == 2 && e->terms.back().gauge.power == q(n, 1) && e->terms.back().coefficient == num(1) ? fuzz::pass() : Verdict{"1 + x^n"};
}
// The first term of a product is the product of the first terms, and orders are antisymmetric.
auto products(const Codes& a, const Codes& b) -> Verdict {
    const Expr f = build(a);
    const Expr g = build(b);
    const auto s = gauge_expansion(f, "x", 1);
    const auto t = gauge_expansion(g, "x", 1);
    const auto p = gauge_expansion(Expr::product({f, g}), "x", 1);
    const auto forward = compare_orders(f, g, "x");
    const auto back = compare_orders(g, f, "x");
    if (!s || !t || !p || s->terms.empty() || t->terms.empty()) {
        return fuzz::skip();
    }
    if (p->terms.empty() || !(p->terms.front().gauge == gauge_product(s->terms.front().gauge, t->terms.front().gauge))) {
        return "the first term of a product";
    }
    if (!forward || !back) {
        return "no comparison";
    }
    const auto turned = forward->relation == OrderRelation::smaller ? OrderRelation::larger : forward->relation == OrderRelation::larger ? OrderRelation::smaller : OrderRelation::same;
    return back->relation == turned ? fuzz::pass() : Verdict{"not antisymmetric"};
}
// A polynomial with the roots x^(p_j): the balances have these sizes, as often as the roots.
auto roots(const Codes& powers) -> Verdict {
    const Expr y = Expr::symbol("y");
    std::vector<Expr> factors;
    std::map<std::int64_t, std::size_t> count;
    for (const std::int64_t p : powers) {
        factors.push_back(Expr::sum({y, Expr::product({num(-1), Expr::power(kX, *Expr::rational(p, 2))})}));
        ++count[p];
    }
    const auto all = dominant_balances(Expr::product(factors), "y", "x");
    if (!all || all->size() != count.size()) {
        return "the number of sizes";
    }
    for (const auto& [balance, want] : std::views::zip(*all, count)) {
        if (balance.size.power != q(want.first, 2) || balance.powers.back() - balance.powers.front() != want.second) {
            return "a size";
        }
    }
    return fuzz::pass();
}

}  // namespace

auto main() -> int {
    const auto small = fuzz::integers(-2, 2);
    return fuzz::Suite("gauge_scales", 100)
        .function("compare_gauges", group, fuzz::vectors_of(small, 10, 10), fuzz::integers(-3, 3))
        .function("gauge_expansion", truncation, codes(), fuzz::integers(1, 4))
        .law("gauge_expansion of 1 + x^n", hidden, fuzz::integers(1, 3), fuzz::integers(1, 9))
        .function("compare_orders", products, codes(), codes())
        .function("dominant_balances", roots, fuzz::vectors_of(fuzz::integers(-4, 4), 1, 4))
        .function("gauge_product", [](const Codes& c) { return log_value(gauge_product(gauge(c), gauge(c))); }, fuzz::vectors_of(small, 5, 5))
        .function("gauge_power", [](const Codes& c) { return log_value(gauge_power(gauge(c), q(1, 3))); }, fuzz::vectors_of(small, 5, 5))
        .function("gauge_expression", [](const Codes& c) { return gauge_expression(gauge(c), "x"); }, fuzz::vectors_of(small, 5, 5))
        .function("is_asymptotic_sequence", [](const Codes& c) { return is_asymptotic_sequence(std::array{gauge(c), Gauge{}}); }, fuzz::vectors_of(small, 5, 5))
        .function("scale_coefficients", [](const Codes& c) { return scale_coefficients(build(c), "x", std::array{Gauge{}, gauge({0, 0, 3, 0, 0})}).transform([](const auto& v) { return v.front(); }); }, codes())
        .run();
}
