// Fuzz tests for nimblecas.expression_ratio (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// An expression and its value at a point are built together, step by step, and the value of the quotient is compared.

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.expression_ratio;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.ratpoly;
import nimblecas.rational_tools;
import nimblecas.ratpoly.rational;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

using i64 = std::int64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }

struct Built {
    Expr e;
    Result<Rational> value;
};

auto raised(const Result<Rational>& v, i64 k) -> Result<Rational> {
    const auto power = v.and_then([k](const Rational& b) { return rational_power(b, static_cast<std::size_t>(std::abs(k))); });
    return k < 0 ? Rational::from_int(1) / power : power;
}

// Each number is a step: add x, multiply by x, raise to a power, add or multiply by a number.
auto built(const std::vector<i64>& steps, const Rational& at) -> Built {
    const Expr x = Expr::symbol("x");
    Built b{.e = x, .value = at};
    for (const i64 step : steps) {
        const i64 v = step / 5 - 3;
        const Expr number = Expr::integer(v);
        switch (step % 5) {
            case 0: b = {.e = Expr::sum({b.e, x}), .value = b.value + at}; break;
            case 1: b = {.e = Expr::product({x, b.e}), .value = b.value * at}; break;
            case 2: b = {.e = Expr::power(b.e, number), .value = raised(b.value, v)}; break;
            case 3: b = {.e = Expr::sum({number, b.e}), .value = b.value + Rational::from_int(v)}; break;
            default: b = {.e = Expr::product({b.e, number}), .value = b.value * Rational::from_int(v)}; break;
        }
    }
    return b;
}

auto quotient_value(const std::vector<i64>& steps, const Rational& at) -> fuzz::Verdict {
    const Built want = built(steps, at);
    const auto got = quotient_of(want.e, "x").and_then([&](const PolynomialQuotient& q) { return evaluate_at(q.num, at) / evaluate_at(q.den, at); });
    // The numbers can be too large on one of the two ways only, and a pole can lie in a part that cancels.
    return got && want.value ? holds(*got == *want.value, "the quotient has another value") : fuzz::skip();
}
auto hostile_powers(i64 first, i64 second) -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    const auto q = quotient_of(Expr::power(Expr::power(x, Expr::integer(first)), Expr::integer(second)), "x");
    const auto at_most = [](i64 k) { return k >= -kMaxQuotientDegree && k <= kMaxQuotientDegree; };
    const bool fits = at_most(first) && at_most(second) && at_most(first * second);
    return holds(fits ? q && std::max(q->num.degree(), q->den.degree()) == std::abs(first * second) : !q, "a wrong degree, or a refusal without need");
}
auto constants(const Rational& r) -> fuzz::Verdict {
    return rational_constant(r).transform([&](const Expr& e) {
        return holds(rational_value(e) == r && whole_value(e) == (r.is_integer() ? std::optional{r.numerator()} : std::nullopt), "another number came back");
    }).value_or(fuzz::skip());
}
auto linear_forms(const std::vector<i64>& items, i64 place) -> fuzz::Verdict {
    const Expr x = Expr::symbol("x");
    std::vector<Expr> with_x;
    std::vector<Expr> without;
    for (const i64 v : items) {
        with_x.push_back(v == 0 ? Expr::symbol("a") : Expr::integer(v));
    }
    without = with_x;
    with_x.push_back(x);  // so that the place can be behind the last item
    std::ranges::rotate(with_x, with_x.end() - 1);
    std::ranges::rotate(with_x.begin(), with_x.begin() + 1, with_x.begin() + place % std::ssize(with_x) + 1);
    const auto a = linear_factor(Expr::product(with_x), x);
    const auto c = shift_from(Expr::sum(with_x), x);
    const Expr factor = without.size() == 1 ? without.front() : Expr::product(without);
    const Expr shift = without.size() == 1 ? without.front() : Expr::sum(without);
    return holds(a && c && a->is_equivalent_to(factor) && c->is_equivalent_to(shift), "another factor or shift");
}

}  // namespace

auto main() -> int {
    const auto steps = fuzz::vectors_of(fuzz::integers(0, 34), 0, 7);
    const auto powers = fuzz::mixed(fuzz::integers(-40, 40), fuzz::Arbitrary<i64>::make(), 0.3);
    return fuzz::Suite("fuzz: nimblecas.expression_ratio")
        .law("quotient_value", quotient_value, steps, fuzz::small_rationals(5))
        .law("hostile_powers", hostile_powers, powers, powers)
        .law("constants", constants, fuzz::rationals())
        .law("linear_forms", linear_forms, fuzz::vectors_of(fuzz::integers(-3, 3), 1, 4), fuzz::integers(0, 9))
        .excluded("quotient_of", "law quotient_value")
        .excluded("rational_constant", "law constants")
        .excluded("rational_value", "law constants")
        .excluded("whole_value", "law constants")
        .excluded("linear_factor", "law linear_forms")
        .excluded("shift_from", "law linear_forms")
        .run();
}
