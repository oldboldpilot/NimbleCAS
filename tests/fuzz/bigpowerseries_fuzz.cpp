// Fuzz tests for nimblecas.bigpowerseries (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are the definitions over BigRational: the Cauchy product, f(g) as the sum of
// the powers of g, exp and log as their Taylor sums (finite modulo x^N), and A B = 1.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigpowerseries;
import nimblecas.ratpoly.rational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;
import nimblecas.fuzz_exact.rational;

using namespace nimblecas;

namespace {

using Series = std::vector<BigRational>;
using S = BigPowerSeries;
using C = BigRational;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto integer(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto widen(const BigRational& r) -> BigRational { return r; }

auto from_int(std::int64_t v) -> BigRational { return BigRational::from_int(v); }

auto widen(const S& s) -> Series {
    Series out;
    for (const C& c : s.coefficients()) {
        out.push_back(widen(c));
    }
    return out;
}

auto series(const std::vector<C>& c, std::size_t order) -> S { return *S::from_coeffs(c, order); }

auto times(const Series& a, const Series& b) -> Series {
    Series out(a.size());
    for (std::size_t i = 0; i < a.size(); ++i) {
        auto target = out.begin() + static_cast<std::ptrdiff_t>(i);
        for (auto y = b.begin(); target != out.end(); ++target, ++y) {
            *target = target->add(a.at(i).multiply(*y));
        }
    }
    return out;
}

auto plus(const Series& a, const Series& b, const BigRational& scale) -> Series {
    Series out = a;
    std::ranges::transform(out, b, out.begin(), [&](const BigRational& x, const BigRational& y) {
        return x.add(y.multiply(scale));
    });
    return out;
}

// sum_k c_k g^k, for g with no constant term.
auto substituted(const Series& c, const Series& g) -> Series {
    Series power(g.size());
    power.front() = integer(1);
    Series out(g.size());
    for (const BigRational& a : c) {
        out = plus(out, power, a);
        power = times(power, g);
    }
    return out;
}

// BigRational cannot overflow, so no refusal is excused.
auto refusal(MathError error, bool /*small*/) -> fuzz::Verdict {
    return fuzz::Verdict{std::format("refused: {}", to_string_view(error))};
}

auto is(const Result<S>& r, const Series& expected, bool small) -> fuzz::Verdict {
    if (!r) {
        return refusal(r.error(), small);
    }
    return holds(widen(*r) == expected, std::format("wrong coefficients: {}", r->to_string()));
}

// Small enough that no intermediate can leave int64.
auto is_small(const std::vector<C>& v) -> bool {
    return v.size() <= 5 && std::ranges::all_of(v, [](const C& c) {
               const auto w = widen(c);
               return w.denominator() <= BigInt::from_i64(3) &&
                      w.numerator().abs() <= BigInt::from_i64(3);
           });
}

auto first_of(std::initializer_list<fuzz::Verdict> verdicts) -> fuzz::Verdict {
    for (const auto& v : verdicts) {
        if (v && *v != fuzz::Suite::kSkipped) {
            return v;
        }
    }
    return fuzz::pass();
}

auto ring(const std::vector<C>& a, const std::vector<C>& b, const C& s, std::int64_t n)
    -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    const auto f = series(a, order);
    const auto g = series(b, order);
    const auto x = widen(f);
    const auto y = widen(g);
    const bool small = is_small(a) && is_small(b) && n <= 5 && is_small({s});
    const Series zero(order);
    return first_of({is(f.add(g), plus(x, y, integer(1)), small),
                     is(f.subtract(g), plus(x, y, integer(-1)), small),
                     is(f.scale(s), plus(zero, x, widen(s)), small),
                     is(f.multiply(g), times(x, y), small)});
}

auto quotients(const std::vector<C>& a, const std::vector<C>& b, std::int64_t n)
    -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    const auto f = series(a, order);
    const auto g = series(b, order);
    const auto inverse = g.inverse();
    const auto quotient = f.divide(g);
    if (g.coefficient(0) == C{}) {
        return holds(!inverse && !quotient && inverse == std::unexpected(MathError::domain_error),
                     "inverted a series with no constant term");
    }
    const bool small = is_small(a) && is_small(b) && n <= 4;
    Series one(order);
    one.front() = integer(1);
    if (!inverse) {
        return refusal(inverse.error(), small);
    }
    if (times(widen(*inverse), widen(g)) != one) {
        return "g times its inverse is not 1";
    }
    if (!quotient) {
        return refusal(quotient.error(), small);
    }
    return holds(times(widen(*quotient), widen(g)) == widen(f), "q g != f");
}

auto calculus(const std::vector<C>& a, std::int64_t n) -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    const auto f = series(a, order);
    const auto x = widen(f);
    Series d(order);
    Series integral(order);
    for (std::size_t k = 1; k < order; ++k) {
        const auto factor = integer(static_cast<std::int64_t>(k));
        d.at(k - 1) = x.at(k).multiply(factor);
        integral.at(k) = *x.at(k - 1).divide(factor);
    }
    const bool small = is_small(a);
    return first_of({is(f.derivative(), d, small), is(f.integrate(), integral, small)});
}

auto composition(const std::vector<C>& a, std::vector<C> b, std::int64_t n, bool zero_start)
    -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    if (zero_start && !b.empty()) {
        b.front() = C{};
    }
    const auto f = series(a, order);
    const auto g = series(b, order);
    const auto r = f.compose(g);
    if (!(g.coefficient(0) == C{})) {
        return holds(!r && r == std::unexpected(MathError::domain_error), "composed past a constant term");
    }
    return is(r, substituted(widen(f), widen(g)), is_small(a) && is_small(b) && n <= 4);
}

auto transcendental(std::vector<C> a, std::int64_t n, std::int64_t start) -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    a.resize(order);
    a.front() = from_int(start);
    const auto f = series(a, order);
    const auto exp = f.exp();
    const auto log = f.log();
    if (start != 0 && (exp || exp.error() != MathError::domain_error)) {
        return "exp of a series with a constant term";
    }
    if (start != 1 && (log || log.error() != MathError::domain_error)) {
        return "log of a series whose constant term is not 1";
    }
    if (start != 0 && start != 1) {
        return fuzz::pass();
    }
    Series taylor(order);
    BigRational factorial = integer(1);
    for (std::size_t k = 0; k < order; ++k) {
        const auto i = integer(static_cast<std::int64_t>(k));
        if (start == 0) {
            factorial = k == 0 ? factorial : factorial.multiply(i);
            taylor.at(k) = *integer(1).divide(factorial);
        } else if (k > 0) {
            taylor.at(k) = *integer(k % 2 == 1 ? 1 : -1).divide(i);
        }
    }
    auto argument = widen(f);
    argument.front() = BigRational{};
    return is(start == 0 ? exp : log, substituted(taylor, argument), is_small(a) && n <= 4);
}

auto basics(const C& c, std::int64_t n, std::int64_t k) -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    const auto constant = S::constant(c, order);
    const auto variable = S::variable(order);
    const auto zero = S::zero(order);
    const auto one = S::one(order);
    const auto from = S::from_coeffs({c, c}, order);
    if (order == 0) {
        return holds(!constant && !variable && !zero && !one && !from &&
                         zero == std::unexpected(MathError::domain_error),
                     "accepted order 0");
    }
    Series wanted(order);
    wanted.front() = widen(c);
    Series x(order);
    Series unit(order);
    unit.front() = integer(1);
    if (order > 1) {
        x.at(1) = integer(1);
    }
    Series two = wanted;
    if (order > 1) {
        two.at(1) = widen(c);
    }
    const auto at = static_cast<std::size_t>(k);
    return holds(widen(*constant) == wanted && widen(*variable) == x && widen(*one) == unit &&
                     widen(*zero) == Series(order) && widen(*from) == two &&
                     constant->order() == order &&
                     widen(constant->coefficient(at)) == (at == 0 ? widen(c) : BigRational{}),
                 "a factory or accessor");
}

auto too_long(std::int64_t n) -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    return holds(!S::zero(order) && !S::one(order) && !S::variable(order) &&
                     !S::constant(C{}, order) && !S::from_coeffs({}, order),
                 "accepted an order that cannot be held");
}

auto text(const std::vector<C>& a, const std::vector<C>& b, std::int64_t n) -> fuzz::Verdict {
    const auto order = static_cast<std::size_t>(n);
    const auto f = series(a, order);
    const auto g = series(b, order);
    std::string expected;
    std::int64_t k = 0;
    for (const BigRational& c : widen(f)) {
        if (!c.is_zero()) {
            expected += expected.empty() ? "" : " + ";
            if (k == 0) {
                expected += c.to_string();
            } else {
                expected += c == integer(1) ? "" : c.to_string() + "*";
                expected += k == 1 ? "t" : std::format("t^{}", k);
            }
        }
        ++k;
    }
    expected = (expected.empty() ? "0" : expected) + std::format(" + O(t^{})", order);
    const auto longer = series(a, order + 1);
    return holds(f.to_string("t") == expected && f.is_equal(g) == (widen(f) == widen(g)) &&
                     !f.is_equal(longer) && !f.add(longer) && !f.multiply(longer) &&
                     !f.subtract(longer) && !f.divide(longer) && !f.compose(longer),
                 "text, equality or mismatched orders");
}

}  // namespace

auto main() -> int {
    const auto coefficient = fuzz::big_rationals(12);
    const auto small = fuzz::mapped(fuzz::small_rationals(3), [](const Rational& r) {
        return *BigRational::make(BigInt::from_i64(r.numerator()),
                                  BigInt::from_i64(r.denominator()));
    });
    const auto v = fuzz::mixed(fuzz::vectors_of(small, 0, 5), fuzz::vectors_of(coefficient, 0, 7),
                               0.3);
    const auto n = fuzz::integers(1, 6);
    return fuzz::Suite("fuzz: nimblecas.bigpowerseries", 800)
        .law("ring", ring, v, v, coefficient, n)
        .law("quotients", quotients, v, v, n)
        .law("calculus", calculus, v, fuzz::integers(1, 8))
        .law("composition", composition, v, v, n, fuzz::Arbitrary<bool>::make())
        .law("transcendental", transcendental, v, n, fuzz::integers(-1, 2))
        .law("basics", basics, coefficient, fuzz::integers(0, 6), fuzz::integers(0, 9))
        .law("too_long", too_long,
             fuzz::one_of(std::vector<std::int64_t>{-1, std::int64_t{1} << 40,
                                                    (std::int64_t{1} << 22) + 1}))
        .law("text", text, v, v, n)
        .run();
}
