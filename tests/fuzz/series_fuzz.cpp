// Fuzz tests for nimblecas.series (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The reference for a rational expression in x is the recurrence of its own power series,
// computed here over BigRational; for any expression, the polynomial and the coefficients agree.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.rational;
import nimblecas.fuzz_exact.symbolic;
import nimblecas.fuzz_exact.values;
import nimblecas.ratpoly.rational;
import nimblecas.series;
import nimblecas.symbolic;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto zero_value() -> BigRational { return BigRational{}; }

// (x - a)^power + sum c_k x^k, expanded about `at`: the binomial theorem gives each coefficient.
auto polynomial_taylor(const std::vector<std::int64_t>& c, std::int64_t at, std::int64_t order)
    -> fuzz::Verdict {
    std::vector<Expr> terms;
    std::int64_t k = 0;
    for (const std::int64_t v : c) {
        // x^0 is written as 1: 0^0 is undefined to the simplifier.
        terms.push_back(k == 0 ? Expr::integer(v)
                               : Expr::product({Expr::integer(v), Expr::power(Expr::symbol("x"),
                                                                              Expr::integer(k))}));
        ++k;
    }
    const auto got = taylor_coefficients(Expr::sum(terms), "x", Expr::integer(at), order);
    if (!got) {
        return std::format("refused: {}", to_string_view(got.error()));
    }
    if (got->size() != static_cast<std::size_t>(order) + 1) {
        return "wrong number of coefficients";
    }
    std::int64_t j = 0;
    for (const Expr& e : *got) {
        // sum_k c_k C(k, j) at^(k - j)
        BigRational expected;
        std::int64_t n = 0;
        for (const std::int64_t v : c) {
            if (n >= j) {
                BigRational term = BigRational::from_int(v);
                for (std::int64_t i = 0; i < j; ++i) {
                    term = *term.multiply(BigRational::from_int(n - i))
                                .divide(BigRational::from_int(i + 1));
                }
                expected = expected.add(term.multiply(*BigRational::from_int(at).pow(n - j)));
            }
            ++n;
        }
        const auto value = fuzz::exact_value(e, zero_value(), zero_value());
        if (!value || !(*value == expected)) {
            return std::format("coefficient {} is {}", j, e.to_string());
        }
        ++j;
    }
    return fuzz::pass();
}

// 1 / (1 - r x) has the coefficients r^k.
auto geometric(std::int64_t r, std::int64_t order) -> fuzz::Verdict {
    const auto f = Expr::power(
        Expr::sum({Expr::integer(1), Expr::product({Expr::integer(-r), Expr::symbol("x")})}),
        Expr::integer(-1));
    const auto got = taylor_coefficients(f, "x", Expr::integer(0), order);
    if (!got) {
        return holds(got == std::unexpected(MathError::overflow) ||
                         got == std::unexpected(MathError::not_implemented),
                     "unexpected error");
    }
    BigRational power = BigRational::from_int(1);
    for (const Expr& e : *got) {
        const auto value = fuzz::exact_value(e, zero_value(), zero_value());
        if (!value || !(*value == power)) {
            return std::format("coefficient {} instead of {}", e.to_string(), power.to_string());
        }
        power = power.multiply(BigRational::from_int(r));
    }
    return fuzz::pass();
}

// The polynomial evaluated at x = at + h is sum c_k h^k.
auto assembled(const Expr& f, std::int64_t at, std::int64_t order, const Rational& h)
    -> fuzz::Verdict {
    const auto c = taylor_coefficients(f, "x", Expr::integer(at), order);
    const auto p = taylor_polynomial(f, "x", Expr::integer(at), order);
    if (!c || !p) {
        return holds(!p, "a polynomial without coefficients");
    }
    const auto step = *BigRational::make(BigInt::from_i64(h.numerator()),
                                         BigInt::from_i64(h.denominator()));
    const auto y = BigRational::from_int(3);
    BigRational sum;
    BigRational power = BigRational::from_int(1);
    for (const Expr& e : *c) {
        const auto value = fuzz::exact_value(e, zero_value(), y);
        if (!value) {
            return fuzz::skip();
        }
        sum = sum.add(value->multiply(power));
        power = power.multiply(step);
    }
    const auto whole = fuzz::exact_value(*p, BigRational::from_int(at).add(step), y);
    if (!whole) {
        return fuzz::skip();
    }
    return holds(*whole == sum, std::format("{} is not the sum of its terms", p->to_string()));
}

auto coefficients_of(const Expr& f, const Expr& at, std::int64_t order) -> Result<std::vector<Expr>> {
    return taylor_coefficients(f, "x", at, order);
}

auto polynomial_of(const Expr& f, const Expr& at, std::int64_t order) -> Result<Expr> {
    return taylor_polynomial(f, "x", at, order);
}

}  // namespace

auto main() -> int {
    const auto f = fuzz::expressions(2);
    const auto point = fuzz::expressions(1);
    const auto order = fuzz::mixed(
        fuzz::integers(-2, 5),
        fuzz::one_of(std::vector<std::int64_t>{std::numeric_limits<std::int64_t>::min(), 25,
                                               std::numeric_limits<std::int64_t>::max()}),
        0.05);
    return fuzz::Suite("fuzz: nimblecas.series", 100)
        .function("taylor_coefficients", coefficients_of, f, point, order)
        .function("taylor_polynomial", polynomial_of, f, point, order)
        .law("polynomial_taylor", polynomial_taylor,
             fuzz::vectors_of(fuzz::integers(-9, 9), 0, 5), fuzz::integers(-4, 4),
             fuzz::integers(0, 40))
        .law("geometric", geometric, fuzz::integers(-5, 5), fuzz::integers(0, 24))
        .law("assembled", assembled, f, fuzz::integers(-2, 2), fuzz::integers(0, 4),
             fuzz::small_rationals(4))
        .run();
}
