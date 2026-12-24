// Fuzz tests for nimblecas.contfrac (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are the matrix product [[a, 1], [1, 0]] over BigInt for convergents, Pell's
// equation for the period of sqrt(D), and the C-fraction evaluated back as a power series.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.contfrac;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;
import nimblecas.fuzz_exact.rational;
import nimblecas.ratpoly.rational;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto widen(const Rational& r) -> BigRational {
    return *BigRational::make(BigInt::from_i64(r.numerator()), BigInt::from_i64(r.denominator()));
}

auto integer(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

auto fits(const BigInt& v) -> bool {
    return !(v < integer(std::numeric_limits<std::int64_t>::min())) &&
           !(v > integer(std::numeric_limits<std::int64_t>::max()));
}

struct Fraction {
    BigInt p;
    BigInt q;
};

// The convergents, by the recurrence's matrix form.
auto matrix_convergents(std::span<const std::int64_t> a) -> std::vector<Fraction> {
    BigInt m00 = integer(1);
    BigInt m01 = integer(0);
    BigInt m10 = integer(0);
    BigInt m11 = integer(1);
    std::vector<Fraction> out;
    for (const std::int64_t v : a) {
        const BigInt x = integer(v);
        m01 = std::exchange(m00, m00 * x + m01);
        m11 = std::exchange(m10, m10 * x + m11);
        out.push_back({m00, m10});
    }
    return out;
}

auto recurrence(const std::vector<std::int64_t>& a) -> fuzz::Verdict {
    const auto got = convergents(a);
    if (a.empty()) {
        return holds(!got && got == std::unexpected(MathError::domain_error), "convergents of nothing");
    }
    const auto expected = matrix_convergents(a);
    const bool all_fit = std::ranges::all_of(
        expected, [](const Fraction& f) { return fits(f.p) && fits(f.q); });
    const bool defined =
        std::ranges::none_of(expected, [](const Fraction& f) { return f.q.is_zero(); });
    if (!got) {
        // Rational cannot hold a reduced value made from -2^63 and a negative denominator.
        const bool edge = std::ranges::any_of(expected, [](const Fraction& f) {
            return f.q.is_negative() && f.p.abs() == integer(std::numeric_limits<std::int64_t>::min()).abs();
        });
        return holds(!all_fit || !defined || edge, "refused convergents that fit");
    }
    if (!all_fit || !defined || got->size() != expected.size()) {
        return "convergents that do not exist";
    }
    auto value = got->begin();
    for (const Fraction& f : expected) {
        if (!(widen(*value++) == *BigRational::make(f.p, f.q))) {
            return "wrong convergent";
        }
    }
    return fuzz::pass();
}

auto folding(const std::vector<std::int64_t>& a) -> fuzz::Verdict {
    const auto got = reconstruct(a);
    if (a.empty()) {
        return holds(!got && got == std::unexpected(MathError::domain_error), "value of nothing");
    }
    BigRational value = BigRational::from_int(a.back());
    bool all_fit = true;
    for (const std::int64_t v : a | std::views::reverse | std::views::drop(1)) {
        if (value.is_zero()) {
            return holds(!got, "divided by zero");
        }
        value = BigRational::from_int(v).add(*value.reciprocal());
        all_fit = all_fit && fits(value.numerator()) && fits(value.denominator());
    }
    if (!got) {
        return holds(got == std::unexpected(MathError::overflow) && !all_fit, "refused a value that fits");
    }
    return holds(widen(*got) == value, "wrong value");
}

auto round_trip(const Rational& r) -> fuzz::Verdict {
    const auto a = from_rational(r);
    if (!a || a->empty()) {
        return "no expansion";
    }
    if (std::ranges::any_of(*a | std::views::drop(1), [](std::int64_t v) { return v < 1; }) ||
        (a->size() > 1 && a->back() < 2)) {
        return "not the canonical form";
    }
    const auto back = reconstruct(*a);
    return holds(back && *back == r, std::format("{} does not come back", r.to_string()));
}

auto period(std::int64_t d) -> fuzz::Verdict {
    const auto got = quadratic_irrational_cf(d);
    std::int64_t root = d > 0 ? static_cast<std::int64_t>(std::sqrt(static_cast<double>(d))) : 0;
    while (root > 0 && integer(root) * integer(root) > integer(d)) {
        --root;
    }
    while (d > 0 && !(integer(root + 1) * integer(root + 1) > integer(d))) {
        ++root;
    }
    if (d <= 0 || integer(root) * integer(root) == integer(d)) {
        return holds(!got && got == std::unexpected(MathError::domain_error), "expanded a non-surd");
    }
    if (!got) {
        return holds(got == std::unexpected(MathError::not_implemented) && d > 1'000'000'000,
                     "refused a short period");
    }
    const auto& block = got->period;
    if (got->prefix != std::vector{root} || block.empty() || block.back() != 2 * root ||
        !std::ranges::equal(block | std::views::take(block.size() - 1),
                            block | std::views::reverse | std::views::drop(1))) {
        return "not of the form of a square root";
    }
    if (block.size() > 200) {
        return fuzz::pass();
    }
    // The convergent before the period closes solves x^2 - D y^2 = (-1)^length.
    std::vector<std::int64_t> a{root};
    a.append_range(block | std::views::take(block.size() - 1));
    const Fraction f = matrix_convergents(a).back();
    return holds(f.p * f.p - integer(d) * f.q * f.q == integer(block.size() % 2 == 0 ? 1 : -1),
                 std::format("Pell's equation fails for sqrt({})", d));
}

// f = b0 + a1 x / (1 + a2 x / (1 + ...)) as a series modulo x^n.
auto evaluate(const SeriesCF& cf, std::size_t n) -> std::vector<BigRational> {
    const auto reciprocal = [n](const std::vector<BigRational>& s) {  // s(0) == 1
        std::vector<BigRational> out(n);
        out.front() = BigRational::from_int(1);
        for (std::size_t k = 1; k < n; ++k) {
            BigRational sum;
            for (std::size_t j = 1; j <= k; ++j) {
                sum = sum.add(s.at(j).multiply(out.at(k - j)));
            }
            out.at(k) = sum.negate();
        }
        return out;
    };
    std::vector<BigRational> tail(n);
    tail.front() = BigRational::from_int(1);
    std::vector<BigRational> value(n);
    for (auto a = cf.a.rbegin(); a != cf.a.rend(); ++a) {
        const auto inverse = reciprocal(tail);
        value.assign(n, BigRational{});
        for (std::size_t k = 1; k < n; ++k) {
            value.at(k) = widen(*a).multiply(inverse.at(k - 1));
        }
        tail = value;
        tail.front() = BigRational::from_int(1);
    }
    value.front() = widen(cf.b0);
    return value;
}

auto expansion(const std::vector<Rational>& series) -> fuzz::Verdict {
    const auto cf = viskovatov(series);
    if (!cf) {
        return series.empty() ? holds(cf == std::unexpected(MathError::domain_error), "empty series")
                              : fuzz::skip();
    }
    const auto value = evaluate(*cf, series.size());
    auto got = value.begin();
    for (const Rational& c : series) {
        if (!(*got++ == widen(c))) {
            return "the C-fraction does not agree with the series";
        }
    }
    return fuzz::pass();
}

auto convergent_text(const std::vector<std::int64_t>& a) -> Result<std::vector<Rational>> {
    return convergents(a);
}

auto value_of(const std::vector<std::int64_t>& a) -> Result<Rational> { return reconstruct(a); }

auto period_of(std::int64_t d) -> Result<std::vector<std::int64_t>> {
    return quadratic_irrational_cf(d).transform([](const PeriodicCF& c) { return c.period; });
}

auto partials(const std::vector<Rational>& s) -> Result<std::vector<Rational>> {
    return viskovatov(s).transform([](const SeriesCF& c) { return c.a; });
}

}  // namespace

auto main() -> int {
    const auto quotient = fuzz::mixed(fuzz::integers(-5, 9), fuzz::coefficients(), 0.2);
    const auto quotients = fuzz::vectors_of(quotient, 0, 8);
    const auto longer = fuzz::vectors_of(fuzz::integers(1, 9), 0, 100);
    const auto radicand = fuzz::mixed(
        fuzz::integers(-3, 2000),
        fuzz::one_of(std::vector<std::int64_t>{
            1'000'000'007, 999'999'999'999'999'937, std::numeric_limits<std::int64_t>::max(),
            std::numeric_limits<std::int64_t>::min(), 4611686014132420609,
            4611686014132420610}),
        0.04);
    const auto series = fuzz::mixed(
        fuzz::vectors_of(fuzz::small_rationals(4), 0, 8),
        fuzz::vectors_of(fuzz::rationals(), 0, 8), 0.3);
    return fuzz::Suite("fuzz: nimblecas.contfrac")
        .function("from_rational", from_rational, fuzz::rationals())
        .function("convergents", convergent_text, fuzz::mixed(quotients, longer, 0.2))
        .function("reconstruct", value_of, fuzz::mixed(quotients, longer, 0.2))
        .function("quadratic_irrational_cf", period_of, radicand)
        .function("viskovatov", partials, series)
        .law("recurrence", recurrence, fuzz::mixed(quotients, longer, 0.2))
        .law("folding", folding, fuzz::mixed(quotients, longer, 0.2))
        .law("round_trip", round_trip, fuzz::rationals())
        .law("period", period, radicand)
        .law("expansion", expansion, series)
        .run();
}
