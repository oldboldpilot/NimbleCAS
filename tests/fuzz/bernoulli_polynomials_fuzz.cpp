// Fuzz tests for nimblecas.bernoulli_polynomials (Code Policy Rule 76).
// The laws are the difference equations, derivatives and sums of DLMF 24.4 and 24.16, and the same polynomials from
// nimblecas.umbral.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.bigpowerseries;
import nimblecas.bigcombinatorics;
import nimblecas.diophantine;
import nimblecas.umbral;
import nimblecas.bernoulli_polynomials;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

using Q = BigRational;
using Poly = BigRationalPoly;

auto num(std::int64_t v) -> Q { return Q::from_int(v); }
auto twelfth(std::int64_t v) -> Q { return Q::make(BigInt::from_i64(v), BigInt::from_i64(12)).value_or(Q{}); }
auto at(const Result<Poly>& p, const Q& x) -> Q { return p.and_then([&](const Poly& f) { return f.evaluate(x); }).value_or(num(-987654321)); }
auto power(const Q& x, std::int64_t n) -> Q {
    Q out = num(1);
    for (std::int64_t k = 0; k < n; ++k) {
        out = out.multiply(x);
    }
    return out;
}
auto holds(bool ok, std::string_view what) -> fuzz::Verdict { return ok ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
// The first of two verdicts that is a failure; one that passes counts before one that had nothing to compare.
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}
auto listed(const Result<Poly>& p) -> Result<std::vector<Q>> {
    return p.transform([](const Poly& f) { return f.coefficients() | std::ranges::to<std::vector>(); });
}
auto same_as(const Result<ShefferSequence>& s, const Result<Poly>& p, std::int64_t n) -> bool {
    const auto all = s.and_then([](const auto& v) { return v.polynomials(); });
    return all && p && std::ranges::next(all->begin(), n)->is_equal(*p);
}

// f(x + 1) -+ f(x), with the order l - 1 on the right.
auto steps(std::int64_t n, std::int64_t l, std::int64_t point) -> fuzz::Verdict {
    const Q x = twelfth(point);
    const Q next = x.add(num(1));
    const auto b = n == 0 ? Q{} : at(generalized_bernoulli_polynomial(n - 1, l - 1), x).multiply(num(n));
    const auto first = holds(at(generalized_bernoulli_polynomial(n, l), next).subtract(at(generalized_bernoulli_polynomial(n, l), x)) == b, "B^(l)(x + 1) - B^(l)(x)");
    const auto second = holds(at(generalized_euler_polynomial(n, l), next).add(at(generalized_euler_polynomial(n, l), x)) == at(generalized_euler_polynomial(n, l - 1), x).multiply(num(2)), "E^(l)(x + 1) + E^(l)(x)");
    return both(both(first, second), holds(at(generalized_bernoulli_polynomial(n, 0), x) == power(x, n) && at(generalized_euler_polynomial(n, 0), x) == power(x, n), "l = 0"));
}
auto single(std::int64_t n, std::int64_t point) -> fuzz::Verdict {
    const Q x = twelfth(point);
    const auto b = holds(at(bernoulli_polynomial(n), x) == at(generalized_bernoulli_polynomial(n, 1), x) && same_as(bernoulli_sequence(static_cast<std::size_t>(n) + 2), bernoulli_polynomial(n), n), "B_n");
    const auto e = holds(at(euler_polynomial(n), x) == at(generalized_euler_polynomial(n, 1), x) && same_as(euler_sequence(static_cast<std::size_t>(n) + 2), euler_polynomial(n), n), "E_n");
    // E_n = 2^n E_n(1/2), and B_n(0).
    const Q number = at(euler_polynomial(n), twelfth(6)).multiply(power(num(2), n));
    const auto all = bernoulli_numbers(n);
    if (all.transform([](const std::vector<Q>& v) { return v.back(); }) != bernoulli_number(n) || all.transform([](const std::vector<Q>& v) { return std::ssize(v); }) != static_cast<std::ptrdiff_t>(n) + 1) {
        return "the list of numbers";
    }
    return both(both(b, e), holds(bernoulli_number(n) == at(bernoulli_polynomial(n), Q{}) && Q::from_bigint(euler_number(n).value_or(BigInt::from_i64(7))) == number, "the numbers"));
}
auto periodic(std::int64_t n, std::int64_t point, std::int64_t whole) -> fuzz::Verdict {
    const Q x = twelfth(point);
    const Q moved = x.add(num(whole));
    const auto turned = periodic_euler(n, moved).transform([&](const Q& v) { return whole % 2 == 0 ? v : v.negate(); });
    const bool inside = point < 0 || point >= 12 || (periodic_bernoulli(n, x) == at(bernoulli_polynomial(n), x) && periodic_euler(n, x) == at(euler_polynomial(n), x));
    return holds(periodic_bernoulli(n, moved) == periodic_bernoulli(n, x) && turned == periodic_euler(n, x) && inside, "the period");
}
// T_(2k-1) = |G_(2k)| 2^(2k-2) / k, and the convolution of tan' = 1 + tan^2.
auto numbers(std::int64_t n) -> fuzz::Verdict {
    const auto tangent = [](std::int64_t k) { return tangent_number(k).value_or(BigInt::from_i64(-7)); };
    BigInt sum;
    for (std::int64_t k = 0; k <= n; ++k) {
        sum = sum + binomial(n, k).value_or(BigInt{}) * tangent(k) * tangent(n - k);
    }
    const auto first = holds(tangent(n + 1) == (n == 0 ? sum + BigInt::from_i64(1) : sum), "tan' = 1 + tan^2");
    if (n == 0) {
        return first;
    }
    const auto g = genocchi_number(2 * n).value_or(BigInt{}).abs() * BigInt::from_i64(4).pow(static_cast<std::uint64_t>(n - 1));
    return both(first, holds(tangent(2 * n - 1) * BigInt::from_i64(n) == g, "Genocchi"));
}
auto power_sum(std::int64_t n, std::int64_t m) -> fuzz::Verdict {
    const auto s = power_sum_polynomial(n);
    return holds(at(s, Q{}).is_zero() && at(s, num(m)).subtract(at(s, num(m - 1))) == power(num(m), n), "S(m) - S(m - 1)");
}
// The principal character modulo a prime p has (1 - p^(n-1)) B_n, B_1 = 1/2 there; and the parity.
auto character(std::int64_t n, std::int64_t which, std::int64_t modulus, std::int64_t index) -> fuzz::Verdict {
    const std::int64_t p = std::array{2, 3, 5, 7, 11}.at(static_cast<std::size_t>(which));
    const auto principal = diophantine::dirichlet_character(static_cast<std::uint64_t>(p), 0).and_then([&](const auto& chi) { return character_bernoulli_number(n, chi); });
    const Q b = bernoulli_number(n).transform([&](const Q& v) { return n == 1 ? v.negate() : v; }).value_or(Q{});
    const Q want = b.multiply(num(1).subtract(n == 0 ? Q::make(BigInt::from_i64(1), BigInt::from_i64(p)).value_or(Q{}) : power(num(p), n - 1)));
    const auto first = principal.transform([&](const CyclotomicRational& v) { return Q::make(v.numerator.coefficients.front(), v.denominator).value_or(Q{}) == want; });
    const auto chi = diophantine::dirichlet_character(static_cast<std::uint64_t>(modulus), static_cast<std::uint64_t>(index));
    if (!chi || modulus < 3) {
        return holds(first.value_or(false), "a principal character");
    }
    const bool odd = chi->exponents.back().value_or(0) != 0;
    const auto value = character_bernoulli_number(n, *chi);
    const bool zero = value.transform([](const CyclotomicRational& v) { return std::ranges::all_of(v.numerator.coefficients, &BigInt::is_zero); }).value_or(false);
    return both(holds(first.value_or(false), "a principal character"), holds(value && ((n % 2 != 0) == odd || zero), "the parity"));
}

}  // namespace

auto main() -> int {
    const auto degree = fuzz::integers(0, 14);
    const auto point = fuzz::integers(-60, 60);
    const auto any = fuzz::mixed(fuzz::integers(-3, 30), fuzz::integers(std::numeric_limits<std::int64_t>::min(), std::numeric_limits<std::int64_t>::max()), 0.3);
    return fuzz::Suite("fuzz: nimblecas.bernoulli_polynomials", 80)
        .function("generalized_bernoulli_polynomial", steps, degree, fuzz::integers(-6, 6), point)
        .function("generalized_euler_polynomial", steps, degree, fuzz::integers(-6, 6), point)
        .function("bernoulli_polynomial", single, fuzz::integers(0, 9), point)
        .function("euler_polynomial", single, fuzz::integers(0, 9), point)
        .function("bernoulli_numbers", single, fuzz::integers(0, 30), point)
        .function("bernoulli_number", single, fuzz::integers(0, 9), point)
        .function("periodic_bernoulli", periodic, degree, point, fuzz::integers(-9, 9))
        .function("periodic_euler", periodic, degree, point, fuzz::integers(-9, 9))
        .function("genocchi_number", numbers, fuzz::integers(0, 30))
        .function("tangent_number", numbers, fuzz::integers(0, 30))
        .function("power_sum_polynomial", power_sum, fuzz::integers(0, 30), point)
        .function("character_bernoulli_number", character, degree, fuzz::integers(0, 4), fuzz::integers(1, 40), fuzz::integers(0, 12))
        .function("bernoulli_polynomial", [](std::int64_t n) { return listed(bernoulli_polynomial(n)); }, any)
        .function("euler_polynomial", [](std::int64_t n) { return listed(euler_polynomial(n)); }, any)
        .function("generalized_bernoulli_polynomial", [](std::int64_t n, std::int64_t l) { return listed(generalized_bernoulli_polynomial(n, l)); }, any, any)
        .function("generalized_euler_polynomial", [](std::int64_t n, std::int64_t l) { return listed(generalized_euler_polynomial(n, l)); }, any, any)
        .function("periodic_euler", [](std::int64_t n, std::int64_t x) { return periodic_euler(n, twelfth(x)); }, any, any)
        .function("power_sum_polynomial", [](std::int64_t n) { return listed(power_sum_polynomial(n)); }, any)
        .function("tangent_number", tangent_number, any)
        .run();
}
