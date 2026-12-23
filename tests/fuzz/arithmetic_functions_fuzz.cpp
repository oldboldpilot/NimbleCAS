// Fuzz tests for nimblecas.arithmetic_functions (Code Policy Rule 76).
// The laws are sums over divisors, sums from the definitions, Ramanujan's congruence for tau modulo 691, and the
// functions of nimblecas.integers and nimblecas.diophantine.
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.integers;
import nimblecas.diophantine;
import nimblecas.arithmetic_functions;
import nimblecas.fuzz;

using namespace nimblecas;

namespace {

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto get(const Result<BigInt>& v) -> BigInt { return v.value_or(big(-987654321)); }
auto holds(bool ok, std::string_view what) -> fuzz::Verdict { return ok ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
// The first of two verdicts that is a failure; one that passes counts before one that had nothing to compare.
auto both(const fuzz::Verdict& a, const fuzz::Verdict& b) -> fuzz::Verdict {
    const auto skipped = fuzz::skip();
    return a && a != skipped ? a : b && b != skipped ? b : a ? b : a;
}

auto divisors(std::int64_t k, std::int64_t m) -> fuzz::Verdict {
    const BigInt n = big(m);
    BigInt jordan;
    BigInt factors;
    BigInt product = big(1);
    for (const BigInt& d : integers::all_divisors(n).value_or(std::vector<BigInt>{})) {
        jordan = jordan + get(jordan_totient(k, d));
        factors = factors + get(ordered_factor_count(k, d));
        product = product * get(mangoldt_base(d));
    }
    const auto first = holds(jordan == n.pow(static_cast<std::uint64_t>(k)) && jordan_totient(1, n) == integers::totient(n), "J_k");
    const auto second = holds(factors == get(ordered_factor_count(k + 1, n)) && ordered_factor_count(2, n) == integers::divisor_sigma(n, 0), "d_k");
    const PrimeFactorCount c = prime_factor_count(n).value_or(PrimeFactorCount{-1, -1});
    const int sign = c.with_multiplicity % 2 == 0 ? 1 : -1;
    const int mu = c.distinct == c.with_multiplicity ? sign : 0;
    return both(both(first, second), holds(product == n && integers::liouville(n) == sign && integers::moebius(n) == mu, "Lambda, nu"));
}
auto power_sums(std::int64_t k, std::int64_t n) -> fuzz::Verdict {
    BigInt sum;
    for (std::int64_t m = 1; m <= n; ++m) {
        sum = std::gcd(m, n) == 1 ? sum + big(m).pow(static_cast<std::uint64_t>(k)) : sum;
    }
    return holds(get(coprime_power_sum(k, big(n))) == sum, "the sum");
}
auto squares(std::int64_t k, std::int64_t n) -> fuzz::Verdict {
    BigInt sum = get(squares_representation_count(k, n));
    for (std::int64_t j = 1; j * j <= n; ++j) {
        sum = sum + get(squares_representation_count(k, n - j * j)) * big(2);
    }
    const bool known = n == 0 || (squares_representation_count(2, n) == diophantine::two_squares_count(big(n)) && squares_representation_count(4, n) == diophantine::four_squares_count(big(n)));
    return holds(known && sum == get(squares_representation_count(k + 1, n)), "r_(k + 1)");
}
auto tau(std::int64_t m, std::int64_t n) -> fuzz::Verdict {
    const BigInt t = get(ramanujan_tau(n));
    const auto congruent = (t - get(integers::divisor_sigma(big(n), 11))).mod(big(691)).value_or(big(1));
    // sum over d | (m, n) of d^11 tau(m n / d^2) = tau(m) tau(n) (Hecke).
    BigInt sum;
    const std::int64_t shared = std::gcd(m, n);
    for (std::int64_t d = 1; d <= shared; ++d) {
        sum = shared % d == 0 ? sum + big(d).pow(11) * get(ramanujan_tau(m * n / (d * d))) : sum;
    }
    return both(holds(congruent.is_zero(), "modulo 691"), holds(sum == t * get(ramanujan_tau(m)), "Hecke"));
}
auto dedekind(std::int64_t h, std::int64_t k, std::int64_t times) -> fuzz::Verdict {
    // sum of ((r / k)) ((h r / k)), in units of 1 / (4 k^2).
    BigInt sum;
    const auto saw = [&](std::int64_t a) {
        const std::int64_t rest = ((a % k) + k) % k;
        return rest == 0 ? std::int64_t{0} : 2 * rest - k;
    };
    for (std::int64_t r = 1; r < k; ++r) {
        sum = sum + big(saw(r)) * big(saw(h * r));
    }
    const auto want = BigRational::make(sum, big(4 * k * k));
    const auto got = dedekind_sum(big(h), big(k));
    return holds(got && got == want && got == dedekind_sum(big(h * times), big(k * times)), "the sum");
}

}  // namespace

auto main() -> int {
    const auto power = fuzz::integers(0, 6);
    const auto n = fuzz::mixed(fuzz::integers(1, 400), fuzz::integers(1, 5'000'000), 0.5);
    const auto any = fuzz::mixed(fuzz::integers(-3, 60), fuzz::integers(std::numeric_limits<std::int64_t>::min(), std::numeric_limits<std::int64_t>::max()), 0.3);
    return fuzz::Suite("fuzz: nimblecas.arithmetic_functions", 60)
        .function("jordan_totient", divisors, power, n)
        .function("ordered_factor_count", divisors, power, n)
        .function("mangoldt_base", divisors, power, n)
        .function("prime_factor_count", divisors, power, n)
        .function("coprime_power_sum", power_sums, fuzz::integers(0, 12), fuzz::integers(1, 500))
        .function("squares_representation_count", squares, fuzz::integers(0, 9), fuzz::integers(0, 150))
        .function("ramanujan_tau", tau, fuzz::integers(1, 40), fuzz::integers(1, 400))
        .function("dedekind_sum", dedekind, fuzz::integers(-300, 300), fuzz::integers(1, 200), fuzz::integers(1, 9))
        .function("jordan_totient", [](std::int64_t k, std::int64_t v) { return jordan_totient(k, big(v)); }, any, any)
        .function("coprime_power_sum", [](std::int64_t k, std::int64_t v) { return coprime_power_sum(k, big(v)); }, any, any)
        .function("ordered_factor_count", [](std::int64_t k, std::int64_t v) { return ordered_factor_count(k, big(v)); }, any, any)
        .function("prime_factor_count", [](std::int64_t v) { return prime_factor_count(big(v)); }, any)
        .function("squares_representation_count", squares_representation_count, any, any)
        .function("ramanujan_tau", ramanujan_tau, any)
        .function("dedekind_sum", [](std::int64_t h, std::int64_t k) { return dedekind_sum(big(h), big(k)); }, any, any)
        .run();
}
