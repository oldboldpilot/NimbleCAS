// Fuzz tests for nimblecas.bigcombinatorics (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are identities the module does not compute by: x^n expanded over the Stirling
// numbers of both kinds, Worpitzky's identity for the Eulerian numbers, the binomial sum for
// the secant numbers, a coin-change count for partitions, and for small n plain enumeration.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigcombinatorics;
import nimblecas.fuzz;
import nimblecas.fuzz_exact;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

auto is(const Result<BigInt>& r, const BigInt& truth) -> bool { return r && *r == truth; }

auto failed(const Result<BigInt>& r, MathError error) -> bool { return !r && r.error() == error; }

auto product(std::int64_t first, std::int64_t step, std::int64_t terms) -> BigInt {
    BigInt out = big(1);
    for (std::int64_t i = 0; i < terms; ++i) {
        out = out.multiply(big(first).add(big(step).multiply(big(i))));
    }
    return out;
}

auto choose(std::int64_t n, std::int64_t k) -> BigInt {
    if (k < 0 || k > n) {
        return big(0);
    }
    return product(n, -1, k).divmod(product(1, 1, k))->first;
}

auto products(std::int64_t n, std::int64_t k) -> fuzz::Verdict {
    const auto terms = std::max<std::int64_t>(k, 0);
    if (!(is(falling_factorial(n, terms), product(n, -1, terms)) &&
          is(rising_factorial(n, terms), product(n, 1, terms)))) {
        return "falling or rising factorial";
    }
    const auto d = MathError::domain_error;
    if (k < 0 && !(failed(falling_factorial(n, k), d) && failed(rising_factorial(n, k), d))) {
        return "a negative count was accepted";
    }
    if (n < 0) {
        const auto twice = double_factorial(n);
        return holds(failed(factorial(n), d) && failed(binomial(n, k), d) &&
                         failed(catalan(n), d) && failed(fibonacci(n), d) &&
                         failed(lucas(n), d) && failed(subfactorial(n), d) &&
                         (n == -1 ? is(twice, big(1)) : failed(twice, d)),
                     "a negative n was accepted");
    }
    if (n > 200) {
        return fuzz::pass();
    }
    BigInt before = big(1);  // F(-1)
    BigInt f = big(0);
    for (std::int64_t i = 0; i < n; ++i) {
        before = std::exchange(f, f.add(before));
    }
    BigInt derangements = big(0);
    for (std::int64_t i = 0; i <= n; ++i) {
        const auto term = product(n, -1, n - i);
        derangements = i % 2 == 0 ? derangements.add(term) : derangements.subtract(term);
    }
    const auto double_terms = (n + 1) / 2;
    return holds(is(factorial(n), product(1, 1, n)) && is(binomial(n, k), choose(n, k)) &&
                     is(catalan(n), choose(2 * n, n).subtract(choose(2 * n, n + 1))) &&
                     is(fibonacci(n), f) && is(lucas(n), f.add(before).add(before)) &&
                     is(subfactorial(n), derangements) &&
                     is(double_factorial(n), product(n, -2, double_terms)),
                 "a sequence value");
}

auto multinomials(const std::vector<std::int64_t>& ks) -> fuzz::Verdict {
    const auto r = multinomial(ks);
    if (std::ranges::any_of(ks, [](std::int64_t k) { return k < 0; })) {
        return holds(failed(r, MathError::domain_error), "a negative multiplicity");
    }
    BigInt out = big(1);
    std::int64_t total = 0;
    for (const std::int64_t k : ks) {
        total += k;
        out = out.multiply(choose(total, k));
    }
    return holds(is(r, out), "multinomial");
}

auto expansions(std::int64_t n, std::int64_t x) -> fuzz::Verdict {
    BigInt falling = big(0);
    BigInt powers = big(0);
    BigInt worpitzky = big(0);
    BigInt parts = big(0);
    for (std::int64_t k = 0; k <= n; ++k) {
        const auto second = stirling_second(n, k);
        const auto first = stirling_first_unsigned(n, k);
        const auto eulerian = eulerian_number(n, k);
        if (!second || !first || !eulerian) {
            return "a triangle entry was refused";
        }
        falling = falling.add(second->multiply(product(x, -1, k)));
        powers = powers.add(first->multiply(big(x).pow(static_cast<std::uint64_t>(k))));
        // C(x + k, n) as a polynomial in x, so a negative top is not zero.
        const auto binomial_of_x = product(x + k, -1, n).divmod(product(1, 1, n))->first;
        worpitzky = worpitzky.add(eulerian->multiply(binomial_of_x));
        parts = parts.add(*second);
    }
    const auto power = big(x).pow(static_cast<std::uint64_t>(n));
    const auto zero = big(0);
    return holds(falling == power && powers == product(x, 1, n) && worpitzky == power &&
                     is(bell(n), parts) && is(stirling_second(n, n + 1), zero) &&
                     is(stirling_first_unsigned(n, n + 2), zero) &&
                     is(eulerian_number(n, n), n == 0 ? big(1) : zero),
                 "an expansion identity");
}

auto secant_and_partitions(std::int64_t n) -> fuzz::Verdict {
    if (n < 0) {
        const auto d = MathError::domain_error;
        return holds(failed(euler_number(n), d) && failed(partition_count(n), d) &&
                         failed(bell(n), d) && failed(stirling_second(n, 1), d) &&
                         failed(stirling_first_unsigned(1, n), d) &&
                         failed(eulerian_number(n, 0), d),
                     "a negative argument was accepted");
    }
    BigInt sum = big(0);
    for (std::int64_t i = 0; i <= n; i += 2) {
        const auto e = euler_number(i);
        if (!e || !is(euler_number(i + 1), big(0))) {
            return "euler_number";
        }
        sum = sum.add(e->multiply(choose(n - n % 2, i)));
    }
    if (sum != big(n < 2 ? 1 : 0)) {
        return "the secant numbers do not satisfy their recurrence";
    }
    std::vector<BigInt> ways(static_cast<std::size_t>(n) + 1, big(0));
    ways.front() = big(1);
    for (std::int64_t part = 1; part <= n; ++part) {
        auto target = ways.begin() + static_cast<std::ptrdiff_t>(part);
        for (auto source = ways.begin(); target != ways.end(); ++target, ++source) {
            *target = target->add(*source);
        }
    }
    return holds(is(partition_count(n), ways.back()), "partition_count");
}

// Every permutation of n <= 7 things, counted by cycles, ascents and fixed points.
auto enumeration(std::int64_t n, std::int64_t k) -> fuzz::Verdict {
    std::vector<std::size_t> p(static_cast<std::size_t>(n));
    std::iota(p.begin(), p.end(), std::size_t{0});
    std::int64_t cycles = 0;
    std::int64_t ascents = 0;
    std::int64_t deranged = 0;
    do {
        std::vector<bool> seen(p.size(), false);
        std::int64_t count = 0;
        for (std::size_t i = 0; i < p.size(); ++i) {
            if (seen.at(i)) {
                continue;
            }
            ++count;
            for (std::size_t j = i; !seen.at(j); j = p.at(j)) {
                seen.at(j) = true;
            }
        }
        std::int64_t up = 0;
        std::int64_t fixed = 0;
        std::size_t index = 0;
        for (auto it = p.begin(); it != p.end(); ++it) {
            up += std::next(it) != p.end() && *it < *std::next(it) ? 1 : 0;
            fixed += *it == index++ ? 1 : 0;
        }
        cycles += count == k ? 1 : 0;
        ascents += up == k ? 1 : 0;
        deranged += fixed == 0 ? 1 : 0;
    } while (std::ranges::next_permutation(p).found);
    return holds(is(stirling_first_unsigned(n, k), big(cycles)) &&
                     is(eulerian_number(n, k), big(ascents)) &&
                     is(subfactorial(n), big(deranged)),
                 "a count differs from enumeration");
}

// Arguments whose value could never be held are refused at once; the cheap ones are answered.
auto huge(std::int64_t n) -> fuzz::Verdict {
    const auto o = MathError::overflow;
    const std::array<std::int64_t, 2> ks{n, 1};
    const auto pairs = big(n).multiply(big(n - 1)).divmod(big(2))->first;
    return holds(
        failed(factorial(n), o) && failed(catalan(n), o) && failed(double_factorial(n), o) &&
            failed(fibonacci(n), o) && failed(lucas(n), o) && failed(subfactorial(n), o) &&
            failed(partition_count(n), o) && failed(bell(n), o) &&
            failed(multinomial(ks), o) && failed(binomial(n, n / 2), o) &&
            failed(falling_factorial(n, n), o) && failed(rising_factorial(n, n), o) &&
            failed(stirling_second(n, n / 2), o) && failed(stirling_first_unsigned(n, 1), o) &&
            failed(eulerian_number(n, 1), o) && failed(euler_number(n & ~std::int64_t{1}), o) &&
            is(euler_number(n | 1), big(0)) && is(binomial(n, 2), pairs) &&
            is(binomial(n, n - 2), pairs) && is(falling_factorial(n, 2), pairs.add(pairs)) &&
            is(falling_factorial(5, n), big(0)) && is(rising_factorial(-5, n), big(0)) &&
            is(stirling_second(n, n), big(1)) && is(stirling_second(n, 0), big(0)) &&
            is(stirling_first_unsigned(3, n), big(0)) && is(eulerian_number(n, 0), big(1)) &&
            is(eulerian_number(n, n), big(0)),
        "a huge argument");
}

// The ends of int64: factors past them are formed exactly.
auto ends(std::int64_t n, std::int64_t k) -> fuzz::Verdict {
    return holds(is(falling_factorial(n, k), product(n, -1, k)) &&
                     is(rising_factorial(n, k), product(n, 1, k)),
                 "a factor wrapped");
}

}  // namespace

auto main() -> int {
    const auto any = fuzz::coefficients();
    const auto n = fuzz::integers(-3, 80);
    const auto small = fuzz::integers(-2, 40);
    const auto k = fuzz::integers(-3, 12);
    constexpr auto low = std::numeric_limits<std::int64_t>::min();
    constexpr auto high = std::numeric_limits<std::int64_t>::max();
    return fuzz::Suite("fuzz: nimblecas.bigcombinatorics", 200)
        .function("factorial", factorial, any)
        .function("binomial", binomial, n, any)
        .function("multinomial",
                  [](const std::vector<std::int64_t>& v) { return multinomial(v); },
                  fuzz::vectors_of(n, 0, 5))
        .function("catalan", catalan, any)
        .function("falling_factorial", falling_factorial, any, k)
        .function("rising_factorial", rising_factorial, any, k)
        .function("double_factorial", double_factorial, any)
        .function("fibonacci", fibonacci, any)
        .function("lucas", lucas, any)
        .function("stirling_second", stirling_second, small, small)
        .function("stirling_first_unsigned", stirling_first_unsigned, small, small)
        .function("bell", bell, small)
        .function("partition_count", partition_count, small)
        .function("euler_number", euler_number, small)
        .function("subfactorial", subfactorial, any)
        .function("eulerian_number", eulerian_number, small, small)
        .law("products", products, fuzz::integers(-3, 200), fuzz::integers(-2, 40))
        .law("multinomials", multinomials, fuzz::vectors_of(fuzz::integers(-1, 25), 0, 5))
        .law("expansions", expansions, fuzz::integers(0, 40), fuzz::integers(-6, 9))
        .law("secant_and_partitions", secant_and_partitions, fuzz::integers(-2, 60))
        .law("enumeration", enumeration, fuzz::integers(0, 6), fuzz::integers(0, 7))
        .law("huge", huge,
             fuzz::one_of(std::vector<std::int64_t>{std::int64_t{1} << 31, std::int64_t{1} << 40,
                                                    high}))
        .law("ends", ends,
             fuzz::one_of(std::vector<std::int64_t>{low, low + 1, low + 7, high - 7, high - 1,
                                                    high}),
             fuzz::integers(0, 9))
        .run();
}
