// Fuzz tests for nimblecas.arithmetic_algorithms (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Long numbers of random words, with runs of zeros and ones among them, are multiplied, divided and
// converted by the fast methods and by those of BigInt. Every number system is checked by its value
// and by the rule that makes the form unique.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.fuzz;
import nimblecas.arithmetic_algorithms;

using namespace nimblecas;
using namespace nimblecas::arithmetic;

namespace {

using i64 = std::int64_t;
using u64 = std::uint64_t;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}
auto big(i64 x) -> BigInt { return BigInt::from_i64(x); }
// A number of so many words. Stretches of 0 and of 2^32 - 1 make long carries.
auto number(u64 seed, i64 words, bool negative) -> BigInt {
    std::mt19937_64 engine(seed);
    std::vector<std::uint32_t> limbs;
    while (std::ssize(limbs) < words) {
        const u64 kind = engine() % 4;
        const std::size_t length = kind < 2 ? 1 : engine() % 40 + 1;
        for (std::size_t i = 0; i < length && std::ssize(limbs) < words; ++i) {
            limbs.push_back(kind == 2 ? 0 : kind == 3 ? 0xFFFFFFFF : static_cast<std::uint32_t>(engine()));
        }
    }
    return BigInt::from_limbs(std::move(limbs), negative);
}

auto limbs(u64 seed, i64 words, bool negative) -> fuzz::Verdict {
    const BigInt n = number(seed, words, negative);
    BigInt value;
    for (const std::uint32_t w : n.limbs() | std::views::reverse) {
        value = value.multiply(big(1LL << 32)).add(big(w));
    }
    auto padded = n.limbs();
    padded.push_back(0);
    return holds((n.is_negative() ? value.negate() : value) == n && BigInt::from_limbs(padded, negative) == n && !BigInt::from_limbs({0, 0}, true).is_negative(), "limbs");
}
auto products(u64 seed, i64 m, i64 n, bool negative) -> fuzz::Verdict {
    const BigInt a = number(seed, m, negative);
    const BigInt b = number(seed + 1, n, seed % 2 == 0);
    const BigInt want = a.multiply(b);
    return holds(karatsuba_multiply(a, b) == want && transform_multiply(a, b) == want && toom_multiply(a, b) == want && fast_multiply(b, a) == want, "product");
}
auto quotients(u64 seed, i64 m, i64 n, bool negative) -> fuzz::Verdict {
    const BigInt b = number(seed + 1, n, seed % 2 == 0);
    // Often a multiple of the divisor, or one less.
    const BigInt any = number(seed, m, negative);
    const BigInt a = seed % 3 == 0 ? any : b.multiply(any).subtract(big(static_cast<i64>(seed % 3) - 1));
    const auto got = newton_divmod(a, b);
    if (b.is_zero()) {
        return holds(got.error_or(MathError::overflow) == MathError::division_by_zero && !fast_divmod(a, b), "division by zero");
    }
    return holds(got == a.divmod(b) && fast_divmod(a, b) == got, "quotient");
}
// A common factor and cofactors, or neighbours in a sequence with small quotients.
auto divisors(u64 seed, i64 m, i64 n, i64 common, i64 twos) -> fuzz::Verdict {
    const BigInt factor = number(seed + 2, common, false).multiply(big(2).pow(static_cast<u64>(twos)));
    BigInt a = number(seed, m, seed % 2 == 0);
    BigInt b = number(seed + 1, n, seed % 4 < 2);
    for (u64 i = 0; i < seed % 97; ++i) {
        a = std::exchange(b, a.add(b.multiply(big(static_cast<i64>(1 + (seed >> i % 60) % 3)))));
    }
    a = a.multiply(factor);
    b = b.multiply(factor);
    const BigInt want = BigInt::gcd(a, b);
    return holds(binary_gcd(a, b) == want && lehmer_gcd(a, b) == want && lehmer_gcd(b, a) == want, "greatest common divisor");
}
auto bases(u64 seed, i64 words, std::uint32_t base) -> fuzz::Verdict {
    const BigInt n = number(seed, words, false);
    const auto digits = to_base(n, base);
    if (base < 2) {
        return holds(!digits && !from_base({}, base), "accepted a base below 2");
    }
    if (!digits || (!digits->empty() && digits->back() == 0) || std::ranges::any_of(*digits, [&](std::uint32_t d) { return d >= base; })) {
        return "digits";
    }
    BigInt value;
    for (const std::uint32_t d : words < 40 ? *digits | std::views::reverse | std::ranges::to<Digits>() : Digits{}) {
        value = value.multiply(big(base)).add(big(d));
    }
    if (words < 40 && value != n) {
        return "value";
    }
    auto wrong = *digits;
    wrong.push_back(base);
    return holds(from_base(*digits, base) == n && !from_base(wrong, base) && (n.is_zero() || !to_base(n.negate(), base)), "not inverse");
}
auto decimals(u64 seed, i64 words, bool negative) -> fuzz::Verdict {
    const BigInt n = number(seed, words, negative);
    const std::string text = to_decimal(n);
    return holds(text == n.to_string() && from_decimal(text) == n, "decimal text");
}
auto texts(const std::string& text) -> fuzz::Verdict { return holds(from_decimal(text) == BigInt::from_string(text), "not as BigInt reads it"); }

// ---- Number systems ------------------------------------------------------------------------------

auto systems(u64 seed, i64 words, bool negative, i64 b) -> fuzz::Verdict {
    const BigInt n = number(seed, words, negative);
    const auto no_zero = [](const SignedDigits& d) { return d.empty() || d.back() != 0; };
    const auto within = [](const SignedDigits& d, i64 low, i64 high) { return std::ranges::all_of(d, [&](i64 x) { return x >= low && x <= high; }); };
    const i64 odd = 2 * b + 1;
    const auto balanced = to_balanced(n, odd);
    if (!balanced) { return "to_balanced gives an error"; }
    if (evaluate_digits(*balanced, big(odd)) != n || !no_zero(*balanced) || !within(*balanced, -b, b) || to_balanced(n, 2 * b)) {
        return "balanced";
    }
    const auto negabase = to_negative_base(n, b + 1);
    if (!negabase) { return "to_negative_base gives an error"; }
    if (evaluate_digits(*negabase, big(-b - 1)) != n || !no_zero(*negabase) || !within(*negabase, 0, b) || to_negative_base(n, 1)) {
        return "negative base";
    }
    const auto sparse = nonadjacent_form(n);
    if (evaluate_digits(sparse, big(2)) != n || !no_zero(sparse) || !within(sparse, -1, 1) || !std::ranges::all_of(sparse | std::views::pairwise, [](const auto& p) { return std::get<0>(p) * std::get<1>(p) == 0; })) {
        return "nonadjacent";
    }
    const auto factorial = to_factorial_base(n);
    const auto fibonacci = to_fibonacci_base(n);
    if (n.is_negative()) {
        return holds(!factorial && !fibonacci, "accepted a negative number");
    }
    BigInt value;
    BigInt weight = big(1);
    for (std::size_t i = 0; i < factorial->size(); ++i) {
        weight = weight.multiply(big(static_cast<i64>(i) + 1));
        value = value.add(weight.multiply(BigInt::from_u64(factorial->at(i))));
        if (factorial->at(i) > i + 1) {
            return "factorial digit";
        }
    }
    if (value != n || from_factorial_base(*factorial) != n || (!factorial->empty() && factorial->back() == 0) || from_factorial_base(std::vector<u64>{2})) {
        return "factorial";
    }
    std::vector<BigInt> f{big(0), big(1)};
    BigInt sum;
    for (const std::size_t k : *fibonacci | std::views::reverse) {
        while (f.size() <= k) {
            f.push_back(f.back().add(f.at(f.size() - 2)));
        }
        sum = sum.add(f.at(k));
    }
    return holds(sum == n && (fibonacci->empty() || fibonacci->back() >= 2) && std::ranges::all_of(*fibonacci | std::views::pairwise, [](const auto& p) { return std::get<0>(p) >= std::get<1>(p) + 2; }), "Fibonacci");
}
auto mixed(const std::vector<i64>& raw, i64 n) -> fuzz::Verdict {
    const auto radices = raw | std::views::transform(big) | std::ranges::to<std::vector<BigInt>>();
    const i64 product = std::ranges::fold_left(raw, i64{1}, std::multiplies{});
    const auto digits = to_mixed_radix(big(n), radices);
    if (digits.has_value() != (n >= 0 && !std::ranges::contains(raw, 0) && n < product)) {
        return "range misjudged";
    }
    if (!digits) {
        return fuzz::pass();
    }
    i64 value = 0;
    i64 weight = 1;
    for (std::size_t i = 0; i < raw.size(); ++i) {
        value += weight * std::stoll(digits->at(i).to_string());
        weight *= raw[i];
    }
    auto wrong = *digits;
    if (!wrong.empty()) {
        wrong.back() = radices.back();
    }
    return holds(value == n && from_mixed_radix(*digits, radices) == big(n) && (wrong.empty() || !from_mixed_radix(wrong, radices)), "mixed radix");
}

// ---- Residues ------------------------------------------------------------------------------------

auto residues(const std::vector<i64>& raw, i64 n) -> fuzz::Verdict {
    const auto moduli = raw | std::views::transform(big) | std::ranges::to<std::vector<BigInt>>();
    i64 product = 1;
    bool coprime = true;
    for (const i64 m : raw) {
        coprime = coprime && m > 0 && std::gcd(product, m) == 1;
        product *= std::max<i64>(m, 1);
    }
    const auto r = residues_of(big(n), moduli);
    if (std::ranges::contains(raw, 0)) {
        return holds(!r, "accepted the modulus 0");
    }
    for (std::size_t i = 0; i < raw.size(); ++i) {
        if (r->at(i) != big((n % raw[i] + raw[i]) % raw[i])) {
            return "residue";
        }
    }
    const auto digits = garner_digits(*r, moduli);
    return holds(digits.has_value() == coprime && (!coprime || from_mixed_radix(*digits, moduli) == big((n % product + product) % product)), "Garner");
}
auto montgomery(u64 m, u64 x, u64 y) -> fuzz::Verdict {
    const auto field = Montgomery::make(m);
    if (field.has_value() != (m % 2 == 1 && m < 1ULL << 63)) {
        return "modulus misjudged";
    }
    const auto odd = field ? field : Montgomery::make(m >> 1 | 1);
    if (!odd) {
        return "an odd modulus was refused";
    }
    const auto& f = *odd;
    const BigInt modulus = BigInt::from_u64(f.modulus());
    const auto reduced = [&](const BigInt& v) { return v.mod(modulus).value_or(BigInt::from_i64(-987654321)); };
    const u64 product = f.decode(f.multiply(f.encode(x), f.encode(y)));
    return holds(BigInt::from_u64(product) == reduced(BigInt::from_u64(x).multiply(BigInt::from_u64(y))) && BigInt::from_u64(f.decode(f.encode(x))) == reduced(BigInt::from_u64(x)) &&
                     BigInt::from_u64(f.power(x, y)) == BigInt::from_u64(x).modpow(BigInt::from_u64(y), modulus), "product or power");
}

// ---- Addition chains -------------------------------------------------------------------------------

auto chains(u64 n, i64 bits) -> fuzz::Verdict {
    const auto binary = binary_chain(n);
    const auto windowed = windowed_chain(n, static_cast<unsigned>(bits));
    if (n == 0) {
        return holds(!binary && !windowed && !optimal_chain(n), "accepted 0");
    }
    if (bits < 1) {
        return holds(!windowed, "accepted no bits");
    }
    const auto good = [&](const AdditionChain& c) { return is_addition_chain(c) && c.back() == n; };
    const auto lg = static_cast<std::size_t>(std::bit_width(n)) - 1;
    // Fast and slow powers of a matrix of Fibonacci numbers modulo 2^64.
    using Pair = std::array<u64, 2>;  // F(k-1), F(k)
    const auto times = [](const Pair& a, const Pair& b) { return Pair{a[0] * b[0] + a[1] * b[1], a[0] * b[1] + a[1] * b[0] + a[1] * b[1]}; };
    const auto by_binary = power_by_chain(Pair{0, 1}, *binary, times);
    return holds(good(*binary) && good(*windowed) && binary->size() == lg + static_cast<std::size_t>(std::popcount(n)) &&
                     windowed->size() <= 1 + lg + lg / static_cast<std::size_t>(bits) + (std::size_t{1} << (bits - 1)) + 1 &&
                     by_binary == power_by_chain(Pair{0, 1}, *windowed, times), "chain");
}
auto tree_chains(u64 n) -> fuzz::Verdict {
    const auto chain = power_tree_chain(n);
    if (n == 0 || n > 1ULL << 22) {
        return holds(!chain, "accepted 0 or a large number");
    }
    if (!is_addition_chain(*chain) || chain->back() != n) {
        return "power tree";
    }
    const auto binary_chain_result = binary_chain(n);
    if (!binary_chain_result) { return "binary_chain gives an error"; }
    if (chain->size() > binary_chain_result->size()) {
        return "power tree";
    }
    // The way to a node leads through its parent.
    AdditionChain upper = *chain;
    upper.pop_back();
    return holds(upper.empty() || power_tree_chain(upper.back()) == upper, "not one tree");
}
// The set of all numbers that chains with r steps can end in, for small r.
auto shortest(i64 n) -> fuzz::Verdict {
    const auto got = optimal_chain(static_cast<u64>(n));
    if (!got) { return "optimal_chain gives an error"; }
    if (!is_addition_chain(*got) || got->back() != static_cast<u64>(n)) {
        return "no chain";
    }
    std::vector<i64> chain{1};
    const auto reaches = [&](const auto& self, std::size_t steps) -> bool {
        if (chain.back() == n) {
            return true;
        }
        for (std::size_t i = 0; steps > 0 && i < chain.size(); ++i) {
            for (std::size_t j = 0; j <= i; ++j) {
                const i64 sum = chain[i] + chain[j];
                if (sum > chain.back() && sum <= n && sum << (steps - 1) >= n) {
                    chain.push_back(sum);
                    const bool found = self(self, steps - 1);
                    chain.pop_back();
                    if (found) {
                        return true;
                    }
                }
            }
        }
        return false;
    };
    return holds(got->size() < 2 || !reaches(reaches, got->size() - 2), "a shorter chain exists");
}
auto any_chain(const std::vector<i64>& raw) -> fuzz::Verdict {
    AdditionChain chain{1};
    std::ranges::transform(raw, std::back_inserter(chain), [&](i64 d) { return chain.back() + static_cast<u64>(d); });
    bool good = true;
    for (std::size_t k = 1; k < chain.size(); ++k) {
        bool sum = false;
        for (std::size_t i = 0; i < k; ++i) {
            for (std::size_t j = 0; j < k; ++j) {
                sum = sum || chain[i] + chain[j] == chain[k];
            }
        }
        good = good && sum && chain[k] > chain.at(k - 1);
    }
    const auto plus = [](u64 a, u64 b) { return a + b; };
    const auto value = power_by_chain(u64{7}, chain, plus);
    return holds(is_addition_chain(chain) == good && value.has_value() == good && (!good || *value == 7 * chain.back()), "chain misjudged");
}

}  // namespace

auto main() -> int {
    const auto word = fuzz::Arbitrary<u64>::make();
    const auto sign = fuzz::Arbitrary<bool>::make();
    const auto size = fuzz::mixed(fuzz::integers(0, 12), fuzz::integers(0, 260), 0.5);
    const auto base = fuzz::mapped(fuzz::mixed(fuzz::integers(0, 40), fuzz::integers(0, 0xFFFFFFFF), 0.5), [](i64 b) { return static_cast<std::uint32_t>(b); });
    return fuzz::Suite("fuzz: nimblecas.arithmetic_algorithms", 600)
        .law("limbs", limbs, word, fuzz::integers(0, 20), sign)
        .function("karatsuba_multiply", products, word, size, size, sign)
        .function("toom_multiply", products, word, fuzz::integers(100, 900), fuzz::integers(100, 900), sign)
        .function("binary_gcd", divisors, word, fuzz::integers(0, 30), fuzz::integers(0, 30), fuzz::integers(0, 9), fuzz::integers(0, 70))
        .function("lehmer_gcd", divisors, word, fuzz::integers(0, 30), fuzz::integers(0, 60), fuzz::integers(0, 3), fuzz::integers(0, 3))
        .function("transform_multiply", products, word, size, size, sign)
        .function("fast_multiply", products, word, size, size, sign)
        .function("newton_divmod", quotients, word, fuzz::integers(0, 700), fuzz::mixed(fuzz::integers(0, 3), fuzz::integers(90, 400), 0.2), sign)
        .function("fast_divmod", quotients, word, size, size, sign)
        .function("to_base", bases, word, size, base)
        .function("from_base", bases, word, size, base)
        .function("to_decimal", decimals, word, size, sign)
        .function("from_decimal", texts, fuzz::mapped(fuzz::vectors_of(fuzz::one_of(std::vector<char>{'0', '1', '5', '9', '7', '3', '-', '+', 'x'}), 0, 9),
                                                      [](const std::vector<char>& c) { return std::string(c.begin(), c.end()); }))
        .function("to_balanced", systems, word, fuzz::integers(0, 6), sign, fuzz::integers(1, 100))
        .function("to_negative_base", systems, word, fuzz::integers(0, 6), sign, fuzz::integers(1, 100))
        .function("nonadjacent_form", systems, word, fuzz::integers(0, 6), sign, fuzz::integers(1, (1 << 30) - 1))
        .function("evaluate_digits", systems, word, fuzz::integers(0, 6), sign, fuzz::integers(1, 9))
        .function("to_factorial_base", systems, word, fuzz::integers(0, 6), sign, fuzz::integers(1, 9))
        .function("from_factorial_base", systems, word, fuzz::integers(0, 6), sign, fuzz::integers(1, 9))
        .function("to_fibonacci_base", systems, word, fuzz::integers(0, 6), sign, fuzz::integers(1, 9))
        .function("to_mixed_radix", mixed, fuzz::vectors_of(fuzz::integers(0, 9), 0, 6), fuzz::integers(-3, 2000))
        .function("from_mixed_radix", mixed, fuzz::vectors_of(fuzz::integers(1, 9), 0, 6), fuzz::integers(0, 2000))
        .function("residues_of", residues, fuzz::vectors_of(fuzz::integers(0, 30), 0, 4), fuzz::integers(-1000000, 1000000))
        .function("garner_digits", residues, fuzz::vectors_of(fuzz::one_of(std::vector<i64>{1, 2, 3, 5, 7, 11, 13, 4, 9, 25}), 0, 5), fuzz::integers(-1000000, 1000000))
        .law("Montgomery", montgomery, fuzz::mapped(fuzz::mixed(word, fuzz::mapped(fuzz::integers(0, 99), [](i64 x) { return static_cast<u64>(x); }), 0.3), [](u64 m) { return m % 4 == 0 ? m : m >> 1 | 1; }), word, word)
        .function("is_addition_chain", any_chain, fuzz::vectors_of(fuzz::integers(0, 4), 0, 7))
        .function("power_by_chain", any_chain, fuzz::vectors_of(fuzz::integers(1, 3), 0, 9))
        .function("power_tree_chain", tree_chains, fuzz::mixed(fuzz::mapped(fuzz::integers(0, 3000), [](i64 x) { return static_cast<u64>(x); }), word, 0.1))
        .function("binary_chain", chains, word, fuzz::integers(0, 8))
        .function("windowed_chain", chains, fuzz::mapped(fuzz::integers(0, 5000), [](i64 x) { return static_cast<u64>(x); }), fuzz::integers(0, 6))
        .function("optimal_chain", shortest, fuzz::integers(1, 70))
        .run();
}
