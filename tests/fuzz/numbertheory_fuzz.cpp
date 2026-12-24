// Fuzz tests for nimblecas.numbertheory (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// The references are the defining identities, trial division for small arguments, and for
// large ones numbers whose factorisation is known because it was chosen.

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.numbertheory;
import nimblecas.fuzz;
import nimblecas.fuzz_exact.bigrational;

using namespace nimblecas;

namespace {

auto holds(bool condition, std::string_view what) -> fuzz::Verdict {
    return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}};
}

auto big(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }

auto residue(const BigInt& x, const BigInt& m) -> BigInt {
    auto r = x.divmod(m)->second;
    return r.is_negative() ? r.add(m) : r;
}

auto is_prime(std::int64_t n) -> bool {
    if (n < 2) {
        return false;
    }
    for (std::int64_t d = 2; d * d <= n; ++d) {
        if (n % d == 0) {
            return false;
        }
    }
    return true;
}

auto bezout(const BigInt& a, const BigInt& b) -> fuzz::Verdict {
    const auto r = extended_gcd(a, b);
    if (a.multiply(r.x).add(b.multiply(r.y)) != r.g || r.g.is_negative()) {
        return "a x + b y is not g, or g is negative";
    }
    if (r.g.is_zero()) {
        return holds(a.is_zero() && b.is_zero(), "g = 0 for a non-zero argument");
    }
    return holds(a.divmod(r.g)->second.is_zero() && b.divmod(r.g)->second.is_zero(),
                 "g does not divide both");
}

auto inverse(const BigInt& a, const BigInt& m) -> fuzz::Verdict {
    const auto r = mod_inverse(a, m);
    if (m.sign() <= 0 || BigInt::gcd(a, m) != big(1)) {
        return holds(!r && r == std::unexpected(MathError::domain_error), "inverted a non-unit");
    }
    return holds(r && !r->is_negative() && *r < m && residue(a.multiply(*r), m) == residue(big(1), m),
                 "not the inverse in [0, m)");
}

auto small_primes(std::int64_t n, std::uint64_t seed) -> fuzz::Verdict {
    const auto r = is_probable_prime(big(n), seed);
    if (!r || *r != is_prime(n)) {
        return "primality differs from trial division";
    }
    std::int64_t next = std::max<std::int64_t>(n + 1, 2);
    while (!is_prime(next)) {
        ++next;
    }
    const auto found = next_prime(big(n), seed);
    return holds(found && *found == big(next), "next_prime differs from trial division");
}

// Products of chosen factors are composite, also above the deterministic bound; Mersenne
// primes are prime.
auto large_primes(std::int64_t i, std::int64_t j, std::uint64_t seed) -> fuzz::Verdict {
    const std::array<std::uint64_t, 5> exponents{31, 61, 89, 107, 127};
    const auto mersenne = [&](std::int64_t k) {
        return big(2).pow(exponents.at(static_cast<std::size_t>(k))).subtract(big(1));
    };
    const auto p = is_probable_prime(mersenne(i), seed);
    const auto composite = is_probable_prime(mersenne(i).multiply(mersenne(j)), seed);
    const auto next = next_prime(mersenne(i), seed);
    return holds(p && *p && composite && !*composite && next && mersenne(i) < *next &&
                     is_probable_prime(*next, seed).value_or(false),
                 "a large prime or composite");
}

auto remainders(const std::vector<std::int64_t>& residues, const std::vector<std::int64_t>& moduli)
    -> fuzz::Verdict {
    std::vector<BigInt> r;
    std::vector<BigInt> m;
    std::ranges::transform(residues, std::back_inserter(r), big);
    std::ranges::transform(moduli, std::back_inserter(m), big);
    const auto x = crt(r, m);
    bool good = !m.empty() && m.size() == r.size() &&
                std::ranges::all_of(moduli, [](std::int64_t v) { return v >= 1; });
    BigInt product = big(1);
    for (auto it = moduli.begin(); it != moduli.end(); ++it) {
        good = good && std::all_of(std::next(it), moduli.end(),
                                   [&](std::int64_t v) { return std::gcd(*it, v) == 1; });
        product = product.multiply(big(*it));
    }
    if (!good) {
        return holds(!x && x == std::unexpected(MathError::domain_error), "accepted bad congruences");
    }
    if (!x || x->is_negative() || !(*x < product)) {
        return "no solution in [0, M)";
    }
    auto modulus = m.begin();
    for (const BigInt& a : r) {
        if (residue(*x, *modulus) != residue(a, *modulus)) {
            return "a congruence does not hold";
        }
        ++modulus;
    }
    return fuzz::pass();
}

// (a/p) for an odd prime p by listing the squares; (a/n) is the product over the factors.
auto jacobi(std::int64_t a, std::int64_t n) -> fuzz::Verdict {
    const auto r = jacobi_symbol(big(a), big(n));
    if (n <= 0 || n % 2 == 0) {
        return holds(!r && r == std::unexpected(MathError::domain_error), "accepted an even or negative n");
    }
    int expected = 1;
    std::int64_t rest = n;
    for (std::int64_t p = 3; rest > 1; p += 2) {
        for (; rest % p == 0; rest /= p) {
            const std::int64_t target = ((a % p) + p) % p;
            bool square = false;
            for (std::int64_t x = 1; x < p; ++x) {
                square = square || x * x % p == target;
            }
            expected *= target == 0 ? 0 : square ? 1 : -1;
        }
    }
    return holds(r && *r == expected, "differs from the product of Legendre symbols");
}

// The symbol is periodic in a and multiplicative in a, whatever the size.
auto jacobi_large(const BigInt& a, const BigInt& b, const BigInt& n) -> fuzz::Verdict {
    const auto odd = n.abs().multiply(big(2)).add(big(1));
    const auto x = jacobi_symbol(a, odd);
    const auto y = jacobi_symbol(b, odd);
    const auto xy = jacobi_symbol(a.multiply(b), odd);
    const auto shifted = jacobi_symbol(a.add(odd), odd);
    return holds(x && y && xy && shifted && *xy == *x * *y && *shifted == *x &&
                     (*x == 0) == (BigInt::gcd(a, odd) != big(1)),
                 "not periodic or multiplicative");
}

auto rsa(std::int64_t bits, std::uint64_t seed, const BigInt& message) -> fuzz::Verdict {
    const auto key = rsa_generate(static_cast<std::uint64_t>(bits), seed);
    if (bits < 16) {
        return holds(!key && key == std::unexpected(MathError::domain_error), "accepted a tiny key");
    }
    if (!key) {
        return "no key";
    }
    const auto m = residue(message, key->n);
    const auto c = rsa_encrypt(m, key->e, key->n);
    if (!c) {
        return "not encrypted";
    }
    const auto back = rsa_decrypt(*c, key->d, key->n);
    const auto again = rsa_generate(static_cast<std::uint64_t>(bits), seed);
    return holds(back && *back == m && again && again->n == key->n && again->d == key->d,
                 "no round trip, or not deterministic");
}

auto too_large(std::uint64_t bits, std::uint64_t seed) -> fuzz::Verdict {
    const auto key = rsa_generate(bits, seed);
    return holds(!key && key == std::unexpected(MathError::overflow), "accepted a key that cannot be made");
}

}  // namespace

auto main() -> int {
    const auto a = fuzz::big_integers(8);
    const auto seed = fuzz::mapped(fuzz::integers(0, 1000), [](std::int64_t v) {
        return static_cast<std::uint64_t>(v);
    });
    const auto v = fuzz::vectors_of(fuzz::integers(-2, 60), 0, 5);
    const auto small = fuzz::integers(-20, 3000);
    const auto index = fuzz::integers(0, 4);
    return fuzz::Suite("fuzz: nimblecas.numbertheory", 400)
        .function("extended_gcd", extended_gcd, a, a)
        .function("mod_inverse", mod_inverse, a, a)
        .function("is_probable_prime", is_probable_prime, fuzz::big_integers(3), seed)
        .function("next_prime", next_prime, fuzz::big_integers(2), seed)
        .function("crt",
                  [](const std::vector<std::int64_t>& r, const std::vector<std::int64_t>& m) {
                      std::vector<BigInt> br;
                      std::vector<BigInt> bm;
                      std::ranges::transform(r, std::back_inserter(br), big);
                      std::ranges::transform(m, std::back_inserter(bm), big);
                      return crt(br, bm);
                  },
                  v, v)
        .function("jacobi_symbol", jacobi_symbol, a, a)
        .function("rsa_generate", rsa_generate,
                  fuzz::one_of(std::vector<std::uint64_t>{0, 15, 16, 24, 48}), seed)
        .function("rsa_encrypt", rsa_encrypt, a, fuzz::big_integers(2), a)
        .function("rsa_decrypt", rsa_decrypt, a, fuzz::big_integers(2), a)
        .law("bezout", bezout, a, a)
        .law("inverse", inverse, a, a)
        .law("small_primes", small_primes, small, seed)
        .law("large_primes", large_primes, index, index, seed)
        .law("remainders", remainders, v, v)
        .law("jacobi", jacobi, fuzz::integers(-500, 500), fuzz::integers(-3, 600))
        .law("jacobi_large", jacobi_large, a, a, a)
        .law("rsa", rsa, fuzz::integers(10, 64), seed, a)
        .law("too_large", too_large,
             fuzz::one_of(std::vector<std::uint64_t>{1U << 20U, std::uint64_t{1} << 40U,
                                                     ~std::uint64_t{0}}),
             seed)
        .run();
}
