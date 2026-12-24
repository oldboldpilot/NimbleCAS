// The implementation of nimblecas.numbertheory.
// @author Olumuyiwa Oluwasanmi

module nimblecas.numbertheory;

import std;
import nimblecas.core;
import nimblecas.railway;
import nimblecas.bigint;
import nimblecas.rng;

namespace nimblecas {
namespace {

// Small BigInt constants, materialised once per call site where needed.
[[nodiscard]] auto bi_u64(std::uint64_t v) -> BigInt { return BigInt::from_u64(v); }

// Parity test. BigInt exposes no even/odd accessor, so parity is the remainder of a
// truncated division by 2 (the divisor is non-zero, so divmod always yields a value).
[[nodiscard]] auto is_even(const BigInt& x) -> bool {
    auto dm = x.divmod(bi_u64(2));
    return dm.has_value() && dm->second.is_zero();
}

// Exact halving of an even value (its truncated quotient by 2). The divisor is non-zero.
[[nodiscard]] auto halve(const BigInt& x) -> BigInt {
    auto dm = x.divmod(bi_u64(2));
    return dm.has_value() ? dm->first : BigInt{};
}

// Reduce x into the canonical residue [0, m) for m > 0. The BigInt remainder takes the
// dividend's sign (truncation toward zero), so a negative remainder is folded up by one m.
// PRECONDITION: m > 0 (all call sites guarantee it).
[[nodiscard]] auto mod_floor(const BigInt& x, const BigInt& m) -> BigInt {
    auto dm = x.divmod(m);
    if (!dm.has_value()) {
        return BigInt{};  // unreachable while m > 0; keeps the helper total
    }
    BigInt r = std::move(dm->second);
    if (r.is_negative()) {
        r = r.add(m);
    }
    return r;
}

// 2^64 as a BigInt: the radix used to pack successive 64-bit RNG draws into a big integer.
[[nodiscard]] auto two_pow_64() -> BigInt { return bi_u64(2).pow(64); }

// Assemble a non-negative BigInt from `words` fresh 64-bit draws (big-endian packing).
// The magnitude is uniform over [0, 2^(64*words)); callers reduce it into the range they
// need. Consumes exactly `words` draws from `rng`.
[[nodiscard]] auto random_bigint(Rng& rng, std::size_t words) -> BigInt {
    const BigInt radix = two_pow_64();
    BigInt acc{};
    for (std::size_t i = 0; i < words; ++i) {
        acc = acc.multiply(radix).add(bi_u64(rng.next_u64()));
    }
    return acc;
}

// The deterministic Miller-Rabin base set: a proven-correct witness list for n < 3.317e24.
constexpr std::array<std::uint64_t, 13> kDeterministicBases = {
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41};

// The proven deterministic bound for kDeterministicBases: n strictly below this value is
// prime iff it passes every base in the set (3'317'044'064'679'887'385'961'981).
[[nodiscard]] auto deterministic_bound() -> BigInt {
    return BigInt::from_i64(3317044064679) * BigInt::from_i64(1000000000000) + BigInt::from_i64(887385961981);
}

// Number of extra random-base rounds run above the deterministic bound. Composite escape
// probability is at most 4^-40, i.e. below 2^-80.
constexpr std::uint64_t kRandomRounds = 40;

// One Miller-Rabin round for a single base `a` in [2, n-2], given the decomposition
// n - 1 == 2^s * d (d odd) and n_minus_1 == n - 1. Returns true when `a` is not a witness
// to compositeness (n survives the round), false when `a` proves n composite. Any BigInt
// railway failure (never expected here, n > 0) is propagated.
[[nodiscard]] auto miller_rabin_round(const BigInt& n, const BigInt& n_minus_1,
                                      const BigInt& d, std::uint64_t s, const BigInt& a)
    -> Result<bool> {
    return a.modpow(d, n).and_then([&](auto xr) -> Result<bool> {
        BigInt x = std::move(xr);
        const BigInt one = bi_u64(1);
        if (x == one || x == n_minus_1) {
            return true;
        }
        return try_find_first(std::views::iota(std::uint64_t{1}, std::max<std::uint64_t>(1, s)), [&](std::uint64_t i) -> Result<std::optional<bool>> {
            return x.multiply(x).mod(n).and_then([&](auto sq) -> Result<std::optional<bool>> {
                x = std::move(sq);
                if (x == n_minus_1) {
                    return true;
                }
                return {};
            });
        }).and_then([&](auto decided) -> Result<bool> {
            if (decided) {
                return *std::move(decided);
            }
            return false;  // `a` is a witness: n is composite
        });
    });
}

}  // namespace

// --- Extended Euclid --------------------------------------------------------

auto extended_gcd(const BigInt& a, const BigInt& b) -> ExtGcd {
    // Standard iterative form maintaining the invariants
    //   a*old_s + b*old_t == old_r  and  a*s + b*t == r
    // throughout. Truncated division keeps |r| strictly decreasing, so the loop always
    // reaches r == 0 (even for negative inputs), leaving old_r == ±gcd.
    BigInt old_r = a;
    BigInt r = b;
    BigInt old_s = bi_u64(1);
    BigInt s{};  // 0
    BigInt old_t{};  // 0
    BigInt t = bi_u64(1);

    while (!r.is_zero()) {
        // r != 0 here, so divmod yields a value; q is the truncated quotient old_r / r.
        auto dm = old_r.divmod(r);
        const BigInt q = dm.has_value() ? dm->first : BigInt{};

        BigInt next_r = old_r.subtract(q.multiply(r));
        old_r = std::move(r);
        r = std::move(next_r);

        BigInt next_s = old_s.subtract(q.multiply(s));
        old_s = std::move(s);
        s = std::move(next_s);

        BigInt next_t = old_t.subtract(q.multiply(t));
        old_t = std::move(t);
        t = std::move(next_t);
    }

    // Normalise g >= 0; negating the whole triple preserves a*x + b*y == g.
    if (old_r.is_negative()) {
        old_r = old_r.negate();
        old_s = old_s.negate();
        old_t = old_t.negate();
    }
    return ExtGcd{std::move(old_r), std::move(old_s), std::move(old_t)};
}

// --- Modular inverse --------------------------------------------------------

auto mod_inverse(const BigInt& a, const BigInt& m) -> Result<BigInt> {
    if (m.sign() <= 0) {
        return make_error<BigInt>(MathError::domain_error);  // modulus must be positive
    }
    const ExtGcd eg = extended_gcd(a, m);
    if (eg.g != bi_u64(1)) {
        return make_error<BigInt>(MathError::domain_error);  // a not invertible mod m
    }
    // a * eg.x ≡ 1 (mod m); fold eg.x into the canonical range [0, m).
    return mod_floor(eg.x, m);
}

// --- Primality --------------------------------------------------------------

auto is_probable_prime(const BigInt& n, std::uint64_t seed) -> Result<bool> {
    const BigInt two = bi_u64(2);
    const BigInt three = bi_u64(3);

    if (n < two) {
        return false;  // 0, 1, and all negatives are non-prime
    }
    if (n == two || n == three) {
        return true;
    }
    if (is_even(n)) {
        return false;  // any even n > 2 is composite
    }

    // Most composites have a small factor, which one division shows: 3 * 5 * 7 * ... * 53 fits a word.
    constexpr std::uint64_t kSmallPrimes = 16'294'579'238'595'022'365U;
    if (const auto rest = n.divmod(bi_u64(kSmallPrimes)); rest && n > bi_u64(53)) {
        if (std::gcd(rest->second.to_u64().value_or(1), kSmallPrimes) != 1) {
            return false;
        }
    }

    // Decompose n - 1 = 2^s * d with d odd.
    const BigInt n_minus_1 = n.subtract(bi_u64(1));
    BigInt d = n_minus_1;
    std::uint64_t s = 0;
    while (is_even(d)) {
        d = halve(d);
        ++s;
    }

    // Deterministic base screen. Bases >= n are skipped (only possible for tiny n, which the
    // small-case handling above has already resolved for the true primes).
    return try_find_first(kDeterministicBases, [&](const std::uint64_t base) -> Result<std::optional<bool>> {
        const BigInt a = bi_u64(base);
        if (!(a < n)) {
            return {};
        }
        return miller_rabin_round(n, n_minus_1, d, s, a).and_then([&](const auto& passed) -> Result<std::optional<bool>> {
            if (!passed) {
                return false;  // certain composite
            }
            return {};
        });
    }).and_then([&](auto decided) -> Result<bool> {
        if (decided) {
            return *std::move(decided);
        }

        // Below the proven bound the deterministic screen is exact — accept now.
        if (n < deterministic_bound()) {
            return true;
        }

        // Above the bound, reinforce with random-base rounds. Witnesses are drawn uniformly-ish
        // from [2, n-2]: build a big random value and reduce it modulo (n-3), then add 2.
        Rng rng = Rng::seeded(seed);
        const BigInt range = n.subtract(three);  // n >= 5 and odd here, so range >= 2
        const std::size_t words = n.to_string().size() / 19 + 2;  // enough entropy to cover n
        return try_find_first(std::views::iota(std::uint64_t{0}, std::max<std::uint64_t>(0, kRandomRounds)), [&](std::uint64_t round) -> Result<std::optional<bool>> {
            const BigInt r = random_bigint(rng, words);
            const BigInt a = mod_floor(r, range).add(two);  // in [2, n-2]
            return miller_rabin_round(n, n_minus_1, d, s, a).and_then([&](const auto& passed) -> Result<std::optional<bool>> {
                if (!passed) {
                    return false;
                }
                return {};
            });
        }).and_then([&](auto settled) -> Result<bool> {
            if (settled) {
                return *std::move(settled);
            }
            return true;  // probable prime (error <= 4^-kRandomRounds)
        });
    });
}

auto next_prime(const BigInt& n, std::uint64_t seed) -> Result<BigInt> {
    const BigInt two = bi_u64(2);
    if (n < two) {
        return bi_u64(2);  // the smallest prime; built here so the const local is not copied
    }
    // Start just above n and settle on an odd candidate (2 is already excluded since n >= 2).
    BigInt cand = n.add(bi_u64(1));
    if (is_even(cand)) {
        cand = cand.add(bi_u64(1));  // step to the next odd
    }
    std::optional<Result<BigInt>> decided;
    return try_repeat([&] { return !decided; }, [&]() -> Result<void> {
        return is_probable_prime(cand, seed).and_then([&](const auto& prime) -> Result<void> {
            if (prime) {
                decided = cand;
                return {};
            }
            cand = cand.add(two);  // only odd candidates need testing
            return {};
        });
    }).and_then([&]() -> Result<BigInt> { return *std::move(decided); });
}

// --- Chinese Remainder Theorem ----------------------------------------------

auto crt(const std::vector<BigInt>& residues, const std::vector<BigInt>& moduli)
    -> Result<BigInt> {
    if (residues.empty() || residues.size() != moduli.size()) {
        return make_error<BigInt>(MathError::domain_error);  // equal, non-empty lengths
    }
    const BigInt one = bi_u64(1);
    // Every modulus must be >= 1.
    for (const BigInt& m : moduli) {
        if (m < one) {
            return make_error<BigInt>(MathError::domain_error);
        }
    }
    // Moduli must be pairwise coprime.
    for (std::size_t i = 0; i < moduli.size(); ++i) {
        for (std::size_t j = i + 1; j < moduli.size(); ++j) {
            if (BigInt::gcd(moduli[i], moduli[j]) != one) {
                return make_error<BigInt>(MathError::domain_error);
            }
        }
    }

    // Fold the congruences together. Invariant: x is the unique solution in [0, M) of the
    // congruences processed so far, where M is their product.
    BigInt x = mod_floor(residues[0], moduli[0]);
    BigInt M = moduli[0];
    return try_for_each(std::views::iota(1UZ, std::max<std::size_t>(1, moduli.size())), [&](std::size_t i) -> Result<void> {
        const BigInt& mi = moduli[i];
        // Solve x' ≡ x (mod M) and x' ≡ residues[i] (mod mi) as x' = x + M * k, where
        // k = (residues[i] - x) * (M^{-1} mod mi)  (mod mi). Coprimality guarantees M^{-1}.
        const BigInt M_red = mod_floor(M, mi);
        // unreachable given pairwise coprimality
        return mod_inverse(M_red, mi).transform([&](const auto& inv) {
            const BigInt diff = mod_floor(residues[i].subtract(x), mi);
            const BigInt k = mod_floor(diff.multiply(inv), mi);
            x = x.add(M.multiply(k));  // stays in [0, M*mi) by construction
            M = M.multiply(mi);
        });
    }).and_then([&]() -> Result<BigInt> { return std::move(x); });
}

// --- Jacobi symbol ----------------------------------------------------------

auto jacobi_symbol(const BigInt& a, const BigInt& n) -> Result<int> {
    if (n.sign() <= 0 || is_even(n)) {
        return make_error<int>(MathError::domain_error);  // n must be odd and positive
    }
    const BigInt one = bi_u64(1);
    const BigInt three = bi_u64(3);
    const BigInt four = bi_u64(4);
    const BigInt five = bi_u64(5);
    const BigInt eight = bi_u64(8);

    BigInt num = mod_floor(a, n);  // work with a reduced into [0, n)
    BigInt den = n;
    int result = 1;

    while (!num.is_zero()) {
        // Pull out factors of 2: each flips the sign iff den ≡ 3 or 5 (mod 8) (the
        // supplement (2/den) = (-1)^((den^2-1)/8)).
        while (is_even(num)) {
            num = halve(num);
            const BigInt r8 = mod_floor(den, eight);
            if (r8 == three || r8 == five) {
                result = -result;
            }
        }
        // Quadratic reciprocity: swapping introduces a sign flip iff both ≡ 3 (mod 4).
        std::swap(num, den);
        if (mod_floor(num, four) == three && mod_floor(den, four) == three) {
            result = -result;
        }
        num = mod_floor(num, den);
    }
    return den == one ? result : 0;  // (a/n) == 0 exactly when gcd(a, n) > 1
}

// --- RSA (educational) ------------------------------------------------------

namespace {

// A random prime of approximately `bits` bits, drawn from `rng`, using `seed` for the
// Miller-Rabin witnesses inside next_prime. Builds a random value in [2^(bits-1), 2^bits)
// and returns the next probable prime at or above it. PRECONDITION: bits >= 2.
[[nodiscard]] auto random_prime(Rng& rng, std::uint64_t bits, std::uint64_t seed)
    -> Result<BigInt> {
    const BigInt high = bi_u64(2).pow(bits - 1);          // 2^(bits-1)
    const std::size_t words = static_cast<std::size_t>(bits / 64) + 2;
    const BigInt r = random_bigint(rng, words);
    const BigInt cand = high.add(mod_floor(r, high));      // in [2^(bits-1), 2^bits)
    // next_prime returns the smallest prime strictly greater than its argument, so pass
    // cand - 1 to allow cand itself to be selected when it is already prime.
    return next_prime(cand.subtract(bi_u64(1)), seed);
}

}  // namespace

auto rsa_generate(std::uint64_t bits, std::uint64_t seed) -> Result<RsaKey> {
    if (bits < 16) {
        return make_error<RsaKey>(MathError::domain_error);  // too small for two distinct primes
    }
    if (bits > (std::uint64_t{1} << 16U)) {
        return make_error<RsaKey>(MathError::overflow);  // no search this size would finish
    }
    const Rng rng = Rng::seeded(seed);
    const std::uint64_t pbits = bits / 2;
    const std::uint64_t qbits = bits - pbits;

    Rng prng = rng.split(1);
    Rng qrng = rng.split(2);
    return random_prime(prng, pbits, seed ^ 0x50ULL).and_then([&](const auto& p_res) -> Result<RsaKey> {
        const BigInt& p = p_res;

        // Draw q, resampling in the (tiny-probability) event it collides with p.
        BigInt q;
        bool done = false;
        return try_repeat([&] { return !done; }, [&]() -> Result<void> {
            return random_prime(qrng, qbits, seed ^ 0x51ULL).and_then([&](const auto& q_res) -> Result<void> {
                if (q_res != p) {
                    q = q_res;
                    done = true;
                    return {};
                }
                return {};
            });
        }).and_then([&]() -> Result<RsaKey> {

            const BigInt one = bi_u64(1);
            const BigInt n = p.multiply(q);
            const BigInt phi = p.subtract(one).multiply(q.subtract(one));  // (p-1)(q-1)

            // Choose a public exponent coprime to phi, starting at the customary 65537 and, if
            // that shares a factor, walking up through the primes until one is coprime.
            BigInt e = bi_u64(65537);
            return try_repeat([&] { return BigInt::gcd(e, phi) != one; }, [&]() -> Result<void> {
                return next_prime(e, seed).transform(assign_to(e));
            }).and_then([&] {
                // unreachable: e is coprime to phi
                return mod_inverse(e, phi);
            }).and_then([&](const auto& d) -> Result<RsaKey> { return RsaKey{n, e, d}; });
        });
    });
}

auto rsa_encrypt(const BigInt& message, const BigInt& e, const BigInt& n) -> Result<BigInt> {
    return message.modpow(e, n);
}

auto rsa_decrypt(const BigInt& ciphertext, const BigInt& d, const BigInt& n) -> Result<BigInt> {
    return ciphertext.modpow(d, n);
}

}  // namespace nimblecas
