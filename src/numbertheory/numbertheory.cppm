// NimbleCAS number theory & cryptographic primitives (on arbitrary-precision BigInt).
// @author Olumuyiwa Oluwasanmi
//
// The direct payoff of the BigInt foundation: exact, unbounded modular arithmetic and the
// building blocks of public-key cryptography. Everything here is EXACT arbitrary-precision
// integer arithmetic — there is no floating point and no silent overflow anywhere; every
// operation ultimately reduces to BigInt add/subtract/multiply (infallible) and
// divmod/modpow (railway-guarded). Failure is reported on the railway (Result<T> /
// MathError), never by throwing (Rule 32): a bad argument (non-positive modulus, a
// non-invertible element, mismatched or non-coprime CRT inputs, an even Jacobi modulus)
// surfaces as MathError::domain_error.
//
// HONESTY on primality: is_probable_prime uses Miller-Rabin with the fixed base set
// {2,3,5,7,11,13,17,19,23,29,31,37,41}. That base set is a *proven* deterministic primality
// test for every n < 3.317e24 (3'317'044'064'679'887'385'961'981) — below that bound the
// answer is exact. Above it the same bases plus a fixed number of extra random-base rounds
// make the test probabilistic: a composite survives r independent rounds with probability
// at most 4^-r, so the reported "prime" can (astronomically rarely) be a false positive,
// while "composite" is always certain.
//
// HONESTY on RSA: the rsa_* helpers are an EDUCATIONAL demonstration of the textbook RSA
// identity (m^(e·d) ≡ m (mod n)). They perform NO message padding (no OAEP / PKCS#1) and
// offer NO side-channel / constant-time guarantees. They are for teaching the mathematics
// only — do NOT use them to protect real data.

export module nimblecas.numbertheory;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas {

// ---------------------------------------------------------------------------
// Extended Euclidean algorithm.
// ---------------------------------------------------------------------------
// The Bezout triple for a pair of integers: g == gcd(|a|, |b|) (normalised to g >= 0) and
// coefficients x, y with the exact identity a*x + b*y == g. Handles negative and zero
// inputs (extended_gcd(0, 0) yields g == 0, x == 1, y == 0).
struct ExtGcd {
    BigInt g;
    BigInt x;
    BigInt y;
};

// Iterative extended Euclid. Returns the Bezout triple {g, x, y} with a*x + b*y == g and
// g >= 0. Never fails: it is total over all integer pairs.
[[nodiscard]] auto extended_gcd(const BigInt& a, const BigInt& b) -> ExtGcd;

// ---------------------------------------------------------------------------
// Modular inverse.
// ---------------------------------------------------------------------------
// The multiplicative inverse of a modulo m, normalised to the canonical range [0, m):
// the unique t in [0, m) with (a * t) mod m == 1. Returns MathError::domain_error when
// m <= 0 (a modulus must be positive) or when gcd(a, m) != 1 (a is not invertible mod m).
[[nodiscard]] auto mod_inverse(const BigInt& a, const BigInt& m) -> Result<BigInt>;

// ---------------------------------------------------------------------------
// Primality (Miller-Rabin).
// ---------------------------------------------------------------------------
// Miller-Rabin primality test. Handles the small cases directly (n < 2 -> false,
// n in {2, 3} -> true, any other even n -> false), then writes n-1 = 2^s * d with d odd
// and screens n against the deterministic base set {2,3,5,7,11,13,17,19,23,29,31,37,41}.
//
// EXACTNESS: for every n < 3.317e24 that base set is a proven-correct primality test, so
// the result is DETERMINISTIC (exact). For n at or above that bound the routine ALSO runs
// a fixed number of random-base rounds drawn from Rng::seeded(seed); the answer is then
// probabilistic, with a composite escaping detection with probability at most 4^-rounds.
// "composite" is always certain; only "prime" carries that vanishing error above the bound.
[[nodiscard]] auto is_probable_prime(const BigInt& n, std::uint64_t seed) -> Result<bool>;

// The smallest (probable) prime strictly greater than n, found by scanning candidates with
// is_probable_prime (stepping by 2 once past the first odd candidate). `seed` seeds the
// Miller-Rabin witnesses used above the deterministic bound. n < 2 yields 2.
[[nodiscard]] auto next_prime(const BigInt& n, std::uint64_t seed) -> Result<BigInt>;

// ---------------------------------------------------------------------------
// Chinese Remainder Theorem.
// ---------------------------------------------------------------------------
// The unique x in [0, prod(moduli)) with x ≡ residues[i] (mod moduli[i]) for every i.
// Requires equal, non-empty lengths, every modulus >= 1, and the moduli PAIRWISE COPRIME;
// any violation yields MathError::domain_error.
[[nodiscard]] auto crt(const std::vector<BigInt>& residues, const std::vector<BigInt>& moduli)
    -> Result<BigInt>;

// ---------------------------------------------------------------------------
// Jacobi symbol.
// ---------------------------------------------------------------------------
// The Jacobi symbol (a / n) in {-1, 0, 1}, a generalisation of the Legendre symbol to any
// odd n > 1 (and (a/1) == 1). Requires n odd and positive, else MathError::domain_error.
// When n is an odd prime this equals the Legendre symbol; (a/n) == 0 iff gcd(a, n) > 1.
[[nodiscard]] auto jacobi_symbol(const BigInt& a, const BigInt& n) -> Result<int>;

// ---------------------------------------------------------------------------
// RSA — EDUCATIONAL demonstration only (see the module honesty note above).
// ---------------------------------------------------------------------------
// A textbook RSA key: modulus n = p*q, public exponent e, private exponent d with
// e*d ≡ 1 (mod lcm-substitute (p-1)(q-1)).
struct RsaKey {
    BigInt n;  // public modulus (product of two primes)
    BigInt e;  // public exponent
    BigInt d;  // private exponent
};

// Generate a demonstration RSA key of roughly `bits` modulus size from two random primes
// (each about bits/2 bits) drawn deterministically from `seed`. Returns domain_error if
// bits is too small to admit two distinct multi-bit primes (bits < 16), overflow above 2^16. NOT secure key
// generation — no strong-prime tests, no padding, no side-channel hardening.
[[nodiscard]] auto rsa_generate(std::uint64_t bits, std::uint64_t seed) -> Result<RsaKey>;

// Textbook RSA "encrypt": message^e mod n. `message` must satisfy 0 <= message < n to be
// recoverable (this is a raw modular exponentiation with NO padding). Propagates the
// modpow railway (domain_error if n <= 0).
[[nodiscard]] auto rsa_encrypt(const BigInt& message, const BigInt& e, const BigInt& n)
    -> Result<BigInt>;

// Textbook RSA "decrypt": ciphertext^d mod n, the inverse of rsa_encrypt for a well-formed
// key and 0 <= message < n. No padding removal (there is none). Propagates modpow.
[[nodiscard]] auto rsa_decrypt(const BigInt& ciphertext, const BigInt& d, const BigInt& n)
    -> Result<BigInt>;

}  // namespace nimblecas
