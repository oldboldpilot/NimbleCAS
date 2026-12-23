// NimbleCAS cryptographic protocols: exchange of keys, commitments, proofs of knowledge, shared secrets.
// @author Olumuyiwa Oluwasanmi
//
// The number theory of these protocols, exact: to study them and to check other programs. This is not a
// library to protect data with: the time that a function takes depends on the secret numbers, and
// messages are numbers, without padding. All random numbers are arguments: whoever calls has to choose
// them well, each one for a single use. Moduli have at most 2048 bits; more is an overflow.

export module nimblecas.cryptographic_protocols;

import std;
import nimblecas.core;
import nimblecas.bigint;

export namespace nimblecas::protocols {

// ---- The group ---------------------------------------------------------------------------------

// The powers of g modulo a prime p, of which there are q, a prime. Exponents are any integers. All
// functions that take elements give domain_error for a number that is not in the group.
class PrimeGroup {
public:
    // domain_error unless p and q are primes (here: pass the test of Baillie and PSW), q divides p - 1
    // and g has the order q.
    [[nodiscard]] static auto make(BigInt p, BigInt q, BigInt g) -> Result<PrimeGroup>;
    [[nodiscard]] auto modulus() const -> const BigInt& { return p_; }
    [[nodiscard]] auto order() const -> const BigInt& { return q_; }
    [[nodiscard]] auto generator() const -> const BigInt& { return g_; }
    [[nodiscard]] auto contains(const BigInt& x) const -> bool;
    [[nodiscard]] auto power(const BigInt& x, const BigInt& exponent) const -> Result<BigInt>;
    [[nodiscard]] auto multiply(const BigInt& x, const BigInt& y) const -> Result<BigInt>;
    // g^secret: the public number of a secret one.
    [[nodiscard]] auto public_key(const BigInt& secret) const -> BigInt;
    [[nodiscard]] auto operator==(const PrimeGroup&) const -> bool = default;

private:
    PrimeGroup() = default;
    BigInt p_;
    BigInt q_;
    BigInt g_;
};

// ---- Keys and messages -------------------------------------------------------------------------

// The number that both sides find from their own secret and the public number of the other (Diffie and
// Hellman).
[[nodiscard]] auto shared_key(const PrimeGroup& group, const BigInt& secret, const BigInt& other_public) -> Result<BigInt>;

struct ElGamalCipher {
    BigInt hint;  // g^random
    BigInt body;  // message * public^random
    [[nodiscard]] auto operator==(const ElGamalCipher&) const -> bool = default;
};
// The message is an element of the group.
[[nodiscard]] auto elgamal_encrypt(const PrimeGroup& group, const BigInt& public_key, const BigInt& message, const BigInt& random) -> Result<ElGamalCipher>;
[[nodiscard]] auto elgamal_decrypt(const PrimeGroup& group, const BigInt& secret, const ElGamalCipher& cipher) -> Result<BigInt>;

// Encryption that adds (Paillier): n = p q, and the product of two ciphers modulo n^2 is one of the sum
// modulo n.
class PaillierKey {
public:
    // domain_error unless p and q are different primes and p q has no common divisor with
    // (p - 1)(q - 1). Each has at most 1024 bits.
    [[nodiscard]] static auto make(const BigInt& p, const BigInt& q) -> Result<PaillierKey>;
    [[nodiscard]] auto modulus() const -> const BigInt& { return n_; }  // the public part
    // domain_error unless 0 <= cipher < n^2 without a common divisor with n.
    [[nodiscard]] auto decrypt(const BigInt& cipher) const -> Result<BigInt>;

private:
    PaillierKey() = default;
    BigInt n_;
    BigInt exponent_;  // the least common multiple of p - 1 and q - 1
    BigInt inverse_;
};
// (1 + n)^message random^n modulo n^2. domain_error unless n > 1, 0 <= message < n, and random is
// positive, below n and without a common divisor with it.
[[nodiscard]] auto paillier_encrypt(const BigInt& n, const BigInt& message, const BigInt& random) -> Result<BigInt>;
// domain_error for ciphers that decrypt would refuse, or n < 2.
[[nodiscard]] auto paillier_add(const BigInt& n, const BigInt& cipher, const BigInt& other) -> Result<BigInt>;

// ---- Commitments and proofs --------------------------------------------------------------------

// g^value h^random (Pedersen): it says nothing about the value, and nobody who does not know the
// logarithm of h can open it in two ways. The product of two commitments is one to the sum.
[[nodiscard]] auto commit(const PrimeGroup& group, const BigInt& h, const BigInt& value, const BigInt& random) -> Result<BigInt>;

// That someone knows the secret of a public number, without telling it (Schnorr): the prover sends
// g^nonce, gets a challenge, and answers.
struct Proof {
    BigInt commitment;
    BigInt challenge;
    BigInt response;  // nonce + challenge * secret modulo q
    [[nodiscard]] auto operator==(const Proof&) const -> bool = default;
};
[[nodiscard]] auto prove_knowledge(const PrimeGroup& group, const BigInt& secret, const BigInt& nonce, const BigInt& challenge) -> Proof;
[[nodiscard]] auto verify_knowledge(const PrimeGroup& group, const BigInt& public_key, const Proof& proof) -> bool;
// A valid proof for a public number and a challenge, made without the secret: the reason why a
// proof tells nothing.
[[nodiscard]] auto simulate_proof(const PrimeGroup& group, const BigInt& public_key, const BigInt& challenge, const BigInt& response) -> Result<Proof>;
// The secret, from two answers to different challenges for the same commitment: the reason why a
// prover must know it, and why no nonce may be used twice. domain_error if they are not such.
[[nodiscard]] auto secret_of_proofs(const PrimeGroup& group, const Proof& a, const Proof& b) -> Result<BigInt>;

// ---- Shared secrets: at most 1000 shares and 1000 coefficients (overflow) ----------------------

struct Share {
    BigInt x;
    BigInt y;
    [[nodiscard]] auto operator==(const Share&) const -> bool = default;
};
// The values at 1, ..., count of secret + a_1 x + a_2 x^2 + ... modulo a prime: any k + 1 shares give
// the secret, where k is the number of coefficients, and k shares tell nothing (Shamir). domain_error
// unless q is prime, 0 <= secret and coefficients < q, and count < q.
[[nodiscard]] auto share_secret(const BigInt& secret, std::span<const BigInt> coefficients, std::size_t count, const BigInt& q) -> Result<std::vector<Share>>;
// The value at 0 of the polynomial through all of the shares. domain_error for no shares, two with
// the same x modulo q, or if q is not prime.
[[nodiscard]] auto recover_secret(std::span<const Share> shares, const BigInt& q) -> Result<BigInt>;
// g to the power of the secret and of each coefficient, in public (Feldman): with them everyone can
// check a share that was made modulo the order of the group.
[[nodiscard]] auto share_commitments(const PrimeGroup& group, const BigInt& secret, std::span<const BigInt> coefficients) -> std::vector<BigInt>;
[[nodiscard]] auto verify_share(const PrimeGroup& group, std::span<const BigInt> commitments, const Share& share) -> bool;

}  // namespace nimblecas::protocols
