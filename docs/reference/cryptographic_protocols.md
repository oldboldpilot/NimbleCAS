# nimblecas.cryptographic_protocols

Exact number theory of key exchange, encryption, commitments, proofs and secret sharing,
in `nimblecas::protocols`. Use it to study these protocols and to check other programs.
It is for study. It is not hardened against side channels: it uses general big-integer arithmetic, so the time depends on the secret numbers.
Do not use it to protect data, and note that messages have no padding.

### The group

| Name | Purpose |
| :--- | :--- |
| `PrimeGroup` | The powers of g modulo a prime p; q elements. `make` checks p, q and g. |
| `modulus`, `order`, `generator` | The p, q and g of the group. |
| `contains` | Whether x is an element of the group. |
| `power`, `multiply` | x to any integer power, or x times y modulo p, for elements. |
| `public_key` | g to the power of a secret: the public number of that secret. |
| `operator==` | Equal p, q and g. |

### Keys and messages

| Name | Purpose |
| :--- | :--- |
| `shared_key` | The number both sides find from their secret and the other public number. |
| `elgamal_encrypt`, `elgamal_decrypt` | Encrypt with a random number; decrypt with the secret. |
| `PaillierKey::make` | Builds a key from two primes p and q. `modulus` is the public n = p q. |
| `PaillierKey::decrypt` | The message of a cipher, modulo n. |
| `paillier_encrypt`, `paillier_add` | Encrypt a message below n; add two ciphers modulo n^2. |

### Commitments and proofs

| Name | Purpose |
| :--- | :--- |
| `commit` | Pedersen commitment g^value h^random. It says nothing about the value. |
| `prove_knowledge` | Schnorr proof of a secret: the commitment g^nonce and the response. |
| `verify_knowledge`, `simulate_proof` | Checks a proof; makes a valid one without the secret. |
| `secret_of_proofs` | The secret, from two proofs with one commitment and two challenges. |

### Shared secrets

| Name | Purpose |
| :--- | :--- |
| `share_secret` | Shamir shares: the values at 1, ..., count of a polynomial, modulo q. |
| `recover_secret` | The value at 0 of the polynomial through the shares, modulo q. |
| `share_commitments`, `verify_share` | Public g^secret and g^coefficients; checks a share. |

### Types

| Name | Purpose |
| :--- | :--- |
| `ElGamalCipher` | `hint` (g^random) and `body` (message times public^random). |
| `Proof` | `commitment`, `challenge` and `response` (nonce + challenge * secret, mod q). |
| `Share` | `x` and `y`, both `BigInt`. |

## Signatures

The declarations from `src/cryptographic_protocols/cryptographic_protocols.cppm`, in the namespace `nimblecas::protocols`. The types are in the tables above.

```cpp declaration
class PrimeGroup {
public:
    [[nodiscard]] static auto make(BigInt p, BigInt q, BigInt g) -> Result<PrimeGroup>;
    [[nodiscard]] auto modulus() const -> const BigInt& { return p_; }
    [[nodiscard]] auto order() const -> const BigInt& { return q_; }
    [[nodiscard]] auto generator() const -> const BigInt& { return g_; }
    [[nodiscard]] auto contains(const BigInt& x) const -> bool;
    [[nodiscard]] auto power(const BigInt& x, const BigInt& exponent) const -> Result<BigInt>;
    [[nodiscard]] auto multiply(const BigInt& x, const BigInt& y) const -> Result<BigInt>;
    [[nodiscard]] auto public_key(const BigInt& secret) const -> BigInt;
    [[nodiscard]] auto operator==(const PrimeGroup&) const -> bool = default;
};

class PaillierKey {
public:
    [[nodiscard]] static auto make(const BigInt& p, const BigInt& q) -> Result<PaillierKey>;
    [[nodiscard]] auto modulus() const -> const BigInt& { return n_; }  // the public part
    [[nodiscard]] auto decrypt(const BigInt& cipher) const -> Result<BigInt>;
};

[[nodiscard]] auto shared_key(const PrimeGroup& group, const BigInt& secret, const BigInt& other_public) -> Result<BigInt>;
[[nodiscard]] auto elgamal_encrypt(const PrimeGroup& group, const BigInt& public_key, const BigInt& message, const BigInt& random) -> Result<ElGamalCipher>;
[[nodiscard]] auto elgamal_decrypt(const PrimeGroup& group, const BigInt& secret, const ElGamalCipher& cipher) -> Result<BigInt>;
[[nodiscard]] auto paillier_encrypt(const BigInt& n, const BigInt& message, const BigInt& random) -> Result<BigInt>;
[[nodiscard]] auto paillier_add(const BigInt& n, const BigInt& cipher, const BigInt& other) -> Result<BigInt>;
[[nodiscard]] auto commit(const PrimeGroup& group, const BigInt& h, const BigInt& value, const BigInt& random) -> Result<BigInt>;
[[nodiscard]] auto prove_knowledge(const PrimeGroup& group, const BigInt& secret, const BigInt& nonce, const BigInt& challenge) -> Proof;
[[nodiscard]] auto verify_knowledge(const PrimeGroup& group, const BigInt& public_key, const Proof& proof) -> bool;
[[nodiscard]] auto simulate_proof(const PrimeGroup& group, const BigInt& public_key, const BigInt& challenge, const BigInt& response) -> Result<Proof>;
[[nodiscard]] auto secret_of_proofs(const PrimeGroup& group, const Proof& a, const Proof& b) -> Result<BigInt>;
[[nodiscard]] auto share_secret(const BigInt& secret, std::span<const BigInt> coefficients, std::size_t count, const BigInt& q) -> Result<std::vector<Share>>;
[[nodiscard]] auto recover_secret(std::span<const Share> shares, const BigInt& q) -> Result<BigInt>;
[[nodiscard]] auto share_commitments(const PrimeGroup& group, const BigInt& secret, std::span<const BigInt> coefficients) -> std::vector<BigInt>;
[[nodiscard]] auto verify_share(const PrimeGroup& group, std::span<const BigInt> commitments, const Share& share) -> bool;
```

## Limits

- Group primes p and q: at most 2048 bits. Paillier primes: at most 1024 bits; n at most 2048.
- `share_secret`: at most 1000 shares and 1000 coefficients. `recover_secret`: 1000 shares.
- Primes are tested with Baillie-PSW. Exponents are reduced modulo the order q.

## Errors

| Error | When |
| :--- | :--- |
| `overflow` | `PrimeGroup::make`: p or q more than 2048 bits. |
| `domain_error` | `PrimeGroup::make`: p or q not prime, or q not dividing p - 1. |
| `domain_error` | `PrimeGroup::make`: g is 1, not below p, or g^q is not 1 modulo p. |
| `domain_error` | `power`, `multiply`, `shared_key`, `commit`: an element is not in the group. |
| `domain_error` | `elgamal_encrypt`, `elgamal_decrypt`, `simulate_proof`: same. |
| `overflow` | `PaillierKey::make`: p or q more than 1024 bits. |
| `domain_error` | `PaillierKey::make`: p or q not prime, or p = q. |
| `domain_error` | `PaillierKey::make`: n shares a factor with (p - 1)(q - 1). |
| `domain_error` | `PaillierKey::decrypt`: cipher not in [0, n^2), or sharing a factor with n. |
| `overflow` | `paillier_encrypt`, `paillier_add`: n more than 2048 bits. |
| `domain_error` | `paillier_encrypt`: n not above 1, or message not in [0, n). |
| `domain_error` | `paillier_encrypt`: random not in (0, n), or sharing a factor with n. |
| `domain_error` | `paillier_add`: n not above 1, or cipher or other not in [0, n^2). |
| `domain_error` | `paillier_add`: cipher or other sharing a factor with n. |
| `domain_error` | `secret_of_proofs`: commitments differ, challenges equal mod q, or no secret. |
| `overflow` | `share_secret`: more than 1000 shares or coefficients. |
| `overflow` | `recover_secret`: more than 1000 shares, or a share x or y over 2048 bits. |
| `overflow` | `share_secret`, `recover_secret`: q more than 2048 bits. |
| `domain_error` | `share_secret`: q not prime, a value not in [0, q), or count not below q. |
| `domain_error` | `recover_secret`: q not prime, no shares, or two shares with the same x mod q. |

These never fail: the accessors, `contains`, `public_key`, `prove_knowledge`,
`share_commitments`, `PaillierKey::modulus` and `==`. `verify_knowledge` and `verify_share`
return `false` for invalid input instead of an error.

## Example

These lines from `keys and messages` and `shared secrets` in `tests/cryptographic_protocols_tests.cpp` use the group of 11 elements modulo 23, with 2 as generator. They check that the shared key of 3 and 13 is 12, and that the Paillier cipher of 42 with n = 77 and random 23 is 3840.

```cpp
auto big(std::int64_t x) -> BigInt { return BigInt::from_i64(x); }

auto small() -> Result<PrimeGroup> { return PrimeGroup::make(big(23), big(11), big(2)); }

                  const auto g = small();
                  // 2^3 = 8 and 2^7 = 13; 2^21 = 2^10 = 12.
                  t.expect(shared_key(g, big(3), big(13)) == big(12) && shared_key(g, big(7), big(8)) == big(12), "one key");
```

```cpp
                  const auto key = PaillierKey::make(big(7), big(11)).value();
                  const auto a = paillier_encrypt(key.modulus(), big(42), big(23)).value();
```

The next lines from `shared secrets` check that the share at 1 is 1494, and that three shares give back the secret 1234.

```cpp
import nimblecas.bigint;

                  const std::vector<BigInt> coefficients{big(166), big(94)};
                  const auto shares = share_secret(big(1234), coefficients, 6, big(1613)).value();
                  t.expect(shares[0].y == big(1494) && shares[1].y == big(329) && shares[2].y == big(965) && shares[3].y == big(176) && shares[4].y == big(1188) && shares[5].y == big(775), "six shares");
                  t.expect(recover_secret(std::vector{shares[1], shares[3], shares[4]}, big(1613)) == big(1234) && recover_secret(std::vector{shares[1], shares[3]}, big(1613)) != big(1234) && !recover_secret(std::vector{shares[1], shares[1]}, big(1613)) && !recover_secret({}, big(1613)) && !share_secret(big(1), {}, 7, big(7)), "three are enough");
```

## See also

- [numbertheory.md](numbertheory.md)
- [integers.md](integers.md)
- [coding_theory.md](coding_theory.md)
- [discrete-coverage.md](discrete-coverage.md)
- [Documentation hub](../Index.md)
