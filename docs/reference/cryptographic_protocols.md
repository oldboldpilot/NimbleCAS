# nimblecas.cryptographic_protocols

Exact number theory of key exchange, encryption, commitments, proofs and secret sharing,
in `nimblecas::protocols`. Use it to study these protocols and to check other programs.
Do not use it to protect data: time depends on the secret numbers, and messages have no padding.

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

```cpp
import nimblecas.bigint;
import nimblecas.cryptographic_protocols;
using namespace nimblecas;
using namespace nimblecas::protocols;
auto b = [](std::int64_t x) { return BigInt::from_i64(x); };
auto group = PrimeGroup::make(b(23), b(11), b(2)).value();  // 2 has order 11 modulo 23
auto shared = shared_key(group, b(3), b(13)).value();       // 12
auto sealed = paillier_encrypt(b(77), b(42), b(23)).value();  // 3840
std::vector<BigInt> coefficients{b(166), b(94)};
auto s = share_secret(b(1234), coefficients, 6, b(1613)).value();  // s[0].y is 1494
auto k = recover_secret(std::vector{s[1], s[3], s[4]}, b(1613)).value();  // 1234
```

## See also

- [numbertheory.md](numbertheory.md)
- [integers.md](integers.md)
- [coding_theory.md](coding_theory.md)
- [discrete-coverage.md](discrete-coverage.md)
- [Documentation hub](../Index.md)
