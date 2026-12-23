// Exchange of keys, commitments, proofs of knowledge, shared secrets.
// @author Olumuyiwa Oluwasanmi

module nimblecas.cryptographic_protocols;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.integers;
import nimblecas.numbertheory;

namespace nimblecas::protocols {

namespace {

constexpr std::size_t kMostWords = 2048 / 32;
constexpr std::size_t kMostShares = 1000;

auto zero() -> BigInt { return BigInt::from_u64(0); }
auto one() -> BigInt { return BigInt::from_u64(1); }
auto is_long(const BigInt& x, std::size_t most_words = kMostWords) -> bool { return x.limbs().size() > most_words; }
// The remainder from 0 on, for a positive modulus.
auto modulo(const BigInt& x, const BigInt& m) -> BigInt {
    const auto r = x.divmod(m).transform([](const auto& qr) { return qr.second; }).value_or(zero());
    return r.is_negative() ? r + m : r;
}
// x^e modulo m, for e >= 0: bit after bit from the lowest.
auto power_of(const BigInt& x, const BigInt& e, const BigInt& m) -> BigInt {
    BigInt out = modulo(one(), m);
    BigInt square = modulo(x, m);
    for (const std::uint32_t word : e.limbs()) {
        for (std::uint32_t bit = 0; bit < 32; ++bit) {
            out = (word >> bit & 1) != 0 ? modulo(out * square, m) : out;
            square = modulo(square * square, m);
        }
    }
    return out;
}
auto below(const BigInt& x, const BigInt& m) -> bool { return !x.is_negative() && x < m; }
auto has_common_divisor(const BigInt& a, const BigInt& b) -> bool { return extended_gcd(a, b).g != one(); }
auto check_prime(const BigInt& p, std::size_t most_words = kMostWords) -> Result<void> {
    if (is_long(p, most_words)) {
        return make_error<void>(MathError::overflow);
    }
    return integers::passes_baillie_psw(p).and_then([](bool prime) { return prime ? Result<void>{} : make_error<void>(MathError::domain_error); });
}

}  // namespace

// ---- The group ---------------------------------------------------------------------------------

auto PrimeGroup::make(BigInt p, BigInt q, BigInt g) -> Result<PrimeGroup> {
    return check_prime(p).and_then([&] { return check_prime(q); }).and_then([&]() -> Result<PrimeGroup> {
        // A prime order divides p - 1 by itself.
        if (!below(g, p) || g == one() || power_of(g, q, p) != one()) {
            return make_error<PrimeGroup>(MathError::domain_error);
        }
        PrimeGroup out;
        out.p_ = std::move(p);
        out.q_ = std::move(q);
        out.g_ = std::move(g);
        return out;
    });
}
auto PrimeGroup::contains(const BigInt& x) const -> bool {
    // There is only one group with q elements.
    return below(x, p_) && power_of(x, q_, p_) == one();
}
auto PrimeGroup::power(const BigInt& x, const BigInt& exponent) const -> Result<BigInt> {
    return contains(x) ? Result<BigInt>{power_of(x, modulo(exponent, q_), p_)} : make_error<BigInt>(MathError::domain_error);
}
auto PrimeGroup::multiply(const BigInt& x, const BigInt& y) const -> Result<BigInt> {
    return contains(x) && contains(y) ? Result<BigInt>{modulo(x * y, p_)} : make_error<BigInt>(MathError::domain_error);
}
auto PrimeGroup::public_key(const BigInt& secret) const -> BigInt { return power_of(g_, modulo(secret, q_), p_); }

// ---- Keys and messages -------------------------------------------------------------------------

auto shared_key(const PrimeGroup& group, const BigInt& secret, const BigInt& other_public) -> Result<BigInt> { return group.power(other_public, secret); }
auto elgamal_encrypt(const PrimeGroup& group, const BigInt& public_key, const BigInt& message, const BigInt& random) -> Result<ElGamalCipher> {
    return group.power(public_key, random).and_then([&](const BigInt& mask) { return group.multiply(message, mask); }).transform([&](const BigInt& body) {
        return ElGamalCipher{.hint = group.public_key(random), .body = body};
    });
}
auto elgamal_decrypt(const PrimeGroup& group, const BigInt& secret, const ElGamalCipher& cipher) -> Result<BigInt> {
    return group.power(cipher.hint, zero() - secret).and_then([&](const BigInt& mask) { return group.multiply(cipher.body, mask); });
}

auto PaillierKey::make(const BigInt& p, const BigInt& q) -> Result<PaillierKey> {
    return check_prime(p, kMostWords / 2).and_then([&] { return check_prime(q, kMostWords / 2); }).and_then([&]() -> Result<PaillierKey> {
        const BigInt a = p - one();
        const BigInt b = q - one();
        PaillierKey out;
        out.n_ = p * q;
        // If p divides q - 1, or q divides p - 1, there is no inverse below.
        if (p == q) {
            return make_error<PaillierKey>(MathError::domain_error);
        }
        return (a * b).divide(extended_gcd(a, b).g).and_then([&](const BigInt& e) {
            out.exponent_ = e;
            return mod_inverse(e, out.n_);
        }).transform([&](const BigInt& inverse) {
            out.inverse_ = inverse;
            return out;
        });
    });
}
auto PaillierKey::decrypt(const BigInt& cipher) const -> Result<BigInt> {
    const BigInt square = n_ * n_;
    if (!below(cipher, square) || has_common_divisor(cipher, n_)) {
        return make_error<BigInt>(MathError::domain_error);
    }
    // The random part has now the exponent n * lcm and is 1; (1 + n)^k is 1 + k n.
    return (power_of(cipher, exponent_, square) - one()).divide(n_).transform([&](const BigInt& k) { return modulo(k * inverse_, n_); });
}
auto paillier_encrypt(const BigInt& n, const BigInt& message, const BigInt& random) -> Result<BigInt> {
    if (is_long(n)) {
        return make_error<BigInt>(MathError::overflow);
    }
    if (!below(one(), n) || !below(message, n) || !below(random, n) || has_common_divisor(random, n)) {
        return make_error<BigInt>(MathError::domain_error);
    }
    const BigInt square = n * n;
    return modulo((one() + message * n) * power_of(random, n, square), square);
}
auto paillier_add(const BigInt& n, const BigInt& cipher, const BigInt& other) -> Result<BigInt> {
    if (is_long(n)) {
        return make_error<BigInt>(MathError::overflow);
    }
    const BigInt square = n * n;
    if (!below(one(), n) || !below(cipher, square) || !below(other, square) || has_common_divisor(cipher, n) || has_common_divisor(other, n)) {
        return make_error<BigInt>(MathError::domain_error);
    }
    return modulo(cipher * other, square);
}

// ---- Commitments and proofs --------------------------------------------------------------------

auto commit(const PrimeGroup& group, const BigInt& h, const BigInt& value, const BigInt& random) -> Result<BigInt> {
    return group.power(h, random).and_then([&](const BigInt& mask) { return group.multiply(group.public_key(value), mask); });
}
auto prove_knowledge(const PrimeGroup& group, const BigInt& secret, const BigInt& nonce, const BigInt& challenge) -> Proof {
    return {.commitment = group.public_key(nonce), .challenge = challenge, .response = modulo(nonce + challenge * secret, group.order())};
}
auto verify_knowledge(const PrimeGroup& group, const BigInt& public_key, const Proof& proof) -> bool {
    return group.power(public_key, proof.challenge)
        .and_then([&](const BigInt& part) { return group.multiply(proof.commitment, part); })
        .transform([&](const BigInt& whole) { return whole == group.public_key(proof.response); })
        .value_or(false);
}
auto simulate_proof(const PrimeGroup& group, const BigInt& public_key, const BigInt& challenge, const BigInt& response) -> Result<Proof> {
    return group.power(public_key, zero() - challenge).and_then([&](const BigInt& part) { return group.multiply(group.public_key(response), part); }).transform([&](const BigInt& commitment) {
        return Proof{.commitment = commitment, .challenge = challenge, .response = modulo(response, group.order())};
    });
}
auto secret_of_proofs(const PrimeGroup& group, const Proof& a, const Proof& b) -> Result<BigInt> {
    const BigInt& q = group.order();
    const BigInt way = modulo(a.challenge - b.challenge, q);
    if (a.commitment != b.commitment || way.is_zero()) {
        return make_error<BigInt>(MathError::domain_error);
    }
    return mod_inverse(way, q).transform([&](const BigInt& inverse) { return modulo((a.response - b.response) * inverse, q); }).and_then([&](const BigInt& secret) {
        // The second proof is then valid too.
        return verify_knowledge(group, group.public_key(secret), a) ? Result<BigInt>{secret} : make_error<BigInt>(MathError::domain_error);
    });
}

// ---- Shared secrets ----------------------------------------------------------------------------

auto share_secret(const BigInt& secret, std::span<const BigInt> coefficients, std::size_t count, const BigInt& q) -> Result<std::vector<Share>> {
    using Shares = std::vector<Share>;
    if (count > kMostShares || coefficients.size() > kMostShares) {
        return make_error<Shares>(MathError::overflow);
    }
    return check_prime(q).and_then([&]() -> Result<Shares> {
        if (!below(secret, q) || !std::ranges::all_of(coefficients, [&](const BigInt& a) { return below(a, q); }) || !below(BigInt::from_u64(count), q)) {
            return make_error<Shares>(MathError::domain_error);
        }
        Shares out;
        for (std::size_t i = 1; i <= count; ++i) {
            const BigInt x = BigInt::from_u64(i);
            const BigInt high = std::ranges::fold_right(coefficients, zero(), [&](const BigInt& a, const BigInt& sum) { return modulo(sum * x + a, q); });
            out.push_back({.x = x, .y = modulo(high * x + secret, q)});
        }
        return out;
    });
}
auto recover_secret(std::span<const Share> shares, const BigInt& q) -> Result<BigInt> {
    if (shares.size() > kMostShares || std::ranges::any_of(shares, [](const Share& s) { return is_long(s.x) || is_long(s.y); })) {
        return make_error<BigInt>(MathError::overflow);
    }
    return check_prime(q).and_then([&]() -> Result<BigInt> {
        if (shares.empty()) {
            return make_error<BigInt>(MathError::domain_error);
        }
        // Lagrange: each y times the product of x_j / (x_j - x_i).
        Result<BigInt> sum = zero();
        for (std::size_t i = 0; i < shares.size(); ++i) {
            BigInt above = modulo(shares[i].y, q);
            BigInt under = one();
            for (std::size_t j = 0; j < shares.size(); ++j) {
                if (j != i) {
                    above = modulo(above * shares[j].x, q);
                    under = modulo(under * (shares[j].x - shares[i].x), q);
                }
            }
            // For equal places there is no inverse.
            sum = sum.and_then([&](const BigInt& s) { return mod_inverse(under, q).transform([&](const BigInt& inverse) { return modulo(s + above * inverse, q); }); });
        }
        return sum;
    });
}
auto share_commitments(const PrimeGroup& group, const BigInt& secret, std::span<const BigInt> coefficients) -> std::vector<BigInt> {
    std::vector<BigInt> out{group.public_key(secret)};
    for (const BigInt& a : coefficients) {
        out.push_back(group.public_key(a));
    }
    return out;
}
auto verify_share(const PrimeGroup& group, std::span<const BigInt> commitments, const Share& share) -> bool {
    // The polynomial in the exponent, by Horner's rule from the last coefficient on.
    Result<BigInt> sum = one();
    for (const BigInt& c : commitments | std::views::reverse) {
        sum = sum.and_then([&](const BigInt& s) { return group.power(s, share.x); }).and_then([&](const BigInt& s) { return group.multiply(s, c); });
    }
    return !commitments.empty() && sum == group.public_key(share.y);
}

}  // namespace nimblecas::protocols
