// Fuzz tests for nimblecas.cryptographic_protocols (Code Policy Rule 76).
// @author Olumuyiwa Oluwasanmi
//
// Small groups, where logarithms can be read from a table, and one with a modulus of 128 bits.

import std;
import nimblecas.core;
import nimblecas.cryptographic_protocols;
import nimblecas.bigint;
import nimblecas.fuzz;

using namespace nimblecas;
using namespace nimblecas::protocols;

namespace {

using i64 = std::int64_t;
using Numbers = std::vector<i64>;
using Bigs = std::vector<BigInt>;

auto holds(bool condition, std::string_view what) -> fuzz::Verdict { return condition ? fuzz::pass() : fuzz::Verdict{std::string{what}}; }
auto big(i64 x) -> BigInt { return BigInt::from_i64(x); }
auto size(i64 x) -> std::size_t { return static_cast<std::size_t>(x); }
auto mod(i64 x, i64 m) -> i64 { return (x % m + m) % m; }
auto is_prime(i64 n) -> bool {
    return n > 1 && std::ranges::none_of(std::views::iota(i64{2}, n), [&](i64 d) { return n % d == 0; });
}
auto power(i64 x, i64 e, i64 m) -> i64 {
    i64 out = 1 % m;
    for (i64 i = 0; i < e; ++i) {
        out = out * x % m;
    }
    return out;
}
struct Small {
    i64 p;
    i64 q;
    i64 g;
};
constexpr std::array<Small, 6> kGroups{{{23, 11, 2}, {3, 2, 2}, {31, 5, 2}, {43, 7, 4}, {47, 23, 2}, {101, 5, 36}}};
auto group_of(i64 which) -> PrimeGroup {
    const Small s = kGroups.at(size(which));
    return *PrimeGroup::make(big(s.p), big(s.q), big(s.g));
}

auto groups(i64 p, i64 q, i64 g, i64 e) -> fuzz::Verdict {
    const auto got = PrimeGroup::make(big(p), big(q), big(g));
    const bool good = is_prime(p) && is_prime(q) && (p - 1) % q == 0 && g > 1 && g < p && power(g, q, p) == 1;
    if (got.has_value() != good) {
        return "which groups";
    }
    if (!good) {
        return fuzz::pass();
    }
    std::set<i64> elements;
    for (i64 k = 0; k < q; ++k) {
        elements.insert(power(g, k, p));
    }
    for (i64 x = -2; x <= p + 1; ++x) {
        const auto y = got->power(big(x), big(e));
        if (got->contains(big(x)) != elements.contains(x) || y.has_value() != elements.contains(x) || (y && *y != big(power(x, mod(e, q), p)))) {
            return "elements";
        }
        const auto z = got->multiply(big(x), big(g));
        if (z.has_value() != elements.contains(x) || (z && *z != big(x * g % p))) {
            return "multiply";
        }
    }
    return holds(got->public_key(big(e)) == big(power(g, mod(e, q), p)) && got->modulus() == big(p) && got->order() == big(q) && got->generator() == big(g), "public key");
}
auto messages(i64 which, i64 secret, i64 random, i64 message, i64 other) -> fuzz::Verdict {
    const PrimeGroup g = group_of(which);
    const Small s = kGroups.at(size(which));
    const BigInt key = g.public_key(big(secret));
    const BigInt m = g.public_key(big(message));
    const auto c = elgamal_encrypt(g, key, m, big(random));
    if (c->hint != big(power(s.g, mod(random, s.q), s.p)) || c->body != big(power(s.g, mod(message + secret * random, s.q), s.p)) || elgamal_decrypt(g, big(secret), *c) != m) {
        return "ElGamal";
    }
    const bool in = g.contains(big(other));
    if (elgamal_encrypt(g, big(other), m, big(1)).has_value() != in || elgamal_encrypt(g, key, big(other), big(1)).has_value() != in || elgamal_decrypt(g, big(1), {.hint = big(other), .body = m}).has_value() != in || shared_key(g, big(1), big(other)).has_value() != in) {
        return "not in the group";
    }
    return holds(shared_key(g, big(secret), g.public_key(big(random))) == big(power(s.g, mod(secret * random, s.q), s.p)) && shared_key(g, big(random), key) == shared_key(g, big(secret), g.public_key(big(random))), "shared key");
}
auto paillier(i64 p, i64 q, i64 a, i64 b, i64 r) -> fuzz::Verdict {
    const auto key = PaillierKey::make(big(p), big(q));
    if (key.has_value() != (is_prime(p) && is_prime(q) && p != q && std::gcd(p * q, (p - 1) * (q - 1)) == 1)) {
        return "which keys";
    }
    if (!key) {
        return fuzz::pass();
    }
    const i64 n = p * q;
    const auto x = paillier_encrypt(big(n), big(a), big(r));
    const auto y = paillier_encrypt(big(n), big(b), big(1));
    if (x.has_value() != (a >= 0 && a < n && r > 0 && r < n && std::gcd(r, n) == 1) || y.has_value() != (b >= 0 && b < n)) {
        return "which messages";
    }
    if (key->decrypt(big(a)).has_value() != (a >= 0 && a < n * n && std::gcd(a, n) == 1)) {
        return "which ciphers";
    }
    return holds(!x || !y || (key->decrypt(*x) == big(a) && key->decrypt(*paillier_add(key->modulus(), *x, *y)) == big((a + b) % n) && !paillier_add(big(n), *x, big(p)) && !paillier_add(big(n), big(0), *y)), "Paillier");
}
auto proofs(i64 which, i64 secret, i64 nonce, i64 challenge, i64 other) -> fuzz::Verdict {
    const PrimeGroup g = group_of(which);
    const Small s = kGroups.at(size(which));
    const BigInt key = g.public_key(big(secret));
    const Proof a = prove_knowledge(g, big(secret), big(nonce), big(challenge));
    const Proof b = prove_knowledge(g, big(secret), big(nonce), big(other));
    Proof wrong = a;
    wrong.response = a.response + big(1);
    Proof far = a;
    far.commitment = big(0);
    if (!verify_knowledge(g, key, a) || verify_knowledge(g, key, wrong) || verify_knowledge(g, big(0), a) || verify_knowledge(g, key, far)) {
        return "verify";
    }
    const auto simulated = simulate_proof(g, key, big(challenge), big(other));
    if (!verify_knowledge(g, key, *simulated) || simulate_proof(g, big(0), big(1), big(1)) || simulated->challenge != big(challenge)) {
        return "simulate";
    }
    const auto found = secret_of_proofs(g, a, b);
    Proof moved = b;
    moved.commitment = *g.multiply(b.commitment, g.generator());
    if (secret_of_proofs(g, a, moved)) {
        return "two commitments";
    }
    if (mod(challenge - other, s.q) == 0) {
        return holds(!found, "the same challenge");
    }
    return holds(found == big(mod(secret, s.q)) && secret_of_proofs(g, wrong, b).has_value() == (mod(other, s.q) == 0) && !secret_of_proofs(g, far, b), "extract");
}
auto commitments(i64 which, i64 value, i64 random, i64 other, i64 h) -> fuzz::Verdict {
    const PrimeGroup g = group_of(which);
    const Small s = kGroups.at(size(which));
    const auto c = commit(g, big(h), big(value), big(random));
    if (!g.contains(big(h))) {
        return holds(!c, "h is not in the group");
    }
    const i64 want = power(s.g, mod(value, s.q), s.p) * power(h, mod(random, s.q), s.p) % s.p;
    return holds(c == big(want) && g.multiply(*c, *commit(g, big(h), big(other), big(1))) == commit(g, big(h), big(value + other), big(random + 1)), "commit");
}
auto shares(i64 q, i64 secret, const Numbers& raw, i64 count, i64 skip) -> fuzz::Verdict {
    Bigs a;
    std::ranges::for_each(raw, [&](i64 x) { a.push_back(big(x)); });
    const auto got = share_secret(big(secret), a, size(count), big(q));
    const auto ok = [&](i64 x) { return x >= 0 && x < q; };
    if (got.has_value() != (is_prime(q) && ok(secret) && ok(count) && std::ranges::all_of(raw, ok))) {
        return "which";
    }
    if (!got) {
        return fuzz::pass();
    }
    for (const Share& s : *got) {
        BigInt sum = big(secret);
        BigInt x = s.x;
        for (const BigInt& c : a) {
            sum = sum + c * x;
            x = x * s.x;
        }
        if (sum.divmod(big(q))->second != s.y) {
            return "a share";
        }
    }
    if (share_secret(big(secret), a, size(q), big(q))) {
        return "too many";
    }
    // Any of them, as many as there are coefficients and one more.
    std::vector<Share> some = *got;
    std::ranges::rotate(some, some.begin() + static_cast<std::ptrdiff_t>(some.empty() ? 0 : size(skip) % some.size()));
    if (some.size() <= raw.size()) {
        return fuzz::pass();
    }
    some.resize(raw.size() + 1);
    some.front().x = some.front().x + big(q);
    some.back().y = some.back().y - big(3 * q);
    if (recover_secret(some, big(q)) != big(secret)) {
        return "recover";
    }
    some.push_back(some.front());
    return holds(!recover_secret(some, big(q)) && !recover_secret(some, big(q * 2)), "twice the same");
}
auto open_shares(i64 which, i64 secret, const Numbers& raw, i64 change) -> fuzz::Verdict {
    const PrimeGroup g = group_of(which);
    const Small s = kGroups.at(size(which));
    Bigs a;
    std::ranges::for_each(raw, [&](i64 x) { a.push_back(big(mod(x, s.q))); });
    const auto open = share_commitments(g, big(mod(secret, s.q)), a);
    const auto made = share_secret(big(mod(secret, s.q)), a, size(s.q - 1), g.order());
    if (open.size() != raw.size() + 1 || open.front() != g.public_key(big(secret))) {
        return "commitments";
    }
    return holds(std::ranges::all_of(*made, [&](Share x) {
                     const bool good = verify_share(g, open, x);
                     x.y = x.y + big(change);
                     return good && verify_share(g, open, x) == (change % s.q == 0);
                 }) && !verify_share(g, {}, made->front()) && !verify_share(g, Bigs{big(0)}, made->front()),
                 "Feldman");
}
// The same with long numbers: p = 2 q + 1 with 127 bits, and the square 4 as generator.
auto long_numbers(i64 a, i64 b, i64 c) -> fuzz::Verdict {
    static const auto group = [] {
        // The first safe prime above 2^126.
        BigInt q = big(2).pow(125) + big(1);
        while (true) {
            if (auto g = PrimeGroup::make(big(2) * q + big(1), q, big(4))) {
                return *g;
            }
            q = q + big(2);
        }
    }();
    const BigInt x = big(a) * big(b) + big(c);
    const BigInt y = big(b) * big(c) - big(a);
    const BigInt key = group.public_key(x);
    const auto cipher = elgamal_encrypt(group, key, group.public_key(y), big(c));
    const auto made = share_secret(big(5), Bigs{key.divmod(group.order())->second, big(3)}, 5, group.order());
    return holds(shared_key(group, y, key) == shared_key(group, x, group.public_key(y)) && elgamal_decrypt(group, x, *cipher) == group.public_key(y) && verify_knowledge(group, key, prove_knowledge(group, x, y, big(a))) && recover_secret(std::span(*made).subspan(2), group.order()) == big(5), "long numbers");
}
auto any_size(i64 a, i64 b, i64 bits) -> fuzz::Verdict {
    const BigInt huge = big(2).pow(static_cast<std::uint64_t>(bits)) + big(1);
    const BigInt x = big(a);
    const BigInt y = big(b);
    std::size_t some = 0;
    const auto use = [&](const auto& r) { some += r.has_value() ? 1U : 0U; };
    use(PrimeGroup::make(x, y, x));
    use(PrimeGroup::make(huge, y, x));
    use(PaillierKey::make(x, y));
    use(PaillierKey::make(huge, y));
    use(paillier_encrypt(huge, x, y));
    use(paillier_encrypt(x, y, big(1)));
    use(paillier_add(huge, x, y));
    use(paillier_add(x, y, x));
    use(share_secret(x, Bigs{y, y}, static_cast<std::size_t>(b), y));
    use(share_secret(x, Bigs{y, y}, 3, huge));
    use(recover_secret(std::vector<Share>{{.x = x, .y = y}, {.x = huge, .y = huge}}, y));
    const PrimeGroup g = group_of(0);
    const Proof p = prove_knowledge(g, huge, x, y);
    use(secret_of_proofs(g, p, {.commitment = p.commitment, .challenge = huge, .response = x}));
    return holds(some <= 10 && verify_knowledge(g, g.public_key(huge), p), "never");
}

}  // namespace

auto main() -> int {
    const auto which = fuzz::integers(0, 5);
    const auto exponent = fuzz::integers(-60, 60);
    const auto any = fuzz::integers(std::numeric_limits<i64>::min(), std::numeric_limits<i64>::max());
    const auto primes = fuzz::mixed(fuzz::one_of(std::vector<i64>{2, 3, 5, 7, 11, 13, 17, 19, 23}), fuzz::integers(-2, 25), 0.2);
    return fuzz::Suite("fuzz: nimblecas.cryptographic_protocols", 150)
        .law("PrimeGroup", groups, fuzz::mixed(fuzz::one_of(std::vector<i64>{3, 7, 11, 23, 31, 43, 47}), fuzz::integers(-3, 60), 0.2), primes, fuzz::integers(-1, 12), exponent)
        .function("shared_key", messages, which, exponent, exponent, exponent, fuzz::integers(-3, 50))
        .function("elgamal_encrypt", messages, which, exponent, exponent, exponent, fuzz::integers(-3, 50))
        .function("elgamal_decrypt", messages, which, exponent, exponent, exponent, fuzz::integers(0, 110))
        .law("PaillierKey", paillier, primes, primes, fuzz::integers(-2, 300), fuzz::integers(-2, 300), fuzz::integers(-2, 300))
        .function("paillier_encrypt", paillier, fuzz::one_of(std::vector<i64>{11, 13, 17}), fuzz::one_of(std::vector<i64>{7, 19, 23}), fuzz::integers(-2, 300), fuzz::integers(0, 80), fuzz::integers(-2, 300))
        .function("paillier_add", paillier, fuzz::one_of(std::vector<i64>{11, 13, 17}), fuzz::one_of(std::vector<i64>{7, 19, 23}), fuzz::integers(0, 80), fuzz::integers(0, 80), fuzz::integers(1, 80))
        .function("commit", commitments, which, exponent, exponent, exponent, fuzz::integers(-1, 50))
        .function("prove_knowledge", proofs, which, exponent, exponent, exponent, exponent)
        .function("verify_knowledge", proofs, which, exponent, exponent, exponent, exponent)
        .function("simulate_proof", proofs, which, exponent, exponent, exponent, exponent)
        .function("secret_of_proofs", proofs, which, exponent, exponent, exponent, exponent)
        .function("share_secret", shares, fuzz::mixed(primes, fuzz::one_of(std::vector<i64>{101, 103, 107}), 0.6), fuzz::integers(-1, 25), fuzz::vectors_of(fuzz::integers(0, 30), 0, 5), fuzz::integers(0, 12), fuzz::integers(0, 20))
        .function("recover_secret", shares, fuzz::one_of(std::vector<i64>{31, 101, 1009}), fuzz::integers(0, 30), fuzz::vectors_of(fuzz::integers(0, 30), 0, 5), fuzz::integers(6, 12), fuzz::integers(0, 20))
        .function("share_commitments", open_shares, which, exponent, fuzz::vectors_of(exponent, 0, 4), exponent)
        .function("verify_share", open_shares, which, exponent, fuzz::vectors_of(exponent, 0, 4), exponent)
        .law("long_numbers", long_numbers, any, any, any)
        .law("any_size", any_size, any, any, fuzz::integers(0, 5000))
        .run();
}
