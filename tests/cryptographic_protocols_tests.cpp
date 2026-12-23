// Tests for nimblecas.cryptographic_protocols: the group of 11 elements modulo 23, by hand, and
// Shamir's scheme with the numbers of a common example (secret 1234, coefficients 166 and 94, prime 1613).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.cryptographic_protocols;
import nimblecas.bigint;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::protocols;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto big(std::int64_t x) -> BigInt { return BigInt::from_i64(x); }
// 2 has the order 11 modulo 23: 2 4 8 16 9 18 13 3 6 12 1.
auto small() -> PrimeGroup { return PrimeGroup::make(big(23), big(11), big(2)).value(); }

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.cryptographic_protocols")
        .test("the group",
              [](TestContext& t) {
                  const auto g = small();
                  t.expect(g.contains(big(13)) && !g.contains(big(5)) && !g.contains(big(0)) && !g.contains(big(25)) && g.power(big(2), big(-1)) == big(12) && g.multiply(big(12), big(2)) == big(1) && !g.power(big(5), big(1)) && g.public_key(big(7)) == big(13), "elements");
                  t.expect(!PrimeGroup::make(big(23), big(11), big(5)) && !PrimeGroup::make(big(23), big(7), big(2)) && !PrimeGroup::make(big(21), big(5), big(4)) && !PrimeGroup::make(big(23), big(11), big(1)) && !PrimeGroup::make(big(23), big(22), big(5)), "refused");
              })
        .test("keys and messages",
              [](TestContext& t) {
                  const auto g = small();
                  // 2^3 = 8 and 2^7 = 13; 2^21 = 2^10 = 12.
                  t.expect(shared_key(g, big(3), big(13)) == big(12) && shared_key(g, big(7), big(8)) == big(12), "one key");
                  const auto c = elgamal_encrypt(g, big(13), big(9), big(3)).value();
                  t.expect(c == ElGamalCipher{.hint = big(8), .body = big(108 % 23)} && elgamal_decrypt(g, big(7), c) == big(9) && !elgamal_encrypt(g, big(13), big(5), big(3)), "ElGamal");
                  const auto key = PaillierKey::make(big(7), big(11)).value();
                  const auto a = paillier_encrypt(key.modulus(), big(42), big(23)).value();
                  t.expect(a == big(3840) && key.decrypt(a) == big(42) && key.decrypt(paillier_add(big(77), a, paillier_encrypt(big(77), big(50), big(2)).value()).value()) == big(15), "Paillier");
                  t.expect(!PaillierKey::make(big(7), big(7)) && !PaillierKey::make(big(3), big(7)) && !paillier_encrypt(big(77), big(77), big(2)) && !paillier_encrypt(big(77), big(1), big(7)), "refused");
              })
        .test("proofs",
              [](TestContext& t) {
                  const auto g = small();
                  const auto proof = prove_knowledge(g, big(7), big(4), big(5));
                  t.expect(proof == Proof{.commitment = big(16), .challenge = big(5), .response = big(39 % 11)} && verify_knowledge(g, big(13), proof) && !verify_knowledge(g, big(8), proof), "a proof");
                  t.expect(secret_of_proofs(g, proof, prove_knowledge(g, big(7), big(4), big(6))) == big(7) && !secret_of_proofs(g, proof, proof), "a nonce twice");
                  t.expect(verify_knowledge(g, big(13), simulate_proof(g, big(13), big(9), big(1)).value()) && commit(g, big(3), big(2), big(1)) == big(12) && !commit(g, big(5), big(2), big(1)), "without the secret");
              })
        .test("shared secrets",
              [](TestContext& t) {
                  const std::vector<BigInt> coefficients{big(166), big(94)};
                  const auto shares = share_secret(big(1234), coefficients, 6, big(1613)).value();
                  t.expect(shares[0].y == big(1494) && shares[1].y == big(329) && shares[2].y == big(965) && shares[3].y == big(176) && shares[4].y == big(1188) && shares[5].y == big(775), "six shares");
                  t.expect(recover_secret(std::vector{shares[1], shares[3], shares[4]}, big(1613)) == big(1234) && recover_secret(std::vector{shares[1], shares[3]}, big(1613)) != big(1234) && !recover_secret(std::vector{shares[1], shares[1]}, big(1613)) && !recover_secret({}, big(1613)) && !share_secret(big(1), {}, 7, big(7)), "three are enough");
                  const auto g = small();
                  const std::vector<BigInt> a{big(3), big(8)};
                  const auto open = share_commitments(g, big(5), a);
                  const auto ours = share_secret(big(5), a, 4, big(11)).value();
                  t.expect(open.size() == 3 && std::ranges::all_of(ours, [&](const Share& s) { return verify_share(g, open, s); }) && !verify_share(g, open, {.x = big(1), .y = ours[1].y}) && !verify_share(g, {}, ours[0]), "Feldman");
              })
        .run();
}
