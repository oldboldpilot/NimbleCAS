// Known answers for nimblecas.integers. Sources: OEIS by sequence number, and classical
// factorizations (Euler for F5, Landry for F6, Cole for 2^67 - 1).
// @author Olumuyiwa Oluwasanmi

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.integers;
import nimblecas.testing;

using namespace nimblecas;
using namespace nimblecas::integers;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

namespace {

auto bi(std::string_view s) -> BigInt { return BigInt::from_string(s).value_or(BigInt::from_i64(-987654321)); }
auto n64(std::int64_t v) -> BigInt { return BigInt::from_i64(v); }
auto two_to(std::uint64_t k) -> BigInt { return n64(2).pow(k); }

auto same(const Result<std::vector<BigInt>>& got, std::initializer_list<std::int64_t> want)
    -> bool {
    return got && std::ranges::equal(*got, want, [](const BigInt& a, std::int64_t b) {
               return a == n64(b);
           });
}

auto is(const Result<std::optional<BigInt>>& got, std::int64_t want) -> bool {
    return got && *got && **got == n64(want);
}
auto none(const Result<std::optional<BigInt>>& got) -> bool { return got && !*got; }

template <class F>
auto table(TestContext& t, F f, std::initializer_list<std::int64_t> want, std::string_view what)
    -> void {
    std::int64_t n = 0;
    for (const std::int64_t value : want) {
        const auto got = f(n64(++n));
        t.expect_that(got, [&](const auto& value_part) { return value_part == std::remove_cvref_t<decltype(value_part)>(value); }, std::format("{}({})", what, n));
    }
}

auto factors_as(const BigInt& n, const std::vector<std::pair<std::string, std::uint32_t>>& want,
                bool proved) -> bool {
    const auto f = factor(n);
    return f && f->complete() &&
           std::ranges::equal(f->primes, want, [&](const PrimePower& p, const auto& w) {
               return p.prime == bi(w.first) && p.exponent == w.second && p.proved == proved;
           });
}

}  // namespace

auto main() -> int {
    return TestSuite("nimblecas.integers")
        .test("primality",
              [](TestContext& t) {
                  t.expect(primality(n64(-7)) == Primality::not_prime, "-7");
                  t.expect(primality(n64(1)) == Primality::not_prime, "1");
                  t.expect(primality(n64(41)) == Primality::prime, "41");
                  t.expect(primality(n64(43)) == Primality::prime, "43");
                  // OEIS A014233: the least strong pseudoprimes to the first k prime bases.
                  for (const std::string_view psp :
                       {"2047", "1373653", "25326001", "3215031751", "2152302898747",
                        "3474749660383", "341550071728321", "3825123056546413051",
                        "318665857834031151167461", "3317044064679887385961981"}) {
                      t.expect(primality(bi(psp)) == Primality::not_prime, psp);
                      t.expect(passes_baillie_psw(bi(psp)) == false, psp);
                  }
                  // OEIS A217255, strong Lucas pseudoprimes: the base 2 test must reject them.
                  for (const std::int64_t n : {5459, 5777, 10877, 16109, 18971}) {
                      t.expect(passes_baillie_psw(n64(n)) == false, std::to_string(n));
                  }
                  t.expect(primality(two_to(89) - n64(1)) == Primality::prime, "M89");
                  t.expect(primality(two_to(127) - n64(1)) == Primality::prime, "M127");
                  t.expect(passes_baillie_psw(two_to(521) - n64(1)) == true, "M521");
                  t.expect(primality(two_to(128) + n64(1)) == Primality::not_prime, "F7");
                  t.expect(primality(two_to(2049)) ==
                               std::unexpected(MathError::overflow),
                           "size guard");
              })
        .test("certificates",
              [](TestContext& t) {
                  const BigInt m127 = two_to(127) - n64(1);
                  const auto c = certify_prime(m127);
                  t.expect(c && *c && !(*c)->steps.empty(), "M127 certified");
                  if (!c || !*c) {
                      return;
                  }
                  t.expect(verify_certificate(m127, **c) == true, "M127 verifies");
                  t.expect(verify_certificate(two_to(107) - n64(1), **c) == false,
                           "certificate of another number");
                  auto forged = **c;
                  forged.steps.front().witnesses.clear();
                  t.expect(verify_certificate(m127, forged) == false, "no witnesses");
                  forged = **c;
                  forged.steps.front().witnesses.front().base = n64(1);
                  t.expect(verify_certificate(m127, forged) == false, "base 1 witnesses nothing");
                  t.expect(certify_prime(n64(91)) == Result<std::optional<PrimalityCertificate>>{
                                                         std::nullopt},
                           "91 is composite");
                  t.expect(verify_certificate(n64(97), PrimalityCertificate{}) == true,
                           "below the bound");
              })
        .test("factoring",
              [](TestContext& t) {
                  t.expect(factors_as(two_to(32) + n64(1), {{"641", 1}, {"6700417", 1}}, true),
                           "F5");
                  t.expect(factors_as(two_to(64) + n64(1),
                                      {{"274177", 1}, {"67280421310721", 1}}, true),
                           "F6");
                  t.expect(factors_as(two_to(67) - n64(1),
                                      {{"193707721", 1}, {"761838257287", 1}}, true),
                           "2^67 - 1");
                  t.expect(factors_as(n64(-360), {{"2", 3}, {"3", 2}, {"5", 1}}, true), "-360");
                  t.expect(factors_as(n64(1000003).pow(5), {{"1000003", 5}}, true), "prime power");
                  t.expect(factors_as(n64(1), {}, true), "1");
                  t.expect(factor(n64(0)) == std::unexpected(MathError::domain_error), "0");
                  // Two primes near 10^30 are out of reach of a tiny budget: said so, not guessed.
                  const BigInt hard = bi("1000000000000000000000000000057") *
                                      bi("2000000000000000000000000000071");
                  const auto f = factor(hard, Budget{.trial_limit = 100,
                                                     .rho_iterations = 100,
                                                     .p1_bound = 100,
                                                     .ecm_bound = 100,
                                                     .ecm_curves = 1});
                  t.expect(f && !f->complete() && f->unfactored.size() == 1 &&
                               f->unfactored.front() == hard,
                           "undecided");
                  t.expect(totient(hard, Budget{100, 100, 100, 100, 1}) ==
                               std::unexpected(MathError::not_converged),
                           "totient undecided");
              })
        .test("single_methods",
              [](TestContext& t) {
                  const BigInt n = two_to(67) - n64(1);
                  const auto splits = [&](const Result<std::optional<BigInt>>& g) {
                      return g && *g && (**g == n64(193707721) || **g == bi("761838257287"));
                  };
                  t.expect(splits(pollard_rho(n, 200000)), "rho");
                  // 193707721 - 1 = 2^3 3^3 5 67 2677.
                  t.expect(splits(pollard_p_minus_1(n, 3000)), "p - 1, stage 1");
                  t.expect(pollard_p_minus_1(n64(193707721) * n64(1000000000039), 200) ==
                               Result<std::optional<BigInt>>{std::optional{n64(193707721)}},
                           "p - 1, stage 2");
                  t.expect(splits(elliptic_curve_factor(n, 5000, 200, 7)), "elliptic curves");
                  t.expect(pollard_rho(n64(10007), 100000) == Result<std::optional<BigInt>>{
                                                                   std::nullopt},
                           "nothing found for a prime");
                  t.expect(pollard_rho(n64(3), 10) == std::unexpected(MathError::domain_error),
                           "n < 4");
              })
        .test("multiplicative_functions",
              [](TestContext& t) {
                  // OEIS A008683, A000010, A002322, A008836, A007947, A000203, A001157.
                  table(t, [](const BigInt& n) { return moebius(n); },
                        {1, -1, -1, 0, -1, 1, -1, 0, 0, 1, -1, 0, -1, 1, 1, 0}, "mu");
                  table(t, [](const BigInt& n) { return liouville(n); },
                        {1, -1, -1, 1, -1, 1, -1, -1, 1, 1, -1, -1}, "lambda");
                  const std::array<std::int64_t, 16> phi{1, 1, 2, 2, 4, 2, 6,  4,
                                                         6, 4, 10, 4, 12, 6, 8, 8};
                  const std::array<std::int64_t, 16> car{1, 1, 2, 2, 4, 2, 6,  2,
                                                         6, 4, 10, 2, 12, 6, 4, 4};
                  const std::array<std::int64_t, 16> rad{1,  2, 3,  2,  5,  6,  7,  2,
                                                         3, 10, 11, 6, 13, 14, 15, 2};
                  const std::array<std::int64_t, 16> sig{1,  3,  4,  7,  6,  12, 8,  15,
                                                         13, 18, 12, 28, 14, 24, 24, 31};
                  const std::array<std::int64_t, 8> sig2{1, 5, 10, 21, 26, 50, 50, 85};
                  for (std::size_t i = 0; i < phi.size(); ++i) {
                      const BigInt n = n64(static_cast<std::int64_t>(i) + 1);
                      t.expect(totient(n) == n64(phi[i]), "phi");
                      t.expect(carmichael_lambda(n) == n64(car[i]), "carmichael");
                      t.expect(radical(n) == n64(rad[i]), "radical");
                      t.expect(divisor_sigma(n, 1) == n64(sig[i]), "sigma");
                  }
                  for (std::size_t i = 0; i < sig2.size(); ++i) {
                      t.expect(divisor_sigma(n64(static_cast<std::int64_t>(i) + 1), 2) ==
                                   n64(sig2[i]),
                               "sigma_2");
                  }
                  t.expect(same(all_divisors(n64(28)), {1, 2, 4, 7, 14, 28}), "divisors");
                  // c_q(1) = mu(q), c_q(q) = phi(q), and c_12(2) = 2.
                  t.expect(ramanujan_sum(n64(30), n64(1)) == n64(-1), "c_30(1)");
                  t.expect(ramanujan_sum(n64(30), n64(30)) == n64(8), "c_30(30)");
                  t.expect(ramanujan_sum(n64(12), n64(2)) == n64(2), "c_12(2)");
                  t.expect(totient(n64(0)) == std::unexpected(MathError::domain_error), "phi(0)");
              })
        .test("dirichlet_series",
              [](TestContext& t) {
                  const std::vector<BigInt> ones(12, n64(1));
                  const auto mu = dirichlet_inverse(ones);
                  t.expect(same(mu, {1, -1, -1, 0, -1, 1, -1, 0, 0, 1, -1, 0}), "1^-1 = mu");
                  // 1 * 1 = d(n), OEIS A000005.
                  t.expect(same(dirichlet_convolution(ones, ones),
                                {1, 2, 2, 3, 2, 4, 2, 4, 3, 4, 2, 6}),
                           "1 * 1");
                  t.expect(dirichlet_inverse({n64(2)}) == std::unexpected(MathError::inexact),
                           "not integral");
                  t.expect(dirichlet_inverse({}) == std::unexpected(MathError::domain_error),
                           "empty");
              })
        .test("primes",
              [](TestContext& t) {
                  // OEIS A006880 and A006988.
                  const std::array<std::uint64_t, 9> counts{
                      4, 25, 168, 1229, 9592, 78498, 664579, 5761455, 50847534};
                  const std::array<std::uint64_t, 8> nth{
                      29, 541, 7919, 104729, 1299709, 15485863, 179424673, 2038074743};
                  std::uint64_t x = 1;
                  for (std::size_t i = 0; i < counts.size(); ++i) {
                      x *= 10;
                      t.expect(prime_count(x) == counts[i], "pi(10^k)");
                      if (i < nth.size() - 1) {
                          t.expect(nth_prime(x) == nth[i], "p(10^k)");
                      }
                  }
                  t.expect(prime_count(10000000000ULL) == std::uint64_t{455052511}, "pi(10^10)");
                  t.expect(nth_prime(1) == std::uint64_t{2}, "p_1");
                  t.expect(nth_prime(6) == std::uint64_t{13}, "p_6");
                  t.expect(prime_count(1) == std::uint64_t{0}, "pi(1)");
                  t.expect_that(primes_up_to(30), [&](const auto& value) { return value.size() == 10; }, "primes to 30");
                  t.expect(nth_prime(0) == std::unexpected(MathError::domain_error), "p_0");
              })
        .test("residue_symbols_and_orders",
              [](TestContext& t) {
                  t.expect(kronecker_symbol(n64(2), n64(15)) == 1, "(2/15)");
                  t.expect(kronecker_symbol(n64(-4), n64(3)) == -1, "(-4/3)");
                  t.expect(kronecker_symbol(n64(5), n64(2)) == -1, "(5/2)");
                  t.expect(kronecker_symbol(n64(-1), n64(-1)) == -1, "(-1/-1)");
                  t.expect(kronecker_symbol(n64(1), n64(0)) == 1, "(1/0)");
                  t.expect(multiplicative_order(n64(10), n64(7)) == n64(6), "ord 10 mod 7");
                  t.expect(multiplicative_order(n64(2), n64(1093 * 1093)) == n64(364),
                           "Wieferich 1093");
                  t.expect(multiplicative_order(n64(2), n64(4)) ==
                               std::unexpected(MathError::domain_error),
                           "not a unit");
                  // OEIS A001918, least primitive roots of the primes.
                  const std::array<std::pair<int, int>, 12> roots{{{2, 1}, {3, 2}, {5, 2}, {7, 3},
                                                                   {11, 2}, {13, 2}, {17, 3},
                                                                   {19, 2}, {23, 5}, {29, 2},
                                                                   {31, 3}, {41, 6}}};
                  for (const auto& [p, g] : roots) {
                      t.expect(is(primitive_root(n64(p)), g), "A001918");
                  }
                  t.expect(is(primitive_root(n64(409)), 21), "409");
                  t.expect(none(primitive_root(n64(8))), "8 has none");
                  t.expect(none(primitive_root(n64(15))), "15 has none");
                  t.expect(is(primitive_root(n64(1)), 0), "1");
                  t.expect(is_primitive_root(n64(3), n64(98)) == true, "3 mod 98");
              })
        .test("discrete_logarithm",
              [](TestContext& t) {
                  t.expect(is(discrete_log(n64(5), n64(18), n64(23)), 12),
                           "5^12 = 18 mod 23");
                  // The order of the group modulo 2^61 - 1 is smooth enough for Pohlig-Hellman.
                  const BigInt p = two_to(61) - n64(1);
                  const BigInt x = bi("1234567890123456");
                  t.with(n64(37).modpow(x, p), "modpow gives a value", [&](const BigInt& h) {
                      const auto found = discrete_log(n64(37), h, p);
                      t.expect(found && *found && **found == x, "mod M61");
                  });
                  t.expect(none(discrete_log(n64(4), n64(3), n64(7))),
                           "3 is not a power of 4 mod 7");
                  t.expect(is(discrete_log(n64(2), n64(0), n64(8)), 3),
                           "nilpotent");
                  t.expect(is(discrete_log(n64(6), n64(1), n64(8)), 0), "x = 0");
                  // 2000000000123 = 2q + 1 is a safe prime: the order of 2 has the prime factor q
                  // above 10^12, too large for the table.
                  t.expect(discrete_log(n64(2), n64(3), n64(2000000000123)) ==
                               std::unexpected(MathError::not_converged),
                           "undecided");
              })
        .test("modular_roots",
              [](TestContext& t) {
                  t.expect(same(square_roots_mod(n64(2), n64(7)), {3, 4}), "sqrt 2 mod 7");
                  t.expect(same(square_roots_mod(n64(3), n64(7)), {}), "non-residue");
                  t.expect(same(square_roots_mod(n64(1), n64(8)), {1, 3, 5, 7}), "mod 8");
                  t.expect(same(square_roots_mod(n64(0), n64(27)), {0, 9, 18}), "zero");
                  t.expect(same(square_roots_mod(n64(9), n64(27)), {3, 6, 12, 15, 21, 24}),
                           "9 mod 27");
                  t.expect(same(roots_mod(n64(6), 3, n64(7)), {3, 5, 6}), "cube roots");
                  t.expect(same(square_roots_mod(n64(5), n64(1)), {0}), "mod 1");
                  const BigInt p = bi("1000000007");
                  const auto r = square_roots_mod(n64(5 * 5), p.pow(3));
                  t.expect(r && r->size() == 2 && r->front() == n64(5), "Hensel");
                  t.expect(square_roots_mod(n64(0), two_to(60)) ==
                               std::unexpected(MathError::overflow),
                           "too many roots");
                  t.expect(roots_mod(n64(1), 0, n64(7)) ==
                               std::unexpected(MathError::domain_error),
                           "k = 0");
              })
        .test("integer_roots",
              [](TestContext& t) {
                  t.expect(integer_root(n64(1000), 3) == IntegerRoot{n64(10), true}, "1000");
                  t.expect(integer_root(n64(1023), 10) == IntegerRoot{n64(1), false}, "1023");
                  t.expect(integer_root(n64(-30), 3) == IntegerRoot{n64(-3), false}, "-30");
                  t.expect(integer_root(n64(0), 5) == IntegerRoot{n64(0), true}, "0");
                  t.expect(integer_root(two_to(2000), 2) == IntegerRoot{two_to(1000), true},
                           "large");
                  t.expect(integer_root(n64(-4), 2) == std::unexpected(MathError::domain_error),
                           "even root of a negative");
              })
        .run();
}
