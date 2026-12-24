// Tests for nimblecas.euler_products with known answers.
// @author Olumuyiwa Oluwasanmi
//
// The constants are those of Finch, Mathematical Constants, and the OEIS: twin primes A005597, Artin A005596, Landau-Ramanujan A064533,
// Mertens A077761, and the prime zeta function against mpmath.primezeta.

import std;
import nimblecas.core;
import nimblecas.testing;
import nimblecas.euler_products;

using namespace nimblecas;
using nimblecas::testing::TestContext;
using nimblecas::testing::TestSuite;

auto main() -> int {
    return TestSuite("nimblecas.euler_products")
        .test("prime_zeta",
              [](TestContext& t) {
                  t.expect_that(prime_zeta(2.0), [](double v) { return std::abs(v - 0.45224742004106549) < 1e-13; }, "P(2)");
                  t.expect_that(prime_zeta(3.0), [](double v) { return std::abs(v - 0.17476263929944353) < 1e-13; }, "P(3)");
                  t.expect_that(prime_zeta(10.0), [](double v) { return std::abs(v - 0.00099360357443698) < 1e-15; }, "P(10)");
                  t.expect_error(prime_zeta(1.0), MathError::domain_error, "s = 1");
                  t.expect_error(prime_zeta(0.5), MathError::domain_error, "s < 1");
              })
        .test("prime_zeta_mod4",
              [](TestContext& t) {
                  // sum over odd primes of chi(p) p^(-s): at s = 2 it is -0.07420157 it is -0.09462 (-1/9 + 1/25 - 1/49 ...).
                  t.expect_that(prime_zeta_mod4(2.0), [](double v) { return std::abs(v - (-0.0946198929014051)) < 1e-10; }, "P_chi(2)");
                  // The primes 3 mod 4 at s = 2 sum to 0.14843365647.
                  t.expect_that(prime_zeta_residue(2.0, 3), [](double v) { return std::abs(v - 0.1484336564712353) < 1e-10; }, "p = 3 mod 4");
                  t.expect_that(prime_zeta_residue(2.0, 1), [](double v) { return std::abs(v - 0.0538137635698302) < 1e-10; }, "p = 1 mod 4");
                  t.expect_error(prime_zeta_residue(2.0, 2), MathError::domain_error, "residue 2");
              })
        .test("constants",
              [](TestContext& t) {
                  t.expect(std::abs(twin_prime_constant() - 0.66016181584686957) < 1e-11, "the twin prime constant");
                  t.expect(std::abs(artin_constant() - 0.37395581361920229) < 1e-12, "Artin's constant");
                  t.expect(std::abs(landau_ramanujan_constant() - 0.76422365358922066) < 1e-11, "the Landau-Ramanujan constant");
                  t.expect(std::abs(mertens_constant() - 0.26149721284764278) < 1e-11, "the Mertens constant");
              })
        .run();
}
