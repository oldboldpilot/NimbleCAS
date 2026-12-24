// NimbleCAS: products over all primes and the constants made of them, with any number of digits and a proved bound of the error.
// @author Olumuyiwa Oluwasanmi
//
// The product of f(1/p) for a rational function f is taken directly for the primes up to a B. Beyond, its logarithm is the sum of c_k P_B(k), with the
// Taylor coefficients c_k of log f and P_B(k) the sum of p^-k over the primes above B, which is the sum of mu(n)/n log zeta_B(n k), zeta_B(s) being zeta(s)
// without the factors of the primes up to B. All of it is ball arithmetic, and what is left out is bounded by the integral of x^-k. So no list of
// primes beyond a few hundred is needed. nimblecas.euler_products has the same in double precision.
//
// Every function takes a number of bits and gives a middle and a radius, below 2^-prec times the value. domain_error for prec < 2,
// not_implemented for prec > 4000: the time grows with its third power and more.

export module nimblecas.euler_constants;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.big_ball;

export namespace nimblecas {

// f(u) = numerator / denominator, polynomials in u = 1/p with whole coefficients from u^0 on, both starting with 1.
struct EulerFactor {
    std::vector<BigInt> numerator{BigInt::from_i64(1)};
    std::vector<BigInt> denominator{BigInt::from_i64(1)};
};
// The product of f(1/p) over the primes p >= first. Exactly 0 where a factor is 0. domain_error for other first coefficients and where f'(0) is not
// 0, as the product does not converge then; division_by_zero for a pole at a 1/p. not_implemented for degrees above 64 and coefficients above 10^6.
[[nodiscard]] auto prime_product(const EulerFactor& f, std::int64_t first, std::int64_t prec) -> Result<balls::Bounded>;

// P(s), the sum of p^-s over all primes, for s > 1; domain_error otherwise, not_implemented below 1.001.
[[nodiscard]] auto big_prime_zeta(const BigRational& s, std::int64_t prec) -> Result<balls::Bounded>;

enum class PrimeConstant : std::uint8_t {
    artin,               // of 1 - 1/(p (p - 1)): the density of the primes with a given primitive root, for most of them
    twin_primes,         // of 1 - 1/(p - 1)^2 for p >= 3: Hardy and Littlewood
    stephens,            // of 1 - p/(p^3 - 1)
    feller_tornier,      // (1 + the product of 1 - 2/p^2) / 2: numbers with an even number of primes to a power above 1
    totient,             // of 1 + 1/(p (p - 1)) = zeta(2) zeta(3) / zeta(6): Landau, the mean of n / phi(n)
    murata,              // of 1 + 1/(p - 1)^2
    taniguchi,           // of 1 - 3/p^3 + 2/p^4 + 1/p^5 - 1/p^6
    quadratic_class,     // of 1 - 1/(p^2 (p + 1)): class numbers of real quadratic fields
    carefree,            // of 1 - (2 p - 1)/p^3
    strongly_carefree,   // of 1 - (3 p - 2)/p^3: three numbers in pairs without common factors
    mertens,             // the limit of the sum of 1/p up to x less log log x
    landau_ramanujan,    // the density of the sums of two squares, times sqrt(log x)
};
[[nodiscard]] auto to_string_view(PrimeConstant c) -> std::string_view;
[[nodiscard]] auto prime_constant(PrimeConstant c, std::int64_t prec) -> Result<balls::Bounded>;

// The constants of Bendersky and Adamchik, A_k = exp(H_k B_(k+1) / (k + 1) - zeta'(-k)), from the products of j^(j^k): A_0 = sqrt(2 pi), and A_1 is that of Glaisher and
// Kinkelin. 0 <= k <= 200, domain_error below and not_implemented above.
[[nodiscard]] auto bendersky_constant(std::int64_t k, std::int64_t prec) -> Result<balls::Bounded>;

}  // namespace nimblecas
