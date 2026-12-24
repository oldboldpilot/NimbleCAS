// Polynomials and numbers of Bernoulli and Euler, exactly (DLMF 24): single polynomials, the generalized ones of
// 24.16(i) and those with a Dirichlet character of 24.16(ii), the periodic functions, the numbers of Genocchi and the
// tangent numbers, and sums of powers. nimblecas.umbral has the same sequences as Sheffer sequences and
// nimblecas.bigcombinatorics the Euler numbers.
// @author Olumuyiwa Oluwasanmi
//
// Errors, for all functions here: domain_error for a negative order and a character that is malformed; not_implemented for an order above 400 (150 for the generalized
// polynomials and |l| > 100).

export module nimblecas.bernoulli_polynomials;

import std;
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.bigratpoly;
import nimblecas.diophantine;

export namespace nimblecas {

// B_n(x) and E_n(x) (24.2(i), (ii)). B_n = B_n(0), with B_1 = -1/2.
[[nodiscard]] auto bernoulli_polynomial(std::int64_t n) -> Result<BigRationalPoly>;
[[nodiscard]] auto euler_polynomial(std::int64_t n) -> Result<BigRationalPoly>;
[[nodiscard]] auto bernoulli_number(std::int64_t n) -> Result<BigRational>;
// B_0 .. B_n together; not_implemented for n > 5000.
[[nodiscard]] auto bernoulli_numbers(std::int64_t n) -> Result<std::vector<BigRational>>;
// B_n^(l)(x) and E_n^(l)(x) for whole l of either sign, from (t / (e^t - 1))^l e^(xt) and (2 / (e^t + 1))^l e^(xt)
// (24.16(i)).
[[nodiscard]] auto generalized_bernoulli_polynomial(std::int64_t n, std::int64_t l) -> Result<BigRationalPoly>;
[[nodiscard]] auto generalized_euler_polynomial(std::int64_t n, std::int64_t l) -> Result<BigRationalPoly>;

// The functions with B~_n(x) = B_n(x) for 0 <= x < 1 and the period 1, and E~_n(x) = E_n(x) for 0 <= x < 1 with
// E~_n(x + 1) = -E~_n(x) (24.2(iii)).
[[nodiscard]] auto periodic_bernoulli(std::int64_t n, const BigRational& x) -> Result<BigRational>;
[[nodiscard]] auto periodic_euler(std::int64_t n, const BigRational& x) -> Result<BigRational>;

// G_n = 2 (1 - 2^n) B_n (24.15(i)) and T_n with tan t = sum T_n t^n / n! (24.15(ii)).
[[nodiscard]] auto genocchi_number(std::int64_t n) -> Result<BigInt>;
[[nodiscard]] auto tangent_number(std::int64_t n) -> Result<BigInt>;

// The polynomial S with S(m) = 1^n + 2^n + .. + m^n (24.4(iii)).
[[nodiscard]] auto power_sum_polynomial(std::int64_t n) -> Result<BigRationalPoly>;

// B_(n,chi) = f^(n-1) sum over a = 1 .. f of chi(a) B_n(a / f) for a character modulo f (24.16(ii)), as
// numerator / denominator with the denominator positive and as small as possible. A character that is not primitive is not
// replaced by its primitive one: chi(a) = 0 for every a that is not prime to f.
struct CyclotomicRational {
    diophantine::CyclotomicInteger numerator;
    BigInt denominator;
};
[[nodiscard]] auto character_bernoulli_number(std::int64_t n, const diophantine::DirichletCharacter& chi) -> Result<CyclotomicRational>;

}  // namespace nimblecas
