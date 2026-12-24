# `nimblecas.bernoulli_polynomials` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/bernoulli_polynomials/bernoulli_polynomials.cppm`

Polynomials and numbers of Bernoulli and Euler, computed exactly, DLMF chapter 24. The module has the single polynomials, the generalized polynomials of DLMF 24.16(i), and those with a Dirichlet character of 24.16(ii). It also has the periodic functions, the Genocchi and tangent numbers, and sums of powers. The same sequences appear as Sheffer sequences in `nimblecas.umbral`, and the Euler numbers are in `nimblecas.bigcombinatorics`. Every function returns a `Result`. The results are exact, so this module has no floating-point accuracy.

| Function | Signature | Definition |
|---|---|---|
| `bernoulli_polynomial` | `auto bernoulli_polynomial(std::int64_t n) -> Result<BigRationalPoly>` | B_n(x), DLMF 24.2(i) |
| `euler_polynomial` | `auto euler_polynomial(std::int64_t n) -> Result<BigRationalPoly>` | E_n(x), DLMF 24.2(ii) |
| `bernoulli_number` | `auto bernoulli_number(std::int64_t n) -> Result<BigRational>` | B_n = B_n(0), with B_1 = -1/2 |
| `generalized_bernoulli_polynomial` | `auto generalized_bernoulli_polynomial(std::int64_t n, std::int64_t l) -> Result<BigRationalPoly>` | B_n^(l)(x), from (t / (e^t - 1))^l e^(xt), DLMF 24.16(i). The order l may be of either sign. |
| `generalized_euler_polynomial` | `auto generalized_euler_polynomial(std::int64_t n, std::int64_t l) -> Result<BigRationalPoly>` | E_n^(l)(x), from (2 / (e^t + 1))^l e^(xt), DLMF 24.16(i). The order l may be of either sign. |
| `periodic_bernoulli` | `auto periodic_bernoulli(std::int64_t n, const BigRational& x) -> Result<BigRational>` | the periodic function with period 1 that equals B_n(x) for 0 <= x < 1, DLMF 24.2(iii) |
| `periodic_euler` | `auto periodic_euler(std::int64_t n, const BigRational& x) -> Result<BigRational>` | the function that equals E_n(x) for 0 <= x < 1 and has E~_n(x + 1) = -E~_n(x), DLMF 24.2(iii) |
| `genocchi_number` | `auto genocchi_number(std::int64_t n) -> Result<BigInt>` | G_n = 2 (1 - 2^n) B_n, DLMF 24.15(i) |
| `tangent_number` | `auto tangent_number(std::int64_t n) -> Result<BigInt>` | T_n, with tan t = sum of T_n t^n / n!, DLMF 24.15(ii) |
| `power_sum_polynomial` | `auto power_sum_polynomial(std::int64_t n) -> Result<BigRationalPoly>` | the polynomial S with S(m) = 1^n + 2^n + ... + m^n, DLMF 24.4(iii) |
| `CyclotomicRational` | `struct CyclotomicRational { diophantine::CyclotomicInteger numerator; BigInt denominator; }` | a value of the form numerator / denominator, with the numerator in the cyclotomic integers |
| `bernoulli_numbers` | `auto bernoulli_numbers(std::int64_t n) -> Result<std::vector<BigRational>>` | B_0 .. B_n together, for n up to 5000 |
| `character_bernoulli_number` | `auto character_bernoulli_number(std::int64_t n, const diophantine::DirichletCharacter& chi) -> Result<CyclotomicRational>` | B_(n, chi) = f^(n - 1) sum over a = 1, ..., f of chi(a) B_n(a / f), for a character chi modulo f, DLMF 24.16(ii) |

For `CyclotomicRational`, the denominator is positive and as small as possible. For a modulus f that is not the conductor of chi, the module returns the number as it is, with chi(a) = 0 for a not prime to f.

`bernoulli_number` was called `exact_bernoulli_number` earlier.

## Limits and accuracy

The results are exact. The module refuses an order above these limits:

- an order above 400 for the single polynomials and the numbers;
- an order above 150 for the generalized polynomials;
- abs(l) above 100 for the generalized polynomials.

## Errors

| Error | When |
|---|---|
| `domain_error` | a negative order; a malformed Dirichlet character |
| `not_implemented` | an order above 400 (150 for the generalized polynomials, and abs(l) > 100 for them) |

## Example

From `tests/bernoulli_polynomials_tests.cpp`: `bernoulli_number(60)` is -1215233140483755572040304994079820246041491/56786730.

```cpp
import nimblecas.core;
import nimblecas.bernoulli_polynomials;

auto b60 = nimblecas::bernoulli_number(60);  // Result<BigRational>
```

## Tests

`tests/bernoulli_polynomials_tests.cpp` checks the polynomials against reference values from sympy. The generalized polynomials are checked against a series of the generating function. The file checks B_7, B_0, B_1, E_6, E_0, the generalized B_4^(3), E_4^(3), B_3^(-2) and E_3^(-2), and the sum of cubes. It checks B_60, B_1, B_9 = 0, and the first Genocchi and tangent numbers. It checks the periodic functions at several points. It checks the character numbers modulo 4, with chi(3) = -1, for n = 1, 2, 3 and 5. The refusals check a negative order, orders above the limits, and malformed characters.

`tests/fuzz/bernoulli_polynomials_fuzz.cpp` checks the difference equations and the derivatives of DLMF 24.4 and 24.16. For the generalized polynomials it checks the difference between x + 1 and x, and the step from l to l - 1. It checks that the single polynomials agree with the sequences of `nimblecas.umbral`, and that E_n = 2^n E_n(1/2) is the Euler number. It checks the periodicity of the periodic functions. For the tangent numbers it checks the convolution of tan' = 1 + tan^2. It checks the Genocchi numbers against the tangent numbers. It checks the sum of powers by a difference in m. For the character numbers it checks the principal character modulo a prime, and a parity rule. The harness also calls each function on arbitrary arguments.
