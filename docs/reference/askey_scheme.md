# `nimblecas.askey_scheme` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/askey_scheme/askey_scheme.cppm`

Exact orthogonal polynomials over the rationals, DLMF chapter 18. The module has the shifted families, the Jacobi, ultraspherical and Laguerre polynomials with rational parameters, the Hahn and Wilson classes, the polynomials of Bessel and Pollaczek, associated polynomials, and two families in two variables. The q-analogues are in `nimblecas.q_polynomials`. The polynomials are in x, or in the variable that is named. They use the normalization of DLMF. The parameters may have any value for which the coefficients are defined, also where the family is not orthogonal.

The results are exact. This module has no floating-point accuracy.

| Function | Signature | Definition |
|---|---|---|
| `kMaxAskeyOrder` | `constexpr std::int64_t kMaxAskeyOrder = 200` | the largest order the module accepts |
| `shifted_chebyshev_t` | `auto shifted_chebyshev_t(std::int64_t n) -> Result<BigRationalPoly>` | T*_n(x) = T_n(2x - 1), DLMF 18.7(i) |
| `shifted_chebyshev_u` | `auto shifted_chebyshev_u(std::int64_t n) -> Result<BigRationalPoly>` | U*_n(x) = U_n(2x - 1), DLMF 18.7(i) |
| `shifted_legendre` | `auto shifted_legendre(std::int64_t n) -> Result<BigRationalPoly>` | P*_n(x) = P_n(2x - 1), DLMF 18.7(i) |
| `exact_jacobi` | `auto exact_jacobi(std::int64_t n, const BigRational& alpha, const BigRational& beta) -> Result<BigRationalPoly>` | P_n^(alpha, beta)(x), DLMF 18.5(iii) |
| `exact_ultraspherical` | `auto exact_ultraspherical(std::int64_t n, const BigRational& lambda) -> Result<BigRationalPoly>` | C_n^(lambda)(x), DLMF 18.5(iii) |
| `exact_laguerre` | `auto exact_laguerre(std::int64_t n, const BigRational& alpha) -> Result<BigRationalPoly>` | L_n^(alpha)(x), DLMF 18.5(iii) |
| `hahn_polynomial` | `auto hahn_polynomial(std::int64_t n, const BigRational& alpha, const BigRational& beta, std::int64_t N) -> Result<BigRationalPoly>` | Q_n(x; alpha, beta, N), DLMF 18.20.5, for 0 <= n <= N |
| `krawtchouk_polynomial` | `auto krawtchouk_polynomial(std::int64_t n, const BigRational& p, std::int64_t N) -> Result<BigRationalPoly>` | K_n(x; p, N), DLMF 18.20.6, for 0 <= n <= N |
| `meixner_polynomial` | `auto meixner_polynomial(std::int64_t n, const BigRational& beta, const BigRational& c) -> Result<BigRationalPoly>` | M_n(x; beta, c), DLMF 18.20.7 |
| `charlier_polynomial` | `auto charlier_polynomial(std::int64_t n, const BigRational& a) -> Result<BigRationalPoly>` | C_n(x; a), DLMF 18.20.8 |
| `GaussianRational` | `struct GaussianRational { BigRational re; BigRational im; }` | a complex number with rational real and imaginary parts |
| `continuous_hahn_polynomial` | `auto continuous_hahn_polynomial(std::int64_t n, const GaussianRational& a, const GaussianRational& b) -> Result<BigRationalPoly>` | p_n(x; a, b, conj(a), conj(b)), DLMF 18.20.9. The coefficients are real. |
| `meixner_pollaczek_polynomial` | `auto meixner_pollaczek_polynomial(std::int64_t n, const BigRational& lambda, const BigRational& t) -> Result<BigRationalPoly>` | P_n^(lambda)(x; phi) with t = tan(phi / 2), so that cos(phi) and sin(phi) are rational. DLMF 18.20.10. |
| `wilson_polynomial` | `auto wilson_polynomial(std::int64_t n, const BigRational& a, const BigRational& b, const BigRational& c, const BigRational& d) -> Result<BigRationalPoly>` | W_n(y; a, b, c, d) in y = x^2, DLMF 18.26.1. It is symmetric in the parameters. |
| `continuous_dual_hahn_polynomial` | `auto continuous_dual_hahn_polynomial(std::int64_t n, const BigRational& a, const BigRational& b, const BigRational& c) -> Result<BigRationalPoly>` | S_n(y; a, b, c) in y = x^2, DLMF 18.26.2. It is symmetric in the parameters. |
| `racah_polynomial` | `auto racah_polynomial(std::int64_t n, const BigRational& alpha, const BigRational& beta, const BigRational& gamma, const BigRational& delta) -> Result<BigRationalPoly>` | R_n(y (y + gamma + delta + 1); alpha, beta, gamma, delta), DLMF 18.26.3, as a polynomial in the first argument |
| `dual_hahn_polynomial` | `auto dual_hahn_polynomial(std::int64_t n, const BigRational& gamma, const BigRational& delta, std::int64_t N) -> Result<BigRationalPoly>` | R_n(y (y + gamma + delta + 1); gamma, delta, N), DLMF 18.26.4, for 0 <= n <= N |
| `bessel_polynomial` | `auto bessel_polynomial(std::int64_t n, const BigRational& a) -> Result<BigRationalPoly>` | y_n(x; a) = 2F0(-n, n + a - 1; ; -x / 2), DLMF 18.34.1 |
| `pollaczek_polynomial` | `auto pollaczek_polynomial(std::int64_t n, const BigRational& lambda, const BigRational& a, const BigRational& b, const BigRational& c) -> Result<BigRationalPoly>` | P_n^(lambda)(x; a, b, c), DLMF 18.35.2. The recurrence coefficients have n + c in place of n. |
| `associated_jacobi` | `auto associated_jacobi(std::int64_t n, const BigRational& alpha, const BigRational& beta, const BigRational& c) -> Result<BigRationalPoly>` | an associated polynomial of DLMF 18.30. Its recurrence is that of the family with n + c for n, started with 0 for the order -1 and 1 for the order 0. The associated Legendre polynomials are the case alpha = beta = 0. |
| `associated_laguerre` | `auto associated_laguerre(std::int64_t n, const BigRational& alpha, const BigRational& c) -> Result<BigRationalPoly>` | an associated polynomial of DLMF 18.30, in the same sense as `associated_jacobi` |
| `associated_hermite` | `auto associated_hermite(std::int64_t n, const BigRational& c) -> Result<BigRationalPoly>` | an associated polynomial of DLMF 18.30, in the same sense as `associated_jacobi` |
| `disk_polynomial` | `auto disk_polynomial(std::int64_t m, std::int64_t n, const BigRational& alpha) -> Result<std::vector<BigRational>>` | R_(m,n)^(alpha)(z), DLMF 18.37.1, as the sum of c_j z^(m - j) conj(z)^(n - j). The result holds c_0, ..., c_min(m, n). |
| `triangle_polynomial` | `auto triangle_polynomial(std::int64_t m, std::int64_t n, const BigRational& alpha, const BigRational& beta, const BigRational& gamma) -> Result<std::vector<BigRationalPoly>>` | P_(m,n)^(alpha, beta, gamma)(x, y) for 0 <= n <= m, DLMF 18.37.7, as the sum of p_k(x) y^k. The result holds p_0, ..., p_n. |

## Limits and accuracy

The results are exact. Each order must be at most `kMaxAskeyOrder`, which is 200. Above that the module returns `not_implemented`. For the two-variable families, both m and n are checked this way.

The continuous Hahn, Wilson and continuous dual Hahn families are given in the variable named in the table. The Wilson and continuous dual Hahn polynomials are polynomials in y = x^2.

## Errors

| Error | When |
|---|---|
| `domain_error` | a negative order; a denominator that is 0, for example p = 0 for `krawtchouk_polynomial` or a = 0 for `charlier_polynomial`; an order n above N for the families with 0 <= n <= N |
| `not_implemented` | an order above 200 |

## Example

From `tests/askey_scheme_tests.cpp`: `shifted_chebyshev_t(5)` at x = 3/7 is -11041/16807.

```cpp
import nimblecas.core;
import nimblecas.bigint;
import nimblecas.bigrational;
import nimblecas.askey_scheme;

using nimblecas::BigInt;
using nimblecas::BigRational;

const BigRational x = BigRational::make(BigInt::from_i64(3), BigInt::from_i64(7)).value_or(BigRational{});
const auto value = nimblecas::shifted_chebyshev_t(5).and_then([&](const auto& f) { return f.evaluate(x); });  // Result<BigRational>, equal to -11041/16807
```

## Tests

`tests/askey_scheme_tests.cpp` checks the polynomials against reference values from a separate program in rational arithmetic. That program uses another formula than the module. Where the module sums a series, the reference uses a recurrence, and where the module uses a recurrence, the reference uses a series. The file checks each family at x = 3/7. It checks small orders against their explicit polynomials, including the associated Legendre, Laguerre and Hermite polynomials and the Bessel polynomial of order 3. It checks the disk polynomial R_(4,2) and the triangle polynomial P_(4,2) at a point. The refusals check a negative order, n above N, a zero denominator, and orders above 200.

`tests/fuzz/askey_scheme_fuzz.cpp` checks exact laws. These are dualities between the degree and the variable, for example between Krawtchouk and Meixner polynomials, and the symmetries in the parameters of the Wilson, continuous dual Hahn and continuous Hahn families. It checks the derivative formulas of the classical families and the differential equation of the Bessel polynomials. It checks the recurrences of the associated families from their starts, and the relations of the disk and triangle polynomials. It checks orthogonality of the Hahn and Krawtchouk polynomials as sums over x, following 18.19. The harness also calls each function on arbitrary arguments.
