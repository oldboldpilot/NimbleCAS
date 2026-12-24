# `nimblecas.lame_other_solutions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/lame_other_solutions/lame_other_solutions.cppm`, `src/lame_other_solutions/lame_other_solutions.cpp`

The solutions of Lame's equation w'' + (h - nu(nu+1) k^2 sn^2(z, k)) w = 0 of DLMF 29.17, beside the functions Ec and Es and the
polynomials of [`lame_functions`](lame_functions.md): the second solution beside a polynomial, the algebraic Lame functions for
nu = n + 1/2, and the Lame-Wangerin functions.

## The second solution beside a polynomial

For a Lame polynomial E the function

F(z) = E(z) int_(i K')^z du / E(u)^2

solves the equation of E, with E F' - E' F = 1. It is meromorphic, and it is the solution that is 0 at i K', where E has a pole. For real
z it is complex. It is computed as R / (E R' - E' R), where R is the solution with the Frobenius series that starts with t^(nu+1),
t = z - i K'.

| Name | Signature | Definition |
|---|---|---|
| `lame_polynomial_second` | `auto lame_polynomial_second(LamePolynomial kind, int n, int m, double k2, std::complex<double> z) -> Result<std::complex<double>>` | F beside the polynomial E of the given kind and index m |

## Algebraic Lame functions

For nu = n + 1/2, n >= 0, there are n + 1 numbers h for which all solutions are algebraic functions of sn, cn and dn, with the period
8 K. They come from the finite recurrence for a polynomial of degree n in Weierstrass' p((z - i K') / 2). `lame_algebraic_ec` is even in
z - K, with the value 1 at K, and `lame_algebraic_es` is odd, with the derivative -1 at K. DLMF gives no normalization.

For complex z the functions are continued from Re z along the vertical line. The poles 2 p K +- i K' of sn^2 are branch points, with
cuts from there away from the real axis.

| Name | Signature | Definition |
|---|---|---|
| `lame_algebraic_eigenvalue` | `auto lame_algebraic_eigenvalue(int n, int m, double k2) -> Result<double>` | the eigenvalue h_m with the number m, 0 <= m <= n |
| `lame_algebraic_ec` | `auto lame_algebraic_ec(int n, int m, double k2, std::complex<double> z) -> Result<std::complex<double>>` | the even solution, normalized to 1 at K |
| `lame_algebraic_es` | `auto lame_algebraic_es(int n, int m, double k2, std::complex<double> z) -> Result<std::complex<double>>` | the odd solution, normalized to have derivative -1 at K |

## Lame-Wangerin functions

These are the solutions w for which (sn z)^(1/2) w(z) is bounded on the line from i K' to 2 K + i K', for real nu >= -1/2. They exist
for the eigenvalues h_0 < h_1 < .., with h_m = (nu + m + 1)^2 at k = 0. The module gives W(x) = w(i K' + x) for 0 <= x <= 2 K, a real
solution of W'' + (h - nu(nu+1) / sn^2(x, k)) W = 0 with W(x) x^(-nu-1) -> 1 for x -> 0. It has m zeros between 0 and 2 K, and
W(2 K - x) = (-1)^m W(x). It is sn^(nu+1) times a series of Gegenbauer polynomials in cn, whose coefficients satisfy a recurrence of
three terms.

| Name | Signature | Definition |
|---|---|---|
| `lame_wangerin_eigenvalue` | `auto lame_wangerin_eigenvalue(double nu, int m, double k2) -> Result<double>` | the eigenvalue h_m |
| `lame_wangerin` | `auto lame_wangerin(double nu, int m, double k2, double x) -> Result<double>` | W(x) |

## Limits and accuracy

The results are within 4 units of the last place of the modulus of the result, and this holds near the zeros too.

The computation refuses for n, m or \|nu\| above 300, for 1 - k^2 below about 0.002, where 512 bits do not reach, and when the way to z
needs more than 200 steps on one of its lines.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; k^2 is outside of (0, 1); for `lame_polynomial_second`, m > n; for `lame_algebraic_eigenvalue` or `lame_algebraic_ec`/`lame_algebraic_es`, n < 0 or m < 0 or m > n; for these two functions with complex z, Re z = 0 and \|Im z\| >= K', which is on a cut; for `lame_wangerin_eigenvalue` or `lame_wangerin`, nu < -1/2 or m < 0, or x < 0 or x > 2 K |
| `not_implemented` | n, m or \|nu\| above 300; 1 - k^2 below about 0.002; \|Re z\| above 1e15 for the algebraic functions; too many steps |
| `overflow` | the result exceeds the range of double |

## Example

```cpp
import std;
import nimblecas.core;
import nimblecas.lame_functions;
import nimblecas.lame_other_solutions;

using namespace nimblecas;

auto main() -> int {
    // Beside sE_1, which is a multiple of sn, for k^2 = 1/4.
    lame_polynomial_second(LamePolynomial::s, 0, 0, 0.25, {0.5, 0.25}).transform([](std::complex<double> f) {
        std::println("{} {}", f.real(), f.imag());
        return true;
    });
    // The eigenvalues for nu = 3/2, and a Lame-Wangerin function.
    for (const int m : {0, 1}) {
        std::println("{}", lame_algebraic_eigenvalue(1, m, 0.5).value_or(0.0));
    }
    std::println("{}", lame_wangerin(0.5, 0, 0.25, 0.75).value_or(0.0));
}
```

## Tests

`tests/lame_other_solutions_tests.cpp` compares with a separate program in mpmath: quadrature of the integral for F beside sn, cn and
dn; the numbers h for which the Frobenius series at a pole has no logarithm, for nu = 1/2, 3/2, 5/2 and 11/2; a Taylor integrator for
the algebraic functions; shooting for the Lame-Wangerin functions, which for nu = 0 are sines. Near i K' the product E F must be
t / (2 nu + 1).

The fuzz harness `tests/fuzz/lame_other_solutions_fuzz.cpp` checks E F' - E' F = 1 and F(2 i K' - z) = +-F(z); for the algebraic functions
the sign change after 4 K, the parity about K, the Wronskian and the order of the eigenvalues; and for the Lame-Wangerin functions the
equation by differences, the reflection, the start at 0 and the order of the eigenvalues.
