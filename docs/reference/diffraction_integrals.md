# `nimblecas.diffraction_integrals` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/diffraction_integrals/diffraction_integrals.cppm`

Integrals with coalescing saddles, DLMF chapter 36, for real variables. The module computes the canonical integrals Psi_K of the cuspoid catastrophes. It includes the functions of Airy, Pearcey and the swallowtail for K = 1, 2 and 3. It also computes the integrals of the elliptic and the hyperbolic umbilic catastrophe. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

| Function | Signature | Definition |
|---|---|---|
| `cuspoid_integral` | `auto cuspoid_integral(std::span<const double> x) -> Result<std::complex<double>>` | Psi_K(x), DLMF 36.2.4, where K is the size of x |
| `cuspoid_integral` | `auto cuspoid_integral(std::span<const double> x, double k) -> Result<std::complex<double>>` | Psi_K(x; k) = sqrt(k) times the integral of exp(i k Phi_K(t; x)) dt, DLMF 36.2.10 |
| `pearcey_integral` | `auto pearcey_integral(double x, double y) -> Result<std::complex<double>>` | P(x, y) = Psi_2(y, x), the integral of exp(i (t^4 + x t^2 + y t)) dt, DLMF 36.2.14 |
| `umbilic_integral` | `auto umbilic_integral(Umbilic kind, double x, double y, double z) -> Result<std::complex<double>>` | Psi^(E) or Psi^(H), DLMF 36.2.5, the double integral of exp(i Phi) for the given kind |
| `umbilic_integral` | `auto umbilic_integral(Umbilic kind, double x, double y, double z, double k) -> Result<std::complex<double>>` | k times the double integral of exp(i k Phi) ds dt, DLMF 36.2.11 |
| `Umbilic` | `enum class Umbilic { elliptic, hyperbolic }` | the kind of umbilic catastrophe |

The phase for the elliptic umbilic is Phi^(E) = s^3 - 3 s t^2 + z (s^2 + t^2) + y t + x s. For the hyperbolic umbilic it is Phi^(H) = s^3 + t^3 + z s t + y t + x s.

The enumerators of `Umbilic`:

| Enumerator | Meaning |
|---|---|
| `elliptic` | the elliptic umbilic, Psi^(E) |
| `hyperbolic` | the hyperbolic umbilic, Psi^(H) |

## Limits and accuracy

The results are within 4 units of the last place of the modulus of the result. This holds near the zeros too. The series are in all the variables. They converge everywhere, but the terms grow as exp(c abs(x_m)^((K+2)/(K+2-m))).

The computation returns `not_implemented` where 512 bits do not reach. With one variable that is not 0, the refusals begin at these values:

- abs(x) near 50 for K = 1;
- abs(x_2) near 33 for K = 2;
- abs(x_3) near 17 for K = 3;
- for the umbilics, abs(z) near 11 and abs(x) near 70.

With several large variables, the refusals begin earlier. The module does not compute K > 16.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; k <= 0 (the scale k of `cuspoid_integral(x, k)` and `umbilic_integral(kind, x, y, z, k)`) |
| `not_implemented` | K > 16; the bits do not reach, as in the note on limits above |

## Example

From `tests/diffraction_integrals_tests.cpp`: `cuspoid_integral` with x = (1.0, 0.0), so K = 2, is 1.550927127599231613 + 0.4278926248262674945 i. The test checks it to a relative error of 4e-16.

```cpp
import nimblecas.core;
import nimblecas.diffraction_integrals;

auto psi = nimblecas::cuspoid_integral(std::array{1.0, 0.0});  // Result<std::complex<double>>
```

## Tests

`tests/diffraction_integrals_tests.cpp` checks the cuspoid integrals for K from 1 to 5 and the umbilic integrals at several points. Some points are large, such as (20, 20, 8) and (3, 2, 10). The reference values come from separate mpmath programs that use quadrature on turned contours. The special-value tests check these cases:

- Psi_0 = sqrt(pi) exp(i pi / 4);
- P(0, 0) and the values of the umbilics at the origin, in closed form;
- Psi_1(x) = 2 pi 3^(-1/3) Ai(3^(-1/3) x), with the Airy function at 1;
- the order of the arguments of `pearcey_integral`;
- the scale of the integral with k = 16.

The refusals check NaN arguments, k = 0 and k < 0, and cases that return `not_implemented`.

`tests/fuzz/diffraction_integrals_fuzz.cpp` checks the differential equations of DLMF 36.10 and the symmetries of 36.2. For the cuspoid integrals it checks the symmetry t to -t, with conjugation for odd K. It checks the scaling of 36.2.12 with k a power of 2. For K = 1 it checks Airy's equation. For K >= 2 it checks the heat equation, which relates the second derivative in x_1 to the derivative in x_2. For the Pearcey integral it checks the symmetry in y and the relation to Psi_2. For the umbilics it checks symmetries in y and in x and y, the conjugation under z to -z, and the scaling of 36.2.13. It also checks the differential equations of Psi^(E) and Psi^(H) by differences. The harness also calls each function on arbitrary arguments.
