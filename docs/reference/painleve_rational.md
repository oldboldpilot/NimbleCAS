# `nimblecas.painleve_rational` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/painleve_rational/painleve_rational.cppm`

Exact rational solutions of the second and fourth Painlevé equations (DLMF 32.8(ii), (iv)), and the polynomials that form them: Yablonskii–Vorob'ev, generalized Hermite, and generalized Okamoto polynomials. All results are exact. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

| Function | Signature | Definition |
|---|---|---|
| `kMaxPainleveIndex` | `constexpr std::int64_t` | maximum index 25 for which a polynomial is computed |
| `kMaxPainleveDegree` | `constexpr std::int64_t` | maximum degree 350 for which a polynomial is computed |
| `RationalPainleveSolution` | `struct RationalPainleveSolution { BigRational alpha, beta; BigRationalPoly numerator, denominator; }` | a rational solution w = numerator / denominator in lowest terms, with its parameters alpha and beta (beta is 0 for the second equation) |
| `PainleveFourFamily` | `enum class { hermite_first, hermite_second, hermite_third, okamoto_first, okamoto_second, okamoto_third }` | the six families of rational solutions of the fourth equation |
| `yablonskii_vorobev_polynomial` | `auto yablonskii_vorobev_polynomial(std::int64_t n) -> Result<BigRationalPoly>` | Q_n of DLMF 32.8.6, monic with whole coefficients and degree n (n + 1) / 2 |
| `generalized_hermite_polynomial` | `auto generalized_hermite_polynomial(std::int64_t m, std::int64_t n) -> Result<BigRationalPoly>` | H_(m,n) of degree m n, with H_(m,0) = H_(0,n) = 1 and H_(1,1) = 2z, and the recurrences below |
| `generalized_okamoto_polynomial` | `auto generalized_okamoto_polynomial(std::int64_t m, std::int64_t n) -> Result<BigRationalPoly>` | Q_(m,n) of degree m^2 + n^2 + m n - m - n, divided by its leading coefficient, with Q_(0,0) = Q_(1,0) = Q_(0,1) = 1, Q_(1,1) = z, and the recurrences below |
| `painleve2_rational` | `auto painleve2_rational(std::int64_t n) -> Result<RationalPainleveSolution>` | the unique rational solution of w'' = 2 w^3 + z w + alpha for alpha = n, of either sign (DLMF 32.8.5) |
| `painleve4_rational` | `auto painleve4_rational(PainleveFourFamily family, std::int64_t m, std::int64_t n) -> Result<RationalPainleveSolution>` | a rational solution from one of the six families of the fourth equation (DLMF 32.8(iv)) |

The recurrences are these, for H = H_(m,n) and Q = Q_(m,n). Those of Q hold up to a constant factor of the left side.

- 2m H_(m+1,n) H_(m-1,n) = H H'' - H'^2 + 2m H^2
- 2n H_(m,n+1) H_(m,n-1) = -H H'' + H'^2 + 2n H^2
- Q_(m+1,n) Q_(m-1,n) = 9/2 (Q Q'' - Q'^2) + (2 z^2 + 3 (2m + n - 1)) Q^2
- Q_(m,n+1) Q_(m,n-1) = 9/2 (Q Q'' - Q'^2) + (2 z^2 + 3 (1 - m - 2n)) Q^2

The six families of the fourth equation, for m, n >= 0, are defined by their structure and their parameters alpha and beta:

| Family | Structure | alpha | beta | Conditions |
|---|---|---|---|---|
| `hermite_first` | L(H_(m+1,n) / H_(m,n)) | 2m + n + 1 | -2 n^2 | n > 0 |
| `hermite_second` | -L(H_(m,n+1) / H_(m,n)) | -(m + 2n + 1) | -2 m^2 | m > 0 |
| `hermite_third` | -2z + L(H_(m,n+1) / H_(m+1,n)) | n - m | -2 (m + n + 1)^2 | always |
| `okamoto_first` | -2z/3 + L(Q_(m+1,n) / Q_(m,n)) | 2m + n | -2 (n - 1/3)^2 | always |
| `okamoto_second` | -2z/3 - L(Q_(m,n+1) / Q_(m,n)) | -(m + 2n) | -2 (m - 1/3)^2 | always |
| `okamoto_third` | -2z/3 + L(Q_(m,n+1) / Q_(m+1,n)) | n - m | -2 (m + n + 1/3)^2 | always |

where L(f) = f' / f is the logarithmic derivative.

## Limits and accuracy

The results are exact. A solution is given in lowest terms, with a denominator that is monic.

The computation refuses with `not_implemented` for indices above 25 or for polynomials of degree above 350.

## Errors

| Error | When |
|---|---|
| `domain_error` | an index is below 0; a family has no member for the given m and n (hermite_first requires n > 0, hermite_second requires m > 0); a family index is not one of the six |
| `not_implemented` | an index is above 25 or a polynomial degree is above 350 |

## Example

From `tests/painleve_rational_tests.cpp`: the second Painlevé equation w'' = 2 w^3 + z w + alpha with alpha = 1 has a rational solution -1 / z.

```cpp
import nimblecas.core;
import nimblecas.painleve_rational;

using namespace nimblecas;

const auto solution = painleve2_rational(1).transform([](const RationalPainleveSolution& s) { return s.numerator.coefficient(0); });  // -1
```

## Tests

`tests/painleve_rational_tests.cpp` checks the polynomials against DLMF 32.8.7 and against a separate computer algebra program. It checks the solutions of the second equation for n = 0, 1, 2 and -2, and the solutions 1/z, -1/z, -2z and -2z/3 of the fourth equation (DLMF 32.8.16 to 32.8.18). It also checks the refusals.

The fuzz harness `tests/fuzz/painleve_rational_fuzz.cpp` checks that the solutions satisfy the second and fourth Painlevé equations exactly, by checking the differential equations w'' = 2 w^3 + z w + alpha (for the second) and 2 w w'' = w'^2 + 3 w^4 + 8 z w^3 + 4 (z^2 - alpha) w^2 + 2 beta (for the fourth). It checks that the solutions are in lowest terms, and that -w is the solution for -alpha of the second equation. It checks the degree of the polynomials, the exchange of m and n for the Hermite and Okamoto polynomials, and the form of Q_n. The harness also calls each function on arbitrary arguments.
