# `nimblecas.meijer_g` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/meijer_g/meijer_g.cppm`

The G-function of Meijer, DLMF 16.17 to 16.19, for complex parameters and argument. The module computes the function by 16.17.2 as a sum of generalized hypergeometric functions. For p > q, and for p = q with |z| > 1, it applies 16.19.1 first. Equal parameters, or parameters with integer differences, are handled by a limit. For p = q the function is defined by a loop around the poles of one group for |z| < 1 and of the other for |z| > 1. The two parts are one analytic function when m + n > p, and otherwise they are not. The function returns a `Result` and reports a `MathError` for an argument outside its domain.

| Function | Signature | Definition |
|---|---|---|
| `meijer_g` | `auto meijer_g(int m, int n, std::span<const std::complex<double>> a, std::span<const std::complex<double>> b, std::complex<double> z) -> Result<std::complex<double>>` | G^(m,n)_(p,q)(z; a; b), where p and q are the sizes of a and b. The powers z^b use the branch with -pi < arg z <= pi. |

The arguments m and n must satisfy 0 <= m <= q and 0 <= n <= p.

## Limits and accuracy

The results are within 4 units of the last place of the modulus of the result. This holds near the zeros too.

The computation returns `not_implemented` where 512 bits do not reach. The interface names these cases:

- large abs(z) with p < q, and small abs(z) with p > q;
- more than three of b_1, ..., b_m that have integer differences (of a_1, ..., a_n for p > q, and for p = q with abs(z) > 1);
- p = q >= 3 for abs(z) near 1;
- p + q > 40.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; z = 0; m or n is outside 0 <= m <= q and 0 <= n <= p; a_k - b_j is a positive integer for some k <= n and j <= m, where the two groups of poles meet |
| `not_implemented` | the bits do not reach, as in the note on limits above |

## Example

From `tests/meijer_g_tests.cpp`: `meijer_g(1, 0, {}, {0.5}, 2)` is 0.1913929930208218479. The test checks it to a relative error of 4e-16 of the modulus.

```cpp
import nimblecas.core;
import nimblecas.meijer_g;

using Complex = std::complex<double>;
auto g = nimblecas::meijer_g(1, 0, std::vector<Complex>{}, std::vector<Complex>{{0.5, 0.0}}, {2.0, 0.0});  // Result<std::complex<double>>
```

## Tests

`tests/meijer_g_tests.cpp` checks eleven values. The reference values come from separate mpmath programs, from sums of residues and from the Mellin-Barnes integral. The special-value tests check the elementary cases of 16.18. These are exp(-z), the case with Gamma(1/2) and (1 + z)^(-1/2), ln(1 + z) for |z| below 1 and above 1, and a sine. Other checks cover the cases with m = 0, where the function is 0. One case gives 1 - z for |z| < 1 and 0 for |z| > 1. The refusals check m and n out of range, z = 0, poles that meet, and a parameter list of 41 entries, which returns `not_implemented`.

`tests/fuzz/meijer_g_fuzz.cpp` checks the identities of DLMF 16.19. The file checks the relation between neighbouring parameters a_1 and b_1, between b_1 and b_q, and between a_1 and a_p. It checks the factor z^mu, where a shift of all parameters by mu multiplies the value by z^mu. It checks the relations of 16.19.2 and 16.19.3, which add a parameter to both groups, and the symmetry under reversing the first m parameters b. The harness also calls the function on arbitrary arguments.
