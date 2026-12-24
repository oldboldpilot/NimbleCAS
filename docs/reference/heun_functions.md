# `nimblecas.heun_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/heun_functions/heun_functions.cppm`

Heun's functions of DLMF chapter 31, for the equation

w'' + (gamma / z + delta / (z - 1) + epsilon / (z - a)) w' + (alpha beta z - q) / (z (z - 1) (z - a)) w = 0, with epsilon = alpha + beta + 1 - gamma - delta.

The functions are the local solution Hl at z = 0 (31.3.1) and its derivative, the functions Hf of 31.4 that are analytic at 0 and 1, and the polynomials Hp of 31.5. Every function returns a `Result` and reports a `MathError` for an argument outside its domain. The complex functions take `HeunParameters`, and the functions Hf and Hp take `HeunRealParameters`. The functions for the other pairs of singular points, and for (0, 1) with a close to 1, are in [`nimblecas.heun_pairs`](heun_pairs.md).

| Function | Signature | Definition |
|---|---|---|
| `HeunParameters` | `struct HeunParameters { std::complex<double> a, q, alpha, beta, gamma, delta; }` | the parameters of the equation above |
| `HeunRealParameters` | `struct HeunRealParameters { double a, alpha, beta, gamma, delta; }` | the real parameters of Hf and Hp; q is not a field, since the eigenvalue is computed |
| `heun_l` | `auto heun_l(const HeunParameters& p, std::complex<double> z) -> Result<std::complex<double>>` | Hl(a, q; alpha, beta, gamma, delta; z) with Hl = 1 at z = 0, continued along the straight line from 0 to z |
| `heun_l_derivative` | `auto heun_l_derivative(const HeunParameters& p, std::complex<double> z) -> Result<std::complex<double>>` | the derivative in z of Hl, continued in the same way |
| `heun_f_eigenvalue` | `auto heun_f_eigenvalue(int m, const HeunRealParameters& p) -> Result<double>` | the eigenvalue q_m of (0,1)Hf_m; it falls with m, and m is the number of zeros between 0 and 1 |
| `heun_f` | `auto heun_f(int m, const HeunRealParameters& p, std::complex<double> z) -> Result<std::complex<double>>` | (0,1)Hf_m = Hl(a, q_m; ..), analytic for abs(z) < a |
| `heun_p_eigenvalue` | `auto heun_p_eigenvalue(int n, int m, const HeunRealParameters& p) -> Result<double>` | the m-th of the n + 1 eigenvalues q, in ascending order, for alpha = -n |
| `heun_p` | `auto heun_p(int n, int m, const HeunRealParameters& p, std::complex<double> z) -> Result<std::complex<double>>` | Hp_(n,m) = Hl for alpha = -n and the eigenvalue of heun_p_eigenvalue; the alpha of p is not used |

## Limits and accuracy

The results are within 4 units of the last place of the modulus of the result, and this holds near the zeros too.

The computation refuses where 512 bits do not reach. For Hl it also refuses when abs(z) is above about 1e30, or when 1 or a is very close to the line from 0 to z.

For Hf, the functions are for real a > 1 and alpha, beta, gamma, delta > 0. The computation refuses for m > 300, and where m + 460 / log2(a) + 20 is above 1024 rows, which is for a below about 1.37 at m = 0.

For Hp, the eigenvalues are real and simple for real a and for beta > 0, where the middle one of the points 0, 1 and a on the real line must have a positive parameter (gamma for 0, delta for 1, epsilon for a). The computation refuses for n > 300.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; a = 0; gamma = 0, -1, ..; for Hl, 1 or a lies on the straight line from 0 to z, where the function is cut; for Hf, m < 0, parameters outside of the domain above, and abs(z) >= a; for Hp, m is not in 0 <= m <= n, a is 0 or 1, or the conditions on the eigenvalues above do not hold |
| `not_implemented` | m > 300 for Hf; m + 460 / log2(a) + 20 above 1024 rows for Hf; n > 300 for Hp; the bits do not reach, as in the note on limits above |
| `overflow` | the modulus is above the range of double |

## Example

From `tests/heun_functions_tests.cpp`: `heun_l(p, 0.5)` for the parameters below is 1.102869008419289114. The test checks it to a relative error of 4e-16 of the modulus.

```cpp
import nimblecas.core;
import nimblecas.heun_functions;

const nimblecas::HeunParameters p{{2.0, 0.0}, {0.5, 0.0}, {1.0, 0.0}, {0.5, 0.0}, {1.5, 0.0}, {0.5, 0.0}};
auto hl = nimblecas::heun_l(p, {0.5, 0.0});  // Result<std::complex<double>>
```

## Tests

`tests/heun_functions_tests.cpp` checks the local solutions Hl and their derivatives, the functions Hf and their eigenvalues, and the polynomials Hp and their eigenvalues. The reference values come from a separate mpmath program with 40 digits. They come from Taylor series continued along paths, from roots of continued fractions, and from matrix eigenvalues. Each value is accepted when its error is at most 4e-16 relative to the modulus.

The special values check the case where epsilon = 0 and q = a alpha beta, where Hl is the hypergeometric function -ln(1 - z) / z, at z = 1/2 and at z = -i. They check that Hl = 1 at z = 0, that its derivative there is q / (a gamma), the case n = 0 of Hp, and the case n = 1 of Hp. The file also checks the refusals.

The fuzz harness `tests/fuzz/heun_functions_fuzz.cpp` checks Heun's equation by differences for Hl and its derivative. It checks the transformations of Hl by the factor (1 - z)^(1 - delta), by z / a, and by z / (z - 1). It checks that Hf has as many zeros in (0, 1) as its index, that the eigenvalues fall with m and are symmetric in alpha and beta, and that Hf equals Hl at its eigenvalue. For Hp it checks the trace of the eigenvalues, that they are in order, and that Hp equals Hl at its eigenvalue. The harness also calls each function on arbitrary arguments. A call must not fail other than with an error of the module, and a value that is returned must be finite and the same on a second call.
