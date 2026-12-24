# `nimblecas.laplace_inversion` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/laplace_inversion/laplace_inversion.cppm`, `src/laplace_inversion/laplace_inversion.cpp`

Values f(t) of the inverse Laplace transform of an F(s) given as a function. For a rational function of s, `inverse_laplace` of [`laplace`](laplace.md) gives f itself. Here f(t) is a number for one t > 0, computed from values of F by numerical integration on a contour around the singularities of F.

```cpp
import nimblecas.laplace_inversion;
```

## What is exact

Nothing here is exact. The error is an estimate from results with different numbers of points, no proof; only the errors of rounding of the `big_..` functions are bounded. The abscissa and height of the singularities are statements of the caller: they describe where F is not analytic. Wrong statements can give a value with a small error estimate but a large true error. Everywhere f is real, so F(conj(s)) = conj(F(s)): `domain_error` where one value of F shows that this is not so. With a finite height F has to tend to 0 for large \|s\| in all directions, which a delay exp(-c s) does not: leave the height infinite for it.

## Method

For height times t at most 4, the contour is a hyperbola around the singularities (Weideman and Trefethen, Math. Comp. 76 (2007) 1341). Else, and for an infinite height, it is a vertical line, and f(t) is a Fourier series summed by the epsilon algorithm (de Hoog, Knight and Stokes, SIAM J. Sci. Stat. Comput. 3 (1982) 357). From values at real s only, the method of Gaver and Stehfest (Comm. ACM 13 (1970) 47) is used. That problem is badly posed: values of F in double precision give about 4 to 6 digits of a smooth f without fast oscillations. The `big_..` functions take F as a function of balls and repeat with more bits until the estimated error is at most about 2^-prec \|f(t)\|, or 2^(-2 prec) for a value near 0.

## Limits

On the line F is taken at heights up to 380 / t at least. When f oscillates faster than that, give the finite height of the singularities: without it the value can be wrong with a small error. A finite height * t can be at most about 15000. The line adds about 10^-14 exp(-4 t abscissa) f(5 t) to the value, which is not in the estimated error.

`laplace_contour` takes 1 to 200 points; the error is about 10^-n + 2^-52 exp(0.35 n) for singularities on the real axis. `big_inverse_laplace_at` needs a finite height with height * t <= 1000 and 2 <= prec <= 10000, `big_inverse_laplace_from_real` 2 <= prec <= 1000.

## API

### nimblecas functions

| Function | Returns | Meaning |
|---|---|---|
| `inverse_laplace_at(f, t, where)` | `Result<LaplaceEstimate>` | f(t) by integration on a hyperbola or a vertical line |
| `inverse_laplace_at(f, s, t, where)` | `Result<LaplaceEstimate>` | f(t) from an Expr in variable s |
| `laplace_contour(t, n, abscissa)` | `Result<vector<LaplaceNode>>` | n points s and weights: f(t) is about the sum of Re(weight F(s)), for singularities on the real axis |
| `inverse_laplace_from_real(f, t, abscissa)` | `Result<LaplaceEstimate>` | f(t) from values of F at real s only |
| `big_inverse_laplace_at(f, t, where, prec)` | `Result<balls::Bounded>` | f(t) with any number of digits; the radius holds the estimated error of the method and the bound of the rounding |
| `big_inverse_laplace_from_real(f, t, abscissa, prec)` | `Result<balls::Bounded>` | f(t) with arbitrary precision from real s only |

### nimblecas types

| Type | Meaning |
|---|---|
| `LaplaceImage` | A function of complex s with a `Result` |
| `BigLaplaceImage` | Function from ComplexBall to ComplexBall for arbitrary precision |
| `BigRealLaplaceImage` | Function from Ball to Ball for arbitrary precision real values |
| `LaplaceSingularities` | F is analytic but for Re s <= abscissa and \|Im s\| <= height; the default is 0 and infinity |
| `LaplaceEstimate` | struct with value (double) and error (double) estimate |
| `LaplaceNode` | struct with s (complex) and weight (complex) for one integration node |

## Errors

| Error | When |
|---|---|
| `domain_error` | t <= 0 or not finite, a height below 0, an abscissa that is not finite, no function, a value of F that is not finite, F(conj(s)) not conj(F(s)); another symbol in the formula; n outside 1 .. 200; prec < 2; an infinite height for `big_inverse_laplace_at` |
| `not_converged` | The estimated error is so large that no digits are left, as next to a jump of f; `big_inverse_laplace_from_real` for an f that oscillates much |
| `overflow` | f(t) or a point of the contour is out of the range of double |
| `not_implemented` | A finite height * t above about 15000 for `inverse_laplace_at`; height * t > 1000 and prec > 10000 for `big_inverse_laplace_at`; prec > 1000 for `big_inverse_laplace_from_real` |

An error of F is given back.

## Example

```cpp
const auto image = [](std::complex<double> s) -> Result<std::complex<double>> {
    return elementary::exp(-elementary::sqrt(s));
};

const auto result = inverse_laplace_at(image, 2.0, {.abscissa = 0.0, .height = 0.0});
const double f_at_2 = result.value_or(LaplaceEstimate{}).value;
// f_at_2 starts with 0.08801633169.
```
