# `nimblecas.stochastic_calculus` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/stochastic_calculus/stochastic_calculus.cppm`, `src/stochastic_calculus/stochastic_calculus.cpp`

Symbolic calculus for diffusions with jumps,

    dX_i = a_i dt + sum_j b_ij dW_j + sum_k c_ik dN_k,

with correlated Brownian motions, d[W_j, W_k] = rho_jk dt, and Poisson processes N_k with intensities
that may depend on the state. Simulation is in [`sde`](sde.md).

## The integral

`Sde::alpha` states where in each step the noise coefficient is evaluated.

| alpha | Integral |
|---|---|
| 0 | Ito (the default) |
| 1/2 | Stratonovich |
| 1 | backward, Haenggi-Klimontovich |

Any other rational in [0, 1] is allowed. `convert_integral` rewrites an equation for another alpha; every
other function gives the same answer for either form.

## Functions

| Function | Result |
|---|---|
| `check_sde` | sizes, names, alpha, and the shape of the correlation |
| `convert_integral` | the same process for another alpha |
| `ito_formula` | drift, noise and jumps of f(t, X) |
| `covariation` | d[f(X), g(X)]^c / dt |
| `generator` | L f |
| `fokker_planck` | L* p, the forward Kolmogorov operator |
| `feynman_kac_residual` | du/dt + L u - r u + g |
| `girsanov` | the equation under Q, log dQ/dP, and the integrand of Novikov's condition |
| `martingale_test` | `local`, `no` or `undecided` |
| `lamperti_transform` | the function with unit noise, and its drift |
| `stationary_density` | the density without current, not normalised |
| `linear_sde_moments` | mean and variance of dX = (aX + c) dt + (bX + d) dW |
| `geometric_brownian_motion` | its solution |
| `iterated_ito_integral` | the iterated integral of 1, a Hermite polynomial in W and t |

## Types

| Name | Meaning |
| :--- | :--- |
| `JumpTerm` | One Poisson jump: `size` (c_ik, one entry for each variable) and `intensity` (lambda_k). |
| `Differential` | `drift`, `noise` (one entry for each Brownian motion) and `jumps` (f(t, X- + c_k) - f(t, X-), one entry for each Poisson process). Returned by `ito_formula`. |
| `GirsanovResult` | `sde` (the equation of X under Q), `log_density` (log dQ/dP, as a `Differential`, under P) and `novikov` (the integrand of Novikov's condition; Q is a probability if its exponential integral is finite, which is not checked). Returned by `girsanov`. |
| `LampertiResult` | `transform` (the function with unit noise) and `drift`. Returned by `lamperti_transform`. |
| `Moments` | `mean` and `variance`. Returned by `linear_sde_moments`. |

## Limits

- The results are formal. Existence of a solution, integrability, and that a local martingale is a
  martingale, are not checked.
- `fokker_planck` returns `not_implemented` with jumps.
- `lamperti_transform` and `stationary_density` need an integral that `symint` can find. Otherwise they
  return `not_implemented`.
- `martingale_test` proves `local` symbolically. `no` rests on a floating-point value that is clearly not 0.
- Other parts of the subject have their own modules: `nimblecas.jump_calculus` (Levy processes and jumps),
  `nimblecas.moment_equations`, `nimblecas.sde_reduction`, `nimblecas.malliavin`, `nimblecas.rough_paths`,
  `nimblecas.fractional_brownian`, `nimblecas.backward_sde`, `nimblecas.manifold_sde`, `nimblecas.g_expectation`,
  `nimblecas.free_probability` and `nimblecas.quantum_stochastic`.

## Errors

| Error | When |
|---|---|
| `domain_error` | `check_sde` fails; alpha outside [0, 1]; the wrong number of kernels; a coefficient that depends on time where a constant is needed; an order above 20 |
| `not_implemented` | see Limits |

## Example

From `tests/stochastic_calculus_tests.cpp`: for dX = m X dt + s X dW, `ito_formula` of ln(x) has the drift
m - s^2/2 and the noise s. With alpha = 1/2 the drift is m.

Copied from `tests/stochastic_calculus_tests.cpp`, test `ito`, with the helpers it uses:

```cpp
import nimblecas.symbolic;
import nimblecas.reader;
import nimblecas.ratpoly.rational;
import nimblecas.probdist;

auto e(std::string_view text) -> Expr { return parse(text).value(); }
auto half() -> Rational { return Rational::make(1, 2).value(); }
auto geometric(Rational alpha = {}) -> Sde {
    return {.variables = {"x"}, .drift = {e("m*x")}, .noise = {{e("s*x")}}, .alpha = alpha};
}

const auto log = ito_formula(geometric(), e("ln(x)")).value();
// log.drift equals m - s^2/2 and log.noise.front() equals s
const auto chain = ito_formula(geometric(half()), e("ln(x)")).value();
// chain.drift equals m
```

The test checks each result at four sets of numeric values, so it does not compare expression text. The output: the Itô drift of ln X is m - s^2/2 and its noise is s; with alpha = 1/2 (the Stratonovich case) the drift is the ordinary chain rule's m.
