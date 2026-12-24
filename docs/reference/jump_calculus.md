# `nimblecas.jump_calculus` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/jump_calculus/jump_calculus.cppm`, `src/jump_calculus/jump_calculus.cpp`, `src/jump_calculus/stable_draws.cpp`

Symbolic calculus for Levy processes, given by their exponents and jump measures, and for equations driven by a
compensated Poisson random measure,

    dX = drift dt + noise dW + integral of jump(X-, z) (N - nu dt)(dt, dz).

A Levy process X from 0 has E exp(s X_t) = exp(t kappa(s)) on a strip around the imaginary axis. Its jumps have the
measure nu. The integrals against nu are found exactly from kappa and its derivatives, so no antiderivative of the
density is needed. Parameters may be symbols. A symbol is not checked for its range; a number is. The measure
variable is always `z` and the exponent variable is `s`, so parameters must not use these names.

Processes with numerical parameters, their densities and paths are in `nimblecas.processes`; simulation of jump
diffusions is in `nimblecas.sde`. As in `nimblecas.stochastic_calculus`, integrability is not checked.

## The model

`LevyModel` holds `exponent` (kappa), `gaussian` (the variance of the continuous part per unit time), `atoms` (the
discrete part of nu), `positive` and `negative` (the density of nu at z > 0 and z < 0), `density_known`, `drift`,
`intensity` (nu of the whole line), and `lower` and `upper` (the ends of the strip). An absent optional means that
the quantity is infinite, unlimited or not known.

## Functions

### Standard processes

| Function | Result |
|---|---|
| `levy_brownian` | Brownian motion with drift and variance (variance >= 0) |
| `levy_jumps` | finitely many jump sizes, each with its rate |
| `levy_normal_jumps` | jumps at a rate with a normal law (Merton) |
| `levy_double_exponential_jumps` | asymmetric exponential jumps with weight p up (Kou) |
| `levy_gamma` | X_t gamma distributed with shape a t and rate b |
| `levy_inverse_gaussian` | the time at which a Brownian motion with drift c first reaches d t |
| `levy_variance_gamma` | Brownian motion with drift and variance at a gamma time of mean t and variance rate t |
| `levy_normal_inverse_gaussian` | exponent given; the density is not |
| `levy_tempered_stable` | nu(dz) = c z^(-1 - alpha) exp(-decay z) dz on z > 0 |

### Operations

| Function | Result |
|---|---|
| `levy_sum` | the sum of independent processes |
| `levy_reflected` | the process -X |
| `levy_subordinate` | X at the time of an independent increasing clock; the measure is not given |
| `levy_cumulant` | the n-th cumulant of X_1, for n = 1 .. 12 |
| `esscher_transform` | the process under dQ/dP = exp(theta X_t - t kappa(theta)) |
| `esscher_martingale_parameter` | the theta with exp(X_t - r t) a martingale under that measure |
| `jump_compensator` | the integral of g(z) nu(dz), for g a sum of c z^n exp(k z) |

### Stochastic exponentials

| Function | Result |
|---|---|
| `stochastic_exponential` | exp(C - [C] / 2) times the product of (1 + jump) |
| `log_of_stochastic_exponential` | L with exp(L) = E(X) |
| `stochastic_logarithm` | X with E(X) = exp(L) |
| `stochastic_exponential_growth` | the rate g with E[E(X)_t^n] = exp(g t), for n = 0 .. 12 |

### Equations

`LevySde` holds the variable, drift, noise, jump (in `z` and the variable), driver and time name. `LevyDifferential`
and `IntegroDifferential` are the results of the formulas below.

| Function | Result |
|---|---|
| `ito_levy_formula` | drift, noise and jump of f(t, X) |
| `levy_generator` | the integro-differential generator, without the derivative in time |
| `integro_differential_operator` | the local part and the integrand against nu, not integrated |
| `levy_feynman_kac_residual` | du/dt + L u - r u + g |
| `levy_girsanov` | the equation under the measure Q with dW - brownian dt a Brownian motion |

### Simulation

| Function | Result |
|---|---|
| `draw_stable` | one draw of the stable law, by Chambers, Mallows and Stuck, for 0 < alpha <= 2 and \|beta\| <= 1 |
| `draw_tempered_stable` | the increment of the tempered stable law over time t, by rejection from the stable law |

## Limits

- The results are formal. Existence of a solution and integrability are not checked.
- Parameter ranges are checked for numbers only.
- `levy_normal_inverse_gaussian` gives no density. `log_of_stochastic_exponential` and `stochastic_logarithm`
  return `not_implemented` when nu has a density or the drift is not known.
- `levy_tempered_stable` needs alpha in (0, 2) and not 1. With decay = 0 (the stable case), alpha must be below 1.
  A symbol alpha is taken to be below 1.
- `levy_subordinate` leaves out the strip, and its clock must have no continuous part.
- `esscher_martingale_parameter` takes a model without symbols. It returns `undefined_value` when no theta is found
  within 1e6.
- `log_of_stochastic_exponential` returns `domain_error` for a jump of -1 or below.
- `draw_tempered_stable` returns `not_implemented` for a time that takes more than 3e5 steps of the rejection method.

## Jump types

| Name | Meaning |
| :--- | :--- |
| `JumpAtom` | `size` (an `Expr`, not 0) and `rate` (the mean number of jumps of that size per unit time). |
| `TemperedStable` | `c`, `alpha` and `decay`: the parameters of the tempered stable law, with 0 < alpha < 1 and decay >= 0. Input to `draw_tempered_stable`, which returns the increment over a time t. |

## Errors

| Error | When |
|---|---|
| `domain_error` | a number out of range; a cumulant order outside 1 .. 12; a theta outside the strip; an equation with an empty or repeated name, or the name `z` |
| `undefined_value` | the integral against nu diverges; a mean or cumulant is infinite; no martingale parameter exists |
| `not_implemented` | see Limits |
| `overflow` | a draw of `draw_stable` or `draw_tempered_stable` is beyond the range of double |

## Example

From `tests/jump_calculus_tests.cpp`, in the `equations` test: the Merton jump diffusion dS = m S dt + h S dW + S (exp(z) - 1) dN~
is written with the variable `x`, and the formula of Ito and Levy is applied to ln(x).

```cpp
import nimblecas.symbolic;
import nimblecas.reader;

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

const LevySde merton{.variable = "x", .drift = e("m*x"), .noise = e("h*x"), .jump = e("x*(exp(z) - 1)"),
                     .driver = levy_normal_jumps(e("l"), e("q"), e("v")).value()};
const auto log = ito_levy_formula(merton, e("ln(x)")).value();
expect_values(t, log.drift, "m - h^2/2 + l*(q - exp(q + v/2) + 1)", "the logarithm, drift");
expect_values(t, log.jump, "z", "the logarithm, jumps");
```

The drift of ln(x) comes out as m - h^2/2 + l*(q - exp(q + v/2) + 1), and its jump as z.
