# `nimblecas.barnes_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/barnes_functions/barnes_functions.cppm`, `src/barnes_functions/barnes_functions.cpp`

The zeta and gamma functions of Barnes of any order with any periods, and the multiple sine functions, for a complex argument with any number of digits and a proved bound of the error. For periods p_1, .., p_r > 0: zeta_r(s, w \| p) is the analytic continuation from Re s > r of the sum over all whole n_j >= 0 of (w + n_1 p_1 + .. + n_r p_r)^-s; Gamma_r(w \| p) is exp of the derivative of zeta_r in s at 0; S_r(w \| p) = Gamma_r(w \| p)^-1 Gamma_r(p_1 + .. + p_r - w \| p)^((-1)^r) (Narukawa, arXiv:math/0306164). The constants of nimblecas differ from those of Barnes: Gamma_1(w \| 1) = gamma(w) / sqrt(2 pi), and S_1(w \| 1) = 2 sin(pi w). See nimblecas.multiple_gamma for other constants.

```cpp
import nimblecas.barnes_functions;
```

## What is exact

Every value is a ball that holds the true one: the remainder of the asymptotic series is bounded, and all of it is ball arithmetic. The functions with the name `big_..` repeat with more bits until the error is as `to_precision` of [`big_zeta`](big_zeta.md) states it. The constants are those of zeta_r: Gamma_1(w \| 1) = gamma(w) / sqrt(2 pi) and S_1(w \| 1) = 2 sin(pi w). [`multiple_gamma`](multiple_gamma.md) has the function G of Barnes, whose constants differ.

## Method

zeta_r(s, w) - zeta_r(s, w + p_r) = zeta_(r-1)(s, w), where p_r is taken from the periods, moves the argument to the right. There the asymptotic series in 1 / w is used. With G(t) the product of p_j t / (1 - exp(-p_j t)), G less its first K Taylor terms is at most (K + 1) 12^r (t / R)^K for all t > 0, R = 5.5 / the largest period: by the maximum principle for t <= R, and by x / (1 - exp(-x)) <= 1 + x beyond. For s = 0, -1, .. zeta_r is a polynomial in w. The definitions are those of A. Narukawa (arXiv:math/0306164), section 4.

## Limits

At most 8 periods and 6000 bits. With N = 0.13 times the bits about N^(r - 1) / (r - 1)! terms are taken one by one, and N^r / r! for zeta_r; more than 300000 are refused. The logarithm of Gamma_r is real for w > 0 and continuous but for the cut (-inf, 0].

## API

### nimblecas::balls functions

| Function | Returns | Meaning |
|---|---|---|
| `log_multiple_gamma(a, w, periods)` | `ComplexBall` | The logarithm of Gamma_r(w \| periods) |
| `multiple_zeta(a, s, w, periods)` | `ComplexBall` | The function zeta_r(s, w \| periods) |
| `multiple_sine(a, w, periods)` | `ComplexBall` | The function S_r(w \| periods) |

### nimblecas functions

| Function | Returns | Meaning |
|---|---|---|
| `big_log_multiple_gamma(w, periods, prec)` | `Result<ComplexBounded>` | The logarithm of Gamma_r(w \| periods) with error bound |
| `big_multiple_gamma(w, periods, prec)` | `Result<ComplexBounded>` | The function Gamma_r(w \| periods) with error bound |
| `big_multiple_zeta(s, w, periods, prec)` | `Result<ComplexBounded>` | The function zeta_r(s, w \| periods) with error bound |
| `big_multiple_sine(w, periods, prec)` | `Result<ComplexBounded>` | The function S_r(w \| periods) with error bound |

## Errors

| Error | When |
|---|---|
| `domain_error` | No period, or one that is not above 0; a pole w = -(n_1 p_1 + ..) that the numbers tell exactly; the poles s = 1, .., r of zeta_r; for S_r also w = p_1 + .. + p_r + n_1 p_1 + ..; prec < 2 |
| `not_implemented` | More than 8 periods, 6000 bits or 300000 terms |
| `not_converged` | A pole that is not told exactly, as with a period known only within a radius; an argument that is not known well enough |

## Example

```cpp
import nimblecas.big_ball;
import nimblecas.big_complex;

const std::vector<balls::Ball> periods{balls::whole(1), balls::from_double(2.25)};
const auto value = big_multiple_gamma(balls::complex_ball({0.5, 0.25}), periods, 160).transform([](const balls::ComplexBounded& v) { return v.re.to_string(45); });
// The double sine is 1 at (p_1 + p_2) / 2.
const auto middle = big_multiple_sine(balls::complex_ball({1.625, 0.0}), periods, 160).transform([](const balls::ComplexBounded& v) { return v.re.to_double(); });
```
