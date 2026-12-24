# `nimblecas.big_complex` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/big_complex/big_complex.cppm`, `src/big_complex/big_complex.cpp`

Complex numbers of any precision with a bound of their error. A `ComplexBall` holds a real and imaginary part, each a `Ball` of nimblecas.big_ball: the number that is meant lies within the radius of both. Every operation returns a ball that holds the result for all numbers in its operands. For the special functions with any number of digits, nimblecas.big_elementary rounds them correctly. `lost` in a part means that more bits may help; `failure` means they do not.

```cpp
import nimblecas.big_complex;
```

## What is exact

A ball holds the result for all numbers in its operands: that is proved by the arithmetic, for every operation here. The values are not rounded correctly; how small the radius is depends on the number of bits. A result that is exact and fits into the bits has the radius 0, as (1 + 2i)(3 - 4i) = 11 + 2i, sin(pi n) and the fourth roots of unity.

## Conventions

The number that is meant lies in the real and in the imaginary part. `log`, `argument`, `sqrt` and `pow` are principal values with the cut (-inf, 0]: a real number below 0 has the argument pi, and a ball that touches the cut and is not real is `lost`, because no small ball holds both sides. When the bound is too wide, repeat with more bits; `to_precision` of [`big_zeta`](big_zeta.md) does that.

## API

| Name | Type and meaning |
|---|---|
| `ComplexBall` | struct with fields `re` and `im`, both `Ball` |
| `ComplexBall::usable()` | bool; whether both parts are usable |
| `ComplexBall::failure()` | `std::optional<MathError>`; the error from either part, or nothing |
| `ComplexBall::is_real()` | bool; whether the imaginary part is exactly zero |
| `ComplexBall::exact_zero()` | bool; whether both parts are exactly zero |
| `ComplexBall::may_be_zero()` | bool; whether 0 lies in the ball, as far as 32 bits of the bounds tell |
| `real_ball(a)` | `ComplexBall`; from a `Ball` as the real part, 0 for imaginary |
| `complex_ball(re, im)` | `ComplexBall`; from `std::int64_t` real and imaginary parts |
| `complex_ball(z)` | `ComplexBall`; from a `std::complex<double>`, exact; `domain_error` if not finite |
| `complex_failure(e)` | `ComplexBall`; carrying a `MathError` |
| `upper_bound(a)` | `Radius`; an upper bound of the modulus for all numbers of a `Ball` or `ComplexBall` |
| `widened(z, r)` | `ComplexBall`; each part with radius increased by `r` |
| `ComplexBounded` | struct with fields `re`, `im`, and `radius`, all `BigFloat` |
| `to_bounded(z)` | `Result<ComplexBounded>`; middles and radius; `not_converged` if `z` is lost, or the error if `z` has one |
| `overlap(a, b)` | bool; whether the two balls can represent one number; false if either is not usable |
| `ComplexArithmetic` | The operations below with a number of bits, at least 8 |
| `ComplexArithmetic(bits)` | explicit constructor; the number of bits for all operations |
| `bits()` | `std::int64_t`; the number of bits |
| `real()` | const `Arithmetic&`; the real arithmetic engine |
| `rational(q)` | `Ball`; from a `BigRational` |
| `add(a, b)` | `ComplexBall`; sum `a + b` |
| `subtract(a, b)` | `ComplexBall`; difference `a - b` |
| `multiply(a, b)` | `ComplexBall`; product of two complex balls, or `a * b` for `a` complex and `b` a `Ball` |
| `divide(a, b)` | `ComplexBall`; quotient of two complex balls, or `a / b` for `a` complex and `b` a `Ball`; `division_by_zero` if `b` is exactly 0 |
| `power(z, n)` | `ComplexBall`; `z^n` for integer `n`, with `z^0 = 1` |
| `norm(z)` | `Ball`; `\|z\|^2` |
| `modulus(z)` | `Ball`; `\|z\|` |
| `argument(z)` | `Ball`; the argument in `(-pi, pi]`; `domain_error` for 0 |
| `exp(z)` | `ComplexBall`; exponential |
| `log(z)` | `ComplexBall`; logarithm; `domain_error` for 0, `lost` if the ball touches the negative real axis |
| `sqrt(z)` | `ComplexBall`; square root; `lost` if the ball touches the cut (-inf, 0] |
| `sin_pi(z)` | `ComplexBall`; `sin(pi z)`, exact at its zeros |
| `cos_pi(z)` | `ComplexBall`; `cos(pi z)`, exact at its zeros |
| `pow(z, w)` | `ComplexBall`; `exp(w log z)` |
| `root_of_unity(k, n)` | `ComplexBall`; `exp(2 pi i k / n)` for 1 <= n <= 2^40, else `domain_error` |
| `operator-(z)` | `ComplexBall`; negation |
| `conjugate(z)` | `ComplexBall`; complex conjugate |

## Errors

| Error | When |
|---|---|
| `division_by_zero` | `divide(a, b)` with `b` exactly 0 |
| `domain_error` | the logarithm or the argument of 0, a double that is not finite, `root_of_unity` with n outside 1 .. 2^40 |
| `lost` | `log`, `sqrt`, `pow`, or `argument` on a ball that touches the cut (-inf, 0] and is not real, or when the error bound is too wide for the operation |
| `not_converged` | `to_bounded` of a ball that is `lost` |

## Example

```cpp
const balls::ComplexArithmetic a{200};
const balls::ComplexBall z = a.multiply(balls::complex_ball(1, 2), balls::complex_ball(3, -4));  // exactly 11 + 2 i
const auto digits = to_bounded(a.exp(z)).transform([](const balls::ComplexBounded& v) { return v.re.to_string(50); });
const bool sharp = to_bounded(a.exp(z)).transform([](const balls::ComplexBounded& v) { return v.radius.to_double() < 1e-50; }).value_or(false);
// digits are 50 digits of the real part of exp(11 + 2 i).
```
