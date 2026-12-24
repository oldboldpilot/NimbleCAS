# `nimblecas.big_ball` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/big_ball/big_ball.cppm`, `src/big_ball/big_ball.cpp`

Real numbers of any precision with a bound of their error. A `Ball` is a middle `m 2^e` and a radius: the
number that is meant lies within the radius of the middle. Every operation returns a ball that holds the
result for all numbers in its operands, so that a computation proves its own accuracy. When that is not
enough to round, the caller repeats it with more bits; `decided` tells when a rounding is certain.
No function of the system library takes part, so the results are the same on every platform.

An `Arithmetic` has the number of bits. Errors travel in the balls: `failure` holds an error that no number
of bits removes, and `lost` means that the bits were too few to say anything.

| Name | Result |
|---|---|
| `Radius` | An upper bound `m 2^e` with m < 2^32; `is_zero()` tests whether the error is zero; `top()` gives the exponent `e'` with `m 2^e < 2^e'` |
| `Radius::m`, `Radius::e` | The mantissa and exponent of the error |
| `power_of_two(e)` | A radius for `2^e` |
| `Radius + Radius`, `Radius * Radius`, `Radius / Radius` | Arithmetic on bounds, rounded up |
| `Ball` | A middle `m 2^e`, a radius, a sign flag for exact zero, and `lost`/`failure` state |
| `Ball::m`, `Ball::e`, `Ball::r` | The mantissa, exponent, and radius |
| `Ball::minus`, `Ball::lost`, `Ball::failure` | The sign of an exact zero, whether nothing is known about the number, and the error if there is one |
| `exact_zero()`, `usable()` | Whether the ball is an exact zero, and whether it is neither lost nor failed |
| `top()` | The binary exponent e' with magnitude less than 2^e' |
| `has_sign()` | Whether the sign is certain |
| `negative()` | The sign of the middle, or of an exact zero |
| `whole(v)` | A ball for the integer `v` or `BigInt` with no error |
| `from_double(v)` | A ball for the double `v`, exact; a `domain_error` failure if it is not finite |
| `from_bigfloat(v)` | A ball for the `BigFloat` `v`, exact |
| `fails(e)` | A ball carrying the error `e` |
| `magnitude(a)` | The absolute value |
| `with_sign(a, negative)` | The ball `a` (which must be non-negative) with the requested sign |
| `scaled(a, n)` | The ball `a * 2^n` |
| `widened(a, r)` | The ball about `a`'s middle with radius `a.r + r` |
| `Bounded` | A struct with the fields `middle` and `radius`, both `BigFloat` |
| `to_bigfloat(a)` | `Bounded`, exactly, or the error if `a` is not usable |
| `SineCosine` | A struct with fields `sin` and `cos` |
| `Arithmetic` | The operations below with a number of bits, at least 8 |
| `add(a, b)` | Sum `a + b` |
| `subtract(a, b)` | Difference `a - b` |
| `multiply(a, b)` | Product `a * b` |
| `divide(a, b)` | Quotient `a / b`; a `division_by_zero` failure for `b = 0` |
| `sqrt(a)` | The square root of `a >= 0`; a `domain_error` failure for `a < 0` |
| `square(a)` | Product `a * a` |
| `exp(x)`, `expm1(x)` | The exponential and `exp(x) - 1` |
| `sinh(x)`, `cosh(x)` | Hyperbolic functions |
| `log(x)` | The logarithm for `x > 0`; a `domain_error` failure otherwise |
| `log1p(x)` | Logarithm of `1 + x` for `x > -1` |
| `sincos(x)` | A `SineCosine` with both for argument `x`; an `overflow` failure for `\|x\| >= 2^(2^20)` |
| `sincos_pi(x)` | A `SineCosine` with `sin(pi x)` and `cos(pi x)`, exact at their zeros |
| `atan2(y, x)` | The angle in `(-pi, pi]` |
| `pi()` | The constant pi |
| `ln2()` | The constant ln 2 |
| `Rounded` | A struct with `m`, `e`, and `minus` for a rounded integer result |
| `decided(a, prec, lowest, patient)` | Rounding `a` to `prec` bits with exponent at least `lowest`, ties to even; nothing if the bound does not decide; see below for `patient` |

## Limits and accuracy

The bound is part of every result. A result that fits into the bits and is known exactly has the radius 0:
the root of a square, a quotient without rest, `exp(0)`, `log(1)`, `sin(pi n)`. With an exact argument the
radius is at most 2^-(bits - 12) of the value in the tests; near a zero of `sin` and `cos` it is that of a
number of size 1, so that the caller asks for more bits there. An exact 0 has a sign, as in IEEE 754.

A wide ball can give a `lost` result where a sharper analysis would still give a bound: `exp` and
`sincos` need a radius below 1/2, and `log` a ball that stays clear of 0.

`decided` rounds ties to even. With `patient` false it takes a ball around a point half way between two
results, with a radius below 2^-(prec + 1000) of it, for that point. That is for numbers that can be
algebraic, where more bits do not help.

Other modules: `nimblecas.big_elementary` has the functions of a complex number, correctly rounded;
`nimblecas.widefloat` is faster, with 512 bits and no bounds; `nimblecas.interval_arithmetic` has intervals
of doubles.

## Errors

They are found in `Ball::failure`; `to_bigfloat` returns them as a `Result`.

| Error | When |
|---|---|
| `division_by_zero` | `divide(a, b)` with `b` exactly 0 |
| `domain_error` | the logarithm of a number that is not positive, the root of a negative one, a double that is not finite |
| `overflow` | an exponent beyond 2^60, the argument of `exp` beyond 2^58, the argument of `sincos` beyond 2^(2^20) |
| `not_implemented` | `pi()`, `ln2()` and the functions that use them beyond about 65000 bits |
| `not_converged` | `to_bigfloat` of a ball that is `lost` |

## Example

```cpp
import std;
import nimblecas.core;
import nimblecas.bigfloat;
import nimblecas.big_ball;

namespace balls = nimblecas::balls;

auto main() -> int {
    const balls::Arithmetic fine{200};
    const balls::Ball root = fine.sqrt(balls::from_double(0.5));
    // The middle and the bound of the error.
    balls::to_bigfloat(root).transform([](const balls::Bounded& b) {
        std::println("{} within {}", b.middle.to_string(50), b.radius.to_double());
        return true;
    });
    // 53 bits: the double nearest to sqrt(1/2), if the bound decides.
    const auto rounded = balls::decided(root, 53, -1074, true);
    std::println("{}", rounded.has_value());
}
```
