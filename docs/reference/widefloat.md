# `nimblecas.widefloat` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/widefloat/widefloat.cppm`, `src/widefloat/widefloat.cpp`

Real and complex numbers of 512 bits, with the elementary functions, the constants pi, ln 2 and the
Euler gamma, and Gamma, its reciprocal and digamma. It is the working precision of the special function
modules, where a series or a difference of connection terms can lose 400 bits to cancellation.
A `WideReal` is a value of fixed size with ordinary operators; it does not allocate.

| Name | Result |
|---|---|
| `WideReal` | real number; constructed from a double (exact), `ratio(n, d)`, or `parse(text)` |
| `WideComplex` | pair of `WideReal` parts `re` and `im`; `norm()`, `conj()`, `scaled(n)`, `rounded()`, `defined()`, `is_zero()`, `exponent()` (the larger exponent of the parts) |
| `WideReal::defined()`, `is_zero()`, `negative()`, `exponent()` | state and binary exponent |
| `WideReal::to_double()`, `rounded()` | nearest double; `rounded()` returns a `Result<double>` |
| `WideReal::abs()`, `scaled(n)`, `nearest_integer()` | |
| `truncated(words)` of both types | the number without the bits below its highest 64 `words`, for a computation that needs fewer bits |
| `wide_pi()`, `wide_ln2()`, `wide_euler_gamma()` | the constants |
| `wide_sqrt`, `wide_exp`, `wide_log`, `wide_pow` | real, and complex for `WideComplex` where overloaded |
| `wide_sqrt(x, words)` | a root with a relative error below 2^(8 - 64 words), in less time |
| `wide_gauss_legendre(n)` | shared pointer to a `WideGaussRule`: the `nodes`, ascending, and `weights` of the n-point Gauss rule on [-1, 1]. No nodes for n = 0 and n > 1000 |
| `wide_sinh`, `wide_cosh` | hyperbolic functions, real |
| `WideSinCos` | struct with the fields `sin` and `cos` |
| `wide_sincos(x)`, `wide_sincos_pi(x)` | `WideSinCos`; the second takes sin(pi x), cos(pi x) |
| `wide_atan2(y, x)` | angle in (-pi, pi] |
| `wide_abs`, `wide_sin`, `wide_cos`, `wide_sin_pi` | complex: modulus, sine, cosine, sin(pi z) |
| `wide_power(z, n)` | z^n by squaring, for an integer n |
| `wide_pow(x, y)` with x <= 0 | An undefined value (`defined()` is false). No error is reported. |
| `wide_reciprocal_gamma`, `wide_gamma`, `wide_digamma` | 1 / Gamma(z), Gamma(z), psi(z) for a `WideComplex` |

The operators are `+ - * /`, their compound forms, unary minus, and `<=>` and `==`. An undefined
number is unordered and equal to nothing.

## Limits and accuracy

The numbers have 512 bits (`kBits`). The operations are not correctly rounded. `+ - * /` and `sqrt`
have a relative error below 2^-508; the functions have a relative error below 2^-480, except where the
interface says otherwise. An exact cancellation gives 0. `parse` rounds within 4 units of 2^-512.

`wide_sincos` has an absolute error below 2^-500 max(1, |x|) and is undefined for |x| >= 2^128.
`wide_sincos_pi` and `wide_sin_pi` are exactly 0 at their zeros. `wide_digamma` is relative to
max(1, |psi|). `wide_reciprocal_gamma` is entire and exactly 0 at the poles of Gamma.

A number is undefined when it comes from a non-finite double, a division by zero, a function outside
its domain, or a binary exponent beyond +-2^40. A magnitude below 2^-(2^40) becomes 0. Every operation
on an undefined number is undefined.

`wide_gauss_legendre` keeps every rule that it computes. The absolute error of nodes and weights is below 2^-490.

The first approximation of a root, a logarithm or an angle is the `double` function of the platform. So the last
of the 512 bits can differ between platforms; the bounds above hold on all.

## Time

Nanoseconds for one operation with full 512-bit arguments, on one core of the build server (clang 23, `-O3`):

| Operation | Real | Complex |
|---|---|---|
| `+` and `-` | 17 and 23 | |
| `*` | 33 | 173 |
| `/` | 97; 33 by a double | 495 |
| `wide_sqrt` | 642 | 1566 |
| `wide_exp` | 2839 | |
| `wide_log` | 3518 | 8040 |
| `wide_sincos` | 3471 | |
| `wide_atan2` | 4267 | |
| `wide_reciprocal_gamma` | | 55203 |

Where fewer bits are enough, `truncated` operands make the work shorter: the low words are 0, and products skip them.

Other modules: `nimblecas.bigfloat` has any precision and correct rounding, but it allocates
and has no transcendental functions.

## Errors

| Error | When |
|---|---|
| `domain_error` | `rounded()` of an undefined number, including a division by 0, a log of 0 or of a negative real, Gamma at a pole |
| `overflow` | `rounded()` of a number above the range of double |

`to_double()` does not fail: it gives 0 below the range of double, an infinity above it, and NaN when
the number is undefined.

## Example

From `tests/widefloat_tests.cpp`, in `gamma_functions`. The `third` constant and the `near` helper are in the same file:

```cpp
auto near(TestContext& t, const WideComplex& got, std::string_view re, std::string_view im = "0") -> void {
    const WideComplex want{WideReal::parse(re), WideReal::parse(im)};
    const WideComplex d = got - want;
    t.expect(d.defined() && (d.is_zero() || d.exponent() < want.exponent() - 480),
             std::format("{} + {} i, not {} + {} i", got.re.to_double(), got.im.to_double(), re.substr(0, 20), im.substr(0, 20)));
}

const WideReal third = WideReal::ratio(1, 3);
near(t, wide_gamma(third),
     "2.67893853470774763365569294097467764412868937795730110095042832759041761016774381954098288904118878941915904920007226333571908456950447225997771336771",
     "0.0");
```

The value that comes out is Gamma(1/3), to the digits in the string, and the test passes when the difference is below 2^-480 relative to the value.

## Tests

`tests/widefloat_tests.cpp` has six suites: arithmetic, rounding, constants and real functions, complex
functions, Gamma, and edges. The reference values are from mpmath 1.3 at 170 digits, and the exact cases
are checked by hand. A value is accepted when its difference from the reference is zero or below 2^-480
relative to the reference modulus; the references carry 497 bits.

`tests/fuzz/widefloat_fuzz.cpp` runs five laws and 21 single-function checks, 100 cases each. The arithmetic is compared with
`nimblecas.bigfloat` at 700 bits. The exponential, the trigonometric and the power functions are checked
against their addition theorems and against each other (for example exp and log, sinh and cosh, and
sqrt as a power). The Gamma law checks the recurrence of the reciprocal Gamma and of psi, and the
duplication formula for the reciprocal Gamma. The Gauss rules must integrate every power below degree 2n exactly. Arguments include NaN and infinities, which must give
either an undefined number or a value that rounds without surprise.
