# `nimblecas.big_elementary` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/big_elementary/big_elementary.cppm`, `src/big_elementary/big_elementary.cpp`

The elementary functions of a complex number to any number of bits, each part correctly rounded, ties to
even. A value is computed as a number with a bound of its error (`nimblecas.big_ball`). When the bound does
not decide how to round, the computation is repeated with more bits (Ziv's strategy). A part is 0 only where
the function is exactly 0: that follows from the formulas and not from a tolerance.

The repetition ends because the parts of these functions at numbers with finitely many bits are
transcendental or 0 (Lindemann and Weierstrass, Baker). Square roots, cube roots and powers can be exactly
half way between two results: a value that agrees with such a point to 8 prec + 12000 bits is taken for it.

The branch cuts and the signs of zeros are those of C99, Annex G. A function is continuous on both sides of
its cut, and the sign of the part that is 0 says which side is meant. A `BigFloat` has no sign of zero, so
that a point on a cut belongs to the side where that part is +0. A part of the result that is exactly 0 has
the sign that it has beside the point.

| Name | Result |
|---|---|
| `ElementaryFunction` | Enumeration of 32 functions: `exp`, `expm1`, `log`, `log1p`, `sqrt`, `cbrt`, `sin`, `cos`, `tan`, `cot`, `sec`, `csc`, `sinh`, `cosh`, `tanh`, `coth`, `sech`, `csch`, `asin`, `acos`, `atan`, `acot`, `asec`, `acsc`, `asinh`, `acosh`, `atanh`, `acoth`, `asech`, `acsch`, `sin_pi`, `cos_pi` |
| `to_string_view(f)` | The name of function `f` as a string view |
| `BigComplex` | A struct with fields `re` and `im`, both `BigFloat` |
| `to_big_complex(z, prec)` | Construct a `BigComplex` from `std::complex<double>`, each part rounded to `prec` bits |
| `big_elementary(f, z, prec)` | The function `f` applied to `z`, each part rounded to `prec` bits |
| `big_power(z, w, prec)` | The power `z^w`, computed as `exp(w log z)` with the principal logarithm; each part rounded to `prec` bits; `z^0 = 1` and `0^w = 0` for Re w > 0 |
| `big_modulus(z, prec)` | The modulus `\|z\|`, rounded to `prec` bits |
| `big_argument(z, prec)` | The argument of `z` in `(-pi, pi]`, which is 0 at zero, rounded to `prec` bits |
| `RoundedValue` | A struct with `value` (a `std::complex<double>`) and `rounds` (how many precisions were tried; 0 for a power that needs no computation) |
| `rounded_elementary(f, z)` | The function `f` applied to `z`, each part rounded to the nearest double |
| `rounded_power(z, w)` | The power `z^w` rounded to the nearest double |
| `rounded_modulus(z)` | The modulus of `z` rounded to the nearest double, with the imaginary part 0 |
| `rounded_product(a, b)` | The product `a * b`, each part rounded to the nearest double |
| `rounded_quotient(a, b)` | The quotient `a / b`, each part rounded to the nearest double |

## Limits and accuracy

Every result is correctly rounded, for precisions from 2 to 16000 bits. In the comparison with mpmath, 7600
values of the 32 functions and 14000 powers, products and quotients agreed to the last bit. The arguments
were huge, tiny and thin ones, and points next to poles, zeros, cuts and |z| = 1.

`rounded_elementary` starts with 93 bits. That was enough for all but about 1 value in 400 of those points.

Powers with a whole exponent up to 1024 are multiplied out exactly when they have at most 65536 bits. On the
axes and the diagonals the argument of z is a multiple of pi / 4, and the parts that are 0 are found
exactly; for every other z it is not a rational multiple of pi.

## Errors

| Error | When |
|---|---|
| `domain_error` | a pole or a logarithmic branch point (`log(0)`, `atanh(1)`, `cot(0)`), `0^w` with Re w <= 0 except w = 0, `prec` below 2, a double that is not finite |
| `overflow` | an exponent out of reach: a result or an argument beyond 2^(2^58), or an argument of `sin` and `cos` beyond 2^(2^20). The functions for doubles do not return it: a part beyond the range is an infinity. |
| `not_converged` | the limit of the repetition was reached |
| `not_implemented` | `prec` above 16000, or an exponent of `z^w` beyond 2^40000 |

`rounded_product` cannot fail for finite parts. For others it returns NaN.

## Example

```cpp
import std;
import nimblecas.core;
import nimblecas.bigfloat;
import nimblecas.big_elementary;

using namespace nimblecas;

auto main() -> int {
    // asin(2 + 0i) to 300 bits.
    to_big_complex({2.0, 0.0}, 53)
        .and_then([](const BigComplex& z) { return big_elementary(ElementaryFunction::asin, z, 300); })
        .transform([](const BigComplex& w) {
            std::println("{} + {} i", w.re.to_string(80), w.im.to_string(80));
            return true;
        });
    // The nearest doubles.
    rounded_elementary(ElementaryFunction::cot, {1e-200, -3e-200}).transform([](const RoundedValue& r) {
        std::println("{} {}", r.value.real(), r.value.imag());
        return true;
    });
}
```
