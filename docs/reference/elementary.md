# `nimblecas.elementary` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/elementary/elementary.cppm` (interface), `real.cpp`, `complex.cpp`, `many.cpp` and the internal partitions next to
them. The tables are written by `scripts/elementary_tables.py`.

The elementary functions of real and complex doubles. Every part of a result is the double nearest to the exact value, ties to
even, over the whole range, unless the table says otherwise. The bits are the same on every platform, with and without fused
multiply-adds, and for one argument or many. No function of the system library is called, apart from the exact ones (`fmod`,
`trunc`, square root, fused multiply-add).

A function is computed as a sum of two doubles with a bound of its error, in three stages: a quick one with a relative error
near 2^-64, a full one near 2^-76, and then as many bits as the rounding needs, from `nimblecas.big_elementary`. The next
stage follows when the bound of the last one does not decide how to round.

Call the functions with their namespace, `elementary::exp(z)`: an argument of type `std::complex` would otherwise find the
functions of the standard library too.

## Exported names

| Category | Names |
|---|---|
| Real functions | `exp`, `expm1`, `log`, `log1p`, `cbrt`, `hypot`, `pow`, `sin`, `cos`, `tan`, `sinh`, `cosh`, `tanh`, `asin`, `acos`, `atan`, `atan2`, `asinh`, `acosh`, `atanh`, `sin_pi`, `cos_pi` |
| Real pairs | `sincos` gives a `SineCosine`, `sinhcosh` a `HyperbolicPair` |
| Complex functions | `exp`, `expm1`, `log`, `log1p`, `sqrt`, `cbrt`, `sin`, `cos`, `tan`, `cot`, `sec`, `csc`, `sinh`, `cosh`, `tanh`, `coth`, `sech`, `csch`, `asin`, `acos`, `atan`, `acot`, `asec`, `acsc`, `asinh`, `acosh`, `atanh`, `acoth`, `asech`, `acsch`, `sin_pi`, `cos_pi` |
| Powers | `pow(Complex, Complex)`, `pow(Complex, double)`, `pow(Complex, int)` |
| Modulus and argument | `abs`, `arg`, `log_abs` |
| Polar and exponential | `polar`, `exp_i` |
| Arithmetic | `product`, `square`, `norm`, `quotient`, `sum_of_products` |
| By name, and for many arguments | `apply(f, z)`, `apply_into(f, in, out)` for complex and for real numbers; `f` is an `ElementaryFunction` of `nimblecas.big_elementary` |

## Branch cuts and signs of zeros

The branch cuts and the signs of zeros follow C99 Annex G and W. Kahan (1987). Each function is continuous on both sides of its cut, and the sign of the part that is 0 says which side is meant. For example, `log(-1 + 0i)` is `pi i` while `log(-1 - 0i)` is `-pi i`. A point on a cut belongs to the side where that part is `+0`.

| Function | Branch cut | The value there with a zero +0 is that of the points |
|---|---|---|
| `log`, `sqrt`, `cbrt`, `pow`, `arg` | x < 0, y = 0 | above |
| `log1p` | x < -1, y = 0 | above |
| `asin`, `acos`, `atanh` | \|x\| > 1, y = 0 | above |
| `acosh` | x < 1, y = 0 | above |
| `asinh`, `atan` | x = 0, \|y\| > 1 | to the right |
| `acsc`, `asec`, `acoth` | \|x\| < 1, y = 0 | above |
| `asech` | x < 0 or x > 1, y = 0 | above |
| `acsch`, `acot` | x = 0, \|y\| < 1 | to the right |

The inverse functions of `cot`, `sec` and `csc` are those of the reciprocal: `acot(z) = atan(1/z)`, `asec(z) = acos(1/z)`, `acsc(z) = asin(1/z)`. A point with a zero of the wrong sign belongs to the other side of the cut. `nimblecas.complex_expressions`, which has no signs of zeros, takes the values that belong to `+0` here.

## Limits and accuracy

| Function | Error, in units of the last place of each part |
|---|---|
| all functions not named below | 0.5: correctly rounded |
| `polar` | 0.501 |
| `product`, `square` | 1.5 |
| `norm` | 1 |
| `quotient` | 4 |
| `sum_of_products` | as if computed with 106 bits and then rounded |

The errors of the arithmetic hold for results above 2^-960. A part that is exactly 0 comes out as 0. Nothing overflows in
between: a part is infinite only when its value is beyond the range.

`exp_i` is correctly rounded too. The real `cbrt` of a negative number is the real root, the complex one the principal root.

For 3 million points for each complex function and 1.5 million for each real one, every bit agreed with
`nimblecas.big_elementary`. The points were ordinary, huge, tiny and thin ones and points next to poles, zeros, cuts and
|z| = 1. The largest errors found were 0.63 of the bound of the quick stage and 0.45 of that of the full one (400,000 points
for each function).

From the bounds follows how often a stage does not decide. For the quick one it is at most once in 340 parts, and once in 64
for a logarithm below 2^-7. For the full one it is less than once in 4 million parts. The third stage takes 10 to 50
microseconds. It also takes the arguments beyond the reach of the bounds: parts below 2^-300 or above 2^300 (2^-130 and 2^130
for the inverse functions of 1/z) that are not 0.

## Speed

Nanoseconds for one complex value with parts between -2 and 2, on one core of an Intel Xeon 654 with AVX-512 (clang 23 -O3;
the column for libstdc++ with g++ 15, in a loop that only adds up the results). `tools/elementary_bench.cpp` prints this table
for the library of its platform.

| Function | libc++ | libstdc++ | one value | many values |
|---|---|---|---|---|
| `exp` | 17 | 16 | 19 | 6 |
| `log` | 32 | 46 | 31 | 8 |
| `sqrt` | 45 | 17 | 23 | 7 |
| `sin`, `cos` | 34 | 32 | 28 | 8 |
| `tan` | 36 | 31 | 33 | 10 |
| `sinh`, `cosh` | 34 | 30 | 27 | 8 |
| `tanh` | 36 | 30 | 34 | 10 |
| `asin`, `asinh` | 76 | 50 | 78 | 19 |
| `acos`, `acosh` | 77 | 56 | 80 | 19 |
| `atan`, `atanh` | 46 | 46 | 45 | 10 |
| `pow` | 60 | 70 | 64 | |
| product | 1.5 | 0.7 | 1.7 | |
| quotient | 6.7 | 6.6 | 2.9 | |

At difficult points the functions of the libraries lose digits: with libc++, `log(1 - 1.2e-15 i)` has a real part without a
right digit, `tan` next to a pole and `asin(-0.08 + 2.4e8 i)` are infinite.

## Errors

No function fails. At a pole the result is infinite. Outside the domain of a real function it is NaN: `log` below 0, `log1p`
below -1, `asin`, `acos` and `atanh` beyond 1, `acosh` below 1, `pow` of a negative number with an exponent that is not whole.
Infinite and undefined arguments give what C99, Annex G gives.

| Error | When |
|---|---|
| `domain_error` | `sum_of_products` and `apply_into` with different lengths, or a value of `ElementaryFunction` that is none |
| `not_implemented` | `apply_into` with real numbers for a function without a real version (`sqrt`, `cot`, `sec`, `csc` and their kin) |

## Example

```cpp
import std;
import nimblecas.core;
import nimblecas.elementary;

using namespace nimblecas;

auto main() -> int {
    // sin of 1 + i
    std::complex z{1.0, 1.0};
    std::complex w = elementary::sin(z);
    std::println("{} + {} i", w.real(), w.imag());

    // cos of real pi / 4
    double x = elementary::cos_pi(0.25);
    std::println("{}", x);

    // e^(i * pi)
    std::complex c = elementary::exp_i(3.14159265358979323846);
    std::println("{} + {} i", c.real(), c.imag());
}
```
