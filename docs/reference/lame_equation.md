# `nimblecas.lame_equation` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/lame_equation/lame_equation.cppm`

Continuation of solutions of Lame's equation w'' + (h - nu(nu+1) k^2 sn^2(z, k)) w = 0 along a straight line in the complex plane, in 512 bits. The module also computes the quarter periods K and K' of Jacobi elliptic functions, and sn and cn on the real axis.

| Name | Signature | Definition |
|---|---|---|
| `LameEquation` | `struct LameEquation { WideReal h; WideReal kappa; WideReal k2; }` | h is the eigenvalue, kappa is nu(nu+1) k^2, and k2 is 0 < k^2 < 1 |
| `LameJet` | `struct LameJet { WideBall value; WideBall derivative; }` | value and derivative of a solution at a point |
| `QuarterPeriods` | `struct QuarterPeriods { WideReal real; WideReal imaginary; }` | K and K', the quarter periods of the Jacobi functions |
| `wide_quarter_periods` | `auto wide_quarter_periods(const WideReal& k2) -> QuarterPeriods` | K and K' with a relative error below 2^-480 |
| `wide_jacobi_phase` | `auto wide_jacobi_phase(const WideReal& z, const WideReal& k2) -> WideComplex` | sn(z, k) + i cn(z, k) for real z, with an absolute error below 2^-470 max(1, \|z\|) |
| `lame_continued` | `auto lame_continued(const LameEquation& equation, const WideComplex& from, const LameJet& start, const WideComplex& to, int most) -> Result<LameJet>` | the solution with given value and derivative at `from`, carried to `to`; a step is a third of the distance to the nearest singular point at most; `most` is the maximum number of steps allowed |
| `lame_along` | `auto lame_along(const LameEquation& equation, const LameJet& start, std::initializer_list<WideComplex> points, int most) -> Result<LameJet>` | the solution carried along the lines between the points, from the first one, each line with at most `most` steps |
| `lame_middle` | `auto lame_middle(const QuarterPeriods& periods, const WideReal& x) -> WideReal` | the middle (2 p + 1) K between the two columns of singular points beside the real x |

## Limits and accuracy

The value and the derivative come with a bound of their error (`WideBall`). Every step keeps about 215 bits of the larger of the two
fundamental solutions, and the bounds add up along the way: typically 150 to 200 bits are left at the end.

The singular points are 2 p K + (2 q + 1) i K'. A step is a third of the distance to the nearest one at most, and shorter for large h
and kappa. A line that passes a singular point closely needs many steps; a way that goes
up at `lame_middle` and then across avoids that.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; k^2 is outside of (0, 1); `from` or `to` is a singular point |
| `not_implemented` | more than `most` steps are needed |

## Example

sn(z, k) solves the equation for nu = 1 and h = 1 + k^2. Its value at 0.5 + 2.5 i for k^2 = 1/4:

```cpp
import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.hypergeometric_functions;
import nimblecas.lame_equation;

using namespace nimblecas;

auto main() -> int {
    const LameEquation equation{WideReal{1.25}, WideReal{0.5}, WideReal{0.25}};
    const LameJet start{WideBall{0.0}, WideBall{1.0}};
    const WideComplex z{std::complex<double>{0.5, 2.5}};
    lame_continued(equation, WideComplex{}, start, z, 60).and_then([](const LameJet& v) { return v.value.rounded(); }).transform([](std::complex<double> sn) {
        std::println("{} {}", sn.real(), sn.imag());
        return true;
    });
}
```

## Tests

`tests/lame_equation_tests.cpp` compares K, K', sn and cn on the axis, and sn and cn at a complex point beyond the first pole, with
values from mpmath, and checks the refusals.

The fuzz harness `tests/fuzz/lame_equation_fuzz.cpp` computes sn, cn and dn as solutions of three equations and checks
sn^2 + cn^2 = 1, dn^2 + k^2 sn^2 = 1 and sn' = cn dn at any point. For any nu and h it checks the Wronskian of two solutions, and for
whole nu that two ways to a point give the same value. For the periods it checks that K(k) = K'(k'), that K grows with k, and that sn is
1 at K.
