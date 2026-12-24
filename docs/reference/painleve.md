# `nimblecas.painleve` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/painleve/painleve.cppm`

Solutions of the six Painlevé equations of DLMF 32.2 for given initial values: real ones, continued across their poles, and complex ones along a line in the complex plane. The function `painleve` takes an equation, a start point with the value and the derivative of the solution, and a point z. It returns the value and the derivative at z, and the poles met between the start and z. It returns a `Result` and reports a `MathError` for an argument outside its domain.

| Function | Signature | Definition |
|---|---|---|
| `PainleveEquation` | `struct PainleveEquation { int number; double alpha, beta, gamma, delta; }` | the equation number 1 to 6 and its parameters |
| `PainlevePoint` | `struct PainlevePoint { double z; double value; double derivative; }` | a point z with the value and the derivative of the solution there |
| `PainlevePath` | `struct PainlevePath { PainlevePoint end; std::vector<double> poles; }` | the point at the end, and the poles between the start and the end, in the order in which they are met |
| `painleve` | `auto painleve(const PainleveEquation& equation, const PainlevePoint& start, double z) -> Result<PainlevePath>` | the solution with the value and derivative of start, at z |
| `ComplexPainleveEquation` | `struct ComplexPainleveEquation { int number; std::complex<double> alpha, beta, gamma, delta; }` | the equation number 1 to 6 with complex parameters |
| `ComplexPainlevePoint` | `struct ComplexPainlevePoint { std::complex<double> z; std::complex<double> value; std::complex<double> derivative; }` | a complex point z with the complex value and derivative of the solution there |
| `complex_painleve` | `auto complex_painleve(const ComplexPainleveEquation& equation, const ComplexPainlevePoint& start, std::complex<double> z) -> Result<ComplexPainlevePoint>` | the solution with the value and derivative of start, at the complex point z, along the straight line from start.z to z |

The parameters that each equation takes are these. Equation I takes no parameter. Equation II takes alpha. Equation IV takes alpha and beta. Equations III, V and VI take alpha, beta, gamma and delta. The parameters that an equation does not take must be 0.

## Limits and accuracy

Every step has the Taylor coefficients of the solution in 512 bits, and a Padé approximant, which is accurate on the other side of a pole too. Two computations, with approximants of different orders and with different steps, must agree to 58 bits in the value and the derivative, and in the list of the poles. Otherwise the result is not_implemented.

That happens when the interval needs more than 100 steps. It also happens for solutions that amplify an error by more than about 2^40.

The initial values are taken as exact. Where a small change of them changes the solution much, the result is right for the doubles that were given, and not for numbers that were rounded to them.

## Complex z

The function `complex_painleve` computes solutions along the straight line from start.z to z in the complex plane, with complex parameters and initial values. The solutions have no movable singular points, only poles.

For equations I, II and IV, which have no fixed singular points, the value at z does not depend on the way it is reached.

For equations III and V, the solutions branch at 0. For equation VI, they branch at 0 and 1. A path can go around such a point in several pieces by moving into the complex plane rather than on a straight line.

Poles on the way are passed and not listed. A z that is a pole is reported as `not_implemented`. A fixed singular point (0 for III and V, 0 and 1 for VI) on the line is reported as `domain_error`.

## Errors

| Error | When |
|---|---|
| `domain_error` | the equation is not one of 1 to 6; an argument is not finite; a parameter that the equation does not take is nonzero; a fixed singular point (0 for III and V, 0 and 1 for VI) lies between start.z and z, or at one of them; the initial value is singular for the equation (0 for III to VI, 1 for V and VI, start.z for VI) |
| `not_implemented` | at a pole; so close to a pole that 512 bits do not tell the value; the interval needs more than 100 steps; the two computations do not agree to 58 bits; the solution amplifies an error by more than about 2^40; for complex_painleve, when the line passes a singular point so closely that it needs more than 100 steps |
| `overflow` | the value at z is above the range of double |

## Example

From `tests/painleve_tests.cpp`: for equation I with the start point z = 0, value 0 and derivative 1, the value at z = 1.5 is 23.75185285901437472, and the derivative is 231.6516661056089833. The test checks both to a relative error of 4e-16.

```cpp
import nimblecas.core;
import nimblecas.painleve;

const nimblecas::PainleveEquation equation{1, 0.0, 0.0, 0.0, 0.0};
const nimblecas::PainlevePoint start{0.0, 0.0, 1.0};
auto path = nimblecas::painleve(equation, start, 1.5);  // Result<PainlevePath>
```

## Tests

`tests/painleve_tests.cpp` checks paths for each of the six equations, with the value and the derivative at the end. The reference table comes from a separate mpmath program and extrapolates along a detour in the upper half plane.

The poles test checks the poles that are found on some paths against reference positions. It also checks that one path reports exactly one pole.

The closed forms test checks solutions of equations II to VI that are known in closed form (DLMF 32.8 and 32.10). One of them has a pole at 0, and the test checks that the pole is reported there.

The complex paths test checks complex values from the Taylor integrator of mpmath with 32 digits, along straight lines. It checks -1/z as a solution of II with parameter alpha = 1, at i, past its pole and through its pole, and the refusal at the pole.

The refusals test checks the equation numbers 0 and 7, the parameters that an equation does not take, a fixed singular point between start and the end, an initial value where the equation is singular, and a value that is not a number.

The fuzz harness `tests/fuzz/painleve_fuzz.cpp` checks laws for every equation. For real solutions, it checks the way back: a path from the start to z and back to the start returns the start. It checks a stop on the way: the value at a point between the start and z agrees with the path to that point, and the poles of the two parts add up to the poles of the whole. It checks the transformations of DLMF 32.7 for each equation: the sign change and the shift of alpha for II, the sign change and the reciprocal for III, the mirror in z for IV, the reflection of z and the reciprocal for V, and the change to 1 - w(1 - z) and the reciprocal of w(1 / z) for VI. Each law is checked with a tolerance that depends on the rounding of the start of the second path. For complex solutions, it checks two ways to the same point, the conjugate, and the real solution on the axis. The harness also runs `painleve` and `complex_painleve` on arbitrary equations and points. A call must not fail other than with an error of the module, and a value that is returned must be finite and the same on a second call.
