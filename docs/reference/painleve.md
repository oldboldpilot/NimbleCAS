# `nimblecas.painleve` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/painleve/painleve.cppm`

Real solutions of the six Painlevé equations of DLMF 32.2, for given initial values, continued across their poles. The function `painleve` takes an equation, a start point with the value and the derivative of the solution, and a point z. It returns the value and the derivative at z, and the poles met between the start and z. It returns a `Result` and reports a `MathError` for an argument outside its domain.

| Function | Signature | Definition |
|---|---|---|
| `PainleveEquation` | `struct PainleveEquation { int number; double alpha, beta, gamma, delta; }` | the equation number 1 to 6 and its parameters |
| `PainlevePoint` | `struct PainlevePoint { double z; double value; double derivative; }` | a point z with the value and the derivative of the solution there |
| `PainlevePath` | `struct PainlevePath { PainlevePoint end; std::vector<double> poles; }` | the point at the end, and the poles between the start and the end, in the order in which they are met |
| `painleve` | `auto painleve(const PainleveEquation& equation, const PainlevePoint& start, double z) -> Result<PainlevePath>` | the solution with the value and derivative of start, at z |

The parameters that each equation takes are these. Equation I takes no parameter. Equation II takes alpha. Equation IV takes alpha and beta. Equations III, V and VI take alpha, beta, gamma and delta. The parameters that an equation does not take must be 0.

## Limits and accuracy

Every step has the Taylor coefficients of the solution in 512 bits, and a Padé approximant, which is accurate on the other side of a pole too. Two computations, with approximants of different orders and with different steps, must agree to 58 bits in the value and the derivative, and in the list of the poles. Otherwise the result is not_implemented.

That happens when the interval needs more than 100 steps. It also happens for solutions that amplify an error by more than about 2^40.

The initial values are taken as exact. Where a small change of them changes the solution much, the result is right for the doubles that were given, and not for numbers that were rounded to them.

## Errors

| Error | When |
|---|---|
| `domain_error` | the equation is not one of 1 to 6; an argument is not finite; a parameter that the equation does not take is nonzero; a fixed singular point (0 for III and V, 0 and 1 for VI) lies between start.z and z, or at one of them; the initial value is singular for the equation (0 for III to VI, 1 for V and VI, start.z for VI) |
| `not_implemented` | the two computations do not agree to 58 bits; the interval needs more than 100 steps; the solution amplifies an error by more than about 2^40 |
| `overflow` | the value at z is above the range of double, as at a pole |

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

`tests/painleve_tests.cpp` checks paths for each of the six equations, with the value and the derivative at the end. The reference table comes from a separate mpmath program. It extrapolates along a detour in the upper half plane.

The poles test checks the poles that are found on some paths against reference positions. It also checks that one path reports exactly one pole.

The closed forms test checks solutions of equations II to VI that are known in closed form (DLMF 32.8 and 32.10). One of them has a pole at 0, and the test checks that the pole is reported there.

The refusals test checks the equation numbers 0 and 7, the parameters that an equation does not take, a fixed singular point between start and the end, an initial value where the equation is singular, and a value that is not a number.

The fuzz harness `tests/fuzz/painleve_fuzz.cpp` checks two laws for every equation. The first is the way back: a path from the start to z and back to the start returns the start. The second is a stop on the way: the value at a point between the start and z agrees with the path to that point, and the poles of the two parts add up to the poles of the whole. It also checks the transformations of DLMF 32.7 for each equation. These are the sign change and the shift of alpha for II, the sign change and the reciprocal for III, the mirror in z for IV, the reflection of z and the reciprocal for V, and the change to 1 - w(1 - z) and the reciprocal of w(1 / z) for VI. Each law is checked with a tolerance that depends on the rounding of the start of the second path. The harness also runs `painleve` on arbitrary equations and points. A call must not fail other than with an error of the module, and a value that is returned must be finite and the same on a second call.
