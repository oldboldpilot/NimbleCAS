# `nimblecas.confluent_heun` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/confluent_heun/confluent_heun.cppm`

The four confluent forms of Heun's equation (DLMF 31.12). `confluent_heun` gives the solution with given initial values, and `confluent_heun_at_zero` the one that is analytic at 0. Both continue it along the straight line from the start to z. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

| Function | Signature | Definition |
|---|---|---|
| `ConfluentHeunForm` | `enum class ConfluentHeunForm { confluent, doubly_confluent, biconfluent, triconfluent }` | the four forms of the equation |
| `ConfluentHeunEquation` | `struct ConfluentHeunEquation { ConfluentHeunForm form; std::complex<double> q, alpha, gamma, delta, epsilon; }` | the equation parameters; delta = 0 for triconfluent, epsilon = 0 for all forms except confluent |
| `ConfluentHeunPoint` | `struct ConfluentHeunPoint { std::complex<double> z, value, derivative; }` | a point on a solution with its derivative |
| `confluent_heun` | `auto confluent_heun(const ConfluentHeunEquation& equation, const ConfluentHeunPoint& start, std::complex<double> z) -> Result<ConfluentHeunPoint>` | the solution at z with the value and derivative given at start, continued along a straight line |
| `confluent_heun_at_zero` | `auto confluent_heun_at_zero(const ConfluentHeunEquation& equation, std::complex<double> z) -> Result<ConfluentHeunPoint>` | the solution analytic at 0, with value 1 there, at z. For the triconfluent form, where 0 is an ordinary point, the derivative at 0 is 0. |

| Equation | Form | DLMF |
|---|---|---|
| w'' + (gamma / z + delta / (z - 1) + epsilon) w' + (alpha z - q) / (z (z - 1)) w = 0 | `confluent` | 31.12.1 |
| w'' + (delta / z^2 + gamma / z + 1) w' + (alpha z - q) / z^2 w = 0 | `doubly_confluent` | 31.12.2 |
| w'' - (gamma / z + delta + z) w' + (alpha z - q) / z w = 0 | `biconfluent` | 31.12.3 |
| w'' + (gamma + z) z w' + (alpha z - q) w = 0 | `triconfluent` | 31.12.4 |

## Limits and accuracy

The value and the derivative are each within 4 units of the last place of their modulus, and this holds near the zeros too.

The computation refuses with `not_implemented` where 512 bits do not reach, when a singular point is very close to the line, or when the solution changes so much on the line that more than 250 Taylor series are needed.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite; a parameter that the form does not have is not 0; the form is not one of the four; a singular point of the equation is on the line from the start to z; for `confluent_heun_at_zero`, the doubly-confluent form, gamma = 0, -1, .. in the confluent form, and gamma = 0, 1, .. in the biconfluent form |
| `not_implemented` | as in the note on limits above |
| `overflow` | the modulus of the result exceeds the range of double |

## Example

From `tests/confluent_heun_tests.cpp`: for the confluent form with q = 3, alpha = 1, gamma = 1.5, delta = 1 and epsilon = 1, the solution that is analytic at 0 has the value 1 and the derivative -2 at z = 0.

```cpp
import nimblecas.core;
import nimblecas.confluent_heun;

using namespace nimblecas;

const ConfluentHeunEquation equation{ConfluentHeunForm::confluent, 3.0, 1.0, 1.5, 1.0, 1.0};
const auto slope = confluent_heun_at_zero(equation, 0.0).transform([](const ConfluentHeunPoint& p) { return p.derivative; });  // -2
```

## Tests

`tests/confluent_heun_tests.cpp` checks a table of six solutions of the four forms. It also checks the special values for which confluent_heun relates to hypergeometric functions: when delta = 0 and q = alpha, the solution is Kummer's function M; when epsilon = alpha = 0, the solution is Gauss's hypergeometric function F; the biconfluent form with gamma = q = 0 and alpha = 2 is Hermite's equation; and constants and exponentials for specific parameter choices in the doubly-confluent form. The table comes from a separate mpmath program with 25 digits, and a value is accepted when its error is at most 4e-16 relative to the modulus.

The refusals test checks that the functions return `domain_error` when 0 is a singular point, when gamma takes forbidden values for each form, when a singular point lies on the line, and when arguments are not finite. It checks `not_implemented` when a singular point is close to the line or when continuing far along the line.

The fuzz harness `tests/fuzz/confluent_heun_fuzz.cpp` checks Abel's formula for the Wronskian of two solutions continued from different initial conditions. It checks the exchange of the points 0 and 1, which is a symmetry transformation of the confluent form. It checks that solutions continued through an intermediate point with rounded values match solutions continued in one step. It checks the relationships to Kummer and Gauss functions. The harness also calls each function on arbitrary arguments. A call must not fail other than with an error of the module, and a value that is returned must be finite and the same on a second call.
