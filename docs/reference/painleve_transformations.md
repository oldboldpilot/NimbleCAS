# `nimblecas.painleve_transformations` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/painleve_transformations/painleve_transformations.cppm`

Symmetries and Baecklund transformations of the Painlevé equations II to VI (DLMF 32.7), as maps from an equation with a point of a solution to another equation with a point of its solution. Applied to every point on a solution, they produce a point on a solution of the new equation. Each function returns a `Result` and reports a `MathError` for an argument outside its domain.

| Function | Signature | Definition |
|---|---|---|
| `PainleveState` | `struct PainleveState { PainleveEquation equation; PainlevePoint point; }` | an equation with a point (z, value, derivative) on a solution |
| `PainleveSymmetry` | `enum class { negated, inverted, reflected, reciprocal, complementary }` | five symmetries of the Painlevé equations |
| `painleve_symmetry` | `auto painleve_symmetry(const PainleveState& state, PainleveSymmetry symmetry) -> Result<PainleveState>` | applies a symmetry transformation to a point on a solution |
| `painleve_backlund_count` | `auto painleve_backlund_count(int equation) -> int` | the number of Baecklund transformations for the equation (2, 4, 8, 8, 16 for II to VI; 0 for others) |
| `painleve_backlund` | `auto painleve_backlund(const PainleveState& state, int index) -> Result<PainleveState>` | applies a Baecklund transformation indexed from 0 |

The five symmetries apply as follows:

| Symmetry | New solution | Equations |
|---|---|---|
| `negated` | -w at z | II, III |
| `inverted` | 1 / w at z, and at 1 / z for VI | III, V, VI |
| `reflected` | w at -z, and -w at -z for IV | III, IV, V |
| `reciprocal` | w / z at 1 / z | VI |
| `complementary` | 1 - w at 1 - z | VI |

The Baecklund transformations are indexed within the range [0, count), where count is returned by `painleve_backlund_count`. The transformations use a bit pattern of signs. For index i, the sign s_b is +1 when bit b is 0, and -1 when bit b is 1.

| Equation | Transformations | Parameters and signs |
|---|---|---|
| II | 2 | alpha + 1 for index 0; alpha - 1 for index 1 |
| III | 4 | W_1 to W_4 for the indices 0 to 3, with (alpha, beta) + (2, 2), (-2, 2), (2, -2), (-2, -2), for gamma = 1 and delta = -1 |
| IV | 8 | w_1^+, w_1^-, w_2^+, .., w_4^- in this order, for beta <= 0 |
| V | 8 | W_1 of DLMF 32.7.29 with epsilon_1 = s_0, epsilon_2 = s_1 and epsilon_3 = s_2, for alpha >= 0, beta <= 0, delta = -1/2 |
| VI | 16 | theta_infinity - 1 = s_0 (2 alpha)^(1/2), theta_0 = s_1 (-2 beta)^(1/2), theta_1 = s_2 (2 gamma)^(1/2), theta_2 = s_3 (1 - 2 delta)^(1/2), for alpha >= 0, beta <= 0, gamma >= 0, delta <= 1/2 |

For VI, sigma = theta_0 + theta_1 + theta_2 + theta_infinity - 2. Note: DLMF 32.7.45 uses sigma with - 1, but the module uses - 2 because only then is the image a solution.

## Limits and accuracy

The new parameters, the new value and the new derivative are within an ulp (unit in the last place) for the arguments as given. A result smaller than 2^-440 of the terms that cancel in it is counted as 0.

## Errors

| Error | When |
|---|---|
| `domain_error` | the equation does not have this transformation (the first equation has no transformations; III requires gamma = 1 and delta = -1; IV requires beta <= 0; V requires alpha >= 0, beta <= 0 and delta = -1/2; VI requires alpha >= 0, beta <= 0, gamma >= 0 and delta <= 1/2); a parameter is outside the stated conditions; a point is not accepted by nimblecas.painleve; the new solution has a pole at the new z or the formula is 0 / 0; a symmetry index is not one of the five |
| `overflow` | a result is above the range of double |

## Example

From `tests/painleve_transformations_tests.cpp`: the second Painlevé equation with alpha = 0 at the point z = 2, value 0, derivative 0 transforms via Baecklund index 0 to the second equation with alpha = 1, at z = 2 with value -1/2 and derivative 1/4.

```cpp
import nimblecas.core;
import nimblecas.painleve;
import nimblecas.painleve_transformations;

using namespace nimblecas;

const PainleveState start{{2, 0.0}, {2.0, 0.0, 0.0}};
const auto transformed = painleve_backlund(start, 0).transform([](const PainleveState& s) {
    return std::pair(s.point.value, s.point.derivative);
});  // {-0.5, 0.25}
```

## Tests

`tests/painleve_transformations_tests.cpp` checks solutions with a closed form from DLMF 32.8 for the equations II to VI. For a solution of each equation it checks every transformation and every symmetry: the solver of `nimblecas.painleve` carries a point and its image to another z, where the image of the one must be the other. It also checks the refusals.

The fuzz harness `tests/fuzz/painleve_transformations_fuzz.cpp` checks the same for random equations and points. It checks that every symmetry is its own inverse, up to rounding, and that the two transformations of II are the inverses of each other. The harness also calls each function on arbitrary arguments.
