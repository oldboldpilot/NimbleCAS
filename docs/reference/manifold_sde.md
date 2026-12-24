# `nimblecas.manifold_sde` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/manifold_sde/manifold_sde.cppm`, `src/manifold_sde/manifold_sde.cpp`

Stochastic differential equations on manifolds: Stratonovich equations that stay on a level set, Brownian motion on
spheres and on matrix groups, and integrators whose steps stay on the manifold.

An equation is an `Sde` of `nimblecas.stochastic_calculus`. With alpha = 1/2 its integrals are those of Stratonovich,
for which the ordinary chain rule holds. So a path stays on a manifold when all its vector fields are tangent to it.

## The model

`GroupEquation` holds the matrices of an equation on a matrix group: `drift`, a real matrix, and `noise`, a vector of
real matrices, one for each Brownian motion. The equation is dY = Y (drift dt + sum of B_i o dW_i), with constant
square matrices.

## Functions

### Level sets

| Function | Result |
|---|---|
| `level_rates` | the derivatives of g along the drift and along each noise field |
| `stays_on_level_set` | whether each rate is a multiple of g, so that the set g = 0 is never left |

`level_rates` gives 0 where the fields are tangent to the level sets of g.

`stays_on_level_set` is decided for polynomials in the variables. When it is false, the set may still be
invariant if g has a repeated factor or fewer real zeros than complex ones.

### Spheres

| Function | Result |
|---|---|
| `sphere_brownian_motion` | Brownian motion on the sphere of radius 1 in the space of the n variables |
| `sphere_decay_rate` | the rate of decay of a harmonic polynomial of degree l on the sphere in the space of dimension n |
| `draw_sphere_step` | one step of the geodesic walk along the great circle |

`sphere_brownian_motion` is dX = (1 - X X') o dW in the form of Stratonovich. Its generator is half the operator of
Laplace and Beltrami. In the form of Ito the drift is - (n - 1) X / 2.

`sphere_decay_rate` gives l (l + n - 2) / 2. A harmonic polynomial of degree l is an eigenfunction: its mean at time t
is exp(- rate t) times its value at the start.

`draw_sphere_step` keeps the point on the sphere to rounding, for any step. Its law is that of Brownian motion
up to an error of order step^2 in one step, and so of order `step` at a given time.

### Matrix groups

| Function | Result |
|---|---|
| `rotation_generators` | the matrices E_ij - E_ji for i < j |
| `group_mean` | E Y_t for Y_0 = 1 |
| `group_step` | one step Y -> Y exp(drift dt + sum of B_i dW_i) |
| `draw_group_end` | Y at a time `horizon` after a number of such steps with independent increments |

When the matrices of the equation lie in the algebra of a group, Y stays in the group. For a basis of so(n) that is
orthonormal, the equation is Brownian motion on the rotations.

`group_step` stays in the group to rounding. It is exact when the matrices commute. Otherwise its error at a
given time is of order sqrt(dt) for a path and dt for the law.

## Limits

- `stays_on_level_set` returns `not_implemented` for a division of more than 10000 steps.
- `level_rates` takes only equations without jumps and with uncorrelated noise.
- `sphere_brownian_motion` needs at least 2 variables, with names that do not repeat.
- `draw_sphere_step` takes x with at least 2 entries and length 1 to within 1e-9.
- `rotation_generators` takes n = 1 .. 64.
- `draw_group_end` takes 1 .. 10^6 steps.

## Errors

| Error | When |
|---|---|
| `domain_error` | fewer than 2 variables, or names that repeat, in `sphere_brownian_motion` |
| `domain_error` | a constant g; a g or rate of another form |
| `domain_error` | an equation with jumps or correlated noise in `level_rates` |
| `domain_error` | a dimension below 2 in `sphere_decay_rate` |
| `domain_error` | x with fewer than 2 entries, or of length not 1; a step that is not positive |
| `domain_error` | n = 0 or above 64 in `rotation_generators` |
| `domain_error` | matrices of different sizes; t < 0 in `group_mean` |
| `domain_error` | a horizon that is not positive or not finite, or 0 steps in `draw_group_end` |
| `not_implemented` | see Limits |

## Example

From `tests/manifold_sde_tests.cpp`: the sphere of radius 1 in three variables is invariant. The sphere of radius
sqrt(2) is not.

```cpp
import nimblecas.symbolic;
import nimblecas.reader;

auto e(std::string_view text) -> Expr { return parse(text).value_or(Expr::symbol("missing")); }

const auto sphere = sphere_brownian_motion({"x", "y", "z"}).value();
t.expect(stays_on_level_set(sphere, e("x^2 + y^2 + z^2 - 1")) == true, "it stays on the sphere of radius 1");
t.expect(stays_on_level_set(sphere, e("x^2 + y^2 + z^2 - 2")) == false, "but not on that of radius sqrt(2)");
```
