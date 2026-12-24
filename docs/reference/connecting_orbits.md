# nimblecas.connecting_orbits

Homoclinic and heteroclinic orbits of a flow, with the parameter value at which they exist, found by
multiple shooting with projection boundary conditions (Beyn, IMA J. Numer. Anal. 10, 1990). The orbit
is cut off at a finite time: its first point lies in the unstable directions of the start equilibrium
and its last point in the stable directions of the end equilibrium, both to first order.

## Limits

- Hyperbolic equilibria and connections of codimension one only. A non-hyperbolic equilibrium, or a
  connection whose stable dimension at the start plus unstable dimension at the end differs from the
  dimension of the system, gives `domain_error`.
- At most 8 states and 64 segments; more gives `not_implemented`. At least 5 points in the guess.
- Projection boundary conditions are first order, so the truncation error is of the order of the
  square of the end distances (`start_distance`, `end_distance`).
- `parameter_error` is an estimate, not a bound: the change of the parameter when one segment is
  dropped from each end.
- Needs a good initial guess. `homoclinic_guess_from_orbit` gives one from a periodic orbit of large
  period; Newton's method otherwise reports `not_converged`.
- Any units of the variables, of time and of the parameter: each variable is measured by its largest
  value in the guess.
- No continuation of the connection in a second parameter.
- Flows only.

## API

| Name | Result |
| --- | --- |
| `ConnectionGuess` | points (at least 5, at equal times), time, start and end equilibria (equal for a homoclinic orbit) |
| `ConnectingOrbit` | points, time, parameter, start, end, `start_distance`, `end_distance`, `parameter_error` |
| `find_connecting_orbit(system, guess, parameters, which)` | the orbit and the value of parameter `which` at which it exists |
| `homoclinic_guess_from_orbit(system, point, period, equilibrium, parameters, segments)` | a guess from one period of the orbit through `point`, cut where it is closest to `equilibrium` |

## Errors

| Error | When |
| --- | --- |
| `domain_error` | bad input (for example fewer than 5 points), an equilibrium that is not hyperbolic, a connection that is not of codimension one |
| `not_converged` | Newton's method or an integration failed, or it ended at rest in the equilibrium |
| `not_implemented` | more than 8 states or 64 segments |

## Example

The homoclinic loop x = 3/2 sech^2(t/2) of x' = y, y' = x - x^2 + p y. The guess is sampled from the
exact loop with a small error, and the solver finds p = 0 to within 1e-8:

```cpp
import nimblecas.symbolic;
import nimblecas.bifurcation;

using Vec = std::vector<double>;

auto s(const std::string& name) -> Expr { return Expr::symbol(name); }
auto n(std::int64_t v) -> Expr { return Expr::integer(v); }
auto add(std::vector<Expr> t) -> Expr { return Expr::sum(std::move(t)); }
auto mul(std::vector<Expr> t) -> Expr { return Expr::product(std::move(t)); }
auto neg(const Expr& e) -> Expr { return mul({n(-1), e}); }
auto pw(const Expr& e, std::int64_t k) -> Expr { return Expr::power(e, n(k)); }

// x' = y, y' = x - x^2 + p y.
auto loop_system() -> SymbolicSystem {
    return {{s("y"), add({s("x"), neg(pw(s("x"), 2)), mul({s("p"), s("y")})})}, {"x", "y"}, {"p"}};
}
auto loop_guess(double half, std::size_t segments, double error) -> ConnectionGuess {
    ConnectionGuess g{{}, 2 * half, {0, 0}, {0, 0}};
    for (std::size_t k = 0; k <= segments; ++k) {
        const double t = -half + 2 * half * static_cast<double>(k) / static_cast<double>(segments);
        const double sech = 1.0 / std::cosh(0.5 * t);
        g.points.push_back({1.5 * sech * sech + error, -1.5 * sech * sech * std::tanh(0.5 * t) - error});
    }
    return g;
}

const auto found = find_connecting_orbit(loop_system(), loop_guess(12, 16, 0.02), Vec{0.05}, 0);
// found->parameter is within 1e-8 of 0; found->points[8][0] is near the tip x = 3/2
```
