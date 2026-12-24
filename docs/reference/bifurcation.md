# nimblecas.bifurcation

Bifurcations of equilibria, fixed points of maps and periodic orbits: pseudo-arclength and natural
continuation, detection and location of the bifurcation points, normal form coefficients, branch
switching, and the codimension-two points cusp, Bogdanov-Takens and Bautin.

## Limits

- Double precision. The derivatives of the system are formed symbolically, so the coefficients are as
  accurate as the point at which they are evaluated.
- A located bifurcation is a numerical finding, not a proof.
- Two bifurcations of the same kind between two consecutive points of a branch are missed.
- At most 8 states (`max_bifurcation_dimension`); more gives `not_implemented`.
- Strong resonances 1:1 to 1:4 of Neimark-Sacker are named (`resonance_1_1` to `resonance_1_4`); the
  resonances 1:2 to 1:4 carry no normal form coefficients.
- Orbit bifurcations (`LocatedOrbitBifurcation`) carry no normal form coefficients. `orbit_normal_form`
  gives the coefficients of a fold, flip or Neimark-Sacker point of a periodic orbit, for at most 6
  states.
- Continuation of periodic orbits is by single shooting, which is unsuitable for very unstable orbits.
  Branch switching onto a doubled orbit is provided by `switch_to_doubled_orbit`.
- Codimension two covers cusp, Bogdanov-Takens and Bautin.
- Orbits are integrated with a bounded number of steps and every state must stay below 1e6 in size;
  very long, stiff or large orbits end in `not_converged` or `overflow`.
- `periodic_orbit_from_hopf` returns `domain_error` if the predicted amplitude exceeds 1 + |x|.
- Homoclinic and heteroclinic orbits are in `nimblecas.connecting_orbits`. Centre manifold reduction
  and symbolic normal forms are in `nimblecas.centre_manifold`.

## API

| Name | Result |
| --- | --- |
| `max_bifurcation_dimension` | the state limit, 8 |
| `SymbolicSystem` | equations (`Expr`), state names, parameter names |
| `SystemKind` | `flow` or `map` |
| `BifurcationType` | fold, transcritical, pitchfork, branch_point, hopf, flip, neimark_sacker, cusp, bogdanov_takens, bautin, resonance_1_1, resonance_1_2, resonance_1_3, resonance_1_4 |
| `to_string(BifurcationType)` | the name of the type as a `std::string_view` |
| `NormalForm` | type, coefficients `a` and `b`, `frequency`, `criticality` (-1 supercritical, +1 subcritical, 0 not applicable or vanishing to rounding) |
| `analyze_bifurcation(system, x, parameters, which, kind)` | the bifurcation at an equilibrium or fixed point in parameter `which` |
| `ContinuationOptions` | kind, `arclength`, `step`, `min_step`, `max_step`, `max_points`, `parameter_low`, `parameter_high`, `direction` |
| `BranchPoint` | x, parameter, eigenvalues (multipliers for orbits), stable |
| `LocatedBifurcation` | form, x, parameter |
| `ContinuationStop` | `max_points`, `left_range`, `step_failed` |
| `ContinuationBranch` | points, bifurcations, stop |
| `continue_equilibria(system, x0, parameters, which, options)` | follows the equilibrium or fixed point near `x0` as parameter `which` varies |
| `SwitchedPoint` | x, parameter |
| `switch_branch(system, x, parameters, which, distance, kind)` | equilibria about `distance` from a transcritical or pitchfork point, one on each side |
| `CodimensionTwo` | form, x, parameters (all of them) |
| `locate_codimension_two(system, x, parameters, first, second, type)` | Newton's method from a guess for a cusp, Bogdanov-Takens or Bautin point |
| `periodic_orbit_from_hopf(system, x, parameters, which, offset)` | the small periodic orbit born at the Hopf point, at `parameters[which] + offset` |
| `OrbitPoint` | point, period, parameter, multipliers (without the trivial one), stable |
| `LocatedOrbitBifurcation` | type (fold, flip, neimark_sacker or branch_point), point, period, parameter |
| `OrbitBranch` | points, bifurcations, stop |
| `continue_periodic_orbits(system, point, period, parameters, which, options)` | follows a periodic orbit of the flow by shooting in (point, period, parameter) |
| `orbit_normal_form(system, point, period, parameters, which, type)` | the normal form coefficients of a fold, flip or Neimark-Sacker point of a periodic orbit, at most 6 states |
| `DoubledOrbit` | point, period, parameter |
| `switch_to_doubled_orbit(system, point, period, parameters, which, amplitude)` | at a period doubling of the orbit (point, period), an orbit of about twice the period, `amplitude` away from `point` along the critical eigenvector; `amplitude` at most 1 + \|point\| |

## Errors

| Error | When |
| --- | --- |
| `domain_error` | bad input: sizes, names, or a point where the asked bifurcation does not occur |
| `undefined_value` | the system or a derivative is not finite |
| `not_converged` | Newton's method or an integration failed |
| `not_implemented` | more than `max_bifurcation_dimension` states; more than 6 states in `orbit_normal_form`, or a multiplier there above 1e6 |

## Example

The Hopf normal form of a planar system, from the tests. Its first Lyapunov coefficient is -2, so the
bifurcation is supercritical:

```cpp
import nimblecas.symbolic;

using Type = BifurcationType;
using Vec = std::vector<double>;

auto s(const std::string& name) -> Expr { return Expr::symbol(name); }
auto n(std::int64_t v) -> Expr { return Expr::integer(v); }
auto add(std::vector<Expr> t) -> Expr { return Expr::sum(std::move(t)); }
auto mul(std::vector<Expr> t) -> Expr { return Expr::product(std::move(t)); }
auto neg(const Expr& e) -> Expr { return mul({n(-1), e}); }
auto pw(const Expr& e, std::int64_t k) -> Expr { return Expr::power(e, n(k)); }
auto x = [] { return s("x"); };
auto y = [] { return s("y"); };
auto p = [] { return s("p"); };

// x' = p x - y - x (x^2 + y^2), y' = x + p y - y (x^2 + y^2).
auto hopf_system(std::int64_t sign) -> SymbolicSystem {
    const Expr r2 = add({pw(x(), 2), pw(y(), 2)});
    return {{add({mul({p(), x()}), neg(y()), mul({n(sign), x(), r2})}),
             add({x(), mul({p(), y()}), mul({n(sign), y(), r2})})},
            {"x", "y"},
            {"p"}};
}

// With |q| = 1, z' = (mu + i) z - 2 |z|^2 z, so l1 = -2.
const auto hopf = analyze_bifurcation(hopf_system(-1), Vec{0, 0}, Vec{0}, 0);
// hopf->type == Type::hopf, hopf->a == -2, hopf->frequency == 1, hopf->criticality == -1
```
