# Differential equations

**Author:** Olumuyiwa Oluwasanmi

The exact modules return power series with exact coefficients. The numerical modules return values
with tolerances, and say so in their reference pages.

## Which module

| Problem | Module | Function |
| :--- | :--- | :--- |
| Linear ODE system, power series solution, exact coefficients | `ode` | `solve_first_order_system` |
| Initial value problem, numerical, with events | `odesolve` | `solve_ivp` |
| Boundary value problem, numerical | `odesolve` | `solve_bvp_collocation`, `solve_bvp_shooting` |
| Sensitivities of a solution to its parameters | `odesolve` | `solve_sensitivities` |
| Delay differential equation, one equation with one constant delay | `dde` | `solve_method_of_steps` |
| Linear DAE, exact | `dae` | `solve_linear_dae`, `solve_semiexplicit_dae` |
| Nonlinear DAE | `daenl` | `solve_nonlinear_dae`, `analyze_structure` |
| Evolution PDE, exact series | `pde` | `solve_evolution_pde` |
| Diffusion or advection PDE, finite differences, finite elements, finite volumes | `pdenum` | `crank_nicolson_step`, `fvm_solve_diffusion_1d`, `fem_p1_solve` |
| Stochastic differential equation, simulated paths | `sde` | `euler_maruyama`, `milstein` |
| Fractional initial value problem | `fractional` | `solve_fractional_ivp` |

## Example

Power series solution. From `tests/ode_tests.cpp`, test `harmonic_system_sin_cos`. The test defines
`f_harmonic` as the system u' = v, v' = -u:

```cpp
import nimblecas.ode;
import nimblecas.powerseries;
import nimblecas.ratpoly.rational;

auto f_harmonic() -> SystemOperator {
    return [](const std::vector<PowerSeries>& u) -> nimblecas::Result<std::vector<PowerSeries>> {
        auto neg_u = u[0].scale(Rational::from_int(-1));
        if (!neg_u) {
            return nimblecas::make_error<std::vector<PowerSeries>>(neg_u.error());
        }
        return std::vector<PowerSeries>{u[1], *neg_u};
    };
}

auto r = solve_first_order_system(f_harmonic(), {ri(0), ri(1)}, 8);
// With u(0) = 0 and v(0) = 1, r[0] is sin(x) and r[1] is cos(x), as power series.
// The test checks the first eight coefficients of each:
// sin: 0, 1, 0, -1/6, 0, 1/120, 0, -1/5040 and cos: 1, 0, -1/2, 0, 1/24, 0, -1/720, 0.
```

`ri(n)` in that file is `Rational::from_int(n)`.

## Limits

- `ode` returns truncated power series. The coefficients are exact.
- `odesolve` is double precision and approximate. The tolerances bound an estimate of the error in
  each step, not the error at the end. The fixed step methods have no error estimate, and the
  tolerances do not apply to them.
- `odesolve` reaches the end of the interval, or a terminal event, or returns an error. It never
  returns part of a solution. Events are sampled 8 times in each step, so two crossings between
  two samples are not seen.
- `dde` solves one equation with one constant delay.
- `pdenum` results are numerical. Crank-Nicolson and the method of lines are numerical too.
- `pde` covers linear and nonlinear evolution equations of the stated forms, and a one-dimensional
  Poisson problem with Dirichlet data.
- `dae` covers linear DAEs of index 1 and of higher index, exact over Q.
- `daenl` has three levels of result. Outside its grammar, or for a higher index that it cannot
  reduce, it returns `not_implemented`. A numerical step that does not converge returns
  `not_converged`.
- `sde` is numerical. Each path has its own seed, so the results are reproducible.
- `fractional` takes 0 as the lower terminal of every operator.
