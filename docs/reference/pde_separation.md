# `nimblecas.pde_separation` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/pde_separation/pde_separation.cppm`

Separation of variables: the separated equations, Sturm-Liouville problems, and eigenfunction series on boxes, disks and
balls. `separate_variables` is exact. The other functions are numerical, in double precision, and each comment in the
interface says what bounds or estimates the error. A truncated series is exact only for data in the span of its modes.

| Group | Name | What it is |
|---|---|---|
| Method | `SeparatedEquations` | `factors`, the ordinary equations in the order in which the variables separate, and `constants`, the separation constants k1, k2, .., one fewer than the variables |
| Method | `separate_variables` | The separated equations of F = 0 for a linear homogeneous equation, found by dividing by u and by a coefficient c and splitting the terms variable by variable. Every common solution of the factors gives a solution. `domain_error` for one variable, or when F contains `f` or a name k1, k2, ..; `not_implemented` when no split is found, which does not prove that none exists |
| Sturm-Liouville | `SturmLiouville` | -(p y')' + q y = lambda w y on [a, b], with `left` and `right` as the boundary conditions at a and b, each of the form left[0] y + left[1] p y' = 0. The problem is regular when p and w are positive on [a, b], which is checked at 1001 points only |
| Sturm-Liouville | `SturmLiouvilleMode` | `value`, the eigenvalue; `error`, the change of the value between the last two resolutions, an estimate; and `function`, normalized so that the integral of w y^2 is 1 and positive just inside a |
| Sturm-Liouville | `sturm_liouville_modes` | The `count` smallest eigenvalues, in increasing order, by Chebyshev collocation. `count` is from 1 to 40. Mode k has exactly k zeros inside (a, b), or the answer is refused |
| Sturm-Liouville | `bessel_j_zero` | The k-th positive zero of J_nu, with 0 <= nu <= 100 and 1 <= k <= 1000. The relative error is about 1e-14 (measurement conditions not stated) |
| Eigenfunction series | `BoxEnd` | `dirichlet` or `neumann`, the condition at one end of an interval |
| Eigenfunction series | `BoxDomain` | The product of the intervals (0, length), one to three of them, with a condition at each end |
| Eigenfunction series | `DiskDomain` | The disk \|x\| < radius in the plane, with u = 0 on the circle |
| Eigenfunction series | `SpatialDomain` | The variant of `BoxDomain` and `DiskDomain` |
| Eigenfunction series | `EigenMode` | `index`, `eigenvalue` and `coefficient` of one eigenfunction of -Delta, normalized in L^2. On a box, index[i] counts from 0 the sine or cosine in x_i. On a disk the function is J_m(j_(m,k) r / R) times cos(m theta) or sin(m theta), with m = index[0], k = index[1] + 1, and index[2] = 1 for the sine |
| Eigenfunction series | `EigenSeries` | The domain and the list of modes |
| Eigenfunction series | `SpatialFunction` | The alias `std::function<double(std::span<const double>)>`, a function of the position x |
| Eigenfunction series | `expand_in_modes` | The coefficients of f for the modes with every index below n, by Gauss quadrature; 2 n^2 - n functions on the disk. n is at most 100 in one dimension and on the interval, 40 in two, and 16 in three. The quadrature is accurate for f without features finer than the modes. `domain_error` for data that are not finite at a node |
| Eigenfunction series | `evaluate_modes` | The value of a series at a point x |
| Eigenfunction series | `diffuse_modes` | The series at time t of u_t = D Delta u, from the series at t = 0. D and t are at least 0 |
| Eigenfunction series | `oscillate_modes` | The series at time t of u_tt = c^2 Delta u, from a displacement and a velocity over the same modes |
| Eigenfunction series | `solve_poisson_modes` | The solution of -Delta u + sigma u = f. `domain_error` when a mode whose coefficient is above 1e-12 times the largest has eigenvalue + sigma = 0 to rounding. A smaller such mode is dropped, so the solution is the one orthogonal to it |
| Boundary values | `disk_harmonic` | The harmonic function in \|x\| < R with the values g(theta) on the circle, at polar (r, theta) with 0 <= r < R. g is sampled at 64, 128, .. 65536 points until two values agree to 1e-12 |
| Boundary values | `ball_harmonic` | The harmonic function in the ball with values g(cos theta) that depend on the polar angle only, at (r, cos theta), as a series of Legendre polynomials. Rules of 16, 32, .. 512 points |

`separate_variables` and `SeparatedEquations` are in the small interface `nimblecas.pde_separation.equations`, so that only their
users depend on [`nimblecas.pde_analysis`](pde_analysis.md).

## Limits

- `separate_variables` is exact. The equation has to be linear and homogeneous for the split to be found.
- `SturmLiouville` regularity is checked at 1001 points only, so a p or w that is not positive between those points is not
  detected.
- `sturm_liouville_modes` takes a count from 1 to 40, and `bessel_j_zero` takes nu from 0 to 100 and k from 1 to 1000.
- `BoxDomain` takes one to three intervals.
- `expand_in_modes` takes n at most 100 in one dimension and on the interval, 40 in two and 16 in three. A series is
  exact only for data in the span of its modes.
- `solve_poisson_modes` drops a mode whose eigenvalue plus sigma vanishes to rounding, so it returns the solution
  orthogonal to that mode.
- `disk_harmonic` takes r from 0 up to, but not including, R. Its sampling stops at 65536 points.
- `ball_harmonic` takes rules of up to 512 points.
- All numerical results are in double precision, and their errors are as the comments above state.

## Errors

Errors are returned as a `MathError` in a `Result`.

| Error | Where it is returned |
|---|---|
| `domain_error` | Arguments outside the stated range, or data that are not finite at a node. Examples: `separate_variables` for one variable; `solve_poisson_modes` when a mode has eigenvalue + sigma = 0; `disk_harmonic` on the circle |
| `not_implemented` | An equation that is not of the stated class, such as a nonlinear one for `separate_variables`; an eigenfunction whose number of zeros contradicts its index in `sturm_liouville_modes` |
| `not_converged` | A boundary function that the largest quadrature rule does not resolve (see `disk_harmonic` and `ball_harmonic`) |

## Example

The tests use the helpers `pde`, `e`, `same` and `near`, defined at the top of `tests/pde_separation_tests.cpp`. `near`
checks that two values agree to a stated absolute tolerance. The calls below are copied from the `eigenvalues` test:

```cpp
auto near(TestContext& t, const Result<double>& got, double want, double absolute, std::string_view what) -> void {
    t.expect_that(got, [&](double value) { return std::abs(value - want) <= absolute; }, std::format("{}: {}, not {}", what, got.value_or(std::nan("")), want));
}

const auto sine = sturm_liouville_modes({.b = pi}, 6).value();
for (std::size_t k = 0; k < 6; ++k) {
    near(t, sine.at(k).value, std::pow(static_cast<double>(k) + 1, 2), 1e-9, "sin((k + 1) x)");
}
```

The six eigenvalues of y'' + lambda y = 0 on [0, pi] with y = 0 at both ends come out as 1, 4, 9, 16, 25 and 36, each
within 1e-9 of (k + 1)^2.

## Verification

`tests/pde_separation_tests.cpp` states that the Bessel zeros, the Mathieu characteristic values and the series values
were computed with mpmath (20 digits) and scipy 1.16, and that the separated equations are the textbook ones. Its tests
cover the separated equations, the Sturm-Liouville eigenvalues, the Bessel zeros, the eigenfunction series and the
boundary values.
