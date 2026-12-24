# `nimblecas.delay_stability` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/delay_stability/delay_stability.cppm`

Characteristic roots and stability of linear delay equations with constant coefficients.
The module finds roots of the characteristic equation and determines whether all solutions
tend to zero.

```cpp
import nimblecas.delay_stability;
```

Depends on [`core`](core.md) and [`eigensolve`](eigensolve.md). [`delay_systems`](delay_systems.md)
solves such equations, nonlinear ones too.

## Conventions

A linear delay system is an equation of the form:

```
y'(t) = instant * y(t) + sum(matrix * y(t - delay) for each term in late)
        + sum(matrix * y'(t - delay) for each term in late_slopes)
```

Here `y(t)` is a vector, `instant` and each `matrix` are square matrices, and `delay`
is positive.

## Types

- `DelayTerm` holds `delay` and `matrix`. The delay is positive and finite. The matrix
  is a dense matrix of doubles.
- `LinearDelaySystem` holds the matrix `instant` and the vectors `late` and `late_slopes` of
  `DelayTerm`. `late_slopes` defaults to empty; an equation with `late_slopes` is neutral.
- `DelayRoot` holds `value`, `multiplicity`, and `residual`. The `value` is the root
  as a complex number. The `multiplicity` is the multiplicity as a zero of the
  determinant of the characteristic matrix. The `residual` is the smallest singular
  value of the characteristic matrix at the root, divided by the size of its terms
  and 1 / delay for the longest delay.
- `DelayStability` holds `stable`, `abscissa`, `attained`, and `roots`. The `stable`
  field is true when all solutions tend to zero, false when some grow, and nothing
  when a root is within 1e-8 of the imaginary axis. The `abscissa` is the largest
  real part among the roots found. The `attained` field is false when no root was
  found and `abscissa` is only an upper bound. The `roots` field holds those roots
  with real part equal to `abscissa`, to 1e-6.

## Functions

- `delay_characteristic(system, z)` returns `Result<DenseMatrix>`: the characteristic
  matrix at the complex number z. The matrix is z*I - instant - sum(exp(-z * delay)
  * matrix for each late term) - sum(z * exp(-z * delay) * matrix for each term in
  late_slopes). A root z has this matrix singular.
- `delay_roots(system, from)` returns `Result<std::vector<DelayRoot>>`: characteristic
  roots with real part at least `from`, ordered by real part from largest to smallest.
  When a root is part of a conjugate pair, the one with positive imaginary part comes
  first.
- `delay_stability(system)` returns `Result<DelayStability>`: the stability of the
  system, from its rightmost roots.

### Finding roots

The roots are found by discretizing the system at Chebyshev points and computing
eigenvalues of a matrix representation. Each eigenvalue is then corrected by Newton's
method. When a root is a cluster of multiple eigenvalues, it is reported as the mean
of the cluster.

The number of roots found is compared with the winding number of the determinant
around the region that can hold them. When these counts differ, `not_converged` is
returned. When they match, this is evidence that no root is missing, but not a proof,
because the determinant is sampled.

### Error handling

`delay_characteristic` fails with these errors:

- `domain_error`: the matrices are not square, not finite, or of different sizes. Also
  when a delay is not positive and finite.
- `overflow`: an exponential in the characteristic matrix is too large.

`delay_roots` and `delay_stability` fail with these errors:

- `domain_error`: the same issues as `delay_characteristic`.
- `not_implemented`: the system has size above 12. Also when there are more
  than 60 roots, or the region needs too fine a discretization. Also for a neutral equation
  when the sum of norms |matrix| * exp(-from * delay) over `late_slopes` is 0.98
  or more. In that case there may be infinitely many roots. `delay_stability`
  refuses a neutral equation when the norms alone add up to 0.98 or more.
- `not_converged`: the count of roots found does not match the winding number of the
  determinant. Also for different roots closer than about 1e-4 (1 + |z|).

## Limits

- System size is at most 12.
- At most 60 roots are found.
- A root within 1e-8 of the imaginary axis leaves `stable` as nothing.

## Example

```cpp
import nimblecas.core;
import nimblecas.delay_stability;
import nimblecas.dense_matrix;

auto matrix(std::initializer_list<std::initializer_list<double>> rows)
    -> DenseMatrix {
    DenseMatrix m(rows.size(), rows.size());
    for (const auto& [i, row] : std::views::zip(std::views::iota(0UZ), rows)) {
        std::ranges::copy(row, m.row(i).begin());
    }
    return m;
}

// y'(t) = -y(t - 1). Find roots and check stability.
LinearDelaySystem system{
    .instant = matrix({{0}}),
    .late = {{1.0, matrix({{-1}})}}
};

auto roots = delay_roots(system, -2.7);
// roots contains 6 elements, with the rightmost root near -0.318 + 1.337i.

auto stab = delay_stability(system);
// stab.stable is true: all solutions tend to zero.
// stab.abscissa is near -0.318.
// stab.roots has 2 elements, the conjugate pair at the rightmost root.
```

## Tests

`tests/delay_stability_tests.cpp` has three groups: `roots`, `stability`, and
`refusals`.

The `roots` group checks the roots of the scalar equation y' = -y(t -
1) (roots include Lambert's W values at -1), a 2x2 system with two delays, a neutral
equation with a slope term, and systems with double roots and equal eigenvalues. It
also checks that no roots are returned when the region has none.

The `stability` group checks stability for the same systems. It verifies that roots on
the imaginary axis are detected, that the rightmost root is reported, and that the
abscissa is accurate to 1e-9.

The `refusals` group checks error handling: matrices of different sizes, negative delays,
systems above size 12, too many roots, neutral equations with
high slope norms, and overflow in the exponential.
