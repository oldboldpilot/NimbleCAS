# `nimblecas.analytic_continuation` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/analytic_continuation/analytic_continuation.cppm`,
`src/analytic_continuation/analytic_continuation.cpp`

Values of many-valued functions along paths: continuation, the cuts of the principal values, and the
roots `w(z)` of a polynomial `P(z, w)` with the permutations that loops induce on them.
The results are numerical. They are evidence, not proof.

```cpp
import nimblecas.analytic_continuation;
```

Depends on [`core`](core.md), [`symbolic`](symbolic.md) and [`contour_integrals`](contour_integrals.md).

## Results

- `Continuation` has the fields `start` and `end` (`std::complex<double>`) and `sheets`
  (`std::vector<int>`). `start` is the principal value at the start of the path and `end` the value
  at the end. `sheets` holds, for each logarithm and root of `f` in the order they are evaluated,
  how many times `2 pi i` it has moved from its principal value.
- `CutCrossing` has the fields `point` and `jump`. `jump` is the value behind the cut less the value
  before it.
- `RootPaths` has the fields `start` and `end`: the values of `w` at the start of the path, and where
  each one goes.
- `BranchLoop` has the fields `point` and `permutation`. The permutation is of a loop from the base
  point round `point` only.
- `AlgebraicMonodromy` has the fields `base`, `values`, `branch_points`, `at_infinity`, `connected`
  and `genus`. `values` are the roots at `base`, which the permutations number. `branch_points` are
  the finite ones, by the angle seen from `base`. `at_infinity` is the permutation of a large
  counter-clockwise circle. `connected` says whether the loops take every root to every other.
  `genus` is a `std::optional<int>`, set by the formula of Riemann and Hurwitz when the curve is
  connected.

## Functions

- `continue_along(f, z, path)` returns `Result<Continuation>`: the value of `f` along the `Contour`
  `path`, starting from its principal value.
- `cut_crossings(f, z, path)` returns `Result<std::vector<CutCrossing>>`: the points of `path` where
  the principal value of `f` jumps. Jumps below `1e-9` of the value are left out. Two crossings
  nearer to each other than 1/32768 of a piece of the path can be missed.
- `continue_roots(p, z, w, path)` returns `Result<RootPaths>`: where the roots of `p` in `w` go
  along `path`.
- `root_permutation(p, z, w, loop)` returns `Result<std::vector<std::size_t>>`: for a closed `loop`,
  root number `k` at the start arrives at number `permutation[k]`.
- `algebraic_monodromy(p, z, w)` returns `Result<AlgebraicMonodromy>`: the branch points, the
  permutations and the genus of the curve `p(z, w) = 0`.

`f` may hold `ln`, `sqrt`, powers with constant exponents, the inverse circular and hyperbolic
functions, and every one-valued function of `eval_complex`. `p` is a polynomial in `z` and `w` with
rational coefficients, of degree 1 to 8 in `w` and at most 12 in `z`.

## Errors

- `domain_error`: a value that is not finite, such as a pole on the path; a branch point on the path;
  a name other than `z` without a value. For roots, two values that meet on the path, or one that
  is infinite. For `algebraic_monodromy`, a `p` with a square factor in `w`, or one outside the
  form above.
- `not_implemented`: `abs`, `conj`, `re`, `im` and `arg`; `z` in an exponent over a base other
  than `e`.
- `not_converged`: after 200000 steps; in `algebraic_monodromy`, when points cannot be told apart;
  on a path that runs along a cut; in `cut_crossings`, also when there are more than 10000 crossings.

## Limits

- Each path is followed in steps that are halved until the values move little. Two branch points
  closer than about `1e-9` of the size of a path may be taken for one.
- A path that runs along a cut gives `not_converged` or meaningless points.

## Example

```cpp
import nimblecas.reader;
import nimblecas.contour_integrals;
import nimblecas.analytic_continuation;

// Three turns round 0, from the point 2.
const auto path = Contour::arc(0.0, 2.0, 0.0, 6 * std::numbers::pi).value();
const auto ln = continue_along(parse("ln(z)").value(), "z", path);
// ln->start is log 2, ln->end is log 2 + 6 pi i, ln->sheets is {3}.

const auto split = algebraic_monodromy(parse("w^2 - z^2").value(), "z", "w");
// split->connected is false and split->genus is empty.
```

## Tests

`tests/analytic_continuation_tests.cpp` checks continuation of `ln`, `sqrt`, `atanh`, `asin` and
`z^i` against their values, the poles met on a path, and the refusals. It checks the cut crossings
of `ln` and `sqrt`, those of `ln(ln(z))`, three that are close together, and that jumps which cancel
are left out. Paths from a cut and from large arguments start with the value of `eval_complex`. For curves, it checks the
permutations of simple covers and the genus of hyperelliptic curves, of the curves of Fermat, of
Klein's quartic and of rational curves. It also checks the branch points of `w^5 - w = z`.

`tests/fuzz/analytic_continuation_fuzz.cpp` checks that `ln`, `atan`, `asin` and the other inverse
functions are continued as inverses along random polygons. It checks that the change of `ln`
along a loop is `2 pi i` times the winding number, and that the jumps add up to the same. The
crossings of `ln(z^n - 1)` near 0 and of `ln(ln(z))` on circles are counted from the geometry. It
checks the shift of roots of `w^n = (z - a)^k (z - b)` round a small and a large circle. It checks
the genus of cyclic covers `w^n = c prod (z - a_j)^m_j` against the cover formula. It checks that
the loops of a monodromy multiply to the loop at infinity.
