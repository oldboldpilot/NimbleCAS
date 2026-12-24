# nimblecas.linear_systems

Linear time-invariant systems: state-space, transfer-function and zero-pole-gain models,
continuous and discrete, with several inputs and outputs and with delays. Namespace
`nimblecas::lti`.

`nimblecas.control` holds single-input single-output transfer functions over 64-bit rationals. This
module has its own types, adds double precision models and uses rationals of any size for the
exact ones.

The exact models and the exact root counts are in the interface `nimblecas.linear_systems.exact`, the Routh and Jury tables in
`nimblecas.linear_systems.symbolic`, so that only their users depend on the exact numbers and on [`nimblecas.symbolic`](symbolic.md).

## Conventions

- Polynomials are coefficient lists in **ascending** powers: `{2, 3, 1}` is `2 + 3s + s^2`.
- `dt == 0` is continuous time. A delay is in units of time, also in discrete time.
- `TransferMatrix.entries` and `frequency_response` go row by row: output `i` from input `j`.
- Column `i * inputs + j` of a step, impulse or ramp response is output `i` for input `j`.
- Feedback is `u = r + sign * back(y)`; `sign` is -1 unless stated.

## Types

| Name | Meaning |
|---|---|
| `RealMatrix` | The matrix of [`dense_matrix`](dense_matrix.md): `rows()`, `cols()`, `at(i, j)`, `a(i, j) = x`, `entries()`. |
| `SingularValues` | `u`, `v` and `s` (decreasing), with a = u diag(s) v'. |
| `RankDecision` | `rank`, the `threshold` used, and the `smallest_kept` and `largest_dropped` values (0 if none). |
| `StateSpace` | `a`, `b`, `c`, `d`, the time step `dt` (0 for continuous time), and optional `input_delay` and `output_delay`. |
| `TransferFunction` | `num`, `den` (ascending coefficients), `dt` and `delay`. |
| `ZeroPoleGain` | `zeros`, `poles` (closed under conjugation), `gain`, `dt` and `delay`. |
| `TransferMatrix` | `outputs`, `inputs` and `entries` (row by row: output i from input j). |
| `KalmanDecomposition` | The transformed `system` and `t`, the counts of the four parts (controllable and observable, controllable only, observable only, neither) and the `threshold`. |
| `MinimalRealization` | The `system`, the number of states `removed` and the `threshold`. |
| `Balanced` | The balanced `system` and the diagonal `scaling`. |
| `BreakawayPoint` | A real point (`point`) with its `gain`. |
| `RootLocus` | `gains`, `branches` (branch k at gain i), `breakaway`, `asymptote_angles_deg` and `asymptote_centroid` (nothing without asymptotes). |
| `Response` | `times` and `outputs` (one row per time). |
| `Hold` | `zero_order` or `first_order`. |
| `StepInfo` | `rise_time` (10% to 90%), `settling_time` (within 2%), `overshoot_percent`, `peak` and `peak_time`. |
| `Gramians` | `controllability` and `observability`. |
| `HinfNorm` | `norm` and `peak_frequency`. |
| `Discretization` | `zero_order_hold`, `first_order_hold`, `tustin` or `matched` (transfer functions only). |
| `Reduction` | The reduced `system`, the Hankel singular values `hankel` and the `error_bound`. |
| `ExactStateSpace`, `ExactTransfer` | Models with exact `BigMatrix`, `BigRationalPoly` and `BigRational` entries. |
| `RootDistribution` | The number of roots that are `stable`, `marginal` and `unstable`. |
| `RouthTable` | `rows` and `first_column`, as expressions. |
| `BodePoint`, `NicholsPoint` | One sample of a Bode or Nichols plot: frequency, magnitude (and in dB), and phase in degrees. |
| `NyquistData` | `contour`, `values`, `encirclements`, `open_loop_unstable` and `closed_loop_unstable`. |
| `PhaseCrossover`, `GainCrossover` | A crossover frequency with its gain factor, or its phase margin in degrees. |
| `Margins` | `closed_loop_stable`, the crossovers, and the optional `gain_margin`, `lower_gain_margin`, `phase_margin_deg` and `delay_margin`. |

`zeros`, `identity`, `from_rows`, `multiply`, `add` and `transpose` are short forms of its members, with errors where they can fail.

## Honesty boundary

- `ExactStateSpace`, `ExactTransfer`, `root_distribution` and `unit_circle_distribution` are exact.
  Everything else is double precision.
- Ranks are decisions against a threshold, which `RankDecision`, `KalmanDecomposition` and
  `MinimalRealization` report. The default is 1e-9 of the size of `A`, `B` or `C`.
- `to_transfer` of a state-space model goes through eigenvalues. It loses accuracy for large or
  defective `A`.
- Multiple roots are only as accurate as a companion matrix allows: a triple root to about 1e-5.
- Hankel singular values below 1e-7 of the largest cannot be told from zero.
- `margins` samples between 1e-6 and 1e6 rad per unit time and bisects. Two crossovers closer than
  the samples, or a tangency, are not seen.
- `nyquist` treats a pole within `1e-6 (1 + |p|)` of the boundary as on it. A curve through -1,
  or nearer to it than 1e-8 relative, is `domain_error`.
- `root_locus` matches branches to the nearest point; which branch leaves a breakaway point which
  way is a convention.
- `hinf_norm` is a gain the system attains. That no larger one exists rests on the computed
  eigenvalues of a Hamiltonian matrix.
- Delays: state-space `series` with a delay between the two systems, and any feedback around a
  delay, are `not_implemented`. Use `pade` or `absorb_delays`.
- Not implemented: inverse zero-order hold, matched discretization of state-space models, Hankel
  reduction of discrete or multivariable systems, descriptor systems.

## API

| Group | Functions |
|---|---|
| Matrices | `zeros(rows, cols)`, `identity`, `from_rows`, `multiply`, `add`, `transpose`, `solve`, `expm`, `eigenvalues`, `thin_svd`, `rank_of` |
| Models | `make_state_space`, `make_transfer`, `validate`, `to_state_space`, `to_transfer`, `to_zpk` |
| Interconnection | `series`, `parallel`, `feedback`, `pade`, `absorb_delays` |
| Structure | `controllability_matrix`, `observability_matrix`, `controllability`, `observability`, `kalman_decomposition`, `minimal_realization`, `balance` |
| Poles and zeros | `poles`, `zeros` (of a transfer function, or the invariant zeros of a state-space model) |
| Frequency | `evaluate`, `frequency_response`, `bode`, `nichols`, `nyquist`, `margins`, `root_locus` |
| Time | `step_response`, `impulse_response`, `ramp_response`, `simulate`, `step_info`, `dc_gain` |
| Equations and norms | `sylvester`, `lyapunov`, `discrete_lyapunov`, `gramians`, `hankel_singular_values`, `h2_norm`, `hinf_norm` |
| Sampling | `c2d` (zero-order hold, first-order hold, Tustin with prewarping, matched), `d2c` (Tustin) |
| Reduction | `balanced_truncation`, `singular_perturbation`, `hankel_reduction`, `moments`, `moment_matching` |
| Exact | `to_double`, `reduce`, `series`, `parallel`, `feedback`, `to_state_space`, `to_transfer`, `controllability_rank`, `observability_rank`, `minimal_realization`, `root_distribution`, `unit_circle_distribution`, `mobius_coefficients` |
| Symbolic | `routh_table`, `jury_table`, which give a `RouthTable`; in the interface `nimblecas.linear_systems.symbolic` |

`thin_svd(a)` returns the `SingularValues` of a real matrix, computed by the one-sided Jacobi kernel
`real_jacobi_svd` of [`eigensolve`](eigensolve.md). The columns of `u` (of `v` when `a` has fewer rows
than columns) that belong to a singular value of exactly 0 are returned as zero. Unlike
[`svd`](svd.md), they are not completed to a basis, and the signs are not fixed.

## Errors

| Error | When |
|---|---|
| `domain_error` | bad shapes or values, mixed time steps, a singular or unstable case in which the quantity does not exist |
| `undefined_value` | a pole at the point asked for |
| `not_converged` | an eigenvalue or other iteration did not converge |
| `not_implemented` | the cases listed above, matrix equations over 1600 unknowns |
| `overflow` | a result that does not fit a double |

## Example

```cpp
using namespace nimblecas::lti;
const auto plant = make_transfer({4}, {0, 2, 3, 1}).value();   // 4 / (s (s+1) (s+2))
const auto m = margins(plant).value();
// m.closed_loop_stable, *m.gain_margin == 1.5, *m.phase_margin_deg == 11.42...

// The test `frequency` in tests/linear_systems_tests.cpp: the loop 4 / (s (s + 1) (s + 2)).
// Its gain margin is 1.5 (6 / 4), and its phase margin is 11.4249818449214 degrees.
```
