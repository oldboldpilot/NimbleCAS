# `nimblecas.matrix_functions`

**Author:** Olumuyiwa Oluwasanmi

`exp(tA)` and `f(A)` in closed form for rational matrices, the double-precision matrix functions
over the complex numbers, Magnus integrators and Baker-Campbell-Hausdorff terms. Exact series and
Pade exponentials over Q are in [`matexp`](matexp.md), Jordan forms in [`jordan`](jordan.md).

## Limits

| Layer | Contract |
| :--- | :--- |
| Exact (`Matrix`) | Every eigenvalue is rational or a root of a rational quadratic; an irreducible factor of degree 3 or more is `not_implemented`. Entries stay in int64 or the call is `overflow`. Factors come from numeric roots confirmed by exact division, so with very large coefficients one can be missed, which is also `not_implemented`. |
| Numerical (`ZMatrix`) | `std::complex<double>`, order at most 512. Approximate: accuracy depends on conditioning. |
| Branch cuts | Square root, logarithm, root and sign decide in floating point whether an eigenvalue is on the cut. A defective cluster near the cut is refused with `domain_error`, so a nearly defective matrix that does have a principal value may be refused too. |
| `expm_pade13` | The approximant is exp(A + dA) with `||dA|| <= 2^-53 ||A||`; rounding, including in the squarings, is not bounded. |
| `schur_parlett` | The caller supplies every derivative of `f`. Eigenvalues closer than 0.1 share a block; its Taylor series must converge in 150 terms. It stops on the Davies-Higham remainder bound, with derivative maxima taken at the block's eigenvalues and their mean only. |

`ExponentialForm` lists terms `t^k e^(alpha t) c(t) M` with rational `alpha`, `beta`, `M`, where
`c` is 1, `cos(w t)` / `cosh(w t)`, or `sin(w t)/w` / `sinh(w t)/w`, and `w = sqrt(|beta|)`.

## API

| Name | Result |
| :--- | :--- |
| `spectral_decomposition` | projector, rotation and nilpotent part of each primary component |
| `exponential_form`, `affine_solution_form` | `exp(tA)`; the solution of `x' = Ax + b` |
| `derivative_form`, `value_at_zero`, `evaluate_form`, `form_to_expr` | operations on a form |
| `primary_matrix_function` | `f(A)` as expressions, from the derivatives of `f`; no complex pairs |
| `bch_series`, `bch_matrices` | terms of `log(e^X e^Y)` up to degree 10 |
| `dense_solve`, `complex_schur`, `reorder_schur`, `hermitian_eigen` | dense factorizations |
| `expm_pade13`, `expm_action`, `exp_frechet`, `exp_condition`, `phi_functions` | exponential family |
| `principal_sqrt`, `principal_log`, `principal_root`, `matrix_sign`, `matrix_cos`, `matrix_sin` | named functions |
| `schur_parlett` | a general analytic function |
| `magnus_step4`, `magnus_step6`, `magnus_propagator` | integrators for `Y' = A(t) Y` |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | wrong shape, non-finite input, an eigenvalue on a branch cut |
| `not_implemented` | eigenvalues outside the exact class; a complex pair in `primary_matrix_function`; `exp_condition` above order 12 |
| `overflow` | int64 arithmetic, or a result that is not finite |
| `domain_error` (excluded set) | square root and logarithm: a point x <= 0, sign: a point iy, with `sigma_min(A - z I) <= 16 n 2^-52 ||A||_F`. Decided in floating point: an ill-conditioned matrix can be refused although its exact eigenvalues are off the set. |
| `not_converged` | QR, Jacobi or Taylor iterations; `expm_action` with `||tA||` above 10^5 |

## Example

From the tests: the solution of `x1' = x2`, `x2' = -x1 + 1` from rest is `(1 - cos t, sin t)`.

```cpp
const auto f = affine_solution_form(kRotation, matrix({{0}, {1}}), matrix({{0}, {0}}));
const auto v = evaluate_form(*f, 1.3);
```
