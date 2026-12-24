# `nimblecas.matrix_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/matrix_functions/matrix_functions.cppm` and `matrix_functions.cpp`, `numeric.cpp`

Functions of a matrix, such as the exponential exp(tA), the square root and the logarithm. There
are two layers. The exact layer works over the rational numbers and gives closed forms. The numerical
layer works in double precision over the complex numbers and gives approximations. The module also
has Magnus integrators for linear equations with a time-dependent matrix, and terms of the
Baker-Campbell-Hausdorff formula.

```cpp
import nimblecas.matrix_functions;
```

`form_to_expr`, `primary_matrix_function` and `SymbolicDerivatives` are in the small interface `nimblecas.matrix_functions.symbolic`.
`bch_series`, `bch_matrices` and `LieTerm` are in the small interface `nimblecas.matrix_functions.lie`, so that only their users depend
on [`nimblecas.bigrational`](bigrational.md).

Depends on [`matrix`](matrix.md), [`ratpoly`](ratpoly.md), [`eigen`](eigen.md), [`symbolic`](symbolic.md)
and the big-number modules. Exact series and Pade exponentials over the rationals are in
[`matexp`](matexp.md). Jordan forms are in [`jordan`](jordan.md).

## Conventions

- `Matrix` holds exact rational entries. `ZMatrix` holds `std::complex<double>` entries, stored row by row.
- A real input is a `ZMatrix` whose imaginary parts are zero. `to_real` takes the real part back out.
- `time` `t` is a real number. Its exact forms are functions of `t` with rational coefficients.

## Limits

| Layer | Contract |
| :--- | :--- |
| Exact (`Matrix`) | Every eigenvalue is rational or a root of a rational quadratic. An irreducible factor of degree 3 or more gives `not_implemented`. Entries stay within int64, or the call gives `overflow`. The factors come from numeric roots confirmed by exact division. With very large coefficients a factor can be missed, which also gives `not_implemented`. |
| Numerical (`ZMatrix`) | Double precision. The square matrix order is at most `kMaxDenseDimension` = 512. Accuracy depends on the conditioning of the problem. |
| Branch cuts | `principal_sqrt`, `principal_log`, `principal_root` and `matrix_sign` decide in floating point whether an eigenvalue lies on the cut. A defective cluster near the cut is refused, so a nearly defective matrix with a principal value can be refused too. |
| `expm_pade13` | The result is the exact exponential of A + dA with `||dA||_1 <= 2^-53 ||A||_1`. Rounding in the evaluation and the squarings is not bounded here. |
| `schur_parlett` | The caller supplies every derivative of `f`. Eigenvalues closer than 0.1 share a block, whose Taylor series must converge in 150 terms. |
| `exp_condition` | Order at most 12. |
| `phi_functions` | `p` at most 10, and `n (p + 1)` at most 512. |
| `bch_series`, `bch_matrices` | Degree at most `kMaxBchDegree` = 10. |
| `magnus_propagator` | At most 1,000,000 steps; order 4 or 6. |

## Types

| Name | Meaning |
| :--- | :--- |
| `SpectralComponent` | One primary component of the spectrum: `alpha`, `beta` (zero for a linear component), `quadratic`, `index` (the smallest k with N^k = 0 on the component), `projector`, `rotation` (J with J J = beta P, for a quadratic one; zero otherwise) and `nilpotent` (N). |
| `ExpKind` | `plain` (time factor 1), `cosine` (cos(w t) for beta < 0, cosh(w t) for beta > 0) or `sine` (sin(w t) / w, or sinh(w t) / w), with w = sqrt(\|beta\|). |
| `ExponentialTerm` | One term t^power e^(alpha t) times the `kind` factor, times `coefficient` (a matrix). |
| `ExponentialForm` | `rows`, `cols` and the `terms`. The terms are sorted by (alpha, beta, kind, power), with no repeated key and no zero coefficient, so equal functions compare equal. |
| `LieTerm` | `word` (letters X and Y) and `coefficient` (a `BigRational`). It stands for coefficient times the bracket of the letters of the word. |
| `ZMatrix` | `rows`, `cols`, `data` (row-major). |
| `ComplexSchur` | `q` (unitary) and `t` (upper triangular), with A = q t q^H. |
| `HermitianEigen` | `values` (ascending) and `vectors` (unitary). |
| `Expm` | `value` (the exponential) and `squarings` (the number of squarings used). |
| `SymbolicDerivatives` | A function from (order, point expression) to the derivative as an `Expr`. |
| `ComplexDerivatives` | A function from (z, order) to the derivative of `f` at z, as a complex number. |
| `MatrixOfTime` | A function from t to a `ZMatrix`. |

## API

### Exact closed forms

| Function | Result |
| :--- | :--- |
| `spectral_decomposition(a)` | The `SpectralComponent`s of the square rational matrix `a`. The projectors sum to the identity. |
| `nilpotent_powers(c)` | `N^j P / j!` for each `j` below the index of the component `c`: the matrices that belong to the derivatives of a function there. |
| `exponential_form(a)` | The `ExponentialForm` of exp(tA). |
| `affine_solution_form(a, b, x0)` | The solution of x' = A x + b with x(0) = x0, for constant `b` and `x0`. |
| `derivative_form(f)` | The exact derivative with respect to t. |
| `value_at_zero(f)` | The exact value at t = 0. |
| `evaluate_form(f, t)` | The value at `t` in double precision, row-major. |
| `form_to_expr(f, symbol)` | The entries as expressions in `symbol`, using exp, cos, sin, cosh and sinh. |
| `primary_matrix_function(a, f)` | f(A) as expressions, from `f` and its derivatives at the eigenvalues. Only rational and real quadratic eigenvalues are supported, since `Expr` has no imaginary unit. A complex pair gives `not_implemented`. |

### Baker-Campbell-Hausdorff

| Function | Result |
| :--- | :--- |
| `bch_series(max_degree)` | The terms of degrees 1 to `max_degree` of Z = log(e^X e^Y) in the free Lie algebra, by Dynkin's formula. Entry d - 1 holds degree d. The bracket words are not reduced by the Jacobi identity, so they are not a basis. |
| `bch_matrices(x, y, max_degree)` | The same terms evaluated on two square rational matrices of one size. |

### Dense complex matrices

| Function | Result |
| :--- | :--- |
| `ZMatrix::zero(rows, cols)`, `ZMatrix::identity(n)` | The zero matrix and the identity. |
| `ZMatrix::from_real(rows, cols, entries)` | A matrix from `rows * cols` finite real entries, row by row. |
| `ZMatrix::from_complex(rows, cols, entries)` | A matrix from `rows * cols` complex entries, row by row. |
| `times`, `plus`, `minus`, `scaled` | Product, sum, difference, and multiplication by a complex scalar. |
| `adjoint`, `transposed`, `conjugate` | Conjugate transpose, transpose, and entrywise conjugate. |
| `norm1`, `frobenius`, `is_finite` | The largest absolute column sum; the Frobenius norm; whether every entry is finite. |
| `to_real(tolerance)` | The real parts. Refused with `domain_error` if an imaginary part exceeds `tolerance` times max(1, norm1()). |
| `dense_solve(a, b)` | X with A X = B, by LU factorization with partial pivoting. A zero pivot gives `domain_error`. |
| `complex_schur(a)` | The `ComplexSchur` factorization of a square matrix. |
| `reorder_schur(s, select)` | Unitary swaps that bring the positions marked in `select` to the front. The order within the selected and within the other positions is kept. |
| `hermitian_eigen(a)` | The eigen-decomposition of a Hermitian matrix, by the cyclic Jacobi method. `domain_error` unless `a` is Hermitian to rounding. |

### Exponential family

| Function | Result |
| :--- | :--- |
| `expm_pade13(a)` | exp(A) by scaling and squaring with the [13/13] Pade approximant (Higham, 2005). |
| `expm_action(a, v, t)` | exp(tA) v, without forming the exponential. `v` may have any number of columns. Each series stops at its own column's size. `not_converged` if \|\|tA\|\| needs more than 10^5 steps. |
| `exp_frechet(a, e)` | The Frechet derivative of exp at A in direction E: d/ds exp(A + sE) at s = 0. |
| `exp_condition(a)` | The relative condition number of exp at A in the Frobenius norm. |
| `phi_functions(a, p)` | phi_0(A) to phi_p(A), where phi_0 = exp and phi_k(z) = sum_j z^j / (j + k)!. |

### Named functions

| Function | Result |
| :--- | :--- |
| `principal_sqrt(a)` | The square root whose eigenvalues have positive real part. |
| `principal_log(a)` | The logarithm with eigenvalues in the strip \|Im\| < pi. |
| `principal_root(a, p)` | The p-th root exp(log(A) / p), for `p` at least 1. |
| `matrix_sign(a)` | The matrix sign function. |
| `matrix_cos(a)`, `matrix_sin(a)` | The matrix cosine and sine. |
| `schur_parlett(a, f)` | f(A) for a function analytic on the spectrum, by the Schur-Parlett method (Davies and Higham, 2003). `f` gives its derivatives of any order. |

The branch cut rules are: the square root, logarithm and root refuse an eigenvalue at or on the
closed negative real axis; `matrix_sign` refuses one on the imaginary axis. Both decide in floating point,
and a matrix is refused when some point near the cut has a smallest singular value of A minus that point at most
16 n 2^-52 ||A||_F.

### Magnus integrators

| Function | Result |
| :--- | :--- |
| `magnus_step4(a, t, h)` | The approximation exp(Omega) of the propagator of Y' = A(t) Y from t to t + h, with two Gauss points. |
| `magnus_step6(a, t, h)` | The same, of order 6, by the three-point scheme of Blanes, Casas and Ros. |
| `magnus_propagator(a, t0, t1, steps, order)` | The propagator from t0 to t1 in `steps` equal steps. `order` is 4 or 6. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A wrong shape; a non-square matrix; non-finite input; an eigenvalue on a branch cut; a Hermitian test that fails; a zero pivot; a `phi_functions` or BCH degree out of range; a step count of zero or above 1,000,000 or an order other than 4 or 6. |
| `not_implemented` | An eigenvalue outside the exact class; a complex pair in `primary_matrix_function`; `exp_condition` above order 12. |
| `overflow` | int64 arithmetic in the exact layer, or a result that is not finite. |
| `not_converged` | A QR, Jacobi or Taylor iteration that ran out; `expm_action` with \|\|tA\|\| above 10^5. |

## Example

This is the test `affine system` in `tests/matrix_functions_tests.cpp`. The system x1' = x2,
x2' = -x1 + 1, starting from rest, has solution (1 - cos t, sin t).

```cpp
const Matrix rotation = matrix({{0, 1}, {-1, 0}});
const auto f = affine_solution_form(rotation, matrix({{0}, {1}}), matrix({{0}, {0}}));
const auto v = evaluate_form(*f, 1.3);
// v->at(0) is 1 - cos(1.3), and v->at(1) is sin(1.3).
```

## See also

- [`matrix`](matrix.md), [`eigen`](eigen.md), [`matexp`](matexp.md), [`jordan`](jordan.md)
- [`ratpoly`](ratpoly.md), [`symbolic`](symbolic.md)
- [Documentation hub](../Index.md)
