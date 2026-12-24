# `nimblecas.normal_forms` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/normal_forms/normal_forms.cppm` and `normal_forms.cpp`

Canonical forms of matrices, computed exactly. The module works with polynomial matrices over Q[x],
with rational function matrices, with constant matrices over Q (similarity, equivalence, congruence),
and with pencils A - x B. Each form comes with the transforming matrices as a certificate: a pair of
matrices that carries the input to the form.

```cpp
import nimblecas.normal_forms;
```

Depends on [`matrix`](matrix.md), [`bigmatrix`](bigmatrix.md), [`bigrational`](bigrational.md),
[`bigratpoly`](bigratpoly.md), [`jordan`](jordan.md) and [`eigen`](eigen.md). Integer Smith and Hermite
forms are in [`homology`](homology.md) and [`diophantine`](diophantine.md). Jordan and Frobenius forms are in
[`jordan`](jordan.md), [`frobenius`](frobenius.md) and [`bigfrobenius`](bigfrobenius.md).

## Conventions

- Constant matrices are `BigMatrix` and polynomials are `BigRationalPoly`, so the arithmetic does not overflow. The Weyr form is the exception: it uses int64 arithmetic.
- `PolyMatrix` is a dense row-major matrix over Q[x].
- A matrix is unimodular when it is square and its determinant is a nonzero constant. Its inverse is also a polynomial matrix.

## Limits

- Dimensions are at most `kMaxFormDimension` = 64 in each direction. Coefficients are unbounded, and their size controls the cost.
- Primary and Kronecker forms factor over Q. When factoring passes its budget, the result is `not_implemented`.
- `weyr_form`: every eigenvalue must be rational. The characteristic polynomial, cleared of denominators, must have coefficients of at most 10^9 in size. Otherwise the result is `not_implemented`. The arithmetic is int64, so an overflow gives `overflow`.
- `congruence_transform`: skew-symmetric pairs are decided completely. Symmetric pairs are refuted by rank, inertia or the square class of the determinant, and confirmed when the two diagonalizations match up to squares. Any other symmetric pair is `not_implemented`.
- The Kronecker certificate is a solution of a linear system, chosen pseudo-randomly with a fixed seed. Certificates are not unique. The form is.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `PolyMatrix` | `rows`, `cols` and `data` (row-major polynomial entries). `zero`, `identity` and `characteristic` (x I - A for a square constant matrix A) build one. `times` multiplies. `is_unimodular` reports whether the matrix is unimodular. |
| `PolynomialSmith` | `left`, `form` and `right`, with left M right = form. |
| `RowForm` | `transform` and `form`, with transform M = form. |
| `PolynomialRatio` | `numerator` and `denominator` (monic and nonzero, coprime to the numerator). |
| `SmithMcMillan` | `left`, `right` and `diagonal` (the nonzero diagonal entries, as ratios). The count of `diagonal` is the normal rank. |
| `SimilarityForm` | `form`, `transform` (with transform^-1 A transform = form) and `blocks` (the polynomial of each companion block, in order). |
| `WeyrForm` | `form`, `transform` (with A = transform form transform^-1) and `characteristics` (one non-increasing list per block). |
| `EquivalencePair` | `left` and `right`, with P A Q = B. |
| `PolyEquivalencePair` | `left` and `right`, with P A Q = B over Q[x]. |
| `KroneckerForm` | `a` (left A right), `b` (left B right), `left`, `right`, `right_indices` and `left_indices` (ascending minimal indices), `infinite_degrees` (ascending), and `finite_divisors` (in the order of `primary_rational_form`). |
| `CongruenceDiagonal` | `diagonal`, `transform` (transform^T A transform = diagonal), and the counts `positive`, `negative` and `zero` (Sylvester's inertia). |
| `SkewForm` | `form` (the symplectic normal form), `transform` and `rank`. |
| `NonnegativeForm` | `form` (form(i, j) = A(order[i], order[j])), `order`, `block_sizes`, `periods` (0 for a 1 x 1 zero block), `irreducible` and `primitive`. |

### Polynomial matrices

| Function | Result |
| :--- | :--- |
| `polynomial_smith_form(m)` | Unimodular `left` and `right` with left M right = a diagonal form with monic entries, each dividing the next, followed by zeros. |
| `polynomial_hermite_form(m)` | The row echelon form with monic pivots, and entries above each pivot of lower degree. It is unique. |
| `popov_form(m)` | The Popov form, which is unique. Each pivot is the rightmost entry of largest degree in its row. Pivots are monic, lie in distinct columns, and have larger degree than the other entries of their column. Zero rows come last. |
| `smith_mcmillan_form(rows, cols, entries)` | The Smith-McMillan form of the rational matrix whose entries are given row by row. A zero denominator gives `division_by_zero`. |

### Similarity

| Function | Result |
| :--- | :--- |
| `invariant_rational_form(a)` | The rational canonical form: companion blocks of the invariant factors, each dividing the next. |
| `primary_rational_form(a)` | The primary rational canonical form: companion blocks of the elementary divisors p^e, ordered by the degree of p, the coefficients of p, and e. |
| `similarity_transform(a, b)` | An invertible S with S^-1 A S = B, or nothing if A and B are not similar over Q. |
| `weyr_form(a)` | The Weyr form of a matrix whose eigenvalues are all rational. Each eigenvalue block has lambda times the identity on its diagonal, with [I; 0] above it. |

### Equivalence

| Function | Result |
| :--- | :--- |
| `equivalence_transform(a, b)` | Invertible P and Q with P A Q = B, or nothing if the shapes or ranks differ. |
| `polynomial_equivalence(a, b)` | Unimodular P and Q with P A Q = B, or nothing if the Smith forms differ. |

### Pencils A - x B

`kronecker_form` gives left (A - x B) right as a block diagonal matrix, in this order:

- for each right minimal index e, a block L_e of size e x (e + 1), with -x in column i and 1 in column i + 1;
- for each left minimal index h, the block L_h^T of size (h + 1) x h;
- for each infinite elementary divisor of degree k, I - x N, where N is the k x k nilpotent Jordan block;
- for each finite elementary divisor p^e, C - x I, where C is the companion matrix.

| Function | Result |
| :--- | :--- |
| `kronecker_form(a, b)` | The `KroneckerForm` of the pencil A - x B. |
| `weierstrass_form(a, b)` | The same for a regular pencil (square, with det(A - x B) not identically zero). It has no minimal indices. `domain_error` otherwise. |

### Congruence

| Function | Result |
| :--- | :--- |
| `congruence_diagonalization(a)` | For a symmetric A, a diagonal matrix congruent to it, with the transform and the inertia counts. |
| `skew_normal_form(a)` | For a skew-symmetric A, the form diag of blocks [[0, 1], [-1, 0]] and zeros, with the transform and the rank. |
| `pfaffian(a)` | The Pfaffian of a skew-symmetric matrix. Its square is the determinant. |
| `congruence_transform(a, b)` | S with S^T A S = B for two symmetric or two skew-symmetric matrices, or nothing if they are not congruent (see Limits). |

### Nonnegative matrices

| Function | Result |
| :--- | :--- |
| `nonnegative_frobenius_form(a)` | A permutation that makes a nonnegative matrix block upper triangular, with irreducible blocks (or 1 x 1 zero blocks). It also gives the period of each block, and whether the matrix is irreducible and primitive. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A wrong shape or symmetry; a dimension above 64; a negative entry in `nonnegative_frobenius_form`; a singular pencil in `weierstrass_form`. |
| `division_by_zero` | A zero denominator in `smith_mcmillan_form`. |
| `not_implemented` | A factoring budget overrun; an undecided congruence; `weyr_form` on a matrix whose eigenvalues are not all rational, or whose coefficients are too large. |
| `overflow` | `weyr_form`, in its int64 arithmetic. |
| `not_converged` | No invertible Kronecker transform found. |
| `undefined_value` | The Kronecker decomposition's blocks do not add up to the full size of the pencil. This is an internal check in `kronecker_form`; the interface does not list it. |

## Example

This is the test `Smith, Hermite, Popov` in `tests/normal_forms_tests.cpp`. The matrix is
diag(x, x - 1), written here as a polynomial matrix with entries x, 0, 0 and x - 1.

```cpp
auto poly(const std::vector<std::int64_t>& c) -> Poly {
    std::vector<BigRational> v;
    for (const auto x : c) {
        v.push_back(q(x));
    }
    return Poly::from_coeffs(std::move(v));
}

auto polys(std::size_t rows, std::size_t cols,
           const std::vector<std::vector<std::int64_t>>& entries) -> PolyMatrix {
    PolyMatrix m = PolyMatrix::zero(rows, cols);
    for (std::size_t k = 0; k < entries.size(); ++k) {
        m.data.at(k) = poly(entries.at(k));
    }
    return m;
}

const PolyMatrix d = polys(2, 2, {{0, 1}, {}, {}, {-1, 1}});

const auto s = polynomial_smith_form(d);
// s->form is diag(1, x^2 - x), and s->left * d * s->right equals s->form.
```

## See also

- [`matrix`](matrix.md), [`bigmatrix`](bigmatrix.md), [`bigratpoly`](bigratpoly.md)
- [`jordan`](jordan.md), [`frobenius`](frobenius.md), [`homology`](homology.md), [`diophantine`](diophantine.md)
- [Documentation hub](../Index.md)
