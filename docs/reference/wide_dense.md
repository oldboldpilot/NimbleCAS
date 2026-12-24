# `nimblecas.wide_dense` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/wide_dense/` · Tests: `tests/wide_dense_tests.cpp`, `tests/fuzz/wide_dense_fuzz.cpp`

Small dense matrices of 512-bit numbers. They serve for constants and filters that are computed once, through
badly conditioned equations, and rounded to `double` at the end. For exact matrices use [`matrix`](matrix.md) and
[`bigmatrix`](bigmatrix.md).

```cpp
import nimblecas.wide_dense;
```

## Conventions

A `WideRow` is a vector of `WideReal` (512-bit precision numbers). A `WideRows` is a list of rows, all of the same length.

- `wide_transpose` and `wide_product` return no rows when the rows have different lengths or the shapes do not fit.
- `wide_dot` and `wide_accumulate` run over the shorter length.
- An undefined `WideReal` (such as 1 / 0) goes through every operation; `wide_rounded` reports it.

## Accuracy and limits

- A `WideReal` has 512 bits, about 154 digits.
- Sums and products of whole numbers are exact as long as they have fewer than 512 bits.
- `wide_solve` has a relative error of about the condition number times 2^-500. A pivot below 2^-480 times the
  largest entry counts as 0, and the matrix as singular.
- The time grows with the third power of the size. The functions are written for sizes up to some dozens.

## API

### Types

| Name | Meaning |
| :--- | :--- |
| `WideRow` | A vector of `WideReal` (512-bit precision). |
| `WideRows` | A vector of `WideRow`, the rows of a matrix; all rows have the same length. |

### Functions

| Function | Meaning |
| :--- | :--- |
| `wide_zeros(rows, cols)` | A matrix of zeros. |
| `wide_identity(n)` | The n × n identity matrix. |
| `wide_transpose(a)` | The transpose of `a`. No rows if the lengths of the rows differ. |
| `wide_dot(a, b)` | The dot product over the shorter length. |
| `wide_accumulate(target, factor, source)` | `target += factor * source` over the shorter length. |
| `wide_product(a, b)` | The matrix product `a * b`. No rows if the shapes do not match. |
| `wide_solve(a, b)` | The matrix X such that A X = B, by Gaussian elimination with pivots. `domain_error` for a singular A, rows of different lengths, or shapes that do not fit. |
| `wide_cholesky(a)` | The lower triangular L such that L L^T = A, from the lower triangle of A. `domain_error` unless A is square and positive definite. |
| `wide_rounded(row)` | A vector of `double` from one `WideRow`. `domain_error` for an undefined number; `overflow` for values too large to represent as `double`. |
| `wide_rounded(a)` | A `RealMatrix` from a `WideRows`. `domain_error` for an undefined number or rows of different lengths; `overflow` for values too large to represent as `double`. |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A singular matrix, or one that is not positive definite; rows of different lengths; shapes that do not fit; an undefined number to round. |
| `overflow` | A number to round exceeds the range of `double`. |

## Example

The inverse of the Hilbert matrix with the entries 1/(i + j + 1) consists of integers. In `double` it is lost
from size 13 on, here it comes out exactly after rounding:

```cpp
using namespace nimblecas;

WideRows h = wide_zeros(10, 10);
for (std::int64_t i = 0; WideRow& row : h) {
    std::ranges::generate(row, [i, j = 0] mutable { return WideReal::ratio(1, i + j++ + 1); });
    ++i;
}
const Result<RealMatrix> inverse = wide_solve(h, wide_identity(10)).and_then([](const WideRows& x) { return wide_rounded(x); });
```

## See also

- [Documentation hub](../Index.md) · [`widefloat`](widefloat.md) · [`dense_matrix`](dense_matrix.md)
