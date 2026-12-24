# `nimblecas.dense_matrix` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/dense_matrix/dense_matrix.cppm` · Tests: `tests/dense_matrix_tests.cpp`, `tests/fuzz/dense_matrix_fuzz.cpp`

The dense matrix of doubles or complex doubles that the numerical modules share, stored row by row in one block. `statbase`,
`dense_solvers` and `eigensolve` give it to their importers.

```cpp
import nimblecas.dense_matrix;
```

## Limits

- Floating-point arithmetic, not exact. For exact matrices see [`matrix`](matrix.md) and [`bigmatrix`](bigmatrix.md).
- At most `kMaxMatrixEntries` = 2^31 entries. More entries give the empty matrix, so a function that takes any size checks it.
- An index outside the matrix is a defect of the caller, which the hardened library stops.
- This module has no solvers and no decompositions. Solvers are in [`dense_solvers`](dense_solvers.md), and eigendecompositions in [`eigensolve`](eigensolve.md). Symmetric positive definite operations are in [`statbase`](statbase.md).

## API

| Symbol | Meaning |
| :--- | :--- |
| `MatrixEntry` | Concept: `double` or `std::complex<double>`. |
| `kMaxMatrixEntries` | Maximum entries: 2^31. |
| `RowMatrix` | Template class for dense matrices of `MatrixEntry` type. |
| `RealMatrix` | Type alias for `RowMatrix<double>`. |
| `DenseMatrix` | Type alias for `RowMatrix<std::complex<double>>`. |

### RowMatrix members

| Member | Signature | Meaning |
| :--- | :--- | :--- |
| `RowMatrix()` | default constructor | The empty matrix (0 by 0). |
| `RowMatrix(rows, cols)` | `RowMatrix(std::size_t rows, std::size_t cols)` | A matrix of zeros with that shape. More than `kMaxMatrixEntries` entries give the empty matrix. |
| `identity(n)` | `static auto identity(std::size_t n) -> RowMatrix` | The n by n identity matrix. |
| `from_rows(rows)` | `static auto from_rows(const std::vector<std::vector<T>>&) -> Result<RowMatrix>` | The matrix with the given rows. Refused (`domain_error`) for rows of unequal length or for an entry that is not finite. |
| `rows()` | `[[nodiscard]] auto rows() const noexcept -> std::size_t` | The number of rows. |
| `cols()` | `[[nodiscard]] auto cols() const noexcept -> std::size_t` | The number of columns. |
| `row(i)` | `[[nodiscard]] auto row(std::size_t i) -> std::span<T>` | Row i as a span: read-only for a constant matrix, writable otherwise. |
| `operator()(i, j)` | `[[nodiscard]] auto operator()(std::size_t i, std::size_t j) -> T&` | The entry in row i and column j: a value for a constant matrix, writable otherwise. |
| `at(i, j)` | `[[nodiscard]] auto at(std::size_t i, std::size_t j) const -> T` | The value of that entry. |
| `set(i, j, value)` | `auto set(std::size_t i, std::size_t j, T value) -> void` | Sets the entry in row i and column j. |
| `column(j)` | `[[nodiscard]] auto column(std::size_t j) const -> std::vector<T>` | Column j as a `std::vector<T>`. |
| `entries()` | `[[nodiscard]] auto entries() const noexcept -> std::span<const T>` | All entries, row by row. |
| `finite()` | `[[nodiscard]] auto finite() const -> bool` | True when every entry is finite. |
| `transposed()` | `[[nodiscard]] auto transposed() const -> RowMatrix` | The transpose. |
| `adjoint()` | `[[nodiscard]] auto adjoint() const -> RowMatrix` | The conjugate transpose. |
| `times(other)` | `[[nodiscard]] auto times(const RowMatrix& other) const -> RowMatrix` | The product. The empty matrix when the shapes do not fit. Its entries may overflow. |
| `operator==` | `[[nodiscard]] auto operator==(const RowMatrix&) const -> bool` | True when shapes and all entries are equal. |

All members are `constexpr`.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `from_rows` with rows of unequal length or an entry that is not finite. |

## Example

From `tests/dense_matrix_tests.cpp`.

```cpp
const auto product = RealMatrix::from_rows({{1, 2, 3}, {4, 5, 6}}).and_then([](const RealMatrix& a) {
    return RealMatrix::from_rows({{1, 0}, {2, 1}, {0, -1}}).transform([&a](const RealMatrix& b) { return a.times(b); });
});  // {{5, -1}, {14, -1}}
```

## See also

- [`dense_solvers`](dense_solvers.md), [`eigensolve`](eigensolve.md), [`statbase`](statbase.md)
- [Documentation hub](../Index.md)
