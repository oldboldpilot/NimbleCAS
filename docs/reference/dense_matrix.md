# `nimblecas.dense_matrix` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/dense_matrix/dense_matrix.cppm` · Tests: `tests/dense_matrix_tests.cpp`, `tests/fuzz/dense_matrix_fuzz.cpp`

The dense matrix of doubles or complex doubles that the numerical modules share, stored row by row in one block. `statbase`,
`dense_solvers`, `eigensolve` and `linear_systems` give it to their importers. A function that text can call takes it as a
list of rows: `[[1, 2], [3, 4]]`.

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
| `ComplexDouble`, `ComplexVector` | `std::complex<double>`, and a `std::vector` of them. |
| `RealMatrix` | Type alias for `RowMatrix<double>`. |
| `DenseMatrix`, `ZMatrix` | Type aliases for `RowMatrix<std::complex<double>>`. `ZMatrix` is the name in [`matrix_functions`](matrix_functions.md) and the modules on it. |

### RowMatrix members

| Member | Signature | Meaning |
| :--- | :--- | :--- |
| `RowMatrix()` | default constructor | The empty matrix (0 by 0). |
| `RowMatrix(rows, cols)` | `RowMatrix(std::size_t rows, std::size_t cols)` | A matrix of zeros with that shape. More than `kMaxMatrixEntries` entries give the empty matrix. |
| `RowMatrix(rows, cols, entries)` | `RowMatrix(std::size_t rows, std::size_t cols, std::vector<T> entries)` | The matrix with these entries, row by row. The empty matrix when there are not `rows * cols` of them. |
| `identity(n)` | `static auto identity(std::size_t n) -> RowMatrix` | The n by n identity matrix. |
| `from_rows(rows)` | `static auto from_rows(const std::vector<std::vector<T>>&) -> Result<RowMatrix>` | The matrix with the given rows. Refused (`domain_error`) for rows of unequal length or for an entry that is not finite. |
| `from_entries(rows, cols, entries)` | `static auto from_entries(std::size_t rows, std::size_t cols, std::vector<T> entries) -> Result<RowMatrix>` | The matrix with these entries, row by row. Refused (`domain_error`) unless there are `rows * cols` finite ones. |
| `from_real(rows, cols, entries)` | `static auto from_real(std::size_t rows, std::size_t cols, std::span<const double> entries) -> Result<RowMatrix>` | The same for a complex matrix from real entries. |
| `rows()` | `[[nodiscard]] auto rows() const noexcept -> std::size_t` | The number of rows. |
| `cols()` | `[[nodiscard]] auto cols() const noexcept -> std::size_t` | The number of columns. |
| `row(i)` | `[[nodiscard]] auto row(std::size_t i) -> std::span<T>` | Row i as a span: read-only for a constant matrix, writable otherwise. |
| `operator()(i, j)` | `[[nodiscard]] auto operator()(std::size_t i, std::size_t j) -> T&` | The entry in row i and column j: a value for a constant matrix, writable otherwise. |
| `at(i, j)` | `[[nodiscard]] auto at(std::size_t i, std::size_t j) const -> T` | The value of that entry. |
| `set(i, j, value)` | `auto set(std::size_t i, std::size_t j, T value) -> void` | Sets the entry in row i and column j. |
| `column(j)` | `[[nodiscard]] auto column(std::size_t j) const -> std::vector<T>` | Column j as a `std::vector<T>`. |
| `entries()` | `[[nodiscard]] auto entries() noexcept -> std::span<T>` | All entries, row by row: read-only for a constant matrix, writable otherwise. |
| `finite()` | `[[nodiscard]] auto finite() const -> bool` | True when every entry is finite. |
| `reshaped(rows, cols)` | `[[nodiscard]] auto reshaped(std::size_t rows, std::size_t cols) const -> RowMatrix` | The same entries, row by row, in another shape. The empty matrix when it has not as many. |
| `transposed()` | `[[nodiscard]] auto transposed() const -> RowMatrix` | The transpose. |
| `adjoint()` | `[[nodiscard]] auto adjoint() const -> RowMatrix` | The conjugate transpose. |
| `plus(other, factor)` | `[[nodiscard]] auto plus(const RowMatrix& other, T factor = 1.0) const -> RowMatrix` | This matrix and `factor` times the other. The empty matrix when the shapes do not fit. |
| `minus(other)` | `[[nodiscard]] auto minus(const RowMatrix& other) const -> RowMatrix` | The difference. The empty matrix when the shapes do not fit. |
| `scaled(factor)` | `[[nodiscard]] auto scaled(T factor) const -> RowMatrix` | Every entry times `factor`. |
| `times(other)` | `[[nodiscard]] auto times(const RowMatrix& other) const -> RowMatrix` | The product. The empty matrix when the shapes do not fit. Its entries may overflow. |
| `norm1()` | `[[nodiscard]] auto norm1() const -> double` | The largest sum of absolute values in a column. |
| `frobenius()` | `[[nodiscard]] auto frobenius() const -> double` | The root of the sum of the squares, also where a square leaves the range of a double. |
| `operator==` | `[[nodiscard]] auto operator==(const RowMatrix&) const -> bool` | True when shapes and all entries are equal. |

All members but the two norms are `constexpr`.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | `from_rows` with rows of unequal length, `from_entries` and `from_real` with another number of entries, or an entry that is not finite. |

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
