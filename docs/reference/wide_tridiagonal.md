# `nimblecas.wide_tridiagonal` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/wide_tridiagonal/wide_tridiagonal.cppm`

Eigenvalues and eigenvectors of tridiagonal matrices in 512-bit arithmetic (the working precision of `nimblecas.widefloat`), with real or complex entries. The module is for the series of the functions of DLMF chapters 28 to 31, whose coefficients satisfy a recurrence of three terms. An eigenvector has a small relative error in every component, including those far below the largest, because each component is a product of ratios that a stable recurrence gives. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

Row i of the product with x is `below_i x_(i-1) + diagonal_i x_i + above_i x_(i+1)`. The three vectors of a `WideTridiagonal` have the same length; the first element of `below` and the last element of `above` are not used.

| Name | Signature | Meaning |
|---|---|---|
| `ThreeDiagonals` | `template <class Number> struct ThreeDiagonals { std::vector<Number> below; std::vector<Number> diagonal; std::vector<Number> above; }` | the rows of a matrix; `Number` is a numeric type |
| `TridiagonalEigenpair` | `template <class Number> struct TridiagonalEigenpair { Number value; std::vector<Number> vector; }` | an eigenvalue and an eigenvector; the largest component is 1, up to a factor near 1 |
| `WideTridiagonal` | `using WideTridiagonal = ThreeDiagonals<WideReal>` | a matrix with real entries |
| `WideComplexTridiagonal` | `using WideComplexTridiagonal = ThreeDiagonals<WideComplex>` | a matrix with complex entries |
| `WideEigenpair` | `using WideEigenpair = TridiagonalEigenpair<WideReal>` | a real eigenvalue and eigenvector |
| `WideComplexEigenpair` | `using WideComplexEigenpair = TridiagonalEigenpair<WideComplex>` | a complex eigenvalue and eigenvector |
| `tridiagonal_count_below` | `auto tridiagonal_count_below(const WideTridiagonal& t, const WideReal& x) -> Result<std::size_t>` | the number of eigenvalues below x |
| `tridiagonal_eigenpair` | `auto tridiagonal_eigenpair(const WideTridiagonal& t, std::size_t index) -> Result<WideEigenpair>` | the eigenvalue with the given index from below, counted from 0 |
| `tridiagonal_refined` | `auto tridiagonal_refined(const WideTridiagonal& t, const WideReal& approximation) -> Result<WideEigenpair>` and `auto tridiagonal_refined(const WideComplexTridiagonal& t, const WideComplex& approximation) -> Result<WideComplexEigenpair>` | the eigenvalue that Newton's iteration finds from an approximation |
| `kMostRows` | `inline constexpr std::size_t kMostRows = 1024` | the largest number of rows that a series may need |
| `tridiagonal_limit` | `template <class Make, class Find> auto tridiagonal_limit(Make make, Find find, std::size_t start) -> Result<WideEigenpair>` | the eigenpair of the infinite matrix whose first rows `make(size)` returns; the size starts at `start` (and at least 8) and is doubled |

## Limits and accuracy

For real matrices, the products `above_i below_(i+1)` must not be negative for `tridiagonal_count_below` and `tridiagonal_eigenpair`. Such a matrix has only real eigenvalues. `tridiagonal_refined` accepts products of any sign, and works with complex matrices as well.

`tridiagonal_limit` doubles the size until the last two components of the eigenvector are below 2^-420 of the largest. An error from `find` is returned unchanged. The size never exceeds `kMostRows`. A vector that does not decay gives no limit, and the function reports `not_implemented`.

## Errors

| Error | When |
|---|---|
| `domain_error` | the vectors of a matrix have different or zero length; a number is undefined; the index is not below the size; for `tridiagonal_count_below` and `tridiagonal_eigenpair`, a product `above_i below_(i+1)` is negative |
| `not_implemented` | an eigenvalue cannot be separated from its neighbours in 512 bits; a series needs more than `kMostRows` rows; `tridiagonal_refined` does not converge within 40 Newton steps |

## Example

From `tests/wide_tridiagonal_tests.cpp`: the eigenvalue a_0(1) of Mathieu's equation is -0.45513860410741354823263318752888586691651984219667. The test takes the limit of an infinite matrix with the rows of the test, and compares the result with that value to 150 bits.

```cpp
import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.wide_tridiagonal;

// The rows of the test: below 1 except below_1 = 2, diagonal 4 i^2, above 1.
auto make = [](std::size_t n) {
    nimblecas::WideTridiagonal m{std::vector<nimblecas::WideReal>(n, nimblecas::WideReal{1.0}),
                                 std::vector<nimblecas::WideReal>(n, nimblecas::WideReal{0.0}),
                                 std::vector<nimblecas::WideReal>(n, nimblecas::WideReal{1.0})};
    for (std::size_t i = 0; i < n; ++i) {
        m.diagonal[i] = nimblecas::WideReal{4.0 * static_cast<double>(i * i)};
    }
    m.below[1] = nimblecas::WideReal{2.0};
    return m;
};
auto find = [](const nimblecas::WideTridiagonal& m) { return nimblecas::tridiagonal_eigenpair(m, 0); };

auto a0 = nimblecas::tridiagonal_limit(make, find, 8);  // Result<WideEigenpair>; a0->value is a_0(1)
```

## Tests

- `tests/wide_tridiagonal_tests.cpp`: matrices with known eigenvalues and eigenvectors, including a matrix that is not symmetrizable; Mathieu limits, with reference values from mpmath at 50 digits; a vector that does not decay, which has no limit; eigenvalue counts, including a matrix with zero couplings that the test calls triangular; and the refusals.
- `tests/fuzz/wide_tridiagonal_fuzz.cpp`: on random matrices, the eigenpair residuals, the counts, the trace, the variational bounds, the refined residuals, and the independence from the starting size. Each residual is compared with the size of the largest entry of the matrix.
