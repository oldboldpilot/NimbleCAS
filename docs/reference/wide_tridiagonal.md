# `nimblecas.wide_tridiagonal` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/wide_tridiagonal/wide_tridiagonal.cppm`

Eigenvalues and eigenvectors of real tridiagonal matrices in 512-bit arithmetic (the working precision of `nimblecas.widefloat`). The module is for the series of the functions of DLMF chapters 28 to 31, whose coefficients satisfy a recurrence of three terms. An eigenvector has a small relative error in every component, including those far below the largest, because each component is a product of ratios that a stable recurrence gives. Every function returns a `Result` and reports a `MathError` for an argument outside its domain.

Row i of the product with x is `below_i x_(i-1) + diagonal_i x_i + above_i x_(i+1)`. The three vectors of a `WideTridiagonal` have the same length; the first element of `below` and the last element of `above` are not used.

| Name | Signature | Meaning |
|---|---|---|
| `WideTridiagonal` | `struct WideTridiagonal { std::vector<WideReal> below; std::vector<WideReal> diagonal; std::vector<WideReal> above; }` | the rows of a matrix |
| `WideEigenpair` | `struct WideEigenpair { WideReal value; std::vector<WideReal> vector; }` | an eigenvalue and an eigenvector; the largest component is 1, up to a factor near 1 |
| `tridiagonal_count_below` | `auto tridiagonal_count_below(const WideTridiagonal& t, const WideReal& x) -> Result<std::size_t>` | the number of eigenvalues below x |
| `tridiagonal_eigenpair` | `auto tridiagonal_eigenpair(const WideTridiagonal& t, std::size_t index) -> Result<WideEigenpair>` | the eigenvalue with the given index from below, counted from 0 |
| `tridiagonal_refined` | `auto tridiagonal_refined(const WideTridiagonal& t, const WideReal& approximation) -> Result<WideEigenpair>` | the eigenvalue that Newton's iteration finds from an approximation |
| `kMostRows` | `inline constexpr std::size_t kMostRows = 1024` | the largest number of rows that a series may need |
| `tridiagonal_limit` | `template <class Make, class Find> auto tridiagonal_limit(Make make, Find find, std::size_t start) -> Result<WideEigenpair>` | the eigenpair of the infinite matrix whose first rows `make(size)` returns; the size starts at `start` (and at least 8) and is doubled |

## Limits and accuracy

The products `above_i below_(i+1)` must not be negative for `tridiagonal_count_below` and `tridiagonal_eigenpair`. Such a matrix has only real eigenvalues. `tridiagonal_refined` accepts products of any sign.

`tridiagonal_limit` doubles the size until the last components of the eigenvector are below 2^-420 of the largest. The size never exceeds `kMostRows`. A vector that does not decay gives no limit, and the function reports `not_implemented`.

## Errors

| Error | When |
|---|---|
| `domain_error` | the vectors of a matrix have different or zero length; a number is undefined; the index is not below the size; for `tridiagonal_count_below` and `tridiagonal_eigenpair`, a product `above_i below_(i+1)` is negative |
| `not_implemented` | an eigenvalue cannot be separated from its neighbours in 512 bits; a series needs more than `kMostRows` rows |

## Example

From `tests/wide_tridiagonal_tests.cpp`: the eigenvalue a_0(1) of Mathieu's equation is -0.45513860410741354823263318752888586691651984219667. The test takes the limit of an infinite matrix with the rows of the test, and compares the result with that value to 150 bits.

```cpp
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

`tests/wide_tridiagonal_tests.cpp` checks matrices whose eigenvalues and eigenvectors are known in closed form, including a matrix that is not symmetrizable. It checks the limits of infinite matrices against a characteristic value of Mathieu's equation, computed by mpmath with 50 digits, and it checks that a matrix whose vector does not decay has no limit. It checks eigenvalue counts, including a triangular matrix, and it checks the refusals.

The fuzz harness `tests/fuzz/wide_tridiagonal_fuzz.cpp` checks, on random matrices, the residual of each eigenpair, the count of eigenvalues on either side of each eigenvalue, the trace, the monotonicity of the count with a variational bound, the residual of refined eigenpairs, and the independence of the limit from the starting size. Each residual is compared with the size of the largest entry of the matrix.
