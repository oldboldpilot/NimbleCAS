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

`tridiagonal_limit` doubles the size until the last two components of the eigenvector are below 2^-420 of the largest. An error from `find` is returned unchanged. The size never exceeds `kMostRows`. A vector that does not decay gives no limit, and the function reports `not_implemented`.

## Errors

| Error | When |
|---|---|
| `domain_error` | the vectors of a matrix have different or zero length; a number is undefined; the index is not below the size; for `tridiagonal_count_below` and `tridiagonal_eigenpair`, a product `above_i below_(i+1)` is negative |
| `not_implemented` | an eigenvalue cannot be separated from its neighbours in 512 bits; a series needs more than `kMostRows` rows; `tridiagonal_refined` does not converge within 40 Newton steps |

## Example

Adapted from the `infinite` test in `tests/wide_tridiagonal_tests.cpp`. The test's helper `constant(n, below, diagonal, above)` fills the three vectors with one value. The block leaves out the test's other checks.

```cpp
const auto make = [](std::size_t n) {
    auto m = constant(n, 1.0, 0.0, 1.0);
    for (auto [i, d] : m.diagonal | std::views::enumerate) {
        d = WideReal{4.0 * static_cast<double>(i * i)};
    }
    *std::ranges::next(m.below.begin()) = WideReal{2.0};
    return m;
};
const auto value = [&](std::size_t index) {
    return tridiagonal_limit(make, [index](const WideTridiagonal& m) { return tridiagonal_eigenpair(m, index); }, 8).transform([](const WideEigenpair& p) { return p.value; });
};
t.expect(value(0) && agree(*value(0), WideReal::parse("-0.45513860410741354823263318752888586691651984219667"), 150), "a_0(1)");
```

The `value(0)` result is a_0(1) = -0.45513860410741354823, and the test expects it to agree with the reference value to 150 bits.

## Tests

- `tests/wide_tridiagonal_tests.cpp`: matrices with known eigenvalues and eigenvectors, including a matrix that is not symmetrizable; Mathieu limits, with reference values from mpmath at 50 digits; a vector that does not decay, which has no limit; eigenvalue counts, including a matrix with zero couplings that the test calls triangular; and the refusals.
- `tests/fuzz/wide_tridiagonal_fuzz.cpp`: on random matrices, the eigenpair residuals, the counts, the trace, the variational bounds, the refined residuals, and the independence from the starting size. Each residual is compared with the size of the largest entry of the matrix.
