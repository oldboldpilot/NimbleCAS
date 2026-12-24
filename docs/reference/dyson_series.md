# nimblecas.dyson_series

Dyson and Lippmann-Schwinger equations for matrices and their series. The functions are in `nimblecas::green`.

## Convention

Units with hbar = 1, and Green functions of the physicists, G(E) = (E - H)^-1, G0(E) = (E - H0)^-1 for H = H0 + V. Then G = G0 + G0 V G = G0 + G0 T G0, with T = V + V G0 T, the sum over n of V (G0 V)^n (Born) and of G0 (V G0)^n (Dyson). V may be any self-energy at the energy of G0.

### Series

| Name | Purpose |
| :--- | :--- |
| `resolvent_matrix` | (E - H)^-1; H need not be Hermitian. |
| `dyson_green` | (1 - G0 S)^-1 G0 from a self-energy. |
| `transition_matrix` | V (1 - G0 V)^-1. |

### Born and Dyson series

| Name | Purpose |
| :--- | :--- |
| `born_terms` | The terms of orders 0 to order <= 1000, not summed: V (G0 V)^n. |
| `dyson_terms` | The terms of orders 0 to order <= 1000, not summed: G0 (V G0)^n. |
| `born_radius` | The largest modulus of an eigenvalue of G0 V; both series converge for it below 1, and only then for every state (Weinberg). |

### Time-ordered exponentials

| Name | Purpose |
| :--- | :--- |
| `time_ordered_terms` | The terms of exp(-i (H0 + V) t) of orders 0 to order in V: n = 0 is exp(-i H0 t), and n = 1 the integral over s from 0 to t of exp(-i H0 (t - s)) (-i V) exp(-i H0 s). |

## Signatures

The declarations from `src/dyson_series/dyson_series.cppm`, in the namespace `nimblecas::green`.

```cpp
import nimblecas.dense_matrix;

auto resolvent_matrix(const DenseMatrix& h, std::complex<double> energy) -> Result<DenseMatrix>;
auto dyson_green(const DenseMatrix& g0, const DenseMatrix& self_energy) -> Result<DenseMatrix>;
auto transition_matrix(const DenseMatrix& g0, const DenseMatrix& v) -> Result<DenseMatrix>;
auto born_terms(const DenseMatrix& g0, const DenseMatrix& v, int order) -> Result<std::vector<DenseMatrix>>;
auto dyson_terms(const DenseMatrix& g0, const DenseMatrix& self_energy, int order) -> Result<std::vector<DenseMatrix>>;
auto born_radius(const DenseMatrix& g0, const DenseMatrix& v) -> Result<double>;
auto time_ordered_terms(const DenseMatrix& h0, const DenseMatrix& v, double t, int order) -> Result<std::vector<DenseMatrix>>;
```

## Limits

- `DenseMatrix` is the complex matrix of `nimblecas.dense_matrix`.
- Matrices are square and of the same size, 1 to 512.
- `born_terms` and `dyson_terms`: order >= 0 and order <= 1000.
- `time_ordered_terms`: (order + 1) times the size at most 512 by one exponential of a block matrix.
- Both series converge for `born_radius` below 1, and only then for every state.

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | Arguments outside the stated range or not finite, matrices that are not of the same size, singular matrix (E at a level). |
| `overflow` | A value beyond double. |

## Example

The check "the whole Green function" is from the test `two_levels` in `tests/dyson_series_tests.cpp`. It checks the Green function of two levels coupled by 0.5 at E = 3.

```cpp
using Z = std::complex<double>;
using Rows = std::vector<std::vector<Z>>;
auto close(const DenseMatrix& a, const DenseMatrix& b, double error = 1e-14) -> bool {
    return a.rows() == b.rows() && a.cols() == b.cols() && std::ranges::all_of(a.minus(b).entries(), [&](Z d) { return std::abs(d) <= error; });
}

auto matrix(const Rows& rows) -> DenseMatrix { return DenseMatrix::from_rows(rows).value_or(DenseMatrix{}); }
auto near(const Result<DenseMatrix>& got, const DenseMatrix& want, double error = 1e-14) -> bool { return got.transform([&](const DenseMatrix& v) { return close(v, want, error); }) == true; }

const DenseMatrix kFree = matrix({{0.5, 0.0}, {0.0, 0.25}});
const DenseMatrix kCoupling = matrix({{0.0, 0.5}, {0.5, 0.0}});
const DenseMatrix green = matrix({{4 / 7.75, 0.5 / 7.75}, {0.5 / 7.75, 2 / 7.75}});
t.expect(near(resolvent_matrix(matrix({{1.0, 0.5}, {0.5, -1.0}}), 3), green) && near(dyson_green(kFree, kCoupling), green), "the whole Green function");
```

## See also

- [point_interactions.md](point_interactions.md)
- [lippmann_schwinger.md](lippmann_schwinger.md)
- [Documentation hub](../Index.md)
