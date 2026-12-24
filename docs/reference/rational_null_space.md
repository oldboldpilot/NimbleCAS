# `nimblecas.rational_null_space` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/rational_null_space/rational_null_space.cppm`, `src/rational_null_space/rational_null_space.cpp`

The null space of a sparse matrix over the rationals, by reduction of the rows. Exact and unbounded. Depends on
[`core`](core.md) and [`bigrational`](bigrational.md). For the kernel of a small dense matrix with 64-bit entries see
[`eigen`](eigen.md).

```cpp
import nimblecas.rational_null_space;
```

## API

| Name | Meaning |
| :--- | :--- |
| `SparseRow` | A row of a matrix: `std::map` from the column to the entry. Entries of 0 are allowed and ignored |
| `rational_null_space(rows, columns)` | A basis of the vectors x with the sum of value times x_column zero for every row. One vector for each column without a pivot, with 1 at that column and 0 at the other such columns. Empty when only x = 0 solves the equations |

## Errors

| Error | When |
| :--- | :--- |
| `domain_error` | A column index not below `columns`; more than 5000 columns |

## Example

```cpp
import nimblecas.bigrational;

const auto r = [](std::int64_t v) { return BigRational::from_int(v); };
const auto basis = rational_null_space({{{0, r(1)}, {1, r(2)}, {2, r(3)}}, {{0, r(4)}, {1, r(5)}, {2, r(6)}}}, 3);
// x + 2 y + 3 z = 0 and 4 x + 5 y + 6 z = 0: one vector, (1, -2, 1).
```
