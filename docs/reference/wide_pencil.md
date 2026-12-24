# `nimblecas.wide_pencil` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/wide_pencil/wide_pencil.cppm`

Eigenvalues of D + p M as functions of a complex parameter p, in 512-bit arithmetic, for the functions of DLMF chapters 28 to 30 whose coefficients satisfy a recurrence of three terms. D is diagonal and M is real symmetric tridiagonal. For real p the eigenvalues never meet and are ordered from below. For complex p they are branches of one function: two branches are equal at isolated branch points, and the branch n is that of D's n-th entry, continued along the straight line from 0 to p. So the cuts run from the branch points outwards. The eigenvector has sum v_i^2 = 1 without conjugates, and is computed from the unit vector at p = 0.

| Name | Signature | Meaning |
|---|---|---|
| `WidePencil` | `struct WidePencil { std::vector<WideReal> fixed; std::vector<WideReal> slope; std::vector<WideReal> coupling; std::size_t index = 0; bool both_ways = false; }` | the matrices D and M: row i of (D + p M) x is `p * coupling_(i-1) * x_(i-1) + (fixed_i + p * slope_i) * x_i + p * coupling_i * x_(i+1)`. The entries of `fixed` are distinct. `index` is the row of the branch; `both_ways` says that the matrix extends in both directions |
| `pencil_eigenpair` | `auto pencil_eigenpair(const std::function<WidePencil(std::size_t)>& make, const WideComplex& p, std::size_t rows) -> Result<WideComplexEigenpair>` | the eigenvalue and the eigenvector with sum v_i^2 = 1 (the type is that of [`wide_tridiagonal`](wide_tridiagonal.md)). `make` gives a part of the infinite matrices with about the given number of rows |

## Limits and accuracy

The eigenpair is followed in doubles along the straight line from 0 to p, by Rayleigh's iteration from one point to the next, and refined in 512 bits at the end. Eigenvectors of different branches have sum v_i w_i = 0, and those of one branch at near points have a sum near 1, so that a step onto another branch is found and repeated with a smaller length. A branch point on the line is passed on a half circle. `pencil_eigenpair` calls `make` on sizes starting from `rows` and doubled until the eigenvector has decayed to 2^-420 at the ends.

On a cut the value is that of the points with a smaller |arg p|. Within about 1e-11 |p| of a cut the side is not certain. Within about 1e-7 |p| of a branch point the eigenvector has no such norm, and the function refuses.

## Errors

| Error | When |
|---|---|
| `domain_error` | p is not finite; the fixed, slope and coupling vectors of the pencil have different lengths; the row `index` is not in those vectors |
| `not_implemented` | p is within about 1e-7 \|p\| of a branch point; more than 1024 rows are needed; the line needs more than 20000 steps |

## Example

The eigenvalue b_2(q) of Mathieu's equation for q = 1 + i, from the coefficients of se_2 (DLMF 28.4):

```cpp
import std;
import nimblecas.core;
import nimblecas.widefloat;
import nimblecas.wide_tridiagonal;
import nimblecas.wide_pencil;

using namespace nimblecas;

auto main() -> int {
    const auto sines = [](std::size_t rows) {
        WidePencil m{{}, std::vector<WideReal>(rows), std::vector<WideReal>(rows, WideReal{1.0})};
        for (const std::size_t i : std::views::iota(0uz, rows)) {
            const double k = 2.0 * static_cast<double>(i) + 2.0;
            m.fixed.emplace_back(k * k);
        }
        return m;
    };
    pencil_eigenpair(sines, WideComplex{1.0, 1.0}, 30).and_then([](const WideComplexEigenpair& e) { return e.value.rounded(); }).transform([](std::complex<double> b) {
        std::println("{} {}", b.real(), b.imag());
        return true;
    });
}
```

## Tests

- `tests/wide_pencil_tests.cpp`: a_n(q) and b_n(q) against a separate program in mpmath that follows the eigenvalue from q = 0 in 1500 steps, also on a cut; a_0 and a_2 before and behind the point q = 1.468768... i where they are equal, and on both sides of the next one; the norm; the refusals.
- `tests/fuzz/wide_pencil_fuzz.cpp`: the eigenvector satisfies the equation; for real p the eigenvalue is that of this number by bisection in `nimblecas.wide_tridiagonal`; the values for the conjugate of p are the conjugates; different branches are different.
