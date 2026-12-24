# `nimblecas.ztransform` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/ztransform/ztransform.cppm`, `src/ztransform/ztransform.cpp` · Tests: `tests/ztransform_tests.cpp`

Table-driven symbolic unilateral Z-transform (`z_transform`) and exact rational inverse
(`inverse_ztransform`) via partial-fraction decomposition of $F(z)/z$ over $\mathbb{Q}$.

```cpp
import nimblecas.ztransform;
```

Depends on [`core`](core.md), [`symbolic`](symbolic.md), [`simplify`](simplify.md),
[`ratpoly`](ratpoly.md), and [`pfd`](pfd.md).

## Honesty boundary

`z_transform` recognises elementary discrete-time forms (`c`, `n`, `n^2`, `a^n`, `n*a^n`,
`dirac(n-k)`, `heaviside(n-k)`, `cos(w*n)`, `sin(w*n)`) combined by linearity; anything
outside the table returns `MathError::not_implemented`. `inverse_ztransform` inverts
proper causal rational functions with rational poles of multiplicity $\le 2$ (and poles at
$z = 0$ of any multiplicity); improper functions or higher-degree irreducible factors
return `MathError::not_implemented`. So do a shift that leaves 64 bits and a ratio that expands beyond degree 1000.

## API

| Symbol | Role |
| :--- | :--- |
| `z_transform(f, n, z)` | Unilateral Z-transform $\sum_{n=0}^\infty f[n] z^{-n}$. |
| `inverse_ztransform(F, z, n)` | Exact inverse Z-transform of proper causal rational $F(z) \in \mathbb{Q}(z)$. |

## See also

- [Documentation hub](../Index.md) · [`laplace`](laplace.md)
