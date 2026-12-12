# `nimblecas.special` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/special/special.cppm`

Numerical implementations of the Abramowitz & Stegun / NIST DLMF special-function
catalogue and vector/matrix norms (ROADMAP §7.1):

- **DLMF 4.13**: `lambert_w(k, z)` for all integer branches $k \in \mathbb{Z}$ (complex),
  real `lambert_w0(x)` and `lambert_wm1(x)`, and `wright_omega(z)` / `wright_omega(x)`.
- **A&S 5**: `e1`, `ei`, `en`, `li`, `si`, `ci`, `shi`, `chi`.
- **A&S 6**: `digamma`, `polygamma`, `beta`, `gammainc_p`, `gammainc_q`, `betainc`, `pochhammer`, `barnes_g`.
- **A&S 7**: `erfi`, `erfcx`, `dawson`, `fresnel_c`, `fresnel_s`, `faddeeva_w(z)`, `voigt_profile`.
- **A&S 8 / DLMF 14**: `assoc_legendre_p`, `legendre_p_gen`, `spherical_harmonic`.
- **A&S 9–11 / DLMF 10**: `bessel_j`, `bessel_y`, `bessel_i`, `bessel_k`, `hankel_1`, `hankel_2`,
  `sph_bessel_j`, `sph_bessel_y`, `airy_ai`, `airy_bi`, `airy_ai_prime`, `airy_bi_prime`,
  `kelvin_ber`, `kelvin_bei`, `kelvin_ker`, `kelvin_kei`.
- **A&S 12 / DLMF 11**: `struve_h`, `struve_l`.
- **A&S 13 & 15 / DLMF 13 & 15**: `hypergeom_1f1`, `hypergeom_u`, `hypergeom_2f1`.
- **A&S 16–18**: `agm`, Carlson symmetric forms `carlson_rc`, `carlson_rf`, `carlson_rd`,
  `carlson_rj`, complete `elliptic_k`, `elliptic_e`, `elliptic_pi`, incomplete `elliptic_f`,
  `elliptic_e_inc`, `elliptic_pi_inc`, `jacobi_elliptic(u, m)` (`sn`, `cn`, `dn`), and `jacobi_theta`.
- **A&S 19**: `parabolic_cylinder_u`.
- **A&S 22**: `jacobi_poly`, `gegenbauer_poly`, `gen_laguerre_poly`, `chebyshev_v`, `chebyshev_w`.
- **A&S 23**: `dirichlet_eta`, `dirichlet_beta`, `riemann_zeta`, `hurwitz_zeta`, `dilog`, `polylog`, `clausen_2`.
- **A&S 26**: `normal_cdf`, `normal_quantile`, `chi2_cdf`, `student_t_cdf`, `f_dist_cdf`.
- **A&S 27**: `debye`.
- **Norms**: `vector_norm_p` ($1 \le p \le \infty$), `complex_vector_norm_p`,
  `matrix_frobenius_norm`, `matrix_norm_1`, `matrix_norm_inf`.

```cpp
import nimblecas.special;
```

Depends on [`core`](core.md) (`Result<T>` / `MathError`).

## Honesty boundary

Every result in `nimblecas.special` is **numerical** (`double` or `std::complex<double>`).
All poles, domain violations, non-finite inputs, and overflows return an honest `MathError`
(`domain_error`, `overflow`, or `not_implemented`) on the `Result<T>` railway — nothing throws
and nothing returns a silent `NaN`.

## Error model

| Condition | Error |
| :--- | :--- |
| Non-finite input (`NaN` / `±Inf`) | `MathError::domain_error` |
| `lambert_w0(x)` with `x < -1/e`, `lambert_wm1(x)` outside `[-1/e, 0)`, `lambert_w(k != 0, 0)` | `MathError::domain_error` |
| `e1(x <= 0)`, `ei(0)`, `li(x < 0 or x == 1)`, `ci(x <= 0)`, `chi(x <= 0)`, `en(n < 0 or x < 0 or (x == 0 && n <= 1))` | `MathError::domain_error` |
| `digamma` at `0, -1, -2, ...`; `polygamma(n < 0 or x <= 0)` (`n >= 1`); `beta(a <= 0 or b <= 0)` | `MathError::domain_error` |
| `gammainc_p/q(a <= 0 or x < 0)`; `betainc(a <= 0 or b <= 0 or x < 0 or x > 1)`; `pochhammer(x, n < 0)` | `MathError::domain_error` |
| `elliptic_k(m >= 1)`, `elliptic_e(m > 1)`, `jacobi_elliptic(u, m < 0 or m > 1)` | `MathError::domain_error` |
| `riemann_zeta(1.0)`, `dilog(x > 1.0)` | `MathError::domain_error` |
| `vector_norm_p` with `p < 1` or `NaN`; matrix norms with `rows == 0`, `cols == 0`, or size mismatch | `MathError::domain_error` |
| Intermediate or final IEEE-754 `±Inf` (e.g. `ei(800)`) | `MathError::overflow` |

## See also

- [`nimblecas.diff`](diff.md) — symbolic derivatives for the A&S / DLMF special functions.
- [`nimblecas.evalnum`](evalnum.md) — `Expr` tree numerical evaluator.
- [Documentation hub](../Index.md)
