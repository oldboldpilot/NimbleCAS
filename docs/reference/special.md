# `nimblecas.special` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/special/special.cppm` (interface) and the implementation units
`special_real.cpp`, `special_families.cpp`, `special_complex.cpp`, `special_classical.cpp`.

Coverage against the authoritative list, NIST DLMF 1.2.9, is in
[dlmf-coverage.md](dlmf-coverage.md).

Numerical implementations of the Abramowitz & Stegun / NIST DLMF special-function
catalogue and vector/matrix norms (ROADMAP §7.1):

- **DLMF 4.13**: `lambert_w(k, z)` for all integer branches $k \in \mathbb{Z}$ (complex),
  real `lambert_w0(x)` and `lambert_wm1(x)`, and `wright_omega(z)` / `wright_omega(x)`.
- **A&S 5**: `e1`, `ei`, `en`, `li`, `si`, `ci`, `shi`, `chi`.
- **A&S 6**: `digamma`, `polygamma`, `beta`, `log_beta_function`, `gammainc_p`,
  `gammainc_q`, `gammainc_tails`, `betainc`, `betainc_tails`, `betainc_ratio_tails`, `pochhammer`, `barnes_g`.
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
- **DLMF 14 (second kind)**: `legendre_q`, `assoc_legendre_q`.
- **DLMF 10 (more)**: `sph_bessel_i`, `sph_bessel_k`, `sph_hankel_1`, `sph_hankel_2`; integrals
  `bessel_j_integral`, `bessel_y0_integral`, `bessel_i0_integral`, `bessel_k0_integral`,
  `bessel_j0_complement_integral`.
- **DLMF 11–13 (more)**: `anger_j`, `weber_e`, `whittaker_m`, `whittaker_w`,
  `parabolic_cylinder_v`, `parabolic_cylinder_d`.
- **DLMF 16, 22, 25 (more)**: `hypergeom_pfq`, `jacobi_elliptic_ratio` (the nine Glaisher
  ratios), `lerch_phi`, `fermi_dirac`, `bose_einstein`.
- **DLMF 23, 28, 30, 33**: `weierstrass_p`, `weierstrass_p_prime`, `weierstrass_zeta`,
  `weierstrass_sigma`; `mathieu_a`, `mathieu_b`, `mathieu_ce`, `mathieu_se`, `mathieu_mc1`,
  `mathieu_ms1`; `prolate_cv`, `oblate_cv`, `prolate_angular`, `oblate_angular`,
  `prolate_radial1`, `prolate_radial2`, `oblate_radial1`, `oblate_radial2`; `coulomb_wave`.
- **A&S 26–27 (more)**: `gammainc_p_inverse`, `betainc_inverse`, `chi2_quantile`,
  `student_t_quantile`, `f_dist_quantile`; `einstein`, `sievert`, `abramowitz_f`.
- **Complex argument**: `complex_gamma`, `complex_log_gamma`, `complex_digamma`, `complex_zeta`,
  `complex_polylog`, `complex_erf`, `complex_erfc`, `complex_bessel_j`, `complex_bessel_y`,
  `complex_bessel_i`, `complex_bessel_k`,
  `complex_hankel_1`, `complex_hankel_2`, `complex_airy_ai`, `complex_airy_bi`,
  `complex_hypergeom_1f1`, `complex_hypergeom_2f1`, and `complex_acot`, `complex_asec`,
  `complex_acsc`, `complex_acoth`, `complex_asech`, `complex_acsch`.
- **Norms**: `vector_norm_p` ($1 \le p \le \infty$), `complex_vector_norm_p`,
  `matrix_frobenius_norm`, `matrix_norm_1`, `matrix_norm_inf`.

```cpp
import nimblecas.special;
```

Depends on [`core`](core.md) (`Result<T>` / `MathError`) and [`spheroidal_functions`](spheroidal_functions.md) for the spheroidal functions.

## Honesty boundary

Every result in `nimblecas.special` is **numerical** (`double` or `std::complex<double>`).
All poles, domain violations, non-finite inputs, and overflows return an honest `MathError`
(`domain_error`, `overflow`, or `not_implemented`) on the `Result<T>` railway — nothing throws
and nothing returns a silent `NaN`.

`not_implemented` marks an input outside the region where the accuracy has been verified, or one
where the evaluation cancelled too far to certify. It says nothing about whether the function is
defined there. A few regions worth knowing:

- The spheroidal functions use doubles for c <= 20, m <= 10 and n - m <= 20 where they keep their digits, and `nimblecas.spheroidal_functions` with 512 bits for the rest, up to n = 300 and c = 316. Beyond that they return `not_implemented`.
- The complex Bessel functions need `|nu| <= 50` and `|z| <= 1e8`, else `not_implemented`. `complex_zeta` needs `|Im s| <= 200` and `Re s >= -200`, else `not_implemented`.
- Next to a zero of a function the result is accurate relative to the function's local size, not
  to the tiny value itself.

`assoc_legendre_p` omits the Condon–Shortley phase: it is `(-1)^m` times the Ferrers function of
DLMF 14.3.1. `spherical_harmonic` applies its own phase.

The accuracy was measured, not proved: each function was compared with mpmath (or another
independent reference) at random generic, integer, half-integer, near-integer and boundary
parameters. The regression tests keep a fixed subset.

## Structures and families with parameters

| Name | Meaning |
| :--- | :--- |
| `TailPair` | Both tails of a function at once (`lower`, `upper`). The smaller one is computed directly, so it keeps its relative accuracy. |
| `JacobiElliptic` | `sn`, `cn` and `dn` at one point. |
| `CoulombWave` | `f`, `fp`, `g` and `gp`: F_L(eta, rho), G_L(eta, rho) and their derivatives in rho. |
| `WeierstrassInvariants` | `g2` and `g3`, with (wp')^2 = 4 wp^3 - g2 wp - g3. The discriminant g2^3 - 27 g3^2 must not be zero. |
| `SpheroidalIndex` | `m` and `n`, with 0 <= m <= n. |
| `jacobi_elliptic(u, m)` | The `JacobiElliptic` at u with parameter m. |
| `coulomb_wave(ell, eta, rho)` | The `CoulombWave` for an integer `ell` >= 0 and rho > 0. |
| `weierstrass_p(z, inv)`, `weierstrass_p_prime(z, inv)`, `weierstrass_zeta(z, inv)`, `weierstrass_sigma(z, inv)` | The Weierstrass functions for real invariants. A lattice point (a pole of wp, and zeta) is a domain error. |
| `prolate_cv(idx, c)`, `oblate_cv(idx, c)` | The characteristic values of the spheroidal equations. |
| `prolate_angular(idx, c, eta)`, `oblate_angular(idx, c, eta)` | The angular functions S_mn(c, eta), for -1 < eta < 1. |
| `prolate_radial1(idx, c, xi)`, `prolate_radial2(idx, c, xi)` | The radial functions R_mn^(1) and R_mn^(2) for prolate spheroidal coordinates, xi > 1. |
| `oblate_radial1(idx, c, xi)`, `oblate_radial2(idx, c, xi)` | The same for oblate spheroidal coordinates, xi >= 0. |
| `complex_acot(z)`, `complex_asec(z)`, `complex_acsc(z)`, `complex_acoth(z)`, `complex_asech(z)`, `complex_acsch(z)` | The principal branches of the reciprocal inverse functions. z = 0 is a singularity (domain error), except that acot(0) = pi/2. |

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

## Incomplete gamma and beta functions

`gammainc_tails(a, x)` and `betainc_tails(a, b, x, y)` return both tails, with the smaller one computed
directly. `gammainc_p`, `gammainc_q` and `betainc` are parts of them. For a parameter up to about 1e6
the relative error is about 1e-12. For larger ones it grows with the conditioning of the tail in `x`:
near the mean a relative change e of `x` changes the tail by about sqrt(a) e.

`betainc_tails` takes `y = 1 - x` apart, and `betainc_ratio_tails(a, b, r, log_r)` takes
`x = 1 / (1 + r)`. They keep the digits that `x` cannot hold when it is close to 1. This is the
case for the t and F distributions with many degrees of freedom.

`log_gamma_correction(a)` is what Stirling's formula leaves out of log gamma, and
`deviance_term(y, mu, d)` is `y log(y / mu) - d`. A ratio of gamma functions of large arguments
written with them does not cancel. They return NaN outside their domain, not an error.

When both parameters of the beta function are above about 1e13 and `x` is near the mean, the
result is `not_converged`.

## Limits on the degree

The recurrences in a degree or an order stop at 10,000,000 steps: a larger degree is
`not_implemented`. With a parameter below -1, or alpha + beta < -1, `jacobi_poly` runs its recurrence in
double-double arithmetic, and takes the explicit sum where the recurrence divides by 0 or loses all digits. Where the
sum keeps fewer than 13 digits too, the result is `not_implemented`. `spherical_harmonic` is
computed in scaled arithmetic and does not overflow when `assoc_legendre_p` does.

## See also

- [`nimblecas.diff`](diff.md) — symbolic derivatives for the A&S / DLMF special functions.
- [`nimblecas.evalnum`](evalnum.md) — `Expr` tree numerical evaluator.
- [Documentation hub](../Index.md)
