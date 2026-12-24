# `nimblecas.elliptic_integrals` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/elliptic_integrals/elliptic_integrals.cppm`

The elliptic integrals of DLMF chapter 19 that `nimblecas.special` does not have: complex arguments,
Carlson's R_G and R_{-a}, the Legendre integral D, and the three integrals of Bulirsch. The real
integrals K, E, Pi, F, R_C, R_F, R_D and R_J are in [nimblecas.special](special.md). The parameter m
is k^2, as in `nimblecas.special`. Every function returns a `Result` and reports a `MathError` for an
argument outside its stated domain.

| Function | Definition | Domain |
|---|---|---|
| `complex_carlson_rf(x, y, z)` | R_F, DLMF 19.16 | complex; cut along (-inf, 0); at most one of x, y, z is 0 |
| `complex_carlson_rc(x, y)` | R_C, DLMF 19.16 | y != 0; for real y < 0 and x >= 0, the Cauchy principal value (19.2.20) |
| `complex_carlson_rd(x, y, z)` | R_D, DLMF 19.16 | z != 0 |
| `complex_carlson_rj(x, y, z, p)` | R_J, DLMF 19.16 | p != 0; for real p < 0 the Cauchy principal value (19.20.14) |
| `complex_carlson_rg(x, y, z)` | R_G, DLMF 19.16 | any number of zeros; cut as for R_F |
| `carlson_rg(x, y, z)` | R_G, real | x, y, z >= 0 |
| `carlson_r(a, b, z)` | R_{-a}(b; z) of 19.16.9 | b and z are lists of equal, nonzero length; z_j > 0; 0 < a < sum of b; a b_j may be negative |
| `elliptic_d(m)` | D(m) = (K(m) - E(m)) / m | m < 1 |
| `elliptic_d_inc(phi, m)` | D(phi \| m) = (F - E) / m | any phi when m < 1; otherwise \|phi\| < pi/2 and m sin^2 phi < 1 |
| `complex_elliptic_k(m)` | K(m), DLMF 19.2 | m != 1; cut m in [1, inf), value taken from below the cut |
| `complex_elliptic_e(m)` | E(m), DLMF 19.2 | cut m in [1, inf), value taken from below the cut |
| `complex_elliptic_pi(n, m)` | Pi(n \| m), DLMF 19.2 | n != 1 and m != 1; for real n > 1 the Cauchy principal value |
| `complex_elliptic_d(m)` | D(m) = (K(m) - E(m)) / m | m != 1; cut m in [1, inf), value taken from below the cut |
| `complex_elliptic_f(phi, m)` | F(phi \| m) | integral along the segment from 0 to phi when \|Re phi\| <= pi/2; elsewhere F(phi + k pi) = F(phi) + 2kK; not_implemented when 1 - m sin^2 phi <= 0, \|phi\| > 1e6 or \|Im phi\| > 300 |
| `complex_elliptic_e_inc(phi, m)` | E(phi \| m) | as for `complex_elliptic_f`, with E in place of F |
| `complex_elliptic_d_inc(phi, m)` | D(phi \| m) = (F - E) / m | as for `complex_elliptic_f`, with D in place of F |
| `complex_elliptic_pi_inc(phi, n, m)` | Pi(phi, n \| m), DLMF 19.25.14 with the principal R_J | as for `complex_elliptic_f`; the poles n sin^2 phi = 1 are a domain_error and begin cuts where n sin^2 phi > 1. There real arguments give the Cauchy principal value, and others are not_implemented |
| `bulirsch_cel(kc, p, a, b)` | integral over 0 .. pi/2 of (a cos^2 + b sin^2) / ((cos^2 + p sin^2) sqrt(cos^2 + kc^2 sin^2)) | kc != 0, p != 0; Cauchy principal value for p < 0 |
| `bulirsch_el1(x, kc)` | integral from 0 to arctan x of 1 / sqrt(cos^2 + kc^2 sin^2) | kc != 0 |
| `bulirsch_el2(x, kc, a, b)` | integral from 0 to arctan x of (a + b tan^2) / sqrt((1 + tan^2)(1 + kc^2 tan^2)) | kc != 0 |
| `bulirsch_el3(x, kc, p)` | integral from 0 to arctan x of 1 / ((cos^2 + p sin^2) sqrt(cos^2 + kc^2 sin^2)) | kc != 0; domain_error at 1 + p x^2 = 0; Cauchy principal value when 1 + p x^2 < 0 |
| `JacobiInverse` | `enum class JacobiInverse { sn, cn, dn, ns, nc, nd, sc, sd, cd, cs, ds, dc }` | the function pq to invert |
| `inverse_jacobi(which, x, m)` | the u with pq(u, k) = x, m = k^2, DLMF 22.15 | real x and m for which u is real. For 0 <= m <= 1 the range is [0, 2K] for cn, cd, nc, dc and cs, [0, K] for dn and nd, and [-K, K] for the others |
| `complex_inverse_jacobi(which, x, m)` | the continuation by DLMF 19.25.32 to 19.25.34 | the principal R_F for Re x >= 0; for Re x < 0 the symmetry of pq gives -u, 2K - u, or u + 2iK' for dn and nd. not_implemented where an argument of R_F is on its cut |

Complex arguments lie in the plane cut along (-inf, 0) for the symmetric integrals. The cuts of K, E, D and
Pi are m in [1, inf), and their values there are those from below (Im m approaching 0 from below).

## Limits and accuracy

The integrals are computed by Carlson's duplication and then rounded. Where the duplication is not proved for R_J, that
is for arguments with a negative real part, R_J is integrated from its definition by Gauss rules, which takes about a
millisecond.

The first computation gives 100 right bits. Pi, E, R_G, principal values and the integrals of Bulirsch are sums whose parts
can cancel. The bits that cancel are counted, and when fewer than 60 are left the integral is computed again with 460 right
bits. Only when more than 400 bits cancel is the result `not_implemented`: `bulirsch_cel` for |p| above about 1e240. Of
10000 random arguments with parts between -2 and 2, none needed the second computation, for each of Pi, the incomplete Pi,
E, R_G and `bulirsch_cel`. With sizes between 1e-20 and 1e20, `bulirsch_cel` needed it for 4 %, the incomplete Pi for 1 %
and the others never.

So each part of a result has a relative error of a few units of 2^-53. Measured against mpmath at 70 random
points per function, the worst relative error is 1.3e-16 over all functions except `carlson_r`, whose
worst is 1.8e-15. Its documented bound is 1e-13.

`carlson_r` is not_implemented when a, or a' = sum(b) - a, is below 0.01, when the |b_j| add up to more
than 200, or when a z_j is outside 1e-100 .. 1e100.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite, is outside the stated domain, or is a singular point (z = 0 for R_D, m = 1 for K, D and Pi, n = 1 for Pi), or there is no finite inverse in `inverse_jacobi` |
| `overflow` | the value is above the range of double |
| `not_implemented` | an argument where the algorithm is not proved to give the principal value, more than 400 bits cancel, as for `bulirsch_cel` with |p| above about 1e240, or a range of `carlson_r` listed above |

## Example

From `tests/elliptic_integrals_tests.cpp` (function `legendre_complex`): the test checks `complex_elliptic_k(4.0)`
against 0.8428751774062980214 - 1.078257823749821618 i to a relative error of 4e-16 of the modulus. The argument
4.0 lies on the cut, so this is the value from below it.

```cpp
using Complex = std::complex<double>;

auto near(TestContext& t, const Result<Complex>& got, Complex want, std::string_view what) -> void {
    const Complex v = got.value_or(Complex{std::nan("")});
    t.expect(std::abs(v - want) <= 4e-16 * std::abs(want), std::format("{}: {} + {} i, not {} + {} i", what, v.real(), v.imag(), want.real(), want.imag()));
}
auto near(TestContext& t, const Result<double>& got, double want, std::string_view what) -> void {
    const double v = got.value_or(std::nan(""));
    t.expect(std::abs(v - want) <= (what == "carlson_r" ? 1e-13 : 4e-16) * std::abs(want), std::format("{}: {}, not {}", what, v, want));
}

near(t, complex_elliptic_k(4.0), {0.8428751774062980214, -1.078257823749821618}, "complex_elliptic_k");
```

The value is 0.8428751774062980214 - 1.078257823749821618 i.

## Tests

`tests/elliptic_integrals_tests.cpp` has eight suites: symmetric integrals, R_G and R_{-a}, D, complex
Legendre integrals, inverse functions of Jacobi, Bulirsch, cancellation, and refusals. The reference values are the tables of Carlson (1995) for
the symmetric integrals, and mpmath 1.3 at 40 digits for the elliptic functions, for R_{-a}, for D, and
for the integrals of Bulirsch (quadrature of the definitions, around the pole for a principal value).
A value is accepted when its relative difference from the reference is at most 4e-16, or 1e-13 for
`carlson_r`. The refusals suite checks each domain_error and not_implemented case in the table above.

`tests/fuzz/elliptic_integrals_fuzz.cpp` runs its laws with 150 cases each, and passes random arguments to
each public function. The laws are: the symmetry, reflection and homogeneity of the symmetric integrals,
with 19.21.9, 19.21.10 and R_C(x, y) = R_F(x, y, y); the real integrals against adaptive quadrature of
their definitions, and against `nimblecas.special`; the principal values by 19.21.12; Legendre's
relation and 19.7.9; Pi beside its cut and beside its pole, down to a distance of 1e-200; the incomplete integrals against quadrature along a segment; and the integrals of
Bulirsch against quadrature.
