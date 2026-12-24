# `nimblecas.elliptic_functions` — Reference

**Author:** Olumuyiwa Oluwasanmi

Source: `src/elliptic_functions/elliptic_functions.cppm` (interface) and `src/elliptic_functions/elliptic_functions.cpp`

The elliptic functions of a complex argument. These are the Jacobi functions for a complex parameter,
the amplitude, the epsilon and zeta functions (DLMF chapter 22), and the Weierstrass functions for any
lattice (DLMF chapter 23). The parameter m is k^2, as in `nimblecas.special`. Every function returns a
`Result` and reports a `MathError` for an argument outside its stated domain.

| Function | Definition | Domain |
|---|---|---|
| `complex_jacobi_elliptic(u, m)` | sn, cn and dn of `ComplexJacobi` | single valued in m; m = 0 and m = 1 give the circular and hyperbolic functions |
| `complex_jacobi_ratio(which, u, m)` | a quotient of two of sn, cn, dn, given by `JacobiRatio` | a pole is a `domain_error` |
| `jacobi_amplitude(x, m)` | am(x, k), with sn = sin am | m <= 1; continuous and increasing in x |
| `jacobi_epsilon(u, m)` | the integral of dn^2 from 0 to u, which is E(am(u, k), k) | single valued in u and m |
| `jacobi_zeta(u, m)` | Z(u \| k) = epsilon(u) - (E / K) u, with the principal K and E | on the cut m > 1 the values from below; Z = tanh at m = 1 |
| `lattice_invariants(lattice)` | g2 and g3 of the lattice | the lattice is not degenerate |
| `lattice_roots(lattice)` | e1, e2, e3 with e_j = wp(omega_j) | the lattice is not degenerate |
| `lattice_from_invariants(invariants)` | a reduced lattice with these invariants, \|Re tau\| <= 1/2 and \|tau\| >= 1 up to rounding | `domain_error` when g2^3 = 27 g3^2 exactly |
| `complex_weierstrass_p(z, lattice)` | the Weierstrass function wp(z) | `domain_error` at a lattice point |
| `complex_weierstrass_p_prime(z, lattice)` | the derivative of wp | `domain_error` at a lattice point |
| `complex_weierstrass_zeta(z, lattice)` | the Weierstrass zeta function | `domain_error` at a lattice point |
| `complex_weierstrass_sigma(z, lattice)` | the Weierstrass sigma function | the lattice is not degenerate |

The lattice is the set of points 2 a omega1 + 2 b omega3 for integers a and b, with
Im(omega3 / omega1) > 0. `WeierstrassLattice` holds omega1 and omega3. `ComplexInvariants` holds g2 and
g3.

All values come from the theta functions of `nimblecas.theta_functions` with 512 bits. The
arithmetic-geometric mean gives the principal K, and so tau, for a parameter m.
`lattice_from_invariants` solves the cubic 4 t^3 - g2 t - g3 and uses the same mean.

## Lattice roots

| Name | Meaning |
| :--- | :--- |
| `LatticeRoots` | `e1`, `e2` and `e3` (complex): the values of wp at the half periods, e_j = wp(omega_j). Returned by `lattice_roots`. |

## Limits and accuracy

Measured against mpmath 1.3 at 40 digits or more, the worst relative error of the modulus is 1.5e-16.
The points are 60 to 150 for each function, and 15 for `jacobi_epsilon` and `jacobi_zeta`.

For `lattice_from_invariants`, the round trip to the invariants agrees to 3e-15 (measurement conditions not stated).

Each function is not_implemented for an argument above about 1e18 times the period. It is also
not_implemented for a parameter so close to 0, 1 or infinity, or a lattice so thin, that Im tau is
outside 1e-15 .. 1e15.

## Errors

| Error | When |
|---|---|
| `domain_error` | an argument is not finite, a pole is hit exactly, or the lattice is degenerate |
| `overflow` | the modulus is above the range of double |
| `not_implemented` | an argument above about 1e18 times the period, or a parameter or lattice in the ranges above |

## Example

From `tests/elliptic_functions_tests.cpp` (line 32, the sn part of `complex_jacobi_elliptic`, and line 74,
`complex_weierstrass_p`): the tests check sn of `complex_jacobi_elliptic({0.75, 0.5}, {0.5, 0.0})` against
0.751366280076449579 + 0.3346986165236812438 i, and `complex_weierstrass_p({0.75, -0.25}, {{1.0, 0.5}, {-0.25, 1.5}})`
against 1.146063365197106315 + 0.8951599694798620273 i, each to a relative error of 4e-16.

```cpp
using Complex = std::complex<double>;

auto near(TestContext& t, const Result<Complex>& got, Complex want, std::string_view what, double tolerance = 4e-16) -> void {
    const Complex v = got.value_or(Complex{std::nan("")});
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {} + {} i, not {} + {} i", what, v.real(), v.imag(), want.real(), want.imag()));
}
[[maybe_unused]] auto near(TestContext& t, const Result<double>& got, double want, std::string_view what, double tolerance = 4e-16) -> void {
    const double v = got.value_or(std::nan(""));
    t.expect(std::abs(v - want) <= tolerance * std::abs(want), std::format("{}: {}, not {}", what, v, want));
}

near(t, part(complex_jacobi_elliptic({0.75, 0.5}, {0.5, 0.0}), [](const auto& v) { return v.sn; }), {0.751366280076449579, 0.3346986165236812438}, "complex_jacobi_elliptic");
near(t, complex_weierstrass_p({0.75, -0.25}, {{1.0, 0.5}, {-0.25, 1.5}}), {1.146063365197106315, 0.8951599694798620273}, "complex_weierstrass_p");
```

The sn is 0.751366280076449579 + 0.3346986165236812438 i, and wp is 1.146063365197106315 + 0.8951599694798620273 i.
