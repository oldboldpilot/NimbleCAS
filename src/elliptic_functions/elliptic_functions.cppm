// Elliptic functions of a complex argument: those of Jacobi for a complex parameter, the amplitude,
// epsilon and zeta functions (DLMF chapter 22), and those of Weierstrass for any lattice (chapter 23).
// @author Olumuyiwa Oluwasanmi
//
// m is the parameter k^2. All values come from theta functions with 512 bits; the relative error of
// each modulus is a few units of 2^-53, near zeros and poles too, for the arguments as given.
// At a zero that is hit exactly, such as a half period for wp', the value is 0.
//
// domain_error: an argument that is not finite, a pole that is hit exactly, or a degenerate lattice.
// overflow: the modulus is above the range of double. not_implemented: an argument above about 1e18
// times the period, or a parameter so close to 0, 1 or infinity, or a lattice so thin, that
// Im tau is outside 1e-15 .. 1e15.

export module nimblecas.elliptic_functions;

import std;
import nimblecas.core;
import nimblecas.special;

export namespace nimblecas {

// --- Jacobi --------------------------------------------------------------------

struct ComplexJacobi {
    std::complex<double> sn;
    std::complex<double> cn;
    std::complex<double> dn;
};
// Single valued in m. m = 0 and m = 1 give the circular and the hyperbolic functions.
[[nodiscard]] auto complex_jacobi_elliptic(std::complex<double> u, std::complex<double> m) -> Result<ComplexJacobi>;
[[nodiscard]] auto complex_jacobi_ratio(JacobiRatio which, std::complex<double> u, std::complex<double> m)
    -> Result<std::complex<double>>;

// am(x, k) for m <= 1: continuous and increasing in x, with sn = sin am.
[[nodiscard]] auto jacobi_amplitude(double x, double m) -> Result<double>;
// The integral of dn^2 from 0 to u, which is E(am(u, k), k). Single valued in u and m.
[[nodiscard]] auto jacobi_epsilon(std::complex<double> u, std::complex<double> m) -> Result<std::complex<double>>;
// Z(u | k) = epsilon(u) - (E / K) u, with the principal K and E: on the cut m > 1 the values from
// below, and Z = tanh at m = 1.
[[nodiscard]] auto jacobi_zeta(std::complex<double> u, std::complex<double> m) -> Result<std::complex<double>>;

// --- Weierstrass -----------------------------------------------------------------

// The lattice of the points 2 a omega1 + 2 b omega3 for integers a and b, Im(omega3 / omega1) > 0.
struct WeierstrassLattice {
    std::complex<double> omega1;
    std::complex<double> omega3;
};
struct ComplexInvariants {
    std::complex<double> g2;
    std::complex<double> g3;
};
// e_j = wp(omega_j), with omega_1 + omega_2 + omega_3 = 0.
struct LatticeRoots {
    std::complex<double> e1;
    std::complex<double> e2;
    std::complex<double> e3;
};
[[nodiscard]] auto lattice_invariants(const WeierstrassLattice& lattice) -> Result<ComplexInvariants>;
[[nodiscard]] auto lattice_roots(const WeierstrassLattice& lattice) -> Result<LatticeRoots>;
// A lattice with these invariants, reduced: tau = omega3 / omega1 has |Re tau| <= 1/2, |tau| >= 1 up to
// rounding. domain_error when g2^3 = 27 g3^2 exactly.
[[nodiscard]] auto lattice_from_invariants(const ComplexInvariants& invariants) -> Result<WeierstrassLattice>;

[[nodiscard]] auto complex_weierstrass_p(std::complex<double> z, const WeierstrassLattice& lattice) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_weierstrass_p_prime(std::complex<double> z, const WeierstrassLattice& lattice) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_weierstrass_zeta(std::complex<double> z, const WeierstrassLattice& lattice) -> Result<std::complex<double>>;
[[nodiscard]] auto complex_weierstrass_sigma(std::complex<double> z, const WeierstrassLattice& lattice) -> Result<std::complex<double>>;

}  // namespace nimblecas
