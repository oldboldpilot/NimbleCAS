// NimbleCAS Green functions of second-order equations with infinite or singular ends, by special functions.
// @author Olumuyiwa Oluwasanmi
//
// Convention: L G(x, s) = delta(x - s) with L = -(p u')' + q u as it is written at each function, so that p G' jumps by -1. For a spectral
// parameter above the lower end of a continuous spectrum the solution is the outgoing one for the time factor exp(-i w t), the limit from
// energies with a small positive imaginary part.
//
// All products are formed in 512-bit arithmetic with error bounds (nimblecas.hypergeometric_functions), so a value has a relative error of
// a few units of 2^-53, also where one factor would be beyond the range of double. Sources: DLMF 9.2, 10.28, 12.2, 14.2 for the determinants of
// Wronski; Duffy, Green's Functions with Applications (2nd ed.), chapters 2 and 6.
//
// Errors: domain_error for arguments outside the stated range or not finite, and at eigenvalues, where there is no Green function;
// overflow for a value beyond double; not_implemented when fewer than 56 bits are certain, as for parameters of many hundreds.

export module nimblecas.singular_green;

import std;
import nimblecas.core;

export namespace nimblecas::green {

// -u'' + x u on the line: pi Ai(x>) (Bi(x<) + i Ai(x<)), outgoing to the left. A particle in a uniform field, with the energy in the origin of x.
[[nodiscard]] auto airy_green(double x, double s) -> Result<std::complex<double>>;
// -u'' + (x^2 / 4 + a) u on the line: Gamma(a + 1/2) / sqrt(2 pi) U(a, x>) U(a, -x<). Eigenvalues: a = -1/2, -3/2, ..
[[nodiscard]] auto oscillator_green(std::complex<double> a, double x, double s) -> Result<std::complex<double>>;
// -((1 - x^2) u')' + m^2 / (1 - x^2) u - nu (nu + 1) u on (-1, 1), bounded, m >= 0:
// Gamma(m - nu) Gamma(m + nu + 1) / 2 P(-x<) P(x>) with Ferrers' function P of the degree nu and the order -m. Eigenvalues: nu = m, m + 1, ..
[[nodiscard]] auto legendre_green(std::complex<double> nu, double m, double x, double s) -> Result<std::complex<double>>;
// The generalized one for nu = m = 0: L G = delta(x - s) - 1/2, with the mean 0.
[[nodiscard]] auto legendre_zero_green(double x, double s) -> Result<double>;

// The radial part of -Delta + sigma in n dimensions for the angular number l:
//   -(1 / r^(n-1)) (r^(n-1) u')' + (l (l + n - 2) / r^2 + sigma) u = delta(r - s) / s^(n-1)   for inner < r < outer.
struct RadialEnd {
    double value = 1.0;  // value u + slope u' = 0
    double slope = 0.0;
};
struct RadialProblem {
    int dimension = 2;           // 1 to 100
    double angular = 0.0;        // l >= 0, whole or not (for a wedge)
    std::complex<double> sigma;  // -k^2 for waves
    double inner = 0.0;          // 0: bounded there
    double outer = std::numeric_limits<double>::infinity();  // infinity: decaying or outgoing
    RadialEnd at_inner;
    RadialEnd at_outer;
};
// For sigma = 0 the outer solution is r^-(l+n-2) / (2 l + n - 2). For l = 0 in one and two dimensions nothing decays: without ends it is -r and
// -log r, and outside of an inner end the bounded one, a constant.
// source_derivative 1 gives the derivative in s, from the side of s that r is not on.
[[nodiscard]] auto radial_green(const RadialProblem& problem, double r, double s, int source_derivative = 0) -> Result<std::complex<double>>;
// What the ends add to the Green function for 0 < r < infinity: smooth at r = s, and without cancellation.
[[nodiscard]] auto radial_reflection(const RadialProblem& problem, double r, double s, int source_derivative = 0) -> Result<std::complex<double>>;
// The same for the angular numbers l, l + 1, .., l + count - 1 at once, by recurrences in double precision: much faster, with a relative error of about 1e-12
// that grows with |k r|. count from 1 to 10000. not_implemented for |k r| > 100000.
[[nodiscard]] auto radial_reflections(const RadialProblem& problem, double r, double s, std::size_t count) -> Result<std::vector<std::complex<double>>>;
// The solutions of the equation without a source that are 1 at one end, and obey the condition at the other, for as many angular numbers. domain_error for an
// end that is 0 or infinite.
[[nodiscard]] auto radial_carriers(const RadialProblem& problem, double r, bool from_outer, std::size_t count) -> Result<std::vector<std::complex<double>>>;

}  // namespace nimblecas::green
