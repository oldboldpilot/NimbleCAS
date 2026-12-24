// NimbleCAS: finite Blaschke products as maps of the unit disc: their value, degree, derivative, critical points and composition, and the
// interpolation of Nevanlinna and Pick.
// @author Olumuyiwa Oluwasanmi
//
// A finite Blaschke product B(z) = r product over k of (z - a_k) / (1 - conj(a_k) z), with |a_k| < 1 and |r| = 1, maps the unit disc to
// itself and the unit circle to itself; its degree is the number of factors (Garcia, Mashreghi and Ross, Finite Blaschke Products and Their
// Connections). In double precision. A zero a_k with |a_k| >= 1, a rotation that is not of modulus 1, an argument that is not finite, or a
// pole 1 / conj(a_k), is domain_error.

export module nimblecas.blaschke_maps;

import std;
import nimblecas.core;

export namespace nimblecas {

struct FiniteBlaschke {
    std::vector<std::complex<double>> zeros;        // all inside the unit disc, with multiplicity
    std::complex<double> rotation{1.0, 0.0};        // of modulus 1
};
// domain_error for a zero on or outside the circle, or a rotation that is not of modulus 1 (to 1e-12).
[[nodiscard]] auto blaschke(std::vector<std::complex<double>> zeros, std::complex<double> rotation = {1.0, 0.0}) -> Result<FiniteBlaschke>;

[[nodiscard]] auto blaschke_degree(const FiniteBlaschke& b) -> std::size_t;
// B(z); domain_error at a pole and for a z that is not finite.
[[nodiscard]] auto blaschke_value(const FiniteBlaschke& b, std::complex<double> z) -> Result<std::complex<double>>;
// B'(z).
[[nodiscard]] auto blaschke_derivative(const FiniteBlaschke& b, std::complex<double> z) -> Result<std::complex<double>>;
// The n - 1 critical points inside the disc, where B'(z) = 0 (B of degree n). Ascending by modulus. An empty list for degree 0 or 1.
[[nodiscard]] auto blaschke_critical_points(const FiniteBlaschke& b) -> Result<std::vector<std::complex<double>>>;
// (outer of inner)(z) = B_outer(B_inner(z)); a Blaschke product of degree deg(outer) deg(inner).
[[nodiscard]] auto blaschke_compose(const FiniteBlaschke& outer, const FiniteBlaschke& inner, std::complex<double> z) -> Result<std::complex<double>>;

// The Pick matrix of interpolation data: entry (i, j) is (1 - conj(w_i) w_j) / (1 - conj(z_i) z_j), for points z_i and values w_i in the
// open disc. domain_error for a point or value on or outside the circle, for two equal points, or a different number of points and values.
[[nodiscard]] auto pick_matrix(std::span<const std::complex<double>> points, std::span<const std::complex<double>> values)
    -> Result<std::vector<std::vector<std::complex<double>>>>;

struct NevanlinnaPick {
    bool solvable = false;   // a Schur function (|f| <= 1 on the disc) interpolates: the Pick matrix is positive semidefinite
    bool unique = false;     // exactly one does, a finite Blaschke product: the Pick matrix is singular
    std::size_t degree = 0;  // its degree when unique: the rank of the Pick matrix
};
// Pick's theorem: whether the points can be sent to the values by a function of the disc into itself, and when the solution is unique.
// Decided within rounding. nimblecas.schur_interpolation decides it exactly for rational data, and has the functions themselves.
[[nodiscard]] auto nevanlinna_pick(std::span<const std::complex<double>> points, std::span<const std::complex<double>> values) -> Result<NevanlinnaPick>;

}  // namespace nimblecas
