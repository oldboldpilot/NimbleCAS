// NimbleCAS numeric eigenvalues of an exact COMPLEX matrix, with entries in the Gaussian
// rationals Q + Qi (ROADMAP 7.2 spectral). For a real matrix see nimblecas.numeigen.
// @author Olumuyiwa Oluwasanmi
//
// The numbers come from the dense routines of nimblecas.eigensolve: Jacobi's method for a
// Hermitian matrix, the complex Schur decomposition for the others. This module adds what the
// exact entries allow it to prove about the spectrum.
//
// HONESTY BOUNDARY (Rule 32). Eigenvalues of a complex matrix have in general no exact
// Gaussian-rational representation, so the results are NUMERIC (std::complex<double>)
// approximations. A repeated eigenvalue without a full set of eigenvectors is found to about
// the square root (or a higher root) of the rounding unit only.
//
// STRUCTURE is decided on the EXACT matrix before any float appears:
//   * Hermitian => the spectrum is REAL.
//   * skew-Hermitian => the spectrum is purely IMAGINARY: iM is Hermitian, so its real
//     eigenvalues mu give lambda = -i mu with real part exactly 0.
//   * anything else => the diagonal of the Schur form.

export module nimblecas.cheigen;

import std;
import nimblecas.core;
import nimblecas.ratpoly;    // Rational (real/imag parts of a Complex)
import nimblecas.complex;    // Complex — the entry type
import nimblecas.cmatrix;    // ComplexMatrix — the input matrix and its exact predicates
import nimblecas.eigensolve; // the dense eigenvalue routines

export namespace nimblecas {

// All (numeric) eigenvalues of a Hermitian complex matrix, returned REAL and ascending.
// The matrix is verified Hermitian on its EXACT Gaussian-rational entries first: a Hermitian
// matrix has an entirely real spectrum, so the result is std::vector<double> with no
// imaginary component at all. A NON-Hermitian matrix is rejected with domain_error (asking
// for the real Hermitian spectrum of a non-Hermitian matrix is a category error — use
// eigenvalues() instead). A non-square matrix is domain_error; a 0x0 matrix yields an empty
// vector. The values come from jacobi_eigen of nimblecas.eigensolve and are exact to a few units in
// the last place of the largest one. `tol` and `max_iter` have no effect any more; a negative or NaN
// tol is still domain_error. not_implemented above kMaxDenseSize rows.
[[nodiscard]] auto hermitian_eigenvalues(const ComplexMatrix& m, double tol = 1e-12,
                                         std::size_t max_iter = 1000)
    -> Result<std::vector<double>>;

// All (numeric) eigenvalues of a complex matrix. Hermitian and skew-Hermitian matrices have
// imaginary parts or real parts that are exactly 0. Any other matrix goes to the complex Schur
// decomposition. domain_error for a matrix that is not square or a negative or NaN tol, which has no
// other effect, like max_iter; not_implemented above kMaxDenseSize rows; not_converged or overflow
// from the decomposition.
[[nodiscard]] auto eigenvalues(const ComplexMatrix& m, double tol = 1e-12,
                               std::size_t max_iter = 1000)
    -> Result<std::vector<std::complex<double>>>;

}  // namespace nimblecas
