// NimbleCAS numeric eigenvalues of a real matrix: all eigenvalues (real and complex)
// via the shifted QR algorithm reduced to real Schur form (ROADMAP 7.21 numeric path).
// @author Olumuyiwa Oluwasanmi
//
// The engine already answers two exact spectral questions: nimblecas.eigen returns the
// RATIONAL slice of the spectrum of an exact Matrix, and analysis::dominant_eigenvalue
// returns the single dominant eigenvalue magnitude of a symmetric double matrix. Neither
// returns ALL eigenvalues of a general real matrix, including the complex-conjugate pairs
// of a non-symmetric one. This module fills that gap NUMERICALLY.
//
// HONESTY BOUNDARY (Rule 32). Unlike the rest of nimblecas.eigen, the results here are
// NOT exact: they are double-precision approximations accurate to roughly `tol`, obtained
// by an iterative floating-point algorithm. A defective or severely ill-conditioned
// matrix can lose accuracy in the returned eigenvalues; a genuinely non-convergent block
// is reported as an honest error rather than returned as a plausible-but-wrong value.
// Because the core MathError enum has no dedicated "no convergence" variant, a block that
// fails to reach the deflation tolerance within `max_iter` QR sweeps returns
// MathError::not_implemented (the closest honest variant available) — it is the signal
// "this input was not solved", never a silently truncated or fabricated spectrum.
//
// ALGORITHM. Symmetric matrices go to cyclic Jacobi. The rest are reduced to Hessenberg form by
// elimination with pivoting (EISPACK elmhes) and run the Francis double-shift QR iteration of
// nimblecas.qrschur, where a subdiagonal entry is zeroed when |a_{l,l-1}| <= tol*(|a_{l-1,l-1}| + |a_{l,l}|).

export module nimblecas.numeigen;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.qrschur;

export namespace nimblecas {

// Sizes beyond these are refused or cut: the work grows with the cube of the dimension.
inline constexpr std::size_t kMaxNumeigenSize = 1000;
inline constexpr std::size_t kMaxNumeigenIterations = 10'000;

// All eigenvalues of the n x n real matrix given row-major in `a` (length n*n), computed
// numerically by the QR algorithm. Returned as std::complex<double>; real eigenvalues have
// (near-)zero imaginary part. `tol` sets the relative subdiagonal deflation threshold and
// `max_iter` caps the QR sweeps allowed per deflated block. A 0x0 matrix yields an empty
// vector. Fails with domain_error when a.size() != n*n, overflow when the index arithmetic
// for n would wrap, and not_implemented when a block does not converge within max_iter.
// A non-finite entry or a negative or NaN tol is domain_error; a tol below epsilon counts as
// epsilon; more than kMaxNumeigenSize rows are not_implemented and max_iter is cut to
// kMaxNumeigenIterations; an eigenvalue beyond a double is overflow.
[[nodiscard]] auto eigenvalues_qr(std::span<const double> a, std::size_t n,
                                  double tol = 1e-12, std::size_t max_iter = 1000)
    -> Result<std::vector<std::complex<double>>>;

// Convenience: all roots of a polynomial as the eigenvalues of its companion matrix.
// Builds the (real, double) companion matrix of the monic-normalized `p` and calls
// eigenvalues_qr. This is the numeric polynomial root finder (ROADMAP 7.21 numeric path).
// The zero polynomial is a domain_error (undefined root set); a non-zero constant has no
// roots and returns an empty vector.
[[nodiscard]] auto companion_eigenvalues(const RationalPoly& p,
                                         double tol = 1e-12, std::size_t max_iter = 1000)
    -> Result<std::vector<std::complex<double>>>;

}  // namespace nimblecas
