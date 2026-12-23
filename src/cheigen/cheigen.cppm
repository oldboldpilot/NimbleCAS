// NimbleCAS numeric eigenvalues of a COMPLEX matrix — the Hermitian / skew-Hermitian /
// unitary / normal companion to the real-only nimblecas.numeigen (ROADMAP 7.2 spectral).
// @author Olumuyiwa Oluwasanmi
//
// nimblecas.numeigen answers the same question for a REAL matrix. This module extends the
// numeric spectrum to an exact ComplexMatrix (entries in the Gaussian rationals Q + Qi)
// for the Hermitian routes by the classical real embedding: an n x n complex matrix
// M = A + iB maps to the 2n x 2n REAL matrix
//
//         R = [ A  -B ]
//             [ B   A ]
//
// whose spectrum is that of M together with its complex conjugate. The other matrices go to
// the complex Schur decomposition of nimblecas.eigensolve.
//
// HONESTY BOUNDARY (Rule 32). Eigenvalues of a complex matrix have in general no exact
// Gaussian-rational representation, so the results are NUMERIC (std::complex<double>)
// approximations. A repeated eigenvalue without a full set of eigenvectors is found to about
// the square root (or a higher root) of the rounding unit only.
//
// STRUCTURE is decided on the EXACT matrix before any float appears:
//   * Hermitian => the spectrum is REAL. R is then symmetric, numeigen's Jacobi path returns
//     real eigenvalues, each twice, and the doubling is taken out.
//   * skew-Hermitian => the spectrum is purely IMAGINARY: iM is Hermitian, so its real
//     eigenvalues mu give lambda = -i mu with real part exactly 0.
//   * anything else => the diagonal of the Schur form. R is of no use here: the spectrum of R
//     does not say which of lambda and its conjugate belongs to M.

export module nimblecas.cheigen;

import std;
import nimblecas.core;
import nimblecas.ratpoly;    // Rational (real/imag parts of a Complex)
import nimblecas.complex;    // Complex — the entry type
import nimblecas.cmatrix;    // ComplexMatrix — the input matrix and its exact predicates
import nimblecas.numeigen;   // eigenvalues_qr — the real eigensolver reused on the embedding
import nimblecas.eigensolve; // the complex Schur decomposition

export namespace nimblecas {

// All (numeric) eigenvalues of a Hermitian complex matrix, returned REAL and ascending.
// The matrix is verified Hermitian on its EXACT Gaussian-rational entries first: a Hermitian
// matrix has an entirely real spectrum, so the result is std::vector<double> with no
// imaginary component at all. A NON-Hermitian matrix is rejected with domain_error (asking
// for the real Hermitian spectrum of a non-Hermitian matrix is a category error — use
// eigenvalues() instead). A non-square matrix is domain_error; a 0x0 matrix yields an empty
// vector. `tol` / `max_iter` are forwarded to nimblecas.numeigen; non-convergence surfaces
// as not_implemented. Eigenvalues are numeric approximations (see the honesty boundary).
[[nodiscard]] auto hermitian_eigenvalues(const ComplexMatrix& m, double tol = 1e-12,
                                         std::size_t max_iter = 1000)
    -> Result<std::vector<double>>;

// All (numeric) eigenvalues of a complex matrix. Hermitian and skew-Hermitian matrices have
// real parts or imaginary parts that are exactly 0; `tol` and `max_iter` govern those two
// routes (as numeigen::eigenvalues_qr does). Any other matrix goes to the complex Schur
// decomposition. domain_error for a matrix that is not square or a negative or NaN tol;
// not_implemented beyond the size limits; not_converged or overflow from the decomposition.
[[nodiscard]] auto eigenvalues(const ComplexMatrix& m, double tol = 1e-12,
                               std::size_t max_iter = 1000)
    -> Result<std::vector<std::complex<double>>>;

}  // namespace nimblecas

// ===========================================================================
// Implementation.
// ===========================================================================
namespace nimblecas {
namespace {

using cd = std::complex<double>;

// Exact-to-double projection of one Rational (this is where exactness ends). A canonical
// Rational has a non-zero denominator, so the division is well defined.
[[nodiscard]] auto to_double(const Rational& r) -> double {
    return static_cast<double>(r.numerator()) / static_cast<double>(r.denominator());
}

// Project a Complex entry to a std::complex<double>.
[[nodiscard]] auto to_cd(const Complex& z) -> cd {
    return cd{to_double(z.real()), to_double(z.imag())};
}

// Build the 2n x 2n real embedding R = [[A, -B], [B, A]] (row-major) from M = A + iB, with
// A = Re(M), B = Im(M). Guards the 2n and (2n)^2 index arithmetic against size_t wrap.
[[nodiscard]] auto real_embedding(const ComplexMatrix& m)
    -> Result<std::vector<double>> {
    const std::size_t n = m.rows();
    const std::size_t smax = std::numeric_limits<std::size_t>::max();
    if (n > smax / 2) {
        return make_error<std::vector<double>>(MathError::overflow);
    }
    const std::size_t sz = 2 * n;
    if (sz != 0 && sz > smax / sz) {
        return make_error<std::vector<double>>(MathError::overflow);
    }
    std::vector<double> r(sz * sz, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            const cd e = to_cd(m.at(i, j));
            const double a = e.real();
            const double b = e.imag();
            r[i * sz + j] = a;                     // top-left     A
            r[i * sz + (j + n)] = -b;              // top-right   -B
            r[(i + n) * sz + j] = b;               // bottom-left  B
            r[(i + n) * sz + (j + n)] = a;         // bottom-right A
        }
    }
    return r;
}

}  // namespace

auto hermitian_eigenvalues(const ComplexMatrix& m, double tol, std::size_t max_iter)
    -> Result<std::vector<double>> {
    if (!m.is_square()) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    const std::size_t n = m.rows();
    if (n == 0) {
        return std::vector<double>{};
    }
    // Honesty: only claim a real spectrum after proving the matrix Hermitian on exact entries.
    auto herm = m.is_hermitian();
    if (!herm) {
        return make_error<std::vector<double>>(herm.error());
    }
    if (!*herm) {
        return make_error<std::vector<double>>(MathError::domain_error);
    }
    // R is symmetric for a Hermitian M => numeigen's Jacobi path => real, exact-0 imaginary.
    auto r = real_embedding(m);
    if (!r) {
        return make_error<std::vector<double>>(r.error());
    }
    auto evs = eigenvalues_qr(*r, 2 * n, tol, max_iter);
    if (!evs) {
        return make_error<std::vector<double>>(evs.error());
    }
    // The 2n eigenvalues are the n real eigenvalues of M, each doubled. Sort and collapse
    // adjacent pairs (averaging the two floating-point estimates of each true eigenvalue).
    std::vector<double> reals;
    reals.reserve(2 * n);
    for (const cd& z : *evs) {
        reals.push_back(z.real());
    }
    std::ranges::sort(reals);
    std::vector<double> out;
    out.reserve(n);
    for (std::size_t k = 0; k + 1 < reals.size(); k += 2) {
        out.push_back(0.5 * (reals[k] + reals[k + 1]));
    }
    return out;
}

auto eigenvalues(const ComplexMatrix& m, double tol, std::size_t max_iter)
    -> Result<std::vector<cd>> {
    if (!m.is_square()) {
        return make_error<std::vector<cd>>(MathError::domain_error);
    }
    const std::size_t n = m.rows();
    if (n == 0) {
        return std::vector<cd>{};
    }

    // Hermitian => real spectrum: reuse the real path and lift to complex with exact-0 imag.
    auto herm = m.is_hermitian();
    if (!herm) {
        return make_error<std::vector<cd>>(herm.error());
    }
    if (*herm) {
        auto reals = hermitian_eigenvalues(m, tol, max_iter);
        if (!reals) {
            return make_error<std::vector<cd>>(reals.error());
        }
        std::vector<cd> out;
        out.reserve(reals->size());
        for (double e : *reals) {
            out.emplace_back(e, 0.0);
        }
        return out;
    }

    // skew-Hermitian => purely imaginary spectrum, recovered EXACTLY (no ambiguous embedding).
    // If M is skew-Hermitian then iM is Hermitian: (iM)† = -i M† = -i(-M) = iM. So the
    // Hermitian path gives the real eigenvalues μₖ of iM, and M's eigenvalues are λₖ = -iμₖ
    // (real part exactly 0). This sidesteps the conjugate-closed ambiguity of the general path
    // — e.g. diag(i,−i) maps to the Hermitian diag(1,−1), μ = {1,−1}, λ = {−i, i}.
    auto skew = m.is_skew_hermitian();
    if (!skew) {
        return make_error<std::vector<cd>>(skew.error());
    }
    if (*skew) {
        auto im = m.scale(Complex::i());  // iM, which is Hermitian
        if (!im) {
            return make_error<std::vector<cd>>(im.error());
        }
        auto mu = hermitian_eigenvalues(*im, tol, max_iter);
        if (!mu) {
            return make_error<std::vector<cd>>(mu.error());
        }
        std::vector<cd> out;
        out.reserve(mu->size());
        for (const double e : *mu) {
            out.emplace_back(0.0, -e);  // λ = -i·μ : purely imaginary, real part exactly 0
        }
        return out;
    }

    // General path: embed, solve the 2n x 2n real problem, recover M's own n eigenvalues.
    // Recovery returns an honest not_implemented when the spectrum is conjugate-closed and
    // therefore genuinely unrecoverable from the real embedding (see recover_general).
    if (!(tol >= 0.0)) {
        return make_error<std::vector<cd>>(MathError::domain_error);
    }
    if (n > kMaxDenseSize) {
        return make_error<std::vector<cd>>(MathError::not_implemented);
    }
    DenseMatrix dense(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            dense(i, j) = to_cd(m.at(i, j));
        }
    }
    const auto schur = schur_decomposition(dense);
    if (!schur) {
        return make_error<std::vector<cd>>(schur.error());
    }
    std::vector<cd> out;
    out.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        out.push_back(schur->t(i, i));
    }
    return out;
}

}  // namespace nimblecas
