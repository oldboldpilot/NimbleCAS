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

[[nodiscard]] auto to_dense(const ComplexMatrix& m) -> Result<DenseMatrix> {
    const std::size_t n = m.rows();
    if (n > kMaxDenseSize) {
        return make_error<DenseMatrix>(MathError::not_implemented);
    }
    DenseMatrix dense(n, n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
            dense(i, j) = to_cd(m.at(i, j));
        }
    }
    return dense;
}

}  // namespace

auto hermitian_eigenvalues(const ComplexMatrix& m, double tol, std::size_t /*max_iter*/)
    -> Result<std::vector<double>> {
    if (!m.is_square() || !(tol >= 0.0)) {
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
    return to_dense(m).and_then(jacobi_eigen).transform([](const EigenSpectrum& found) {
        std::vector<double> out;
        std::ranges::transform(found.pairs, std::back_inserter(out), [](const EigenPair& p) { return p.value.real(); });
        return out;
    });
}

auto eigenvalues(const ComplexMatrix& m, double tol, std::size_t max_iter)
    -> Result<std::vector<cd>> {
    if (!m.is_square() || !(tol >= 0.0)) {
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

    return to_dense(m).and_then(schur_decomposition).transform([n](const auto& schur) {
        std::vector<cd> out;
        out.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
            out.push_back(schur.t(i, i));
        }
        return out;
    });
}

}  // namespace nimblecas
