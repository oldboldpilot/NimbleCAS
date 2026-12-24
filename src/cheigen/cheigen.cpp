// Implementation of nimblecas.cheigen.
// @author Olumuyiwa Oluwasanmi

module nimblecas.cheigen;

import std;
import nimblecas.core;
import nimblecas.ratpoly.rational;
import nimblecas.complex;
import nimblecas.cmatrix;
import nimblecas.eigensolve;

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
