// NimbleCAS matrix Lie algebras & Lie transforms over the rationals (ROADMAP 7.x).
// @author Olumuyiwa Oluwasanmi
//
// A matrix Lie algebra is a vector space of square matrices over Q closed under the Lie
// bracket [A,B] = AB - BA. This module supplies the exact-over-Q toolkit for such algebras:
// the bracket itself, the structure constants c^k_ij of a chosen basis, the adjoint
// representation ad_X and the Killing form K(X,Y) = trace(ad_X ad_Y), the exponential map
// (delegated to nimblecas.matexp), and truncated Lie series / adjoint-action transforms.
//
// Everything rides the Result railway (Rule 32): dimension violations and a basis that is
// not closed under the bracket surface as MathError::domain_error, and any Rational int64
// overflow is propagated (never silently wrapped).
//
// -----------------------------------------------------------------------------
// HONESTY BOUNDARY — what is exact and what is a truncation.
// -----------------------------------------------------------------------------
//   * EXACT over Q (no approximation whatsoever):
//       - lie_bracket(A,B) = AB - BA. Bilinearity, antisymmetry [A,B] = -[B,A], and the
//         Jacobi identity [A,[B,C]] + [B,[C,A]] + [C,[A,B]] = 0 hold identically.
//       - structure_constants(basis): the unique c^k_ij with [X_i,X_j] = Sum_k c^k_ij X_k,
//         found by an exact rational linear solve (each bracket expanded in the basis). If a
//         bracket leaves the span, the algebra is not closed and this returns domain_error.
//       - adjoint_matrix(X, basis): ad_X as an exact n x n rational matrix in the basis
//         (column j is the basis-expansion of [X, X_j]).
//       - killing_form(X,Y,basis) = trace(ad_X ad_Y): an exact Rational.
//       - lie_series / adjoint_action_series: the TRUNCATED sum Sum_{k=0}^{order} (t^k/k!)
//         ad_L^k(f), computed with exact iterated brackets. Every term it keeps is exact;
//         it is the whole (infinite) transform ONLY in the limit order -> infinity, or, for
//         a nilpotent ad_L, once `order` reaches the nilpotency index of ad_L (the omitted
//         tail is then identically zero). Otherwise it is an exact PARTIAL sum, honestly
//         truncated — never a claim of the full Ad_{exp(L)}.
//   * INHERITED contract (exact-iff-nilpotent, else approximate):
//       - exponential_map(A, terms) merely forwards to nimblecas.matexp's matrix_exp_taylor:
//         the true e^A is generally transcendental and NOT representable over Q. The returned
//         truncated Taylor polynomial equals e^A EXACTLY iff A is nilpotent and `terms` is at
//         least A's nilpotency index; for any other A it is an exact rational approximation.
//         See the nimblecas.matexp header for the full statement.

module;
#include <cassert>  // assert macro (unavailable via `import std`); active when !NDEBUG

export module nimblecas.lie;

import std;
import nimblecas.core;
import nimblecas.ratpoly;   // Rational
import nimblecas.matrix;    // Matrix (exact dense linear algebra over Q)
import nimblecas.matexp;    // matrix_exp_taylor — the exponential map (honest contract)

export namespace nimblecas {

// Limits, past which the answer is not_implemented: the number of basis elements, and the
// number of terms of a Lie series whose brackets have not yet vanished.
inline constexpr std::size_t kMaxLieBasis = 64;
inline constexpr std::int64_t kMaxLieTerms = 64;

// ---------------------------------------------------------------------------
// The Lie bracket [A,B] = A*B - B*A.
// ---------------------------------------------------------------------------
// A and B must be square and of the same order, else domain_error. The result is exact
// over Q; only an entry of the result that does not fit 64 bits is overflow. This is also the adjoint action ad_A(B):
// ad_A(B) = [A,B].
[[nodiscard]] auto lie_bracket(const Matrix& a, const Matrix& b) -> Result<Matrix>;

// ---------------------------------------------------------------------------
// StructureConstants — the tensor c^k_ij with [X_i,X_j] = Sum_k c^k_ij X_k.
// ---------------------------------------------------------------------------
// dimension() is the number of basis elements n; the constants are indexed i,j,k in [0,n).
// Antisymmetry c^k_ij = -c^k_ji holds by construction of the bracket.
class StructureConstants {
public:
    StructureConstants() = default;
    StructureConstants(std::size_t dim, std::vector<Rational> data)
        : dim_(dim), data_(std::move(data)) {}

    [[nodiscard]] auto dimension() const noexcept -> std::size_t { return dim_; }

    // c^k_ij : the coefficient of X_k in the expansion of [X_i, X_j]. Indices asserted
    // in-range (callers hold i,j,k below dimension()).
    [[nodiscard]] auto at(std::size_t i, std::size_t j, std::size_t k) const -> const Rational& {
        assert(i < dim_ && j < dim_ && k < dim_ && "StructureConstants::at out of range");
        return data_[(i * dim_ + j) * dim_ + k];
    }

private:
    std::size_t dim_{0};
    std::vector<Rational> data_;  // flat n^3, index ((i*n)+j)*n + k
};

// Compute the structure constants of a basis {X_0..X_{n-1}} of square matrices over Q.
// The basis must be linearly independent (else the linear solve is singular -> domain_error)
// and CLOSED under the bracket: if some [X_i,X_j] is not in the span of the basis, the
// algebra is not closed and this returns domain_error. Overflow is propagated.
[[nodiscard]] auto structure_constants(const std::vector<Matrix>& basis)
    -> Result<StructureConstants>;

// ---------------------------------------------------------------------------
// Adjoint representation and Killing form.
// ---------------------------------------------------------------------------
// ad_X as an exact n x n rational matrix in the given basis: entry (k,j) is the coefficient
// of X_k in [X, X_j], so (ad_X)(coeffs of Z) = coeffs of [X,Z]. Requires the basis to be
// linearly independent and closed under bracketing with X (else domain_error). X must share
// the basis matrices' order. Overflow is propagated.
[[nodiscard]] auto adjoint_matrix(const Matrix& x, const std::vector<Matrix>& basis)
    -> Result<Matrix>;

// The Killing form K(X,Y) = trace(ad_X ad_Y), an exact Rational computed from the adjoint
// matrices in the basis. Propagates the same domain_error / overflow conditions as
// adjoint_matrix.
[[nodiscard]] auto killing_form(const Matrix& x, const Matrix& y,
                                const std::vector<Matrix>& basis) -> Result<Rational>;

// ---------------------------------------------------------------------------
// Exponential map (delegated to nimblecas.matexp — inherits its honesty contract).
// ---------------------------------------------------------------------------
// exp(A) as the truncated Taylor polynomial Sum_{k=0}^{terms-1} A^k/k!. EXACT e^A iff A is
// nilpotent and terms >= A's nilpotency index; otherwise an exact rational APPROXIMATION of
// the (generally transcendental) e^A. Requires A square and terms >= 1, else domain_error.
[[nodiscard]] auto exponential_map(const Matrix& a, std::int64_t terms) -> Result<Matrix>;

// ---------------------------------------------------------------------------
// Lie series / Lie transform.
// ---------------------------------------------------------------------------
// The truncated Lie series exp(t ad_L) f = Sum_{k=0}^{order} (t^k/k!) ad_L^k(f), where
// ad_L^k(f) is the k-fold nested bracket [L,[L,...[L,f]...]]. Each term is exact over Q
// (iterated brackets, exact Rational t^k/k!); the sum is truncated at `order` and is the
// full transform only in the limit, or once `order` reaches the nilpotency index of ad_L
// (see the module header). L and f must be square and of equal order; order >= 0. Overflow
// is propagated.
[[nodiscard]] auto lie_series(const Matrix& l, const Matrix& f, const Rational& t,
                              std::int64_t order) -> Result<Matrix>;

// The adjoint action Ad_{exp(L)} f = exp(L) f exp(-L) approximated by its Lie series at t=1:
// Sum_{k=0}^{order} ad_L^k(f)/k!. A convenience wrapper over lie_series(l, f, 1, order) with
// the identical truncation honesty.
[[nodiscard]] auto adjoint_action_series(const Matrix& l, const Matrix& f, std::int64_t order)
    -> Result<Matrix>;

}  // namespace nimblecas
