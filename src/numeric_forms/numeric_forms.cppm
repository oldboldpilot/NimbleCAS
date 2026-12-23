// NimbleCAS numeric canonical forms: unitary and symplectic factorizations in double precision.
// @author Olumuyiwa Oluwasanmi
//
// Every result is an approximation: the factors satisfy their identity up to rounding, and are
// not unique (phases, and bases of repeated values). Matrices are ZMatrix, whose complex Schur
// form and its reordering are in nimblecas.matrix_functions. Real inputs are ZMatrix with zero
// imaginary parts.

export module nimblecas.numeric_forms;

import std;
import nimblecas.core;
import nimblecas.matrix_functions;

export namespace nimblecas {

// ||Q^H Q - I||_F: zero for orthonormal columns.
[[nodiscard]] auto unitarity_defect(const ZMatrix& q) -> Result<double>;

// A = q r with q unitary (m x m) and r upper triangular (m x n), by Householder reflections.
struct DenseQr {
    ZMatrix q;
    ZMatrix r;
};
[[nodiscard]] auto householder_qr(const ZMatrix& a) -> Result<DenseQr>;

// A = u diag(values) v^H with k = min(m, n) columns in u and v, orthonormal, and values
// descending and nonnegative (one-sided Jacobi).
struct ComplexSvd {
    ZMatrix u;
    std::vector<double> values;
    ZMatrix v;
};
[[nodiscard]] auto complex_svd(const ZMatrix& a) -> Result<ComplexSvd>;

// A = unitary * positive for square A, positive being the Hermitian square root of A^H A.
struct ComplexPolar {
    ZMatrix unitary;
    ZMatrix positive;
};
[[nodiscard]] auto complex_polar(const ZMatrix& a) -> Result<ComplexPolar>;

// A = u b v^H with u, v unitary and b real, nonnegative and upper bidiagonal.
struct Bidiagonal {
    ZMatrix u;
    ZMatrix b;
    ZMatrix v;
};
[[nodiscard]] auto bidiagonal_form(const ZMatrix& a) -> Result<Bidiagonal>;

// A = q t q^H for Hermitian A, with t real, symmetric and tridiagonal, its off-diagonal
// entries nonnegative (Householder reflections).
struct Tridiagonal {
    ZMatrix q;
    ZMatrix t;
};
[[nodiscard]] auto tridiagonal_form(const ZMatrix& a) -> Result<Tridiagonal>;

// The generalized Schur form of a regular pencil: a = q s z^H and b = q t z^H with q, z unitary
// and s, t upper triangular. The eigenvalues of A x = lambda B x are s(i,i) / t(i,i), infinite
// where t(i,i) is 0. Computed from the Schur form of (A - sigma B)^-1 B for a well conditioned
// shift sigma, not by the QZ iteration: what is left below the diagonals is set to 0 if it is at
// most 1e-9 of the norm of its matrix, usually about 1e-15, and is not_converged otherwise. A
// singular pencil is domain_error.
struct GeneralizedSchur {
    ZMatrix q;
    ZMatrix z;
    ZMatrix s;
    ZMatrix t;
};
[[nodiscard]] auto generalized_schur(const ZMatrix& a, const ZMatrix& b)
    -> Result<GeneralizedSchur>;

// The thin CS decomposition of a matrix with orthonormal columns, split after row m1:
//   top = u1 diag(c) v^H,  bottom = u2 diag(s) v^H,  c^2 + s^2 = 1,  c descending.
// Both blocks must have at least as many rows as there are columns (else not_implemented).
struct ThinCs {
    ZMatrix u1;
    ZMatrix u2;
    ZMatrix v;
    std::vector<double> c;
    std::vector<double> s;
};
[[nodiscard]] auto cs_decomposition(const ZMatrix& q, std::size_t m1) -> Result<ThinCs>;

// The CS decomposition of a unitary matrix of order 2n in four n x n blocks:
//   Q11 = u1 C v1^H,  Q12 = -u1 S v2^H,  Q21 = u2 S v1^H,  Q22 = u2 C v2^H.
struct UnitaryCs {
    ZMatrix u1;
    ZMatrix u2;
    ZMatrix v1;
    ZMatrix v2;
    std::vector<double> c;
    std::vector<double> s;
};
[[nodiscard]] auto unitary_cs_decomposition(const ZMatrix& q) -> Result<UnitaryCs>;

// a = u diag(c) x and b = v diag(s) x with u, v of orthonormal columns, c^2 + s^2 = 1 and x
// nonsingular. a and b need at least as many rows as columns (else not_implemented), and the
// stacked matrix (a; b) full column rank (else domain_error).
struct GeneralizedSvd {
    ZMatrix u;
    ZMatrix v;
    ZMatrix x;
    std::vector<double> c;
    std::vector<double> s;
};
[[nodiscard]] auto generalized_svd(const ZMatrix& a, const ZMatrix& b) -> Result<GeneralizedSvd>;

// a = u diag(values) u^T for complex symmetric a (a^T = a), u unitary, values descending.
struct Takagi {
    ZMatrix u;
    std::vector<double> values;
};
[[nodiscard]] auto takagi_factorization(const ZMatrix& a) -> Result<Takagi>;

// The real Schur form of a real skew-symmetric matrix: a = q t q^T with q real orthogonal and
// t = diag([[0, f], [-f, 0]], ..., 0, ...), one block for each frequency f > 0, descending.
struct SkewSchur {
    ZMatrix q;
    ZMatrix t;
    std::vector<double> frequencies;
};
[[nodiscard]] auto real_skew_schur(const ZMatrix& a) -> Result<SkewSchur>;

// Williamson's normal form of a real symmetric positive definite matrix of order 2n:
//   S^T a S = diag(nu, nu),  S^T J S = J,  J = [[0, I], [-I, 0]].
// nu are the symplectic eigenvalues, ascending, with a relative error of about the condition
// number of a times 1e-16. A matrix that is not positive definite beyond rounding is domain_error.
struct Williamson {
    ZMatrix symplectic;
    std::vector<double> nu;
};
[[nodiscard]] auto williamson_form(const ZMatrix& a) -> Result<Williamson>;

}  // namespace nimblecas
