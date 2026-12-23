// NimbleCAS matrix functions: exp(tA) and f(A) in closed form over Q, and their double-precision
// counterparts over C.
// @author Olumuyiwa Oluwasanmi
//
// Two layers with different contracts.
//
//   Exact      works on Matrix (entries in Q over int64). The eigenvalues must be rational or
//              roots of rational quadratics; a minimal polynomial with an irreducible factor of
//              degree 3 or more is not_implemented. The factors are found from numeric roots and
//              confirmed by exact division; with coefficients near the int64 range rounding can
//              miss one, which is also not_implemented. Arithmetic that leaves int64 is overflow.
//   Numerical  works on ZMatrix (std::complex<double>). Results are approximations: rounding and
//              the conditioning of the problem limit their accuracy. A real input is a ZMatrix
//              with zero imaginary parts; to_real() extracts a real result.
//
// Numerical functions with a branch cut (square root, logarithm, p-th root, sign) decide in
// floating point whether an eigenvalue lies on it. An eigenvalue, or the mean of a cluster of
// eigenvalues spread no further than rounding would spread a defective one, that lies on the cut
// gives domain_error. A nearly defective matrix close to the cut is therefore refused.

export module nimblecas.matrix_functions;

import std;
import nimblecas.core;
import nimblecas.ratpoly;
import nimblecas.matrix;
import nimblecas.symbolic;
import nimblecas.bigrational;

export namespace nimblecas {

// --- Exact closed forms ------------------------------------------------------

// The part of A on one primary component of its spectrum. With P the projector, A P = S + N where
// S is semisimple and N nilpotent, both polynomials in A.
//   linear     eigenvalue alpha: S = alpha P; `rotation` is zero.
//   quadratic  eigenvalues alpha +- sqrt(beta), beta not a rational square (beta < 0: a complex
//              pair alpha +- i sqrt(-beta)): `rotation` J = S - alpha P, with J J = beta P.
struct SpectralComponent {
    Rational alpha;
    Rational beta;          // zero for a linear component
    bool quadratic{};
    std::size_t index{};    // smallest k with N^k = 0 on the component
    Matrix projector;
    Matrix rotation;
    Matrix nilpotent;

    [[nodiscard]] auto operator==(const SpectralComponent&) const -> bool = default;
};

// The components of a square rational matrix. The projectors sum to the identity.
[[nodiscard]] auto spectral_decomposition(const Matrix& a) -> Result<std::vector<SpectralComponent>>;

// The time factor of one term of exp(tA). With w = sqrt(|beta|):
//   plain    1
//   cosine   cos(w t) for beta < 0, cosh(w t) for beta > 0
//   sine     sin(w t) / w for beta < 0, sinh(w t) / w for beta > 0
enum class ExpKind : std::uint8_t { plain, cosine, sine };

// t^power e^(alpha t) kind(t) coefficient.
struct ExponentialTerm {
    Rational alpha;
    Rational beta;
    ExpKind kind{ExpKind::plain};
    std::size_t power{};
    Matrix coefficient;

    [[nodiscard]] auto operator==(const ExponentialTerm&) const -> bool = default;
};

// A matrix (or, with one column, vector) function of t: the sum of its terms. Canonical: terms are
// sorted by (alpha, beta, kind, power), no key repeats and no coefficient is zero, so equal
// functions compare equal.
struct ExponentialForm {
    std::size_t rows{};
    std::size_t cols{};
    std::vector<ExponentialTerm> terms;

    [[nodiscard]] auto operator==(const ExponentialForm&) const -> bool = default;
};

// exp(tA).
[[nodiscard]] auto exponential_form(const Matrix& a) -> Result<ExponentialForm>;
// The solution of x' = A x + b, x(0) = x0, for constant b; b and x0 are columns of A's size.
[[nodiscard]] auto affine_solution_form(const Matrix& a, const Matrix& b, const Matrix& x0)
    -> Result<ExponentialForm>;
// d/dt, exactly.
[[nodiscard]] auto derivative_form(const ExponentialForm& f) -> Result<ExponentialForm>;
// The value at t = 0, exactly.
[[nodiscard]] auto value_at_zero(const ExponentialForm& f) -> Result<Matrix>;
// The value at t in double precision, row-major.
[[nodiscard]] auto evaluate_form(const ExponentialForm& f, double t) -> Result<std::vector<double>>;
// The entries as expressions in the symbol `t`, using exp, cos, sin, cosh and sinh.
[[nodiscard]] auto form_to_expr(const ExponentialForm& f, const std::string& t)
    -> Result<std::vector<std::vector<Expr>>>;

// f^(order)(point) as an expression.
using SymbolicDerivatives =
    std::function<Result<Expr>(std::size_t order, const Expr& point)>;

// f(A) by Hermite interpolation on the spectrum: the sum over components of
// f^(j)(lambda) N^j / j!. `f` is assumed analytic at the eigenvalues. Rational and real quadratic
// eigenvalues (written with sqrt(beta) = beta^(1/2)); a complex pair is not_implemented, since
// Expr has no imaginary unit.
[[nodiscard]] auto primary_matrix_function(const Matrix& a, const SymbolicDerivatives& f)
    -> Result<std::vector<std::vector<Expr>>>;

// --- Baker-Campbell-Hausdorff ------------------------------------------------

// coefficient * [w1, [w2, ... [w(n-1), wn]]] where w is a word in the letters X and Y. A word of
// one letter stands for that letter.
struct LieTerm {
    std::string word;
    BigRational coefficient;

    [[nodiscard]] auto operator==(const LieTerm&) const -> bool = default;
};

// The largest degree of the two functions below.
inline constexpr std::size_t kMaxBchDegree = 10;

// The terms of degrees 1..max_degree of Z = log(e^X e^Y) in the free Lie algebra, by Dynkin's
// formula; the entry at index d - 1 holds degree d. The bracket words are not a basis: they are
// not reduced by the Jacobi identity.
[[nodiscard]] auto bch_series(std::size_t max_degree)
    -> Result<std::vector<std::vector<LieTerm>>>;
// The same terms evaluated on two square rational matrices of one size.
[[nodiscard]] auto bch_matrices(const Matrix& x, const Matrix& y, std::size_t max_degree)
    -> Result<std::vector<Matrix>>;

// --- Dense complex matrices ----------------------------------------------------

inline constexpr std::size_t kMaxDenseDimension = 512;

// A dense row-major matrix over std::complex<double>. data.size() == rows * cols.
struct ZMatrix {
    std::size_t rows{};
    std::size_t cols{};
    std::vector<std::complex<double>> data;

    [[nodiscard]] auto operator==(const ZMatrix&) const -> bool = default;
    [[nodiscard]] static auto zero(std::size_t rows, std::size_t cols) -> ZMatrix;
    [[nodiscard]] static auto identity(std::size_t n) -> ZMatrix;
    // Row-major entries; domain_error unless there are rows * cols finite ones.
    [[nodiscard]] static auto from_real(std::size_t rows, std::size_t cols,
                                        std::span<const double> entries) -> Result<ZMatrix>;
    [[nodiscard]] static auto from_complex(std::size_t rows, std::size_t cols,
                                           std::vector<std::complex<double>> entries)
        -> Result<ZMatrix>;

    // Precondition: i < rows and j < cols.
    [[nodiscard]] auto operator()(std::size_t i, std::size_t j) const
        -> const std::complex<double>& {
        return data.at(i * cols + j);
    }
    [[nodiscard]] auto operator()(std::size_t i, std::size_t j) -> std::complex<double>& {
        return data.at(i * cols + j);
    }

    // Preconditions: the shapes agree.
    [[nodiscard]] auto times(const ZMatrix& o) const -> ZMatrix;
    [[nodiscard]] auto plus(const ZMatrix& o) const -> ZMatrix;
    [[nodiscard]] auto minus(const ZMatrix& o) const -> ZMatrix;
    [[nodiscard]] auto scaled(std::complex<double> s) const -> ZMatrix;
    [[nodiscard]] auto adjoint() const -> ZMatrix;    // conjugate transpose
    [[nodiscard]] auto transposed() const -> ZMatrix;
    [[nodiscard]] auto conjugate() const -> ZMatrix;
    [[nodiscard]] auto norm1() const -> double;       // largest absolute column sum
    [[nodiscard]] auto frobenius() const -> double;
    [[nodiscard]] auto is_finite() const -> bool;
    // The real parts; domain_error if an imaginary part exceeds tolerance * max(1, norm1()).
    [[nodiscard]] auto to_real(double tolerance = 1e-9) const -> Result<std::vector<double>>;
};

// X with A X = B by LU with partial pivoting. A zero pivot is domain_error.
[[nodiscard]] auto dense_solve(const ZMatrix& a, const ZMatrix& b) -> Result<ZMatrix>;

// --- Schur and Hermitian eigen forms -------------------------------------------

// A = q t q^H with q unitary and t upper triangular.
struct ComplexSchur {
    ZMatrix q;
    ZMatrix t;
};
[[nodiscard]] auto complex_schur(const ZMatrix& a) -> Result<ComplexSchur>;
// Unitary swaps that bring the diagonal positions marked in `select` to the front, keeping the
// order within the selected and within the others.
[[nodiscard]] auto reorder_schur(const ComplexSchur& s, const std::vector<bool>& select)
    -> Result<ComplexSchur>;

// A = vectors diag(values) vectors^H for Hermitian A, values ascending, vectors unitary.
struct HermitianEigen {
    std::vector<double> values;
    ZMatrix vectors;
};
// The jacobi_eigen of nimblecas.eigensolve. domain_error unless A is Hermitian to rounding.
[[nodiscard]] auto hermitian_eigen(const ZMatrix& a) -> Result<HermitianEigen>;

// --- Exponential ---------------------------------------------------------------

// exp(A) by scaling and squaring with the [13/13] Pade approximant (Higham, SIAM J. Matrix Anal.
// Appl. 26, 2005). The approximant is the exact exponential of A + dA with
// ||dA||_1 <= 2^-53 ||A||_1; rounding in evaluating it and in the squarings is not covered.
struct Expm {
    ZMatrix value;
    int squarings{};
};
[[nodiscard]] auto expm_pade13(const ZMatrix& a) -> Result<Expm>;
// exp(tA) v without forming the exponential: scaled Taylor steps of norm at most 1 after removing
// the trace shift. v has any number of columns, and each series stops by its own column's size.
// not_converged if ||tA|| needs more than 10^5 steps.
[[nodiscard]] auto expm_action(const ZMatrix& a, const ZMatrix& v, double t) -> Result<ZMatrix>;
// The Frechet derivative L(A, E) = d/ds exp(A + sE) at s = 0, from the exponential of the block
// matrix [[A, E], [0, A]].
[[nodiscard]] auto exp_frechet(const ZMatrix& a, const ZMatrix& e) -> Result<ZMatrix>;
// The relative condition number of exp at A in the Frobenius norm,
// ||L(A, .)||_2 ||A||_F / ||exp A||_F, from the Kronecker matrix of L. Order at most 12.
[[nodiscard]] auto exp_condition(const ZMatrix& a) -> Result<double>;
// phi_0(A) .. phi_p(A), phi_0 = exp, phi_k(z) = sum_j z^j / (j + k)!. p at most 10.
[[nodiscard]] auto phi_functions(const ZMatrix& a, std::size_t p) -> Result<std::vector<ZMatrix>>;

// --- Other matrix functions ------------------------------------------------------

// The square root whose eigenvalues have positive real part (Bjorck-Hammarling on the Schur
// form). domain_error if A has an eigenvalue on the closed negative real axis, which is decided
// in floating point: A is refused when some point x <= 0 has sigma_min(A - x I) <=
// 16 n 2^-52 ||A||_F, looked for at the points nearest the computed eigenvalues. A is then within
// rounding of a matrix with no principal value; an ill-conditioned A can be refused although its
// exact eigenvalues are off the axis.
[[nodiscard]] auto principal_sqrt(const ZMatrix& a) -> Result<ZMatrix>;
// The logarithm with eigenvalues in the strip |Im| < pi (inverse scaling and squaring). Same
// domain as the square root.
[[nodiscard]] auto principal_log(const ZMatrix& a) -> Result<ZMatrix>;
// The p-th root exp(log(A) / p), p >= 1; the domain of the logarithm for p >= 2.
[[nodiscard]] auto principal_root(const ZMatrix& a, std::size_t p) -> Result<ZMatrix>;
// sign(A), with sign(z) = +-1 by the half plane (Newton iteration with scaling). domain_error if
// A has an eigenvalue on the imaginary axis, decided as for the square root: refused when some
// point iy has sigma_min(A - iy I) <= 16 n 2^-52 ||A||_F.
[[nodiscard]] auto matrix_sign(const ZMatrix& a) -> Result<ZMatrix>;
[[nodiscard]] auto matrix_cos(const ZMatrix& a) -> Result<ZMatrix>;
[[nodiscard]] auto matrix_sin(const ZMatrix& a) -> Result<ZMatrix>;

// f^(order)(z).
using ComplexDerivatives = std::function<Result<std::complex<double>>(
    std::complex<double> z, std::size_t order)>;
// f(A) by the Schur-Parlett method (Davies and Higham 2003): eigenvalues closer than 0.1 share a
// diagonal block, evaluated by the Taylor series of f about their mean; the other blocks come from
// Sylvester equations. f must be analytic on a disc about each cluster large enough for that
// series; not_converged if it does not converge in 150 terms. The series stops on the Davies-Higham
// remainder bound, with derivative maxima taken at the block's eigenvalues and their mean, not over
// their convex hull: a function whose next derivatives vanish at all those points and not between
// them can still be cut short. f is asked for orders up to 150 plus the block size.
[[nodiscard]] auto schur_parlett(const ZMatrix& a, const ComplexDerivatives& f) -> Result<ZMatrix>;

// --- Magnus integrators ---------------------------------------------------------

using MatrixOfTime = std::function<Result<ZMatrix>(double t)>;

// The approximation exp(Omega) of the propagator of Y' = A(t) Y from t to t + h. Order 4 uses two
// Gauss points; order 6 is the three-point scheme of Blanes, Casas and Ros.
[[nodiscard]] auto magnus_step4(const MatrixOfTime& a, double t, double h) -> Result<ZMatrix>;
[[nodiscard]] auto magnus_step6(const MatrixOfTime& a, double t, double h) -> Result<ZMatrix>;
// The propagator from t0 to t1 in `steps` equal steps; order is 4 or 6.
[[nodiscard]] auto magnus_propagator(const MatrixOfTime& a, double t0, double t1,
                                     std::size_t steps, int order) -> Result<ZMatrix>;

}  // namespace nimblecas
