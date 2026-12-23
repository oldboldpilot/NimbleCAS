// Eigenvalues, singular values and pseudospectra in double precision.
// @author Olumuyiwa Oluwasanmi
//
// Matrices are either dense (DenseMatrix) or given as a function that applies them to a vector.
// Everything is complex: a real symmetric matrix is a Hermitian one, and a real operator applied
// to real vectors stays real (see real_map). Every returned pair carries its residual, computed
// from the operator that was given, assumed to be applied to rounding accuracy.
//
// An iterative method sees only the subspace it built and CAN MISS an eigenvalue, or a copy of a
// multiple one. The methods here restart with fresh random vectors to make that unlikely, which
// proves nothing. Only spectrum_slice, which compares with an inertia count, establishes that
// nothing in an interval is missing.
//
// Errors shared by the functions below:
//   domain_error   sizes that do not match, size 0, k outside 1..size, a NaN or infinity in the
//                  input or in what an operator returned, a tolerance outside (0, 1), a
//                  capability that is needed and not given (solve, mass_solve), and an operator
//                  declared Hermitian that fails a test on random vectors
//   not_converged  the tolerance was not met within the iteration limit; nothing is returned

export module nimblecas.eigensolve;

import std;
import nimblecas.core;

export namespace nimblecas {

using ComplexDouble = std::complex<double>;
using ComplexVector = std::vector<ComplexDouble>;

// The largest dense matrix accepted.
constexpr std::size_t kMaxDenseSize = 2000;

// A dense complex matrix, row by row. Indices are checked by the hardened library.
class DenseMatrix {
public:
    DenseMatrix() = default;
    // Zeros. Sizes above kMaxDenseSize give an empty matrix, which every function refuses.
    DenseMatrix(std::size_t rows, std::size_t cols);

    [[nodiscard]] static auto identity(std::size_t n) -> DenseMatrix;

    [[nodiscard]] auto rows() const -> std::size_t { return rows_; }
    [[nodiscard]] auto cols() const -> std::size_t { return cols_; }
    [[nodiscard]] auto row(std::size_t i) -> std::span<ComplexDouble> {
        return std::span(data_).subspan(i * cols_, cols_);
    }
    [[nodiscard]] auto row(std::size_t i) const -> std::span<const ComplexDouble> {
        return std::span(data_).subspan(i * cols_, cols_);
    }
    [[nodiscard]] auto operator()(std::size_t i, std::size_t j) -> ComplexDouble& { return row(i)[j]; }
    [[nodiscard]] auto operator()(std::size_t i, std::size_t j) const -> ComplexDouble { return row(i)[j]; }
    [[nodiscard]] auto entries() const -> std::span<const ComplexDouble> { return data_; }

private:
    std::size_t rows_ = 0;
    std::size_t cols_ = 0;
    std::vector<ComplexDouble> data_;
};

// x -> A x.
using LinearMap = std::function<ComplexVector(std::span<const ComplexDouble>)>;
// (shift, r) -> the x with (A - shift B) x = r. B is the identity without a mass matrix.
using ShiftSolver = std::function<Result<ComplexVector>(ComplexDouble, std::span<const ComplexDouble>)>;

// A x = lambda B x.
struct EigenProblem {
    std::size_t size = 0;
    LinearMap apply;              // A
    LinearMap mass = {};          // B; empty means the identity
    ShiftSolver solve = {};       // needed for shift and invert
    LinearMap mass_solve = {};    // B^{-1}; needed by the Krylov methods without a shift
    bool hermitian = false;       // A Hermitian and B Hermitian positive definite
};

// Which eigenvalues are wanted. `nearest` uses shift and invert and needs `solve`.
enum class Which : std::uint8_t { largest_magnitude, largest_real, smallest_real, nearest };
struct EigenTarget {
    Which which = Which::largest_magnitude;
    ComplexDouble shift = {};  // used by nearest
};

struct EigenOptions {
    // A pair is accepted when its residual is at most tolerance * (|A| + |lambda| |B|), the norms
    // estimated, plus, with shift and invert, the 64 eps |shift| |B| that rounding leaves.
    double tolerance = 1e-10;
    std::size_t max_iterations = 1000;  // restarts, or steps of the one-vector methods
    std::size_t subspace = 0;         // largest basis kept; 0 chooses one
    std::uint64_t seed = 1;           // of the random start vectors
};

struct EigenInterval {
    double lower;
    double upper;
};

struct EigenPair {
    ComplexDouble value;
    ComplexVector vector;    // 2-norm 1
    double residual;  // |A x - value B x| / |x|
    // Hermitian problems only, and with a mass matrix only if mass_solve is given: an interval
    // that the residual proves to contain an eigenvalue, widened for rounding.
    std::optional<EigenInterval> enclosure = {};
};

struct EigenSpectrum {
    std::vector<EigenPair> pairs;  // the preferred eigenvalue first
    std::size_t iterations = 0;
    bool complete = false;  // true only when an inertia count shows that none is missing
};

// --- Dense matrices -----------------------------------------------------------

[[nodiscard]] auto multiply(const DenseMatrix& a, std::span<const ComplexDouble> x) -> Result<ComplexVector>;
// The map x -> A x, holding a copy of A.
[[nodiscard]] auto as_operator(DenseMatrix a) -> LinearMap;
// A real map applied to the real and the imaginary part separately.
[[nodiscard]] auto real_map(std::function<std::vector<double>(std::span<const double>)> f) -> LinearMap;
// A problem with every capability, by LU factorization. Hermitian is decided from the entries.
[[nodiscard]] auto dense_problem(DenseMatrix a) -> Result<EigenProblem>;
[[nodiscard]] auto dense_problem(DenseMatrix a, DenseMatrix b) -> Result<EigenProblem>;
// The solution of A x = b by LU with partial pivoting. division_by_zero if a pivot is zero.
[[nodiscard]] auto solve_linear(const DenseMatrix& a, std::span<const ComplexDouble> b) -> Result<ComplexVector>;

struct ConditionedSolution {
    ComplexVector x;
    // About the largest relative change of x for a relative change of size 1 in every entry of A and
    // b. Times 1e-16 it is the relative error of x; where that is near 1, A is singular to rounding.
    double amplification = 0.0;
};
// The same solution with an estimate of its condition, from eight further solves with random right sides. An
// elimination seldom meets a pivot that is exactly zero, so this is how to recognize a singular matrix.
[[nodiscard]] auto solve_conditioned(const DenseMatrix& a, std::span<const ComplexDouble> b)
    -> Result<ConditionedSolution>;

// All eigenpairs of a Hermitian matrix by cyclic Jacobi rotations, ascending, the eigenvectors
// orthonormal. domain_error if A is not Hermitian to rounding.
[[nodiscard]] auto jacobi_eigen(const DenseMatrix& a) -> Result<EigenSpectrum>;

// A = Q T Q^*, Q unitary and T upper triangular (Hessenberg reduction and shifted QR).
struct Schur {
    DenseMatrix q;
    DenseMatrix t;
};
[[nodiscard]] auto schur_decomposition(const DenseMatrix& a) -> Result<Schur>;
// All eigenpairs of a square matrix, largest modulus first. For a defective or nearly defective
// matrix the eigenvectors are nearly parallel and the eigenvalues are sensitive: the residual
// stays small while the value need not be accurate (see the pseudospectra).
[[nodiscard]] auto general_eigen(const DenseMatrix& a) -> Result<EigenSpectrum>;

struct Svd {
    DenseMatrix u;               // m x r, r = min(m, n); a column of a zero singular value is zero
    std::vector<double> values;  // descending
    DenseMatrix v;               // n x r
};
// When to stop the Jacobi sweeps: when no two columns have a cosine above `tolerance` (never
// below 4 epsilon, which rounding leaves), or with not_converged after max_sweeps sweeps.
struct JacobiLimits {
    double tolerance = 0.0;
    std::size_t max_sweeps = 80;
};
// One-sided Jacobi: the one SVD kernel of the library, behind nimblecas::svd, lti::thin_svd and
// complex_svd too. The relative error of each singular value, however small, is about 1e-16 times
// the condition number of A with its columns (its rows if m < n) scaled to length 1. A singular
// value below 1e-290 of the largest has no such accuracy. overflow if the
// Frobenius norm of A exceeds 1e150.
[[nodiscard]] auto jacobi_svd(const DenseMatrix& a, JacobiLimits limits = {}) -> Result<Svd>;

// The same for a real matrix in real arithmetic, of any size and any finite magnitude.
struct RealSvd {
    std::vector<double> u;       // rows x r row-major, r = min(rows, cols)
    std::vector<double> values;  // descending
    std::vector<double> v;       // cols x r row-major
};
// `a` is rows x cols row-major. domain_error for a wrong length, an empty matrix or an entry that
// is not finite; overflow if a singular value does not fit a double.
[[nodiscard]] auto real_jacobi_svd(std::size_t rows, std::size_t cols, std::span<const double> a,
                                   JacobiLimits limits = {}) -> Result<RealSvd>;

// --- Real symmetric tridiagonal matrices --------------------------------------
// `diagonal` has n entries and `off` n - 1.

// The number of eigenvalues below x, x itself not counted, by the signs of the Sturm sequence. Exact for a matrix
// within rounding of the given one.
[[nodiscard]] auto sturm_count(std::span<const double> diagonal, std::span<const double> off, double x)
    -> Result<std::size_t>;
// Eigenvalues number first .. first + count - 1, counted from the smallest from 0, by bisection.
[[nodiscard]] auto bisection_eigenvalues(std::span<const double> diagonal, std::span<const double> off,
                                         std::size_t first, std::size_t count)
    -> Result<std::vector<double>>;
// Those eigenvalues with eigenvectors by inverse iteration, reorthogonalized within clusters.
[[nodiscard]] auto tridiagonal_eigenpairs(std::span<const double> diagonal, std::span<const double> off,
                                          std::size_t first, std::size_t count) -> Result<EigenSpectrum>;
// All eigenpairs by Cuppen's divide and conquer with deflation and the Gu-Eisenstat weights.
[[nodiscard]] auto divide_and_conquer(std::span<const double> diagonal, std::span<const double> off)
    -> Result<EigenSpectrum>;

// --- Iterative methods ----------------------------------------------------------

// The eigenvalue of largest modulus. not_converged when two have the same modulus.
[[nodiscard]] auto power_iteration(const EigenProblem& problem, const EigenOptions& options = {})
    -> Result<EigenPair>;
// The eigenvalue nearest the shift. Needs solve.
[[nodiscard]] auto inverse_iteration(const EigenProblem& problem, ComplexDouble shift,
                                     const EigenOptions& options = {}) -> Result<EigenPair>;
// From a start vector, to whichever eigenpair it is drawn to. Needs solve.
[[nodiscard]] auto rayleigh_quotient_iteration(const EigenProblem& problem, std::span<const ComplexDouble> start,
                                               const EigenOptions& options = {}) -> Result<EigenPair>;
// k eigenpairs by block power iteration with Rayleigh-Ritz: largest modulus, or nearest a shift.
[[nodiscard]] auto subspace_iteration(const EigenProblem& problem, std::size_t k, EigenTarget target = {},
                                      const EigenOptions& options = {}) -> Result<EigenSpectrum>;

// Lanczos for Hermitian problems.
enum class Reorthogonalization : std::uint8_t {
    full,       // against the whole basis, with thick restart
    selective,  // Parlett and Scott: against converged Ritz vectors only, no restart
};
[[nodiscard]] auto lanczos(const EigenProblem& problem, std::size_t k, EigenTarget target = {},
                           const EigenOptions& options = {},
                           Reorthogonalization reorthogonalization = Reorthogonalization::full)
    -> Result<EigenSpectrum>;
// Krylov-Schur, which is implicitly restarted Arnoldi in a stable form; for Hermitian problems it
// is thick-restart Lanczos.
[[nodiscard]] auto krylov_schur(const EigenProblem& problem, std::size_t k, EigenTarget target = {},
                                const EigenOptions& options = {}) -> Result<EigenSpectrum>;

// An approximate inverse of A - shift B, or any approximate solver: r -> K r.
using Preconditioner = std::function<ComplexVector(std::span<const ComplexDouble>)>;
// Jacobi-Davidson with deflation; the correction equation is solved by a few GMRES steps.
// not_implemented for a non-Hermitian problem with a mass matrix. No solver is needed: `nearest`
// takes the Ritz value nearest the shift.
[[nodiscard]] auto jacobi_davidson(const EigenProblem& problem, std::size_t k, EigenTarget target = {},
                                   const EigenOptions& options = {},
                                   const Preconditioner& preconditioner = {}) -> Result<EigenSpectrum>;
// LOBPCG for the k smallest (or largest) eigenvalues of a Hermitian problem. It needs only
// products; the preconditioner approximates A^{-1}. domain_error for another target. The block
// has max(options.subspace, 2 k + 8) vectors; a cluster wider than that converges very slowly.
[[nodiscard]] auto lobpcg(const EigenProblem& problem, std::size_t k, EigenTarget target = {Which::smallest_real},
                          const EigenOptions& options = {}, const Preconditioner& preconditioner = {})
    -> Result<EigenSpectrum>;

struct SingularTriplet {
    double value;
    ComplexVector u;
    ComplexVector v;
    double residual;  // hypot(|A v - value u|, |A^* u - value v|); a singular value lies this close
};
// The k largest singular values of an m x n operator by Golub-Kahan (bidiagonal) Lanczos.
[[nodiscard]] auto golub_kahan_svd(const LinearMap& apply, const LinearMap& adjoint, std::size_t rows,
                                   std::size_t cols, std::size_t k, const EigenOptions& options = {})
    -> Result<std::vector<SingularTriplet>>;

// --- Inertia and spectrum slicing ---------------------------------------------

// The number of eigenvalues of the Hermitian pencil (A, B), B positive definite, below sigma, from
// the inertia of A - sigma B (Bunch-Kaufman LDL^*). The count is exact for a matrix within
// rounding of A - sigma B. undefined_value if sigma is within rounding of an eigenvalue.
[[nodiscard]] auto inertia_below(const DenseMatrix& a, double sigma) -> Result<std::size_t>;
[[nodiscard]] auto inertia_below(const DenseMatrix& a, const DenseMatrix& b, double sigma)
    -> Result<std::size_t>;
using InertiaCounter = std::function<Result<std::size_t>(double)>;

// Every eigenvalue in [lower, upper] of a Hermitian problem with `solve`, by shift and invert on
// slices. The result has complete = true and exactly as many pairs as the counter says; anything
// else is an error. Errors of the counter are passed on.
[[nodiscard]] auto spectrum_slice(const EigenProblem& problem, const InertiaCounter& count_below,
                                  double lower, double upper, const EigenOptions& options = {})
    -> Result<EigenSpectrum>;

// --- Polynomial and nonlinear problems ----------------------------------------

struct PolynomialSpectrum {
    std::vector<EigenPair> pairs;  // finite eigenvalues; residual is the backward error
    std::size_t infinite = 0;      // eigenvalues at infinity
};
// (A0 + z A1 + ... + z^d Ad) x = 0 by companion linearization, coefficients[i] = Ai. The residual
// of a pair is |P(z) x| / (sum |z|^i |Ai|). domain_error if det P vanishes at every trial point.
[[nodiscard]] auto polynomial_eigen(std::span<const DenseMatrix> coefficients) -> Result<PolynomialSpectrum>;
// (z^2 M + z C + K) x = 0.
[[nodiscard]] auto quadratic_eigen(const DenseMatrix& m, const DenseMatrix& c, const DenseMatrix& k)
    -> Result<PolynomialSpectrum>;

// z -> T(z), square and analytic in z.
using MatrixFunction = std::function<DenseMatrix(ComplexDouble)>;
// Newton's method on T(z) x = 0 with a normalized x, from a starting value. residual is |T(z) x|
// over the size of T near the start (|T(start)| and |z T'(z)|), not over |T(z)|, which vanishes
// with a 1 x 1 T.
[[nodiscard]] auto nonlinear_newton(const MatrixFunction& t, const MatrixFunction& derivative, ComplexDouble start,
                                    const EigenOptions& options = {}) -> Result<EigenPair>;
// The number of zeros of det T inside a circle, from the winding of its argument. The circle is cut
// into parts of unequal length, which are refined until the argument turns by less than 1 radian over
// each, and two such samplings, one twice as fine, must agree. Sampling is still not a proof: det T
// can turn faster on an arc shorter than every part. At most about 200000 evaluations, else
// not_converged.
[[nodiscard]] auto winding_count(const MatrixFunction& t, ComplexDouble centre, double radius) -> Result<std::size_t>;
// The eigenvalues inside a circle by Beyn's contour integral method. The number returned matches
// winding_count, whose limits apply, else not_converged; T must be analytic inside, and eigenvalues on or very near
// the circle make it fail.
[[nodiscard]] auto contour_eigen(const MatrixFunction& t, ComplexDouble centre, double radius,
                                 const EigenOptions& options = {}) -> Result<EigenSpectrum>;

// --- Pseudospectra -------------------------------------------------------------
// The eps-pseudospectrum is the set of z with smallest singular value of z I - A at most eps.

[[nodiscard]] auto smallest_singular_value(const DenseMatrix& a, ComplexDouble z) -> Result<double>;
struct PseudospectrumGrid {
    std::vector<double> real;       // the abscissae
    std::vector<double> imaginary;  // the ordinates
    std::vector<double> sigma;      // row by row: imaginary index, then real index
};
// On nx x ny points (each at least 2, at most 250000 in total) of the box with the given corners.
[[nodiscard]] auto pseudospectrum(const DenseMatrix& a, ComplexDouble lower_left, ComplexDouble upper_right,
                                  std::size_t nx, std::size_t ny) -> Result<PseudospectrumGrid>;
// The largest real part, and the largest modulus, over the eps-pseudospectrum, by the criss-cross
// method of Burke, Lewis and Overton. eps > 0; at most 100 rows.
[[nodiscard]] auto pseudospectral_abscissa(const DenseMatrix& a, double eps) -> Result<double>;
[[nodiscard]] auto pseudospectral_radius(const DenseMatrix& a, double eps) -> Result<double>;

}  // namespace nimblecas

// Shared by the implementation units; not exported.
namespace nimblecas::eigen_detail {

constexpr double kEps = std::numeric_limits<double>::epsilon();

[[nodiscard]] auto finite(ComplexDouble z) -> bool;
[[nodiscard]] auto finite(std::span<const ComplexDouble> v) -> bool;
[[nodiscard]] auto finite(const DenseMatrix& a) -> bool;
[[nodiscard]] auto square(const DenseMatrix& a) -> bool;  // square, non-empty and finite
[[nodiscard]] auto frobenius(const DenseMatrix& a) -> double;
[[nodiscard]] auto hermitian_entries(const DenseMatrix& a) -> bool;
[[nodiscard]] auto dot(std::span<const ComplexDouble> x, std::span<const ComplexDouble> y) -> ComplexDouble;  // x^* y
[[nodiscard]] auto norm2(std::span<const ComplexDouble> x) -> double;
auto axpy(ComplexDouble s, std::span<const ComplexDouble> x, std::span<ComplexDouble> y) -> void;  // y += s x
auto scale(std::span<ComplexDouble> x, ComplexDouble s) -> void;
[[nodiscard]] auto product(const DenseMatrix& a, const DenseMatrix& b) -> DenseMatrix;
[[nodiscard]] auto adjoint(const DenseMatrix& a) -> DenseMatrix;

// PA = LU. With `perturb`, a zero pivot is replaced by a tiny one, as inverse iteration wants.
struct Lu {
    DenseMatrix lu;
    std::vector<std::size_t> order;
    [[nodiscard]] static auto factor(DenseMatrix a, bool perturb) -> Result<Lu>;
    [[nodiscard]] auto solve(std::span<const ComplexDouble> b) const -> ComplexVector;
    [[nodiscard]] auto determinant_phase() const -> ComplexDouble;  // det / |det|
};

// Schur form with the diagonal ordered so that before(t_ii, t_jj) never holds for i > j.
auto reorder(Schur& s, const std::function<bool(ComplexDouble, ComplexDouble)>& before) -> void;
// The eigenvector of the upper triangular T for t_jj, of norm 1.
[[nodiscard]] auto triangular_eigenvector(const DenseMatrix& t, std::size_t j) -> ComplexVector;

}  // namespace nimblecas::eigen_detail
