// Random matrices: samples of the classical ensembles, and the laws of their eigenvalues.
// @author Olumuyiwa Oluwasanmi
//
// beta is 1 for real symmetric, 2 for complex Hermitian and 4 for quaternion self-dual matrices. The Gaussian ensembles have
// the eigenvalue density prod |x_i - x_j|^beta exp(-beta sum x_i^2 / 4): the spectrum fills [-2 sqrt(n), 2 sqrt(n)] for each beta.
//
// The laws of Tracy and Widom and the gap probabilities are Fredholm determinants, evaluated by a Gauss rule (Bornemann 2010)
// with 53 bits where these suffice and with up to 512 bits elsewhere. Every number in a tail has its digits.
//
// Errors:
//   domain_error     a value that is not finite, another beta, an empty matrix or sample, a parameter outside its range
//   not_implemented  a size above a stated limit
//   overflow         a finite argument without a finite result

export module nimblecas.random_matrices;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.rng;

export namespace nimblecas {

// --- Samples -------------------------------------------------------------------------
// The size n is at most 2000. Each call advances the generator; equal generators give equal matrices.

// Symmetric, with independent entries: N(0, 2) on the diagonal and N(0, 1) off it.
[[nodiscard]] auto gaussian_orthogonal_matrix(std::size_t n, Rng& rng) -> Result<RealMatrix>;
// Hermitian: N(0, 1) on the diagonal, and entries with E |h|^2 = 1 off it.
[[nodiscard]] auto gaussian_unitary_matrix(std::size_t n, Rng& rng) -> Result<DenseMatrix>;
// Uniform (Haar measure) on the orthogonal and on the unitary group. For u from the second, u is a matrix of the circular
// unitary ensemble and u^T u one of the circular orthogonal ensemble.
[[nodiscard]] auto random_orthogonal_matrix(std::size_t n, Rng& rng) -> Result<RealMatrix>;
[[nodiscard]] auto random_unitary_matrix(std::size_t n, Rng& rng) -> Result<DenseMatrix>;
// The law of Wishart: sum of x x^T over `degrees` independent vectors x of N(0, scale), by the decomposition of Bartlett; the
// degrees need not be an integer. domain_error unless the scale is positive definite and n - 1 < degrees <= 1e9.
[[nodiscard]] auto wishart_matrix(double degrees, const RealMatrix& scale, Rng& rng) -> Result<RealMatrix>;

// Eigenvalues alone, ascending, for any beta in (0, 1e6], from the tridiagonal matrices of Dumitriu and Edelman (2002).
// Gaussian: the density above.
[[nodiscard]] auto beta_hermite_eigenvalues(std::size_t n, double beta, Rng& rng) -> Result<std::vector<double>>;
// Wishart with the identity as scale: prod |x_i - x_j|^beta prod x_i^(beta (degrees - n + 1) / 2 - 1) exp(-sum x_i / 2), for
// n - 1 < degrees <= 1e9.
[[nodiscard]] auto beta_laguerre_eigenvalues(std::size_t n, double degrees, double beta, Rng& rng) -> Result<std::vector<double>>;

// --- The density of all eigenvalues -----------------------------------------------------

struct SpectralLaw {
    double density{};
    double cdf{};  // P(X <= x)
};
// The semicircle of Wigner: the limit of x / sqrt(n) for the Gaussian ensembles, with the variance 1. Absolute error of the cdf
// below 1e-15.
[[nodiscard]] auto semicircle_law(double x, double variance = 1.0) -> Result<SpectralLaw>;
[[nodiscard]] auto semicircle_quantile(double p, double variance = 1.0) -> Result<double>;
// Marchenko and Pastur: the eigenvalues of X^T X / m for m rows and n columns of independent entries with this variance, in the
// limit of a fixed ratio n / m > 0. A ratio above 1 puts the probability 1 - 1 / ratio at 0; the density is that of the rest.
// Absolute error of the cdf below 1e-14.
[[nodiscard]] auto marchenko_pastur_law(double x, double ratio, double variance = 1.0) -> Result<SpectralLaw>;
[[nodiscard]] auto marchenko_pastur_quantile(double p, double ratio, double variance = 1.0) -> Result<double>;
// The mean number of eigenvalues per unit length at x of a Gaussian unitary matrix of the size n <= 100,000: its integral is n.
[[nodiscard]] auto gaussian_unitary_density(std::size_t n, double x) -> Result<double>;

// --- The largest eigenvalue --------------------------------------------------------------

struct EdgeLaw {
    double cdf{};
    double survival{};  // 1 - cdf, with its own digits
    double density{};
};
// The law of Tracy and Widom for beta = 1, 2 or 4, at any s. Means -1.2065, -1.7711 and -2.3069, variances 1.6078, 0.8132 and
// 0.5177. Relative error below 1e-11 for each number above 1e-300.
[[nodiscard]] auto tracy_widom_law(int beta, double s) -> Result<EdgeLaw>;
[[nodiscard]] auto tracy_widom_quantile(int beta, double p) -> Result<double>;  // 0 < p < 1
// The s of the largest eigenvalue of a Gaussian matrix of the size n: n^(1/6) (x - 2 sqrt(n)), times 2^(1/6) for beta = 4. Its
// law tends to that of Tracy and Widom.
[[nodiscard]] auto edge_variable(int beta, std::size_t n, double largest) -> Result<double>;

struct LargestEigenvalueTest {
    double statistic{};
    double p_value{};
};
// Whether the largest eigenvalue of X^T X is larger than that of noise: X has `rows` rows and `columns` columns of independent
// normal entries with the mean 0 and this variance (Johnstone 2001). The p-value is a limit for large sizes; it is good to
// about 0.01 from sizes of 10 on.
[[nodiscard]] auto largest_eigenvalue_test(double largest, std::size_t rows, std::size_t columns, double variance = 1.0)
    -> Result<LargestEigenvalueTest>;

// --- Neighbours in the bulk ----------------------------------------------------------------
// Distances are in units of their mean.

struct SpacingLaw {
    double gap{};      // the probability that an interval of the length s has no eigenvalue
    double cdf{};      // P(distance of two neighbours <= s)
    double density{};  // of this distance
};
// For the limit of large matrices, beta = 1, 2 or 4. Relative error below 1e-13. not_implemented for s > 10, and for s > 5 with
// beta = 4: there the gap is below 1e-23.
[[nodiscard]] auto level_spacing_law(int beta, double s) -> Result<SpacingLaw>;
// The density for matrices of the size 2, scaled to the mean 1, for 0 < beta <= 1e6: the guess of Wigner for all sizes. It is
// within 0.02 of the density above.
[[nodiscard]] auto wigner_surmise(double beta, double s) -> Result<double>;
// The mean over neighbouring distances d_i, d_(i+1) of min / max, for at least 3 levels in any order. Needs no unfolding. About
// 0.5307 for beta = 1, 0.5996 for 2, 0.6744 for 4, and 2 ln 2 - 1 for independent levels (Atas and others 2013). undefined_value
// when three levels are equal.
[[nodiscard]] auto mean_spacing_ratio(std::span<const double> levels) -> Result<double>;

}  // namespace nimblecas
