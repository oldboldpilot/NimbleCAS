// NimbleCAS multivariate analysis: principal components, factor analysis, canonical correlation,
// discriminant analysis, Hotelling's T^2 and MANOVA, clustering, mixtures and scaling.
// @author Olumuyiwa Oluwasanmi
//
// IEEE double arithmetic. A data matrix has one row per observation and one column per
// variable. A function returns a finite result or a MathError:
//   domain_error     shapes that do not match, too few observations, non-finite data, a bad
//                    option, a covariance matrix that must be inverted and is singular
//   undefined_value  the quantity does not exist for this data: a constant variable where its
//                    scale is needed, a Heywood case, a collapsing mixture component
//   not_converged    an iteration ran out
//   overflow         a finite input without a finite result
//
// Random starts take an explicit seed and draw from nimblecas.rng.

export module nimblecas.multivariate;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;

export namespace nimblecas {

// Column means, and the covariance matrix with divisor n - ddof.
struct CovarianceSummary {
    std::vector<double> means;
    RealMatrix covariance;
};
[[nodiscard]] auto covariance_summary(const RealMatrix& data, std::size_t ddof = 1)
    -> Result<CovarianceSummary>;

struct PrincipalComponents {
    std::vector<double> means;
    std::vector<double> scales;     // ones unless standardized
    std::vector<double> variances;  // eigenvalues, decreasing, one per variable
    std::vector<double> explained;  // share of the total variance
    RealMatrix components;          // column j is the j-th direction
    RealMatrix scores;              // the centred (and scaled) data on those directions
};
// Eigen-decomposition of the covariance matrix, or of the correlation matrix when `standardize`.
[[nodiscard]] auto principal_components(const RealMatrix& data, bool standardize = false)
    -> Result<PrincipalComponents>;

struct FactorModel {
    RealMatrix loadings;               // variables x factors, for standardized variables
    std::vector<double> uniquenesses;  // 1 - communality
    double discrepancy{};              // log|S| + tr(S^-1 R) - log|R| - p at the solution
    // Bartlett's likelihood ratio test that the number of factors suffices; df may be 0, with
    // p_value 1.
    double chi_square{};
    double df{};
    double p_value{};
    int iterations{};
};
// Maximum likelihood factor analysis of the correlation matrix R. The degrees of freedom
// ((p - k)^2 - p - k) / 2 must not be negative. A uniqueness driven to zero (Heywood case) is
// undefined_value. With `rotate` the loadings are varimax rotated (Kaiser normalization).
[[nodiscard]] auto factor_analysis(const RealMatrix& data, std::size_t factors,
                                   bool rotate = false) -> Result<FactorModel>;
// Varimax rotation of a loading matrix (Kaiser normalization).
[[nodiscard]] auto varimax(const RealMatrix& loadings) -> Result<RealMatrix>;

struct CanonicalCorrelation {
    std::vector<double> correlations;  // decreasing, min(p, q) of them
    RealMatrix x_weights;              // column j gives the j-th variate of x, with variance 1
    RealMatrix y_weights;
    // Rao's F approximation for "correlations j, j+1, ... are all zero".
    std::vector<double> wilks_lambda;
    std::vector<double> p_values;
};
[[nodiscard]] auto canonical_correlation(const RealMatrix& x, const RealMatrix& y)
    -> Result<CanonicalCorrelation>;

// --- Discriminant analysis ------------------------------------------------------

enum class DiscriminantKind { linear, quadratic };
struct DiscriminantModel {
    DiscriminantKind kind{DiscriminantKind::linear};
    std::vector<double> priors;
    RealMatrix means;                     // one row per class
    std::vector<RealMatrix> precisions;   // one (linear) or one per class (quadratic)
    std::vector<double> log_determinants;  // of the matching covariances
};
// labels[i] in 0..k-1, every class present. Priors default to the class shares. The linear model
// pools the covariance (divisor n - k); the quadratic one needs more observations than
// variables in every class (divisor n_k - 1).
[[nodiscard]] auto fit_discriminant(const RealMatrix& data, std::span<const std::size_t> labels,
                                    DiscriminantKind kind,
                                    std::span<const double> priors = {})
    -> Result<DiscriminantModel>;
struct Classification {
    std::vector<std::size_t> labels;
    RealMatrix probabilities;  // posterior, one row per observation
};
[[nodiscard]] auto classify_discriminant(const DiscriminantModel& model, const RealMatrix& data)
    -> Result<Classification>;

// --- Tests on mean vectors --------------------------------------------------------

struct HotellingResult {
    double t_square{};
    double f{};
    double df1{};
    double df2{};
    double p_value{};
};
[[nodiscard]] auto hotelling_one_sample(const RealMatrix& data, std::span<const double> mean)
    -> Result<HotellingResult>;
[[nodiscard]] auto hotelling_two_sample(const RealMatrix& x, const RealMatrix& y)
    -> Result<HotellingResult>;

struct MultivariateTest {
    double statistic{};
    double f{};
    double df1{};
    double df2{};
    double p_value{};
};
struct ManovaResult {
    std::vector<double> eigenvalues;  // of E^-1 H, decreasing
    MultivariateTest wilks;
    MultivariateTest pillai;
    MultivariateTest hotelling_lawley;
    MultivariateTest roy;  // the F is an upper bound, so its p-value is a lower bound
};
// One-way multivariate analysis of variance; each group is a data matrix.
[[nodiscard]] auto manova(const std::vector<RealMatrix>& groups) -> Result<ManovaResult>;

// --- Clustering -------------------------------------------------------------------

struct KMeansResult {
    std::vector<std::size_t> labels;
    RealMatrix centers;
    double inertia{};  // sum of squared distances to the own center
    int iterations{};  // of the best start
};
// Lloyd's algorithm from k-means++ starts; the best of `restarts`. A local minimum.
[[nodiscard]] auto k_means(const RealMatrix& data, std::size_t k, std::uint64_t seed,
                           std::size_t restarts = 10) -> Result<KMeansResult>;

enum class Linkage { single, complete, average, weighted, centroid, median, ward };
struct ClusterMerge {
    std::size_t first{};  // < n: an observation; n + i: the cluster made by merge i
    std::size_t second{};
    double distance{};
    std::size_t size{};
};
// Agglomerative clustering on Euclidean distances (Lance-Williams), at most 2000 observations.
// Distances follow SciPy's conventions; centroid and median merges need not increase.
[[nodiscard]] auto hierarchical_clustering(const RealMatrix& data, Linkage linkage)
    -> Result<std::vector<ClusterMerge>>;
// Labels 0..k-1 after undoing the last k - 1 merges; numbered in order of first appearance.
[[nodiscard]] auto cut_dendrogram(std::span<const ClusterMerge> merges, std::size_t k)
    -> Result<std::vector<std::size_t>>;

struct GaussianMixture {
    std::vector<double> weights;
    RealMatrix means;
    std::vector<RealMatrix> covariances;
    RealMatrix responsibilities;
    double log_likelihood{};
    double aic{};
    double bic{};
    int iterations{};
};
// Full-covariance Gaussian mixture by EM, started from k-means; the best of `restarts`. A
// component whose covariance collapses ends that start; if all do, undefined_value.
[[nodiscard]] auto gaussian_mixture(const RealMatrix& data, std::size_t k, std::uint64_t seed,
                                    std::size_t restarts = 3) -> Result<GaussianMixture>;

// DBSCAN: labels 0, 1, ... in order of discovery, -1 for noise. A core point has at least
// `min_points` points, itself included, within distance eps.
[[nodiscard]] auto dbscan(const RealMatrix& data, double eps, std::size_t min_points)
    -> Result<std::vector<int>>;

struct Silhouette {
    std::vector<double> values;  // one per observation; 0 for a singleton cluster
    double mean{};
};
// labels[i] >= 0 name the clusters; negative labels (noise) are left out of the result and the
// mean. At least two clusters.
[[nodiscard]] auto silhouette(const RealMatrix& data, std::span<const int> labels)
    -> Result<Silhouette>;

struct Scaling {
    RealMatrix coordinates;
    std::vector<double> eigenvalues;  // all of them, decreasing; negative ones: not Euclidean
    double stress{};                  // Kruskal's stress-1 of the configuration
};
// Classical (Torgerson) scaling of a symmetric distance matrix with zero diagonal. domain_error
// when fewer than `dimensions` eigenvalues are positive.
[[nodiscard]] auto classical_scaling(const RealMatrix& distances, std::size_t dimensions)
    -> Result<Scaling>;

}  // namespace nimblecas
