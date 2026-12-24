// Statistics of data with places: variograms and kriging, spatial autocorrelation, point patterns.
// @author Olumuyiwa Oluwasanmi
//
// A matrix of points has a row for each point and a column for each coordinate; distances are Euclidean. The number of a value
// is the row of its point.
//
// Errors:
//   domain_error     a value that is not finite, a wrong length, too few points, a parameter outside its range
//   undefined_value  equal values or places where the result needs different ones
//   not_implemented  a size above a stated limit
//   overflow         a finite input without a finite result

export module nimblecas.spatial_statistics;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;
import nimblecas.rng;

export namespace nimblecas {

// --- Variograms -------------------------------------------------------------------------
// The semivariance of two values at a distance h is gamma(h) = E (Z(x) - Z(x + h))^2 / 2.

struct VariogramBin {
    double distance{};      // the mean of the distances of its pairs
    double semivariance{};
    std::size_t pairs{};
    auto operator==(const VariogramBin&) const -> bool = default;
};
enum class VariogramEstimator : std::uint8_t {
    matheron,         // the mean of the squares over 2
    cressie_hawkins,  // (mean of |difference|^(1/2))^4 / (0.914 + 0.988 / pairs), for data with outliers (Cressie and Hawkins 1980)
};
// Bin k has the pairs with a distance in (edges[k], edges[k + 1]]; bins without pairs are left out. The edges ascend from 0 or
// more. At most 20,000 points.
[[nodiscard]] auto empirical_variogram(const RealMatrix& points, std::span<const double> values, std::span<const double> edges,
                                       VariogramEstimator estimator = VariogramEstimator::matheron) -> Result<std::vector<VariogramBin>>;

// With u = h / range:
enum class VariogramKind : std::uint8_t {
    spherical,    // (3 u - u^3) / 2 up to 1, then 1; for at most 3 dimensions
    exponential,  // 1 - exp(-u)
    gaussian,     // 1 - exp(-u^2)
    matern,       // 1 - (1 + sqrt(3) u) exp(-sqrt(3) u), of the smoothness 3/2
    linear,       // u, without a limit
};
// gamma(0) = 0 and gamma(h) = nugget + sill * shape(h / range) for h > 0. Nugget and sill are at least 0, the range above 0.
struct Variogram {
    VariogramKind kind{};
    double nugget{};
    double sill{};  // without the nugget
    double range{};
};
[[nodiscard]] auto variogram_value(const Variogram& model, double distance) -> Result<double>;
struct VariogramFit {
    Variogram model;
    double squares{};
};
// The model of this kind with the least sum of pairs / distance^2 * (gamma(distance) - semivariance)^2, for a range between a
// tenth of the smallest and ten times the largest distance; for a linear one the range is the largest distance. Needs 3 bins.
[[nodiscard]] auto fit_variogram(std::span<const VariogramBin> bins, VariogramKind kind) -> Result<VariogramFit>;

// --- Kriging ------------------------------------------------------------------------------
// The linear prediction with the least variance for a field with this variogram.

enum class KrigingTrend : std::uint8_t {
    known,     // the mean is known (simple kriging); not for a linear variogram
    constant,  // an unknown mean (ordinary)
    linear,    // an unknown linear function of the coordinates (universal)
};
struct KrigingPrediction {
    double value{};
    double variance{};  // of the error, for the true field with its nugget
    auto operator==(const KrigingPrediction&) const -> bool = default;
};
class Kriging {
public:
    // At most 3000 points. undefined_value when the system has no solution in double precision: two points at one place, a
    // variogram that is 0, a trend that the points do not determine, close points with a gaussian variogram without a nugget.
    [[nodiscard]] static auto make(RealMatrix points, std::vector<double> values, const Variogram& model, KrigingTrend trend = KrigingTrend::constant,
                                   double mean = 0.0) -> Result<Kriging>;
    // At a point of the data its value, with the variance 0.
    [[nodiscard]] auto at(std::span<const double> place) const -> Result<KrigingPrediction>;
    // For each point the prediction from the others (Dubrule 1983), with the same variogram. Empty when the
    // others do not determine the trend for some point.
    [[nodiscard]] auto left_out() const -> const std::vector<KrigingPrediction>&;

private:
    struct System;
    explicit Kriging(std::shared_ptr<const System> system);
    std::shared_ptr<const System> system_;
};

// --- Spatial autocorrelation ----------------------------------------------------------------

struct SpatialLink {
    std::size_t from{};
    std::size_t to{};
    double weight{};
    auto operator==(const SpatialLink&) const -> bool = default;
};
// The weights w_ij >= 0 that are not 0. No link leads from a point to itself, and no two links have the same ends.
struct SpatialWeights {
    std::size_t size{};  // the number of points
    std::vector<SpatialLink> links;
};
// Weight 1 for all pairs within the radius, or for the k nearest points of each point, by distance and then by number. With
// `standardized` the weights from each point are divided by their sum. At most 1e8 links.
[[nodiscard]] auto distance_weights(const RealMatrix& points, double radius, bool standardized = true) -> Result<SpatialWeights>;
[[nodiscard]] auto neighbour_weights(const RealMatrix& points, std::size_t k, bool standardized = true) -> Result<SpatialWeights>;

struct AutocorrelationTest {
    double statistic{};
    double expected{};  // when the values are in a random order
    double variance{};
    double z{};         // (statistic - expected) / standard deviation
    double p_value{};   // two-sided, by the normal law
    auto operator==(const AutocorrelationTest&) const -> bool = default;
};
// Moran: n / W sum w_ij d_i d_j / sum d_i^2 with d_i the deviations from the mean and W the sum of the weights. Above the
// expected value -1 / (n - 1) when neighbours are alike.
[[nodiscard]] auto moran_test(std::span<const double> values, const SpatialWeights& weights) -> Result<AutocorrelationTest>;
// Geary: (n - 1) / (2 W) sum w_ij (x_i - x_j)^2 / sum d_i^2. Below the expected value 1 when neighbours are alike.
[[nodiscard]] auto geary_test(std::span<const double> values, const SpatialWeights& weights) -> Result<AutocorrelationTest>;
// For each point d_i sum_j w_ij d_j / (sum d^2 / n) (Anselin 1995). The mean and variance are those for a random order of all
// values. A point without links has the variance 0, z = 0 and the p-value 1.
[[nodiscard]] auto local_moran(std::span<const double> values, const SpatialWeights& weights) -> Result<std::vector<AutocorrelationTest>>;
// Hot and cold spots, G* of Getis and Ord (1995): for each point z = sum_j w_ij d_j over its standard deviation, where the point
// itself has the weight `own`. Positive among large values.
struct HotSpot {
    double z{};
    double p_value{};  // two-sided
    auto operator==(const HotSpot&) const -> bool = default;
};
[[nodiscard]] auto hot_spots(std::span<const double> values, const SpatialWeights& weights, double own = 1.0) -> Result<std::vector<HotSpot>>;

// --- Point patterns in a rectangle ------------------------------------------------------------
// The points have two columns and lie in the window, its edges included. At most 20,000 points.

struct Window {
    double left{};
    double bottom{};
    double right{};
    double top{};
};
// Independent uniform points: this many, or a random number with the mean intensity * area (a Poisson process). At most 1e7.
[[nodiscard]] auto uniform_points(const Window& window, std::size_t count, Rng& rng) -> Result<RealMatrix>;
[[nodiscard]] auto poisson_points(const Window& window, double intensity, Rng& rng) -> Result<RealMatrix>;

struct NearestNeighbourTest {
    double ratio{};    // of the mean distance to the nearest point to that of random points: below 1 for clusters
    double z{};
    double p_value{};  // two-sided
};
// Clark and Evans (1954), with the correction for the edges of Donnelly (1978). Needs 7 points.
[[nodiscard]] auto nearest_neighbour_test(const RealMatrix& points, const Window& window) -> Result<NearestNeighbourTest>;
struct QuadratTest {
    double statistic{};
    double degrees_of_freedom{};
    double p_value{};          // that random points are at least as uneven
    double dispersion{};       // the statistic over its degrees: above 1 for clusters, below 1 for regular points
    std::vector<std::size_t> counts;  // row by row from the bottom
};
// The chi-squared test of equal expected counts in rows * columns equal cells, at least 2 and at most 1e6.
[[nodiscard]] auto quadrat_test(const RealMatrix& points, const Window& window, std::size_t rows, std::size_t columns) -> Result<QuadratTest>;

// Ripley: K(r) is the mean number of further points within r of a point over the intensity, and pi r^2 for random points. The
// estimate is area / (n (n - 1)) times the sum of the weights of the ordered pairs with a distance of at most r.
enum class EdgeCorrection : std::uint8_t {
    none,         // weight 1: too small near the edges
    translation,  // the area over that of the window cut with itself moved by the difference of the points
    isotropic,    // one over the share of the circle around the first point through the second that is in the window (Ripley 1977)
};
// For radii >= 0, which are below the shorter side for `translation` and below half the diagonal for `isotropic`. Needs 2 points.
[[nodiscard]] auto ripley_k(const RealMatrix& points, const Window& window, std::span<const double> radii, EdgeCorrection correction = EdgeCorrection::isotropic)
    -> Result<std::vector<double>>;
struct RandomnessTest {
    double deviation{};  // the largest |sqrt(K(r) / pi) - r| over the radii
    double p_value{};    // the share of patterns, this one included, that deviate as much
};
// The test of Ripley for points without order: against `simulations` patterns of as many uniform points, from 19 to 9999. The
// p-value is exact for each number of points and simulations. With the correction by translation. not_implemented when
// simulations * points^2 is above 1e11.
[[nodiscard]] auto randomness_test(const RealMatrix& points, const Window& window, std::span<const double> radii, int simulations = 199, std::uint64_t seed = 1)
    -> Result<RandomnessTest>;

}  // namespace nimblecas
