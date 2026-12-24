// Robust statistics: location, scale, skewness and covariance that a part of the data cannot spoil.
// @author Olumuyiwa Oluwasanmi
//
// IEEE double arithmetic. The breakdown point of an estimator is the share of the data that can be moved anywhere without
// moving the estimate beyond all bounds; it is stated at each function. Regression with these ideas is in
// nimblecas.regression. A function returns a finite result or a MathError:
//   domain_error     a sample that is too small, a value that is not finite, a bad option
//   undefined_value  no spread where one is needed: a scale of 0, points on one hyperplane
//   not_converged    an iteration that did not settle
//   not_implemented  a sample above the stated size
//   overflow         a finite input without a finite result

export module nimblecas.robust_statistics;

import std;
import nimblecas.core;
import nimblecas.dense_matrix;

export namespace nimblecas {

// --- Location -------------------------------------------------------------------------

struct TrimmedMean {
    double mean{};
    double standard_error{};  // its square is (n - 1) w / (h (h - 1)) for h values that stay and the winsorized variance w
    double degrees_of_freedom{};
    std::size_t trimmed{};  // values left out at each end
};
// The mean without the floor(proportion n) smallest and as many largest values, for 0 <= proportion < 1/2. Breakdown point:
// the proportion. Needs two values that stay.
[[nodiscard]] auto trimmed_mean(std::span<const double> x, double proportion = 0.2) -> Result<TrimmedMean>;
// x in its order, with each value that trimmed_mean leaves out replaced by the nearest one that stays.
[[nodiscard]] auto winsorized(std::span<const double> x, double proportion = 0.2) -> Result<std::vector<double>>;

// The median of the averages (x_i + x_j) / 2 over i <= j, exact up to the rounding of one average. Breakdown point 0.29.
// At most 2^31 values.
[[nodiscard]] auto hodges_lehmann(std::span<const double> x) -> Result<double>;
// The shift between two samples: the median of the differences x_i - y_j.
[[nodiscard]] auto hodges_lehmann_shift(std::span<const double> x, std::span<const double> y) -> Result<double>;

struct LocationScale {
    double location{};
    double scale{};
    int iterations{};
};
// Huber's proposal 2: the m and s with sum psi((x - m) / s) = 0 and sum psi((x - m) / s)^2 = (n - 1) E psi(Z)^2, where psi
// cuts at +-tuning and Z is standard normal. undefined_value when the solution has the scale 0.
[[nodiscard]] auto huber_location_scale(std::span<const double> x, double tuning = 1.5) -> Result<LocationScale>;

struct YuenTest {
    double statistic{};
    double degrees_of_freedom{};
    double p_value{};  // two-sided
    double difference{};  // of the trimmed means
};
// Yuen's (1974) comparison of two trimmed means with unequal variances. proportion = 0 is Welch's t test.
[[nodiscard]] auto yuen_test(std::span<const double> x, std::span<const double> y, double proportion = 0.2) -> Result<YuenTest>;

// --- Scale and shape --------------------------------------------------------------------

// The three scales are 0 only when about half of the values are equal, and have the breakdown point 1/2. Their factors make
// them the standard deviation of a normal distribution for large n; they have no correction for small n.

// The median of |x - median(x)|, times 1.4826.
[[nodiscard]] auto median_absolute_deviation(std::span<const double> x) -> Result<double>;
// S_n of Rousseeuw and Croux (1993): the low median over i of the high median over j of |x_i - x_j|, times 1.1926.
[[nodiscard]] auto sn_scale(std::span<const double> x) -> Result<double>;
// Q_n of the same paper: the k-th smallest |x_i - x_j| for i < j, times 2.2191, with k = h (h - 1) / 2 and h = floor(n / 2) + 1.
// 82 % efficient for normal data. At most 2^31 values.
[[nodiscard]] auto qn_scale(std::span<const double> x) -> Result<double>;

// The medcouple of Brys, Hubert and Struyf (2004), a skewness in [-1, 1]: the median of
// ((x_i - m) - (m - x_j)) / (x_i - x_j) over x_j <= m <= x_i, m the median. Breakdown point 1/4. At most 4000 values.
[[nodiscard]] auto medcouple(std::span<const double> x) -> Result<double>;

// --- Covariance ----------------------------------------------------------------------------

struct RobustCovarianceOptions {
    std::size_t subset{0};  // h, the points that count; 0 is floor((n + p + 1) / 2), the highest breakdown point
    int starts{500};        // random starts, when there are too many subsets to try all
    std::uint64_t seed{1};
};
struct RobustCovariance {
    std::vector<double> center;
    RealMatrix covariance;
    std::vector<double> distances;     // of each row from the center, by this covariance: sqrt((x - c)' S^-1 (x - c))
    std::vector<std::size_t> subset;   // the h rows whose covariance has the least determinant, ascending
    double log_determinant{};          // of the covariance of these rows, with the divisor h - 1
    bool exact{};                      // all subsets were tried
};
// The minimum covariance determinant of the rows of data (Rousseeuw 1985): the h of n rows whose covariance matrix has the
// smallest determinant. Up to 20000 subsets are all tried; otherwise FAST-MCD (Rousseeuw and Van Driessen 1999), which finds
// a local minimum and mostly the least one. Then one step of reweighting: center and covariance come from the rows within
// the 97.5 % quantile of the first distances. Both steps have the factor that makes them right for normal data and large n.
// undefined_value when h rows lie on a hyperplane. h must be above p and at least (n + p + 1) / 2, rounded down. At most 100000 rows, 50 columns.
[[nodiscard]] auto minimum_covariance_determinant(const RealMatrix& data, const RobustCovarianceOptions& options = {})
    -> Result<RobustCovariance>;

}  // namespace nimblecas
