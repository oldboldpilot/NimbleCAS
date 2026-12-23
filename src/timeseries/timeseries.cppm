// NimbleCAS time series: correlations, ARIMA by exact likelihood, GARCH, exponential
// smoothing, unit root tests, vector autoregression, decomposition and structural models.
// @author Olumuyiwa Oluwasanmi
//
// IEEE double arithmetic; series are equally spaced, oldest first. A function returns a finite
// result or a MathError:
//   domain_error     too short a series, non-finite data, a bad order or option
//   undefined_value  the quantity does not exist for this data (a constant series, an exact fit)
//   not_converged    a likelihood maximization that did not settle
//   overflow         a finite input without a finite result

export module nimblecas.timeseries;

import std;
import nimblecas.core;
import nimblecas.statbase;

export namespace nimblecas {

// --- Correlation ------------------------------------------------------------------

// Lags 0..max_lag, divisor n.
[[nodiscard]] auto sample_autocovariance(std::span<const double> x, std::size_t max_lag)
    -> Result<std::vector<double>>;
[[nodiscard]] auto sample_acf(std::span<const double> x, std::size_t max_lag)
    -> Result<std::vector<double>>;
// Durbin-Levinson partial autocorrelations; element 0 is 1.
[[nodiscard]] auto sample_pacf(std::span<const double> x, std::size_t max_lag)
    -> Result<std::vector<double>>;

struct LevinsonDurbin {
    std::vector<double> coefficients;     // AR coefficients of the highest order
    std::vector<double> reflection;       // partial autocorrelations, orders 1..p
    std::vector<double> error_variances;  // orders 0..p
};
// Solves the Toeplitz Yule-Walker system for autocovariances of lags 0..p. domain_error when
// they are not positive definite.
[[nodiscard]] auto levinson_durbin(std::span<const double> autocovariance)
    -> Result<LevinsonDurbin>;
// Yule-Walker AR(p) fit: x_t - mean = sum phi_i (x_{t-i} - mean) + e_t.
[[nodiscard]] auto yule_walker_fit(std::span<const double> x, std::size_t p)
    -> Result<LevinsonDurbin>;

struct PortmanteauTest {
    double statistic{};
    double df{};
    double p_value{};
};
// Ljung-Box over lags 1..lags, with lags - fitted degrees of freedom.
[[nodiscard]] auto ljung_box(std::span<const double> x, std::size_t lags, std::size_t fitted = 0)
    -> Result<PortmanteauTest>;

// --- ARIMA ------------------------------------------------------------------------

// With w = (1-B)^d (1-B^s)^D y:
//   (1 - phi(B)) (1 - Phi(B^s)) (w - mean) = (1 + theta(B)) (1 + Theta(B^s)) e
struct ArimaOrder {
    std::size_t p{};
    std::size_t d{};
    std::size_t q{};
    std::size_t seasonal_p{};
    std::size_t seasonal_d{};
    std::size_t seasonal_q{};
    std::size_t period{};  // needed (>= 2) when a seasonal order is not zero
    bool include_mean{};   // the mean of the differenced series
};
struct ArimaCoefficients {
    std::vector<double> ar;
    std::vector<double> ma;
    std::vector<double> seasonal_ar;
    std::vector<double> seasonal_ma;
    double mean{};
    double variance{1.0};  // of the innovations
};
// Exact Gaussian log likelihood of the differenced series (Kalman filter from the stationary
// distribution). domain_error when the AR part is not stationary.
[[nodiscard]] auto arima_log_likelihood(std::span<const double> y, const ArimaOrder& order,
                                        const ArimaCoefficients& coefficients) -> Result<double>;

struct ArimaFit {
    ArimaOrder order;
    ArimaCoefficients coefficients;
    // Order: ar, ma, seasonal_ar, seasonal_ma, mean. Empty when the observed information is
    // not positive definite (an estimate on the boundary, or cancelling factors).
    std::vector<double> standard_errors;
    double log_likelihood{};
    double aic{};
    double bic{};
    std::vector<double> residuals;  // one-step innovations of the differenced series, scaled to
                                    // the innovation variance
};
// Maximum likelihood over stationary AR and invertible MA parts, from the zero start and from
// a Yule-Walker start. A local maximum. State dimension at most 40.
[[nodiscard]] auto fit_arima(std::span<const double> y, const ArimaOrder& order)
    -> Result<ArimaFit>;

struct Forecast {
    std::vector<double> mean;
    std::vector<double> variance;
};
// Forecasts of the next `horizon` values of y. The variances take the parameters as known.
[[nodiscard]] auto arima_forecast(std::span<const double> y, const ArimaOrder& order,
                                  const ArimaCoefficients& coefficients, std::size_t horizon)
    -> Result<Forecast>;

// --- GARCH ------------------------------------------------------------------------

struct GarchCoefficients {
    double mean{};
    double omega{};
    std::vector<double> alpha;  // on lagged squared errors
    std::vector<double> beta;   // on lagged variances
};
struct GarchFit {
    GarchCoefficients coefficients;
    double log_likelihood{};
    std::vector<double> variances;  // conditional, one per observation
};
// Conditional variances and Gaussian log likelihood; variances and squared errors before the
// sample are the sample mean of the squared errors.
[[nodiscard]] auto garch_filter(std::span<const double> y, const GarchCoefficients& coefficients)
    -> Result<GarchFit>;
// Gaussian quasi maximum likelihood with omega > 0, alpha, beta >= 0 and sum < 1. p is the
// number of beta, q of alpha (GARCH(p,q)). A local maximum.
[[nodiscard]] auto fit_garch(std::span<const double> y, std::size_t p, std::size_t q,
                             bool include_mean = true) -> Result<GarchFit>;
// Expected conditional variance for the next `horizon` steps.
[[nodiscard]] auto garch_forecast(std::span<const double> y, const GarchCoefficients& coefficients,
                                  std::size_t horizon) -> Result<std::vector<double>>;

// --- Exponential smoothing ----------------------------------------------------------

enum class Seasonality { none, additive, multiplicative };
struct SmoothingSpec {
    bool trend{};
    Seasonality seasonality{Seasonality::none};
    std::size_t period{};
    // Smoothing constants in [0, 1]; those left empty are chosen to minimize the sum of
    // squared one-step errors.
    std::optional<double> alpha;
    std::optional<double> beta;
    std::optional<double> gamma;
};
struct SmoothingFit {
    double alpha{};
    double beta{};
    double gamma{};
    double level{};  // final states
    double trend{};
    std::vector<double> seasonals;  // the next `period` seasonal terms in order
    std::vector<double> fitted;     // one-step predictions for the observations used
    std::size_t first_fitted{};     // index in y of fitted[0]
    double sum_squared_errors{};
    Seasonality seasonality{Seasonality::none};
};
// Simple, Holt and Holt-Winters smoothing. Initial states: without seasons, level y0 and trend
// y1 - y0, predictions from t = 1; with seasons, level the first season's mean, trend the
// change of the season mean divided by the period, seasonals against that level, predictions
// from t = period (two full seasons needed).
[[nodiscard]] auto exponential_smoothing(std::span<const double> y, const SmoothingSpec& spec)
    -> Result<SmoothingFit>;
[[nodiscard]] auto smoothing_forecast(const SmoothingFit& fit, std::size_t horizon)
    -> Result<std::vector<double>>;

// --- Unit roots ---------------------------------------------------------------------

enum class Deterministic { none, constant, trend };
struct UnitRootTest {
    double statistic{};
    double critical_1{};
    double critical_5{};
    double critical_10{};
    std::size_t lags{};
};
// Augmented Dickey-Fuller: t ratio of the lagged level, with `lags` lagged differences and
// MacKinnon's (2010) finite-sample critical values. A statistic below a critical value rejects
// the unit root.
[[nodiscard]] auto adf_test(std::span<const double> y, std::size_t lags,
                            Deterministic terms = Deterministic::constant)
    -> Result<UnitRootTest>;
// KPSS with a Bartlett long-run variance over `lags` (default floor(4 (n/100)^(1/4))), and
// the asymptotic critical values of Kwiatkowski et al. (1992). A statistic above a critical
// value rejects stationarity. terms must be constant or trend.
[[nodiscard]] auto kpss_test(std::span<const double> y,
                             Deterministic terms = Deterministic::constant,
                             std::optional<std::size_t> lags = std::nullopt)
    -> Result<UnitRootTest>;

// --- Vector autoregression ----------------------------------------------------------

struct VarFit {
    std::size_t lags{};
    std::vector<double> intercept;
    std::vector<RealMatrix> coefficients;  // A_1 .. A_p
    RealMatrix covariance;                 // residuals, divisor n - p - (k p + 1)
    RealMatrix residuals;
    double log_likelihood{};  // conditional on the first p rows, at the ML covariance
    double aic{};             // log|Sigma_ML| + 2 m / T, m the number of coefficients
    double bic{};
};
// data has one row per time and one column per variable.
[[nodiscard]] auto fit_var(const RealMatrix& data, std::size_t lags) -> Result<VarFit>;
struct VarForecast {
    RealMatrix mean;                      // horizon rows
    std::vector<RealMatrix> mean_square;  // error covariance per horizon, parameters as known
};
[[nodiscard]] auto var_forecast(const RealMatrix& data, const VarFit& fit, std::size_t horizon)
    -> Result<VarForecast>;
struct GrangerTest {
    double f{};
    double df1{};
    double df2{};
    double p_value{};
};
// Whether lags of the `causing` columns help predict the `caused` column, given lags of the
// other columns of data: the F test of those coefficients in the caused equation.
[[nodiscard]] auto granger_causality(const RealMatrix& data, std::size_t lags, std::size_t caused,
                                     std::span<const std::size_t> causing) -> Result<GrangerTest>;

// --- Decomposition ------------------------------------------------------------------

struct Decomposition {
    std::vector<double> trend;
    std::vector<double> seasonal;
    std::vector<double> remainder;  // y - trend - seasonal
};
struct StlSpec {
    std::size_t period{};
    std::size_t seasonal_window{7};  // odd, >= 3
    std::size_t trend_window{};      // odd; 0 means the usual 1.5 period / (1 - 1.5 / window)
    std::size_t robust_iterations{};
};
// Seasonal-trend decomposition by loess after Cleveland et al. (1990), evaluated at every
// point (no interpolation), so values differ slightly from implementations that skip.
[[nodiscard]] auto stl_decompose(std::span<const double> y, const StlSpec& spec)
    -> Result<Decomposition>;

// --- Structural models ----------------------------------------------------------------

enum class StructuralModel { local_level, local_linear_trend };
struct StructuralVariances {
    double observation{};
    double level{};
    double slope{};  // unused by the local level
};
struct StructuralFit {
    StructuralVariances variances;
    double log_likelihood{};  // of the observations after the diffuse ones (1 or 2)
    std::vector<double> level;  // smoothed
    std::vector<double> slope;  // smoothed; empty for the local level
};
// Filter and smoother with an exactly diffuse start, at given variances.
[[nodiscard]] auto structural_filter(std::span<const double> y, StructuralModel model,
                                     const StructuralVariances& variances)
    -> Result<StructuralFit>;
[[nodiscard]] auto fit_structural(std::span<const double> y, StructuralModel model)
    -> Result<StructuralFit>;
[[nodiscard]] auto structural_forecast(std::span<const double> y, StructuralModel model,
                                       const StructuralVariances& variances, std::size_t horizon)
    -> Result<Forecast>;

}  // namespace nimblecas
