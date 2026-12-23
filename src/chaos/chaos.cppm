// Numerical measures of chaos: Lyapunov spectra by repeated QR, the Kaplan-Yorke, correlation and
// box counting dimensions, delay embedding with false nearest neighbours, and the 0-1 test.
// @author Olumuyiwa Oluwasanmi
//
// Every number here is an estimate from a finite computation. None is a proof of chaos or of its
// absence, and no function returns a verdict.
//
// Errors:
//   domain_error     bad input, too little data, or radii at which there is nothing to count
//   undefined_value  the orbit, or a tangent vector, stopped being finite or vanished
//   not_implemented  a size beyond the stated limits

export module nimblecas.chaos;

import std;
import nimblecas.core;
import nimblecas.odesolve;
import nimblecas.discrete_maps;

export namespace nimblecas {

// The dimension and neighbour functions take time quadratic in the number of points.
inline constexpr std::size_t max_chaos_points = 20'000;

struct LyapunovSpectrum {
    std::vector<double> exponents;  // largest first
    // The largest change of an exponent between the average at half way and the whole average: a
    // sign of how far the averages have settled, not an error bound.
    double drift;
};

// Of a map, per iteration, after `transient` iterations. Derivatives are central differences. not_converged if one
// direction contracts 10^10 times more than another in a step: the differences do not have that many digits.
// At most 8 states and 10^6 iterations.
[[nodiscard]] auto map_lyapunov_spectrum(const DiscreteMap& f, std::span<const double> x0,
                                         std::size_t iterations, std::size_t transient = 100)
    -> Result<LyapunovSpectrum>;

struct FlowLyapunovOptions {
    double step = 0.01;        // of the classical Runge-Kutta method, fixed
    double transient = 10.0;   // time discarded first
    std::size_t renormalise = 10;  // steps between QR factorisations; fewer if that is not_converged
};

// Of a flow, per unit time, over `time` after the transient. At most 10^7 steps.
[[nodiscard]] auto flow_lyapunov_spectrum(const OdeRhs& f, std::span<const double> x0, double time,
                                          const FlowLyapunovOptions& options = {})
    -> Result<LyapunovSpectrum>;

// k + (l1 + ... + lk) / |l(k+1)| with k the largest number whose sum is not negative; 0 if the
// first is negative, the number of exponents if the whole sum is not negative.
[[nodiscard]] auto kaplan_yorke_dimension(std::span<const double> exponents) -> Result<double>;

struct DimensionEstimate {
    double value;     // the slope fitted by least squares
    double residual;  // root mean square distance of the data from the fitted line
};

// Grassberger and Procaccia: the slope of log C(r) against log r at `count` radii from low to high.
[[nodiscard]] auto correlation_dimension(const std::vector<std::vector<double>>& points, double low,
                                         double high, std::size_t count) -> Result<DimensionEstimate>;
// The slope of log N(e) against log 1/e, N the number of boxes of side e that hold a point.
[[nodiscard]] auto box_counting_dimension(const std::vector<std::vector<double>>& points,
                                          double low, double high, std::size_t count)
    -> Result<DimensionEstimate>;

// The vectors (s[i], s[i + lag], ..., s[i + (dimension - 1) lag]).
[[nodiscard]] auto delay_embedding(std::span<const double> series, std::size_t dimension,
                                   std::size_t lag) -> Result<std::vector<std::vector<double>>>;

// Kennel, Brown and Abarbanel: for each dimension from 1, the share of nearest neighbours that
// move apart by more than `ratio` times their distance when one more coordinate is added.
[[nodiscard]] auto false_neighbour_fractions(std::span<const double> series,
                                             std::size_t max_dimension, std::size_t lag,
                                             double ratio = 15.0) -> Result<std::vector<double>>;

// Gottwald and Melbourne's 0-1 test, correlation form: near 0 for regular and near 1 for chaotic
// series. The series should be a sampling of a map, not an oversampled flow; at least 200 values.
// The displacement is followed over lags up to a tenth of the length, at most 500.
[[nodiscard]] auto zero_one_test(std::span<const double> series) -> Result<double>;

}  // namespace nimblecas
