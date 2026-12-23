// Fractional Brownian motion: its covariance, exact simulation on a grid, the pathwise integral of Young for H > 1/2, and
// the calculus of the Wick-Ito integral.
// @author Olumuyiwa Oluwasanmi
//
// B is the Gaussian process with mean 0 and E B_s B_t = (s^2H + t^2H - |t - s|^2H) / 2, 0 < H < 1. H = 1/2 is Brownian
// motion. In the symbolic functions H and the other parameters may be symbols; a number for H is checked.
//
// nimblecas.processes has the process as one of the Gaussian processes, drawn by a factorization of the covariance
// matrix in O(n^3); here the increments on equal steps are drawn in O(n log n).

export module nimblecas.fractional_brownian;

import std;
import nimblecas.core;
import nimblecas.rng;
import nimblecas.symbolic;

export namespace nimblecas {

// --- Covariance and simulation -----------------------------------------------------------------

// E B_s B_t for 0 <= s <= t; the order is not checked.
[[nodiscard]] auto fractional_covariance(const Expr& hurst, const Expr& s, const Expr& t) -> Result<Expr>;
// The covariance of two increments over steps of length 1 that are `lag` steps apart, to rounding also where it is small:
// for a long lag, where it is near H (2 H - 1) lag^(2 H - 2), and for H near 0 or 1/2.
[[nodiscard]] auto fractional_noise_covariance(double hurst, std::uint64_t lag) -> Result<double>;
// n increments over steps of length `step`, by the circulant embedding of Davies and Harte. Their law is the exact one:
// the only errors are rounding and those of the generator. n = 1 .. 2^20, else not_implemented; domain_error for a
// step that is not positive.
[[nodiscard]] auto draw_fractional_noise(double hurst, std::size_t n, double step, Rng& rng) -> Result<std::vector<double>>;

// --- The integral of Young ---------------------------------------------------------------------

struct YoungIntegral {
    double value;
    double difference;  // to the sum over every second point: an estimate of the error, not a bound
};
// The integral of y dx along paths known at the same times, by the trapezoidal sum. It converges to the integral of
// Young as the grid is refined when the Hoelder exponents of the paths have a sum above 1, as f(B) and B do for
// H > 1/2. For rougher paths the sums have another meaning or no limit; this is not checked.
// domain_error unless there is an odd number of points, at least 3, all finite.
[[nodiscard]] auto young_integral(std::span<const double> y, std::span<const double> x) -> Result<YoungIntegral>;

// --- The Wick-Ito calculus ---------------------------------------------------------------------

// df(t, B_t) = drift dt + noise dB with the Wick-Ito integral, which has mean 0:
// drift = f_t + H t^(2 H - 1) f_ww and noise = f_w. With the integral of Young, for H > 1/2, the drift is f_t.
enum class FractionalIntegral : std::uint8_t { wick_ito, young };
struct FractionalDifferential {
    Expr drift;
    Expr noise;
};
// f in the symbols `time` and `path`. domain_error for equal names.
[[nodiscard]] auto fractional_ito_formula(const Expr& f, const Expr& hurst, FractionalIntegral integral, std::string_view time = "t",
                                          std::string_view path = "w") -> Result<FractionalDifferential>;
// E f(t, B_t) for an f that is a sum of terms c w^n exp(k w), with c and k free of w. domain_error for another f.
[[nodiscard]] auto fractional_mean(const Expr& f, const Expr& hurst, std::string_view time = "t", std::string_view path = "w") -> Result<Expr>;
// The solution of dX = m X dt + s X dB, X_0 = x0: x0 exp(m t + s B_t), with - s^2 t^(2H) / 2 in the exponent for the
// integral of Wick and Ito.
[[nodiscard]] auto fractional_geometric_motion(const Expr& m, const Expr& s, const Expr& x0, const Expr& hurst, FractionalIntegral integral,
                                               std::string_view time = "t", std::string_view path = "w") -> Result<Expr>;

}  // namespace nimblecas
